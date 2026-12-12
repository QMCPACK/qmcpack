//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//////////////////////////////////////////////////////////////////////////////////////


#ifndef QMCPLUSPLUS_EEIJASTROW_OPTIMIZED_SOA_H
#define QMCPLUSPLUS_EEIJASTROW_OPTIMIZED_SOA_H
#include "Configuration.h"
#if !defined(QMC_BUILD_SANDBOX_ONLY)
#include "QMCWaveFunctions/WaveFunctionComponent.h"
#endif
#include "Particle/DistanceTable.h"
#include "Particle/VirtualParticleSet.h"
#include "CPU/SIMD/aligned_allocator.hpp"
#include "CPU/SIMD/algorithm.hpp"
#include "PolynomialFunctor3D.h"
#include <map>
#include <numeric>
#include <memory>

namespace qmcplusplus
{
/** @ingroup WaveFunctionComponent
 *  @brief Three-body electron-electron-ion (e-e-I) Jastrow wavefunction component (SoA layout).
 *
 * Evaluates the three-body Jastrow factor
 * \f[
 *   J_3(\mathbf{R}) = \exp\!\left(
 *     -\sum_{I=1}^{N_{\text{ion}}} \sum_{j < k}^{N_e}
 *       u_{g_I g_j g_k}\!\left(r_{jk}, r_{jI}, r_{kI}\right)
 *   \right),
 * \f]
 * where \f$ u_{g_I g_j g_k} \f$ is a symmetric three-body functor of type @p FT
 * (currently PolynomialFunctor3D) indexed by ion species \f$ g_I \f$ and electron
 * spin/species groups \f$ (g_j, g_k) \f$, with per-ion cutoff radius
 * \f$ L_I = \tfrac{1}{2} r_{\text{cut}}(g_I) \f$.
 *
 * Key algorithmic features:
 * - **Per-electron cached accumulators**: @c Uat[j], @c dUat[j], and @c d2Uat[j] store the
 *   sum of values, gradients, and Laplacians of all triplets involving electron \f$ j \f$,
 *   so \f$ \ln J_3 = -\tfrac{1}{2} \sum_j U_{\text{at}}[j] \f$. Single-electron moves
 *   (@c ratio, @c ratioGrad, @c acceptMove) update only the triplets involving the moved
 *   electron and maintain @c Uat, @c dUat, @c d2Uat incrementally in \f$ O(N_{\text{in}}) \f$.
 * - **Ion-centered compact neighbor list**: @c elecs_inside(jg, iat) (plus distances and
 *   displacements) tracks electrons within @c Ion_cutoff[iat] of each ion, maintained
 *   incrementally in @c acceptMove() and rebuilt in @c recompute() / @c copyFromBuffer().
 * - **SoA SIMD compression engine**: @c computeU() and @c computeU3() pack active triplets
 *   into SIMD-aligned compressed arrays and dispatch batches to @c FT::evaluateV() /
 *   @c FT::evaluateVGL() via @c computeU3_engine().
 * - **Deferred constraint projection for parameter derivatives**: @c evaluateDerivatives(),
 *   @c evaluateDerivativesWF(), and @c evaluateWeightedDerivRatios() accumulate monomial
 *   derivatives in raw \f$ \gamma \f$-space per unique functor (contracting @c P.G on the fly
 *   in @c evaluateDerivatives() to keep memory \f$ O(N_u N_\gamma) \f$) and apply the functor's
 *   linear constraint projection once at the end.
 */
template<class FT>
class JeeIOrbitalSoA : public WaveFunctionComponent
{
  /// Scalar type of U, dU, d2U
  using valT = typename FT::real_type;
  /// 3D vector type in @c valT precision
  using posT = TinyVector<valT, OHMMS_DIM>;
  /// Distance and displacement row aliases
  using DistRow  = DistanceTable::DistRow;
  using DisplRow = DistanceTable::DisplRow;

  /// Electron-electron distance table index on the target ParticleSet
  const int ee_Table_ID_;
  /// Electron-ion distance table index on the target ParticleSet
  const int ei_Table_ID_;
  /// Number of electrons and ions
  int Nelec, Nion;
  /// SIMD-padded electron count for @c dUat buffer attachment
  size_t Nelec_padded;
  /// Number of electron and ion species groups
  int eGroups, iGroups;
  /// Reference to the ion (source) ParticleSet
  const ParticleSet& Ions;
  /// Cached \f$ U_{\text{at}}[\text{iat}] - U_{\text{new}} \f$ from the latest proposed move
  RealType DiffVal;

  /// Per-electron cached potential sums \f$ U_{\text{at}}[j] = \sum_{I, k \neq j} u_{jkI} \f$
  Vector<valT> Uat, oldUk, newUk;
  /// SoA 3D gradient container type
  using gContainer_type = VectorSoaContainer<valT, OHMMS_DIM>;
  /// Per-electron cached gradients and move scratch arrays
  gContainer_type dUat, olddUk, newdUk;
  /// Per-electron cached Laplacians and move scratch arrays
  Vector<valT> d2Uat, oldd2Uk, newd2Uk;
  /// Proposed-move value, gradient, and Laplacian for the active electron
  valT cur_Uat, cur_d2Uat;
  posT cur_dUat, dUat_temp;

  /// Non-owning 3D lookup table of functors indexed by (iSpecies, eSpecies1, eSpecies2)
  Array<FT*, 3> F;
  /// Owning map of unique functors keyed by "iSpecies_eSpecies1_eSpecies2"
  std::map<std::string, std::unique_ptr<FT>> J3Unique;
  /// Optimizable variables aggregated from all unique functors
  OptVariables myVars;

  /// Per-ion cutoff radius \f$ L_I = \tfrac{1}{2} r_{\text{cut}} \f$ (0 if species has no J3 functor)
  std::vector<valT> Ion_cutoff;
  /// Compact neighbor lists: electrons inside @c Ion_cutoff[iat] grouped by (eGroup, iat)
  Array<std::vector<int>, 2> elecs_inside;
  Array<std::vector<valT>, 2> elecs_inside_dist;
  Array<std::vector<posT>, 2> elecs_inside_displ;
  /// Scratch lists of ions within cutoff of old, new, and virtual electron positions
  std::vector<int> ions_nearby_old, ions_nearby_new, ions_nearby_vp;

  /// Compressed batch buffer capacity
  size_t Nbuffer;
  /// SIMD-aligned compressed triplet distances
  aligned_vector<valT> Distjk_Compressed, DistkI_Compressed, DistjI_Compressed;
  /// Electron indices @c kel corresponding to each compressed entry
  std::vector<int> DistIndice_k;
  /// SIMD-aligned compressed triplet displacements
  gContainer_type Disp_jk_Compressed, Disp_jI_Compressed, Disp_kI_Compressed;
  /// SoA scratch buffer holding (val, grad0..2, hess00/11/22/01/02) from @c FT::evaluateVGL()
  VectorSoaContainer<valT, FT::NUM_VGL_CHANNELS> mVGL;

  /// Maps (iSpecies, eSpecies1, eSpecies2) to index in @c UniqueFunctors (-1 if null or not optimizable)
  Array<int, 3> FuncIndex;
  /// Flat non-owning list of unique functors aligned with @c FuncIndex for fast derivative accumulation
  std::vector<FT*> UniqueFunctors;

  /// Populate @c UniqueFunctors and @c FuncIndex from @c J3Unique, @c F, and @c myVars.
  void buildUniqueFunctorLookup();

  /// Accumulate cached @c dUat and @c d2Uat into @p G and @p L, and return \f$ \ln J_3 = -\tfrac{1}{2}\sum_j U_{\text{at}}[j] \f$.
  QTFull::RealType computeGL(ParticleSet::ParticleGradient& G, ParticleSet::ParticleLaplacian& L) const
  {
    for (int iat = 0; iat < Nelec; ++iat)
    {
      G[iat] += dUat[iat];
      L[iat] += d2Uat[iat];
    }
    return -0.5 * simd::accumulate_n(Uat.data(), Nelec, QTFull::RealType());
  }

public:
  /// Functor type alias
  using FuncType = FT;

  /** Construct a three-body e-e-I Jastrow component.
   * Registers host-accessible e-e and e-I distance tables on @p elecs and allocates work buffers.
   */
  JeeIOrbitalSoA(const std::string& obj_name, const ParticleSet& ions, ParticleSet& elecs);

  std::string getClassName() const override { return "JeeIOrbitalSoA"; }

  /// Deep-copy this component and its unique functors for a cloned electron ParticleSet @p elecs.
  std::unique_ptr<WaveFunctionComponent> makeClone(ParticleSet& elecs) const override;

  /// Initialize dimensions, cached per-electron arrays, neighbor lists, and SIMD work buffers.
  void init(ParticleSet& p);

  /** Register a three-body functor @p j for ion species @p iSpecies and electron species pair
   * (@p eSpecies1, @p eSpecies2). Sets symmetric entries in @c F and updates @c Ion_cutoff.
   */
  void addFunc(int iSpecies, int eSpecies1, int eSpecies2, std::unique_ptr<FT> j);

  /// Verify that every ion species has either all or no spin-pair functors assigned, with matching cutoffs.
  void check_complete();

  bool isOptimizable() const override { return true; }

  void extractOptimizableObjectRefs(UniqueOptObjRefs& opt_obj_refs) override
  {
    for (auto& [key, functor] : J3Unique)
      opt_obj_refs.push_back(*functor);
  }

  /// Map active optimizable variables and build the @c UniqueFunctors / @c FuncIndex lookup tables.
  void checkOutVariables(const OptVariables& active) override;

  /// Rebuild the ion-centered compact electron neighbor lists (@c elecs_inside*) from @p P.
  void build_compact_list(const ParticleSet& P);

  LogValue evaluateLog(const ParticleSet& P,
                       ParticleSet::ParticleGradient& G,
                       ParticleSet::ParticleLaplacian& L) override
  {
    recompute(P);
    return log_value_ = computeGL(G, L);
  }

  /// Compute the per-electron spatial Hessian \f$ \nabla_j \nabla_j \ln J_3 \f$ into @p grad_grad_psi.
  void evaluateHessian(ParticleSet& P, HessVector& grad_grad_psi) override;

  /// Compute wavefunction ratio \f$ J_3(\mathbf{R}') / J_3(\mathbf{R}) \f$ for proposed move of electron @p iat.
  PsiValue ratio(ParticleSet& P, int iat) override;

  /// Compute ratios \f$ J_3(\mathbf{R}_q) / J_3(\mathbf{R}) \f$ for all virtual particle positions in @p VP.
  void evaluateRatios(const VirtualParticleSet& VP, std::vector<ValueType>& ratios) override;

  /// Compute ratios for moving each electron in @p P to a single shared virtual position.
  void evaluateRatiosAlltoOne(ParticleSet& P, std::vector<ValueType>& ratios) override;

  GradType evalGrad(ParticleSet& P, int iat) override { return GradType(dUat[iat]); }

  /// Compute ratio and accumulate new gradient \f$ \nabla_{\text{iat}} \ln J_3 \f$ into @p grad_iat.
  PsiValue ratioGrad(ParticleSet& P, int iat, GradType& grad_iat) override;

  inline void restore(int iat) override {}

  /// Accept move of electron @p iat: incrementally update @c Uat, @c dUat, @c d2Uat, @c log_value_, and @c elecs_inside*.
  void acceptMove(ParticleSet& P, int iat, bool safe_to_delay = false) override;

  /// Recompute @c Uat, @c dUat, @c d2Uat, and @c elecs_inside* from scratch for @p P.
  void recompute(const ParticleSet& P) override;

  /// Multi-walker recompute (rebuilds compact neighbor list even for walkers with @p recompute[iw] == false).
  void mw_recompute(const RefVectorWithLeader<WaveFunctionComponent>& wfc_list,
                    const RefVectorWithLeader<ParticleSet>& p_list,
                    const std::vector<bool>& recompute) const override;

  /** Compute sum of three-body terms \f$ U_j = \sum_{I, k \neq j} u(r_{jk}, r_{jI}, r_{kI}) \f$
   * for electron @p jel (or @c jel == -1 for all electrons) of group @p jg using @c FT::evaluateV().
   */
  valT computeU(const ParticleSet& P,
                int jel,
                int jg,
                const DistRow& distjI,
                const DistRow& distjk,
                std::vector<int>& ions_nearby);

  /** SIMD kernel: evaluate @p kel_counter compressed triplets via @c FT::evaluateVGL() and
   * scatter value, gradient, and Laplacian contributions to electron @c jel and partner electrons @c kel.
   */
  void computeU3_engine(const ParticleSet& P,
                        const FT& feeI,
                        int kel_counter,
                        valT& Uj,
                        posT& dUj,
                        valT& d2Uj,
                        Vector<valT>& Uk,
                        gContainer_type& dUk,
                        Vector<valT>& d2Uk);

  /** Compute value, gradient, and Laplacian contributions of electron @p jel with all partners
   * (or only @c kel < jel when @p triangle is true), batching triplets into computeU3_engine().
   */
  void computeU3(const ParticleSet& P,
                 int jel,
                 const DistRow& distjI,
                 const DisplRow& displjI,
                 const DistRow& distjk,
                 const DisplRow& displjk,
                 valT& Uj,
                 posT& dUj,
                 valT& d2Uj,
                 Vector<valT>& Uk,
                 gContainer_type& dUk,
                 Vector<valT>& d2Uk,
                 std::vector<int>& ions_nearby,
                 bool triangle = false);

  /// Register @c Uat, @c dUat, and @c d2Uat in the walker buffer @p buf and release local storage.
  void registerData(ParticleSet& P, WFBufferType& buf) override;

  inline LogValue updateBuffer(ParticleSet& P, WFBufferType& buf, bool fromscratch = false) override
  {
    log_value_ = computeGL(P.G, P.L);
    buf.forward(Bytes_in_WFBuffer);
    return log_value_;
  }

  inline void copyFromBuffer(ParticleSet& P, WFBufferType& buf) override
  {
    Uat.attachReference(buf.lendReference<valT>(Nelec), Nelec);
    dUat.attachReference(Nelec, Nelec_padded, buf.lendReference<valT>(Nelec_padded * OHMMS_DIM));
    d2Uat.attachReference(buf.lendReference<valT>(Nelec), Nelec);
    build_compact_list(P);
  }

  LogValue evaluateGL(const ParticleSet& P,
                      ParticleSet::ParticleGradient& G,
                      ParticleSet::ParticleLaplacian& L,
                      bool fromscratch = false) override
  { return log_value_ = computeGL(G, L); }

  /** Evaluate parameter derivatives @p dlogpsi and kinetic-energy derivatives @p dhpsioverpsi.
   * Contracts @c P.G on the fly in raw \f$ \gamma \f$-space and projects through each unique
   * functor's @c ConstraintMatrix once at the end.
   */
  void evaluateDerivatives(ParticleSet& P,
                           const OptVariables& optvars,
                           Vector<ValueType>& dlogpsi,
                           Vector<ValueType>& dhpsioverpsi) override;

  /// Evaluate wavefunction-only parameter derivatives @p dlogpsi via raw \f$ \gamma \f$-space accumulation.
  void evaluateDerivativesWF(ParticleSet& P, const OptVariables& optvars, Vector<ValueType>& dlogpsi) override;

  /** Accumulate knot-weighted parameter derivatives for non-local PP quadrature into @p dhpsioverpsi.
   * Pre-filters active VP knots per ion, accumulates in raw \f$ \gamma \f$-space, and projects once per functor.
   */
  void evaluateWeightedDerivRatios(const VirtualParticleSet& VP,
                                   const OptVariables& optvars,
                                   const std::vector<ValueType>& weights,
                                   const std::vector<ValueType>& comp_ratios,
                                   Vector<ValueType>& dhpsioverpsi) override;

  /// Evaluate ionic gradient \f$ \nabla_{\mathbf{R}_{\text{isrc}}} \ln J_3 \f$ for ion @p isrc.
  GradType evalGradSource(ParticleSet& P, ParticleSet& source, int isrc) override;

  /// Evaluate ionic gradient plus ionic derivatives of electron gradients (@p grad_grad) and Laplacians (@p lapl_grad).
  GradType evalGradSource(ParticleSet& P,
                          ParticleSet& source,
                          int isrc,
                          TinyVector<ParticleSet::ParticleGradient, OHMMS_DIM>& grad_grad,
                          TinyVector<ParticleSet::ParticleLaplacian, OHMMS_DIM>& lapl_grad) override;

  /// Evaluate ratios and strain derivatives \f$ \partial_{\epsilon_{\mu\nu}} (J_3(\mathbf{R}_q)/J_3(\mathbf{R})) \f$ at VP knots.
  void evaluateStrainDerivRatios(const VirtualParticleSet& VP,
                                 const int mu,
                                 const int nu,
                                 std::vector<ValueType>& ratios,
                                 std::vector<ValueType>& dratios) override;

  /** Evaluate strain derivatives of \f$ \ln J_3 \f$, \f$ \nabla \ln J_3 \f$, and \f$ \nabla^2 \ln J_3 \f$.
   * Component (@p mu, @p nu) follows the SPOSet convention: positions map as \f$ r'_\nu = r_\nu + h r_\mu \f$.
   */
  ValueType evalStrainGrad(const ParticleSet& P,
                           const int mu,
                           const int nu,
                           ParticleSet::ParticleGradient& G,
                           ParticleSet::ParticleLaplacian& L) override;
};

extern template class JeeIOrbitalSoA<PolynomialFunctor3D>;

} // namespace qmcplusplus
#endif

//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Ken Esler, kpesler@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


/** @file
 * @brief Declaration of reciprocal-space one-body and two-body Jastrow factor (kSpaceJastrow).
 */
#ifndef QMCPLUSPLUS_LR_KSPACEJASTROW_H
#define QMCPLUSPLUS_LR_KSPACEJASTROW_H

#include <array>
#include <complex>
#include <iosfwd>
#include <memory>
#include <string>
#include <vector>
#include "OhmmsData/libxmldefs.h"
#include "QMCWaveFunctions/WaveFunctionComponent.h"

namespace qmcplusplus
{
/** @brief Symmetry-grouped reciprocal-space Jastrow coefficient.
 *
 * Maps a single optimizable coefficient @c c_G to a contiguous range
 * [@c first_index, @c last_index] of symmetry-equivalent G-vectors.
 */
template<typename T>
class kSpaceCoef
{
public:
  /// Coefficient value shared by all G-vectors in this symmetry group
  T c_G;
  /// First G-vector index belonging to this symmetry group (inclusive)
  int first_index;
  /// Last G-vector index belonging to this symmetry group (inclusive)
  int last_index;

  /// Broadcast @c c_G into the unpacked per-G-vector coefficient array
  inline void set(std::vector<T>& unpacked_coefs) const
  {
    for (int i = first_index; i <= last_index; i++)
      unpacked_coefs[i] = c_G;
  }
};

/** @ingroup WaveFunctionComponent
 * @brief Reciprocal-space (k-space) one-body and two-body Jastrow factor.
 *
 * Evaluates a long-range Jastrow factor in reciprocal space:
 * \f[
 *   \ln \Psi_k =
 *     \frac{1}{\Omega} \sum_{\mathbf{G} \in \mathcal{G}_1} \operatorname{Re}\!\left(c_{\mathbf{G}}^{(1)} \rho_{\mathbf{G}}^*\right)
 *   + \frac{1}{\Omega} \sum_{\mathbf{G} \in \mathcal{G}_2} c_{\mathbf{G}}^{(2)} |\rho_{\mathbf{G}}|^2,
 *   \qquad
 *   \rho_{\mathbf{G}} = \sum_{j=1}^{N_e} e^{i \mathbf{G} \cdot \mathbf{r}_j},
 * \f]
 * where \f$\mathcal{G}_1\f$ and \f$\mathcal{G}_2\f$ are time-reversal half-spaces of reciprocal
 * lattice vectors within the one-body and two-body cutoffs, respectively.
 *
 * Design notes:
 * - Self-contained: does not use electron-ion/electron-electron distance tables or ParticleSet::StructFact.
 * - Uses 1D separable phase factorization via stored integer Miller indices, requiring
 *   \f$O(N_G^{1/3})\f$ @c sincos evaluations and 2 complex multiplies per G-vector.
 * - Maintains \f$O(N_e + N_{G2})\f$ persistent state (@c one_body_uat_ and @c two_body_rhoG_),
 *   serialized in @c WFBufferType for \f$O(N_e + N_{G2})\f$ buffer restoration and single-pass
 *   @c evaluateGL / @c updateBuffer.
 */
class kSpaceJastrow : public WaveFunctionComponent, public OptimizableObject
{
public:
  /// Symmetry grouping mode for reciprocal lattice vectors
  enum SymmetryType
  {
    CRYSTAL,   ///< Group G-vectors equivalent by crystal ionic structure factor
    ISOTROPIC, ///< Group G-vectors with equal |G|^2
    NOSYMM     ///< Independent coefficient per G-vector
  };

private:
  using ComplexType     = std::complex<RealType>;
  using FullPrecPos     = TinyVector<FullPrecRealType, OHMMS_DIM>;
  using FullPrecComplex = std::complex<FullPrecRealType>;
  using GIndex          = TinyVector<int, OHMMS_DIM>;

  /// Number of target electrons
  int num_elecs_ = 0;
  /// Number of source ion species
  int num_ion_species_ = 0;

  /// Cartesian G-vectors for the one-body and two-body sums
  std::vector<PosType> one_body_Gvecs_;
  std::vector<PosType> two_body_Gvecs_;
  /// Integer Miller indices matching @c one_body_Gvecs_ and @c two_body_Gvecs_
  std::vector<GIndex> one_body_Gvec_indices_;
  std::vector<GIndex> two_body_Gvec_indices_;
  /// Maximum |Miller index| per axis for one-body and two-body G-vectors
  GIndex one_body_max_idx_;
  GIndex two_body_max_idx_;

  /// Symmetry-grouped optimizable coefficients
  std::vector<kSpaceCoef<ComplexType>> one_body_symm_coefs_;
  std::vector<kSpaceCoef<RealType>> two_body_symm_coefs_;

  /// Unpacked per-G-vector coefficients corresponding to @c one_body_Gvecs_ / @c two_body_Gvecs_
  std::vector<ComplexType> one_body_coefs_;
  std::vector<RealType> two_body_coefs_;

  /// Electronic two-body structure factor \f$\rho_{\mathbf{G}} = \sum_j e^{i\mathbf{G}\cdot\mathbf{r}_j}\f$
  std::vector<ComplexType> two_body_rhoG_;
  /// Per-electron cached one-body contribution \f$U_i^{(1)}\f$
  std::vector<RealType> one_body_uat_;

  /// 1D separable phase scratch tables for \f$O(N_G^{1/3})\f$ @c sincos evaluation
  std::array<std::vector<RealType>, OHMMS_DIM> phase_1d_;
  std::array<std::vector<ComplexType>, OHMMS_DIM> e2iphi_1d_;
  /// Scratch phase vectors for single-electron evaluations
  std::vector<ComplexType> one_body_e2iGr_;
  std::vector<ComplexType> two_body_e2iGr_new_;
  std::vector<ComplexType> two_body_e2iGr_old_;

  /// Proposed log-amplitude change cached by ratio/ratioGrad; applied by acceptMove, discarded by restore
  RealType pending_log_ratio_ = 0;
  /// Proposed one-body value for the active electron cached by ratio/ratioGrad
  RealType pending_j1_new_ = 0;

  /// Reference to the source ion ParticleSet
  const ParticleSet& ions_;
  /// XML coefficient prefix IDs for one-body and two-body parameters
  std::string one_body_id_;
  std::string two_body_id_;
  /// Volume normalization prefactor \f$1/\Omega\f$
  RealType prefactor_ = 0;

  /// Maps each G-vector index to its local optimizable variable index in @c myVars
  std::vector<int> two_body_var_map_;
  std::vector<int> one_body_var_map_;

  /// Enumerate half-space G-vectors within @p kcut (optionally filtered by nonzero ionic structure factor)
  void setupGvecs(RealType kcut,
                  std::vector<PosType>& Gvecs,
                  std::vector<GIndex>& Gvec_indices,
                  GIndex& max_idx,
                  bool use_struct_fact);

  /// Resize the 1D separable phase scratch tables to cover both one-body and two-body index bounds
  void resizePhaseTables();

  /// Compute \f$e^{i\mathbf{G}_m \cdot \mathbf{r}}\f$ for all G-vectors using 1D separable phase tables
  void evalPhases(const PosType& r,
                  const std::vector<GIndex>& Gvec_indices,
                  const GIndex& max_idx,
                  std::vector<ComplexType>& e2iGr);

  /// Sort G-vectors and Miller indices in lockstep into symmetry groups
  template<typename T>
  void sortGvecs(std::vector<PosType>& Gvecs,
                 std::vector<GIndex>& Gvec_indices,
                 std::vector<kSpaceCoef<T>>& coefs,
                 SymmetryType symm);

  /// Compute the Cartesian G-vector in full (double) precision from integer Miller indices
  FullPrecPos computeGvecFullPrec(const GIndex& idx) const;

  /// Compute the per-species ionic structure factor at wavevector @p vec_G in full (double) precision
  void structureFactor(const FullPrecPos& vec_G, std::vector<FullPrecComplex>& rho_G) const;

  /// Copy all internal configuration and state from @p old (used by makeClone)
  void copyFrom(const kSpaceJastrow& old);

public:
  kSpaceJastrow(const ParticleSet& ions,
                ParticleSet& elecs,
                SymmetryType one_body_symm,
                RealType one_body_cutoff,
                std::string one_body_id,
                bool one_body_spin,
                SymmetryType two_body_symm,
                RealType two_body_cutoff,
                std::string two_body_id,
                bool two_body_spin);

  explicit kSpaceJastrow(const ParticleSet& ions);

  /// Set symmetry-grouped one-body (real/imag pairs) and two-body (real) coefficients
  void setCoefficients(std::vector<RealType>& one_body_coefs, std::vector<RealType>& two_body_coefs);

  std::string getClassName() const override { return "kSpaceJastrow"; }
  bool isOptimizable() const override { return true; }
  void checkOutVariables(const OptVariables& active) override;
  void extractOptimizableObjectRefs(UniqueOptObjRefs& opt_obj_refs) override { opt_obj_refs.push_back(*this); }
  void checkInVariablesExclusive(OptVariables& active) final;
  void resetParametersExclusive(const OptVariables& active) final;

  LogValue evaluateLog(const ParticleSet& P,
                       ParticleSet::ParticleGradient& G,
                       ParticleSet::ParticleLaplacian& L) override;

  LogValue evaluateGL(const ParticleSet& P,
                      ParticleSet::ParticleGradient& G,
                      ParticleSet::ParticleLaplacian& L,
                      bool fromscratch = false) override;

  PsiValue ratio(ParticleSet& P, int iat) override;
  GradType evalGrad(ParticleSet& P, int iat) override;
  PsiValue ratioGrad(ParticleSet& P, int iat, GradType& grad_iat) override;

  void restore(int iat) override;
  void acceptMove(ParticleSet& P, int iat, bool safe_to_delay = false) override;

  /// Register persistent state (@c two_body_rhoG_ and @c one_body_uat_) in the walker buffer
  void registerData(ParticleSet& P, WFBufferType& buf) override;
  /// Evaluate G/L and write persistent state to the walker buffer
  LogValue updateBuffer(ParticleSet& P, WFBufferType& buf, bool fromscratch = false) override;
  /// Restore persistent state from the walker buffer in \f$O(N_e + N_{G2})\f$
  void copyFromBuffer(ParticleSet& P, WFBufferType& buf) override;

  /// Process XML input (no-op; configured via kSpaceJastrowBuilder)
  bool put(xmlNodePtr cur);
  /// Print unpacked one-body G-vectors and coefficients
  void printOneBody(std::ostream& os);
  /// Print unpacked two-body G-vectors and coefficients
  void printTwoBody(std::ostream& os);

  std::unique_ptr<WaveFunctionComponent> makeClone(ParticleSet& tqp) const override;

  void evaluateDerivatives(ParticleSet& P,
                           const OptVariables& active,
                           Vector<ValueType>& dlogpsi,
                           Vector<ValueType>& dhpsioverpsi) override;

  void evaluateDerivativesWF(ParticleSet& P, const OptVariables& active, Vector<ValueType>& dlogpsi) override;

  void evaluateRatios(const VirtualParticleSet& VP, std::vector<ValueType>& ratios) override;
  void evaluateRatiosAlltoOne(ParticleSet& P, std::vector<ValueType>& ratios) override;
};
} // namespace qmcplusplus
#endif

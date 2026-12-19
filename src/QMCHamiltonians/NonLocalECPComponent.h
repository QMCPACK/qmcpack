//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Ken Esler, kpesler@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Jaron T. Krogel, krogeljt@ornl.gov, Oak Ridge National Laboratory
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#ifndef QMCPLUSPLUS_NONLOCAL_ECPOTENTIAL_COMPONENT_H
#define QMCPLUSPLUS_NONLOCAL_ECPOTENTIAL_COMPONENT_H

#include "type_traits/OptionalRef.hpp"
#include "QMCHamiltonians/RandomRotationMatrix.h"
#include <array>
#include <ResourceCollection.h>
#include <TrialWaveFunction.h>
#include "Numerics/OneDimGridBase.h"
#include "Numerics/OneDimGridFunctor.h"
#include "Numerics/OneDimLinearSpline.h"
#include "Numerics/OneDimCubicSpline.h"
#include "NLPPJob.h"
#include "NonLocalData.h"

namespace qmcplusplus
{
namespace testing
{
class TestNonLocalECPotential;
}

/** Contains a set of radial grid potentials around a center.
*/
class NonLocalECPComponent : public QMCTraits
{
private:
  using SpherGridType       = std::vector<PosType>;
  using GridType            = OneDimGridBase<RealType>;
  using RadialPotentialType = OneDimCubicSpline<RealType>;

  /** For fast derivative evaluation
   */
  using ValueMatrix = SPOSet::ValueMatrix;
  using GradMatrix  = SPOSet::GradMatrix;

  ///Non Local part: angular momentum, potential and grid
  int lmax;
  ///the number of non-local channels
  int nchannel;
  ///the number of nknot
  int nknot;
  ///Maximum cutoff the non-local pseudopotential
  RealType Rmax;
  ///Angular momentum map
  aligned_vector<int> angpp_m;
  ///Weight of the angular momentum
  aligned_vector<RealType> wgt_angpp_m;
  /// Lfactor1[l]=(2*l+1)/(l+1)
  RealType Lfactor1[8];
  /// Lfactor1[l]=(l)/(l+1)
  RealType Lfactor2[8];
  ///Non-Local part of the pseudo-potential
  std::vector<RadialPotentialType*> nlpp_m;
  ///fixed Spherical Grid for species
  SpherGridType sgridxyz_m;
  ///randomized spherical grid
  SpherGridType rrotsgrid_m;
  ///weight of the spherical grid
  std::vector<RealType> sgridweight_m;
  ///Working arrays
  std::vector<ValueType> wvec;

  //Position delta for virtual moves.
  std::vector<PosType> deltaV_;
  //Array for P_l[cos(theta)].
  std::vector<RealType> lpol;
  //Array for P'_l[cos(theta)]
  std::vector<RealType> dlpol;
  //Array for v_l(r).
  std::vector<RealType> vrad;
  //Array for (2l+1)*v'_l(r)/r.
  std::vector<RealType> dvrad;
  //$\Psi(...q...)/\Psi(...r...)$ for all quadrature points q.
  std::vector<ValueType> psiratio;
  //$\Psi(...q...)/\Psi(...r...)$ for all quadrature points q. Using the determinant part of Psi.
  std::vector<ValueType> psiratio_det;
  //$\nabla \Psi(...q...)/\Psi(...r...)$ for all quadrature points q.
  //  $\nabla$ is w.r.t. the electron coordinates involved in the quadrature.
  std::vector<PosType> gradpsiratio;
  //This stores gradient of v(r):
  std::vector<PosType> vgrad;
  //This stores the gradient of the cos(theta) term in force expression.
  std::vector<PosType> cosgrad;
  //This stores grad psi/psi - dot(u,grad psi)
  std::vector<PosType> wfngrad;
  //This stores potential contribution per knot:
  std::vector<RealType> knot_pots_;

  /// scratch spaces used by evaluateValueAndDerivatives
  Matrix<ValueType> dratio;
  Vector<ValueType> dlogpsi_vp;

  // For Pulay correction to the force
  std::vector<RealType> WarpNorm;
  ParticleSet::ParticleGradient dG;
  ParticleSet::ParticleLaplacian dL;
  /// First index is knot, second is electron
  Matrix<PosType> Gnew;
  ///The gradient of the wave function w.r.t. the ion position
  ParticleSet::ParticleGradient Gion;

  /// Can disable grid randomization for testing
  bool do_randomize_grid_;

  /// build QP position deltas from the reference electron using internally stored random grid points
  void buildQuadraturePointDeltaPositions(RealType r, const PosType& dr, std::vector<PosType>& deltaV) const;

  void calculateKnotPartialProduct(RealType r, const PosType& dr, std::vector<RealType>& knot_prods);

  /// build QP position deltas and partial product of potentials
  void buildQuadraturePointDeltaPosAndPartialPotential(RealType r,
                                                       const PosType& dr,
                                                       std::vector<PosType>& deltaV,
                                                       std::vector<RealType>& knot_prods);

  /** finalize the calculation of $\frac{V\Psi_T}{\Psi_T}$
   */
  RealType calculatePotential(std::vector<RealType>& knot_pots, bool use_TMDLA) const;

  /** contribute local non-local move data
   * @param iel reference electron id.
   * @param Txy nonlocal move data.
   */
  void contributeTxy(int iel, std::vector<NonLocalData>& Txy) const;

public:
  NonLocalECPComponent();

  /// Make a copy but have it associated with pset instead of nl_ecpc's pset
  NonLocalECPComponent(const NonLocalECPComponent& nl_ecpc, const ParticleSet& pset);

  ~NonLocalECPComponent();

  ///add a new Non Local component
  void add(int l, RadialPotentialType* pp);

  ///add knots to the spherical grid
  void addknot(const PosType& xyz, RealType weight)
  {
    sgridxyz_m.push_back(xyz);
    sgridweight_m.push_back(weight);
  }

  void set_randomize_grid(bool do_randomize_grid_);

  void resize_warrays(int n, int m, int l);

  void rotateQuadratureGrid(const TensorType& rmat);

  /** @brief Evaluate the nonlocal pp contribution via randomized quadrature grid
   * to total energy from ion "iat" and electron "iel".
   *
   * @param W electron particle set.
   * @param iat index of ion.
   * @param Psi trial wave function object
   * @param iel index of electron
   * @param r the distance between ion iat and electron iel.
   * @param dr displacement from ion iat to electron iel.
   * @param tmove_xy when has_value, compute and collect Txy for the given electron ion pair.
   * @param use_DLA if ture, use determinant localization approximation (DLA).
   *
   * @return RealType Contribution to $\frac{V\Psi_T}{\Psi_T}$ from ion iat and electron iel.
   */
  RealType evaluateOne(ParticleSet& W,
                       const OptionalRef<VirtualParticleSet> vp,
                       int iat,
                       TrialWaveFunction& Psi,
                       int iel,
                       RealType r,
                       const PosType& dr,
                       const OptionalRef<std::vector<NonLocalData>> tmove_xy,
                       bool use_DLA);

  /** @brief Evaluate the nonlocal pp contribution via randomized quadrature grid
   * to total energy from ion "iat" and electron "iel" for a batch of walkers.
   *
   * @param ecp_component_list a list of ECP components
   * @param p_list a list of electron particle set.
   * @param psi_list a list of trial wave function object
   * @param joblist a list of ion-electron pairs
   * @param pairpots a list of contribution to $\frac{V\Psi_T}{\Psi_T}$ from ion iat and electron iel.
   * @param tmove_xy_all_list if not empty, calculate and accumulate Txy.
   * @param use_DLA if ture, use determinant localization approximation (DLA).
   *
   * Note: ecp_component_list allows including different NLPP component for different walkers.
   * electrons in iel_list must be of the same group (spin)
   */
  static void mw_evaluateOne(const RefVectorWithLeader<NonLocalECPComponent>& ecp_component_list,
                             const RefVectorWithLeader<ParticleSet>& p_list,
                             const RefVectorWithLeader<VirtualParticleSet>& vp_list,
                             const RefVectorWithLeader<TrialWaveFunction>& psi_list,
                             const RefVector<const NLPPJob<RealType>>& joblist,
                             std::vector<RealType>& pairpots,
                             const RefVector<std::vector<NonLocalData>>& tmove_xy_all_list,
                             ResourceCollection& collection,
                             bool use_DLA);

  /** @brief Evaluate the nonlocal pp contribution via randomized quadrature grid
   * to total energy from ion "iat" and electron "iel".
   *
   * @param W electron particle set.
   * @param iat index of ion.
   * @param Psi trial wave function object
   * @param iel index of electron
   * @param r the distance between ion iat and electron iel.
   * @param dr displacement from ion iat to electron iel.
   * @param force_iat 3d vector for Hellman-Feynman contribution.  This gets modified.
   *
   * @return RealType Contribution to $\frac{V\Psi_T}{\Psi_T}$ from ion iat and electron iel.
   */
  RealType evaluateOneWithForces(ParticleSet& W,
                                 const OptionalRef<VirtualParticleSet> vp,
                                 int iat,
                                 TrialWaveFunction& Psi,
                                 int iel,
                                 RealType r,
                                 const PosType& dr,
                                 PosType& force_iat);

  /** @brief Evaluate the nonlocal pp energy, Hellman-Feynman force, and "Pulay" force contribution
   * via randomized quadrature grid from ion "iat" and electron "iel".
   *
   * @param W electron particle set.
   * @param ions ion particle set.
   * @param iat index of ion.
   * @param Psi trial wave function object
   * @param iel index of electron
   * @param r the distance between ion iat and electron iel.
   * @param dr displacement from ion iat to electron iel.
   * @param force_iat 3d vector for Hellman-Feynman contribution.  This gets modified.
   * @param pulay_terms Nion x 3 object, holding a contribution for each ionic gradient from \Psi_T.
   *
   * @return RealType Contribution to $\frac{V\Psi_T}{\Psi_T}$ from ion iat and electron iel.
   */
  RealType evaluateOneWithForces(ParticleSet& W,
                                 const OptionalRef<VirtualParticleSet> vp,
                                 ParticleSet& ions,
                                 int iat,
                                 TrialWaveFunction& Psi,
                                 int iel,
                                 RealType r,
                                 const PosType& dr,
                                 PosType& force_iat,
                                 ParticleSet::ParticlePos& pulay_terms);

  // This function needs to be updated to SoA. myTableIndex is introduced temporarily.
  RealType evaluateValueAndDerivatives(ParticleSet& P,
                                       const OptionalRef<VirtualParticleSet> vp,
                                       int iat,
                                       TrialWaveFunction& psi,
                                       int iel,
                                       RealType r,
                                       const PosType& dr,
                                       const OptVariables& optvars,
                                       const Vector<ValueType>& dlogpsi,
                                       Vector<ValueType>& dhpsioverpsi);

  /** 
   * @brief Evaluate contribution to B of election iel and ion iat.  Filippi scheme for computing fast derivatives.
   *        Sum over ions and electrons occurs at the NonLocalECPotential level.  

   * @param[in] P, target particle set (electrons)
   * @param[in] iat, ion ID
   * @param[in] psi, Trial Wavefunction wrapper for fast derivatives.
   * @param[in] iel, electron ID
   * @param[in] r, distance between iat and iel. 
   * @param[in] dr, displacement vector between iat and iel. 
   * @param[in,out] B. Adds the contribution of iel and iat to the B matrix. Dimensions:  [group][particle][orb] 
   * @return Void
   */
  void evaluateOneBodyOpMatrixContribution(ParticleSet& P,
                                           const int iat,
                                           const TWFFastDerivWrapper& psi,
                                           const int iel,
                                           const RealType r,
                                           const PosType& dr,
                                           std::vector<ValueMatrix>& B);

  /** 
   * @brief Evaluate contribution to dB/dR of election iel and ion iat.  Filippi scheme for computing fast derivatives.
   *        Sum over ions and electrons occurs at the NonLocalECPotential level.  

   * @param[in] P, target particle set (electrons)
   * @param[in] source, ion particle set
   * @param[in] iat, ion ID
   * @param[in] iat_src, this is the ion ID w.r.t. which the ion derivatives are taken.  NOT ALWAYS EQUAL TO IAT
   * @param[in] psi, Trial Wavefunction wrapper for fast derivatives.
   * @param[in] iel, electron ID
   * @param[in] r, distance between iat and iel. 
   * @param[in] dr, displacement vector between iat and iel. 
   * @param[in,out] dB. Adds the contribution of iel and iat to the dB/dR_iat_src matrix. Dimension [xyz_component][group][particle][orb]   
   * @return Void
   */
  void evaluateOneBodyOpMatrixdRContribution(ParticleSet& P,
                                             ParticleSet& source,
                                             const int iat,
                                             const int iat_src,
                                             const TWFFastDerivWrapper& psi,
                                             const int iel,
                                             const RealType r,
                                             const PosType& dr,
                                             std::vector<std::vector<ValueMatrix>>& dB);

  /**
   * @brief Evaluate the strain derivative contribution to B of electron iel and ion iat, all (mu,nu) at once.
   *
   * Everything that does not depend on (mu,nu) (moving the electron to each quadrature point, orbital
   * values and gradients, the Jastrow gradient and the virtual-move set-up) is done once.
   *
   * @param[in] P target particle set (electrons)
   * @param[in] vp virtual particle set used for the Jastrow strain ratios
   * @param[in] iat ion ID
   * @param[in] psi TrialWaveFunction wrapper for fast derivatives
   * @param[in] iel electron ID
   * @param[in] r distance between ion iat and electron iel
   * @param[in] dr displacement vector from ion iat to electron iel
   * @param[in,out] Bstrain adds the contribution of iel and iat to the strain derivative of the B matrix,
   *                indexed [mu * OHMMS_DIM + nu][group]
   */
  void evaluateOneBodyOpMatrixStrainContributions(ParticleSet& P,
                                                  VirtualParticleSet& vp,
                                                  const int iat,
                                                  const TWFFastDerivWrapper& psi,
                                                  const int iel,
                                                  const RealType r,
                                                  const PosType& dr,
                                                  std::array<std::vector<ValueMatrix>, OHMMS_DIM * OHMMS_DIM>& Bstrain,
                                                  const ValueMatrix* phi_pre = nullptr,
                                                  const GradMatrix* grad_pre = nullptr,
                                                  int pre_row                = 0);

  /// append the quadrature points of electron iel about the ion at displacement dr (|dr| = r) to positions
  void appendQuadraturePositions(const ParticleSet& W,
                                 int iel,
                                 RealType r,
                                 const PosType& dr,
                                 std::vector<PosType>& positions);
  void print(std::ostream& os);

  inline void setRmax(int rmax) { Rmax = rmax; }
  inline RealType getRmax() const { return Rmax; }
  inline int getNknot() const { return nknot; }
  inline void setLmax(int Lmax) { lmax = Lmax; }
  inline int getLmax() const { return lmax; }

  // copy sgridxyz_m to rrotsgrid_m without rotation. For testing only.
  friend void copyGridUnrotatedForTest(NonLocalECPComponent& nlpp);

  friend struct ECPComponentBuilder;
  // a lazy temporal solution
  friend class NonLocalECPotential_CUDA;

  // for testing
  friend class testing::TestNonLocalECPotential;
};


} // namespace qmcplusplus
#endif

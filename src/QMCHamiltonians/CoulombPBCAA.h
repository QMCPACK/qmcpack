//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2025 QMCPACK developers.
//
// File developed by: Ken Esler, kpesler@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Jaron T. Krogel, krogeljt@ornl.gov, Oak Ridge National Laboratory
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//                    Peter W. Doak, doakpw@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#ifndef QMCPLUSPLUS_COULOMBPBCAA_H
#define QMCPLUSPLUS_COULOMBPBCAA_H
#include <optional>
#include <ResourceHandle.h>
#include "QMCHamiltonians/OperatorBase.h"
#include "QMCHamiltonians/ForceBase.h"
#include "LongRange/LRCoulombSingleton.h"
#include "Particle/DistanceTable.h"
#include "OhmmsPETE/SymTensor.h"
namespace qmcplusplus
{

template<class T>
class OneDimCubicSplineLinearGrid;

/** @ingroup hamiltonian
 *\brief Calculates the AA Coulomb potential using PBCs
 *
 */
struct CoulombPBCAA : public OperatorDependsOnlyOnParticleSet, public ForceBase
{
  using LRHandlerType  = LRCoulombSingleton::LRHandlerType;
  using GridType       = LRCoulombSingleton::GridType;
  using RadFunctorType = LRCoulombSingleton::RadFunctorType;
  using mRealType      = LRHandlerType::mRealType;
  using OffloadSpline  = OneDimCubicSplineLinearGrid<LRCoulombSingleton::pRealType>;
#ifndef MIXED_PRECISION
  using OffloadSplineFP32 = OneDimCubicSplineLinearGrid<float>;
#endif

  /// energy-optimized long range handle
  std::shared_ptr<const LRHandlerType> lr_aa_;
  /// energy-optimized short range pair potential
  std::shared_ptr<const RadFunctorType> rVs;
  /// the same as rVs but can be used inside OpenMP offload regions
  std::shared_ptr<const OffloadSpline> rVs_offload;
#ifndef MIXED_PRECISION
  /// FP32 version of rVs_offload for OpenMP offload regions
  std::shared_ptr<const OffloadSplineFP32> rVs_offload_fp32;
#endif
  /// force-optimized long range handle
  std::shared_ptr<const LRHandlerType> dAA;
  /// force-optimized short range pair potential
  std::shared_ptr<const RadFunctorType> rVsforce;

  bool is_active;
  bool FirstTime;
  int SourceID;
  int NumSpecies;
  int ChargeAttribIndx;
  int MemberAttribIndx;
  int NumCenters;
  Return_t myConst;
  ///cutoff radius of the short-range part
  RealType myRcut;
  std::string PtclRefName;

  std::vector<RealType> Zat, Zspec;
  std::shared_ptr<Vector<RealType, OffloadPinnedAllocator<RealType>>> Zat_offload;
#ifndef MIXED_PRECISION
  std::shared_ptr<Vector<float, OffloadPinnedAllocator<float>>> Zat_offload_fp32;
#endif

  std::vector<int> NofSpecies;
  std::vector<int> SpeciesID;

  Matrix<RealType> SR2;
  Vector<RealType> dSR;
  Vector<ComplexType> del_eikr;
  /// Flag for whether to compute forces or not
  bool ComputeForces;
  /// Flag for whether to use quasi-2D Ewald
  const bool quasi2d;


  /// setup-time geometry metadata cached for evalConsts() in quasi-2D mode
  const mRealType wigner_seitz_radius_;
  const std::vector<int> k_shell_;

  /** Pointer to the source (ion) ParticleSet when !is_active; nullptr for active (electron-electron) instances.
   *  Kept as a live pointer so ion-ion stress/trace evaluation sees any ion or lattice updates.
   */
  ParticleSet* Ps;

  /// cached ion-ion stress tensor (only used when !is_active) and the state it was computed for
  SymTensor<RealType, OHMMS_DIM> ion_stress_cache_;
  ParticleSet::ParticlePos ion_stress_cache_R_;
  Tensor<RealType, OHMMS_DIM> ion_stress_cache_lattice_;
  bool ion_stress_cache_valid_ = false;

  /** constructor
   *  Sadly there is significant conditional behavior here
   *  the constructor does the operator calculation for the static
   *  and only for active==true are most of the methods other than
   *  nops.
   *
   *  Consistent side effects
   *  * local copies of most of of pset refs basic properties
   *    input psets will not be checked for consistency later!
   *  *
   *  Conditional side effects include
   *  When ComputeForces == true
   *  * turnOnPerParticleSK for ref
   *  * updateSource(ref)
   *  When is_activate == false
   *
   */
  CoulombPBCAA(ParticleSet& ref,
               bool active,
               bool computeForces,
               bool use_offload,
               size_t offload_dist_rows          = 64,
               std::optional<bool> use_fp32_dist = std::nullopt);

  ~CoulombPBCAA() override;

  std::string getClassName() const override { return "CoulombPBCAA"; }

  /** evaluate just one walker
   *
   *  This is still called for batch AA IonIon
   *  we later need to make sure for Ions that we assign from value_
   *  to the v_samples in multi walker reference.
   *  AA IonIon evaluation.
   */
  Return_t evaluate(ParticleSet& P) override;

  void mw_evaluate(const RefVectorWithLeader<OperatorBase>& o_list,
                   const RefVectorWithLeader<ParticleSet>& p_list) const override;

  /**
   * Evaluate the contribution of this component of multiple walkers per particle reporting
   * to registered listeners from Estimators.
   */
  void mw_evaluatePerParticle(const RefVectorWithLeader<OperatorBase>& o_list,
                              const RefVectorWithLeader<ParticleSet>& p_list,
                              const std::vector<ListenerVector<RealType>>& listeners,
                              const std::vector<ListenerVector<RealType>>& ion_listeners) const override;

  void evaluateIonDerivs(ParticleSet& P,
                         ParticleSet& ions,
                         TrialWaveFunction& psi,
                         ParticleSet::ParticlePos& hf_terms,
                         ParticleSet::ParticlePos& pulay_terms) override;

  /** evaluate the full Coulomb AA stress tensor contribution */
  SymTensor<RealType, OHMMS_DIM> evaluateStressTensor(ParticleSet& P);

  /** evaluate direct stress derivative component dH/de_{mu,nu} */
  void evaluateStressDerivs(ParticleSet& P,
                            const int mu,
                            const int nu,
                            TrialWaveFunction& psi,
                            ValueType& hf_term,
                            ValueType& pulay_term) override;

  /** all (mu,nu) components at once; the ion-ion tensor is cached while ions and lattice are unchanged */
  void evaluateStressDerivsTensor(ParticleSet& P,
                                  TrialWaveFunction& psi,
                                  Tensor<RealType, OHMMS_DIM>& hf_term,
                                  Tensor<RealType, OHMMS_DIM>& pulay_term) override;

  /**
   *  calls  eval(LR|SR){withForces} and updates eS and eL updates new_value_
   *  new_value_ doesn't seem to ever be used anywhere
   */
  void updateSource(ParticleSet& s) override;

  /** Do nothing */
  bool put(xmlNodePtr cur) override { return true; }

  bool get(std::ostream& os) const override
  {
    os << "CoulombPBCAA potential: " << PtclRefName;
    return true;
  }

  std::unique_ptr<OperatorBase> makeClone(ParticleSet& qp) const override;


  Return_t evalSR(const ParticleSet& P) const;

  static std::vector<Return_t> mw_evalSR_offload(const RefVectorWithLeader<OperatorBase>& o_list,
                                                 const RefVectorWithLeader<ParticleSet>& p_list);

  Return_t evalLR(const ParticleSet& P) const;
  Return_t evalSRwithForces(ParticleSet& P);
  Return_t evalLRwithForces(ParticleSet& P);
  Return_t evalConsts(bool report = true);

  void addObservables(PropertySetType& plist, BufferType& collectables) override;

  void setObservables(PropertySetType& plist) override
  {
    OperatorBase::setObservables(plist);
    if (ComputeForces)
      setObservablesF(plist);
  }

  void setParticlePropertyList(PropertySetType& plist, int offset) override
  {
    OperatorBase::setParticlePropertyList(plist, offset);
    if (ComputeForces)
      setParticleSetF(plist, offset);
  }

  /** initialize a shared resource and hand it to a collection
   */
  void createResource(ResourceCollection& collection, bool has_per_particle_listener = false) const override;

  /** acquire a shared resource from a collection
   */
  void acquireResource(ResourceCollection& collection, const RefVectorWithLeader<OperatorBase>& o_list) const override;

  /** return a shared resource to a collection
   */
  void releaseResource(ResourceCollection& collection, const RefVectorWithLeader<OperatorBase>& o_list) const override;

  RealType get_madelung_constant() const { return madelung_constant_; }

private:
  RealType madelung_constant_;

  /// if true use offload
  const bool use_offload_;
  /// if true use FP32 distance buffer and eval in offload SR evaluation
  const bool use_fp32_dist_;
  /// number of AA distance rows evaluated per chunk in multi-walker offload short-range evaluation
  const size_t offload_dist_rows_;
  /// AA table ID
  const int d_aa_ID;
  /// Timer for long range
  NewTimer& evalLR_timer_;
  /// Timer for long range
  NewTimer& evalSR_timer_;
  /// Timer for offload part
  NewTimer& offload_timer_;

  /// multiwalker shared resource
  struct CoulombPBCAAMultiWalkerResource;
  ResourceHandle<CoulombPBCAAMultiWalkerResource> mw_res_handle_;

  /** constructor code factored out
   */
  void initBreakup(ParticleSet& ref_pset);

  /** initialize everything for a static particle set
   *  for static particle set hamiltonians no significant calculation
   *  is done after this.
   */
  void inactiveInitialization(ParticleSet& ref);

  /** Compute the const part of the per particle coulomb self interaction potential.
   *  \param[out]  pp_consts   constant values for the particles self interaction
   */
  void evalPerParticleConsts(Vector<RealType>& pp_consts) const;

  /** Currently mostly copy paste of mw_evalSR_offload
   *  but would require branching in OFFLOAD section
   *  does additional data movement
   */
  static Matrix<CoulombPBCAA::Return_t> mw_evalSRPerParticle_offload(const RefVectorWithLeader<OperatorBase>& o_list,
                                                                     const RefVectorWithLeader<ParticleSet>& p_list);

  static Matrix<CoulombPBCAA::RealType> mw_evalSRPerParticle(const RefVectorWithLeader<OperatorBase>& o_list,
                                                             const RefVectorWithLeader<ParticleSet>& p_list);
};

} // namespace qmcplusplus
#endif

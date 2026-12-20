//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2026 QMCPACK developers.
//
// File developed by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//////////////////////////////////////////////////////////////////////////////////////

#ifndef QMCPLUSPLUS_MULTISLATERDET_ADJOINT_H
#define QMCPLUSPLUS_MULTISLATERDET_ADJOINT_H

#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "Configuration.h"
#include "QMCWaveFunctions/Fermion/MultiSlaterDetBase.h"
#include "QMCWaveFunctions/Fermion/MultiDiracDeterminantAdjoint.h"
#include "Utilities/TimerManager.h"

namespace qmcplusplus
{
/** CPU-only Multi-Slater Determinant using precomputed cross-spin coefficients (C_otherDs)
 *  and the Filippi-Assaraf-Moroni (2016) adjoint/cofactor linear-functional algorithm
 *  backed by ExcitationTree.
 *
 *  @par WaveFunctionComponent contract
 *  - evaluateLog() and updateBuffer() prepare C_otherDs and build the adjoint for all
 *    spin groups.
 *  - Callers must invoke prepareGroup(P, ig) before particle-by-particle moves or
 *    virtual-particle ratio evaluations on group ig (including after copyFromBuffer()
 *    or when switching spin groups), matching MultiSlaterDetTableMethod.
 *  - Proposed moves have zero side effects and restore() is a no-op; acceptMove()
 *    commits the rank-1 update and rebuilds the active group's ratios and adjoint.
 *  - CI/CSF kinetic+drift derivatives (evaluateDerivatives) and weighted NLPP
 *    derivatives (evaluateWeightedDerivRatios) follow Assaraf-Moroni-Filippi (2017)
 *    via single-pass forward tangents on ExcitationTree.
 */
class MultiSlaterDetAdjoint : public MultiSlaterDetBase
{
public:
  using ValueVector = OrbitalSetTraits<ValueType>::ValueVector;

  MultiSlaterDetAdjoint(ParticleSet& targetPtcl,
                        std::vector<std::unique_ptr<MultiDiracDeterminantAdjoint>>&& dets);
  ~MultiSlaterDetAdjoint() override = default;

  void initialize(std::shared_ptr<const std::vector<std::vector<size_t>>> C2node_in,
                  std::shared_ptr<std::vector<ValueType>> C_in,
                  std::shared_ptr<OptVariables> myVars_in   = nullptr,
                  std::shared_ptr<CSFData> csf_data_in      = nullptr,
                  bool optimizable                          = false,
                  bool ci_optimizable                       = false);

  std::string getClassName() const override { return "MultiSlaterDetAdjoint"; }
  void extractOptimizableObjectRefs(UniqueOptObjRefs& opt_obj_refs) override;
  void checkOutVariables(const OptVariables& active) override;
  void buildOptVariables();

  void calcIndividualDetRatios(Vector<ValueType>& ratios) override;

  const MultiDiracDeterminantAdjoint& getDet(int i) const { return *Dets[i]; }
  int getDetSize() const { return static_cast<int>(Dets.size()); }
  std::vector<TWFFastDerivWrapper::MultiDiracDetView> getMultiDiracDetViews() const override;

  LogValue evaluateLog(const ParticleSet& P, LogGL& log_gl) override;

  void prepareGroup(ParticleSet& P, int ig) override;

  GradType evalGrad(ParticleSet& P, int iat) override;
  GradType evalGradWithSpin(ParticleSet& P, int iat, ComplexType& spingrad) override;

  void mw_evalGradWithSpin(const RefVectorWithLeader<WaveFunctionComponent>& wfc_list,
                           const RefVectorWithLeader<ParticleSet>& p_list,
                           int iat,
                           std::vector<GradType>& grad_now,
                           std::vector<ComplexType>& spingrad_now) const override
  {
    mw_evalGradWithSpin_serialized(wfc_list, p_list, iat, grad_now, spingrad_now);
  }

  PsiValue ratio(ParticleSet& P, int iat) override;
  PsiValue ratioGrad(ParticleSet& P, int iat, GradType& grad_iat) override;
  PsiValue ratioGradWithSpin(ParticleSet& P, int iat, GradType& grad_iat, ComplexType& spingrad_iat) override;

  void mw_ratioGradWithSpin(const RefVectorWithLeader<WaveFunctionComponent>& wfc_list,
                            const RefVectorWithLeader<ParticleSet>& p_list,
                            int iat,
                            std::vector<PsiValue>& ratios,
                            std::vector<GradType>& grad_new,
                            std::vector<ComplexType>& spingrad_new) const override
  {
    mw_ratioGradWithSpin_serialized(wfc_list, p_list, iat, ratios, grad_new, spingrad_new);
  }

  void evaluateRatios(const VirtualParticleSet& VP, std::vector<ValueType>& ratios) override;
  void evaluateSpinorRatios(const VirtualParticleSet& VP,
                            const std::pair<ValueVector, ValueVector>& spinor_multiplier,
                            std::vector<ValueType>& ratios) override;

  void mw_evaluateSpinorRatios(const RefVectorWithLeader<WaveFunctionComponent>& wfc_list,
                               const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
                               const RefVector<std::pair<ValueVector, ValueVector>>& spinor_multiplier_list,
                               std::vector<std::vector<ValueType>>& ratios) const override
  {
    mw_evaluateSpinorRatios_serialized(wfc_list, vp_list, spinor_multiplier_list, ratios);
  }

  void acceptMove(ParticleSet& P, int iat, bool safe_to_delay = false) override;
  void restore(int iat) override;

  void registerData(ParticleSet& P, WFBufferType& buf) override;
  LogValue updateBuffer(ParticleSet& P, LogGL& log_gl, WFBufferType& buf, bool fromscratch = false) override;
  void copyFromBuffer(ParticleSet& P, WFBufferType& buf) override;

  std::unique_ptr<WaveFunctionComponent> makeClone(ParticleSet& tqp) const override;

  void evaluateDerivatives(ParticleSet& P,
                           const LogGL& log_gl,
                           const OptVariables& optvars,
                           Vector<ValueType>& dlogpsi,
                           Vector<ValueType>& dhpsioverpsi) override;

  void evaluateDerivativesWF(ParticleSet& P, const OptVariables& optvars, Vector<ValueType>& dlogpsi) override;

  void evaluateWeightedDerivRatios(const VirtualParticleSet& VP,
                                   const OptVariables& optvars,
                                   const std::vector<ValueType>& weights,
                                   const std::vector<ValueType>& comp_ratios,
                                   Vector<ValueType>& dhpsioverpsi) override;

  void registerTWFFastDerivWrapper(const ParticleSet& P, TWFFastDerivWrapper& twf) const override;

private:
  int getDetID(const int iat) const { return static_cast<int>(DetID[iat]); }
  void precomputeC_otherDs(int ig);
  LogValue evaluateVGLFromDets(const ParticleSet& P,
                               ParticleSet::ParticleGradient& g_tmp,
                               ParticleSet::ParticleLaplacian& l_tmp);
  void evaluateDerivativesMSD(Vector<ValueType>& dlogpsi,
                              const ValueVector* det_ratios_vp = nullptr,
                              unsigned vp_det_id               = 0,
                              ValueType vp_psi                 = ValueType(0)) const;
  void evaluateMultiDiracDeterminantDerivatives(ParticleSet& P,
                                                const LogGL& log_gl,
                                                const OptVariables& optvars,
                                                Vector<ValueType>& dlogpsi,
                                                Vector<ValueType>& dhpsioverpsi,
                                                const std::vector<Matrix<GradType>>& all_grads,
                                                const std::vector<Matrix<ValueType>>& all_lapls);
  void evaluateMultiDiracDeterminantDerivativesWF(ParticleSet& P,
                                                  const OptVariables& optvars,
                                                  Vector<ValueType>& dlogpsi);

  std::vector<std::unique_ptr<MultiDiracDeterminantAdjoint>> Dets;
  std::vector<size_t> DetID;
  bool Optimizable = false;

  // Precomputed cross-spin coefficients per spin group
  std::vector<ValueVector> C_otherDs;

  ParticleSet::ParticleGradient myG;
  ParticleSet::ParticleLaplacian myL;
  Vector<ValueType> dlogpsi_ref_;
  Vector<ValueType> dlogpsi_weighted_;
  ValueVector det_ratios_weighted_;

  PsiValue psi_ratio_to_ref_det_{0};
  PsiValue curRatio{1};

  NewTimer& RatioTimer_;
  NewTimer& EvalGradTimer_;
  NewTimer& RatioGradTimer_;
  NewTimer& PrepareGroupTimer_;
  NewTimer& UpdateTimer_;
  NewTimer& AccRejTimer_;
  NewTimer& EvaluateTimer_;
};

} // namespace qmcplusplus

#endif

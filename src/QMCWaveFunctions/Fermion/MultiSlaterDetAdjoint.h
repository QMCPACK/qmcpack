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
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "Configuration.h"
#include "QMCWaveFunctions/Fermion/MultiSlaterDetBase.h"
#include "QMCWaveFunctions/Fermion/MultiDiracDeterminantAdjoint.h"
#include "Utilities/TimerManager.h"

namespace qmcplusplus
{
struct CSFData;

/** CPU-only Multi-Slater Determinant using precomputed cross-spin coefficients (C_otherDs)
 *  and the Filippi-Assaraf-Moroni (2016) adjoint/cofactor linear-functional algorithm.
 *
 *  Proposed moves have zero side effects and restore() is a no-op.
 *  All state updates are deferred to acceptMove().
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
  bool isOptimizable() const override { return true; }
  void extractOptimizableObjectRefs(UniqueOptObjRefs& opt_obj_refs) override;
  void checkInVariablesExclusive(OptVariables& active) override;
  void checkOutVariables(const OptVariables& active) override;
  void resetParametersExclusive(const OptVariables& active) override;
  void buildOptVariables();

  void calcIndividualDetRatios(Vector<ValueType>& ratios) override;
  const std::vector<ValueType>& getLinearExpansionCoefs() const override;

  const MultiDiracDeterminantAdjoint& getDet(int i) const { return *Dets[i]; }
  int getDetSize() const { return static_cast<int>(Dets.size()); }
  int getNumSlaterDets() const override { return static_cast<int>(C->size()); }
  const std::vector<ValueType>& get_C() const override { return *C; }
  const std::vector<std::vector<size_t>>& get_C2node() const override { return *C2node; }
  std::vector<TWFFastDerivWrapper::MultiDiracDetView> getMultiDiracDetViews() const override;

  LogValue evaluateLog(const ParticleSet& P,
                       ParticleSet::ParticleGradient& G,
                       ParticleSet::ParticleLaplacian& L) override;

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

  void acceptMove(ParticleSet& P, int iat, bool safe_to_delay = false) override;
  void restore(int iat) override;

  void registerData(ParticleSet& P, WFBufferType& buf) override;
  LogValue updateBuffer(ParticleSet& P, WFBufferType& buf, bool fromscratch = false) override;
  void copyFromBuffer(ParticleSet& P, WFBufferType& buf) override;

  std::unique_ptr<WaveFunctionComponent> makeClone(ParticleSet& tqp) const override;

  void evaluateDerivatives(ParticleSet& P,
                           const OptVariables& optvars,
                           Vector<ValueType>& dlogpsi,
                           Vector<ValueType>& dhpsioverpsi) override;

  void evaluateDerivativesWF(ParticleSet& P, const OptVariables& optvars, Vector<ValueType>& dlogpsi) override;

  void evaluateDerivRatios(const VirtualParticleSet& VP,
                           const OptVariables& optvars,
                           std::vector<ValueType>& ratios,
                           Matrix<ValueType>& dratios) override;

  void registerTWFFastDerivWrapper(const ParticleSet& P, TWFFastDerivWrapper& twf) const override;

private:
  int getDetID(const int iat) const { return static_cast<int>(DetID[iat]); }
  bool hasActiveCIVars() const;
  void precomputeC_otherDs(int ig);
  void ensureAdjointReady(int det_id);
  LogValue evaluateVGLFromDets(const ParticleSet& P,
                               ParticleSet::ParticleGradient& g_tmp,
                               ParticleSet::ParticleLaplacian& l_tmp);
  void evaluateDerivativesMSD(Vector<ValueType>& dlogpsi,
                              const Vector<PsiValue>* det_ratios_vp = nullptr,
                              unsigned vp_det_id                    = 0,
                              PsiValue vp_psi                       = PsiValue(0)) const;
  void evaluateMultiDiracDeterminantDerivatives(ParticleSet& P,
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

  // Shared CI expansion and optimization metadata (shallow-copied in makeClone)
  std::shared_ptr<const std::vector<std::vector<size_t>>> C2node;
  std::shared_ptr<std::vector<ValueType>> C;
  std::shared_ptr<OptVariables> myVars;
  std::shared_ptr<CSFData> csf_data_;
  bool Optimizable    = false;
  bool CI_Optimizable = false;

  // Precomputed cross-spin coefficients per spin group, in full precision
  std::vector<Vector<PsiValue>> C_otherDs;
  std::vector<bool> adjoint_valid_;

  ParticleSet::ParticleGradient myG;
  ParticleSet::ParticleLaplacian myL;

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

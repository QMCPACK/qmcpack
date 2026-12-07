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

#include "QMCWaveFunctions/Fermion/MultiSlaterDetAdjoint.h"

#include <algorithm>
#include <cassert>

#include "Particle/VirtualParticleSet.h"
#include "Numerics/DeterminantOperators.h"
#include "Message/Communicate.h"

namespace qmcplusplus
{
MultiSlaterDetAdjoint::MultiSlaterDetAdjoint(ParticleSet& targetPtcl,
                                             std::vector<std::unique_ptr<MultiDiracDeterminantAdjoint>>&& dets)
    : Dets(std::move(dets)),
      DetID(targetPtcl.getTotalNum()),
      C_otherDs(Dets.size()),
      adjoint_valid_(Dets.size(), false),
      myG(targetPtcl.getTotalNum()),
      myL(targetPtcl.getTotalNum()),
      RatioTimer_(createGlobalTimer("MultiSlaterDetAdjoint::ratio")),
      EvalGradTimer_(createGlobalTimer("MultiSlaterDetAdjoint::evalGrad")),
      RatioGradTimer_(createGlobalTimer("MultiSlaterDetAdjoint::ratioGrad")),
      PrepareGroupTimer_(createGlobalTimer("MultiSlaterDetAdjoint::prepareGroup")),
      UpdateTimer_(createGlobalTimer("MultiSlaterDetAdjoint::updateBuffer")),
      AccRejTimer_(createGlobalTimer("MultiSlaterDetAdjoint::acceptMove")),
      EvaluateTimer_(createGlobalTimer("MultiSlaterDetAdjoint::evaluateLog"))
{
  for (size_t i = 0; i < DetID.size(); ++i)
    DetID[i] = targetPtcl.getGroupID(i);
}

void MultiSlaterDetAdjoint::initialize(std::shared_ptr<const std::vector<std::vector<size_t>>> C2node_in,
                                       std::shared_ptr<const std::vector<ValueType>> C_in)
{
  C2node = std::move(C2node_in);
  C      = std::move(C_in);
  assert(C2node->size() == Dets.size());
  for (size_t id = 0; id < Dets.size(); ++id)
  {
    C_otherDs[id].resize(Dets[id]->getNumDets());
    adjoint_valid_[id] = false;
  }
}

void MultiSlaterDetAdjoint::precomputeC_otherDs(int ig)
{
  ScopedTimer local_timer(PrepareGroupTimer_);
  auto& eff_C = C_otherDs[ig];
  eff_C.resize(Dets[ig]->getNumDets());
  std::fill(eff_C.begin(), eff_C.end(), PsiValue(0));

  const size_t nci    = C->size();
  const size_t ngroups = Dets.size();
  const auto& C_ref   = *C;
  const auto& C2n     = *C2node;

  for (size_t i = 0; i < nci; ++i)
  {
    PsiValue product = static_cast<PsiValue>(C_ref[i]);
    for (size_t id = 0; id < ngroups; ++id)
      if (static_cast<int>(id) != ig)
        product *= Dets[id]->getRatiosToRefDet()[C2n[id][i]];
    eff_C[C2n[ig][i]] += product;
  }
}

void MultiSlaterDetAdjoint::ensureAdjointReady(int det_id)
{
  if (!adjoint_valid_[det_id])
  {
    precomputeC_otherDs(det_id);
    Dets[det_id]->buildAdjoint(C_otherDs[det_id], /*recompute_ratios=*/false);
    adjoint_valid_[det_id] = true;
  }
}

WaveFunctionComponent::LogValue MultiSlaterDetAdjoint::evaluateVGLFromDets(const ParticleSet& P,
                                                                           ParticleSet::ParticleGradient& g_tmp,
                                                                           ParticleSet::ParticleLaplacian& l_tmp)
{
  for (size_t id = 0; id < Dets.size(); ++id)
  {
    precomputeC_otherDs(static_cast<int>(id));
    Dets[id]->buildAdjoint(C_otherDs[id], /*recompute_ratios=*/false);
    adjoint_valid_[id] = true;
    Dets[id]->evalGradLaplAllFromAdjoint(g_tmp, l_tmp);
  }

  psi_ratio_to_ref_det_ = Dets[0]->getRAdjoint();
  LogValue total_log    = convertValueToLog(psi_ratio_to_ref_det_);
  for (size_t id = 0; id < Dets.size(); ++id)
    total_log += Dets[id]->getLogValueRefDet();
  return total_log;
}

WaveFunctionComponent::LogValue MultiSlaterDetAdjoint::evaluateLog(const ParticleSet& P,
                                                                   ParticleSet::ParticleGradient& G,
                                                                   ParticleSet::ParticleLaplacian& L)
{
  ScopedTimer local_timer(EvaluateTimer_);
  for (size_t id = 0; id < Dets.size(); ++id)
  {
    if (P.isSpinor())
      Dets[id]->evaluateForWalkerMoveWithSpin(P, true);
    else
      Dets[id]->evaluateForWalkerMove(P, true);
  }

  log_value_ = evaluateVGLFromDets(P, myG, myL);

  G += myG;
  for (size_t i = 0; i < L.size(); ++i)
    L[i] += myL[i] - dot(myG[i], myG[i]);

  return log_value_;
}

void MultiSlaterDetAdjoint::prepareGroup(ParticleSet& /*P*/, int ig)
{
  precomputeC_otherDs(ig);
  Dets[ig]->buildAdjoint(C_otherDs[ig], /*recompute_ratios=*/false);
  adjoint_valid_[ig] = true;
}

WaveFunctionComponent::GradType MultiSlaterDetAdjoint::evalGrad(ParticleSet& /*P*/, int iat)
{
  ScopedTimer local_timer(EvalGradTimer_);
  const int det_id = getDetID(iat);
  ensureAdjointReady(det_id);
  return Dets[det_id]->evalGradFromAdjoint(iat);
}

WaveFunctionComponent::GradType MultiSlaterDetAdjoint::evalGradWithSpin(ParticleSet& /*P*/,
                                                                        int iat,
                                                                        ComplexType& spingrad)
{
  ScopedTimer local_timer(EvalGradTimer_);
  const int det_id = getDetID(iat);
  ensureAdjointReady(det_id);
  ComplexType sg_iat(0);
  GradType grad_iat = Dets[det_id]->evalGradWithSpinFromAdjoint(iat, sg_iat);
  spingrad += sg_iat;
  return grad_iat;
}

WaveFunctionComponent::PsiValue MultiSlaterDetAdjoint::ratio(ParticleSet& P, int iat)
{
  ScopedTimer local_timer(RatioTimer_);
  const int det_id = getDetID(iat);
  ensureAdjointReady(det_id);
  curRatio = Dets[det_id]->evalRatioFromAdjoint(P, iat);
  return curRatio;
}

WaveFunctionComponent::PsiValue MultiSlaterDetAdjoint::ratioGrad(ParticleSet& P, int iat, GradType& grad_iat)
{
  ScopedTimer local_timer(RatioGradTimer_);
  const int det_id = getDetID(iat);
  ensureAdjointReady(det_id);
  GradType dummy;
  curRatio = Dets[det_id]->evalRatioGradFromAdjoint(P, iat, dummy);
  grad_iat += dummy;
  return curRatio;
}

WaveFunctionComponent::PsiValue MultiSlaterDetAdjoint::ratioGradWithSpin(ParticleSet& P,
                                                                         int iat,
                                                                         GradType& grad_iat,
                                                                         ComplexType& spingrad_iat)
{
  ScopedTimer local_timer(RatioGradTimer_);
  const int det_id = getDetID(iat);
  ensureAdjointReady(det_id);
  GradType dummy;
  ComplexType spindummy(0);
  curRatio = Dets[det_id]->evalRatioGradWithSpinFromAdjoint(P, iat, dummy, spindummy);
  grad_iat += dummy;
  spingrad_iat += spindummy;
  return curRatio;
}

void MultiSlaterDetAdjoint::evaluateRatios(const VirtualParticleSet& VP, std::vector<ValueType>& ratios)
{
  ScopedTimer local_timer(RatioTimer_);
  const int det_id = getDetID(VP.refPtcl);
  ensureAdjointReady(det_id);
  Dets[det_id]->evalRatiosVPFromAdjoint(VP, ratios);
}

void MultiSlaterDetAdjoint::evaluateSpinorRatios(const VirtualParticleSet& VP,
                                                 const std::pair<ValueVector, ValueVector>& spinor_multiplier,
                                                 std::vector<ValueType>& ratios)
{
  ScopedTimer local_timer(RatioTimer_);
  const int det_id = getDetID(VP.refPtcl);
  ensureAdjointReady(det_id);
  Dets[det_id]->evalSpinorRatiosVPFromAdjoint(VP, spinor_multiplier, ratios);
}

void MultiSlaterDetAdjoint::acceptMove(ParticleSet& P, int iat, bool /*safe_to_delay*/)
{
  ScopedTimer local_timer(AccRejTimer_);
  const int det_id = getDetID(iat);
  ensureAdjointReady(det_id);

  Dets[det_id]->acceptMove(P, iat);
  Dets[det_id]->buildAdjoint(C_otherDs[det_id], /*recompute_ratios=*/true);
  adjoint_valid_[det_id] = true;
  for (size_t id = 0; id < Dets.size(); ++id)
    if (static_cast<int>(id) != det_id)
      adjoint_valid_[id] = false;

  psi_ratio_to_ref_det_ = Dets[det_id]->getRAdjoint();
  log_value_            = convertValueToLog(psi_ratio_to_ref_det_);
  for (size_t id = 0; id < Dets.size(); ++id)
    log_value_ += Dets[id]->getLogValueRefDet();

  curRatio = PsiValue(1);
}

void MultiSlaterDetAdjoint::restore(int /*iat*/)
{
  curRatio = PsiValue(1);
}

void MultiSlaterDetAdjoint::registerData(ParticleSet& P, WFBufferType& buf)
{
  for (size_t id = 0; id < Dets.size(); ++id)
    Dets[id]->registerData(P, buf);

  buf.add(log_value_);
  buf.add(psi_ratio_to_ref_det_);
}

WaveFunctionComponent::LogValue MultiSlaterDetAdjoint::updateBuffer(ParticleSet& P, WFBufferType& buf, bool fromscratch)
{
  ScopedTimer local_timer(UpdateTimer_);
  for (size_t id = 0; id < Dets.size(); ++id)
    Dets[id]->updateBuffer(P, buf, fromscratch);

  log_value_ = evaluateVGLFromDets(P, myG, myL);

  P.G += myG;
  for (size_t i = 0; i < P.L.size(); ++i)
    P.L[i] += myL[i] - dot(myG[i], myG[i]);

  buf.put(log_value_);
  buf.put(psi_ratio_to_ref_det_);
  return log_value_;
}

void MultiSlaterDetAdjoint::copyFromBuffer(ParticleSet& P, WFBufferType& buf)
{
  for (size_t id = 0; id < Dets.size(); ++id)
    Dets[id]->copyFromBuffer(P, buf);

  buf.get(log_value_);
  buf.get(psi_ratio_to_ref_det_);

  std::fill(adjoint_valid_.begin(), adjoint_valid_.end(), false);
}

std::unique_ptr<WaveFunctionComponent> MultiSlaterDetAdjoint::makeClone(ParticleSet& tqp) const
{
  std::vector<std::unique_ptr<MultiDiracDeterminantAdjoint>> det_clones;
  det_clones.reserve(Dets.size());
  for (const auto& det : Dets)
    det_clones.emplace_back(std::make_unique<MultiDiracDeterminantAdjoint>(*det));

  auto clone = std::make_unique<MultiSlaterDetAdjoint>(tqp, std::move(det_clones));
  clone->initialize(C2node, C);
  return clone;
}

void MultiSlaterDetAdjoint::evaluateDerivatives(ParticleSet& /*P*/,
                                                const OptVariables& /*optvars*/,
                                                Vector<ValueType>& /*dlogpsi*/,
                                                Vector<ValueType>& /*dhpsioverpsi*/)
{
  APP_ABORT("MultiSlaterDetAdjoint::evaluateDerivatives is not implemented.");
}

} // namespace qmcplusplus

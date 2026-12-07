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
#include "QMCWaveFunctions/Fermion/MultiSlaterDetTableMethod.h"

#include <algorithm>
#include <cassert>

#include "Particle/VirtualParticleSet.h"
#include "Numerics/DeterminantOperators.h"
#include "Message/Communicate.h"

namespace qmcplusplus
{
MultiSlaterDetAdjoint::MultiSlaterDetAdjoint(ParticleSet& targetPtcl,
                                             std::vector<std::unique_ptr<MultiDiracDeterminantAdjoint>>&& dets)
    : MultiSlaterDetBase("MultiSlaterDetAdjoint"),
      Dets(std::move(dets)),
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
                                       std::shared_ptr<std::vector<ValueType>> C_in,
                                       std::shared_ptr<OptVariables> myVars_in,
                                       std::shared_ptr<CSFData> csf_data_in,
                                       bool optimizable,
                                       bool ci_optimizable)
{
  C2node         = std::move(C2node_in);
  C              = std::move(C_in);
  myVars         = myVars_in ? std::move(myVars_in) : std::make_shared<OptVariables>();
  csf_data_      = std::move(csf_data_in);
  Optimizable    = optimizable;
  CI_Optimizable = ci_optimizable;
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
  clone->initialize(C2node, C, myVars, csf_data_, Optimizable, CI_Optimizable);
  return clone;
}

void MultiSlaterDetAdjoint::extractOptimizableObjectRefs(UniqueOptObjRefs& opt_obj_refs)
{
  opt_obj_refs.push_back(*this);
  for (size_t i = 0; i < Dets.size(); ++i)
    Dets[i]->extractOptimizableObjectRefs(opt_obj_refs);
}

void MultiSlaterDetAdjoint::checkInVariablesExclusive(OptVariables& active)
{
  if (CI_Optimizable && myVars && myVars->size())
  {
    myVars->setIndexDefault();
    active.insertFrom(*myVars);
  }
}

void MultiSlaterDetAdjoint::checkOutVariables(const OptVariables& active)
{
  if (CI_Optimizable && myVars)
    myVars->getIndex(active);

  for (size_t id = 0; id < Dets.size(); ++id)
    if (Dets[id]->isOptimizable())
      Dets[id]->checkOutVariables(active);
}

void MultiSlaterDetAdjoint::resetParametersExclusive(const OptVariables& active)
{
  if (!CI_Optimizable || !myVars)
    return;

  if (csf_data_)
  {
    ValueType* restrict CSFcoeff_p = csf_data_->coeffs.data();
    for (size_t i = 0; i < csf_data_->coeffs.size() - 1; ++i)
    {
      const int loc = myVars->where(i);
      if (loc >= 0)
        CSFcoeff_p[i + 1] = (*myVars)[i] = active[loc];
    }
    size_t cnt                              = 0;
    ValueType* restrict C_p                 = C->data();
    const RealType* restrict CSFexpansion_p = csf_data_->expansion.data();
    for (size_t i = 0; i < csf_data_->dets_per_csf.size(); ++i)
      for (size_t k = 0; k < csf_data_->dets_per_csf[i]; ++k)
      {
        C_p[cnt] = CSFcoeff_p[i] * CSFexpansion_p[cnt];
        ++cnt;
      }
  }
  else
  {
    ValueType* restrict C_p = C->data();
    for (size_t i = 0; i < C->size() - 1; ++i)
    {
      const int loc = myVars->where(i);
      if (loc >= 0)
        C_p[i + 1] = (*myVars)[i] = active[loc];
    }
  }

  std::fill(adjoint_valid_.begin(), adjoint_valid_.end(), false);
}

void MultiSlaterDetAdjoint::buildOptVariables()
{
  for (size_t id = 0; id < Dets.size(); ++id)
    Dets[id]->buildOptVariables((*C2node)[id]);
}

void MultiSlaterDetAdjoint::calcIndividualDetRatios(Vector<ValueType>& ratios)
{
  const PsiValue psiinv = PsiValue(1.0) / psi_ratio_to_ref_det_;
  assert(!csf_data_);
  ratios.resize(C->size());
  for (size_t i = 0; i < C->size(); ++i)
  {
    PsiValue cdet = psiinv;
    for (size_t id = 0; id < Dets.size(); ++id)
      cdet *= Dets[id]->getRatiosToRefDet()[(*C2node)[id][i]];
    ratios[i] = static_cast<ValueType>(cdet);
  }
}

const std::vector<WaveFunctionComponent::ValueType>& MultiSlaterDetAdjoint::getLinearExpansionCoefs() const
{
  assert(!csf_data_);
  return *C;
}

void MultiSlaterDetAdjoint::evaluateDerivativesMSD(Vector<ValueType>& dlogpsi,
                                                   const Vector<PsiValue>* det_ratios_vp,
                                                   unsigned vp_det_id,
                                                   PsiValue vp_psi) const
{
  const unsigned det_id  = det_ratios_vp ? vp_det_id : 0;
  const auto& detValues0 = det_ratios_vp ? *det_ratios_vp : Dets[det_id]->getRatiosToRefDet();
  const PsiValue psiinv  = PsiValue(1.0) / (det_ratios_vp ? vp_psi : psi_ratio_to_ref_det_);

  if (csf_data_)
  {
    dlogpsi.resize(csf_data_->coeffs.size() - 1);
    size_t cnt = csf_data_->dets_per_csf[0];
    for (size_t i = 1; i < csf_data_->coeffs.size(); ++i)
    {
      PsiValue cdet(0);
      for (size_t k = 0; k < csf_data_->dets_per_csf[i]; ++k)
      {
        PsiValue t = static_cast<PsiValue>(csf_data_->expansion[cnt]) * psiinv * detValues0[(*C2node)[det_id][cnt]];
        for (size_t id = 0; id < Dets.size(); ++id)
          if (id != det_id)
            t *= Dets[id]->getRatiosToRefDet()[(*C2node)[id][cnt]];
        cdet += t;
        ++cnt;
      }
      dlogpsi[i - 1] = static_cast<ValueType>(cdet);
    }
  }
  else
  {
    dlogpsi.resize(C->size() - 1);
    for (size_t i = 1; i < C->size(); ++i)
    {
      PsiValue cdet = psiinv * detValues0[(*C2node)[det_id][i]];
      for (size_t id = 0; id < Dets.size(); ++id)
        if (id != det_id)
          cdet *= Dets[id]->getRatiosToRefDet()[(*C2node)[id][i]];
      dlogpsi[i - 1] = static_cast<ValueType>(cdet);
    }
  }
}

void MultiSlaterDetAdjoint::evaluateDerivativesWF(ParticleSet& P,
                                                  const OptVariables& optvars,
                                                  Vector<ValueType>& dlogpsi)
{
  if (CI_Optimizable && myVars)
  {
    bool recalculate = false;
    for (int k = 0; k < myVars->size(); ++k)
      if (myVars->where(k) >= 0)
      {
        recalculate = true;
        break;
      }

    if (recalculate)
    {
      Vector<ValueType> dlogpsi_local;
      evaluateDerivativesMSD(dlogpsi_local);

      const size_t nparams = csf_data_ ? csf_data_->coeffs.size() - 1 : C->size() - 1;
      assert(dlogpsi_local.size() == nparams);
      for (size_t i = 0; i < nparams; ++i)
      {
        const int kk = myVars->where(i);
        if (kk >= 0)
          dlogpsi[kk] = dlogpsi_local[i];
      }
    }
  }

  evaluateMultiDiracDeterminantDerivativesWF(P, optvars, dlogpsi);
}

void MultiSlaterDetAdjoint::evaluateDerivatives(ParticleSet& P,
                                                const OptVariables& optvars,
                                                Vector<ValueType>& dlogpsi,
                                                Vector<ValueType>& dhpsioverpsi)
{
  evaluateDerivativesWF(P, optvars, dlogpsi);

  bool any_det_opt = false;
  for (const auto& det : Dets)
    if (det->isOptimizable())
      any_det_opt = true;

  bool recalculate_ci = false;
  if (CI_Optimizable && myVars)
    for (int k = 0; k < myVars->size(); ++k)
      if (myVars->where(k) >= 0)
      {
        recalculate_ci = true;
        break;
      }

  if (!recalculate_ci && !any_det_opt)
    return;

  // Compute per-unique-determinant gradients and Laplacians on demand via cofactors
  std::vector<Matrix<GradType>> all_grads(Dets.size());
  std::vector<Matrix<ValueType>> all_lapls(Dets.size());
  for (size_t id = 0; id < Dets.size(); ++id)
    Dets[id]->evaluateGradsLaplsAllDets(all_grads[id], all_lapls[id]);

  if (recalculate_ci)
  {
    for (size_t id = 0; id < Dets.size(); ++id)
      ensureAdjointReady(static_cast<int>(id));

    const PsiValue psiinv = PsiValue(1.0) / psi_ratio_to_ref_det_;
    std::vector<std::vector<PsiValue>> laplSum(Dets.size());
    for (size_t id = 0; id < Dets.size(); ++id)
    {
      const int ndets = Dets[id]->getNumDets();
      const int nel   = Dets[id]->getNumPtcls();
      laplSum[id].resize(ndets);
      for (int i = 0; i < ndets; ++i)
      {
        PsiValue s(0);
        for (int k = 0; k < nel; ++k)
          s += static_cast<PsiValue>(all_lapls[id](i, k));
        laplSum[id][i] = s;
      }
    }

    PsiValue lapl_sum(0);
    ParticleSet::ParticleGradient myG_temp(P.getTotalNum());
    myG_temp = GradType(0);
    for (size_t id = 0; id < Dets.size(); ++id)
    {
      const int ndets = Dets[id]->getNumDets();
      const int nel   = Dets[id]->getNumPtcls();
      const int first = Dets[id]->getFirstIndex();
      for (int i = 0; i < ndets; ++i)
      {
        const PsiValue tmp = C_otherDs[id][i] * psiinv;
        lapl_sum += tmp * laplSum[id][i];
        for (int k = 0; k < nel; ++k)
          myG_temp[first + k] += static_cast<ValueType>(tmp) * all_grads[id](i, k);
      }
    }

    PsiValue gg(0);
    for (size_t i = 0; i < P.getTotalNum(); ++i)
      gg += static_cast<PsiValue>(dot(myG_temp[i], myG_temp[i]) - dot(P.G[i], myG_temp[i]));

    if (csf_data_)
    {
      const size_t num                        = csf_data_->coeffs.size() - 1;
      size_t cnt                              = csf_data_->dets_per_csf[0];
      const RealType* restrict CSFexpansion_p = csf_data_->expansion.data();
      for (size_t i = 0, ip = 1; i < num; ++i, ++ip)
      {
        const int kk = myVars->where(i);
        if (kk < 0)
        {
          cnt += csf_data_->dets_per_csf[ip];
          continue;
        }
        PsiValue q0(0);
        std::vector<PsiValue> v(Dets.size(), PsiValue(0));
        for (size_t k = 0; k < csf_data_->dets_per_csf[ip]; ++k)
        {
          for (size_t id = 0; id < Dets.size(); ++id)
          {
            const auto& grads_spin = all_grads[id];
            const size_t spinC     = (*C2node)[id][cnt];
            PsiValue tmp           = static_cast<PsiValue>(CSFexpansion_p[cnt]) * psiinv;
            for (size_t other_id = 0; other_id < Dets.size(); ++other_id)
              if (id != other_id)
                tmp *= Dets[other_id]->getRatiosToRefDet()[(*C2node)[other_id][cnt]];
            q0 += tmp * laplSum[id][spinC];
            const int nel   = Dets[id]->getNumPtcls();
            const int first = Dets[id]->getFirstIndex();
            for (int l = 0; l < nel; ++l)
            {
              const int j = first + l;
              v[id] += tmp *
                  static_cast<PsiValue>(dot(P.G[j], grads_spin(spinC, l)) - dot(myG_temp[j], grads_spin(spinC, l)));
            }
          }
          ++cnt;
        }
        PsiValue dhpsi = PsiValue(-0.5) * (q0 - static_cast<PsiValue>(dlogpsi[kk]) * lapl_sum) -
            static_cast<PsiValue>(dlogpsi[kk]) * gg;
        for (size_t id = 0; id < Dets.size(); ++id)
          dhpsi -= v[id];
        dhpsioverpsi[kk] = static_cast<ValueType>(dhpsi);
      }
    }
    else
    {
      for (size_t i = 1; i < C->size(); ++i)
      {
        const int kk = myVars->where(i - 1);
        if (kk < 0)
          continue;

        PsiValue q0(0);
        std::vector<PsiValue> v(Dets.size(), PsiValue(0));
        for (size_t id = 0; id < Dets.size(); ++id)
        {
          const auto& grads_spin = all_grads[id];
          const size_t spinC     = (*C2node)[id][i];
          PsiValue tmp           = psiinv;
          for (size_t other_id = 0; other_id < Dets.size(); ++other_id)
            if (id != other_id)
              tmp *= Dets[other_id]->getRatiosToRefDet()[(*C2node)[other_id][i]];
          q0 += tmp * laplSum[id][spinC];
          const int nel   = Dets[id]->getNumPtcls();
          const int first = Dets[id]->getFirstIndex();
          for (int l = 0; l < nel; ++l)
          {
            const int j = first + l;
            v[id] += tmp *
                static_cast<PsiValue>(dot(P.G[j], grads_spin(spinC, l)) - dot(myG_temp[j], grads_spin(spinC, l)));
          }
        }
        PsiValue dhpsi = PsiValue(-0.5) * (q0 - static_cast<PsiValue>(dlogpsi[kk]) * lapl_sum) -
            static_cast<PsiValue>(dlogpsi[kk]) * gg;
        for (size_t id = 0; id < Dets.size(); ++id)
          dhpsi -= v[id];
        dhpsioverpsi[kk] = static_cast<ValueType>(dhpsi);
      }
    }
  }

  evaluateMultiDiracDeterminantDerivatives(P, optvars, dlogpsi, dhpsioverpsi, all_grads, all_lapls);
}

void MultiSlaterDetAdjoint::evaluateDerivRatios(const VirtualParticleSet& VP,
                                                const OptVariables& /*optvars*/,
                                                std::vector<ValueType>& ratios,
                                                Matrix<ValueType>& dratios)
{
  const unsigned det_id = static_cast<unsigned>(getDetID(VP.refPtcl));
  ensureAdjointReady(static_cast<int>(det_id));

  bool recalculate = false;
  if (CI_Optimizable && myVars)
    for (int k = 0; k < myVars->size(); ++k)
      if (myVars->where(k) >= 0)
      {
        recalculate = true;
        break;
      }

  if (!recalculate)
  {
    Dets[det_id]->evalRatiosVPFromAdjoint(VP, ratios);
    return;
  }

  Vector<ValueType> dlogpsi_ref, dlogpsi_vp;
  evaluateDerivativesMSD(dlogpsi_ref);

  Vector<PsiValue> det_ratios_vp;
  const int nq        = VP.getTotalNum();
  const int ndets     = Dets[det_id]->getNumDets();
  const auto& eff_C   = C_otherDs[det_id];
  const size_t nparams = csf_data_ ? csf_data_->coeffs.size() - 1 : C->size() - 1;

  for (int q = 0; q < nq; ++q)
  {
    Dets[det_id]->evaluateAllDetRatiosForVP(VP, q, det_ratios_vp);
    PsiValue psi_vp(0);
    for (int k = 0; k < ndets; ++k)
      psi_vp += eff_C[k] * det_ratios_vp[k];

    ratios[q] = static_cast<ValueType>(psi_vp / psi_ratio_to_ref_det_);

    evaluateDerivativesMSD(dlogpsi_vp, &det_ratios_vp, det_id, psi_vp);
    assert(dlogpsi_vp.size() == nparams);
    for (size_t i = 0; i < nparams; ++i)
    {
      const int kk = myVars->where(i);
      if (kk >= 0)
        dratios[q][kk] = dlogpsi_vp[i] - dlogpsi_ref[i];
    }
  }
}

void MultiSlaterDetAdjoint::evaluateMultiDiracDeterminantDerivatives(ParticleSet& P,
                                                                     const OptVariables& optvars,
                                                                     Vector<ValueType>& dlogpsi,
                                                                     Vector<ValueType>& dhpsioverpsi,
                                                                     const std::vector<Matrix<GradType>>& all_grads,
                                                                     const std::vector<Matrix<ValueType>>& all_lapls)
{
  for (const auto& det : Dets)
    if (!det->isOptimizable())
      return;

  if (Dets.size() != 2)
    throw std::runtime_error(
        "MultiSlaterDetAdjoint::evaluateDerivatives only compatible with two quantum particle types.");

  Dets[0]->evaluateDerivatives(P, optvars, dlogpsi, dhpsioverpsi, *Dets[1],
                               static_cast<ValueType>(psi_ratio_to_ref_det_), *C, (*C2node)[0], (*C2node)[1],
                               all_grads[0], all_grads[1], all_lapls[0], all_lapls[1]);
  Dets[1]->evaluateDerivatives(P, optvars, dlogpsi, dhpsioverpsi, *Dets[0],
                               static_cast<ValueType>(psi_ratio_to_ref_det_), *C, (*C2node)[1], (*C2node)[0],
                               all_grads[1], all_grads[0], all_lapls[1], all_lapls[0]);
}

void MultiSlaterDetAdjoint::evaluateMultiDiracDeterminantDerivativesWF(ParticleSet& P,
                                                                       const OptVariables& optvars,
                                                                       Vector<ValueType>& dlogpsi)
{
  for (const auto& det : Dets)
    if (!det->isOptimizable())
      return;

  if (Dets.size() != 2)
    throw std::runtime_error(
        "MultiSlaterDetAdjoint::evaluateDerivativesWF only compatible with two quantum particle types.");

  Dets[0]->evaluateDerivativesWF(P, optvars, dlogpsi, *Dets[1], psi_ratio_to_ref_det_, *C, (*C2node)[0], (*C2node)[1]);
  Dets[1]->evaluateDerivativesWF(P, optvars, dlogpsi, *Dets[0], psi_ratio_to_ref_det_, *C, (*C2node)[1], (*C2node)[0]);
}

void MultiSlaterDetAdjoint::registerTWFFastDerivWrapper(const ParticleSet& P, TWFFastDerivWrapper& twf) const
{
  for (size_t i = 0; i < Dets.size(); ++i)
    Dets[i]->registerTWFFastDerivWrapper(P, twf);
  twf.addMultiSlaterDet(P, this);
}

std::vector<TWFFastDerivWrapper::MultiDiracDetView> MultiSlaterDetAdjoint::getMultiDiracDetViews() const
{
  std::vector<TWFFastDerivWrapper::MultiDiracDetView> views;
  views.reserve(Dets.size());
  for (const auto& det : Dets)
    views.push_back(TWFFastDerivWrapper::MultiDiracDetView::from(*det));
  return views;
}

} // namespace qmcplusplus

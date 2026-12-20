//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2026 QMCPACK developers.
//
// File developed by: Peter Doak, doakpw@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Peter Doak, doakpw@ornl.gov, Oak Ridge National Laboratory
//////////////////////////////////////////////////////////////////////////////////////

#include "QMCWaveFunctions/DeepQMC/DeepQMCWF.h"

#include <cassert>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <utility>

namespace qmcplusplus
{
namespace
{
void validateResultShape(const DeepQMCBridge::BatchResult& result, int batch_size, int n_elec)
{
  const std::size_t batch     = static_cast<std::size_t>(batch_size);
  const std::size_t particles = static_cast<std::size_t>(batch_size) * static_cast<std::size_t>(n_elec);
  if (result.log_values.size() != batch)
    throw std::runtime_error("DeepQMC bridge returned wrong number of log values");
  if (result.grad_log_values.size() != particles * OHMMS_DIM)
    throw std::runtime_error("DeepQMC bridge returned wrong number of gradient values");
  if (result.lap_log_values.size() != particles)
    throw std::runtime_error("DeepQMC bridge returned wrong number of laplacian values");
}

} // namespace

DeepQMCWF::DeepQMCWF(std::string name,
                     const ParticleSet& ions,
                     std::unique_ptr<const DeepQMCBridge> bridge,
                     int mol_idx)
    : WaveFunctionComponent(std::move(name)), ions_(ions), bridge_(std::move(bridge)), mol_idx_(mol_idx)
{
  assert(bridge_ && "DeepQMCWF requires a non-null DeepQMCBridge!");
}

DeepQMCWF::DeepQMCWF(const DeepQMCWF&) = default;

std::vector<DeepQMCWF::RealType> DeepQMCWF::flattenIonCoords(const ParticleSet& ions)
{
  std::vector<RealType> ion_coords;
  ion_coords.reserve(ions.getTotalNum() * OHMMS_DIM);
  for (int iat = 0; iat < ions.getTotalNum(); ++iat)
    for (int d = 0; d < OHMMS_DIM; ++d)
      ion_coords.push_back(ions.R[iat][d]);
  return ion_coords;
}

void DeepQMCWF::appendElectronCoords(const ParticleSet& electrons,
                                     std::vector<RealType>& electron_coords,
                                     int active_iat)
{
  for (int iat = 0; iat < electrons.getTotalNum(); ++iat)
  {
    const auto& pos = (iat == active_iat) ? electrons.activeR(iat) : electrons.R[iat];
    for (int d = 0; d < OHMMS_DIM; ++d)
      electron_coords.push_back(pos[d]);
  }
}

DeepQMCBridge::BatchResult DeepQMCWF::evaluateBatch(const RefVectorWithLeader<WaveFunctionComponent>& wfc_list,
                                                    const RefVectorWithLeader<ParticleSet>& p_list,
                                                    int active_iat)
{
  if (wfc_list.size() != p_list.size())
    throw std::runtime_error("DeepQMCWF::evaluateBatch list size mismatch");
  if (wfc_list.empty())
    return {};

  const auto& leader   = wfc_list.getCastedLeader<DeepQMCWF>();
  const int batch_size = static_cast<int>(wfc_list.size());
  const int n_elec     = static_cast<int>(p_list[0].getTotalNum());

  std::vector<RealType> electron_coords;
  electron_coords.reserve(static_cast<std::size_t>(batch_size) * static_cast<std::size_t>(n_elec) * OHMMS_DIM);
  for (int iw = 0; iw < batch_size; ++iw)
  {
    if (p_list[iw].getTotalNum() != n_elec)
      throw std::runtime_error("DeepQMCWF requires all walkers in a batch to have the same electron count");
    appendElectronCoords(p_list[iw], electron_coords, active_iat);
  }

  const std::vector<RealType> ion_coords = flattenIonCoords(leader.ions_);
  DeepQMCBridge::BatchResult result =
      leader.bridge_->evaluateLogBatch(ion_coords, electron_coords, leader.mol_idx_, batch_size, n_elec);
  validateResultShape(result, batch_size, n_elec);
  return result;
}

DeepQMCBridge::BatchResult DeepQMCWF::evaluateBatchAllParticles(
    const RefVectorWithLeader<WaveFunctionComponent>& wfc_list,
    const RefVectorWithLeader<ParticleSet>& p_list,
    const std::vector<bool>& evaluate_mask)
{
  if (wfc_list.size() != p_list.size() || wfc_list.size() != evaluate_mask.size())
    throw std::runtime_error("DeepQMCWF::evaluateBatchAllParticles list size mismatch");
  if (wfc_list.empty())
    return {};

  const auto& leader = wfc_list.getCastedLeader<DeepQMCWF>();
  const int n_elec   = static_cast<int>(p_list[0].getTotalNum());
  int batch_size     = 0;
  for (int iw = 0; iw < wfc_list.size(); ++iw)
  {
    if (p_list[iw].getTotalNum() != n_elec)
      throw std::runtime_error("DeepQMCWF requires all walkers in a batch to have the same electron count");
    if (evaluate_mask[iw])
      ++batch_size;
  }
  if (batch_size == 0)
    return {};

  std::vector<RealType> electron_coords;
  electron_coords.reserve(static_cast<std::size_t>(batch_size) * static_cast<std::size_t>(n_elec) * OHMMS_DIM);
  for (int iw = 0; iw < wfc_list.size(); ++iw)
    if (evaluate_mask[iw])
      appendElectronCoords(p_list[iw], electron_coords);

  const std::vector<RealType> ion_coords = flattenIonCoords(leader.ions_);
  DeepQMCBridge::BatchResult result =
      leader.bridge_->evaluateLogBatch(ion_coords, electron_coords, leader.mol_idx_, batch_size, n_elec);
  validateResultShape(result, batch_size, n_elec);
  return result;
}

DeepQMCBridge::BatchResult DeepQMCWF::evaluateOne(const ParticleSet& electrons, int active_iat) const
{
  auto& mutable_p = const_cast<ParticleSet&>(electrons);
  RefVectorWithLeader<WaveFunctionComponent> wfc_list(*const_cast<DeepQMCWF*>(this));
  wfc_list.push_back(*const_cast<DeepQMCWF*>(this));
  RefVectorWithLeader<ParticleSet> p_list(mutable_p);
  p_list.push_back(mutable_p);
  return evaluateBatch(wfc_list, p_list, active_iat);
}

DeepQMCWF::LogValue DeepQMCWF::evaluateLog(const ParticleSet& P, LogGL& log_gl)
{
  auto& mutable_p = const_cast<ParticleSet&>(P);
  RefVectorWithLeader<WaveFunctionComponent> wfc_list(*this);
  wfc_list.push_back(*this);
  RefVectorWithLeader<ParticleSet> p_list(mutable_p);
  p_list.push_back(mutable_p);
  RefVector<ParticleSet::ParticleGradient> G_list;
  G_list.push_back(log_gl.G);
  RefVector<ParticleSet::ParticleLaplacian> L_list;
  L_list.push_back(log_gl.L);

  mw_evaluateLog(wfc_list, p_list, G_list, L_list);
  return log_value_;
}

void DeepQMCWF::mw_evaluateLog(const RefVectorWithLeader<WaveFunctionComponent>& wfc_list,
                               const RefVectorWithLeader<ParticleSet>& p_list,
                               const RefVector<ParticleSet::ParticleGradient>& G_list,
                               const RefVector<ParticleSet::ParticleLaplacian>& L_list) const
{
  mw_evaluateLogAllParticles(wfc_list, p_list, G_list, L_list, std::vector<bool>(wfc_list.size(), true));
}

void DeepQMCWF::mw_evaluateLogAllParticles(const RefVectorWithLeader<WaveFunctionComponent>& wfc_list,
                                           const RefVectorWithLeader<ParticleSet>& p_list,
                                           const RefVector<ParticleSet::ParticleGradient>& G_list,
                                           const RefVector<ParticleSet::ParticleLaplacian>& L_list,
                                           const std::vector<bool>& evaluate_mask) const
{
  if (wfc_list.size() != p_list.size() || wfc_list.size() != G_list.size() || wfc_list.size() != L_list.size() ||
      wfc_list.size() != evaluate_mask.size())
    throw std::runtime_error("DeepQMCWF::mw_evaluateLogAllParticles list size mismatch");
  if (wfc_list.empty())
    return;

  const int n_elec                  = static_cast<int>(p_list[0].getTotalNum());
  DeepQMCBridge::BatchResult result = evaluateBatchAllParticles(wfc_list, p_list, evaluate_mask);
  int result_iw                     = 0;
  for (int iw = 0; iw < wfc_list.size(); ++iw)
    if (evaluate_mask[iw])
    {
      auto& component      = wfc_list.getCastedElement<DeepQMCWF>(iw);
      component.log_value_ = LogValue(result.log_values[result_iw]);

      auto& G = G_list[iw].get();
      auto& L = L_list[iw].get();
      if (G.size() < n_elec)
        G.resize(n_elec);
      if (L.size() < n_elec)
        L.resize(n_elec);

      for (int iat = 0; iat < n_elec; ++iat)
      {
        const std::size_t particle_offset = static_cast<std::size_t>(result_iw) * n_elec + iat;
        GradType grad;
        for (int d = 0; d < OHMMS_DIM; ++d)
          grad[d] = result.grad_log_values[particle_offset * OHMMS_DIM + d];
        G[iat] += grad;
        L[iat] += result.lap_log_values[particle_offset];
      }
      ++result_iw;
    }
}

void DeepQMCWF::mw_accept_rejectMoveAllParticles(const RefVectorWithLeader<WaveFunctionComponent>& wfc_list,
                                                 const RefVectorWithLeader<ParticleSet>& p_list,
                                                 const RefVector<ParticleSet::ParticleGradient>& G_list,
                                                 const RefVector<ParticleSet::ParticleLaplacian>& L_list,
                                                 const std::vector<bool>& accepted) const
{
  if (wfc_list.size() != p_list.size() || wfc_list.size() != G_list.size() || wfc_list.size() != L_list.size() ||
      wfc_list.size() != accepted.size())
    throw std::runtime_error("DeepQMCWF::mw_accept_rejectMoveAllParticles list size mismatch");

  std::vector<bool> rejected(accepted.size());
  bool any_rejected = false;
  for (int iw = 0; iw < accepted.size(); ++iw)
  {
    rejected[iw] = !accepted[iw];
    any_rejected = any_rejected || rejected[iw];
  }
  if (any_rejected)
    mw_evaluateLogAllParticles(wfc_list, p_list, G_list, L_list, rejected);
}

void DeepQMCWF::mw_prepareGroup(const RefVectorWithLeader<WaveFunctionComponent>& wfc_list,
                                const RefVectorWithLeader<ParticleSet>& p_list,
                                int ig) const
{}

void DeepQMCWF::mw_evalGrad(const RefVectorWithLeader<WaveFunctionComponent>& wfc_list,
                            const RefVectorWithLeader<ParticleSet>& p_list,
                            int iat,
                            std::vector<GradType>& grad_now) const
{
  if (wfc_list.size() != p_list.size() || wfc_list.size() != grad_now.size())
    throw std::runtime_error("DeepQMCWF::mw_evalGrad list size mismatch");
  if (wfc_list.empty())
    return;

  const int n_elec  = p_list[0].getTotalNum();
  const auto result = evaluateBatch(wfc_list, p_list);
  for (int iw = 0; iw < wfc_list.size(); ++iw)
    for (int d = 0; d < OHMMS_DIM; ++d)
      grad_now[iw][d] = result.grad_log_values[(static_cast<std::size_t>(iw) * n_elec + iat) * OHMMS_DIM + d];
}

void DeepQMCWF::mw_calcRatio(const RefVectorWithLeader<WaveFunctionComponent>& wfc_list,
                             const RefVectorWithLeader<ParticleSet>& p_list,
                             int iat,
                             std::vector<PsiValue>& ratios) const
{
  if (wfc_list.size() != p_list.size())
    throw std::runtime_error("DeepQMCWF::mw_calcRatio list size mismatch");
  const int batch_size = static_cast<int>(wfc_list.size());
  ratios.resize(batch_size);
  if (wfc_list.empty())
    return;

  const auto result = evaluateBatch(wfc_list, p_list, iat);
  for (int iw = 0; iw < batch_size; ++iw)
  {
    auto& component                   = wfc_list.getCastedElement<DeepQMCWF>(iw);
    component.proposed_log_value_     = LogValue(result.log_values[iw]);
    component.has_proposed_log_value_ = true;
    ratios[iw]                        = std::exp(std::real(component.proposed_log_value_ - component.log_value_));
  }
}

void DeepQMCWF::mw_ratioGrad(const RefVectorWithLeader<WaveFunctionComponent>& wfc_list,
                             const RefVectorWithLeader<ParticleSet>& p_list,
                             int iat,
                             std::vector<PsiValue>& ratios,
                             std::vector<GradType>& grad_new) const
{
  if (wfc_list.size() != p_list.size() || wfc_list.size() != grad_new.size())
    throw std::runtime_error("DeepQMCWF::mw_ratioGrad list size mismatch");
  const int batch_size = static_cast<int>(wfc_list.size());
  ratios.resize(batch_size);
  if (wfc_list.empty())
    return;

  const int n_elec  = p_list[0].getTotalNum();
  const auto result = evaluateBatch(wfc_list, p_list, iat);
  for (int iw = 0; iw < batch_size; ++iw)
  {
    auto& component                   = wfc_list.getCastedElement<DeepQMCWF>(iw);
    component.proposed_log_value_     = LogValue(result.log_values[iw]);
    component.has_proposed_log_value_ = true;
    ratios[iw]                        = std::exp(std::real(component.proposed_log_value_ - component.log_value_));
    for (int d = 0; d < OHMMS_DIM; ++d)
      grad_new[iw][d] = result.grad_log_values[(static_cast<std::size_t>(iw) * n_elec + iat) * OHMMS_DIM + d];
  }
}

void DeepQMCWF::mw_accept_rejectMove(const RefVectorWithLeader<WaveFunctionComponent>& wfc_list,
                                     const RefVectorWithLeader<ParticleSet>& p_list,
                                     int iat,
                                     const std::vector<bool>& isAccepted,
                                     bool safe_to_delay) const
{
  if (wfc_list.size() != isAccepted.size())
    throw std::runtime_error("DeepQMCWF::mw_accept_rejectMove list size mismatch");

  for (int iw = 0; iw < wfc_list.size(); ++iw)
  {
    auto& component = wfc_list.getCastedElement<DeepQMCWF>(iw);
    if (isAccepted[iw] && component.has_proposed_log_value_)
      component.log_value_ = component.proposed_log_value_;
    component.has_proposed_log_value_ = false;
  }
}

void DeepQMCWF::mw_completeUpdates(const RefVectorWithLeader<WaveFunctionComponent>& wfc_list) const {}

void DeepQMCWF::mw_evaluateGL(const RefVectorWithLeader<WaveFunctionComponent>& wfc_list,
                              const RefVectorWithLeader<ParticleSet>& p_list,
                              const RefVector<ParticleSet::ParticleGradient>& G_list,
                              const RefVector<ParticleSet::ParticleLaplacian>& L_list,
                              bool fromscratch) const
{
  mw_evaluateLog(wfc_list, p_list, G_list, L_list);
}

void DeepQMCWF::acceptMove(ParticleSet& P, int iat, bool safe_to_delay)
{
  if (has_proposed_log_value_)
    log_value_ = proposed_log_value_;
  has_proposed_log_value_ = false;
}

void DeepQMCWF::restore(int iat) { has_proposed_log_value_ = false; }

DeepQMCWF::PsiValue DeepQMCWF::ratio(ParticleSet& P, int iat)
{
  const auto result       = evaluateOne(P, iat);
  proposed_log_value_     = LogValue(result.log_values[0]);
  has_proposed_log_value_ = true;
  return std::exp(std::real(proposed_log_value_ - log_value_));
}

DeepQMCWF::GradType DeepQMCWF::evalGrad(ParticleSet& P, int iat)
{
  const auto result = evaluateOne(P);
  GradType grad;
  for (int d = 0; d < OHMMS_DIM; ++d)
    grad[d] = result.grad_log_values[static_cast<std::size_t>(iat) * OHMMS_DIM + d];
  return grad;
}

DeepQMCWF::PsiValue DeepQMCWF::ratioGrad(ParticleSet& P, int iat, GradType& grad_iat)
{
  const auto result       = evaluateOne(P, iat);
  proposed_log_value_     = LogValue(result.log_values[0]);
  has_proposed_log_value_ = true;
  for (int d = 0; d < OHMMS_DIM; ++d)
    grad_iat[d] = result.grad_log_values[static_cast<std::size_t>(iat) * OHMMS_DIM + d];
  return std::exp(std::real(proposed_log_value_ - log_value_));
}

DeepQMCWF::LogValue DeepQMCWF::updateBuffer(ParticleSet& P, WFBufferType& buf, bool fromscratch)
{
  LogGL temp_log_gl;
  temp_log_gl.G = P.G;
  temp_log_gl.L = P.L;
  evaluateLog(P, temp_log_gl);
  P.G = temp_log_gl.G;
  P.L = temp_log_gl.L;
  return log_value_;
}

void DeepQMCWF::evaluateDerivatives(ParticleSet& P,
                                    const LogGL& log_gl,
                                    const OptVariables& optvars,
                                    Vector<ValueType>& dlogpsi,
                                    Vector<ValueType>& dhpsioverpsi)
{
  // Pretrained DeepQMC inference parameters are fixed in this prototype.
}

std::unique_ptr<WaveFunctionComponent> DeepQMCWF::makeClone(ParticleSet& tpq) const
{
  return std::make_unique<DeepQMCWF>(*this);
}

} // namespace qmcplusplus

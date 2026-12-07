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

#include "QMCWaveFunctions/Fermion/MultiDiracDeterminantAdjoint.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <map>
#include <set>

#include "Particle/VirtualParticleSet.h"
#include "Numerics/DeterminantOperators.h"
#include "Numerics/MatrixOperators.h"
#include "CPU/BLAS.hpp"
#include "type_traits/ConvertToReal.h"

namespace qmcplusplus
{
MultiDiracDeterminantAdjoint::MultiDiracDeterminantAdjoint(std::unique_ptr<SPOSet>&& spos,
                                                           bool spinor,
                                                           int first,
                                                           int nel)
    : Phi(std::move(spos)),
      NumOrbitals(Phi->getOrbitalSetSize()),
      FirstIndex(first),
      NumPtcls(nel),
      LastIndex(first + nel),
      is_spinor_(spinor),
      inverse_timer_(createGlobalTimer("MultiDiracDeterminantAdjoint::invertRefDet")),
      buildTable_timer_(createGlobalTimer("MultiDiracDeterminantAdjoint::buildTable")),
      buildAdjoint_timer_(createGlobalTimer("MultiDiracDeterminantAdjoint::buildAdjoint")),
      evalWalker_timer_(createGlobalTimer("MultiDiracDeterminantAdjoint::evalWalker"))
{
  ciConfigList      = std::make_shared<std::vector<ci_configuration2>>();
  refdet_occup      = std::make_shared<std::vector<size_t>>();
  detData           = std::make_shared<std::vector<int>>();
  uniquePairs       = std::make_shared<std::vector<std::pair<int, int>>>();
  unique_virt_cols_ = std::make_shared<std::vector<int>>();
  DetSigns          = std::make_shared<std::vector<RealType>>();
}

MultiDiracDeterminantAdjoint::MultiDiracDeterminantAdjoint(const MultiDiracDeterminantAdjoint& s)
    : Phi(s.Phi->makeClone()),
      NumOrbitals(Phi->getOrbitalSetSize()),
      FirstIndex(s.FirstIndex),
      NumPtcls(s.NumPtcls),
      LastIndex(s.LastIndex),
      is_spinor_(s.is_spinor_),
      ciConfigList(s.ciConfigList),
      refdet_occup(s.refdet_occup),
      detData(s.detData),
      uniquePairs(s.uniquePairs),
      unique_virt_cols_(s.unique_virt_cols_),
      DetSigns(s.DetSigns),
      max_exc_level_(s.max_exc_level_),
      UpdateMode(s.UpdateMode),
      inverse_timer_(s.inverse_timer_),
      buildTable_timer_(s.buildTable_timer_),
      buildAdjoint_timer_(s.buildAdjoint_timer_),
      evalWalker_timer_(s.evalWalker_timer_)
{
  resize();
}

void MultiDiracDeterminantAdjoint::createDetData(const int ref_det_id,
                                                 const std::vector<ci_configuration2>& configlist_unsorted,
                                                 const std::vector<size_t>& C2nodes_unsorted,
                                                 std::vector<size_t>& C2nodes_sorted)
{
  const auto& ref           = configlist_unsorted[ref_det_id];
  auto& configlist_sorted   = *ciConfigList;
  auto& data                = *detData;
  auto& pairs               = *uniquePairs;
  auto& virt_cols           = *unique_virt_cols_;
  auto& sign                = *DetSigns;

  const size_t nci = configlist_unsorted.size();
  std::set<std::pair<int, int>> pairs_set;
  std::set<int> virt_set;

  size_t nex_max = 0;
  std::vector<size_t> pos(NumPtcls);
  std::vector<size_t> ocp(NumPtcls);
  std::vector<size_t> uno(NumPtcls);
  std::map<int, std::vector<int>> dataMap;
  std::map<int, std::vector<int>> sortMap;
  std::vector<RealType> tmp_sign(nci, RealType(0));

  for (size_t i = 0; i < nci; ++i)
  {
    size_t nex  = 0;
    tmp_sign[i] = ref.calculateExcitations(configlist_unsorted[i], nex, pos, ocp, uno);
    nex_max     = std::max(nex, nex_max);
    dataMap[nex].push_back(static_cast<int>(nex));
    sortMap[nex].push_back(static_cast<int>(i));
    for (size_t k = 0; k < nex; ++k)
      dataMap[nex].push_back(static_cast<int>(pos[k]));
    for (size_t k = 0; k < nex; ++k)
      dataMap[nex].push_back(static_cast<int>(uno[k]));
    for (size_t k = 0; k < nex; ++k)
      dataMap[nex].push_back(static_cast<int>(ocp[k]));

    for (size_t k1 = 0; k1 < nex; ++k1)
      for (size_t k2 = 0; k2 < nex; ++k2)
        pairs_set.emplace(static_cast<int>(pos[k1]), static_cast<int>(uno[k2]));

    for (size_t k = 0; k < nex; ++k)
      virt_set.insert(static_cast<int>(uno[k]));
  }

  max_exc_level_ = static_cast<int>(nex_max);
  pairs.assign(pairs_set.begin(), pairs_set.end());
  virt_cols.assign(virt_set.begin(), virt_set.end());

  std::vector<size_t> det_idx_order;
  det_idx_order.reserve(nci);
  data.clear();
  for (const auto& [nex, det_idx_old] : sortMap)
  {
    data.insert(data.end(), dataMap[nex].begin(), dataMap[nex].end());
    det_idx_order.insert(det_idx_order.end(), det_idx_old.begin(), det_idx_old.end());
  }
  assert(det_idx_order.size() == nci);

  std::vector<size_t> det_idx_reverse(nci, 0);
  configlist_sorted.resize(nci);
  sign.resize(nci);
  for (size_t i = 0; i < nci; ++i)
  {
    det_idx_reverse[det_idx_order[i]] = i;
    configlist_sorted[i]              = configlist_unsorted[det_idx_order[i]];
    sign[i]                           = tmp_sign[det_idx_order[i]];
  }

  refdet_occup->resize(NumPtcls);
  for (int i = 0; i < NumPtcls; ++i)
    (*refdet_occup)[i] = configlist_unsorted[ref_det_id].occup[i];

  C2nodes_sorted.resize(C2nodes_unsorted.size());
  for (size_t i = 0; i < C2nodes_unsorted.size(); ++i)
    C2nodes_sorted[i] = det_idx_reverse[C2nodes_unsorted[i]];

  resize();
}

void MultiDiracDeterminantAdjoint::resize()
{
  const int nel     = NumPtcls;
  const int NumDets = getNumDets();
  assert(nel > 0);
  assert(NumDets > 0);

  psiM.resize(nel, NumOrbitals);
  dpsiM.resize(nel, NumOrbitals);
  d2psiM.resize(nel, NumOrbitals);
  TpsiM.resize(NumOrbitals, nel);

  psiV.resize(NumOrbitals);
  dpsiV.resize(NumOrbitals);
  d2psiV.resize(NumOrbitals);

  if (is_spinor_)
  {
    dspin_psiM.resize(nel, NumOrbitals);
    dspin_psiV.resize(NumOrbitals);
  }

  psiMinv.resize(nel, nel);
  table_matrix_.resize(nel, NumOrbitals);
  G_adjoint_.resize(nel, NumOrbitals);
  ratios_to_ref_.resize(NumDets);
  g_e_vec_.resize(NumOrbitals);
  u_vec_.resize(NumOrbitals);
  psiV_occ_.resize(nel);
  workV1_.resize(nel);
  workV2_.resize(nel);
  c_e_buf_.resize(nel);
  WorkSpace_.resize(nel);
  Pivot_.resize(nel);
  cof_work_.resize(static_cast<size_t>(max_exc_level_) * static_cast<size_t>(max_exc_level_));
  det_calculator_.resize(std::max(1, max_exc_level_));
}

void MultiDiracDeterminantAdjoint::invertRefDetFromPsiM()
{
  ScopedTimer local_timer(inverse_timer_);
  const auto& occ = *refdet_occup;
  for (int i = 0; i < NumPtcls; ++i)
  {
    const size_t col = occ[i];
    for (int e = 0; e < NumPtcls; ++e)
      psiMinv(e, i) = static_cast<PsiValue>(psiM(e, col));
  }
  InvertWithLog(psiMinv.data(), NumPtcls, NumPtcls, WorkSpace_.data(), Pivot_.data(), log_value_ref_det_);
}

void MultiDiracDeterminantAdjoint::buildFullTableMatrix()
{
  ScopedTimer local_timer(buildTable_timer_);
  const auto& virt_cols = *unique_virt_cols_;
  for (const int J : virt_cols)
  {
    const ValueType* psi_J = TpsiM[J];
    for (int I = 0; I < NumPtcls; ++I)
    {
      const PsiValue* inv_I = psiMinv[I];
      PsiValue sum(0);
      for (int e = 0; e < NumPtcls; ++e)
        sum += inv_I[e] * static_cast<PsiValue>(psi_J[e]);
      table_matrix_(I, J) = sum;
    }
  }
}

void MultiDiracDeterminantAdjoint::evaluateRatiosFromTable()
{
  const int* it          = detData->data();
  const size_t nitems    = DetSigns->size();
  const auto& sign       = *DetSigns;
  ratios_to_ref_[0]      = PsiValue(1);
  for (size_t k = 0; k < nitems; ++k)
  {
    const int n = *it;
    if (k != ReferenceDeterminant)
    {
      const PsiValue det_k = det_calculator_.evaluate(table_matrix_, it + 1, n);
      ratios_to_ref_[k]    = static_cast<PsiValue>(sign[k]) * det_k;
    }
    it += 3 * n + 1;
  }
}

void MultiDiracDeterminantAdjoint::evaluateForWalkerMove(const ParticleSet& P, bool fromScratch)
{
  ScopedTimer local_timer(evalWalker_timer_);
  if (fromScratch)
    Phi->evaluate_notranspose(P, FirstIndex, LastIndex, psiM, dpsiM, d2psiM);

  for (int e = 0; e < NumPtcls; ++e)
    for (int J = 0; J < NumOrbitals; ++J)
      TpsiM(J, e) = psiM(e, J);

  invertRefDetFromPsiM();
  buildFullTableMatrix();
  evaluateRatiosFromTable();
}

void MultiDiracDeterminantAdjoint::evaluateForWalkerMoveWithSpin(const ParticleSet& P, bool fromScratch)
{
  ScopedTimer local_timer(evalWalker_timer_);
  if (fromScratch)
    Phi->evaluate_notranspose_spin(P, FirstIndex, LastIndex, psiM, dpsiM, d2psiM, dspin_psiM);

  for (int e = 0; e < NumPtcls; ++e)
    for (int J = 0; J < NumOrbitals; ++J)
      TpsiM(J, e) = psiM(e, J);

  invertRefDetFromPsiM();
  buildFullTableMatrix();
  evaluateRatiosFromTable();
}

void MultiDiracDeterminantAdjoint::buildAdjoint(const Vector<PsiValue>& eff_C, bool recompute_ratios)
{
  ScopedTimer local_timer(buildAdjoint_timer_);
  for (const auto& [I, J] : *uniquePairs)
    G_adjoint_(I, J) = PsiValue(0);

  const int* it       = detData->data();
  const size_t nitems = DetSigns->size();
  const auto& sign    = *DetSigns;
  PsiValue R_acc(0);

  for (size_t k = 0; k < nitems; ++k)
  {
    const int n = *it;
    if (k == ReferenceDeterminant)
    {
      if (recompute_ratios)
        ratios_to_ref_[0] = PsiValue(1);
      R_acc += eff_C[0];
    }
    else
    {
      const PsiValue c_k = eff_C[k];
      if (c_k != PsiValue(0))
      {
        const PsiValue det_k = det_calculator_.evaluateWithCofactors(table_matrix_, it + 1, n, cof_work_.data());
        const PsiValue s_k   = static_cast<PsiValue>(sign[k]);
        const PsiValue r_k   = s_k * det_k;
        if (recompute_ratios)
          ratios_to_ref_[k] = r_k;
        R_acc += c_k * r_k;

        const PsiValue w = c_k * s_k;
        const int* pos   = it + 1;
        const int* uno   = it + 1 + n;
        for (int r = 0; r < n; ++r)
        {
          const int I = pos[r];
          for (int c = 0; c < n; ++c)
            G_adjoint_(I, uno[c]) += w * cof_work_[r * n + c];
        }
      }
      else if (recompute_ratios)
      {
        const PsiValue det_k = det_calculator_.evaluate(table_matrix_, it + 1, n);
        ratios_to_ref_[k]    = static_cast<PsiValue>(sign[k]) * det_k;
      }
    }
    it += 3 * n + 1;
  }

  R_adjoint_ = R_acc;
}

void MultiDiracDeterminantAdjoint::computeLinearFunctional(int e)
{
  const auto& virt_cols = *unique_virt_cols_;
  const auto& occ       = *refdet_occup;

  for (const int J : virt_cols)
    g_e_vec_[J] = PsiValue(0);

  for (const auto& [I, J] : *uniquePairs)
    g_e_vec_[J] += psiMinv(I, e) * G_adjoint_(I, J);

  std::fill(u_vec_.begin(), u_vec_.end(), PsiValue(0));
  for (const int J : virt_cols)
    u_vec_[J] = g_e_vec_[J];

  for (int I = 0; I < NumPtcls; ++I)
  {
    PsiValue h_I(0);
    for (const int J : virt_cols)
      h_I += table_matrix_(I, J) * g_e_vec_[J];
    u_vec_[occ[I]] += R_adjoint_ * psiMinv(I, e) - h_I;
  }
}

MultiDiracDeterminantAdjoint::GradType MultiDiracDeterminantAdjoint::evalGradFromAdjoint(int iat)
{
  const int e = iat - FirstIndex;
  assert(e >= 0 && e < NumPtcls);
  computeLinearFunctional(e);

  TinyVector<PsiValue, DIM> g_acc(PsiValue(0));
  const GradType* dpsi_row = dpsiM[e];
  for (int J = 0; J < NumOrbitals; ++J)
  {
    const PsiValue uJ = u_vec_[J];
    if (uJ != PsiValue(0))
      for (int d = 0; d < DIM; ++d)
        g_acc[d] += uJ * static_cast<PsiValue>(dpsi_row[J][d]);
  }

  const PsiValue inv_R = PsiValue(1) / R_adjoint_;
  GradType grad;
  for (int d = 0; d < DIM; ++d)
    grad[d] = static_cast<ValueType>(g_acc[d] * inv_R);
  return grad;
}

MultiDiracDeterminantAdjoint::GradType MultiDiracDeterminantAdjoint::evalGradWithSpinFromAdjoint(int iat,
                                                                                                 ComplexType& spingrad)
{
  const int e = iat - FirstIndex;
  assert(e >= 0 && e < NumPtcls);
  computeLinearFunctional(e);

  TinyVector<PsiValue, DIM> g_acc(PsiValue(0));
  PsiValue sg_acc(0);
  const GradType* dpsi_row    = dpsiM[e];
  const ValueType* dspin_row  = is_spinor_ ? dspin_psiM[e] : nullptr;
  for (int J = 0; J < NumOrbitals; ++J)
  {
    const PsiValue uJ = u_vec_[J];
    if (uJ != PsiValue(0))
    {
      for (int d = 0; d < DIM; ++d)
        g_acc[d] += uJ * static_cast<PsiValue>(dpsi_row[J][d]);
      if (is_spinor_)
        sg_acc += uJ * static_cast<PsiValue>(dspin_row[J]);
    }
  }

  const PsiValue inv_R = PsiValue(1) / R_adjoint_;
  GradType grad;
  for (int d = 0; d < DIM; ++d)
    grad[d] = static_cast<ValueType>(g_acc[d] * inv_R);

  if (is_spinor_)
  {
    const PsiValue sg = sg_acc * inv_R;
    spingrad          = ComplexType(static_cast<RealType>(std::real(sg)), static_cast<RealType>(std::imag(sg)));
  }
  else
    spingrad = ComplexType(0);

  return grad;
}

void MultiDiracDeterminantAdjoint::evalGradLaplAllFromAdjoint(ParticleSet::ParticleGradient& G,
                                                              ParticleSet::ParticleLaplacian& L)
{
  const PsiValue inv_R = PsiValue(1) / R_adjoint_;
  for (int e = 0; e < NumPtcls; ++e)
  {
    computeLinearFunctional(e);
    TinyVector<PsiValue, DIM> g_acc(PsiValue(0));
    PsiValue l_acc(0);
    const GradType* dpsi_row   = dpsiM[e];
    const ValueType* d2psi_row = d2psiM[e];
    for (int J = 0; J < NumOrbitals; ++J)
    {
      const PsiValue uJ = u_vec_[J];
      if (uJ != PsiValue(0))
      {
        for (int d = 0; d < DIM; ++d)
          g_acc[d] += uJ * static_cast<PsiValue>(dpsi_row[J][d]);
        l_acc += uJ * static_cast<PsiValue>(d2psi_row[J]);
      }
    }
    const int iat = FirstIndex + e;
    for (int d = 0; d < DIM; ++d)
      G[iat][d] = static_cast<ValueType>(g_acc[d] * inv_R);
    L[iat] = static_cast<ValueType>(l_acc * inv_R);
  }
}

MultiDiracDeterminantAdjoint::PsiValue MultiDiracDeterminantAdjoint::evalRatioFromAdjoint(const ParticleSet& P, int iat)
{
  UpdateMode   = ORB_PBYP_RATIO;
  WorkingIndex = iat - FirstIndex;
  assert(WorkingIndex >= 0 && WorkingIndex < NumPtcls);

  Phi->evaluateValue(P, iat, psiV);
  computeLinearFunctional(WorkingIndex);

  PsiValue psi_new(0);
  for (int J = 0; J < NumOrbitals; ++J)
    psi_new += u_vec_[J] * static_cast<PsiValue>(psiV[J]);

  return psi_new / R_adjoint_;
}

MultiDiracDeterminantAdjoint::PsiValue MultiDiracDeterminantAdjoint::evalRatioGradFromAdjoint(const ParticleSet& P,
                                                                                              int iat,
                                                                                              GradType& grad_new)
{
  UpdateMode   = ORB_PBYP_PARTIAL;
  WorkingIndex = iat - FirstIndex;
  assert(WorkingIndex >= 0 && WorkingIndex < NumPtcls);

  Phi->evaluateVGL(P, iat, psiV, dpsiV, d2psiV);
  computeLinearFunctional(WorkingIndex);

  PsiValue psi_new(0);
  TinyVector<PsiValue, DIM> g_acc(PsiValue(0));
  for (int J = 0; J < NumOrbitals; ++J)
  {
    const PsiValue uJ = u_vec_[J];
    if (uJ != PsiValue(0))
    {
      psi_new += uJ * static_cast<PsiValue>(psiV[J]);
      for (int d = 0; d < DIM; ++d)
        g_acc[d] += uJ * static_cast<PsiValue>(dpsiV[J][d]);
    }
  }

  if (psi_new != PsiValue(0))
  {
    const PsiValue inv_psi = PsiValue(1) / psi_new;
    for (int d = 0; d < DIM; ++d)
      grad_new[d] = static_cast<ValueType>(g_acc[d] * inv_psi);
  }
  else
    grad_new = GradType(0);

  return psi_new / R_adjoint_;
}

MultiDiracDeterminantAdjoint::PsiValue MultiDiracDeterminantAdjoint::evalRatioGradWithSpinFromAdjoint(
    const ParticleSet& P,
    int iat,
    GradType& grad_new,
    ComplexType& spingrad_new)
{
  UpdateMode   = ORB_PBYP_PARTIAL;
  WorkingIndex = iat - FirstIndex;
  assert(WorkingIndex >= 0 && WorkingIndex < NumPtcls);

  if (is_spinor_)
    Phi->evaluateVGL_spin(P, iat, psiV, dpsiV, d2psiV, dspin_psiV);
  else
    Phi->evaluateVGL(P, iat, psiV, dpsiV, d2psiV);

  computeLinearFunctional(WorkingIndex);

  PsiValue psi_new(0);
  TinyVector<PsiValue, DIM> g_acc(PsiValue(0));
  PsiValue sg_acc(0);
  for (int J = 0; J < NumOrbitals; ++J)
  {
    const PsiValue uJ = u_vec_[J];
    if (uJ != PsiValue(0))
    {
      psi_new += uJ * static_cast<PsiValue>(psiV[J]);
      for (int d = 0; d < DIM; ++d)
        g_acc[d] += uJ * static_cast<PsiValue>(dpsiV[J][d]);
      if (is_spinor_)
        sg_acc += uJ * static_cast<PsiValue>(dspin_psiV[J]);
    }
  }

  if (psi_new != PsiValue(0))
  {
    const PsiValue inv_psi = PsiValue(1) / psi_new;
    for (int d = 0; d < DIM; ++d)
      grad_new[d] = static_cast<ValueType>(g_acc[d] * inv_psi);
    if (is_spinor_)
    {
      const PsiValue sg = sg_acc * inv_psi;
      spingrad_new      = ComplexType(static_cast<RealType>(std::real(sg)), static_cast<RealType>(std::imag(sg)));
    }
    else
      spingrad_new = ComplexType(0);
  }
  else
  {
    grad_new     = GradType(0);
    spingrad_new = ComplexType(0);
  }

  return psi_new / R_adjoint_;
}

void MultiDiracDeterminantAdjoint::evalRatiosVPFromAdjoint(const VirtualParticleSet& VP, std::vector<ValueType>& ratios)
{
  const int e = VP.refPtcl - FirstIndex;
  assert(e >= 0 && e < NumPtcls);
  computeLinearFunctional(e);

  const PsiValue inv_R = PsiValue(1) / R_adjoint_;
  const int nq         = VP.getTotalNum();
  for (int q = 0; q < nq; ++q)
  {
    Phi->evaluateValue(VP, q, psiV);
    PsiValue psi_q(0);
    for (int J = 0; J < NumOrbitals; ++J)
      psi_q += u_vec_[J] * static_cast<PsiValue>(psiV[J]);
    ratios[q] = static_cast<ValueType>(psi_q * inv_R);
  }
}

void MultiDiracDeterminantAdjoint::evalSpinorRatiosVPFromAdjoint(
    const VirtualParticleSet& VP,
    const std::pair<ValueVector, ValueVector>& spinor_multiplier,
    std::vector<ValueType>& ratios)
{
  const int e = VP.refPtcl - FirstIndex;
  assert(e >= 0 && e < NumPtcls);
  computeLinearFunctional(e);

  const PsiValue inv_R = PsiValue(1) / R_adjoint_;
  ValueVector invRow(NumOrbitals);
  for (int J = 0; J < NumOrbitals; ++J)
    invRow[J] = static_cast<ValueType>(u_vec_[J] * inv_R);

  Phi->evaluateDetSpinorRatios(VP, psiV, spinor_multiplier, invRow, ratios);
}

void MultiDiracDeterminantAdjoint::acceptMove(const ParticleSet& P, int iat)
{
  const int e = iat - FirstIndex;
  assert(e >= 0 && e < NumPtcls);
  assert(P.isSpinor() == is_spinor_);

  const auto& occ = *refdet_occup;
  PsiValue r0(0);
  for (int I = 0; I < NumPtcls; ++I)
  {
    psiV_occ_[I] = static_cast<PsiValue>(psiV[occ[I]]);
    c_e_buf_[I]  = psiMinv(I, e);
    r0 += c_e_buf_[I] * psiV_occ_[I];
  }

  // Update orbital value and derivative matrices for electron e
  for (int J = 0; J < NumOrbitals; ++J)
  {
    psiM(e, J)  = psiV[J];
    TpsiM(J, e) = psiV[J];
  }
  if (UpdateMode != ORB_PBYP_RATIO)
  {
    for (int J = 0; J < NumOrbitals; ++J)
    {
      dpsiM(e, J)  = dpsiV[J];
      d2psiM(e, J) = d2psiV[J];
    }
    if (is_spinor_)
      for (int J = 0; J < NumOrbitals; ++J)
        dspin_psiM(e, J) = dspin_psiV[J];
  }

  constexpr QTFull::RealType node_tol = QTFull::RealType(1e-6);
  if (std::abs(r0) > node_tol)
  {
    InverseUpdateByColumn(psiMinv, psiV_occ_, workV1_, workV2_, e, r0);
    log_value_ref_det_ += convertValueToLog(r0);

    // Rank-1 update of table_matrix_: T'(I, J) = T(I, J) + (c_e[I] / r0) * (v_J - sum_{I'} v_occ[I'] T(I', J))
    const PsiValue inv_r0 = PsiValue(1) / r0;
    for (const int J : *unique_virt_cols_)
    {
      PsiValue w_J = static_cast<PsiValue>(psiV[J]);
      for (int I = 0; I < NumPtcls; ++I)
        w_J -= psiV_occ_[I] * table_matrix_(I, J);
      const PsiValue scale = w_J * inv_r0;
      for (int I = 0; I < NumPtcls; ++I)
        table_matrix_(I, J) += c_e_buf_[I] * scale;
    }
  }
  else
  {
    // Near a node of the reference determinant: rebuild inverse and table from scratch
    invertRefDetFromPsiM();
    buildFullTableMatrix();
  }
}

void MultiDiracDeterminantAdjoint::registerData(ParticleSet& P, WFBufferType& buf)
{
  assert(P.isSpinor() == is_spinor_);
  ValueType* dpsiM_first = &(dpsiM(0, 0)[0]);
  ValueType* dpsiM_last  = dpsiM_first + NumPtcls * NumOrbitals * DIM;

  buf.add(psiM.first_address(), psiM.last_address());
  buf.add(dpsiM_first, dpsiM_last);
  buf.add(d2psiM.first_address(), d2psiM.last_address());
  buf.add(psiMinv.first_address(), psiMinv.last_address());
  buf.add(log_value_ref_det_);
  buf.add(ratios_to_ref_.first_address(), ratios_to_ref_.last_address());
  if (is_spinor_)
    buf.add(dspin_psiM.first_address(), dspin_psiM.last_address());
}

void MultiDiracDeterminantAdjoint::updateBuffer(ParticleSet& P, WFBufferType& buf, bool fromscratch)
{
  assert(P.isSpinor() == is_spinor_);
  if (is_spinor_)
    evaluateForWalkerMoveWithSpin(P, fromscratch);
  else
    evaluateForWalkerMove(P, fromscratch);

  ValueType* dpsiM_first = &(dpsiM(0, 0)[0]);
  ValueType* dpsiM_last  = dpsiM_first + NumPtcls * NumOrbitals * DIM;

  buf.put(psiM.first_address(), psiM.last_address());
  buf.put(dpsiM_first, dpsiM_last);
  buf.put(d2psiM.first_address(), d2psiM.last_address());
  buf.put(psiMinv.first_address(), psiMinv.last_address());
  buf.put(log_value_ref_det_);
  buf.put(ratios_to_ref_.first_address(), ratios_to_ref_.last_address());
  if (is_spinor_)
    buf.put(dspin_psiM.first_address(), dspin_psiM.last_address());
}

void MultiDiracDeterminantAdjoint::copyFromBuffer(ParticleSet& P, WFBufferType& buf)
{
  assert(P.isSpinor() == is_spinor_);
  ValueType* dpsiM_first = &(dpsiM(0, 0)[0]);
  ValueType* dpsiM_last  = dpsiM_first + NumPtcls * NumOrbitals * DIM;

  buf.get(psiM.first_address(), psiM.last_address());
  buf.get(dpsiM_first, dpsiM_last);
  buf.get(d2psiM.first_address(), d2psiM.last_address());
  buf.get(psiMinv.first_address(), psiMinv.last_address());
  buf.get(log_value_ref_det_);
  buf.get(ratios_to_ref_.first_address(), ratios_to_ref_.last_address());
  if (is_spinor_)
    buf.get(dspin_psiM.first_address(), dspin_psiM.last_address());

  for (int e = 0; e < NumPtcls; ++e)
    for (int J = 0; J < NumOrbitals; ++J)
      TpsiM(J, e) = psiM(e, J);

  buildFullTableMatrix();
}

} // namespace qmcplusplus

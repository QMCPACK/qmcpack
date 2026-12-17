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
#ifndef QMC_COMPLEX
#include "QMCWaveFunctions/RotatedSPOs.h"
#endif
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
  ciConfigList                = std::make_shared<std::vector<ci_configuration2>>();
  refdet_occup                = std::make_shared<std::vector<size_t>>();
  detData                     = std::make_shared<std::vector<int>>();
  detData_packed_             = std::make_shared<std::vector<int>>();
  unique_virt_cols_           = std::make_shared<std::vector<int>>();
  DetSigns                    = std::make_shared<std::vector<RealType>>();
  ndets_per_excitation_level_ = std::make_shared<std::vector<int>>();
  excitation_tree_            = std::make_shared<ExcitationTree<RealType>>();
  high_exc_dets_              = std::make_shared<std::vector<std::pair<size_t, size_t>>>();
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
      detData_packed_(s.detData_packed_),
      unique_virt_cols_(s.unique_virt_cols_),
      DetSigns(s.DetSigns),
      ndets_per_excitation_level_(s.ndets_per_excitation_level_),
      excitation_tree_(s.excitation_tree_),
      high_exc_dets_(s.high_exc_dets_),
      max_exc_level_(s.max_exc_level_),
      lookup_tbl_(s.lookup_tbl_),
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
  const auto& ref         = configlist_unsorted[ref_det_id];
  auto& configlist_sorted = *ciConfigList;
  auto& data              = *detData;
  auto& data_packed       = *detData_packed_;
  auto& virt_cols         = *unique_virt_cols_;
  auto& sign              = *DetSigns;

  const size_t nci = configlist_unsorted.size();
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

    for (size_t k = 0; k < nex; ++k)
      virt_set.insert(static_cast<int>(uno[k]));
  }

  max_exc_level_ = static_cast<int>(nex_max);
  virt_cols.assign(virt_set.begin(), virt_set.end());
  ndets_per_excitation_level_->assign(nex_max + 1, 0);

  std::vector<int> orb_to_virt(NumOrbitals, -1);
  for (size_t v = 0; v < virt_cols.size(); ++v)
    orb_to_virt[virt_cols[v]] = static_cast<int>(v);

  std::vector<size_t> det_idx_order;
  det_idx_order.reserve(nci);
  data.clear();
  for (const auto& [nex, det_idx_old] : sortMap)
  {
    data.insert(data.end(), dataMap[nex].begin(), dataMap[nex].end());
    det_idx_order.insert(det_idx_order.end(), det_idx_old.begin(), det_idx_old.end());
    (*ndets_per_excitation_level_)[nex] = static_cast<int>(det_idx_old.size());
  }
  assert(det_idx_order.size() == nci);

  // Build packed copy of detData with virtual orbital indices mapped into [0, n_virt),
  // and record high-order excitations (> ExcitationTree::MaxTreeLevel) for O(n^3) LU evaluation.
  data_packed = data;
  high_exc_dets_->clear();
  for (size_t k = 0, off = 0; off < data_packed.size(); ++k)
  {
    const int n = data_packed[off];
    for (int c = 0; c < n; ++c)
    {
      const int v = orb_to_virt[data_packed[off + 1 + n + c]];
      assert(v >= 0);
      data_packed[off + 1 + n + c] = v;
    }
    if (n > ExcitationTree<RealType>::MaxTreeLevel)
      high_exc_dets_->emplace_back(k, off);
    off += static_cast<size_t>(3 * n + 1);
  }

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

  excitation_tree_->build(*detData_packed_, *DetSigns);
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

  psiV.resize(NumOrbitals);
  dpsiV.resize(NumOrbitals);
  d2psiV.resize(NumOrbitals);

  if (is_spinor_)
  {
    dspin_psiM.resize(nel, NumOrbitals);
    dspin_psiV.resize(NumOrbitals);
  }

  const int n_virt = static_cast<int>(unique_virt_cols_->size());
  psiMinv.resize(nel, nel);
  ref_mat_.resize(nel, nel);
  psiM_virt_.resize(nel, n_virt);
  table_matrix_.resize(nel, n_virt);
  G_adjoint_.resize(nel, n_virt);
  G_all_.resize(nel, n_virt);
  H_all_.resize(nel, nel);
  ratios_to_ref_.resize(NumDets);
  g_virt_.resize(n_virt);
  w_virt_.resize(n_virt);
  h_occ_.resize(nel);
  u_vec_.resize(NumOrbitals);
  vp_inv_row_.resize(NumOrbitals);
  weighted_psiV_.resize(NumOrbitals);
  psiV_occ_.resize(nel);
  workV1_.resize(nel);
  workV2_.resize(nel);
  c_e_buf_.resize(nel);
  tree_val_.resize(excitation_tree_->getNumNodes());
  tree_adj_.resize(excitation_tree_->getNumNodes());
  if (!high_exc_dets_->empty())
  {
    lu_mat_.resize(static_cast<size_t>(max_exc_level_) * max_exc_level_);
    lu_pivot_.resize(max_exc_level_);
    lu_work_.resize(max_exc_level_);
  }
  cached_u_electron_ = -1;
}

void MultiDiracDeterminantAdjoint::invertRefDetFromPsiM()
{
  ScopedTimer local_timer(inverse_timer_);
  const auto& occ = *refdet_occup;
  for (int e = 0; e < NumPtcls; ++e)
    for (int I = 0; I < NumPtcls; ++I)
      ref_mat_(e, I) = psiM(e, occ[I]);
  det_inverter_.invert_transpose(ref_mat_, psiMinv, log_value_ref_det_);
  cached_u_electron_ = -1;
}

void MultiDiracDeterminantAdjoint::buildFullTableMatrix()
{
  ScopedTimer local_timer(buildTable_timer_);
  cached_u_electron_    = -1;
  const auto& virt_cols = *unique_virt_cols_;
  const int n_virt      = static_cast<int>(virt_cols.size());
  if (n_virt == 0)
    return;

  for (int e = 0; e < NumPtcls; ++e)
  {
    const ValueType* psi_e = psiM[e];
    ValueType* dst         = psiM_virt_[e];
    for (int v = 0; v < n_virt; ++v)
      dst[v] = psi_e[virt_cols[v]];
  }

  // Row-major: table_matrix_(I, v) = sum_e psiMinv(e, I) * psiM_virt_(e, v)
  // Col-major: table_matrix_^T(v, I) = psiM_virt_^T(v, e) * (psiMinv^T)^T(e, I)
  BLAS::gemm('N', 'T', n_virt, NumPtcls, NumPtcls, ValueType(1), psiM_virt_.data(), n_virt, psiMinv.data(), NumPtcls,
             ValueType(0), table_matrix_.data(), n_virt);
}

void MultiDiracDeterminantAdjoint::evaluateRatiosFromTable()
{
  excitation_tree_->evaluateRatios(table_matrix_, tree_val_, ratios_to_ref_);
  if (high_exc_dets_->empty())
    return;

  const auto& data  = *detData_packed_;
  const auto& signs = *DetSigns;
  for (const auto& [k, off] : *high_exc_dets_)
  {
    const int n     = data[off];
    const int* rows = data.data() + off + 1;
    const int* cols = rows + n;
    ValueType* M    = lu_mat_.data();
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j)
        M[i * n + j] = table_matrix_(rows[i], cols[j]);
    ratios_to_ref_[k] = static_cast<ValueType>(signs[k]) * Determinant(M, n, n, lu_pivot_.data());
  }
}

void MultiDiracDeterminantAdjoint::evaluateForWalkerMove(const ParticleSet& P, bool fromScratch)
{
  ScopedTimer local_timer(evalWalker_timer_);
  if (fromScratch)
  {
    Phi->evaluate_notranspose(P, FirstIndex, LastIndex, psiM, dpsiM, d2psiM);
    derivs_dirty_ = false;
  }

  invertRefDetFromPsiM();
  buildFullTableMatrix();
  evaluateRatiosFromTable();
}

void MultiDiracDeterminantAdjoint::evaluateForWalkerMoveWithSpin(const ParticleSet& P, bool fromScratch)
{
  ScopedTimer local_timer(evalWalker_timer_);
  if (fromScratch)
  {
    Phi->evaluate_notranspose_spin(P, FirstIndex, LastIndex, psiM, dpsiM, d2psiM, dspin_psiM);
    derivs_dirty_ = false;
  }

  invertRefDetFromPsiM();
  buildFullTableMatrix();
  evaluateRatiosFromTable();
}

void MultiDiracDeterminantAdjoint::buildAdjoint(const ValueVector& eff_C, bool recompute_ratios)
{
  ScopedTimer local_timer(buildAdjoint_timer_);
  R_adjoint_ = excitation_tree_->evaluateAdjoint(table_matrix_, eff_C, recompute_ratios, tree_val_, tree_adj_,
                                                 ratios_to_ref_, G_adjoint_);
  if (!high_exc_dets_->empty())
  {
    const auto& data  = *detData_packed_;
    const auto& signs = *DetSigns;
    for (const auto& [k, off] : *high_exc_dets_)
    {
      const int n          = data[off];
      const int* rows      = data.data() + off + 1;
      const int* cols      = rows + n;
      const ValueType c_k  = eff_C[k];
      const ValueType s_k  = static_cast<ValueType>(signs[k]);
      ValueType* M         = lu_mat_.data();
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
          M[i * n + j] = table_matrix_(rows[i], cols[j]);

      if (c_k == ValueType(0))
      {
        if (recompute_ratios)
          ratios_to_ref_[k] = s_k * Determinant(M, n, n, lu_pivot_.data());
        continue;
      }

      // Row-major M holds A; Invert computes det(A) and A^{-1} in place, so cof(A)_{i,j} = det(A) * M[j*n + i].
      const ValueType det = Invert(M, n, n, lu_work_.data(), lu_pivot_.data());
      const ValueType r_k = s_k * det;
      if (recompute_ratios)
        ratios_to_ref_[k] = r_k;
      R_adjoint_ += c_k * r_k;

      const ValueType scale = c_k * s_k * det;
      for (int i = 0; i < n; ++i)
      {
        ValueType* G_row = G_adjoint_[rows[i]];
        for (int j = 0; j < n; ++j)
          G_row[cols[j]] += scale * M[j * n + i];
      }
    }
  }
  cached_u_electron_ = -1;
}

template<typename DTElementFn>
void MultiDiracDeterminantAdjoint::evalHighExcTangent(DTElementFn&& dT_at, ValueType k0, ValueVector& out)
{
  const auto& data  = *detData_packed_;
  const auto& signs = *DetSigns;
  for (const auto& [k, off] : *high_exc_dets_)
  {
    const int n     = data[off];
    const int* rows = data.data() + off + 1;
    const int* cols = rows + n;
    ValueType* M    = lu_mat_.data();
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j)
        M[i * n + j] = table_matrix_(rows[i], cols[j]);

    const ValueType det = Invert(M, n, n, lu_work_.data(), lu_pivot_.data());
    ValueType tr_inv_dT(0);
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j)
        tr_inv_dT += M[j * n + i] * dT_at(rows[i], cols[j]);
    out[k] = static_cast<ValueType>(signs[k]) * det * (k0 + tr_inv_dT);
  }
}

void MultiDiracDeterminantAdjoint::computeLinearFunctional(int e)
{
  if (cached_u_electron_ == e)
    return;

  const auto& virt_cols  = *unique_virt_cols_;
  const int n_virt       = static_cast<int>(virt_cols.size());
  const auto& occ        = *refdet_occup;
  const ValueType* inv_e = psiMinv[e];

  std::fill(u_vec_.begin(), u_vec_.end(), ValueType(0));

  if (n_virt > 0)
  {
    // g_virt_[v] = sum_I G_adjoint_(I, v) * inv_e[I]
    BLAS::gemv('N', n_virt, NumPtcls, ValueType(1), G_adjoint_.data(), n_virt, inv_e, 1, ValueType(0), g_virt_.data(),
               1);
    // h_occ_[I] = sum_v table_matrix_(I, v) * g_virt_[v]
    BLAS::gemv('T', n_virt, NumPtcls, ValueType(1), table_matrix_.data(), n_virt, g_virt_.data(), 1, ValueType(0),
               h_occ_.data(), 1);

    for (int v = 0; v < n_virt; ++v)
      u_vec_[virt_cols[v]] = g_virt_[v];
    for (int I = 0; I < NumPtcls; ++I)
      u_vec_[occ[I]] += R_adjoint_ * inv_e[I] - h_occ_[I];
  }
  else
  {
    for (int I = 0; I < NumPtcls; ++I)
      u_vec_[occ[I]] += R_adjoint_ * inv_e[I];
  }

  cached_u_electron_ = e;
}

MultiDiracDeterminantAdjoint::GradType MultiDiracDeterminantAdjoint::evalGradFromAdjoint(int iat)
{
  const int e = iat - FirstIndex;
  assert(e >= 0 && e < NumPtcls);
  computeLinearFunctional(e);

  QTFull::GradType g_acc(0);
  const GradType* dpsi_row = dpsiM[e];
  for (int J = 0; J < NumOrbitals; ++J)
  {
    const PsiValue uJ = static_cast<PsiValue>(u_vec_[J]);
    if (uJ != PsiValue(0))
      for (int d = 0; d < DIM; ++d)
        g_acc[d] += uJ * static_cast<PsiValue>(dpsi_row[J][d]);
  }

  const PsiValue inv_R = PsiValue(1) / static_cast<PsiValue>(R_adjoint_);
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

  QTFull::GradType g_acc(0);
  PsiValue sg_acc(0);
  const GradType* dpsi_row   = dpsiM[e];
  const ValueType* dspin_row = is_spinor_ ? dspin_psiM[e] : nullptr;
  for (int J = 0; J < NumOrbitals; ++J)
  {
    const PsiValue uJ = static_cast<PsiValue>(u_vec_[J]);
    if (uJ != PsiValue(0))
    {
      for (int d = 0; d < DIM; ++d)
        g_acc[d] += uJ * static_cast<PsiValue>(dpsi_row[J][d]);
      if (is_spinor_)
        sg_acc += uJ * static_cast<PsiValue>(dspin_row[J]);
    }
  }

  const PsiValue inv_R = PsiValue(1) / static_cast<PsiValue>(R_adjoint_);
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
  const auto& virt_cols = *unique_virt_cols_;
  const int n_virt      = static_cast<int>(virt_cols.size());
  const auto& occ       = *refdet_occup;
  const PsiValue inv_R  = PsiValue(1) / static_cast<PsiValue>(R_adjoint_);

  if (n_virt > 0)
  {
    // Row-major: G_all_(e, v) = sum_I psiMinv(e, I) * G_adjoint_(I, v)
    BLAS::gemm('N', 'N', n_virt, NumPtcls, NumPtcls, ValueType(1), G_adjoint_.data(), n_virt, psiMinv.data(), NumPtcls,
               ValueType(0), G_all_.data(), n_virt);
    // Row-major: H_all_(e, I) = sum_v G_all_(e, v) * table_matrix_(I, v)
    BLAS::gemm('T', 'N', NumPtcls, NumPtcls, n_virt, ValueType(1), table_matrix_.data(), n_virt, G_all_.data(), n_virt,
               ValueType(0), H_all_.data(), NumPtcls);
  }

  for (int e = 0; e < NumPtcls; ++e)
  {
    QTFull::GradType g_acc(0);
    PsiValue l_acc(0);
    const GradType* dpsi_row   = dpsiM[e];
    const ValueType* d2psi_row = d2psiM[e];
    const ValueType* inv_e     = psiMinv[e];

    if (n_virt > 0)
    {
      const ValueType* g_e = G_all_[e];
      const ValueType* h_e = H_all_[e];
      for (int v = 0; v < n_virt; ++v)
      {
        const PsiValue uJ = static_cast<PsiValue>(g_e[v]);
        const int J       = virt_cols[v];
        for (int d = 0; d < DIM; ++d)
          g_acc[d] += uJ * static_cast<PsiValue>(dpsi_row[J][d]);
        l_acc += uJ * static_cast<PsiValue>(d2psi_row[J]);
      }
      for (int I = 0; I < NumPtcls; ++I)
      {
        const PsiValue uJ = static_cast<PsiValue>(R_adjoint_ * inv_e[I] - h_e[I]);
        const size_t J    = occ[I];
        for (int d = 0; d < DIM; ++d)
          g_acc[d] += uJ * static_cast<PsiValue>(dpsi_row[J][d]);
        l_acc += uJ * static_cast<PsiValue>(d2psi_row[J]);
      }
    }
    else
    {
      for (int I = 0; I < NumPtcls; ++I)
      {
        const PsiValue uJ = static_cast<PsiValue>(R_adjoint_ * inv_e[I]);
        const size_t J    = occ[I];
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
    psi_new += static_cast<PsiValue>(u_vec_[J]) * static_cast<PsiValue>(psiV[J]);

  return psi_new / static_cast<PsiValue>(R_adjoint_);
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
  QTFull::GradType g_acc(0);
  for (int J = 0; J < NumOrbitals; ++J)
  {
    const PsiValue uJ = static_cast<PsiValue>(u_vec_[J]);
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

  return psi_new / static_cast<PsiValue>(R_adjoint_);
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
  QTFull::GradType g_acc(0);
  PsiValue sg_acc(0);
  for (int J = 0; J < NumOrbitals; ++J)
  {
    const PsiValue uJ = static_cast<PsiValue>(u_vec_[J]);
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

  return psi_new / static_cast<PsiValue>(R_adjoint_);
}

void MultiDiracDeterminantAdjoint::evalRatiosVPFromAdjoint(const VirtualParticleSet& VP, std::vector<ValueType>& ratios)
{
  const int e = VP.refPtcl - FirstIndex;
  assert(e >= 0 && e < NumPtcls);
  computeLinearFunctional(e);

  const PsiValue inv_R = PsiValue(1) / static_cast<PsiValue>(R_adjoint_);
  for (int J = 0; J < NumOrbitals; ++J)
    vp_inv_row_[J] = static_cast<ValueType>(static_cast<PsiValue>(u_vec_[J]) * inv_R);

  Phi->evaluateDetRatios(VP, psiV, vp_inv_row_, ratios);
}

void MultiDiracDeterminantAdjoint::evalSpinorRatiosVPFromAdjoint(
    const VirtualParticleSet& VP,
    const std::pair<ValueVector, ValueVector>& spinor_multiplier,
    std::vector<ValueType>& ratios)
{
  const int e = VP.refPtcl - FirstIndex;
  assert(e >= 0 && e < NumPtcls);
  computeLinearFunctional(e);

  const PsiValue inv_R = PsiValue(1) / static_cast<PsiValue>(R_adjoint_);
  for (int J = 0; J < NumOrbitals; ++J)
    vp_inv_row_[J] = static_cast<ValueType>(static_cast<PsiValue>(u_vec_[J]) * inv_R);

  Phi->evaluateDetSpinorRatios(VP, psiV, spinor_multiplier, vp_inv_row_, ratios);
}

void MultiDiracDeterminantAdjoint::acceptMove(const ParticleSet& P, int iat)
{
  const int e = iat - FirstIndex;
  assert(e >= 0 && e < NumPtcls);
  assert(P.isSpinor() == is_spinor_);

  const auto& occ        = *refdet_occup;
  const ValueType* inv_e = psiMinv[e];
  ValueType r0(0);
  for (int I = 0; I < NumPtcls; ++I)
  {
    psiV_occ_[I] = psiV[occ[I]];
    c_e_buf_[I]  = inv_e[I];
    r0 += inv_e[I] * psiV_occ_[I];
  }

  // Update orbital value and derivative matrices for electron e
  for (int J = 0; J < NumOrbitals; ++J)
    psiM(e, J) = psiV[J];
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
  else
  {
    derivs_dirty_ = true;
  }

  if (std::abs(r0) <= node_tol_)
  {
    invertRefDetFromPsiM();
    buildFullTableMatrix();
  }
  else
  {
    InverseUpdateByRow(psiMinv, psiV_occ_, workV1_, workV2_, e, r0);
    log_value_ref_det_ += convertValueToLog(static_cast<PsiValue>(r0));

    // Rank-1 update of table_matrix_: T'(I, v) = T(I, v) + (c_e[I] / r0) * (v_v - sum_{I'} v_occ[I'] T(I', v))
    const auto& virt_cols = *unique_virt_cols_;
    const int n_virt      = static_cast<int>(virt_cols.size());
    if (n_virt > 0)
    {
      for (int v = 0; v < n_virt; ++v)
        w_virt_[v] = psiV[virt_cols[v]];
      BLAS::gemv('N', n_virt, NumPtcls, ValueType(-1), table_matrix_.data(), n_virt, psiV_occ_.data(), 1, ValueType(1),
                 w_virt_.data(), 1);
      BLAS::ger(n_virt, NumPtcls, ValueType(1) / r0, w_virt_.data(), 1, c_e_buf_.data(), 1, table_matrix_.data(),
                n_virt);
    }
    cached_u_electron_ = -1;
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
  const bool recompute_spos = fromscratch || UpdateMode == ORB_PBYP_RATIO || derivs_dirty_;
  if (is_spinor_)
    evaluateForWalkerMoveWithSpin(P, recompute_spos);
  else
    evaluateForWalkerMove(P, recompute_spos);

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

  derivs_dirty_ = false;
  buildFullTableMatrix();
}

void MultiDiracDeterminantAdjoint::evaluateGradsLaplsAllDets(Matrix<GradType>& grads_out, Matrix<ValueType>& lapls_out)
{
  const int ndets       = getNumDets();
  const auto& occ       = *refdet_occup;
  const auto& virt_cols = *unique_virt_cols_;
  const int n_virt      = static_cast<int>(virt_cols.size());

  grads_out.resize(ndets, NumPtcls);
  lapls_out.resize(ndets, NumPtcls);

  // Precompute reference derivative ratios g0(e, d), l0(e) and orthogonalized virtual derivatives
  // wg(e * DIM + d, v) = dpsiM(e, virt_cols[v])[d] - sum_I dpsiM(e, occ[I])[d] * T(I, v)
  // wl(e, v)           = d2psiM(e, virt_cols[v])   - sum_I d2psiM(e, occ[I])   * T(I, v)
  std::vector<GradType> g0(NumPtcls);
  std::vector<ValueType> l0(NumPtcls);
  ValueMatrix wg(NumPtcls * DIM, n_virt);
  ValueMatrix wl(NumPtcls, n_virt);
  ValueMatrix dpsi_occ(NumPtcls * DIM, NumPtcls);
  ValueMatrix d2psi_occ(NumPtcls, NumPtcls);

  for (int e = 0; e < NumPtcls; ++e)
  {
    const ValueType* inv_e = psiMinv[e];
    GradType g0_e(0);
    ValueType l0_e(0);
    for (int I = 0; I < NumPtcls; ++I)
    {
      const ValueType inv_Ie = inv_e[I];
      const size_t oI        = occ[I];
      for (int d = 0; d < DIM; ++d)
      {
        const ValueType dg       = dpsiM(e, oI)[d];
        dpsi_occ(e * DIM + d, I) = dg;
        g0_e[d] += inv_Ie * dg;
      }
      const ValueType dl = d2psiM(e, oI);
      d2psi_occ(e, I)    = dl;
      l0_e += inv_Ie * dl;
    }
    g0[e] = g0_e;
    l0[e] = l0_e;

    for (int v = 0; v < n_virt; ++v)
    {
      const int J = virt_cols[v];
      for (int d = 0; d < DIM; ++d)
        wg(e * DIM + d, v) = dpsiM(e, J)[d];
      wl(e, v) = d2psiM(e, J);
    }
  }

  if (n_virt > 0)
  {
    BLAS::gemm('N', 'N', n_virt, NumPtcls * DIM, NumPtcls, ValueType(-1), table_matrix_.data(), n_virt, dpsi_occ.data(),
               NumPtcls, ValueType(1), wg.data(), n_virt);
    BLAS::gemm('N', 'N', n_virt, NumPtcls, NumPtcls, ValueType(-1), table_matrix_.data(), n_virt, d2psi_occ.data(),
               NumPtcls, ValueType(1), wl.data(), n_virt);
  }

  // Evaluate direction-independent DAG node values once, then propagate all (DIM + 1) * NumPtcls
  // rank-1 directional tangents in blocks of width BlockWidth (O(BlockWidth * V_dag) scratch).
  excitation_tree_->evaluateForward(table_matrix_, tree_val_);

  const int total_dirs = NumPtcls * (DIM + 1);
  std::vector<const ValueType*> a_all(total_dirs);
  std::vector<const ValueType*> b_all(total_dirs);
  std::vector<ValueType> r0_all(total_dirs);
  for (int e = 0; e < NumPtcls; ++e)
  {
    const ValueType* inv_e = psiMinv[e];
    const int base         = e * (DIM + 1);
    for (int d = 0; d < DIM; ++d)
    {
      a_all[base + d]  = inv_e;
      b_all[base + d]  = n_virt > 0 ? wg[e * DIM + d] : nullptr;
      r0_all[base + d] = g0[e][d];
    }
    a_all[base + DIM]  = inv_e;
    b_all[base + DIM]  = n_virt > 0 ? wl[e] : nullptr;
    r0_all[base + DIM] = l0[e];
  }

  constexpr int BlockWidth = 16;
  std::vector<ValueType> dval_batch;
  std::vector<ValueType> out_batch(static_cast<size_t>(ndets) * BlockWidth);

  for (int dir0 = 0; dir0 < total_dirs; dir0 += BlockWidth)
  {
    const int B = std::min(BlockWidth, total_dirs - dir0);
    excitation_tree_->evaluateForwardRank1Batch(table_matrix_, tree_val_, B, a_all.data() + dir0, b_all.data() + dir0,
                                                r0_all.data() + dir0, dval_batch, out_batch.data());
    for (int k = 0; k < ndets; ++k)
    {
      const ValueType* row_k = out_batch.data() + static_cast<size_t>(k) * B;
      for (int m = 0; m < B; ++m)
      {
        const int dir = dir0 + m;
        const int e   = dir / (DIM + 1);
        const int c   = dir % (DIM + 1);
        if (c < DIM)
          grads_out(k, e)[c] = row_k[m];
        else
          lapls_out(k, e) = row_k[m];
      }
    }
  }

  // Invert each high-excitation (n > MaxTreeLevel) submatrix once and contract with all directions
  if (!high_exc_dets_->empty())
  {
    const auto& data  = *detData_packed_;
    const auto& signs = *DetSigns;
    for (const auto& [k, off] : *high_exc_dets_)
    {
      const int n     = data[off];
      const int* rows = data.data() + off + 1;
      const int* cols = rows + n;
      ValueType* M    = lu_mat_.data();
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
          M[i * n + j] = table_matrix_(rows[i], cols[j]);

      const ValueType sdet = static_cast<ValueType>(signs[k]) * Invert(M, n, n, lu_work_.data(), lu_pivot_.data());
      for (int dir = 0; dir < total_dirs; ++dir)
      {
        const ValueType* a = a_all[dir];
        const ValueType* b = b_all[dir];
        ValueType tr_inv_dT(0);
        for (int i = 0; i < n; ++i)
        {
          const ValueType ai = a[rows[i]];
          for (int j = 0; j < n; ++j)
            tr_inv_dT += M[j * n + i] * ai * b[cols[j]];
        }
        const ValueType val = sdet * (r0_all[dir] + tr_inv_dT);
        const int e         = dir / (DIM + 1);
        const int c         = dir % (DIM + 1);
        if (c < DIM)
          grads_out(k, e)[c] = val;
        else
          lapls_out(k, e) = val;
      }
    }
  }
}

void MultiDiracDeterminantAdjoint::evaluateKineticDriftAllDets(const ParticleSet::ParticleGradient& A,
                                                               ValueVector& k_dets)
{
  const auto& occ       = *refdet_occup;
  const auto& virt_cols = *unique_virt_cols_;
  const int n_virt      = static_cast<int>(virt_cols.size());

  if (B_occ_.rows() != static_cast<size_t>(NumPtcls) || B_virt_.cols() != static_cast<size_t>(n_virt))
  {
    B_occ_.resize(NumPtcls, NumPtcls);
    B_virt_.resize(NumPtcls, n_virt);
    dT_.resize(NumPtcls, n_virt);
  }

  ValueType k0(0);
  for (int e = 0; e < NumPtcls; ++e)
  {
    const GradType& A_e      = A[FirstIndex + e];
    const GradType* dpsi_e   = dpsiM[e];
    const ValueType* d2psi_e = d2psiM[e];
    const ValueType* inv_e   = psiMinv[e];
    ValueType* B_occ_e       = B_occ_[e];

    for (int I = 0; I < NumPtcls; ++I)
    {
      const size_t oI = occ[I];
      ValueType val   = ValueType(-0.5) * d2psi_e[oI] - dot(A_e, dpsi_e[oI]);
      B_occ_e[I]      = val;
      k0 += inv_e[I] * val;
    }

    if (n_virt > 0)
    {
      ValueType* B_virt_e = B_virt_[e];
      for (int v = 0; v < n_virt; ++v)
      {
        const int J = virt_cols[v];
        B_virt_e[v] = ValueType(-0.5) * d2psi_e[J] - dot(A_e, dpsi_e[J]);
      }
    }
  }

  if (n_virt > 0)
  {
    // B_virt <- B_virt - B_occ * table_matrix_
    BLAS::gemm('N', 'N', n_virt, NumPtcls, NumPtcls, ValueType(-1), table_matrix_.data(), n_virt, B_occ_.data(),
               NumPtcls, ValueType(1), B_virt_.data(), n_virt);
    // dT = M_0^{-1} * B_virt = psiMinv^T * B_virt
    BLAS::gemm('N', 'T', n_virt, NumPtcls, NumPtcls, ValueType(1), B_virt_.data(), n_virt, psiMinv.data(), NumPtcls,
               ValueType(0), dT_.data(), n_virt);
  }

  excitation_tree_->evaluateForwardTangent(table_matrix_, dT_, k0, tree_val_, tree_adj_, k_dets);
  if (!high_exc_dets_->empty())
    evalHighExcTangent([this](int r, int c) { return dT_(r, c); }, k0, k_dets);
}

void MultiDiracDeterminantAdjoint::evaluateWeightedDetRatiosForVP(const VirtualParticleSet& VP,
                                                                   const std::vector<ValueType>& weights,
                                                                   ValueVector& det_ratios_weighted)
{
  const int e           = VP.refPtcl - FirstIndex;
  const auto& occ       = *refdet_occup;
  const auto& virt_cols = *unique_virt_cols_;
  const int n_virt      = static_cast<int>(virt_cols.size());
  const int nq          = VP.getTotalNum();

  assert(e >= 0 && e < NumPtcls);
  assert(static_cast<int>(weights.size()) == nq);

  std::fill(weighted_psiV_.begin(), weighted_psiV_.end(), ValueType(0));
  for (int q = 0; q < nq; ++q)
  {
    Phi->evaluateValue(VP, q, psiV);
    const ValueType wq = weights[q];
    for (int J = 0; J < NumOrbitals; ++J)
      weighted_psiV_[J] += wq * psiV[J];
  }

  const ValueType* inv_e = psiMinv[e];
  ValueType r0(0);
  for (int I = 0; I < NumPtcls; ++I)
  {
    psiV_occ_[I] = weighted_psiV_[occ[I]];
    r0 += inv_e[I] * psiV_occ_[I];
  }

  if (n_virt > 0)
  {
    for (int v = 0; v < n_virt; ++v)
      w_virt_[v] = weighted_psiV_[virt_cols[v]];
    BLAS::gemv('N', n_virt, NumPtcls, ValueType(-1), table_matrix_.data(), n_virt, psiV_occ_.data(), 1, ValueType(1),
               w_virt_.data(), 1);
  }

  excitation_tree_->evaluateForwardRank1(table_matrix_, inv_e, w_virt_.data(), r0, tree_val_, tree_adj_,
                                         det_ratios_weighted);
  if (!high_exc_dets_->empty())
    evalHighExcTangent([inv_e, w = w_virt_.data()](int r, int c) { return inv_e[r] * w[c]; }, r0, det_ratios_weighted);
}

void MultiDiracDeterminantAdjoint::buildOptVariables(const std::vector<size_t>& C2node)
{
  if (!isOptimizable())
    return;

  const size_t nel = NumPtcls;
  const size_t nmo = NumOrbitals;
  std::vector<int> occupancy_vector(nmo, 0);

  size_t it    = 0;
  int count    = 0;
  const auto& data = *detData;
  while (it < data.size())
  {
    const int k = data[it];
    if (count > 0)
    {
      for (int i = 0; i < k; ++i)
      {
        occupancy_vector[data[it + 1 + i]]++;
        occupancy_vector[data[it + 1 + k + i]]++;
      }
    }
    it += 3 * k + 1;
    ++count;
  }

  lookup_tbl_.assign(count, {});
  for (size_t i = 0; i < C2node.size(); ++i)
    lookup_tbl_[C2node[i]].push_back(static_cast<int>(i));

  std::vector<std::pair<int, int>> m_act_rot_inds;
  std::vector<std::pair<int, int>> other_rot_inds;
  for (size_t i = 0; i < nmo; ++i)
    for (size_t j = i + 1; j < nmo; ++j)
    {
      const bool core_i = (!occupancy_vector[i] && i <= nel - 1);
      const bool core_j = (!occupancy_vector[j] && j <= nel - 1);
      const bool virt_i = (!occupancy_vector[i] && i > nel - 1);
      const bool virt_j = (!occupancy_vector[j] && j > nel - 1);
      if (!((core_i && core_j) || (virt_i && virt_j)))
        m_act_rot_inds.emplace_back(static_cast<int>(i), static_cast<int>(j));
      else
        other_rot_inds.emplace_back(static_cast<int>(i), static_cast<int>(j));
    }

  std::vector<std::pair<int, int>> full_rot_inds = m_act_rot_inds;
  full_rot_inds.insert(full_rot_inds.end(), other_rot_inds.begin(), other_rot_inds.end());

#ifndef QMC_COMPLEX
  if (auto* rot_spo = dynamic_cast<RotatedSPOs*>(Phi.get()))
    rot_spo->buildOptVariables(m_act_rot_inds, full_rot_inds);
#endif
}

void MultiDiracDeterminantAdjoint::evaluateDerivatives(ParticleSet& P,
                                                       const OptVariables& optvars,
                                                       Vector<ValueType>& dlogpsi,
                                                       Vector<ValueType>& dhpsioverpsi,
                                                       const MultiDiracDeterminantAdjoint& pseudo_dn,
                                                       const ValueType& psiCurrent,
                                                       const std::vector<ValueType>& Coeff,
                                                       const std::vector<size_t>& C2node_up,
                                                       const std::vector<size_t>& C2node_dn,
                                                       const Matrix<GradType>& grads_up,
                                                       const Matrix<GradType>& grads_dn,
                                                       const Matrix<ValueType>& lapls_up,
                                                       const Matrix<ValueType>& lapls_dn)
{
  if (!isOptimizable())
    return;

  Matrix<ValueType> Minv_up(psiMinv.cols(), psiMinv.rows());
  for (int I = 0; I < NumPtcls; ++I)
    for (int e = 0; e < NumPtcls; ++e)
      Minv_up(I, e) = psiMinv(e, I);
  Matrix<ValueType> Minv_dn(pseudo_dn.psiMinv.cols(), pseudo_dn.psiMinv.rows());
  for (int I = 0; I < pseudo_dn.NumPtcls; ++I)
    for (int e = 0; e < pseudo_dn.NumPtcls; ++e)
      Minv_dn(I, e) = pseudo_dn.psiMinv(e, I);

  Phi->evaluateDerivatives(P, optvars, dlogpsi, dhpsioverpsi, psiCurrent, Coeff, C2node_up, C2node_dn, ratios_to_ref_,
                           pseudo_dn.ratios_to_ref_, grads_up, grads_dn, lapls_up, lapls_dn, psiM, pseudo_dn.psiM,
                           Minv_up, Minv_dn, dpsiM, d2psiM, *detData, FirstIndex, pseudo_dn.FirstIndex, NumPtcls,
                           pseudo_dn.NumPtcls, lookup_tbl_);
}

void MultiDiracDeterminantAdjoint::evaluateDerivativesWF(ParticleSet& P,
                                                         const OptVariables& optvars,
                                                         Vector<ValueType>& dlogpsi,
                                                         const MultiDiracDeterminantAdjoint& pseudo_dn,
                                                         const ValueType& psiCurrent,
                                                         const std::vector<ValueType>& Coeff,
                                                         const std::vector<size_t>& C2node_up,
                                                         const std::vector<size_t>& C2node_dn)
{
  if (!isOptimizable())
    return;

  Matrix<ValueType> Minv_up(psiMinv.cols(), psiMinv.rows());
  for (int I = 0; I < NumPtcls; ++I)
    for (int e = 0; e < NumPtcls; ++e)
      Minv_up(I, e) = psiMinv(e, I);
  Matrix<ValueType> Minv_dn(pseudo_dn.psiMinv.cols(), pseudo_dn.psiMinv.rows());
  for (int I = 0; I < pseudo_dn.NumPtcls; ++I)
    for (int e = 0; e < pseudo_dn.NumPtcls; ++e)
      Minv_dn(I, e) = pseudo_dn.psiMinv(e, I);

  Phi->evaluateDerivativesWF(P, optvars, dlogpsi, psiCurrent, Coeff, C2node_up, C2node_dn, ratios_to_ref_,
                             pseudo_dn.ratios_to_ref_, psiM, pseudo_dn.psiM, Minv_up, Minv_dn, *detData, lookup_tbl_);
}

void MultiDiracDeterminantAdjoint::registerTWFFastDerivWrapper(const ParticleSet& P, TWFFastDerivWrapper& twf) const
{
  twf.addGroup(P, P.getGroupID(FirstIndex), Phi.get());
}

} // namespace qmcplusplus

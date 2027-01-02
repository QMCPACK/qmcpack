//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2019 QMCPACK developers.
//
// File developed by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//////////////////////////////////////////////////////////////////////////////////////


#include "SplineC2R.h"
#include "QMCWaveFunctions/BsplineFactory/contraction_helper.hpp"
#include "ApplyPhaseC2R.hpp"
#include "CPU/SIMD/inner_product.hpp"

namespace qmcplusplus
{

template<typename ST>
SplineC2R<ST>::SplineC2R(const std::string& my_name,
                         size_t size,
                         const Lattice& prim_lattice,
                         std::unique_ptr<MultiBsplineBase<ST>>&& multi_spline,
                         std::unique_ptr<MultiBsplineOffloadMapperBase<ST>> mapper)
    : BsplineSet(my_name, size, prim_lattice),
      offload_timer_(createGlobalTimer("SplineC2R::offload", timer_level_fine)),
      nComplexBands(0),
      GGt_offload(std::make_shared<OffloadVector<ST>>(9)),
      prim_lattice_G_offload(std::make_shared<OffloadVector<ST>>(9)),
      SplineInst(std::move(multi_spline)),
      offload_mapper_(std::move(mapper))

{
  auto GGt(dot(transpose(prim_lattice.G), prim_lattice.G));
  for (std::uint32_t i = 0; i < 9; i++)
  {
    (*prim_lattice_G_offload)[i] = prim_lattice_.G[i];
    (*GGt_offload)[i]            = GGt[i];
  }
  prim_lattice_G_offload->updateTo();
  GGt_offload->updateTo();
}

template<typename ST>
SplineC2R<ST>::SplineC2R(const SplineC2R& in) = default;

template<typename ST>
void SplineC2R<ST>::acquireResource(ResourceCollection& collection, const RefVectorWithLeader<SPOSet>& spo_list) const
{
  assert(this == &spo_list.getLeader());
  auto& phi_leader          = spo_list.getCastedLeader<SplineC2R<ST>>();
  phi_leader.mw_mem_handle_ = collection.lendResource<SplineOMPTargetMultiWalkerMem<ST, TT>>();
}

template<typename ST>
void SplineC2R<ST>::releaseResource(ResourceCollection& collection, const RefVectorWithLeader<SPOSet>& spo_list) const
{
  assert(this == &spo_list.getLeader());
  auto& phi_leader = spo_list.getCastedLeader<SplineC2R<ST>>();
  collection.takebackResource(phi_leader.mw_mem_handle_);
}

template<typename ST>
void SplineC2R<ST>::resizeStorage(size_t n)
{
  init_base(n);
  size_t npad = getAlignedSize<ST>(2 * n);
  myV.resize(npad);
  myG.resize(npad);
  myL.resize(npad);
  myH.resize(npad);
  mygH.resize(npad);
}

template<typename ST>
void SplineC2R<ST>::finalizeConstruction()
{
  // transfer static data to GPU
  mKK_offload->updateTo();
  myKcart_offload->updateTo();
  if (offload_mapper_)
    offload_mapper_->updateToDevice();
}

template<typename ST>
void SplineC2R<ST>::resize_kpoints()
{
  nComplexBands   = this->remap_kpoints();
  const int nk    = kPoints.size();
  mKK_offload     = std::make_shared<OffloadVector<ST>>(nk);
  myKcart_offload = std::make_shared<OffloadPosVector<ST>>(nk);
  for (size_t i = 0; i < nk; ++i)
  {
    (*mKK_offload)[i]     = -dot(kPoints[i], kPoints[i]);
    (*myKcart_offload)(i) = kPoints[i];
  }
}

template<typename ST>
template<typename VT>
inline void SplineC2R<ST>::assign_v(const PointType& r,
                                    const vContainer_type& myV,
                                    ValueVectorT<VT>& psi,
                                    int first,
                                    int last) const
{
  // protect last
  last = last > kPoints.size() ? kPoints.size() : last;

  const ST x = r[0], y = r[1], z = r[2];
  const ST* restrict kx = myKcart_offload->data(0);
  const ST* restrict ky = myKcart_offload->data(1);
  const ST* restrict kz = myKcart_offload->data(2);

  VT* restrict psi_s              = psi.data();
  const size_t requested_orb_size = psi.size();
#pragma omp simd
  for (size_t j = first; j < std::min(nComplexBands, last); j++)
  {
    ST s, c;
    const size_t jr = j << 1;
    const size_t ji = jr + 1;
    const ST val_r  = myV[jr];
    const ST val_i  = myV[ji];
    omptarget::sincos(-(x * kx[j] + y * ky[j] + z * kz[j]), &s, &c);
    if (jr < requested_orb_size)
      psi_s[jr] = static_cast<VT>(val_r * c - val_i * s);
    if (ji < requested_orb_size)
      psi_s[ji] = static_cast<VT>(val_i * c + val_r * s);
  }

  psi_s += nComplexBands;
#pragma omp simd
  for (size_t j = std::max(nComplexBands, first); j < last; j++)
  {
    ST s, c;
    const ST val_r = myV[2 * j];
    const ST val_i = myV[2 * j + 1];
    omptarget::sincos(-(x * kx[j] + y * ky[j] + z * kz[j]), &s, &c);
    if (j + nComplexBands < requested_orb_size)
      psi_s[j] = static_cast<VT>(val_r * c - val_i * s);
  }
}

template<typename ST>
template<typename VT>
void SplineC2R<ST>::evaluateValueImpl(const ParticleSet& P, const int iat, ValueVectorT<VT>& psi)
{
  const PointType& r = P.activeR(iat);
  PointType ru(prim_lattice_.toUnit_floor(r));

  if (true)
  {
    SplineInst->evaluate_v(ru, myV);
    assign_v<VT>(r, myV, psi, 0, psi.size());
  }
  else
  {
    const size_t ChunkSizePerTeam = 512;
    const int NumTeams            = (myV.size() + ChunkSizePerTeam - 1) / ChunkSizePerTeam;

    const auto spline_padded_size = myV.size();
    const auto sposet_padded_size = getAlignedSize<TT>(OrbitalSetSize);
    offload_scratch.resize(spline_padded_size);
    results_scratch.resize(sposet_padded_size);

    // Ye: need to extract sizes and pointers before entering target region
    auto* offload_scratch_ptr = offload_scratch.data();
    auto* results_scratch_ptr = results_scratch.data();
    auto* psi_ptr             = psi.data();
    const auto x = r[0], y = r[1], z = r[2];
    const auto rux = ru[0], ruy = ru[1], ruz = ru[2];
    const auto myKcart_padded_size   = myKcart_offload->capacity();
    auto* myKcart_ptr                = myKcart_offload->data();
    const size_t nComplexBands_local = nComplexBands;
    const auto requested_orb_size    = psi.size();
    const auto num_complex_splines   = kPoints.size();

    {
      ScopedTimer offload(offload_timer_);

      multi_pos_copy.resize(3);
      multi_pos_copy[0] = rux;
      multi_pos_copy[1] = ruy;
      multi_pos_copy[2] = ruz;
      multi_pos_copy.updateTo();

      offload_mapper_->mw_evaluate_v(1, multi_pos_copy.data(), 3, offload_scratch_ptr, spline_padded_size);

      PRAGMA_OFFLOAD("omp target teams distribute num_teams(NumTeams) \
                      map(always, from: results_scratch_ptr[0:sposet_padded_size])")
      for (int team_id = 0; team_id < NumTeams; team_id++)
      {
        const size_t first      = ChunkSizePerTeam * team_id;
        const size_t last       = omptarget::min(first + ChunkSizePerTeam, spline_padded_size);
        const size_t first_cplx = first / 2;
        const size_t last_cplx  = omptarget::min(last / 2, num_complex_splines);
        PRAGMA_OFFLOAD("omp parallel for")
        for (int index = first_cplx; index < last_cplx; index++)
          C2R::assign_v(x, y, z, results_scratch_ptr, offload_scratch_ptr, myKcart_ptr, myKcart_padded_size,
                        nComplexBands_local, index);
      }

      for (size_t i = 0; i < requested_orb_size; i++)
        psi[i] = static_cast<VT>(results_scratch[i]);
    }
  }
}

template<typename ST>
void SplineC2R<ST>::evaluateValue(const ParticleSet& P, const int iat, ValueVectorT<SPValue>& psi)
{
  evaluateValueImpl<SPValue>(P, iat, psi);
}

template<typename ST>
void SplineC2R<ST>::evaluateValue(const ParticleSet& P, const int iat, ValueVectorT<DPValue>& psi)
{
  evaluateValueImpl<DPValue>(P, iat, psi);
}

template<typename ST>
template<typename VT>
void SplineC2R<ST>::evaluateDetRatiosImpl(const VirtualParticleSet& VP,
                                          ValueVectorT<VT>& psi,
                                          const ValueVectorT<VT>& psiinv,
                                          std::vector<ValueType>& ratios)
{
  if (!offload_mapper_)
  {
    for (int iat = 0; iat < VP.getTotalNum(); ++iat)
    {
      const PointType& r = VP.activeR(iat);
      PointType ru(prim_lattice_.toUnit_floor(r));
      SplineInst->evaluate_v(ru, myV);
      assign_v<VT>(r, myV, psi, 0, psi.size());
      ratios[iat] = static_cast<ValueType>(simd::dot(psi.data(), psiinv.data(), psi.size()));
    }
    return;
  }

  const int nVP = VP.getTotalNum();
  psiinv_pos_copy.resize(psiinv.size() + nVP * 6);

  // stage psiinv to psiinv_pos_copy
  for (size_t i = 0; i < psiinv.size(); ++i)
    psiinv_pos_copy[i] = static_cast<TT>(psiinv[i]);

  // pack particle positions
  auto* restrict pos_scratch = reinterpret_cast<ST*>(psiinv_pos_copy.data() + psiinv.size());
  for (int iat = 0; iat < nVP; ++iat)
  {
    const PointType& r = VP.activeR(iat);
    PointType ru(prim_lattice_.toUnit_floor(r));
    pos_scratch[iat * 6]     = static_cast<ST>(r[0]);
    pos_scratch[iat * 6 + 1] = static_cast<ST>(r[1]);
    pos_scratch[iat * 6 + 2] = static_cast<ST>(r[2]);
    pos_scratch[iat * 6 + 3] = static_cast<ST>(ru[0]);
    pos_scratch[iat * 6 + 4] = static_cast<ST>(ru[1]);
    pos_scratch[iat * 6 + 5] = static_cast<ST>(ru[2]);
  }

  const size_t ChunkSizePerTeam = 512;
  const int NumTeams            = (myV.size() + ChunkSizePerTeam - 1) / ChunkSizePerTeam;
  ratios_private.resize(nVP, NumTeams);
  const auto spline_padded_size = myV.size();
  const auto sposet_padded_size = getAlignedSize<TT>(OrbitalSetSize);
  offload_scratch.resize(spline_padded_size * nVP);
  results_scratch.resize(sposet_padded_size * nVP);

  // Ye: need to extract sizes and pointers before entering target region
  auto* offload_scratch_ptr        = offload_scratch.data();
  auto* results_scratch_ptr        = results_scratch.data();
  const auto myKcart_padded_size   = myKcart_offload->capacity();
  auto* myKcart_ptr                = myKcart_offload->data();
  auto* psiinv_ptr                 = psiinv_pos_copy.data();
  auto* ratios_private_ptr         = ratios_private.data();
  const size_t nComplexBands_local = nComplexBands;
  const auto requested_orb_size    = psiinv.size();
  const auto num_complex_splines   = kPoints.size();

  {
    ScopedTimer offload(offload_timer_);
    psiinv_pos_copy.updateTo();

    // pos_scratch offset 3 skips r[3] and points to ru[3]
    offload_mapper_->mw_evaluate_v(nVP, pos_scratch + 3, 6, offload_scratch_ptr, spline_padded_size);

    PRAGMA_OFFLOAD("omp target teams distribute collapse(2) num_teams(NumTeams*nVP) \
                map(always, from: ratios_private_ptr[0:NumTeams*nVP])")
    for (int iat = 0; iat < nVP; iat++)
      for (int team_id = 0; team_id < NumTeams; team_id++)
      {
        const size_t first = ChunkSizePerTeam * team_id;
        const size_t last  = omptarget::min(first + ChunkSizePerTeam, spline_padded_size);

        auto* restrict offload_scratch_iat_ptr = offload_scratch_ptr + spline_padded_size * iat;
        auto* restrict psi_iat_ptr             = results_scratch_ptr + sposet_padded_size * iat;
        auto* restrict pos_scratch_read        = reinterpret_cast<ST*>(psiinv_ptr + requested_orb_size);
        const size_t first_cplx                = first / 2;
        const size_t last_cplx                 = omptarget::min(last / 2, num_complex_splines);
        PRAGMA_OFFLOAD("omp parallel for")
        for (int index = first_cplx; index < last_cplx; index++)
          C2R::assign_v(pos_scratch_read[iat * 6], pos_scratch_read[iat * 6 + 1], pos_scratch_read[iat * 6 + 2],
                        psi_iat_ptr, offload_scratch_iat_ptr, myKcart_ptr, myKcart_padded_size, nComplexBands_local,
                        index);

        const size_t first_real = first_cplx + omptarget::min(nComplexBands_local, first_cplx);
        const size_t last_real =
            omptarget::min(last_cplx + omptarget::min(nComplexBands_local, last_cplx), requested_orb_size);
        TT sum(0);
        PRAGMA_OFFLOAD("omp parallel for simd reduction(+:sum)")
        for (int i = first_real; i < last_real; i++)
          sum += psi_iat_ptr[i] * psiinv_ptr[i];
        ratios_private_ptr[iat * NumTeams + team_id] = sum;
      }
  }

  // do the reduction manually
  for (int iat = 0; iat < nVP; ++iat)
  {
    TT sum(0);
    for (int tid = 0; tid < NumTeams; tid++)
      sum += ratios_private[iat][tid];
    ratios[iat] = static_cast<ValueType>(sum);
  }
}

template<typename ST>
void SplineC2R<ST>::evaluateDetRatios(const VirtualParticleSet& VP,
                                      ValueVectorT<SPValue>& psi,
                                      const ValueVectorT<SPValue>& psiinv,
                                      std::vector<ValueType>& ratios)
{
  evaluateDetRatiosImpl<SPValue>(VP, psi, psiinv, ratios);
}

template<typename ST>
void SplineC2R<ST>::evaluateDetRatios(const VirtualParticleSet& VP,
                                      ValueVectorT<DPValue>& psi,
                                      const ValueVectorT<DPValue>& psiinv,
                                      std::vector<ValueType>& ratios)
{
  evaluateDetRatiosImpl<DPValue>(VP, psi, psiinv, ratios);
}

template<typename ST>
template<typename VT>
void SplineC2R<ST>::mw_evaluateDetRatiosImpl(const RefVectorWithLeader<SPOSet>& spo_list,
                                             const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
                                             const RefVector<ValueVectorT<VT>>& psi_list,
                                             const std::vector<const VT*>& invRow_ptr_list,
                                             std::vector<std::vector<ValueType>>& ratios_list) const
{
  if (!offload_mapper_)
  {
    BsplineSet::mw_evaluateDetRatios(spo_list, vp_list, psi_list, invRow_ptr_list, ratios_list);
    return;
  }

  assert(this == &spo_list.getLeader());
  auto& phi_leader                = spo_list.getCastedLeader<SplineC2R<ST>>();
  auto& mw_mem                    = phi_leader.mw_mem_handle_.getResource();
  auto& det_ratios_buffer_H2D     = mw_mem.det_ratios_buffer_H2D;
  auto& mw_ratios_private         = mw_mem.mw_ratios_private;
  auto& mw_offload_scratch        = mw_mem.mw_offload_scratch;
  auto& mw_results_scratch        = mw_mem.mw_results_scratch;
  const size_t nw                 = spo_list.size();
  const size_t requested_orb_size = psi_list.size() ? psi_list[0].get().size() : phi_leader.size();

  size_t mw_nVP = 0;
  for (const VirtualParticleSet& VP : vp_list)
    mw_nVP += VP.getTotalNum();

  const size_t packed_size = nw * sizeof(VT*) + mw_nVP * (6 * sizeof(ST) + sizeof(int));
  det_ratios_buffer_H2D.resize(packed_size);

  // pack invRow_ptr_list to det_ratios_buffer_H2D
  Vector<const VT*> ptr_buffer(reinterpret_cast<const VT**>(det_ratios_buffer_H2D.data()), nw);
  for (size_t iw = 0; iw < nw; iw++)
    ptr_buffer[iw] = invRow_ptr_list[iw];

  // pack particle positions
  auto* pos_ptr = reinterpret_cast<ST*>(det_ratios_buffer_H2D.data() + nw * sizeof(VT*));
  auto* ref_id_ptr =
      reinterpret_cast<int*>(det_ratios_buffer_H2D.data() + nw * sizeof(VT*) + mw_nVP * 6 * sizeof(ST));
  size_t iVP = 0;
  for (size_t iw = 0; iw < nw; iw++)
  {
    const VirtualParticleSet& VP = vp_list[iw];
    assert(ratios_list[iw].size() == VP.getTotalNum());
    for (size_t iat = 0; iat < VP.getTotalNum(); ++iat, ++iVP)
    {
      ref_id_ptr[iVP]    = iw;
      const PointType& r = VP.activeR(iat);
      PointType ru(prim_lattice_.toUnit_floor(r));
      pos_ptr[0] = r[0];
      pos_ptr[1] = r[1];
      pos_ptr[2] = r[2];
      pos_ptr[3] = ru[0];
      pos_ptr[4] = ru[1];
      pos_ptr[5] = ru[2];
      pos_ptr += 6;
    }
  }

  const size_t ChunkSizePerTeam = 512;
  const int NumTeams            = (myV.size() + ChunkSizePerTeam - 1) / ChunkSizePerTeam;
  mw_ratios_private.resize(mw_nVP, NumTeams);
  const auto spline_padded_size = myV.size();
  const auto sposet_padded_size = getAlignedSize<TT>(OrbitalSetSize);
  mw_offload_scratch.resize(spline_padded_size * mw_nVP);
  mw_results_scratch.resize(sposet_padded_size * mw_nVP);

  // Ye: need to extract sizes and pointers before entering target region
  auto* offload_scratch_ptr        = mw_offload_scratch.data();
  auto* results_scratch_ptr        = mw_results_scratch.data();
  const auto myKcart_padded_size   = myKcart_offload->capacity();
  auto* myKcart_ptr                = myKcart_offload->data();
  auto* buffer_H2D_ptr             = det_ratios_buffer_H2D.data();
  auto* ratios_private_ptr         = mw_ratios_private.data();
  const size_t nComplexBands_local = nComplexBands;
  const auto num_complex_splines   = kPoints.size();

  {
    ScopedTimer offload(offload_timer_);
    det_ratios_buffer_H2D.updateTo();

    // det_ratios_buffer_H2D offset 3 skips r[3] and points to ru[3]
    offload_mapper_->mw_evaluate_v(mw_nVP, reinterpret_cast<ST*>(det_ratios_buffer_H2D.data() + nw * sizeof(VT*)) + 3,
                                   6, offload_scratch_ptr, spline_padded_size);

    PRAGMA_OFFLOAD("omp target teams distribute collapse(2) num_teams(NumTeams*mw_nVP) \
                map(always, from: ratios_private_ptr[0:NumTeams*mw_nVP])")
    for (int iat = 0; iat < mw_nVP; iat++)
      for (int team_id = 0; team_id < NumTeams; team_id++)
      {
        const size_t first = ChunkSizePerTeam * team_id;
        const size_t last  = omptarget::min(first + ChunkSizePerTeam, spline_padded_size);

        auto* restrict offload_scratch_iat_ptr = offload_scratch_ptr + spline_padded_size * iat;
        auto* restrict psi_iat_ptr             = results_scratch_ptr + sposet_padded_size * iat;
        auto* ref_id_ptr = reinterpret_cast<int*>(buffer_H2D_ptr + nw * sizeof(VT*) + mw_nVP * 6 * sizeof(ST));
        auto* restrict psiinv_ptr  = reinterpret_cast<const VT**>(buffer_H2D_ptr)[ref_id_ptr[iat]];
        auto* restrict pos_scratch = reinterpret_cast<ST*>(buffer_H2D_ptr + nw * sizeof(VT*));
        const size_t first_cplx    = first / 2;
        const size_t last_cplx     = omptarget::min(last / 2, num_complex_splines);
        PRAGMA_OFFLOAD("omp parallel for")
        for (int index = first_cplx; index < last_cplx; index++)
          C2R::assign_v(pos_scratch[iat * 6], pos_scratch[iat * 6 + 1], pos_scratch[iat * 6 + 2], psi_iat_ptr,
                        offload_scratch_iat_ptr, myKcart_ptr, myKcart_padded_size, nComplexBands_local, index);

        const size_t first_real = first_cplx + omptarget::min(nComplexBands_local, first_cplx);
        const size_t last_real =
            omptarget::min(last_cplx + omptarget::min(nComplexBands_local, last_cplx), requested_orb_size);
        TT sum(0);
        PRAGMA_OFFLOAD("omp parallel for simd reduction(+:sum)")
        for (int i = first_real; i < last_real; i++)
          sum += psi_iat_ptr[i] * static_cast<TT>(psiinv_ptr[i]);
        ratios_private_ptr[iat * NumTeams + team_id] = sum;
      }
  }

  // do the reduction manually
  iVP = 0;
  for (size_t iw = 0; iw < nw; iw++)
  {
    auto& ratios = ratios_list[iw];
    for (size_t iat = 0; iat < ratios.size(); iat++, iVP++)
    {
      TT sum(0);
      for (int tid = 0; tid < NumTeams; ++tid)
        sum += mw_ratios_private[iVP][tid];
      ratios[iat] = static_cast<ValueType>(sum);
    }
  }
}

template<typename ST>
void SplineC2R<ST>::mw_evaluateDetRatios(const RefVectorWithLeader<SPOSet>& spo_list,
                                         const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
                                         const RefVector<ValueVectorT<SPValue>>& psi_list,
                                         const std::vector<const SPValue*>& invRow_ptr_list,
                                         std::vector<std::vector<ValueType>>& ratios_list) const
{
  mw_evaluateDetRatiosImpl<SPValue>(spo_list, vp_list, psi_list, invRow_ptr_list, ratios_list);
}

template<typename ST>
void SplineC2R<ST>::mw_evaluateDetRatios(const RefVectorWithLeader<SPOSet>& spo_list,
                                         const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
                                         const RefVector<ValueVectorT<DPValue>>& psi_list,
                                         const std::vector<const DPValue*>& invRow_ptr_list,
                                         std::vector<std::vector<ValueType>>& ratios_list) const
{
  mw_evaluateDetRatiosImpl<DPValue>(spo_list, vp_list, psi_list, invRow_ptr_list, ratios_list);
}

template<typename ST>
template<typename VT>
inline void SplineC2R<ST>::assign_vgl(const PointType& r,
                                      ValueVectorT<VT>& psi,
                                      GradVectorT<VT>& dpsi,
                                      ValueVectorT<VT>& d2psi,
                                      int first,
                                      int last) const
{
  // protect last
  last = last > kPoints.size() ? kPoints.size() : last;

  constexpr ST two(2);
  const ST g00 = prim_lattice_.G(0), g01 = prim_lattice_.G(1), g02 = prim_lattice_.G(2), g10 = prim_lattice_.G(3),
           g11 = prim_lattice_.G(4), g12 = prim_lattice_.G(5), g20 = prim_lattice_.G(6), g21 = prim_lattice_.G(7),
           g22 = prim_lattice_.G(8);
  const ST x = r[0], y = r[1], z = r[2];
  const auto& GGt(*GGt_offload);
  const ST symGG[6] = {GGt[0], GGt[1] + GGt[3], GGt[2] + GGt[6], GGt[4], GGt[5] + GGt[7], GGt[8]};

  const ST* restrict k0 = myKcart_offload->data(0);
  ASSUME_ALIGNED(k0);
  const ST* restrict k1 = myKcart_offload->data(1);
  ASSUME_ALIGNED(k1);
  const ST* restrict k2 = myKcart_offload->data(2);
  ASSUME_ALIGNED(k2);

  const ST* restrict g0 = myG.data(0);
  ASSUME_ALIGNED(g0);
  const ST* restrict g1 = myG.data(1);
  ASSUME_ALIGNED(g1);
  const ST* restrict g2 = myG.data(2);
  ASSUME_ALIGNED(g2);
  const ST* restrict h00 = myH.data(0);
  ASSUME_ALIGNED(h00);
  const ST* restrict h01 = myH.data(1);
  ASSUME_ALIGNED(h01);
  const ST* restrict h02 = myH.data(2);
  ASSUME_ALIGNED(h02);
  const ST* restrict h11 = myH.data(3);
  ASSUME_ALIGNED(h11);
  const ST* restrict h12 = myH.data(4);
  ASSUME_ALIGNED(h12);
  const ST* restrict h22 = myH.data(5);
  ASSUME_ALIGNED(h22);

  const auto& mKK(*mKK_offload);
  const size_t requested_orb_size = psi.size();
#pragma omp simd
  for (size_t j = first; j < std::min(nComplexBands, last); j++)
  {
    const size_t jr = j << 1;
    const size_t ji = jr + 1;

    const ST kX    = k0[j];
    const ST kY    = k1[j];
    const ST kZ    = k2[j];
    const ST val_r = myV[jr];
    const ST val_i = myV[ji];

    //phase
    ST s, c;
    omptarget::sincos(-(x * kX + y * kY + z * kZ), &s, &c);

    //dot(prim_lattice_.G,myG[j])
    const ST dX_r = g00 * g0[jr] + g01 * g1[jr] + g02 * g2[jr];
    const ST dY_r = g10 * g0[jr] + g11 * g1[jr] + g12 * g2[jr];
    const ST dZ_r = g20 * g0[jr] + g21 * g1[jr] + g22 * g2[jr];

    const ST dX_i = g00 * g0[ji] + g01 * g1[ji] + g02 * g2[ji];
    const ST dY_i = g10 * g0[ji] + g11 * g1[ji] + g12 * g2[ji];
    const ST dZ_i = g20 * g0[ji] + g21 * g1[ji] + g22 * g2[ji];

    // \f$\nabla \psi_r + {\bf k}\psi_i\f$
    const ST gX_r = dX_r + val_i * kX;
    const ST gY_r = dY_r + val_i * kY;
    const ST gZ_r = dZ_r + val_i * kZ;
    const ST gX_i = dX_i - val_r * kX;
    const ST gY_i = dY_i - val_r * kY;
    const ST gZ_i = dZ_i - val_r * kZ;

    const ST lcart_r = SymTrace(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], symGG);
    const ST lcart_i = SymTrace(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], symGG);
    const ST lap_r   = lcart_r + mKK[j] * val_r + two * (kX * dX_i + kY * dY_i + kZ * dZ_i);
    const ST lap_i   = lcart_i + mKK[j] * val_i - two * (kX * dX_r + kY * dY_r + kZ * dZ_r);

    if (jr < requested_orb_size)
    {
      psi[jr]     = c * val_r - s * val_i;
      dpsi[jr][0] = c * gX_r - s * gX_i;
      dpsi[jr][1] = c * gY_r - s * gY_i;
      dpsi[jr][2] = c * gZ_r - s * gZ_i;
      d2psi[jr]   = c * lap_r - s * lap_i;
    }
    if (ji < requested_orb_size)
    {
      psi[ji]     = c * val_i + s * val_r;
      dpsi[ji][0] = c * gX_i + s * gX_r;
      dpsi[ji][1] = c * gY_i + s * gY_r;
      dpsi[ji][2] = c * gZ_i + s * gZ_r;
      d2psi[ji]   = c * lap_i + s * lap_r;
    }
  }

#pragma omp simd
  for (size_t j = std::max(nComplexBands, first); j < last; j++)
  {
    const size_t jr = j << 1;
    const size_t ji = jr + 1;

    const ST kX    = k0[j];
    const ST kY    = k1[j];
    const ST kZ    = k2[j];
    const ST val_r = myV[jr];
    const ST val_i = myV[ji];

    //phase
    ST s, c;
    omptarget::sincos(-(x * kX + y * kY + z * kZ), &s, &c);

    //dot(prim_lattice_.G,myG[j])
    const ST dX_r = g00 * g0[jr] + g01 * g1[jr] + g02 * g2[jr];
    const ST dY_r = g10 * g0[jr] + g11 * g1[jr] + g12 * g2[jr];
    const ST dZ_r = g20 * g0[jr] + g21 * g1[jr] + g22 * g2[jr];

    const ST dX_i = g00 * g0[ji] + g01 * g1[ji] + g02 * g2[ji];
    const ST dY_i = g10 * g0[ji] + g11 * g1[ji] + g12 * g2[ji];
    const ST dZ_i = g20 * g0[ji] + g21 * g1[ji] + g22 * g2[ji];

    // \f$\nabla \psi_r + {\bf k}\psi_i\f$
    const ST gX_r = dX_r + val_i * kX;
    const ST gY_r = dY_r + val_i * kY;
    const ST gZ_r = dZ_r + val_i * kZ;
    const ST gX_i = dX_i - val_r * kX;
    const ST gY_i = dY_i - val_r * kY;
    const ST gZ_i = dZ_i - val_r * kZ;

    if (const size_t psiIndex = nComplexBands + j; psiIndex < requested_orb_size)
    {
      psi[psiIndex]     = c * val_r - s * val_i;
      dpsi[psiIndex][0] = c * gX_r - s * gX_i;
      dpsi[psiIndex][1] = c * gY_r - s * gY_i;
      dpsi[psiIndex][2] = c * gZ_r - s * gZ_i;

      const ST lcart_r = SymTrace(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], symGG);
      const ST lcart_i = SymTrace(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], symGG);
      const ST lap_r   = lcart_r + mKK[j] * val_r + two * (kX * dX_i + kY * dY_i + kZ * dZ_i);
      const ST lap_i   = lcart_i + mKK[j] * val_i - two * (kX * dX_r + kY * dY_r + kZ * dZ_r);
      d2psi[psiIndex]  = c * lap_r - s * lap_i;
    }
  }
}

template<typename ST>
template<typename VT>
inline void SplineC2R<ST>::assign_vgl_from_l(const PointType& r,
                                             ValueVectorT<VT>& psi,
                                             GradVectorT<VT>& dpsi,
                                             ValueVectorT<VT>& d2psi)
{
  constexpr ST two(2);
  const ST x = r[0], y = r[1], z = r[2];

  const ST* restrict k0 = myKcart_offload->data(0);
  ASSUME_ALIGNED(k0);
  const ST* restrict k1 = myKcart_offload->data(1);
  ASSUME_ALIGNED(k1);
  const ST* restrict k2 = myKcart_offload->data(2);
  ASSUME_ALIGNED(k2);

  const ST* restrict g0 = myG.data(0);
  ASSUME_ALIGNED(g0);
  const ST* restrict g1 = myG.data(1);
  ASSUME_ALIGNED(g1);
  const ST* restrict g2 = myG.data(2);
  ASSUME_ALIGNED(g2);

  const size_t N = kPoints.size();

  const size_t requested_orb_size = psi.size();
#pragma omp simd
  for (size_t j = 0; j < nComplexBands; j++)
  {
    const size_t jr = j << 1;
    const size_t ji = jr + 1;

    const ST kX    = k0[j];
    const ST kY    = k1[j];
    const ST kZ    = k2[j];
    const ST val_r = myV[jr];
    const ST val_i = myV[ji];

    //phase
    ST s, c;
    omptarget::sincos(-(x * kX + y * kY + z * kZ), &s, &c);

    //dot(prim_lattice_.G,myG[j])
    const ST dX_r = g0[jr];
    const ST dY_r = g1[jr];
    const ST dZ_r = g2[jr];

    const ST dX_i = g0[ji];
    const ST dY_i = g1[ji];
    const ST dZ_i = g2[ji];

    // \f$\nabla \psi_r + {\bf k}\psi_i\f$
    const ST gX_r = dX_r + val_i * kX;
    const ST gY_r = dY_r + val_i * kY;
    const ST gZ_r = dZ_r + val_i * kZ;
    const ST gX_i = dX_i - val_r * kX;
    const ST gY_i = dY_i - val_r * kY;
    const ST gZ_i = dZ_i - val_r * kZ;

    const ST lap_r = myL[jr] + (*mKK_offload)[j] * val_r + two * (kX * dX_i + kY * dY_i + kZ * dZ_i);
    const ST lap_i = myL[ji] + (*mKK_offload)[j] * val_i - two * (kX * dX_r + kY * dY_r + kZ * dZ_r);

    if (jr < requested_orb_size)
    {
      psi[jr]     = c * val_r - s * val_i;
      d2psi[jr]   = c * lap_r - s * lap_i;
      dpsi[jr][0] = c * gX_r - s * gX_i;
      dpsi[jr][1] = c * gY_r - s * gY_i;
      dpsi[jr][2] = c * gZ_r - s * gZ_i;
    }
    if (ji < requested_orb_size)
    {
      psi[ji]     = c * val_i + s * val_r;
      d2psi[ji]   = c * lap_i + s * lap_r;
      dpsi[ji][0] = c * gX_i + s * gX_r;
      dpsi[ji][1] = c * gY_i + s * gY_r;
      dpsi[ji][2] = c * gZ_i + s * gZ_r;
    }
  }

#pragma omp simd
  for (size_t j = nComplexBands; j < N; j++)
  {
    const size_t jr = j << 1;
    const size_t ji = jr + 1;

    const ST kX    = k0[j];
    const ST kY    = k1[j];
    const ST kZ    = k2[j];
    const ST val_r = myV[jr];
    const ST val_i = myV[ji];

    //phase
    ST s, c;
    omptarget::sincos(-(x * kX + y * kY + z * kZ), &s, &c);

    //dot(prim_lattice_.G,myG[j])
    const ST dX_r = g0[jr];
    const ST dY_r = g1[jr];
    const ST dZ_r = g2[jr];

    const ST dX_i = g0[ji];
    const ST dY_i = g1[ji];
    const ST dZ_i = g2[ji];

    // \f$\nabla \psi_r + {\bf k}\psi_i\f$
    const ST gX_r = dX_r + val_i * kX;
    const ST gY_r = dY_r + val_i * kY;
    const ST gZ_r = dZ_r + val_i * kZ;
    const ST gX_i = dX_i - val_r * kX;
    const ST gY_i = dY_i - val_r * kY;
    const ST gZ_i = dZ_i - val_r * kZ;
    if (const size_t psiIndex = nComplexBands + j; psiIndex < requested_orb_size)
    {
      psi[psiIndex]     = c * val_r - s * val_i;
      dpsi[psiIndex][0] = c * gX_r - s * gX_i;
      dpsi[psiIndex][1] = c * gY_r - s * gY_i;
      dpsi[psiIndex][2] = c * gZ_r - s * gZ_i;

      const ST lap_r  = myL[jr] + (*mKK_offload)[j] * val_r + two * (kX * dX_i + kY * dY_i + kZ * dZ_i);
      const ST lap_i  = myL[ji] + (*mKK_offload)[j] * val_i - two * (kX * dX_r + kY * dY_r + kZ * dZ_r);
      d2psi[psiIndex] = c * lap_r - s * lap_i;
    }
  }
}

template<typename ST>
template<typename VT>
void SplineC2R<ST>::evaluateVGLImpl(const ParticleSet& P,
                                    const int iat,
                                    ValueVectorT<VT>& psi,
                                    GradVectorT<VT>& dpsi,
                                    ValueVectorT<VT>& d2psi)
{
  if (!offload_mapper_)
  {
    const PointType& r = P.activeR(iat);
    PointType ru(prim_lattice_.toUnit_floor(r));

    SplineInst->evaluate_vgh(ru, myV, myG, myH);
    assign_vgl<VT>(r, psi, dpsi, d2psi, 0, psi.size());
    return;
  }

  const PointType& r = P.activeR(iat);
  PointType ru(prim_lattice_.toUnit_floor(r));

  const size_t ChunkSizePerTeam = 512;
  const int NumTeams            = (myV.size() + ChunkSizePerTeam - 1) / ChunkSizePerTeam;

  const auto spline_padded_size = myV.size();
  const auto sposet_padded_size = getAlignedSize<TT>(OrbitalSetSize);
  // for V(1)G(3)H(6) intermediate result
  offload_scratch.resize(spline_padded_size * SoAFields3D::NUM_FIELDS);
  // for V(1)G(3)L(1) final result
  results_scratch.resize(sposet_padded_size * 5);

  // Ye: need to extract sizes and pointers before entering target region
  auto* offload_scratch_ptr = offload_scratch.data();
  auto* results_scratch_ptr = results_scratch.data();
  const auto x = r[0], y = r[1], z = r[2];
  const auto rux = ru[0], ruy = ru[1], ruz = ru[2];
  const auto myKcart_padded_size   = myKcart_offload->capacity();
  auto* mKK_ptr                    = mKK_offload->data();
  auto* GGt_ptr                    = GGt_offload->data();
  auto* prim_lattice_G_ptr         = prim_lattice_G_offload->data();
  auto* myKcart_ptr                = myKcart_offload->data();
  const size_t nComplexBands_local = nComplexBands;
  const auto requested_orb_size    = psi.size();
  const auto num_complex_splines   = kPoints.size();

  {
    ScopedTimer offload(offload_timer_);
    multi_pos_copy.resize(3);
    multi_pos_copy[0] = rux;
    multi_pos_copy[1] = ruy;
    multi_pos_copy[2] = ruz;
    multi_pos_copy.updateTo();

    offload_mapper_->mw_evaluate_vgh(1, multi_pos_copy.data(), 3, offload_scratch_ptr,
                                     spline_padded_size * SoAFields3D::NUM_FIELDS, spline_padded_size);

    PRAGMA_OFFLOAD("omp target teams distribute num_teams(NumTeams) \
                map(always, from: results_scratch_ptr[0:sposet_padded_size*5])")
    for (int team_id = 0; team_id < NumTeams; team_id++)
    {
      const size_t first = ChunkSizePerTeam * team_id;
      const size_t last  = omptarget::min(first + ChunkSizePerTeam, spline_padded_size);

      const ST G[9]      = {prim_lattice_G_ptr[0], prim_lattice_G_ptr[1], prim_lattice_G_ptr[2],
                            prim_lattice_G_ptr[3], prim_lattice_G_ptr[4], prim_lattice_G_ptr[5],
                            prim_lattice_G_ptr[6], prim_lattice_G_ptr[7], prim_lattice_G_ptr[8]};
      const ST symGGt[6] = {GGt_ptr[0], GGt_ptr[1] + GGt_ptr[3], GGt_ptr[2] + GGt_ptr[6],
                            GGt_ptr[4], GGt_ptr[5] + GGt_ptr[7], GGt_ptr[8]};

      PRAGMA_OFFLOAD("omp parallel for")
      for (int index = 0; index < last - first; index++)
      {
        const int output_index = first + index;
        offload_scratch_ptr[spline_padded_size * SoAFields3D::LAPL + output_index] =
            SymTrace(offload_scratch_ptr[spline_padded_size * SoAFields3D::HESS00 + output_index],
                     offload_scratch_ptr[spline_padded_size * SoAFields3D::HESS01 + output_index],
                     offload_scratch_ptr[spline_padded_size * SoAFields3D::HESS02 + output_index],
                     offload_scratch_ptr[spline_padded_size * SoAFields3D::HESS11 + output_index],
                     offload_scratch_ptr[spline_padded_size * SoAFields3D::HESS12 + output_index],
                     offload_scratch_ptr[spline_padded_size * SoAFields3D::HESS22 + output_index], symGGt);
      }
      const size_t first_cplx = first / 2;
      const size_t last_cplx  = omptarget::min(last / 2, num_complex_splines);
      PRAGMA_OFFLOAD("omp parallel for")
      for (int index = first_cplx; index < last_cplx; index++)
        C2R::assign_vgl(x, y, z, results_scratch_ptr, sposet_padded_size, mKK_ptr, offload_scratch_ptr,
                        spline_padded_size, G, myKcart_ptr, myKcart_padded_size, nComplexBands_local, index);
    }
  }

  for (size_t i = 0; i < requested_orb_size; i++)
  {
    psi[i]     = static_cast<VT>(results_scratch[i]);
    dpsi[i][0] = static_cast<VT>(results_scratch[i + sposet_padded_size * 1]);
    dpsi[i][1] = static_cast<VT>(results_scratch[i + sposet_padded_size * 2]);
    dpsi[i][2] = static_cast<VT>(results_scratch[i + sposet_padded_size * 3]);
    d2psi[i]   = static_cast<VT>(results_scratch[i + sposet_padded_size * 4]);
  }
}

template<typename ST>
void SplineC2R<ST>::evaluateVGL(const ParticleSet& P,
                                const int iat,
                                ValueVectorT<SPValue>& psi,
                                GradVectorT<SPValue>& dpsi,
                                ValueVectorT<SPValue>& d2psi)
{
  evaluateVGLImpl<SPValue>(P, iat, psi, dpsi, d2psi);
}

template<typename ST>
void SplineC2R<ST>::evaluateVGL(const ParticleSet& P,
                                const int iat,
                                ValueVectorT<DPValue>& psi,
                                GradVectorT<DPValue>& dpsi,
                                ValueVectorT<DPValue>& d2psi)
{
  evaluateVGLImpl<DPValue>(P, iat, psi, dpsi, d2psi);
}

template<typename ST>
template<typename VT>
void SplineC2R<ST>::evaluateVGLMultiPos(const Vector<ST, OffloadPinnedAllocator<ST>>& multi_pos,
                                        Vector<ST, OffloadPinnedAllocator<ST>>& offload_scratch,
                                        Vector<TT, OffloadPinnedAllocator<TT>>& results_scratch,
                                        const RefVector<ValueVectorT<VT>>& psi_v_list,
                                        const RefVector<GradVectorT<VT>>& dpsi_v_list,
                                        const RefVector<ValueVectorT<VT>>& d2psi_v_list) const
{
  const size_t num_pos          = psi_v_list.size();
  const size_t ChunkSizePerTeam = 512;
  const int NumTeams            = (myV.size() + ChunkSizePerTeam - 1) / ChunkSizePerTeam;
  const auto spline_padded_size = myV.size();
  const auto sposet_padded_size = getAlignedSize<TT>(OrbitalSetSize);
  // for V(1)G(3)H(6) intermediate result
  offload_scratch.resize(spline_padded_size * num_pos * SoAFields3D::NUM_FIELDS);
  // for V(1)G(3)L(1) final result
  results_scratch.resize(sposet_padded_size * num_pos * 5);

  // Ye: need to extract sizes and pointers before entering target region
  auto* pos_copy_ptr               = const_cast<ST*>(multi_pos.data());
  auto* offload_scratch_ptr        = offload_scratch.data();
  auto* results_scratch_ptr        = results_scratch.data();
  const auto myKcart_padded_size   = myKcart_offload->capacity();
  auto* mKK_ptr                    = mKK_offload->data();
  auto* GGt_ptr                    = GGt_offload->data();
  auto* prim_lattice_G_ptr         = prim_lattice_G_offload->data();
  auto* myKcart_ptr                = myKcart_offload->data();
  const size_t nComplexBands_local = nComplexBands;
  const auto requested_orb_size    = psi_v_list[0].get().size();
  const auto num_complex_splines   = kPoints.size();

  {
    ScopedTimer offload(offload_timer_);
    const_cast<Vector<ST, OffloadPinnedAllocator<ST>>&>(multi_pos).updateTo();

    // pos_copy_ptr offset 3 skips r[3] and points to ru[3]
    offload_mapper_->mw_evaluate_vgh(num_pos, pos_copy_ptr + 3, 6, offload_scratch_ptr,
                                     spline_padded_size * SoAFields3D::NUM_FIELDS, spline_padded_size);

    PRAGMA_OFFLOAD("omp target teams distribute collapse(2) num_teams(NumTeams*num_pos) \
                    map(always, from: results_scratch_ptr[0:sposet_padded_size*num_pos*5])")
    for (int iw = 0; iw < num_pos; iw++)
      for (int team_id = 0; team_id < NumTeams; team_id++)
      {
        const size_t first = ChunkSizePerTeam * team_id;
        const size_t last  = omptarget::min(first + ChunkSizePerTeam, spline_padded_size);

        auto* restrict offload_scratch_iw_ptr = offload_scratch_ptr + spline_padded_size * iw * SoAFields3D::NUM_FIELDS;
        auto* restrict psi_iw_ptr             = results_scratch_ptr + sposet_padded_size * iw * 5;

        const ST G[9]      = {prim_lattice_G_ptr[0], prim_lattice_G_ptr[1], prim_lattice_G_ptr[2],
                              prim_lattice_G_ptr[3], prim_lattice_G_ptr[4], prim_lattice_G_ptr[5],
                              prim_lattice_G_ptr[6], prim_lattice_G_ptr[7], prim_lattice_G_ptr[8]};
        const ST symGGt[6] = {GGt_ptr[0], GGt_ptr[1] + GGt_ptr[3], GGt_ptr[2] + GGt_ptr[6],
                              GGt_ptr[4], GGt_ptr[5] + GGt_ptr[7], GGt_ptr[8]};

        PRAGMA_OFFLOAD("omp parallel for")
        for (int index = 0; index < last - first; index++)
        {
          const int output_index = first + index;
          offload_scratch_iw_ptr[spline_padded_size * SoAFields3D::LAPL + output_index] =
              SymTrace(offload_scratch_iw_ptr[spline_padded_size * SoAFields3D::HESS00 + output_index],
                       offload_scratch_iw_ptr[spline_padded_size * SoAFields3D::HESS01 + output_index],
                       offload_scratch_iw_ptr[spline_padded_size * SoAFields3D::HESS02 + output_index],
                       offload_scratch_iw_ptr[spline_padded_size * SoAFields3D::HESS11 + output_index],
                       offload_scratch_iw_ptr[spline_padded_size * SoAFields3D::HESS12 + output_index],
                       offload_scratch_iw_ptr[spline_padded_size * SoAFields3D::HESS22 + output_index], symGGt);
        }
        const size_t first_cplx = first / 2;
        const size_t last_cplx  = omptarget::min(last / 2, num_complex_splines);
        PRAGMA_OFFLOAD("omp parallel for")
        for (int index = first_cplx; index < last_cplx; index++)
          C2R::assign_vgl(pos_copy_ptr[iw * 6], pos_copy_ptr[iw * 6 + 1], pos_copy_ptr[iw * 6 + 2], psi_iw_ptr,
                          sposet_padded_size, mKK_ptr, offload_scratch_iw_ptr, spline_padded_size, G, myKcart_ptr,
                          myKcart_padded_size, nComplexBands_local, index);
      }
  }

  for (int iw = 0; iw < num_pos; ++iw)
  {
    auto* restrict results_iw_ptr = results_scratch_ptr + sposet_padded_size * iw * 5;
    ValueVectorT<VT>& psi_v(psi_v_list[iw]);
    GradVectorT<VT>& dpsi_v(dpsi_v_list[iw]);
    ValueVectorT<VT>& d2psi_v(d2psi_v_list[iw]);
    for (size_t i = 0; i < requested_orb_size; i++)
    {
      psi_v[i]     = static_cast<VT>(results_iw_ptr[i]);
      dpsi_v[i][0] = static_cast<VT>(results_iw_ptr[i + sposet_padded_size]);
      dpsi_v[i][1] = static_cast<VT>(results_iw_ptr[i + sposet_padded_size * 2]);
      dpsi_v[i][2] = static_cast<VT>(results_iw_ptr[i + sposet_padded_size * 3]);
      d2psi_v[i]   = static_cast<VT>(results_iw_ptr[i + sposet_padded_size * 4]);
    }
  }
}

template<typename ST>
template<typename VT>
void SplineC2R<ST>::mw_evaluateVGLImpl(const RefVectorWithLeader<SPOSet>& sa_list,
                                       const RefVectorWithLeader<ParticleSet>& P_list,
                                       int iat,
                                       const RefVector<ValueVectorT<VT>>& psi_v_list,
                                       const RefVector<GradVectorT<VT>>& dpsi_v_list,
                                       const RefVector<ValueVectorT<VT>>& d2psi_v_list) const
{
  if (!offload_mapper_)
  {
    BsplineSet::mw_evaluateVGL(sa_list, P_list, iat, psi_v_list, dpsi_v_list, d2psi_v_list);
    return;
  }

  assert(this == &sa_list.getLeader());
  auto& phi_leader         = sa_list.getCastedLeader<SplineC2R<ST>>();
  auto& mw_mem             = phi_leader.mw_mem_handle_.getResource();
  auto& mw_pos_copy        = mw_mem.mw_pos_copy;
  auto& mw_offload_scratch = mw_mem.mw_offload_scratch;
  auto& mw_results_scratch = mw_mem.mw_results_scratch;
  const int nwalkers       = sa_list.size();
  mw_pos_copy.resize(nwalkers * 6);

  // pack particle positions
  for (int iw = 0; iw < nwalkers; ++iw)
  {
    const PointType& r = P_list[iw].activeR(iat);
    PointType ru(prim_lattice_.toUnit_floor(r));
    mw_pos_copy[iw * 6]     = r[0];
    mw_pos_copy[iw * 6 + 1] = r[1];
    mw_pos_copy[iw * 6 + 2] = r[2];
    mw_pos_copy[iw * 6 + 3] = ru[0];
    mw_pos_copy[iw * 6 + 4] = ru[1];
    mw_pos_copy[iw * 6 + 5] = ru[2];
  }

  phi_leader.template evaluateVGLMultiPos<VT>(mw_pos_copy, mw_offload_scratch, mw_results_scratch, psi_v_list,
                                              dpsi_v_list, d2psi_v_list);
}

template<typename ST>
void SplineC2R<ST>::mw_evaluateVGL(const RefVectorWithLeader<SPOSet>& sa_list,
                                   const RefVectorWithLeader<ParticleSet>& P_list,
                                   int iat,
                                   const RefVector<ValueVectorT<SPValue>>& psi_v_list,
                                   const RefVector<GradVectorT<SPValue>>& dpsi_v_list,
                                   const RefVector<ValueVectorT<SPValue>>& d2psi_v_list) const
{
  mw_evaluateVGLImpl<SPValue>(sa_list, P_list, iat, psi_v_list, dpsi_v_list, d2psi_v_list);
}

template<typename ST>
void SplineC2R<ST>::mw_evaluateVGL(const RefVectorWithLeader<SPOSet>& sa_list,
                                   const RefVectorWithLeader<ParticleSet>& P_list,
                                   int iat,
                                   const RefVector<ValueVectorT<DPValue>>& psi_v_list,
                                   const RefVector<GradVectorT<DPValue>>& dpsi_v_list,
                                   const RefVector<ValueVectorT<DPValue>>& d2psi_v_list) const
{
  mw_evaluateVGLImpl<DPValue>(sa_list, P_list, iat, psi_v_list, dpsi_v_list, d2psi_v_list);
}

template<typename ST>
template<typename VT>
void SplineC2R<ST>::mw_evaluateVGLandDetRatioGradsImpl(const RefVectorWithLeader<SPOSet>& spo_list,
                                                       const RefVectorWithLeader<ParticleSet>& P_list,
                                                       int iat,
                                                       const std::vector<const VT*>& invRow_ptr_list,
                                                       OffloadMWVGLArrayT<VT>& phi_vgl_v,
                                                       std::vector<VT>& ratios,
                                                       std::vector<GradTypeT<VT>>& grads) const
{
  if (!offload_mapper_)
  {
    BsplineSet::mw_evaluateVGLandDetRatioGrads(spo_list, P_list, iat, invRow_ptr_list, phi_vgl_v, ratios, grads);
    return;
  }

  assert(this == &spo_list.getLeader());
  auto& phi_leader         = spo_list.getCastedLeader<SplineC2R<ST>>();
  auto& mw_mem             = phi_leader.mw_mem_handle_.getResource();
  auto& buffer_H2D         = mw_mem.buffer_H2D;
  auto& rg_private         = mw_mem.rg_private;
  auto& mw_offload_scratch = mw_mem.mw_offload_scratch;
  auto& mw_results_scratch = mw_mem.mw_results_scratch;
  const int nwalkers       = spo_list.size();
  buffer_H2D.resize(nwalkers, sizeof(ST) * 6 + sizeof(VT*));

  // pack particle positions and invRow pointers.
  for (int iw = 0; iw < nwalkers; ++iw)
  {
    const PointType& r = P_list[iw].activeR(iat);
    PointType ru(prim_lattice_.toUnit_floor(r));
    Vector<ST> pos_copy(reinterpret_cast<ST*>(buffer_H2D[iw]), 6);

    pos_copy[0] = r[0];
    pos_copy[1] = r[1];
    pos_copy[2] = r[2];
    pos_copy[3] = ru[0];
    pos_copy[4] = ru[1];
    pos_copy[5] = ru[2];

    auto& invRow_ptr = *reinterpret_cast<const VT**>(buffer_H2D[iw] + sizeof(ST) * 6);
    invRow_ptr       = invRow_ptr_list[iw];
  }

  const size_t num_pos          = nwalkers;
  const auto spline_padded_size = myV.size();
  const auto sposet_padded_size = getAlignedSize<TT>(OrbitalSetSize);
  const size_t ChunkSizePerTeam = 512;
  const int NumTeams            = (myV.size() + ChunkSizePerTeam - 1) / ChunkSizePerTeam;

  mw_offload_scratch.resize(spline_padded_size * num_pos * SoAFields3D::NUM_FIELDS);
  // for V(1)G(3)L(1) final result
  mw_results_scratch.resize(sposet_padded_size * num_pos * 5);
  // per team ratio and grads
  rg_private.resize(num_pos, NumTeams * 4);

  // Ye: need to extract sizes and pointers before entering target region
  auto* buffer_H2D_ptr             = buffer_H2D.data();
  auto* offload_scratch_ptr        = mw_offload_scratch.data();
  auto* results_scratch_ptr        = mw_results_scratch.data();
  const auto myKcart_padded_size   = myKcart_offload->capacity();
  auto* mKK_ptr                    = mKK_offload->data();
  auto* GGt_ptr                    = GGt_offload->data();
  auto* prim_lattice_G_ptr         = prim_lattice_G_offload->data();
  auto* myKcart_ptr                = myKcart_offload->data();
  auto* phi_vgl_ptr                = phi_vgl_v.data();
  auto* rg_private_ptr             = rg_private.data();
  const size_t buffer_H2D_stride   = buffer_H2D.cols();
  const auto requested_orb_size    = phi_vgl_v.size(2);
  const size_t phi_vgl_stride      = num_pos * requested_orb_size;
  const size_t nComplexBands_local = nComplexBands;
  const auto num_complex_splines   = kPoints.size();

  {
    ScopedTimer offload(offload_timer_);
    buffer_H2D.updateTo();

    {
      assert(buffer_H2D.cols() % sizeof(ST) == 0 && "Bug! buffer_H2D.cols() not divisible by sizeof(ST)");
      const int pos_stride = buffer_H2D.cols() / sizeof(ST);
      // buffer_H2D offset 3 skips r[3] and points to ru[3]
      offload_mapper_->mw_evaluate_vgh(num_pos, reinterpret_cast<ST*>(buffer_H2D.data()) + 3, pos_stride,
                                       offload_scratch_ptr, spline_padded_size * SoAFields3D::NUM_FIELDS,
                                       spline_padded_size);
    }

    PRAGMA_OFFLOAD("omp target teams distribute collapse(2) num_teams(NumTeams*num_pos) \
                    map(always, from: rg_private_ptr[0:rg_private.size()])")
    for (int iw = 0; iw < num_pos; iw++)
      for (int team_id = 0; team_id < NumTeams; team_id++)
      {
        const size_t first = ChunkSizePerTeam * team_id;
        const size_t last  = omptarget::min(first + ChunkSizePerTeam, spline_padded_size);

        auto* restrict offload_scratch_iw_ptr = offload_scratch_ptr + spline_padded_size * iw * SoAFields3D::NUM_FIELDS;
        auto* restrict psi_iw_ptr             = results_scratch_ptr + sposet_padded_size * iw * 5;
        const auto* restrict pos_iw_ptr       = reinterpret_cast<ST*>(buffer_H2D_ptr + buffer_H2D_stride * iw);
        const auto* restrict invRow_iw_ptr =
            *reinterpret_cast<const VT**>(buffer_H2D_ptr + buffer_H2D_stride * iw + sizeof(ST) * 6);

        const ST G[9]      = {prim_lattice_G_ptr[0], prim_lattice_G_ptr[1], prim_lattice_G_ptr[2],
                              prim_lattice_G_ptr[3], prim_lattice_G_ptr[4], prim_lattice_G_ptr[5],
                              prim_lattice_G_ptr[6], prim_lattice_G_ptr[7], prim_lattice_G_ptr[8]};
        const ST symGGt[6] = {GGt_ptr[0], GGt_ptr[1] + GGt_ptr[3], GGt_ptr[2] + GGt_ptr[6],
                              GGt_ptr[4], GGt_ptr[5] + GGt_ptr[7], GGt_ptr[8]};

        PRAGMA_OFFLOAD("omp parallel for")
        for (int index = 0; index < last - first; index++)
        {
          const int output_index = first + index;
          offload_scratch_iw_ptr[spline_padded_size * SoAFields3D::LAPL + output_index] =
              SymTrace(offload_scratch_iw_ptr[spline_padded_size * SoAFields3D::HESS00 + output_index],
                       offload_scratch_iw_ptr[spline_padded_size * SoAFields3D::HESS01 + output_index],
                       offload_scratch_iw_ptr[spline_padded_size * SoAFields3D::HESS02 + output_index],
                       offload_scratch_iw_ptr[spline_padded_size * SoAFields3D::HESS11 + output_index],
                       offload_scratch_iw_ptr[spline_padded_size * SoAFields3D::HESS12 + output_index],
                       offload_scratch_iw_ptr[spline_padded_size * SoAFields3D::HESS22 + output_index], symGGt);
        }
        const size_t first_cplx = first / 2;
        const size_t last_cplx  = omptarget::min(last / 2, num_complex_splines);
        PRAGMA_OFFLOAD("omp parallel for")
        for (int index = first_cplx; index < last_cplx; index++)
          C2R::assign_vgl(pos_iw_ptr[0], pos_iw_ptr[1], pos_iw_ptr[2], psi_iw_ptr, sposet_padded_size, mKK_ptr,
                          offload_scratch_iw_ptr, spline_padded_size, G, myKcart_ptr, myKcart_padded_size,
                          nComplexBands_local, index);

        TT* restrict psi    = psi_iw_ptr;
        TT* restrict dpsi_x = psi_iw_ptr + sposet_padded_size;
        TT* restrict dpsi_y = psi_iw_ptr + sposet_padded_size * 2;
        TT* restrict dpsi_z = psi_iw_ptr + sposet_padded_size * 3;
        TT* restrict d2psi  = psi_iw_ptr + sposet_padded_size * 4;

        VT* restrict out_phi    = phi_vgl_ptr + iw * requested_orb_size;
        VT* restrict out_dphi_x = out_phi + phi_vgl_stride;
        VT* restrict out_dphi_y = out_dphi_x + phi_vgl_stride;
        VT* restrict out_dphi_z = out_dphi_y + phi_vgl_stride;
        VT* restrict out_d2phi  = out_dphi_z + phi_vgl_stride;

        const size_t first_real = first_cplx + omptarget::min(nComplexBands_local, first_cplx);
        const size_t last_real =
            omptarget::min(last_cplx + omptarget::min(nComplexBands_local, last_cplx), requested_orb_size);
        TT ratio(0), grad_x(0), grad_y(0), grad_z(0);
        PRAGMA_OFFLOAD("omp parallel for reduction(+: ratio, grad_x, grad_y, grad_z)")
        for (int j = first_real; j < last_real; j++)
        {
          out_phi[j]    = static_cast<VT>(psi[j]);
          out_dphi_x[j] = static_cast<VT>(dpsi_x[j]);
          out_dphi_y[j] = static_cast<VT>(dpsi_y[j]);
          out_dphi_z[j] = static_cast<VT>(dpsi_z[j]);
          out_d2phi[j]  = static_cast<VT>(d2psi[j]);

          const TT inv_val = static_cast<TT>(invRow_iw_ptr[j]);
          ratio += psi[j] * inv_val;
          grad_x += dpsi_x[j] * inv_val;
          grad_y += dpsi_y[j] * inv_val;
          grad_z += dpsi_z[j] * inv_val;
        }

        rg_private_ptr[(iw * NumTeams + team_id) * 4]     = ratio;
        rg_private_ptr[(iw * NumTeams + team_id) * 4 + 1] = grad_x;
        rg_private_ptr[(iw * NumTeams + team_id) * 4 + 2] = grad_y;
        rg_private_ptr[(iw * NumTeams + team_id) * 4 + 3] = grad_z;
      }
  }

  for (int iw = 0; iw < num_pos; iw++)
  {
    TT ratio(0);
    for (int team_id = 0; team_id < NumTeams; team_id++)
      ratio += rg_private[iw][team_id * 4];
    ratios[iw] = static_cast<VT>(ratio);

    TT grad_x(0), grad_y(0), grad_z(0);
    for (int team_id = 0; team_id < NumTeams; team_id++)
    {
      grad_x += rg_private[iw][team_id * 4 + 1];
      grad_y += rg_private[iw][team_id * 4 + 2];
      grad_z += rg_private[iw][team_id * 4 + 3];
    }
    grads[iw] = GradTypeT<VT>{static_cast<VT>(grad_x / ratio), static_cast<VT>(grad_y / ratio),
                              static_cast<VT>(grad_z / ratio)};
  }
}

template<typename ST>
void SplineC2R<ST>::mw_evaluateVGLandDetRatioGrads(const RefVectorWithLeader<SPOSet>& spo_list,
                                                   const RefVectorWithLeader<ParticleSet>& P_list,
                                                   int iat,
                                                   const std::vector<const SPValue*>& invRow_ptr_list,
                                                   OffloadMWVGLArrayT<SPValue>& phi_vgl_v,
                                                   std::vector<SPValue>& ratios,
                                                   std::vector<GradTypeT<SPValue>>& grads) const
{
  mw_evaluateVGLandDetRatioGradsImpl<SPValue>(spo_list, P_list, iat, invRow_ptr_list, phi_vgl_v, ratios, grads);
}

template<typename ST>
void SplineC2R<ST>::mw_evaluateVGLandDetRatioGrads(const RefVectorWithLeader<SPOSet>& spo_list,
                                                   const RefVectorWithLeader<ParticleSet>& P_list,
                                                   int iat,
                                                   const std::vector<const DPValue*>& invRow_ptr_list,
                                                   OffloadMWVGLArrayT<DPValue>& phi_vgl_v,
                                                   std::vector<DPValue>& ratios,
                                                   std::vector<GradTypeT<DPValue>>& grads) const
{
  mw_evaluateVGLandDetRatioGradsImpl<DPValue>(spo_list, P_list, iat, invRow_ptr_list, phi_vgl_v, ratios, grads);
}

template<typename ST>
void SplineC2R<ST>::assign_vgh(const PointType& r,
                               ValueVector& psi,
                               GradVector& dpsi,
                               HessVector& grad_grad_psi,
                               int first,
                               int last) const
{
  // protect last
  last = last > kPoints.size() ? kPoints.size() : last;

  const ST g00 = prim_lattice_.G(0), g01 = prim_lattice_.G(1), g02 = prim_lattice_.G(2), g10 = prim_lattice_.G(3),
           g11 = prim_lattice_.G(4), g12 = prim_lattice_.G(5), g20 = prim_lattice_.G(6), g21 = prim_lattice_.G(7),
           g22 = prim_lattice_.G(8);
  const ST x = r[0], y = r[1], z = r[2];

  const ST* restrict k0 = myKcart_offload->data(0);
  const ST* restrict k1 = myKcart_offload->data(1);
  const ST* restrict k2 = myKcart_offload->data(2);

  const ST* restrict g0  = myG.data(0);
  const ST* restrict g1  = myG.data(1);
  const ST* restrict g2  = myG.data(2);
  const ST* restrict h00 = myH.data(0);
  const ST* restrict h01 = myH.data(1);
  const ST* restrict h02 = myH.data(2);
  const ST* restrict h11 = myH.data(3);
  const ST* restrict h12 = myH.data(4);
  const ST* restrict h22 = myH.data(5);

  const size_t requested_orb_size = psi.size();
#pragma omp simd
  for (size_t j = first; j < std::min(nComplexBands, last); j++)
  {
    int jr = j << 1;
    int ji = jr + 1;

    const ST kX    = k0[j];
    const ST kY    = k1[j];
    const ST kZ    = k2[j];
    const ST val_r = myV[jr];
    const ST val_i = myV[ji];

    //phase
    ST s, c;
    omptarget::sincos(-(x * kX + y * kY + z * kZ), &s, &c);

    //dot(prim_lattice_.G,myG[j])
    const ST dX_r = g00 * g0[jr] + g01 * g1[jr] + g02 * g2[jr];
    const ST dY_r = g10 * g0[jr] + g11 * g1[jr] + g12 * g2[jr];
    const ST dZ_r = g20 * g0[jr] + g21 * g1[jr] + g22 * g2[jr];

    const ST dX_i = g00 * g0[ji] + g01 * g1[ji] + g02 * g2[ji];
    const ST dY_i = g10 * g0[ji] + g11 * g1[ji] + g12 * g2[ji];
    const ST dZ_i = g20 * g0[ji] + g21 * g1[ji] + g22 * g2[ji];

    // \f$\nabla \psi_r + {\bf k}\psi_i\f$
    const ST gX_r = dX_r + val_i * kX;
    const ST gY_r = dY_r + val_i * kY;
    const ST gZ_r = dZ_r + val_i * kZ;
    const ST gX_i = dX_i - val_r * kX;
    const ST gY_i = dY_i - val_r * kY;
    const ST gZ_i = dZ_i - val_r * kZ;

    if (jr < requested_orb_size)
    {
      psi[jr]     = c * val_r - s * val_i;
      dpsi[jr][0] = c * gX_r - s * gX_i;
      dpsi[jr][1] = c * gY_r - s * gY_i;
      dpsi[jr][2] = c * gZ_r - s * gZ_i;
    }

    if (ji < requested_orb_size)
    {
      psi[ji]     = c * val_i + s * val_r;
      dpsi[ji][0] = c * gX_i + s * gX_r;
      dpsi[ji][1] = c * gY_i + s * gY_r;
      dpsi[ji][2] = c * gZ_i + s * gZ_r;
    }

    const ST h_xx_r =
        v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g00, g01, g02, g00, g01, g02) + kX * (gX_i + dX_i);
    const ST h_xy_r =
        v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g00, g01, g02, g10, g11, g12) + kX * (gY_i + dY_i);
    const ST h_xz_r =
        v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g00, g01, g02, g20, g21, g22) + kX * (gZ_i + dZ_i);
    const ST h_yx_r =
        v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g10, g11, g12, g00, g01, g02) + kY * (gX_i + dX_i);
    const ST h_yy_r =
        v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g10, g11, g12, g10, g11, g12) + kY * (gY_i + dY_i);
    const ST h_yz_r =
        v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g10, g11, g12, g20, g21, g22) + kY * (gZ_i + dZ_i);
    const ST h_zx_r =
        v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g20, g21, g22, g00, g01, g02) + kZ * (gX_i + dX_i);
    const ST h_zy_r =
        v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g20, g21, g22, g10, g11, g12) + kZ * (gY_i + dY_i);
    const ST h_zz_r =
        v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g20, g21, g22, g20, g21, g22) + kZ * (gZ_i + dZ_i);

    const ST h_xx_i =
        v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g00, g01, g02, g00, g01, g02) - kX * (gX_r + dX_r);
    const ST h_xy_i =
        v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g00, g01, g02, g10, g11, g12) - kX * (gY_r + dY_r);
    const ST h_xz_i =
        v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g00, g01, g02, g20, g21, g22) - kX * (gZ_r + dZ_r);
    const ST h_yx_i =
        v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g10, g11, g12, g00, g01, g02) - kY * (gX_r + dX_r);
    const ST h_yy_i =
        v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g10, g11, g12, g10, g11, g12) - kY * (gY_r + dY_r);
    const ST h_yz_i =
        v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g10, g11, g12, g20, g21, g22) - kY * (gZ_r + dZ_r);
    const ST h_zx_i =
        v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g20, g21, g22, g00, g01, g02) - kZ * (gX_r + dX_r);
    const ST h_zy_i =
        v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g20, g21, g22, g10, g11, g12) - kZ * (gY_r + dY_r);
    const ST h_zz_i =
        v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g20, g21, g22, g20, g21, g22) - kZ * (gZ_r + dZ_r);

    if (jr < requested_orb_size)
    {
      grad_grad_psi[jr][0] = c * h_xx_r - s * h_xx_i;
      grad_grad_psi[jr][1] = c * h_xy_r - s * h_xy_i;
      grad_grad_psi[jr][2] = c * h_xz_r - s * h_xz_i;
      grad_grad_psi[jr][3] = c * h_yx_r - s * h_yx_i;
      grad_grad_psi[jr][4] = c * h_yy_r - s * h_yy_i;
      grad_grad_psi[jr][5] = c * h_yz_r - s * h_yz_i;
      grad_grad_psi[jr][6] = c * h_zx_r - s * h_zx_i;
      grad_grad_psi[jr][7] = c * h_zy_r - s * h_zy_i;
      grad_grad_psi[jr][8] = c * h_zz_r - s * h_zz_i;
    }

    if (ji < requested_orb_size)
    {
      grad_grad_psi[ji][0] = c * h_xx_i + s * h_xx_r;
      grad_grad_psi[ji][1] = c * h_xy_i + s * h_xy_r;
      grad_grad_psi[ji][2] = c * h_xz_i + s * h_xz_r;
      grad_grad_psi[ji][3] = c * h_yx_i + s * h_yx_r;
      grad_grad_psi[ji][4] = c * h_yy_i + s * h_yy_r;
      grad_grad_psi[ji][5] = c * h_yz_i + s * h_yz_r;
      grad_grad_psi[ji][6] = c * h_zx_i + s * h_zx_r;
      grad_grad_psi[ji][7] = c * h_zy_i + s * h_zy_r;
      grad_grad_psi[ji][8] = c * h_zz_i + s * h_zz_r;
    }
  }

#pragma omp simd
  for (size_t j = std::max(nComplexBands, first); j < last; j++)
  {
    int jr = j << 1;
    int ji = jr + 1;

    const ST kX    = k0[j];
    const ST kY    = k1[j];
    const ST kZ    = k2[j];
    const ST val_r = myV[jr];
    const ST val_i = myV[ji];

    //phase
    ST s, c;
    omptarget::sincos(-(x * kX + y * kY + z * kZ), &s, &c);

    //dot(prim_lattice_.G,myG[j])
    const ST dX_r = g00 * g0[jr] + g01 * g1[jr] + g02 * g2[jr];
    const ST dY_r = g10 * g0[jr] + g11 * g1[jr] + g12 * g2[jr];
    const ST dZ_r = g20 * g0[jr] + g21 * g1[jr] + g22 * g2[jr];

    const ST dX_i = g00 * g0[ji] + g01 * g1[ji] + g02 * g2[ji];
    const ST dY_i = g10 * g0[ji] + g11 * g1[ji] + g12 * g2[ji];
    const ST dZ_i = g20 * g0[ji] + g21 * g1[ji] + g22 * g2[ji];

    // \f$\nabla \psi_r + {\bf k}\psi_i\f$
    const ST gX_r = dX_r + val_i * kX;
    const ST gY_r = dY_r + val_i * kY;
    const ST gZ_r = dZ_r + val_i * kZ;
    const ST gX_i = dX_i - val_r * kX;
    const ST gY_i = dY_i - val_r * kY;
    const ST gZ_i = dZ_i - val_r * kZ;

    if (const size_t psiIndex = nComplexBands + j; psiIndex < requested_orb_size)
    {
      psi[psiIndex]     = c * val_r - s * val_i;
      dpsi[psiIndex][0] = c * gX_r - s * gX_i;
      dpsi[psiIndex][1] = c * gY_r - s * gY_i;
      dpsi[psiIndex][2] = c * gZ_r - s * gZ_i;

      const ST h_xx_r = v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g00, g01, g02, g00, g01, g02) +
          kX * (gX_i + dX_i);
      const ST h_xy_r = v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g00, g01, g02, g10, g11, g12) +
          kX * (gY_i + dY_i);
      const ST h_xz_r = v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g00, g01, g02, g20, g21, g22) +
          kX * (gZ_i + dZ_i);
      const ST h_yx_r = v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g10, g11, g12, g00, g01, g02) +
          kY * (gX_i + dX_i);
      const ST h_yy_r = v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g10, g11, g12, g10, g11, g12) +
          kY * (gY_i + dY_i);
      const ST h_yz_r = v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g10, g11, g12, g20, g21, g22) +
          kY * (gZ_i + dZ_i);
      const ST h_zx_r = v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g20, g21, g22, g00, g01, g02) +
          kZ * (gX_i + dX_i);
      const ST h_zy_r = v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g20, g21, g22, g10, g11, g12) +
          kZ * (gY_i + dY_i);
      const ST h_zz_r = v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g20, g21, g22, g20, g21, g22) +
          kZ * (gZ_i + dZ_i);

      const ST h_xx_i = v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g00, g01, g02, g00, g01, g02) -
          kX * (gX_r + dX_r);
      const ST h_xy_i = v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g00, g01, g02, g10, g11, g12) -
          kX * (gY_r + dY_r);
      const ST h_xz_i = v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g00, g01, g02, g20, g21, g22) -
          kX * (gZ_r + dZ_r);
      const ST h_yx_i = v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g10, g11, g12, g00, g01, g02) -
          kY * (gX_r + dX_r);
      const ST h_yy_i = v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g10, g11, g12, g10, g11, g12) -
          kY * (gY_r + dY_r);
      const ST h_yz_i = v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g10, g11, g12, g20, g21, g22) -
          kY * (gZ_r + dZ_r);
      const ST h_zx_i = v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g20, g21, g22, g00, g01, g02) -
          kZ * (gX_r + dX_r);
      const ST h_zy_i = v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g20, g21, g22, g10, g11, g12) -
          kZ * (gY_r + dY_r);
      const ST h_zz_i = v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g20, g21, g22, g20, g21, g22) -
          kZ * (gZ_r + dZ_r);

      grad_grad_psi[psiIndex][0] = c * h_xx_r - s * h_xx_i;
      grad_grad_psi[psiIndex][1] = c * h_xy_r - s * h_xy_i;
      grad_grad_psi[psiIndex][2] = c * h_xz_r - s * h_xz_i;
      grad_grad_psi[psiIndex][3] = c * h_yx_r - s * h_yx_i;
      grad_grad_psi[psiIndex][4] = c * h_yy_r - s * h_yy_i;
      grad_grad_psi[psiIndex][5] = c * h_yz_r - s * h_yz_i;
      grad_grad_psi[psiIndex][6] = c * h_zx_r - s * h_zx_i;
      grad_grad_psi[psiIndex][7] = c * h_zy_r - s * h_zy_i;
      grad_grad_psi[psiIndex][8] = c * h_zz_r - s * h_zz_i;
    }
  }
}

template<typename ST>
void SplineC2R<ST>::evaluateVGH(const ParticleSet& P,
                                const int iat,
                                ValueVector& psi,
                                GradVector& dpsi,
                                HessVector& grad_grad_psi)
{
  const PointType& r = P.activeR(iat);
  PointType ru(prim_lattice_.toUnit_floor(r));
  SplineInst->evaluate_vgh(ru, myV, myG, myH);
  assign_vgh(r, psi, dpsi, grad_grad_psi, 0, psi.size());
}

template<typename ST>
void SplineC2R<ST>::assign_vghgh(const PointType& r,
                                 ValueVector& psi,
                                 GradVector& dpsi,
                                 HessVector& grad_grad_psi,
                                 GGGVector& grad_grad_grad_psi,
                                 int first,
                                 int last) const
{
  // protect last
  last = last < 0 ? kPoints.size() : (last > kPoints.size() ? kPoints.size() : last);

  const ST g00 = prim_lattice_.G(0), g01 = prim_lattice_.G(1), g02 = prim_lattice_.G(2), g10 = prim_lattice_.G(3),
           g11 = prim_lattice_.G(4), g12 = prim_lattice_.G(5), g20 = prim_lattice_.G(6), g21 = prim_lattice_.G(7),
           g22 = prim_lattice_.G(8);
  const ST x = r[0], y = r[1], z = r[2];

  const ST* restrict k0 = myKcart_offload->data(0);
  const ST* restrict k1 = myKcart_offload->data(1);
  const ST* restrict k2 = myKcart_offload->data(2);

  const ST* restrict g0  = myG.data(0);
  const ST* restrict g1  = myG.data(1);
  const ST* restrict g2  = myG.data(2);
  const ST* restrict h00 = myH.data(0);
  const ST* restrict h01 = myH.data(1);
  const ST* restrict h02 = myH.data(2);
  const ST* restrict h11 = myH.data(3);
  const ST* restrict h12 = myH.data(4);
  const ST* restrict h22 = myH.data(5);

  const ST* restrict gh000 = mygH.data(0);
  const ST* restrict gh001 = mygH.data(1);
  const ST* restrict gh002 = mygH.data(2);
  const ST* restrict gh011 = mygH.data(3);
  const ST* restrict gh012 = mygH.data(4);
  const ST* restrict gh022 = mygH.data(5);
  const ST* restrict gh111 = mygH.data(6);
  const ST* restrict gh112 = mygH.data(7);
  const ST* restrict gh122 = mygH.data(8);
  const ST* restrict gh222 = mygH.data(9);

  const size_t requested_orb_size = psi.size();
//SIMD doesn't work quite right yet.  Comment out until further debugging.
#pragma omp simd
  for (size_t j = first; j < std::min(nComplexBands, last); j++)
  {
    int jr = j << 1;
    int ji = jr + 1;

    const ST kX    = k0[j];
    const ST kY    = k1[j];
    const ST kZ    = k2[j];
    const ST val_r = myV[jr];
    const ST val_i = myV[ji];

    //phase
    ST s, c;
    omptarget::sincos(-(x * kX + y * kY + z * kZ), &s, &c);

    //dot(prim_lattice_.G,myG[j])
    const ST dX_r = g00 * g0[jr] + g01 * g1[jr] + g02 * g2[jr];
    const ST dY_r = g10 * g0[jr] + g11 * g1[jr] + g12 * g2[jr];
    const ST dZ_r = g20 * g0[jr] + g21 * g1[jr] + g22 * g2[jr];

    const ST dX_i = g00 * g0[ji] + g01 * g1[ji] + g02 * g2[ji];
    const ST dY_i = g10 * g0[ji] + g11 * g1[ji] + g12 * g2[ji];
    const ST dZ_i = g20 * g0[ji] + g21 * g1[ji] + g22 * g2[ji];

    // \f$\nabla \psi_r + {\bf k}\psi_i\f$
    const ST gX_r = dX_r + val_i * kX;
    const ST gY_r = dY_r + val_i * kY;
    const ST gZ_r = dZ_r + val_i * kZ;
    const ST gX_i = dX_i - val_r * kX;
    const ST gY_i = dY_i - val_r * kY;
    const ST gZ_i = dZ_i - val_r * kZ;

    if (jr < requested_orb_size)
    {
      psi[jr]     = c * val_r - s * val_i;
      dpsi[jr][0] = c * gX_r - s * gX_i;
      dpsi[jr][1] = c * gY_r - s * gY_i;
      dpsi[jr][2] = c * gZ_r - s * gZ_i;
    }

    if (ji < requested_orb_size)
    {
      psi[ji]     = c * val_i + s * val_r;
      dpsi[ji][0] = c * gX_i + s * gX_r;
      dpsi[ji][1] = c * gY_i + s * gY_r;
      dpsi[ji][2] = c * gZ_i + s * gZ_r;
    }

    //intermediates for computation of hessian. \partial_i \partial_j phi in cartesian coordinates.
    const ST f_xx_r = v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g00, g01, g02, g00, g01, g02);
    const ST f_xy_r = v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g00, g01, g02, g10, g11, g12);
    const ST f_xz_r = v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g00, g01, g02, g20, g21, g22);
    const ST f_yy_r = v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g10, g11, g12, g10, g11, g12);
    const ST f_yz_r = v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g10, g11, g12, g20, g21, g22);
    const ST f_zz_r = v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g20, g21, g22, g20, g21, g22);

    const ST f_xx_i = v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g00, g01, g02, g00, g01, g02);
    const ST f_xy_i = v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g00, g01, g02, g10, g11, g12);
    const ST f_xz_i = v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g00, g01, g02, g20, g21, g22);
    const ST f_yy_i = v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g10, g11, g12, g10, g11, g12);
    const ST f_yz_i = v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g10, g11, g12, g20, g21, g22);
    const ST f_zz_i = v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g20, g21, g22, g20, g21, g22);

    const ST h_xx_r = f_xx_r + 2 * kX * dX_i - kX * kX * val_r;
    const ST h_xy_r = f_xy_r + (kX * dY_i + kY * dX_i) - kX * kY * val_r;
    const ST h_xz_r = f_xz_r + (kX * dZ_i + kZ * dX_i) - kX * kZ * val_r;
    const ST h_yy_r = f_yy_r + 2 * kY * dY_i - kY * kY * val_r;
    const ST h_yz_r = f_yz_r + (kY * dZ_i + kZ * dY_i) - kY * kZ * val_r;
    const ST h_zz_r = f_zz_r + 2 * kZ * dZ_i - kZ * kZ * val_r;

    const ST h_xx_i = f_xx_i - 2 * kX * dX_r - kX * kX * val_i;
    const ST h_xy_i = f_xy_i - (kX * dY_r + kY * dX_r) - kX * kY * val_i;
    const ST h_xz_i = f_xz_i - (kX * dZ_r + kZ * dX_r) - kX * kZ * val_i;
    const ST h_yy_i = f_yy_i - 2 * kY * dY_r - kY * kY * val_i;
    const ST h_yz_i = f_yz_i - (kZ * dY_r + kY * dZ_r) - kZ * kY * val_i;
    const ST h_zz_i = f_zz_i - 2 * kZ * dZ_r - kZ * kZ * val_i;

    if (jr < requested_orb_size)
    {
      grad_grad_psi[jr][0] = c * h_xx_r - s * h_xx_i;
      grad_grad_psi[jr][1] = c * h_xy_r - s * h_xy_i;
      grad_grad_psi[jr][2] = c * h_xz_r - s * h_xz_i;
      grad_grad_psi[jr][3] = c * h_xy_r - s * h_xy_i;
      grad_grad_psi[jr][4] = c * h_yy_r - s * h_yy_i;
      grad_grad_psi[jr][5] = c * h_yz_r - s * h_yz_i;
      grad_grad_psi[jr][6] = c * h_xz_r - s * h_xz_i;
      grad_grad_psi[jr][7] = c * h_yz_r - s * h_yz_i;
      grad_grad_psi[jr][8] = c * h_zz_r - s * h_zz_i;
    }

    if (ji < requested_orb_size)
    {
      grad_grad_psi[ji][0] = c * h_xx_i + s * h_xx_r;
      grad_grad_psi[ji][1] = c * h_xy_i + s * h_xy_r;
      grad_grad_psi[ji][2] = c * h_xz_i + s * h_xz_r;
      grad_grad_psi[ji][3] = c * h_xy_i + s * h_xy_r;
      grad_grad_psi[ji][4] = c * h_yy_i + s * h_yy_r;
      grad_grad_psi[ji][5] = c * h_yz_i + s * h_yz_r;
      grad_grad_psi[ji][6] = c * h_xz_i + s * h_xz_r;
      grad_grad_psi[ji][7] = c * h_yz_i + s * h_yz_r;
      grad_grad_psi[ji][8] = c * h_zz_i + s * h_zz_r;
    }

    //These are the real and imaginary components of the third SPO derivative.  _xxx denotes
    // third derivative w.r.t. x, _xyz, a derivative with resepect to x,y, and z, and so on.

    const ST f3_xxx_r = t3_contract(gh000[jr], gh001[jr], gh002[jr], gh011[jr], gh012[jr], gh022[jr], gh111[jr],
                                    gh112[jr], gh122[jr], gh222[jr], g00, g01, g02, g00, g01, g02, g00, g01, g02);
    const ST f3_xxy_r = t3_contract(gh000[jr], gh001[jr], gh002[jr], gh011[jr], gh012[jr], gh022[jr], gh111[jr],
                                    gh112[jr], gh122[jr], gh222[jr], g00, g01, g02, g00, g01, g02, g10, g11, g12);
    const ST f3_xxz_r = t3_contract(gh000[jr], gh001[jr], gh002[jr], gh011[jr], gh012[jr], gh022[jr], gh111[jr],
                                    gh112[jr], gh122[jr], gh222[jr], g00, g01, g02, g00, g01, g02, g20, g21, g22);
    const ST f3_xyy_r = t3_contract(gh000[jr], gh001[jr], gh002[jr], gh011[jr], gh012[jr], gh022[jr], gh111[jr],
                                    gh112[jr], gh122[jr], gh222[jr], g00, g01, g02, g10, g11, g12, g10, g11, g12);
    const ST f3_xyz_r = t3_contract(gh000[jr], gh001[jr], gh002[jr], gh011[jr], gh012[jr], gh022[jr], gh111[jr],
                                    gh112[jr], gh122[jr], gh222[jr], g00, g01, g02, g10, g11, g12, g20, g21, g22);
    const ST f3_xzz_r = t3_contract(gh000[jr], gh001[jr], gh002[jr], gh011[jr], gh012[jr], gh022[jr], gh111[jr],
                                    gh112[jr], gh122[jr], gh222[jr], g00, g01, g02, g20, g21, g22, g20, g21, g22);
    const ST f3_yyy_r = t3_contract(gh000[jr], gh001[jr], gh002[jr], gh011[jr], gh012[jr], gh022[jr], gh111[jr],
                                    gh112[jr], gh122[jr], gh222[jr], g10, g11, g12, g10, g11, g12, g10, g11, g12);
    const ST f3_yyz_r = t3_contract(gh000[jr], gh001[jr], gh002[jr], gh011[jr], gh012[jr], gh022[jr], gh111[jr],
                                    gh112[jr], gh122[jr], gh222[jr], g10, g11, g12, g10, g11, g12, g20, g21, g22);
    const ST f3_yzz_r = t3_contract(gh000[jr], gh001[jr], gh002[jr], gh011[jr], gh012[jr], gh022[jr], gh111[jr],
                                    gh112[jr], gh122[jr], gh222[jr], g10, g11, g12, g20, g21, g22, g20, g21, g22);
    const ST f3_zzz_r = t3_contract(gh000[jr], gh001[jr], gh002[jr], gh011[jr], gh012[jr], gh022[jr], gh111[jr],
                                    gh112[jr], gh122[jr], gh222[jr], g20, g21, g22, g20, g21, g22, g20, g21, g22);

    const ST f3_xxx_i = t3_contract(gh000[ji], gh001[ji], gh002[ji], gh011[ji], gh012[ji], gh022[ji], gh111[ji],
                                    gh112[ji], gh122[ji], gh222[ji], g00, g01, g02, g00, g01, g02, g00, g01, g02);
    const ST f3_xxy_i = t3_contract(gh000[ji], gh001[ji], gh002[ji], gh011[ji], gh012[ji], gh022[ji], gh111[ji],
                                    gh112[ji], gh122[ji], gh222[ji], g00, g01, g02, g00, g01, g02, g10, g11, g12);
    const ST f3_xxz_i = t3_contract(gh000[ji], gh001[ji], gh002[ji], gh011[ji], gh012[ji], gh022[ji], gh111[ji],
                                    gh112[ji], gh122[ji], gh222[ji], g00, g01, g02, g00, g01, g02, g20, g21, g22);
    const ST f3_xyy_i = t3_contract(gh000[ji], gh001[ji], gh002[ji], gh011[ji], gh012[ji], gh022[ji], gh111[ji],
                                    gh112[ji], gh122[ji], gh222[ji], g00, g01, g02, g10, g11, g12, g10, g11, g12);
    const ST f3_xyz_i = t3_contract(gh000[ji], gh001[ji], gh002[ji], gh011[ji], gh012[ji], gh022[ji], gh111[ji],
                                    gh112[ji], gh122[ji], gh222[ji], g00, g01, g02, g10, g11, g12, g20, g21, g22);
    const ST f3_xzz_i = t3_contract(gh000[ji], gh001[ji], gh002[ji], gh011[ji], gh012[ji], gh022[ji], gh111[ji],
                                    gh112[ji], gh122[ji], gh222[ji], g00, g01, g02, g20, g21, g22, g20, g21, g22);
    const ST f3_yyy_i = t3_contract(gh000[ji], gh001[ji], gh002[ji], gh011[ji], gh012[ji], gh022[ji], gh111[ji],
                                    gh112[ji], gh122[ji], gh222[ji], g10, g11, g12, g10, g11, g12, g10, g11, g12);
    const ST f3_yyz_i = t3_contract(gh000[ji], gh001[ji], gh002[ji], gh011[ji], gh012[ji], gh022[ji], gh111[ji],
                                    gh112[ji], gh122[ji], gh222[ji], g10, g11, g12, g10, g11, g12, g20, g21, g22);
    const ST f3_yzz_i = t3_contract(gh000[ji], gh001[ji], gh002[ji], gh011[ji], gh012[ji], gh022[ji], gh111[ji],
                                    gh112[ji], gh122[ji], gh222[ji], g10, g11, g12, g20, g21, g22, g20, g21, g22);
    const ST f3_zzz_i = t3_contract(gh000[ji], gh001[ji], gh002[ji], gh011[ji], gh012[ji], gh022[ji], gh111[ji],
                                    gh112[ji], gh122[ji], gh222[ji], g20, g21, g22, g20, g21, g22, g20, g21, g22);

    //Here is where we build up the components of the physical hessian gradient, namely, d^3/dx^3(e^{-ik*r}\phi(r)
    const ST gh_xxx_r = f3_xxx_r + 3 * kX * f_xx_i - 3 * kX * kX * dX_r - kX * kX * kX * val_i;
    const ST gh_xxx_i = f3_xxx_i - 3 * kX * f_xx_r - 3 * kX * kX * dX_i + kX * kX * kX * val_r;
    const ST gh_xxy_r =
        f3_xxy_r + (kY * f_xx_i + 2 * kX * f_xy_i) - (kX * kX * dY_r + 2 * kX * kY * dX_r) - kX * kX * kY * val_i;
    const ST gh_xxy_i =
        f3_xxy_i - (kY * f_xx_r + 2 * kX * f_xy_r) - (kX * kX * dY_i + 2 * kX * kY * dX_i) + kX * kX * kY * val_r;
    const ST gh_xxz_r =
        f3_xxz_r + (kZ * f_xx_i + 2 * kX * f_xz_i) - (kX * kX * dZ_r + 2 * kX * kZ * dX_r) - kX * kX * kZ * val_i;
    const ST gh_xxz_i =
        f3_xxz_i - (kZ * f_xx_r + 2 * kX * f_xz_r) - (kX * kX * dZ_i + 2 * kX * kZ * dX_i) + kX * kX * kZ * val_r;
    const ST gh_xyy_r =
        f3_xyy_r + (2 * kY * f_xy_i + kX * f_yy_i) - (2 * kX * kY * dY_r + kY * kY * dX_r) - kX * kY * kY * val_i;
    const ST gh_xyy_i =
        f3_xyy_i - (2 * kY * f_xy_r + kX * f_yy_r) - (2 * kX * kY * dY_i + kY * kY * dX_i) + kX * kY * kY * val_r;
    const ST gh_xyz_r = f3_xyz_r + (kX * f_yz_i + kY * f_xz_i + kZ * f_xy_i) -
        (kX * kY * dZ_r + kY * kZ * dX_r + kZ * kX * dY_r) - kX * kY * kZ * val_i;
    const ST gh_xyz_i = f3_xyz_i - (kX * f_yz_r + kY * f_xz_r + kZ * f_xy_r) -
        (kX * kY * dZ_i + kY * kZ * dX_i + kZ * kX * dY_i) + kX * kY * kZ * val_r;
    const ST gh_xzz_r =
        f3_xzz_r + (2 * kZ * f_xz_i + kX * f_zz_i) - (2 * kX * kZ * dZ_r + kZ * kZ * dX_r) - kX * kZ * kZ * val_i;
    const ST gh_xzz_i =
        f3_xzz_i - (2 * kZ * f_xz_r + kX * f_zz_r) - (2 * kX * kZ * dZ_i + kZ * kZ * dX_i) + kX * kZ * kZ * val_r;
    const ST gh_yyy_r = f3_yyy_r + 3 * kY * f_yy_i - 3 * kY * kY * dY_r - kY * kY * kY * val_i;
    const ST gh_yyy_i = f3_yyy_i - 3 * kY * f_yy_r - 3 * kY * kY * dY_i + kY * kY * kY * val_r;
    const ST gh_yyz_r =
        f3_yyz_r + (kZ * f_yy_i + 2 * kY * f_yz_i) - (kY * kY * dZ_r + 2 * kY * kZ * dY_r) - kY * kY * kZ * val_i;
    const ST gh_yyz_i =
        f3_yyz_i - (kZ * f_yy_r + 2 * kY * f_yz_r) - (kY * kY * dZ_i + 2 * kY * kZ * dY_i) + kY * kY * kZ * val_r;
    const ST gh_yzz_r =
        f3_yzz_r + (2 * kZ * f_yz_i + kY * f_zz_i) - (2 * kY * kZ * dZ_r + kZ * kZ * dY_r) - kY * kZ * kZ * val_i;
    const ST gh_yzz_i =
        f3_yzz_i - (2 * kZ * f_yz_r + kY * f_zz_r) - (2 * kY * kZ * dZ_i + kZ * kZ * dY_i) + kY * kZ * kZ * val_r;
    const ST gh_zzz_r = f3_zzz_r + 3 * kZ * f_zz_i - 3 * kZ * kZ * dZ_r - kZ * kZ * kZ * val_i;
    const ST gh_zzz_i = f3_zzz_i - 3 * kZ * f_zz_r - 3 * kZ * kZ * dZ_i + kZ * kZ * kZ * val_r;

    if (jr < requested_orb_size)
    {
      grad_grad_grad_psi[jr][0][0] = c * gh_xxx_r - s * gh_xxx_i;
      grad_grad_grad_psi[jr][0][1] = c * gh_xxy_r - s * gh_xxy_i;
      grad_grad_grad_psi[jr][0][2] = c * gh_xxz_r - s * gh_xxz_i;
      grad_grad_grad_psi[jr][0][3] = c * gh_xxy_r - s * gh_xxy_i;
      grad_grad_grad_psi[jr][0][4] = c * gh_xyy_r - s * gh_xyy_i;
      grad_grad_grad_psi[jr][0][5] = c * gh_xyz_r - s * gh_xyz_i;
      grad_grad_grad_psi[jr][0][6] = c * gh_xxz_r - s * gh_xxz_i;
      grad_grad_grad_psi[jr][0][7] = c * gh_xyz_r - s * gh_xyz_i;
      grad_grad_grad_psi[jr][0][8] = c * gh_xzz_r - s * gh_xzz_i;

      grad_grad_grad_psi[jr][1][0] = c * gh_xxy_r - s * gh_xxy_i;
      grad_grad_grad_psi[jr][1][1] = c * gh_xyy_r - s * gh_xyy_i;
      grad_grad_grad_psi[jr][1][2] = c * gh_xyz_r - s * gh_xyz_i;
      grad_grad_grad_psi[jr][1][3] = c * gh_xyy_r - s * gh_xyy_i;
      grad_grad_grad_psi[jr][1][4] = c * gh_yyy_r - s * gh_yyy_i;
      grad_grad_grad_psi[jr][1][5] = c * gh_yyz_r - s * gh_yyz_i;
      grad_grad_grad_psi[jr][1][6] = c * gh_xyz_r - s * gh_xyz_i;
      grad_grad_grad_psi[jr][1][7] = c * gh_yyz_r - s * gh_yyz_i;
      grad_grad_grad_psi[jr][1][8] = c * gh_yzz_r - s * gh_yzz_i;

      grad_grad_grad_psi[jr][2][0] = c * gh_xxz_r - s * gh_xxz_i;
      grad_grad_grad_psi[jr][2][1] = c * gh_xyz_r - s * gh_xyz_i;
      grad_grad_grad_psi[jr][2][2] = c * gh_xzz_r - s * gh_xzz_i;
      grad_grad_grad_psi[jr][2][3] = c * gh_xyz_r - s * gh_xyz_i;
      grad_grad_grad_psi[jr][2][4] = c * gh_yyz_r - s * gh_yyz_i;
      grad_grad_grad_psi[jr][2][5] = c * gh_yzz_r - s * gh_yzz_i;
      grad_grad_grad_psi[jr][2][6] = c * gh_xzz_r - s * gh_xzz_i;
      grad_grad_grad_psi[jr][2][7] = c * gh_yzz_r - s * gh_yzz_i;
      grad_grad_grad_psi[jr][2][8] = c * gh_zzz_r - s * gh_zzz_i;
    }

    if (ji < requested_orb_size)
    {
      grad_grad_grad_psi[ji][0][0] = c * gh_xxx_i + s * gh_xxx_r;
      grad_grad_grad_psi[ji][0][1] = c * gh_xxy_i + s * gh_xxy_r;
      grad_grad_grad_psi[ji][0][2] = c * gh_xxz_i + s * gh_xxz_r;
      grad_grad_grad_psi[ji][0][3] = c * gh_xxy_i + s * gh_xxy_r;
      grad_grad_grad_psi[ji][0][4] = c * gh_xyy_i + s * gh_xyy_r;
      grad_grad_grad_psi[ji][0][5] = c * gh_xyz_i + s * gh_xyz_r;
      grad_grad_grad_psi[ji][0][6] = c * gh_xxz_i + s * gh_xxz_r;
      grad_grad_grad_psi[ji][0][7] = c * gh_xyz_i + s * gh_xyz_r;
      grad_grad_grad_psi[ji][0][8] = c * gh_xzz_i + s * gh_xzz_r;

      grad_grad_grad_psi[ji][1][0] = c * gh_xxy_i + s * gh_xxy_r;
      grad_grad_grad_psi[ji][1][1] = c * gh_xyy_i + s * gh_xyy_r;
      grad_grad_grad_psi[ji][1][2] = c * gh_xyz_i + s * gh_xyz_r;
      grad_grad_grad_psi[ji][1][3] = c * gh_xyy_i + s * gh_xyy_r;
      grad_grad_grad_psi[ji][1][4] = c * gh_yyy_i + s * gh_yyy_r;
      grad_grad_grad_psi[ji][1][5] = c * gh_yyz_i + s * gh_yyz_r;
      grad_grad_grad_psi[ji][1][6] = c * gh_xyz_i + s * gh_xyz_r;
      grad_grad_grad_psi[ji][1][7] = c * gh_yyz_i + s * gh_yyz_r;
      grad_grad_grad_psi[ji][1][8] = c * gh_yzz_i + s * gh_yzz_r;

      grad_grad_grad_psi[ji][2][0] = c * gh_xxz_i + s * gh_xxz_r;
      grad_grad_grad_psi[ji][2][1] = c * gh_xyz_i + s * gh_xyz_r;
      grad_grad_grad_psi[ji][2][2] = c * gh_xzz_i + s * gh_xzz_r;
      grad_grad_grad_psi[ji][2][3] = c * gh_xyz_i + s * gh_xyz_r;
      grad_grad_grad_psi[ji][2][4] = c * gh_yyz_i + s * gh_yyz_r;
      grad_grad_grad_psi[ji][2][5] = c * gh_yzz_i + s * gh_yzz_r;
      grad_grad_grad_psi[ji][2][6] = c * gh_xzz_i + s * gh_xzz_r;
      grad_grad_grad_psi[ji][2][7] = c * gh_yzz_i + s * gh_yzz_r;
      grad_grad_grad_psi[ji][2][8] = c * gh_zzz_i + s * gh_zzz_r;
    }
  }
#pragma omp simd
  for (size_t j = std::max(nComplexBands, first); j < last; j++)
  {
    int jr = j << 1;
    int ji = jr + 1;

    const ST kX    = k0[j];
    const ST kY    = k1[j];
    const ST kZ    = k2[j];
    const ST val_r = myV[jr];
    const ST val_i = myV[ji];

    //phase
    ST s, c;
    omptarget::sincos(-(x * kX + y * kY + z * kZ), &s, &c);

    //dot(prim_lattice_.G,myG[j])
    const ST dX_r = g00 * g0[jr] + g01 * g1[jr] + g02 * g2[jr];
    const ST dY_r = g10 * g0[jr] + g11 * g1[jr] + g12 * g2[jr];
    const ST dZ_r = g20 * g0[jr] + g21 * g1[jr] + g22 * g2[jr];

    const ST dX_i = g00 * g0[ji] + g01 * g1[ji] + g02 * g2[ji];
    const ST dY_i = g10 * g0[ji] + g11 * g1[ji] + g12 * g2[ji];
    const ST dZ_i = g20 * g0[ji] + g21 * g1[ji] + g22 * g2[ji];

    // \f$\nabla \psi_r + {\bf k}\psi_i\f$
    const ST gX_r = dX_r + val_i * kX;
    const ST gY_r = dY_r + val_i * kY;
    const ST gZ_r = dZ_r + val_i * kZ;
    const ST gX_i = dX_i - val_r * kX;
    const ST gY_i = dY_i - val_r * kY;
    const ST gZ_i = dZ_i - val_r * kZ;

    if (const size_t psiIndex = nComplexBands + j; psiIndex < requested_orb_size)
    {
      psi[psiIndex]     = c * val_r - s * val_i;
      dpsi[psiIndex][0] = c * gX_r - s * gX_i;
      dpsi[psiIndex][1] = c * gY_r - s * gY_i;
      dpsi[psiIndex][2] = c * gZ_r - s * gZ_i;

      //intermediates for computation of hessian. \partial_i \partial_j phi in cartesian coordinates.
      const ST f_xx_r = v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g00, g01, g02, g00, g01, g02);
      const ST f_xy_r = v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g00, g01, g02, g10, g11, g12);
      const ST f_xz_r = v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g00, g01, g02, g20, g21, g22);
      const ST f_yy_r = v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g10, g11, g12, g10, g11, g12);
      const ST f_yz_r = v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g10, g11, g12, g20, g21, g22);
      const ST f_zz_r = v_m_v(h00[jr], h01[jr], h02[jr], h11[jr], h12[jr], h22[jr], g20, g21, g22, g20, g21, g22);

      const ST f_xx_i = v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g00, g01, g02, g00, g01, g02);
      const ST f_xy_i = v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g00, g01, g02, g10, g11, g12);
      const ST f_xz_i = v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g00, g01, g02, g20, g21, g22);
      const ST f_yy_i = v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g10, g11, g12, g10, g11, g12);
      const ST f_yz_i = v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g10, g11, g12, g20, g21, g22);
      const ST f_zz_i = v_m_v(h00[ji], h01[ji], h02[ji], h11[ji], h12[ji], h22[ji], g20, g21, g22, g20, g21, g22);

      const ST h_xx_r = f_xx_r + 2 * kX * dX_i - kX * kX * val_r;
      const ST h_xy_r = f_xy_r + (kX * dY_i + kY * dX_i) - kX * kY * val_r;
      const ST h_xz_r = f_xz_r + (kX * dZ_i + kZ * dX_i) - kX * kZ * val_r;
      const ST h_yy_r = f_yy_r + 2 * kY * dY_i - kY * kY * val_r;
      const ST h_yz_r = f_yz_r + (kY * dZ_i + kZ * dY_i) - kY * kZ * val_r;
      const ST h_zz_r = f_zz_r + 2 * kZ * dZ_i - kZ * kZ * val_r;

      const ST h_xx_i = f_xx_i - 2 * kX * dX_r - kX * kX * val_i;
      const ST h_xy_i = f_xy_i - (kX * dY_r + kY * dX_r) - kX * kY * val_i;
      const ST h_xz_i = f_xz_i - (kX * dZ_r + kZ * dX_r) - kX * kZ * val_i;
      const ST h_yy_i = f_yy_i - 2 * kY * dY_r - kY * kY * val_i;
      const ST h_yz_i = f_yz_i - (kZ * dY_r + kY * dZ_r) - kZ * kY * val_i;
      const ST h_zz_i = f_zz_i - 2 * kZ * dZ_r - kZ * kZ * val_i;

      grad_grad_psi[psiIndex][0] = c * h_xx_r - s * h_xx_i;
      grad_grad_psi[psiIndex][1] = c * h_xy_r - s * h_xy_i;
      grad_grad_psi[psiIndex][2] = c * h_xz_r - s * h_xz_i;
      grad_grad_psi[psiIndex][3] = c * h_xy_r - s * h_xy_i;
      grad_grad_psi[psiIndex][4] = c * h_yy_r - s * h_yy_i;
      grad_grad_psi[psiIndex][5] = c * h_yz_r - s * h_yz_i;
      grad_grad_psi[psiIndex][6] = c * h_xz_r - s * h_xz_i;
      grad_grad_psi[psiIndex][7] = c * h_yz_r - s * h_yz_i;
      grad_grad_psi[psiIndex][8] = c * h_zz_r - s * h_zz_i;

      //These are the real and imaginary components of the third SPO derivative.  _xxx denotes
      // third derivative w.r.t. x, _xyz, a derivative with resepect to x,y, and z, and so on.

      const ST f3_xxx_r = t3_contract(gh000[jr], gh001[jr], gh002[jr], gh011[jr], gh012[jr], gh022[jr], gh111[jr],
                                      gh112[jr], gh122[jr], gh222[jr], g00, g01, g02, g00, g01, g02, g00, g01, g02);
      const ST f3_xxy_r = t3_contract(gh000[jr], gh001[jr], gh002[jr], gh011[jr], gh012[jr], gh022[jr], gh111[jr],
                                      gh112[jr], gh122[jr], gh222[jr], g00, g01, g02, g00, g01, g02, g10, g11, g12);
      const ST f3_xxz_r = t3_contract(gh000[jr], gh001[jr], gh002[jr], gh011[jr], gh012[jr], gh022[jr], gh111[jr],
                                      gh112[jr], gh122[jr], gh222[jr], g00, g01, g02, g00, g01, g02, g20, g21, g22);
      const ST f3_xyy_r = t3_contract(gh000[jr], gh001[jr], gh002[jr], gh011[jr], gh012[jr], gh022[jr], gh111[jr],
                                      gh112[jr], gh122[jr], gh222[jr], g00, g01, g02, g10, g11, g12, g10, g11, g12);
      const ST f3_xyz_r = t3_contract(gh000[jr], gh001[jr], gh002[jr], gh011[jr], gh012[jr], gh022[jr], gh111[jr],
                                      gh112[jr], gh122[jr], gh222[jr], g00, g01, g02, g10, g11, g12, g20, g21, g22);
      const ST f3_xzz_r = t3_contract(gh000[jr], gh001[jr], gh002[jr], gh011[jr], gh012[jr], gh022[jr], gh111[jr],
                                      gh112[jr], gh122[jr], gh222[jr], g00, g01, g02, g20, g21, g22, g20, g21, g22);
      const ST f3_yyy_r = t3_contract(gh000[jr], gh001[jr], gh002[jr], gh011[jr], gh012[jr], gh022[jr], gh111[jr],
                                      gh112[jr], gh122[jr], gh222[jr], g10, g11, g12, g10, g11, g12, g10, g11, g12);
      const ST f3_yyz_r = t3_contract(gh000[jr], gh001[jr], gh002[jr], gh011[jr], gh012[jr], gh022[jr], gh111[jr],
                                      gh112[jr], gh122[jr], gh222[jr], g10, g11, g12, g10, g11, g12, g20, g21, g22);
      const ST f3_yzz_r = t3_contract(gh000[jr], gh001[jr], gh002[jr], gh011[jr], gh012[jr], gh022[jr], gh111[jr],
                                      gh112[jr], gh122[jr], gh222[jr], g10, g11, g12, g20, g21, g22, g20, g21, g22);
      const ST f3_zzz_r = t3_contract(gh000[jr], gh001[jr], gh002[jr], gh011[jr], gh012[jr], gh022[jr], gh111[jr],
                                      gh112[jr], gh122[jr], gh222[jr], g20, g21, g22, g20, g21, g22, g20, g21, g22);

      const ST f3_xxx_i = t3_contract(gh000[ji], gh001[ji], gh002[ji], gh011[ji], gh012[ji], gh022[ji], gh111[ji],
                                      gh112[ji], gh122[ji], gh222[ji], g00, g01, g02, g00, g01, g02, g00, g01, g02);
      const ST f3_xxy_i = t3_contract(gh000[ji], gh001[ji], gh002[ji], gh011[ji], gh012[ji], gh022[ji], gh111[ji],
                                      gh112[ji], gh122[ji], gh222[ji], g00, g01, g02, g00, g01, g02, g10, g11, g12);
      const ST f3_xxz_i = t3_contract(gh000[ji], gh001[ji], gh002[ji], gh011[ji], gh012[ji], gh022[ji], gh111[ji],
                                      gh112[ji], gh122[ji], gh222[ji], g00, g01, g02, g00, g01, g02, g20, g21, g22);
      const ST f3_xyy_i = t3_contract(gh000[ji], gh001[ji], gh002[ji], gh011[ji], gh012[ji], gh022[ji], gh111[ji],
                                      gh112[ji], gh122[ji], gh222[ji], g00, g01, g02, g10, g11, g12, g10, g11, g12);
      const ST f3_xyz_i = t3_contract(gh000[ji], gh001[ji], gh002[ji], gh011[ji], gh012[ji], gh022[ji], gh111[ji],
                                      gh112[ji], gh122[ji], gh222[ji], g00, g01, g02, g10, g11, g12, g20, g21, g22);
      const ST f3_xzz_i = t3_contract(gh000[ji], gh001[ji], gh002[ji], gh011[ji], gh012[ji], gh022[ji], gh111[ji],
                                      gh112[ji], gh122[ji], gh222[ji], g00, g01, g02, g20, g21, g22, g20, g21, g22);
      const ST f3_yyy_i = t3_contract(gh000[ji], gh001[ji], gh002[ji], gh011[ji], gh012[ji], gh022[ji], gh111[ji],
                                      gh112[ji], gh122[ji], gh222[ji], g10, g11, g12, g10, g11, g12, g10, g11, g12);
      const ST f3_yyz_i = t3_contract(gh000[ji], gh001[ji], gh002[ji], gh011[ji], gh012[ji], gh022[ji], gh111[ji],
                                      gh112[ji], gh122[ji], gh222[ji], g10, g11, g12, g10, g11, g12, g20, g21, g22);
      const ST f3_yzz_i = t3_contract(gh000[ji], gh001[ji], gh002[ji], gh011[ji], gh012[ji], gh022[ji], gh111[ji],
                                      gh112[ji], gh122[ji], gh222[ji], g10, g11, g12, g20, g21, g22, g20, g21, g22);
      const ST f3_zzz_i = t3_contract(gh000[ji], gh001[ji], gh002[ji], gh011[ji], gh012[ji], gh022[ji], gh111[ji],
                                      gh112[ji], gh122[ji], gh222[ji], g20, g21, g22, g20, g21, g22, g20, g21, g22);

      //Here is where we build up the components of the physical hessian gradient, namely, d^3/dx^3(e^{-ik*r}\phi(r)
      const ST gh_xxx_r = f3_xxx_r + 3 * kX * f_xx_i - 3 * kX * kX * dX_r - kX * kX * kX * val_i;
      const ST gh_xxx_i = f3_xxx_i - 3 * kX * f_xx_r - 3 * kX * kX * dX_i + kX * kX * kX * val_r;
      const ST gh_xxy_r =
          f3_xxy_r + (kY * f_xx_i + 2 * kX * f_xy_i) - (kX * kX * dY_r + 2 * kX * kY * dX_r) - kX * kX * kY * val_i;
      const ST gh_xxy_i =
          f3_xxy_i - (kY * f_xx_r + 2 * kX * f_xy_r) - (kX * kX * dY_i + 2 * kX * kY * dX_i) + kX * kX * kY * val_r;
      const ST gh_xxz_r =
          f3_xxz_r + (kZ * f_xx_i + 2 * kX * f_xz_i) - (kX * kX * dZ_r + 2 * kX * kZ * dX_r) - kX * kX * kZ * val_i;
      const ST gh_xxz_i =
          f3_xxz_i - (kZ * f_xx_r + 2 * kX * f_xz_r) - (kX * kX * dZ_i + 2 * kX * kZ * dX_i) + kX * kX * kZ * val_r;
      const ST gh_xyy_r =
          f3_xyy_r + (2 * kY * f_xy_i + kX * f_yy_i) - (2 * kX * kY * dY_r + kY * kY * dX_r) - kX * kY * kY * val_i;
      const ST gh_xyy_i =
          f3_xyy_i - (2 * kY * f_xy_r + kX * f_yy_r) - (2 * kX * kY * dY_i + kY * kY * dX_i) + kX * kY * kY * val_r;
      const ST gh_xyz_r = f3_xyz_r + (kX * f_yz_i + kY * f_xz_i + kZ * f_xy_i) -
          (kX * kY * dZ_r + kY * kZ * dX_r + kZ * kX * dY_r) - kX * kY * kZ * val_i;
      const ST gh_xyz_i = f3_xyz_i - (kX * f_yz_r + kY * f_xz_r + kZ * f_xy_r) -
          (kX * kY * dZ_i + kY * kZ * dX_i + kZ * kX * dY_i) + kX * kY * kZ * val_r;
      const ST gh_xzz_r =
          f3_xzz_r + (2 * kZ * f_xz_i + kX * f_zz_i) - (2 * kX * kZ * dZ_r + kZ * kZ * dX_r) - kX * kZ * kZ * val_i;
      const ST gh_xzz_i =
          f3_xzz_i - (2 * kZ * f_xz_r + kX * f_zz_r) - (2 * kX * kZ * dZ_i + kZ * kZ * dX_i) + kX * kZ * kZ * val_r;
      const ST gh_yyy_r = f3_yyy_r + 3 * kY * f_yy_i - 3 * kY * kY * dY_r - kY * kY * kY * val_i;
      const ST gh_yyy_i = f3_yyy_i - 3 * kY * f_yy_r - 3 * kY * kY * dY_i + kY * kY * kY * val_r;
      const ST gh_yyz_r =
          f3_yyz_r + (kZ * f_yy_i + 2 * kY * f_yz_i) - (kY * kY * dZ_r + 2 * kY * kZ * dY_r) - kY * kY * kZ * val_i;
      const ST gh_yyz_i =
          f3_yyz_i - (kZ * f_yy_r + 2 * kY * f_yz_r) - (kY * kY * dZ_i + 2 * kY * kZ * dY_i) + kY * kY * kZ * val_r;
      const ST gh_yzz_r =
          f3_yzz_r + (2 * kZ * f_yz_i + kY * f_zz_i) - (2 * kY * kZ * dZ_r + kZ * kZ * dY_r) - kY * kZ * kZ * val_i;
      const ST gh_yzz_i =
          f3_yzz_i - (2 * kZ * f_yz_r + kY * f_zz_r) - (2 * kY * kZ * dZ_i + kZ * kZ * dY_i) + kY * kZ * kZ * val_r;
      const ST gh_zzz_r = f3_zzz_r + 3 * kZ * f_zz_i - 3 * kZ * kZ * dZ_r - kZ * kZ * kZ * val_i;
      const ST gh_zzz_i = f3_zzz_i - 3 * kZ * f_zz_r - 3 * kZ * kZ * dZ_i + kZ * kZ * kZ * val_r;
      //[x][xx] //These are the unique entries
      grad_grad_grad_psi[psiIndex][0][0] = c * gh_xxx_r - s * gh_xxx_i;
      grad_grad_grad_psi[psiIndex][0][1] = c * gh_xxy_r - s * gh_xxy_i;
      grad_grad_grad_psi[psiIndex][0][2] = c * gh_xxz_r - s * gh_xxz_i;
      grad_grad_grad_psi[psiIndex][0][3] = c * gh_xxy_r - s * gh_xxy_i;
      grad_grad_grad_psi[psiIndex][0][4] = c * gh_xyy_r - s * gh_xyy_i;
      grad_grad_grad_psi[psiIndex][0][5] = c * gh_xyz_r - s * gh_xyz_i;
      grad_grad_grad_psi[psiIndex][0][6] = c * gh_xxz_r - s * gh_xxz_i;
      grad_grad_grad_psi[psiIndex][0][7] = c * gh_xyz_r - s * gh_xyz_i;
      grad_grad_grad_psi[psiIndex][0][8] = c * gh_xzz_r - s * gh_xzz_i;

      grad_grad_grad_psi[psiIndex][1][0] = c * gh_xxy_r - s * gh_xxy_i;
      grad_grad_grad_psi[psiIndex][1][1] = c * gh_xyy_r - s * gh_xyy_i;
      grad_grad_grad_psi[psiIndex][1][2] = c * gh_xyz_r - s * gh_xyz_i;
      grad_grad_grad_psi[psiIndex][1][3] = c * gh_xyy_r - s * gh_xyy_i;
      grad_grad_grad_psi[psiIndex][1][4] = c * gh_yyy_r - s * gh_yyy_i;
      grad_grad_grad_psi[psiIndex][1][5] = c * gh_yyz_r - s * gh_yyz_i;
      grad_grad_grad_psi[psiIndex][1][6] = c * gh_xyz_r - s * gh_xyz_i;
      grad_grad_grad_psi[psiIndex][1][7] = c * gh_yyz_r - s * gh_yyz_i;
      grad_grad_grad_psi[psiIndex][1][8] = c * gh_yzz_r - s * gh_yzz_i;

      grad_grad_grad_psi[psiIndex][2][0] = c * gh_xxz_r - s * gh_xxz_i;
      grad_grad_grad_psi[psiIndex][2][1] = c * gh_xyz_r - s * gh_xyz_i;
      grad_grad_grad_psi[psiIndex][2][2] = c * gh_xzz_r - s * gh_xzz_i;
      grad_grad_grad_psi[psiIndex][2][3] = c * gh_xyz_r - s * gh_xyz_i;
      grad_grad_grad_psi[psiIndex][2][4] = c * gh_yyz_r - s * gh_yyz_i;
      grad_grad_grad_psi[psiIndex][2][5] = c * gh_yzz_r - s * gh_yzz_i;
      grad_grad_grad_psi[psiIndex][2][6] = c * gh_xzz_r - s * gh_xzz_i;
      grad_grad_grad_psi[psiIndex][2][7] = c * gh_yzz_r - s * gh_yzz_i;
      grad_grad_grad_psi[psiIndex][2][8] = c * gh_zzz_r - s * gh_zzz_i;
    }
  }
}

template<typename ST>
void SplineC2R<ST>::evaluateVGHGH(const ParticleSet& P,
                                  const int iat,
                                  ValueVector& psi,
                                  GradVector& dpsi,
                                  HessVector& grad_grad_psi,
                                  GGGVector& grad_grad_grad_psi)
{
  const PointType& r = P.activeR(iat);
  PointType ru(prim_lattice_.toUnit_floor(r));
  SplineInst->evaluate_vghgh(ru, myV, myG, myH, mygH);
  assign_vghgh(r, psi, dpsi, grad_grad_psi, grad_grad_grad_psi, 0, psi.size());
}

template<typename ST>
template<typename VT>
void SplineC2R<ST>::evaluate_notranspose_impl(const ParticleSet& P,
                                              int first,
                                              int last,
                                              ValueMatrixT<VT>& logdet,
                                              GradMatrixT<VT>& dlogdet,
                                              ValueMatrixT<VT>& d2logdet)
{
  if (!offload_mapper_)
  {
    BsplineSet::evaluate_notranspose(P, first, last, logdet, dlogdet, d2logdet);
    return;
  }

  // chunk the [first, last) loop into blocks to save temporary memory usage
  const int block_size = 16;

  // reference vectors refer to the rows of matrices
  std::vector<ValueVectorT<VT>> multi_psi_v;
  std::vector<GradVectorT<VT>> multi_dpsi_v;
  std::vector<ValueVectorT<VT>> multi_d2psi_v;
  RefVector<ValueVectorT<VT>> psi_v_list;
  RefVector<GradVectorT<VT>> dpsi_v_list;
  RefVector<ValueVectorT<VT>> d2psi_v_list;

  multi_psi_v.reserve(block_size);
  multi_dpsi_v.reserve(block_size);
  multi_d2psi_v.reserve(block_size);
  psi_v_list.reserve(block_size);
  dpsi_v_list.reserve(block_size);
  d2psi_v_list.reserve(block_size);

  for (int iat = first, i = 0; iat < last; iat += block_size, i += block_size)
  {
    const int actual_block_size = std::min(last - iat, block_size);
    multi_pos_copy.resize(actual_block_size * 6);
    multi_psi_v.clear();
    multi_dpsi_v.clear();
    multi_d2psi_v.clear();
    psi_v_list.clear();
    dpsi_v_list.clear();
    d2psi_v_list.clear();

    for (int ipos = 0; ipos < actual_block_size; ++ipos)
    {
      // pack particle positions
      const PointType& r = P.activeR(iat + ipos);
      PointType ru(prim_lattice_.toUnit_floor(r));
      multi_pos_copy[ipos * 6]     = r[0];
      multi_pos_copy[ipos * 6 + 1] = r[1];
      multi_pos_copy[ipos * 6 + 2] = r[2];
      multi_pos_copy[ipos * 6 + 3] = ru[0];
      multi_pos_copy[ipos * 6 + 4] = ru[1];
      multi_pos_copy[ipos * 6 + 5] = ru[2];

      multi_psi_v.emplace_back(logdet[i + ipos], OrbitalSetSize);
      multi_dpsi_v.emplace_back(dlogdet[i + ipos], OrbitalSetSize);
      multi_d2psi_v.emplace_back(d2logdet[i + ipos], OrbitalSetSize);

      psi_v_list.push_back(multi_psi_v[ipos]);
      dpsi_v_list.push_back(multi_dpsi_v[ipos]);
      d2psi_v_list.push_back(multi_d2psi_v[ipos]);
    }

    evaluateVGLMultiPos<VT>(multi_pos_copy, offload_scratch, results_scratch, psi_v_list, dpsi_v_list, d2psi_v_list);
  }
}

template<typename ST>
void SplineC2R<ST>::evaluate_notranspose(const ParticleSet& P,
                                         int first,
                                         int last,
                                         ValueMatrixT<SPValue>& logdet,
                                         GradMatrixT<SPValue>& dlogdet,
                                         ValueMatrixT<SPValue>& d2logdet)
{
  evaluate_notranspose_impl<SPValue>(P, first, last, logdet, dlogdet, d2logdet);
}

template<typename ST>
void SplineC2R<ST>::evaluate_notranspose(const ParticleSet& P,
                                         int first,
                                         int last,
                                         ValueMatrixT<DPValue>& logdet,
                                         GradMatrixT<DPValue>& dlogdet,
                                         ValueMatrixT<DPValue>& d2logdet)
{
  evaluate_notranspose_impl<DPValue>(P, first, last, logdet, dlogdet, d2logdet);
}

template class SplineC2R<float>;
template class SplineC2R<double>;

template void SplineC2R<float>::assign_v<float>(const PointType&, const vContainer_type&, ValueVectorT<float>&, int, int) const;
template void SplineC2R<float>::assign_v<double>(const PointType&, const vContainer_type&, ValueVectorT<double>&, int, int) const;
template void SplineC2R<double>::assign_v<float>(const PointType&, const vContainer_type&, ValueVectorT<float>&, int, int) const;
template void SplineC2R<double>::assign_v<double>(const PointType&, const vContainer_type&, ValueVectorT<double>&, int, int) const;

template void SplineC2R<float>::assign_vgl_from_l<float>(const PointType&, ValueVectorT<float>&, GradVectorT<float>&, ValueVectorT<float>&);
template void SplineC2R<float>::assign_vgl_from_l<double>(const PointType&, ValueVectorT<double>&, GradVectorT<double>&, ValueVectorT<double>&);
template void SplineC2R<double>::assign_vgl_from_l<float>(const PointType&, ValueVectorT<float>&, GradVectorT<float>&, ValueVectorT<float>&);
template void SplineC2R<double>::assign_vgl_from_l<double>(const PointType&, ValueVectorT<double>&, GradVectorT<double>&, ValueVectorT<double>&);

} // namespace qmcplusplus

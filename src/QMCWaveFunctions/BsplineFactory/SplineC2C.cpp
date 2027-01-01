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


#include "SplineC2C.h"
#include "QMCWaveFunctions/BsplineFactory/contraction_helper.hpp"
#include "Platforms/OMPTarget/ompReductionComplex.hpp"
#include "ApplyPhaseC2C.hpp"
#include "CPU/BLAS.hpp"
#include "CPU/SIMD/inner_product.hpp"

namespace qmcplusplus
{
template<typename ST>
SplineC2C<ST>::SplineC2C(const std::string& my_name,
                         size_t size,
                         const Lattice& prim_lattice,
                         std::unique_ptr<MultiBsplineBase<ST>>&& multi_spline,
                         std::unique_ptr<MultiBsplineOffloadMapperBase<ST>> mapper)
    : BsplineSet(my_name, size, prim_lattice),
      offload_timer_(createGlobalTimer("SplineC2C::offload", timer_level_fine)),
      GGt_offload(std::make_shared<OffloadVector<ST>>(9)),
      prim_lattice_G_offload(std::make_shared<OffloadVector<ST>>(9)),
      SplineInst(std::move(multi_spline)),
      offload_mapper_(std::move(mapper))
{
  auto GGt(dot(transpose(prim_lattice.G), prim_lattice.G));
  for (std::uint32_t i = 0; i < 9; i++)
  {
    (*GGt_offload)[i]            = GGt[i];
    (*prim_lattice_G_offload)[i] = prim_lattice_.G[i];
  }
  prim_lattice_G_offload->updateTo();
  GGt_offload->updateTo();
}

template<typename ST>
SplineC2C<ST>::SplineC2C(const SplineC2C& in) = default;

template<typename ST>
void SplineC2C<ST>::acquireResource(ResourceCollection& collection, const RefVectorWithLeader<SPOSet>& spo_list) const
{
  assert(this == &spo_list.getLeader());
  auto& phi_leader          = spo_list.getCastedLeader<SplineC2C<ST>>();
  phi_leader.mw_mem_handle_ = collection.lendResource<SplineOMPTargetMultiWalkerMem<ST, ComplexT>>();
}

template<typename ST>
void SplineC2C<ST>::releaseResource(ResourceCollection& collection, const RefVectorWithLeader<SPOSet>& spo_list) const
{
  assert(this == &spo_list.getLeader());
  auto& phi_leader = spo_list.getCastedLeader<SplineC2C<ST>>();
  collection.takebackResource(phi_leader.mw_mem_handle_);
}

template<typename ST>
void SplineC2C<ST>::resizeStorage(size_t n)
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
void SplineC2C<ST>::finalizeConstruction()
{
  // transfer static data to GPU
  mKK_offload->updateTo();
  myKcart_offload->updateTo();
  if (offload_mapper_)
    offload_mapper_->updateToDevice();
}

template<typename ST>
void SplineC2C<ST>::resize_kpoints()
{
  const size_t nk = kPoints.size();
  mKK_offload     = std::make_shared<OffloadVector<ST>>(nk);
  myKcart_offload = std::make_shared<OffloadPosVector<ST>>(nk);
  for (size_t i = 0; i < nk; ++i)
  {
    (*mKK_offload)[i]     = -dot(kPoints[i], kPoints[i]);
    (*myKcart_offload)(i) = kPoints[i];
  }
}

template<typename ST>
void SplineC2C<ST>::storeParamsBeforeRotation()
{
  const auto spline_ptr     = SplineInst->getSplinePtr();
  const auto coefs_tot_size = spline_ptr->coefs_size;
  coef_copy_                = std::make_shared<std::vector<ST>>(coefs_tot_size);
  std::copy_n(spline_ptr->coefs, coefs_tot_size, coef_copy_->begin());
}

/*
  ~~ Notes for rotation ~~
  spl_coefs      = Raw pointer to spline coefficients
  basis_set_size = Number of spline coefs per orbital
  OrbitalSetSize = Number of orbitals (excluding padding)

  spl_coefs has a complicated layout depending on dimensionality of splines.
  Luckily, for our purposes, we can think of spl_coefs as pointing to a
  matrix of size BasisSetSize x (OrbitalSetSize + padding), with the spline
  index adjacent in memory. The orbital index is SIMD aligned and therefore
  may include padding.

  As a result, due to SIMD alignment, Nsplines may be larger than the
  actual number of splined orbitals. This means that in practice rot_mat
  may be smaller than the number of 'columns' in the coefs array!

      SplineR2R spl_coef layout:
             ^         | sp1 | ... | spN | pad |
             |         |=====|=====|=====|=====|
             |         | c11 | ... | c1N | 0   |
      basis_set_size   | c21 | ... | c2N | 0   |
             |         | ... | ... | ... | 0   |
             |         | cM1 | ... | cMN | 0   |
             v         |=====|=====|=====|=====|
                       <------ Nsplines ------>

      SplineC2C spl_coef layout:
             ^         | sp1_r | sp1_i |  ...  | spN_r | spN_i |  pad  |
             |         |=======|=======|=======|=======|=======|=======|
             |         | c11_r | c11_i |  ...  | c1N_r | c1N_i |   0   |
      basis_set_size   | c21_r | c21_i |  ...  | c2N_r | c2N_i |   0   |
             |         |  ...  |  ...  |  ...  |  ...  |  ...  |  ...  |
             |         | cM1_r | cM1_i |  ...  | cMN_r | cMN_i |   0   |
             v         |=======|=======|=======|=======|=======|=======|
                       <------------------ Nsplines ------------------>

  NB: For splines (typically) BasisSetSize >> OrbitalSetSize, so the spl_coefs
  "matrix" is very tall and skinny.
*/
template<typename ST>
void SplineC2C<ST>::applyRotation(const ValueMatrix& rot_mat, bool use_stored_copy)
{
  const auto spline_ptr = SplineInst->getSplinePtr();
  assert(spline_ptr != nullptr);
  const auto spl_coefs      = spline_ptr->coefs;
  const auto Nsplines       = spline_ptr->num_splines; // May include padding
  const auto coefs_tot_size = spline_ptr->coefs_size;
  const auto basis_set_size = coefs_tot_size / Nsplines;
  assert(OrbitalSetSize == rot_mat.rows());
  assert(OrbitalSetSize == rot_mat.cols());

  if (!use_stored_copy)
  {
    assert(coef_copy_ != nullptr);
    std::copy_n(spl_coefs, coefs_tot_size, coef_copy_->begin());
  }

  if constexpr (std::is_same_v<ST, RealType>)
  {
    //if ST is double, go ahead and use blas to make things faster
    //Note that Nsplines needs to be divided by 2 since spl_coefs and coef_copy_ are stored as reals.
    //Also casting them as ValueType so they are complex to do the correct gemm
    BLAS::gemm('N', 'N', OrbitalSetSize, basis_set_size, OrbitalSetSize, ValueType(1.0, 0.0), rot_mat.data(),
               OrbitalSetSize, (ValueType*)coef_copy_->data(), Nsplines / 2, ValueType(0.0, 0.0), (ValueType*)spl_coefs,
               Nsplines / 2);
  }
  else
  {
    // if ST is float, RealType is double and ValueType is std::complex<double> for C2C
    // Just use naive matrix multiplication in order to avoid losing precision on rotation matrix
    for (IndexType i = 0; i < basis_set_size; i++)
      for (IndexType j = 0; j < OrbitalSetSize; j++)
      {
        // cur_elem points to the real componend of the coefficient.
        // Imag component is adjacent in memory.
        const auto cur_elem = Nsplines * i + 2 * j;
        ST newval_r{0.};
        ST newval_i{0.};
        for (IndexType k = 0; k < OrbitalSetSize; k++)
        {
          const auto index = Nsplines * i + 2 * k;
          ST zr            = (*coef_copy_)[index];
          ST zi            = (*coef_copy_)[index + 1];
          ST wr            = rot_mat[k][j].real();
          ST wi            = rot_mat[k][j].imag();
          newval_r += zr * wr - zi * wi;
          newval_i += zr * wi + zi * wr;
        }
        spl_coefs[cur_elem]     = newval_r;
        spl_coefs[cur_elem + 1] = newval_i;
      }
  }
  // update coefficients on GPU from host

  if (offload_mapper_)
    offload_mapper_->updateToDevice();
}

template<typename ST>
template<typename VT>
inline void SplineC2C<ST>::assign_v(const PointType& r,
                                    const vContainer_type& myV,
                                    ValueVectorT<VT>& psi,
                                    int first,
                                    int last) const
{
  // protect last
  const size_t last_cplx = std::min(kPoints.size(), psi.size());
  last                   = last > last_cplx ? last_cplx : last;

  const ST x = r[0], y = r[1], z = r[2];
  const ST* restrict kx = myKcart_offload->data(0);
  const ST* restrict ky = myKcart_offload->data(1);
  const ST* restrict kz = myKcart_offload->data(2);
#pragma omp simd
  for (size_t j = first; j < last; ++j)
  {
    ST s, c;
    const ST val_r = myV[2 * j];
    const ST val_i = myV[2 * j + 1];
    omptarget::sincos(-(x * kx[j] + y * ky[j] + z * kz[j]), &s, &c);
    psi[j] = VT(val_r * c - val_i * s, val_i * c + val_r * s);
  }
}

template<typename ST>
template<typename VT>
void SplineC2C<ST>::evaluateValueImpl(const ParticleSet& P, const int iat, ValueVectorT<VT>& psi)
{
  const PointType& r = P.activeR(iat);
  PointType ru(prim_lattice_.toUnit_floor(r));

  SplineInst->evaluate_v(ru, myV);
  assign_v<VT>(r, myV, psi, 0, psi.size());
}

template<typename ST>
void SplineC2C<ST>::evaluateValue(const ParticleSet& P, const int iat, ValueVectorT<SPValue>& psi)
{
  evaluateValueImpl<SPValue>(P, iat, psi);
}

template<typename ST>
void SplineC2C<ST>::evaluateValue(const ParticleSet& P, const int iat, ValueVectorT<DPValue>& psi)
{
  evaluateValueImpl<DPValue>(P, iat, psi);
}

template<typename ST>
template<typename VT>
void SplineC2C<ST>::evaluateDetRatiosImpl(const VirtualParticleSet& VP,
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
  psiinv_pos_copy.resize(psiinv.size() + nVP * 3);

  // stage psiinv to psiinv_pos_copy
  for (size_t i = 0; i < psiinv.size(); ++i)
    psiinv_pos_copy[i] = static_cast<ComplexT>(psiinv[i]);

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
  const auto sposet_padded_size = getAlignedSize<ValueType>(OrbitalSetSize);
  offload_scratch.resize(spline_padded_size * nVP);
  results_scratch.resize(sposet_padded_size * nVP);

  // Ye: need to extract sizes and pointers before entering target region
  auto* offload_scratch_ptr      = offload_scratch.data();
  auto* results_scratch_ptr      = results_scratch.data();
  const auto myKcart_padded_size = myKcart_offload->capacity();
  auto* myKcart_ptr              = myKcart_offload->data();
  auto* psiinv_ptr               = psiinv_pos_copy.data();
  auto* ratios_private_ptr       = ratios_private.data();
  const auto orb_size            = psiinv.size();

  {
    ScopedTimer offload(offload_timer_);
    psiinv_pos_copy.updateTo();

    {
      auto* pos_scratch = reinterpret_cast<ST*>(psiinv_ptr + orb_size);
      // pos_scratch offset 3 skips r[3] and points to ru[3]
      offload_mapper_->mw_evaluate_v(nVP, pos_scratch + 3, 6, offload_scratch_ptr, spline_padded_size);
    }

    PRAGMA_OFFLOAD("omp target teams distribute collapse(2) num_teams(NumTeams*nVP) \
                map(always, from: ratios_private_ptr[0:NumTeams*nVP])")
    for (int iat = 0; iat < nVP; iat++)
      for (int team_id = 0; team_id < NumTeams; team_id++)
      {
        const size_t first = ChunkSizePerTeam * team_id;
        const size_t last  = omptarget::min(first + ChunkSizePerTeam, spline_padded_size);

        auto* restrict offload_scratch_iat_ptr = offload_scratch_ptr + spline_padded_size * iat;
        auto* restrict psi_iat_ptr             = results_scratch_ptr + sposet_padded_size * iat;
        auto* restrict pos_scratch             = reinterpret_cast<ST*>(psiinv_ptr + orb_size);

        const size_t first_cplx = first / 2;
        const size_t last_cplx  = omptarget::min(last / 2, orb_size);
        PRAGMA_OFFLOAD("omp parallel for")
        for (int index = first_cplx; index < last_cplx; index++)
          C2C::assign_v(pos_scratch[iat * 6], pos_scratch[iat * 6 + 1], pos_scratch[iat * 6 + 2], psi_iat_ptr,
                        offload_scratch_iat_ptr, myKcart_ptr, myKcart_padded_size, index);

        ComplexT sum(0);
        PRAGMA_OFFLOAD("omp parallel for simd reduction(+:sum)")
        for (int i = first_cplx; i < last_cplx; i++)
          sum += psi_iat_ptr[i] * psiinv_ptr[i];
        ratios_private_ptr[iat * NumTeams + team_id] = sum;
      }
  }

  // do the reduction manually
  for (int iat = 0; iat < nVP; ++iat)
  {
    ComplexT sum(0);
    for (int tid = 0; tid < NumTeams; tid++)
      sum += ratios_private[iat][tid];
    ratios[iat] = static_cast<ValueType>(sum);
  }
}

template<typename ST>
void SplineC2C<ST>::evaluateDetRatios(const VirtualParticleSet& VP,
                                      ValueVectorT<SPValue>& psi,
                                      const ValueVectorT<SPValue>& psiinv,
                                      std::vector<ValueType>& ratios)
{
  evaluateDetRatiosImpl<SPValue>(VP, psi, psiinv, ratios);
}

template<typename ST>
void SplineC2C<ST>::evaluateDetRatios(const VirtualParticleSet& VP,
                                      ValueVectorT<DPValue>& psi,
                                      const ValueVectorT<DPValue>& psiinv,
                                      std::vector<ValueType>& ratios)
{
  evaluateDetRatiosImpl<DPValue>(VP, psi, psiinv, ratios);
}

template<typename ST>
template<typename VT>
void SplineC2C<ST>::mw_evaluateDetRatiosImpl(const RefVectorWithLeader<SPOSet>& spo_list,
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
  auto& phi_leader            = spo_list.getCastedLeader<SplineC2C<ST>>();
  auto& mw_mem                = phi_leader.mw_mem_handle_.getResource();
  auto& det_ratios_buffer_H2D = mw_mem.det_ratios_buffer_H2D;
  auto& mw_ratios_private     = mw_mem.mw_ratios_private;
  auto& mw_offload_scratch    = mw_mem.mw_offload_scratch;
  auto& mw_results_scratch    = mw_mem.mw_results_scratch;
  const size_t nw             = spo_list.size();
  const size_t orb_size       = psi_list.size() ? psi_list[0].get().size() : phi_leader.size();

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
  const auto sposet_padded_size = getAlignedSize<ValueType>(OrbitalSetSize);
  mw_offload_scratch.resize(spline_padded_size * mw_nVP);
  mw_results_scratch.resize(sposet_padded_size * mw_nVP);

  // Ye: need to extract sizes and pointers before entering target region
  auto* offload_scratch_ptr      = mw_offload_scratch.data();
  auto* results_scratch_ptr      = mw_results_scratch.data();
  const auto myKcart_padded_size = myKcart_offload->capacity();
  auto* myKcart_ptr              = myKcart_offload->data();
  auto* buffer_H2D_ptr           = det_ratios_buffer_H2D.data();
  auto* ratios_private_ptr       = mw_ratios_private.data();

  {
    ScopedTimer offload(offload_timer_);
    det_ratios_buffer_H2D.updateTo();

    {
      auto* pos_scratch = reinterpret_cast<ST*>(buffer_H2D_ptr + nw * sizeof(VT*));
      // pos_scratch offset 3 skips r[3] and points to ru[3]
      offload_mapper_->mw_evaluate_v(mw_nVP, pos_scratch + 3, 6, offload_scratch_ptr, spline_padded_size);
    }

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

        const size_t first_cplx = first / 2;
        const size_t last_cplx  = omptarget::min(last / 2, orb_size);
        PRAGMA_OFFLOAD("omp parallel for")
        for (int index = first_cplx; index < last_cplx; index++)
          C2C::assign_v(pos_scratch[iat * 6], pos_scratch[iat * 6 + 1], pos_scratch[iat * 6 + 2], psi_iat_ptr,
                        offload_scratch_iat_ptr, myKcart_ptr, myKcart_padded_size, index);

        ComplexT sum(0);
        PRAGMA_OFFLOAD("omp parallel for simd reduction(+:sum)")
        for (int i = first_cplx; i < last_cplx; i++)
          sum += psi_iat_ptr[i] * ComplexT(static_cast<ST>(psiinv_ptr[i].real()), static_cast<ST>(psiinv_ptr[i].imag()));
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
      ComplexT sum(0);
      for (int tid = 0; tid < NumTeams; ++tid)
        sum += mw_ratios_private[iVP][tid];
      ratios[iat] = static_cast<ValueType>(sum);
    }
  }
}

template<typename ST>
void SplineC2C<ST>::mw_evaluateDetRatios(const RefVectorWithLeader<SPOSet>& spo_list,
                                         const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
                                         const RefVector<ValueVectorT<SPValue>>& psi_list,
                                         const std::vector<const SPValue*>& invRow_ptr_list,
                                         std::vector<std::vector<ValueType>>& ratios_list) const
{
  mw_evaluateDetRatiosImpl<SPValue>(spo_list, vp_list, psi_list, invRow_ptr_list, ratios_list);
}

template<typename ST>
void SplineC2C<ST>::mw_evaluateDetRatios(const RefVectorWithLeader<SPOSet>& spo_list,
                                         const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
                                         const RefVector<ValueVectorT<DPValue>>& psi_list,
                                         const std::vector<const DPValue*>& invRow_ptr_list,
                                         std::vector<std::vector<ValueType>>& ratios_list) const
{
  mw_evaluateDetRatiosImpl<DPValue>(spo_list, vp_list, psi_list, invRow_ptr_list, ratios_list);
}

template<typename ST>
template<typename VT>
inline void SplineC2C<ST>::assign_vgl(const PointType& r,
                                      ValueVectorT<VT>& psi,
                                      GradVectorT<VT>& dpsi,
                                      ValueVectorT<VT>& d2psi,
                                      int first,
                                      int last) const
{
  // protect last
  const int last_cplx = std::min(kPoints.size(), psi.size());
  last                = last > last_cplx ? last_cplx : last;

  constexpr ST zero(0);
  constexpr ST two(2);
  const ST g00 = prim_lattice_.G(0), g01 = prim_lattice_.G(1), g02 = prim_lattice_.G(2), g10 = prim_lattice_.G(3),
           g11 = prim_lattice_.G(4), g12 = prim_lattice_.G(5), g20 = prim_lattice_.G(6), g21 = prim_lattice_.G(7),
           g22 = prim_lattice_.G(8);
  const ST x = r[0], y = r[1], z = r[2];
  const auto& GGt(*GGt_offload);
  const ST symGG[6] = {GGt[0], GGt[1] + GGt[3], GGt[2] + GGt[6], GGt[4], GGt[5] + GGt[7], GGt[8]};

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

  const auto& mKK(*mKK_offload);
#pragma omp simd
  for (size_t j = first; j < last; ++j)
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
    psi[j]           = VT(c * val_r - s * val_i, c * val_i + s * val_r);
    dpsi[j][0]       = VT(c * gX_r - s * gX_i, c * gX_i + s * gX_r);
    dpsi[j][1]       = VT(c * gY_r - s * gY_i, c * gY_i + s * gY_r);
    dpsi[j][2]       = VT(c * gZ_r - s * gZ_i, c * gZ_i + s * gZ_r);
    d2psi[j]         = VT(c * lap_r - s * lap_i, c * lap_i + s * lap_r);
  }
}

template<typename ST>
template<typename VT>
inline void SplineC2C<ST>::assign_vgl_from_l(const PointType& r,
                                             ValueVectorT<VT>& psi,
                                             GradVectorT<VT>& dpsi,
                                             ValueVectorT<VT>& d2psi)
{
  constexpr ST two(2);
  const ST x = r[0], y = r[1], z = r[2];

  const ST* restrict k0 = myKcart_offload->data(0);
  const ST* restrict k1 = myKcart_offload->data(1);
  const ST* restrict k2 = myKcart_offload->data(2);

  const ST* restrict g0 = myG.data(0);
  const ST* restrict g1 = myG.data(1);
  const ST* restrict g2 = myG.data(2);

  const auto& mKK(*mKK_offload);
  const size_t last_cplx = OrbitalSetSize > psi.size() ? psi.size() : OrbitalSetSize;
#pragma omp simd
  for (size_t j = 0; j < last_cplx; ++j)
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

    const ST lap_r = myL[jr] + mKK[j] * val_r + two * (kX * dX_i + kY * dY_i + kZ * dZ_i);
    const ST lap_i = myL[ji] + mKK[j] * val_i - two * (kX * dX_r + kY * dY_r + kZ * dZ_r);

    psi[j]     = VT(c * val_r - s * val_i, c * val_i + s * val_r);
    dpsi[j][0] = VT(c * gX_r - s * gX_i, c * gX_i + s * gX_r);
    dpsi[j][1] = VT(c * gY_r - s * gY_i, c * gY_i + s * gY_r);
    dpsi[j][2] = VT(c * gZ_r - s * gZ_i, c * gZ_i + s * gZ_r);
    d2psi[j]   = VT(c * lap_r - s * lap_i, c * lap_i + s * lap_r);
  }
}

template<typename ST>
template<typename VT>
void SplineC2C<ST>::evaluateVGLImpl(const ParticleSet& P,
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
  const auto sposet_padded_size = getAlignedSize<ValueType>(OrbitalSetSize);
  offload_scratch.resize(spline_padded_size * SoAFields3D::NUM_FIELDS);
  // for V(1)G(3)L(1) final result
  results_scratch.resize(sposet_padded_size * 5);

  // Ye: need to extract sizes and pointers before entering target region
  auto* offload_scratch_ptr = offload_scratch.data();
  auto* results_scratch_ptr = results_scratch.data();
  const auto x = r[0], y = r[1], z = r[2];
  const auto rux = ru[0], ruy = ru[1], ruz = ru[2];
  const auto myKcart_padded_size = myKcart_offload->capacity();
  auto* mKK_ptr                  = mKK_offload->data();
  auto* GGt_ptr                  = GGt_offload->data();
  auto* prim_lattice_G_ptr       = prim_lattice_G_offload->data();
  auto* myKcart_ptr              = myKcart_offload->data();
  const auto orb_size            = psi.size();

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
      const size_t last_cplx  = omptarget::min(last / 2, orb_size);
      PRAGMA_OFFLOAD("omp parallel for")
      for (int index = first_cplx; index < last_cplx; index++)
        C2C::assign_vgl(x, y, z, results_scratch_ptr, sposet_padded_size, mKK_ptr, offload_scratch_ptr,
                        spline_padded_size, G, myKcart_ptr, myKcart_padded_size, index);
    }
  }

  for (size_t i = 0; i < orb_size; i++)
  {
    psi[i]     = static_cast<VT>(results_scratch[i]);
    dpsi[i][0] = static_cast<VT>(results_scratch[i + sposet_padded_size]);
    dpsi[i][1] = static_cast<VT>(results_scratch[i + sposet_padded_size * 2]);
    dpsi[i][2] = static_cast<VT>(results_scratch[i + sposet_padded_size * 3]);
    d2psi[i]   = static_cast<VT>(results_scratch[i + sposet_padded_size * 4]);
  }
}

template<typename ST>
void SplineC2C<ST>::evaluateVGL(const ParticleSet& P,
                                const int iat,
                                ValueVectorT<SPValue>& psi,
                                GradVectorT<SPValue>& dpsi,
                                ValueVectorT<SPValue>& d2psi)
{
  evaluateVGLImpl<SPValue>(P, iat, psi, dpsi, d2psi);
}

template<typename ST>
void SplineC2C<ST>::evaluateVGL(const ParticleSet& P,
                                const int iat,
                                ValueVectorT<DPValue>& psi,
                                GradVectorT<DPValue>& dpsi,
                                ValueVectorT<DPValue>& d2psi)
{
  evaluateVGLImpl<DPValue>(P, iat, psi, dpsi, d2psi);
}

template<typename ST>
template<typename VT>
void SplineC2C<ST>::evaluateVGLMultiPos(const Vector<ST, OffloadPinnedAllocator<ST>>& multi_pos,
                                        Vector<ST, OffloadPinnedAllocator<ST>>& offload_scratch,
                                        Vector<ComplexT, OffloadPinnedAllocator<ComplexT>>& results_scratch,
                                        const RefVector<ValueVectorT<VT>>& psi_v_list,
                                        const RefVector<GradVectorT<VT>>& dpsi_v_list,
                                        const RefVector<ValueVectorT<VT>>& d2psi_v_list) const
{
  const size_t num_pos          = psi_v_list.size();
  const size_t ChunkSizePerTeam = 512;
  const int NumTeams            = (myV.size() + ChunkSizePerTeam - 1) / ChunkSizePerTeam;
  const auto spline_padded_size = myV.size();
  const auto sposet_padded_size = getAlignedSize<ValueType>(OrbitalSetSize);
  offload_scratch.resize(spline_padded_size * num_pos * SoAFields3D::NUM_FIELDS);
  const auto orb_size = psi_v_list[0].get().size();
  // for V(1)G(3)L(1) final result
  results_scratch.resize(sposet_padded_size * num_pos * 5);

  // Ye: need to extract sizes and pointers before entering target region
  auto* pos_copy_ptr             = const_cast<ST*>(multi_pos.data());
  auto* offload_scratch_ptr      = offload_scratch.data();
  auto* results_scratch_ptr      = results_scratch.data();
  const auto myKcart_padded_size = myKcart_offload->capacity();
  auto* mKK_ptr                  = mKK_offload->data();
  auto* GGt_ptr                  = GGt_offload->data();
  auto* prim_lattice_G_ptr       = prim_lattice_G_offload->data();
  auto* myKcart_ptr              = myKcart_offload->data();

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
        const size_t last_cplx  = omptarget::min(last / 2, orb_size);
        PRAGMA_OFFLOAD("omp parallel for")
        for (int index = first_cplx; index < last_cplx; index++)
          C2C::assign_vgl(pos_copy_ptr[iw * 6], pos_copy_ptr[iw * 6 + 1], pos_copy_ptr[iw * 6 + 2], psi_iw_ptr,
                          sposet_padded_size, mKK_ptr, offload_scratch_iw_ptr, spline_padded_size, G, myKcart_ptr,
                          myKcart_padded_size, index);
      }
  }

  for (int iw = 0; iw < num_pos; ++iw)
  {
    auto* restrict results_iw_ptr = results_scratch_ptr + sposet_padded_size * iw * 5;
    ValueVectorT<VT>& psi_v(psi_v_list[iw]);
    GradVectorT<VT>& dpsi_v(dpsi_v_list[iw]);
    ValueVectorT<VT>& d2psi_v(d2psi_v_list[iw]);
    for (size_t i = 0; i < orb_size; i++)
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
void SplineC2C<ST>::mw_evaluateVGLImpl(const RefVectorWithLeader<SPOSet>& sa_list,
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
  auto& phi_leader         = sa_list.getCastedLeader<SplineC2C<ST>>();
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
void SplineC2C<ST>::mw_evaluateVGL(const RefVectorWithLeader<SPOSet>& sa_list,
                                   const RefVectorWithLeader<ParticleSet>& P_list,
                                   int iat,
                                   const RefVector<ValueVectorT<SPValue>>& psi_v_list,
                                   const RefVector<GradVectorT<SPValue>>& dpsi_v_list,
                                   const RefVector<ValueVectorT<SPValue>>& d2psi_v_list) const
{
  mw_evaluateVGLImpl<SPValue>(sa_list, P_list, iat, psi_v_list, dpsi_v_list, d2psi_v_list);
}

template<typename ST>
void SplineC2C<ST>::mw_evaluateVGL(const RefVectorWithLeader<SPOSet>& sa_list,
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
void SplineC2C<ST>::mw_evaluateVGLandDetRatioGradsImpl(const RefVectorWithLeader<SPOSet>& spo_list,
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
  auto& phi_leader         = spo_list.getCastedLeader<SplineC2C<ST>>();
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
  const auto orb_size           = phi_vgl_v.size(2);
  const auto spline_padded_size = myV.size();
  const auto sposet_padded_size = getAlignedSize<ValueType>(OrbitalSetSize);
  const size_t ChunkSizePerTeam = 512;
  const int NumTeams            = (myV.size() + ChunkSizePerTeam - 1) / ChunkSizePerTeam;
  mw_offload_scratch.resize(spline_padded_size * num_pos * SoAFields3D::NUM_FIELDS);
  // for V(1)G(3)L(1) final result
  mw_results_scratch.resize(sposet_padded_size * num_pos * 5);
  // per team ratio and grads
  rg_private.resize(num_pos, NumTeams * 4);

  // Ye: need to extract sizes and pointers before entering target region
  auto* buffer_H2D_ptr           = buffer_H2D.data();
  auto* offload_scratch_ptr      = mw_offload_scratch.data();
  auto* results_scratch_ptr      = mw_results_scratch.data();
  const auto myKcart_padded_size = myKcart_offload->capacity();
  auto* mKK_ptr                  = mKK_offload->data();
  auto* GGt_ptr                  = GGt_offload->data();
  auto* prim_lattice_G_ptr       = prim_lattice_G_offload->data();
  auto* myKcart_ptr              = myKcart_offload->data();
  auto* phi_vgl_ptr              = phi_vgl_v.data();
  auto* rg_private_ptr           = rg_private.data();
  const size_t buffer_H2D_stride = buffer_H2D.cols();
  const size_t phi_vgl_stride    = num_pos * orb_size;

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
        const size_t last_cplx  = omptarget::min(last / 2, orb_size);
        PRAGMA_OFFLOAD("omp parallel for")
        for (int index = first_cplx; index < last_cplx; index++)
          C2C::assign_vgl(pos_iw_ptr[0], pos_iw_ptr[1], pos_iw_ptr[2], psi_iw_ptr, sposet_padded_size, mKK_ptr,
                          offload_scratch_iw_ptr, spline_padded_size, G, myKcart_ptr, myKcart_padded_size, index);

        ComplexT* restrict psi    = psi_iw_ptr;
        ComplexT* restrict dpsi_x = psi_iw_ptr + sposet_padded_size;
        ComplexT* restrict dpsi_y = psi_iw_ptr + sposet_padded_size * 2;
        ComplexT* restrict dpsi_z = psi_iw_ptr + sposet_padded_size * 3;
        ComplexT* restrict d2psi  = psi_iw_ptr + sposet_padded_size * 4;

        VT* restrict out_phi    = phi_vgl_ptr + iw * orb_size;
        VT* restrict out_dphi_x = out_phi + phi_vgl_stride;
        VT* restrict out_dphi_y = out_dphi_x + phi_vgl_stride;
        VT* restrict out_dphi_z = out_dphi_y + phi_vgl_stride;
        VT* restrict out_d2phi  = out_dphi_z + phi_vgl_stride;

        using VTReal = RealAlias<VT>;
        ComplexT ratio(0), grad_x(0), grad_y(0), grad_z(0);
        PRAGMA_OFFLOAD("omp parallel for reduction(+: ratio, grad_x, grad_y, grad_z)")
        for (int j = first_cplx; j < last_cplx; j++)
        {
          out_phi[j]    = VT(static_cast<VTReal>(psi[j].real()), static_cast<VTReal>(psi[j].imag()));
          out_dphi_x[j] = VT(static_cast<VTReal>(dpsi_x[j].real()), static_cast<VTReal>(dpsi_x[j].imag()));
          out_dphi_y[j] = VT(static_cast<VTReal>(dpsi_y[j].real()), static_cast<VTReal>(dpsi_y[j].imag()));
          out_dphi_z[j] = VT(static_cast<VTReal>(dpsi_z[j].real()), static_cast<VTReal>(dpsi_z[j].imag()));
          out_d2phi[j]  = VT(static_cast<VTReal>(d2psi[j].real()), static_cast<VTReal>(d2psi[j].imag()));

          const ComplexT inv_val(static_cast<ST>(invRow_iw_ptr[j].real()), static_cast<ST>(invRow_iw_ptr[j].imag()));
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
    ComplexT ratio(0);
    for (int team_id = 0; team_id < NumTeams; team_id++)
      ratio += rg_private[iw][team_id * 4];
    ratios[iw] = static_cast<VT>(ratio);

    ComplexT grad_x(0), grad_y(0), grad_z(0);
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
void SplineC2C<ST>::mw_evaluateVGLandDetRatioGrads(const RefVectorWithLeader<SPOSet>& spo_list,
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
void SplineC2C<ST>::mw_evaluateVGLandDetRatioGrads(const RefVectorWithLeader<SPOSet>& spo_list,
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
void SplineC2C<ST>::assign_vgh(const PointType& r,
                               ValueVector& psi,
                               GradVector& dpsi,
                               HessVector& grad_grad_psi,
                               int first,
                               int last) const
{
  // protect last
  const size_t last_cplx = std::min(kPoints.size(), psi.size());
  last                   = last > last_cplx ? last_cplx : last;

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

#pragma omp simd
  for (size_t j = first; j < last; ++j)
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

    psi[j]     = ComplexT(c * val_r - s * val_i, c * val_i + s * val_r);
    dpsi[j][0] = ComplexT(c * gX_r - s * gX_i, c * gX_i + s * gX_r);
    dpsi[j][1] = ComplexT(c * gY_r - s * gY_i, c * gY_i + s * gY_r);
    dpsi[j][2] = ComplexT(c * gZ_r - s * gZ_i, c * gZ_i + s * gZ_r);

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

    grad_grad_psi[j][0] = ComplexT(c * h_xx_r - s * h_xx_i, c * h_xx_i + s * h_xx_r);
    grad_grad_psi[j][1] = ComplexT(c * h_xy_r - s * h_xy_i, c * h_xy_i + s * h_xy_r);
    grad_grad_psi[j][2] = ComplexT(c * h_xz_r - s * h_xz_i, c * h_xz_i + s * h_xz_r);
    grad_grad_psi[j][3] = ComplexT(c * h_yx_r - s * h_yx_i, c * h_yx_i + s * h_yx_r);
    grad_grad_psi[j][4] = ComplexT(c * h_yy_r - s * h_yy_i, c * h_yy_i + s * h_yy_r);
    grad_grad_psi[j][5] = ComplexT(c * h_yz_r - s * h_yz_i, c * h_yz_i + s * h_yz_r);
    grad_grad_psi[j][6] = ComplexT(c * h_zx_r - s * h_zx_i, c * h_zx_i + s * h_zx_r);
    grad_grad_psi[j][7] = ComplexT(c * h_zy_r - s * h_zy_i, c * h_zy_i + s * h_zy_r);
    grad_grad_psi[j][8] = ComplexT(c * h_zz_r - s * h_zz_i, c * h_zz_i + s * h_zz_r);
  }
}

template<typename ST>
void SplineC2C<ST>::evaluateVGH(const ParticleSet& P,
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
void SplineC2C<ST>::assign_vghgh(const PointType& r,
                                 ValueVector& psi,
                                 GradVector& dpsi,
                                 HessVector& grad_grad_psi,
                                 GGGVector& grad_grad_grad_psi,
                                 int first,
                                 int last) const
{
  // protect last
  const size_t last_cplx = std::min(kPoints.size(), psi.size());
  last                   = last < 0 ? last_cplx : (last > last_cplx ? last_cplx : last);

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

//SIMD doesn't work quite right yet.  Comment out until further debugging.
#pragma omp simd
  for (size_t j = first; j < last; ++j)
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

    psi[j]     = ComplexT(c * val_r - s * val_i, c * val_i + s * val_r);
    dpsi[j][0] = ComplexT(c * gX_r - s * gX_i, c * gX_i + s * gX_r);
    dpsi[j][1] = ComplexT(c * gY_r - s * gY_i, c * gY_i + s * gY_r);
    dpsi[j][2] = ComplexT(c * gZ_r - s * gZ_i, c * gZ_i + s * gZ_r);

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

    grad_grad_psi[j][0] = ComplexT(c * h_xx_r - s * h_xx_i, c * h_xx_i + s * h_xx_r);
    grad_grad_psi[j][1] = ComplexT(c * h_xy_r - s * h_xy_i, c * h_xy_i + s * h_xy_r);
    grad_grad_psi[j][2] = ComplexT(c * h_xz_r - s * h_xz_i, c * h_xz_i + s * h_xz_r);
    grad_grad_psi[j][3] = ComplexT(c * h_xy_r - s * h_xy_i, c * h_xy_i + s * h_xy_r);
    grad_grad_psi[j][4] = ComplexT(c * h_yy_r - s * h_yy_i, c * h_yy_i + s * h_yy_r);
    grad_grad_psi[j][5] = ComplexT(c * h_yz_r - s * h_yz_i, c * h_yz_i + s * h_yz_r);
    grad_grad_psi[j][6] = ComplexT(c * h_xz_r - s * h_xz_i, c * h_xz_i + s * h_xz_r);
    grad_grad_psi[j][7] = ComplexT(c * h_yz_r - s * h_yz_i, c * h_yz_i + s * h_yz_r);
    grad_grad_psi[j][8] = ComplexT(c * h_zz_r - s * h_zz_i, c * h_zz_i + s * h_zz_r);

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

    grad_grad_grad_psi[j][0][0] = ComplexT(c * gh_xxx_r - s * gh_xxx_i, c * gh_xxx_i + s * gh_xxx_r);
    grad_grad_grad_psi[j][0][1] = ComplexT(c * gh_xxy_r - s * gh_xxy_i, c * gh_xxy_i + s * gh_xxy_r);
    grad_grad_grad_psi[j][0][2] = ComplexT(c * gh_xxz_r - s * gh_xxz_i, c * gh_xxz_i + s * gh_xxz_r);
    grad_grad_grad_psi[j][0][3] = ComplexT(c * gh_xxy_r - s * gh_xxy_i, c * gh_xxy_i + s * gh_xxy_r);
    grad_grad_grad_psi[j][0][4] = ComplexT(c * gh_xyy_r - s * gh_xyy_i, c * gh_xyy_i + s * gh_xyy_r);
    grad_grad_grad_psi[j][0][5] = ComplexT(c * gh_xyz_r - s * gh_xyz_i, c * gh_xyz_i + s * gh_xyz_r);
    grad_grad_grad_psi[j][0][6] = ComplexT(c * gh_xxz_r - s * gh_xxz_i, c * gh_xxz_i + s * gh_xxz_r);
    grad_grad_grad_psi[j][0][7] = ComplexT(c * gh_xyz_r - s * gh_xyz_i, c * gh_xyz_i + s * gh_xyz_r);
    grad_grad_grad_psi[j][0][8] = ComplexT(c * gh_xzz_r - s * gh_xzz_i, c * gh_xzz_i + s * gh_xzz_r);

    grad_grad_grad_psi[j][1][0] = ComplexT(c * gh_xxy_r - s * gh_xxy_i, c * gh_xxy_i + s * gh_xxy_r);
    grad_grad_grad_psi[j][1][1] = ComplexT(c * gh_xyy_r - s * gh_xyy_i, c * gh_xyy_i + s * gh_xyy_r);
    grad_grad_grad_psi[j][1][2] = ComplexT(c * gh_xyz_r - s * gh_xyz_i, c * gh_xyz_i + s * gh_xyz_r);
    grad_grad_grad_psi[j][1][3] = ComplexT(c * gh_xyy_r - s * gh_xyy_i, c * gh_xyy_i + s * gh_xyy_r);
    grad_grad_grad_psi[j][1][4] = ComplexT(c * gh_yyy_r - s * gh_yyy_i, c * gh_yyy_i + s * gh_yyy_r);
    grad_grad_grad_psi[j][1][5] = ComplexT(c * gh_yyz_r - s * gh_yyz_i, c * gh_yyz_i + s * gh_yyz_r);
    grad_grad_grad_psi[j][1][6] = ComplexT(c * gh_xyz_r - s * gh_xyz_i, c * gh_xyz_i + s * gh_xyz_r);
    grad_grad_grad_psi[j][1][7] = ComplexT(c * gh_yyz_r - s * gh_yyz_i, c * gh_yyz_i + s * gh_yyz_r);
    grad_grad_grad_psi[j][1][8] = ComplexT(c * gh_yzz_r - s * gh_yzz_i, c * gh_yzz_i + s * gh_yzz_r);


    grad_grad_grad_psi[j][2][0] = ComplexT(c * gh_xxz_r - s * gh_xxz_i, c * gh_xxz_i + s * gh_xxz_r);
    grad_grad_grad_psi[j][2][1] = ComplexT(c * gh_xyz_r - s * gh_xyz_i, c * gh_xyz_i + s * gh_xyz_r);
    grad_grad_grad_psi[j][2][2] = ComplexT(c * gh_xzz_r - s * gh_xzz_i, c * gh_xzz_i + s * gh_xzz_r);
    grad_grad_grad_psi[j][2][3] = ComplexT(c * gh_xyz_r - s * gh_xyz_i, c * gh_xyz_i + s * gh_xyz_r);
    grad_grad_grad_psi[j][2][4] = ComplexT(c * gh_yyz_r - s * gh_yyz_i, c * gh_yyz_i + s * gh_yyz_r);
    grad_grad_grad_psi[j][2][5] = ComplexT(c * gh_yzz_r - s * gh_yzz_i, c * gh_yzz_i + s * gh_yzz_r);
    grad_grad_grad_psi[j][2][6] = ComplexT(c * gh_xzz_r - s * gh_xzz_i, c * gh_xzz_i + s * gh_xzz_r);
    grad_grad_grad_psi[j][2][7] = ComplexT(c * gh_yzz_r - s * gh_yzz_i, c * gh_yzz_i + s * gh_yzz_r);
    grad_grad_grad_psi[j][2][8] = ComplexT(c * gh_zzz_r - s * gh_zzz_i, c * gh_zzz_i + s * gh_zzz_r);
  }
}

template<typename ST>
void SplineC2C<ST>::evaluateVGHGH(const ParticleSet& P,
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
void SplineC2C<ST>::evaluate_notranspose_impl(const ParticleSet& P,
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

      multi_psi_v.emplace_back(logdet[i + ipos], logdet.cols());
      multi_dpsi_v.emplace_back(dlogdet[i + ipos], dlogdet.cols());
      multi_d2psi_v.emplace_back(d2logdet[i + ipos], d2logdet.cols());

      psi_v_list.push_back(multi_psi_v[ipos]);
      dpsi_v_list.push_back(multi_dpsi_v[ipos]);
      d2psi_v_list.push_back(multi_d2psi_v[ipos]);
    }

    evaluateVGLMultiPos<VT>(multi_pos_copy, offload_scratch, results_scratch, psi_v_list, dpsi_v_list, d2psi_v_list);
  }
}

template<typename ST>
void SplineC2C<ST>::evaluate_notranspose(const ParticleSet& P,
                                         int first,
                                         int last,
                                         ValueMatrixT<SPValue>& logdet,
                                         GradMatrixT<SPValue>& dlogdet,
                                         ValueMatrixT<SPValue>& d2logdet)
{
  evaluate_notranspose_impl<SPValue>(P, first, last, logdet, dlogdet, d2logdet);
}

template<typename ST>
void SplineC2C<ST>::evaluate_notranspose(const ParticleSet& P,
                                         int first,
                                         int last,
                                         ValueMatrixT<DPValue>& logdet,
                                         GradMatrixT<DPValue>& dlogdet,
                                         ValueMatrixT<DPValue>& d2logdet)
{
  evaluate_notranspose_impl<DPValue>(P, first, last, logdet, dlogdet, d2logdet);
}

template class SplineC2C<float>;
template class SplineC2C<double>;

template void SplineC2C<float>::assign_v<std::complex<float>>(const PointType&,
                                                              const vContainer_type&,
                                                              ValueVectorT<std::complex<float>>&,
                                                              int,
                                                              int) const;
template void SplineC2C<float>::assign_v<std::complex<double>>(const PointType&,
                                                               const vContainer_type&,
                                                               ValueVectorT<std::complex<double>>&,
                                                               int,
                                                               int) const;
template void SplineC2C<double>::assign_v<std::complex<float>>(const PointType&,
                                                               const vContainer_type&,
                                                               ValueVectorT<std::complex<float>>&,
                                                               int,
                                                               int) const;
template void SplineC2C<double>::assign_v<std::complex<double>>(const PointType&,
                                                                const vContainer_type&,
                                                                ValueVectorT<std::complex<double>>&,
                                                                int,
                                                                int) const;

template void SplineC2C<float>::assign_vgl_from_l<std::complex<float>>(const PointType&,
                                                                       ValueVectorT<std::complex<float>>&,
                                                                       GradVectorT<std::complex<float>>&,
                                                                       ValueVectorT<std::complex<float>>&);
template void SplineC2C<float>::assign_vgl_from_l<std::complex<double>>(const PointType&,
                                                                        ValueVectorT<std::complex<double>>&,
                                                                        GradVectorT<std::complex<double>>&,
                                                                        ValueVectorT<std::complex<double>>&);
template void SplineC2C<double>::assign_vgl_from_l<std::complex<float>>(const PointType&,
                                                                        ValueVectorT<std::complex<float>>&,
                                                                        GradVectorT<std::complex<float>>&,
                                                                        ValueVectorT<std::complex<float>>&);
template void SplineC2C<double>::assign_vgl_from_l<std::complex<double>>(const PointType&,
                                                                         ValueVectorT<std::complex<double>>&,
                                                                         GradVectorT<std::complex<double>>&,
                                                                         ValueVectorT<std::complex<double>>&);

} // namespace qmcplusplus

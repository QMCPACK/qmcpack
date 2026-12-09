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


#include "MultiBsplineOffloadMapperBase.hpp"
#include "OMPTarget/OMPrequires.hpp"
#include "OMPTarget/OMPTargetMath.hpp"
#include "MultiBsplineEval_OMPoffload.hpp"
#include "config.h"
#include <omp.h>

namespace qmcplusplus
{
namespace
{
/// translate a host pointer inside a mapped region to its device address. Fall back to the input when unmapped (USM).
template<typename VT>
VT* getMappedPtr(VT* host_ptr)
{
#if defined(ENABLE_OFFLOAD) && !defined(QMC_OFFLOAD_USM)
  auto* dev = static_cast<VT*>(omp_get_mapped_ptr(host_ptr, omp_get_default_device()));
  return dev ? dev : host_ptr;
#else
  return host_ptr;
#endif
}
} // namespace

template<typename T>
MultiBsplineOffloadMapperBase<T>::MultiBsplineOffloadMapperBase(const HostBspline& host_bsplines)
    : host_bsplines_(host_bsplines)
{}


template<typename T>
template<typename VT>
void MultiBsplineOffloadMapperBase<T>::mw_evaluate_v_impl(int num_pos,
                                                          VT* pos_arr,
                                                          int pos_stride,
                                                          VT* spline_v,
                                                          size_t walker_stride)
{
  const auto block_offsets = host_bsplines_.getBlockOffsets();
  VT* const dev_pos_arr = getMappedPtr(pos_arr);
  for (size_t ib = 0; ib < host_bsplines_.getNumBlocks(); ib++)
  {
    const auto& host_block = host_bsplines_.getBlock(ib);
    if (host_block.num_splines == 0)
      continue;

    const size_t num_splines      = host_block.num_splines;
    const size_t ChunkSizePerTeam = 512;
    const int NumTeams            = (num_splines + ChunkSizePerTeam - 1) / ChunkSizePerTeam;

    // Ye: need to extract sizes and pointers before entering target region
    const auto* spline_ptr   = &host_block;
    const auto* spline_coefs = block_coefs_dev_[ib];
    const auto block_offset  = block_offsets[ib];
    VT* const dev_out        = getMappedPtr(spline_v);

    PRAGMA_OFFLOAD("omp target teams distribute collapse(2) num_teams(NumTeams * num_pos) is_device_ptr(spline_coefs, dev_pos_arr, dev_out)")
    for (int iw = 0; iw < num_pos; iw++)
      for (int team_id = 0; team_id < NumTeams; team_id++)
      {
        const size_t first = ChunkSizePerTeam * team_id;
        const size_t last  = omptarget::min(first + ChunkSizePerTeam, num_splines);

        auto* pos         = dev_pos_arr + pos_stride * iw;
        auto* spline_v_iw = dev_out + walker_stride * iw;
        int ix, iy, iz;
        VT a[4], b[4], c[4];
        spline2::computeLocationAndFractional<T, VT>(spline_ptr, pos[0], pos[1], pos[2], ix, iy, iz, a, b, c);

        PRAGMA_OFFLOAD("omp parallel for")
        for (int index = 0; index < last - first; index++)
          spline2offload::evaluate_v_impl_v2<T, VT>(spline_ptr, spline_coefs, ix, iy, iz, first + index, a, b, c,
                                                    spline_v_iw + block_offset + first + index);
      }
  }
}

template<typename T>
template<typename VT>
void MultiBsplineOffloadMapperBase<T>::mw_evaluate_vgh_impl(int num_pos,
                                                            VT* pos_arr,
                                                            int pos_stride,
                                                            VT* spline_vgh,
                                                            size_t walker_stride,
                                                            size_t field_stride)
{
  const auto block_offsets = host_bsplines_.getBlockOffsets();
  VT* const dev_pos_arr = getMappedPtr(pos_arr);
  for (size_t ib = 0; ib < host_bsplines_.getNumBlocks(); ib++)
  {
    const auto& host_block = host_bsplines_.getBlock(ib);
    if (host_block.num_splines == 0)
      continue;

    const size_t num_splines      = host_block.num_splines;
    const size_t ChunkSizePerTeam = 512;
    const int NumTeams            = (num_splines + ChunkSizePerTeam - 1) / ChunkSizePerTeam;

    // Ye: need to extract sizes and pointers before entering target region
    const auto* spline_ptr   = &host_block;
    const auto* spline_coefs = block_coefs_dev_[ib];
    const auto block_offset  = block_offsets[ib];
    VT* const dev_out        = getMappedPtr(spline_vgh);

    PRAGMA_OFFLOAD("omp target teams distribute collapse(2) num_teams(NumTeams * num_pos) is_device_ptr(spline_coefs, dev_pos_arr, dev_out)")
    for (int iw = 0; iw < num_pos; iw++)
      for (int team_id = 0; team_id < NumTeams; team_id++)
      {
        const size_t first = ChunkSizePerTeam * team_id;
        const size_t last  = omptarget::min(first + ChunkSizePerTeam, num_splines);

        auto* spline_vgh_iw = dev_out + walker_stride * iw;
        auto* pos           = dev_pos_arr + pos_stride * iw;
        int ix, iy, iz;
        VT a[4], b[4], c[4], da[4], db[4], dc[4], d2a[4], d2b[4], d2c[4];
        spline2::computeLocationAndFractional<T, VT>(spline_ptr, pos[0], pos[1], pos[2], ix, iy, iz, a, b, c, da, db,
                                                     dc, d2a, d2b, d2c);

        PRAGMA_OFFLOAD("omp parallel for")
        for (int index = 0; index < last - first; index++)
          spline2offload::evaluate_vgh_impl_v2<T, VT>(spline_ptr, spline_coefs, ix, iy, iz, first + index, a, b, c, da,
                                                      db, dc, d2a, d2b, d2c,
                                                      spline_vgh_iw + block_offset + first + index, field_stride);
      }
  }
}


template<typename T>
void MultiBsplineOffloadMapperBase<T>::mw_evaluate_v(int num_pos,
                                                     float* pos_arr,
                                                     int pos_stride,
                                                     float* spline_v,
                                                     size_t walker_stride)
{ mw_evaluate_v_impl(num_pos, pos_arr, pos_stride, spline_v, walker_stride); }

template<typename T>
void MultiBsplineOffloadMapperBase<T>::mw_evaluate_v(int num_pos,
                                                     double* pos_arr,
                                                     int pos_stride,
                                                     double* spline_v,
                                                     size_t walker_stride)
{ mw_evaluate_v_impl(num_pos, pos_arr, pos_stride, spline_v, walker_stride); }

template<typename T>
void MultiBsplineOffloadMapperBase<T>::mw_evaluate_vgh(int num_pos,
                                                       float* pos_arr,
                                                       int pos_stride,
                                                       float* spline_vgh,
                                                       size_t walker_stride,
                                                       size_t field_stride)
{ mw_evaluate_vgh_impl(num_pos, pos_arr, pos_stride, spline_vgh, walker_stride, field_stride); }

template<typename T>
void MultiBsplineOffloadMapperBase<T>::mw_evaluate_vgh(int num_pos,
                                                       double* pos_arr,
                                                       int pos_stride,
                                                       double* spline_vgh,
                                                       size_t walker_stride,
                                                       size_t field_stride)
{ mw_evaluate_vgh_impl(num_pos, pos_arr, pos_stride, spline_vgh, walker_stride, field_stride); }
template class MultiBsplineOffloadMapperBase<float>;
template class MultiBsplineOffloadMapperBase<double>;
} // namespace qmcplusplus

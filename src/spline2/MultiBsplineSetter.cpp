//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2026 QMCPACK developers.
//
// File developed by: Paul Kent, kentpr@ornl.gov, Oak Ridge National Laboratory
//                    Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//////////////////////////////////////////////////////////////////////////////////////

#include "MultiBsplineSetter.hpp"
#include <algorithm>
#include <stdexcept>
#include <string>

namespace qmcplusplus
{

template<typename T>
MultiBsplineSetter<T>::MultiBsplineSetter(MultiBsplineBase<T>& multi_splines)
    : MultiBsplineSetter(multi_splines, multi_splines.num_splines())
{}

template<typename T>
MultiBsplineSetter<T>::MultiBsplineSetter(MultiBsplineBase<T>& multi_splines,
                                          size_t expected_num_splines,
                                          size_t batch_size,
                                          size_t max_staging_bytes)
    : multi_splines_(multi_splines),
      batch_size_(batch_size),
      max_staging_bytes_(max_staging_bytes),
      staging_allowed_(batch_size > 0 && expected_num_splines >= batch_size)
{}

template<typename T>
MultiBsplineSetter<T>::~MultiBsplineSetter()
{
  flush();
}

template<typename T>
size_t MultiBsplineSetter<T>::findBlock(int i) const
{
  const auto& offsets        = multi_splines_.getBlockOffsets();
  const size_t num_blocks    = multi_splines_.getNumBlocks();
  const size_t total_splines = num_blocks > 0 ? offsets[num_blocks] : 0;
  if (i < 0 || static_cast<size_t>(i) >= total_splines)
    throw std::runtime_error("MultiBsplineSetter::setOneSpline: spline index " + std::to_string(i) +
                             " is out of range [0, " + std::to_string(total_splines) + ")");
  const size_t index = static_cast<size_t>(i);
  size_t iblock      = 0;
  while (index >= offsets[iblock + 1])
    ++iblock;
  return iblock;
}

template<typename T>
size_t MultiBsplineSetter<T>::gridPoints(const SplineType& block)
{
  const size_t nx = static_cast<size_t>(block.x_grid.num) + 3;
  const size_t ny = static_cast<size_t>(block.y_grid.num) + 3;
  const size_t nz = static_cast<size_t>(block.z_grid.num) + 3;
  return nx * ny * nz;
}

template<typename T>
bool MultiBsplineSetter<T>::canStageBlock(const SplineType& block, size_t points) const
{
  if (batch_size_ == 0 || static_cast<size_t>(block.z_stride) < default_min_z_stride)
    return false;

  // Match the direct 3D grid traversal, including the three boundary points per axis,
  // and require consecutive grid points in the destination table for the flat transpose.
  const size_t ny       = static_cast<size_t>(block.y_grid.num) + 3;
  const size_t nz       = static_cast<size_t>(block.z_grid.num) + 3;
  const size_t z_stride = static_cast<size_t>(block.z_stride);

  return points <= max_staging_bytes_ / (batch_size_ * sizeof(T)) &&
      static_cast<size_t>(block.x_stride) == ny * nz * z_stride &&
      static_cast<size_t>(block.y_stride) == nz * z_stride &&
      static_cast<size_t>(block.coefs_size) == points * z_stride;
}

template<typename T>
bool MultiBsplineSetter<T>::isContiguousSource(const UBspline_3d_d& single, const SplineType& block, size_t points)
{
  const intptr_t ny = block.y_grid.num + 3;
  const intptr_t nz = block.z_grid.num + 3;
  return single.x_grid.num == block.x_grid.num && single.y_grid.num == block.y_grid.num &&
      single.z_grid.num == block.z_grid.num && single.x_stride == ny * nz && single.y_stride == nz &&
      static_cast<size_t>(single.coefs_size) == points;
}

template<typename T>
void MultiBsplineSetter<T>::setOneSplineDirect(const UBspline_3d_d& single, size_t iblock, size_t local_i)
{
  auto& multi = multi_splines_.getBlock(iblock);

  if (single.x_grid.num != multi.x_grid.num || single.y_grid.num != multi.y_grid.num ||
      single.z_grid.num != multi.z_grid.num)
    throw std::runtime_error("Cannot copy a single spline to MultiSpline with a different grid!\n");

  const intptr_t x_stride_in  = single.x_stride;
  const intptr_t y_stride_in  = single.y_stride;
  const intptr_t x_stride_out = multi.x_stride;
  const intptr_t y_stride_out = multi.y_stride;
  const intptr_t z_stride_out = multi.z_stride;
  const intptr_t istart       = static_cast<intptr_t>(local_i);
  const intptr_t n0 = multi.x_grid.num + 3, n1 = multi.y_grid.num + 3, n2 = multi.z_grid.num + 3;
  for (intptr_t ix = 0; ix < n0; ++ix)
    for (intptr_t iy = 0; iy < n1; ++iy)
    {
      auto* __restrict__ out      = multi.coefs + ix * x_stride_out + iy * y_stride_out + istart;
      const auto* __restrict__ in = single.coefs + ix * x_stride_in + iy * y_stride_in;
      for (intptr_t iz = 0; iz < n2; ++iz)
        out[iz * z_stride_out] = in[iz];
    }
}

template<typename T>
void MultiBsplineSetter<T>::setOneSpline(const UBspline_3d_d& single, int i)
{
  const size_t iblock  = findBlock(i);
  const size_t local_i = static_cast<size_t>(i) - multi_splines_.getBlockOffsets()[iblock];

  if (!staging_allowed_)
  {
    setOneSplineDirect(single, iblock, local_i);
    return;
  }

  const auto& block   = multi_splines_.getBlock(iblock);
  const size_t points = gridPoints(block);
  if (!canStageBlock(block, points) || !isContiguousSource(single, block, points))
  {
    flush();
    setOneSplineDirect(single, iblock, local_i);
    return;
  }

  // Flush the active batch if this spline does not immediately follow the last staged slot.
  if (staged_count_ > 0 && (iblock != staged_block_ || local_i != staged_start_ + staged_count_))
    flush();

  if (staged_count_ == 0)
  {
    staged_block_              = iblock;
    staged_start_              = local_i;
    const size_t required_size = points * batch_size_;
    if (staging_.size() < required_size)
      staging_.resize(required_size);
  }

  // Stage one contiguous grid per spline in destination precision before the caller
  // overwrites its single-spline workspace.
  std::copy_n(single.coefs, points, staging_.data() + staged_count_ * points);
  ++staged_count_;

  if (staged_count_ == batch_size_)
    flush();
}

template<typename T>
void MultiBsplineSetter<T>::flush()
{
  if (staged_count_ == 0)
    return;

  auto& block           = multi_splines_.getBlock(staged_block_);
  const size_t z_stride = static_cast<size_t>(block.z_stride);
  const size_t points   = gridPoints(block);
  const size_t count    = staged_count_;
  const size_t start    = staged_start_;
  T* const coefs        = block.coefs;
  const T* const src    = staging_.data();

  // Transpose the staged spline-major batch into the point-major destination table:
  // writing adjacent spline slots together uses more of each destination cache line
  // than writing an entire spline with a large stride.
  for (size_t point = 0; point < points; ++point)
  {
    T* const out = coefs + point * z_stride + start;
    for (size_t s = 0; s < count; ++s)
      out[s] = src[s * points + point];
  }

  staged_splines_total_ += count;
  staged_count_ = 0;
}

template class MultiBsplineSetter<float>;
template class MultiBsplineSetter<double>;

} // namespace qmcplusplus

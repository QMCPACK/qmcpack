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
// -*- C++ -*-
/** @file MultiBsplineStager.hpp
 * @brief Defines the MultiBsplineStager class for batched 3D multi-B-spline coefficient insertion.
 */
#ifndef QMCPLUSPLUS_MULTIBSPLINE_STAGER_HPP
#define QMCPLUSPLUS_MULTIBSPLINE_STAGER_HPP

#include <cstddef>
#include <vector>
#include "spline2/MultiBsplineBase.hpp"

namespace qmcplusplus
{

/** @ingroup spline2
 * @brief Batched coefficient stager for populating a MultiBsplineBase table.
 *
 * MultiBsplineBase stores 3D B-spline coefficients in point-major (spline-fastest) order:
 * for a given grid point, all splines occupy contiguous elements separated from the next grid
 * point by @c block.z_stride. Inserting one spline at a time via MultiBsplineBase::setOneSpline
 * writes with stride @c block.z_stride, which underutilizes cache lines when @c block.z_stride
 * is large.
 *
 * MultiBsplineStager buffers a small batch of consecutive single splines in a contiguous
 * spline-major staging buffer (converted to destination precision @c T) and transposes each
 * completed batch into the point-major destination table on flush. This writes adjacent spline
 * slots together per grid point, improving cache-line utilization and write bandwidth.
 *
 * Staging eligibility and automatic fallback:
 * - Staging is enabled only when @c batch_size > 0 and @c expected_num_splines >= @c batch_size.
 * - For each target block, staging requires @c block.z_stride >= @ref default_min_z_stride,
 *   contiguous grid strides matching @c MultiBsplineBase::setOneSpline's traversal
 *   (@c (x_grid.num + 3) * (y_grid.num + 3) * (z_grid.num + 3) points), a staging buffer size
 *   within @c max_staging_bytes, and a contiguous source @c UBspline_3d_d with matching grid
 *   dimensions.
 * - Whenever any condition is not met, pending staged splines are flushed and the call falls
 *   back transparently to MultiBsplineBase::setOneSpline.
 * - Non-contiguous or cross-block spline indices trigger an automatic flush of the active batch
 *   before starting a new batch, so untouched spline slots are never overwritten.
 *
 * Lifetime and flushing semantics:
 * - Call flush() explicitly before any downstream consumer reads the table (for example, before
 *   an MPI barrier or SplineUtils::gatherv).
 * - The destructor also calls flush() as an RAII safety net. Scoping the stager around the
 *   population loop both flushes any partial trailing batch and releases the temporary staging
 *   buffer before subsequent operations.
 * - Copying and assignment are deleted to prevent aliasing of the destination reference and
 *   internal staging state.
 *
 * @tparam T Storage precision of the destination MultiBsplineBase (float or double).
 */
template<typename T>
class MultiBsplineStager
{
public:
  /// Default number of consecutive splines buffered per transpose batch.
  static constexpr size_t default_batch_size = 8;
  /// Minimum destination @c z_stride required before batched staging is used.
  static constexpr size_t default_min_z_stride = 64;
  /// Default upper bound (in bytes) on the temporary staging buffer per stager instance.
  static constexpr size_t default_max_staging_bytes = 64 * 1024 * 1024;

  /** @brief Construct a stager using @c multi_splines.num_splines() as the expected spline count.
   *
   * Equivalent to calling
   * @c MultiBsplineStager(multi_splines, multi_splines.num_splines()).
   *
   * @param multi_splines Destination multi-spline table (must outlive this stager).
   */
  explicit MultiBsplineStager(MultiBsplineBase<T>& multi_splines);

  /** @brief Construct a stager with an explicit expected spline count and tuning parameters.
   *
   * @param multi_splines Destination multi-spline table (must outlive this stager).
   * @param expected_num_splines Hint for the number of splines the caller plans to set.
   *                             If less than @p batch_size, staging is disabled and no staging
   *                             buffer is allocated.
   * @param batch_size Number of consecutive splines to buffer before transposing into the table.
   *                   Passing 0 disables staging.
   * @param max_staging_bytes Upper bound in bytes on the temporary staging buffer; blocks whose
   *                          batch buffer would exceed this limit fall back to direct copies.
   */
  MultiBsplineStager(MultiBsplineBase<T>& multi_splines,
                     size_t expected_num_splines,
                     size_t batch_size        = default_batch_size,
                     size_t max_staging_bytes = default_max_staging_bytes);

  MultiBsplineStager(const MultiBsplineStager&)            = delete;
  MultiBsplineStager& operator=(const MultiBsplineStager&) = delete;

  /** @brief Destroy the stager, flushing any remaining buffered splines into the destination table. */
  ~MultiBsplineStager();

  /** @brief Copy a single 3D spline into global slot @p i.
   *
   * Stages @p single in destination precision when eligible, automatically flushing when a full
   * batch is accumulated or when @p i is not consecutive with the active batch. Falls back to
   * MultiBsplineBase::setOneSpline when staging is disabled or layouts are ineligible.
   *
   * @param single Source double-precision 3D B-spline.
   * @param i Destination global spline index in <tt>[0, multi_splines.num_splines())</tt>.
   * @throws std::runtime_error if @p i is out of bounds or if grid dimensions do not match
   *                            the destination block.
   */
  void setOneSpline(const UBspline_3d_d& single, int i);

  /** @brief Transpose and write any currently buffered splines into the destination table.
   *
   * Safe to call multiple times or when no splines are buffered. Must be called (or the stager
   * destroyed) before external code reads the destination table.
   */
  void flush();

  /** @brief Return the cumulative number of splines written via the staged transpose path.
   *
   * Note that splines still sitting in the buffer are counted once flush() writes them to the
   * destination table.
   *
   * @return Total number of splines flushed through the staging buffer.
   */
  size_t getNumStagedSplines() const { return staged_splines_total_; }

private:
  /// Underlying einspline 3D multi-B-spline block type for storage precision @c T.
  using SplineType = typename bspline_traits<T, 3>::SplineType;

  /** @brief Compute the flattened 3D grid point count (including 3 boundary points per axis) for @p block.
   * @param block Destination multi-spline block.
   * @return Total number of 3D grid points.
   */
  static size_t gridPoints(const SplineType& block);

  /** @brief Check whether @p single has the same grid dimensions and contiguous layout as @p block.
   * @param single Source single-spline object.
   * @param block Destination multi-spline block.
   * @param points Expected total number of flattened 3D grid points (including boundary padding).
   * @return @c true if @p single can be flat-copied into the staging buffer.
   */
  static bool isContiguousSource(const UBspline_3d_d& single, const SplineType& block, size_t points);

  /** @brief Check whether @p block satisfies stride, contiguity, and memory-budget requirements for staging.
   * @param block Destination multi-spline block.
   * @param points Flattened 3D grid point count for @p block.
   * @return @c true if @p block is eligible for batched staging.
   */
  bool canStageBlock(const SplineType& block, size_t points) const;

  /** @brief Locate the block index owning global spline index @p i.
   * @param i Global spline index.
   * @return Block index in <tt>[0, multi_splines_.getNumBlocks())</tt>.
   * @throws std::runtime_error if @p i is negative or exceeds the table bounds.
   */
  size_t findBlock(int i) const;

  /// Reference to the destination multi-spline container.
  MultiBsplineBase<T>& multi_splines_;
  /// Maximum number of consecutive splines buffered per batch.
  const size_t batch_size_;
  /// Maximum allowed staging buffer size in bytes.
  const size_t max_staging_bytes_;
  /// Whether staging is permitted based on constructor arguments (@c batch_size_ and expected count).
  const bool staging_allowed_;

  /// Contiguous spline-major staging buffer of size <tt>points * batch_size_</tt> in destination precision.
  std::vector<T> staging_;
  /// Block index of the currently buffered batch.
  size_t staged_block_ = 0;
  /// Block-local starting spline slot of the currently buffered batch.
  size_t staged_start_ = 0;
  /// Number of consecutive splines currently buffered in @c staging_.
  size_t staged_count_ = 0;
  /// Cumulative count of splines flushed through the staging path.
  size_t staged_splines_total_ = 0;
};

extern template class MultiBsplineStager<float>;
extern template class MultiBsplineStager<double>;

} // namespace qmcplusplus

#endif

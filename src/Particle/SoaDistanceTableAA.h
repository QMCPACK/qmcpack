//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Jeongnim Kim, jeongnim.kim@intel.com, Intel Corp.
//                    Amrita Mathuriya, amrita.mathuriya@intel.com, Intel Corp.
//                    Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@intel.com, Intel Corp.
//////////////////////////////////////////////////////////////////////////////////////
// -*- C++ -*-
#ifndef QMCPLUSPLUS_DTDIMPL_AA_H
#define QMCPLUSPLUS_DTDIMPL_AA_H

#include "Lattice/ParticleBConds3DSoa.h"
#include "DistanceTable.h"
#include "Particle/RealSpacePositionsOMPTarget.h"
#include "OMPTarget/OMPTargetMath.hpp"

namespace qmcplusplus
{
/**@ingroup nnlist
 * @brief A derived class from DistanceTableAA, specialized for dense case on host and OpenMP target offload
 */
template<typename T, unsigned D, int SC>
struct SoaDistanceTableAA : public DTD_BConds<T, D, SC>, public DistanceTableAA
{
  SoaDistanceTableAA(const ParticleSet& target)
      : DTD_BConds<T, D, SC>(target.getLattice()),
        DistanceTableAA(target, DTModes::ALL_OFF),
        use_offload_(target.getCoordinates().getKind() == DynamicCoordinateKind::DC_POS_OFFLOAD),
        num_targets_padded_(getAlignedSize<T>(num_sources_)),
        offload_timer_(createGlobalTimer("DTAA::offload_" + name_, timer_level_fine)),
        evaluate_timer_(createGlobalTimer("DTAA::evaluate_" + name_, timer_level_fine)),
        move_timer_(createGlobalTimer("DTAA::move_" + name_, timer_level_fine))
  {
    if (use_offload_)
    {
      PRAGMA_OFFLOAD("omp target enter data map(to : this[:1])")
    }
  }

  SoaDistanceTableAA()                          = delete;
  SoaDistanceTableAA(const SoaDistanceTableAA&) = delete;
  ~SoaDistanceTableAA() override
  {
    if (use_offload_)
    {
      PRAGMA_OFFLOAD("omp target exit data map(delete : this[:1])")
    }
  }

  inline void evaluate(const DynamicCoordinates& coords) override
  {
    if (num_targets_ != coords.size())
      resize(coords.size());
  }

  using DistanceTableAA::evalRow;
  void evalRow(const DynamicCoordinates& coords,
               IndexType iat,
               DistRow& r,
               DisplRow& dr,
               IndexType first,
               IndexType last) const override
  {
    assert(iat >= 0 && static_cast<size_t>(iat) < coords.size());
    assert(first >= 0 && first <= last && static_cast<size_t>(last) <= coords.size());
    assert(static_cast<size_t>(last) <= r.size() && static_cast<size_t>(last) <= dr.size());
    if (first == last)
      return;
    DTD_BConds<T, D, SC>::computeDistances(coords.getOneParticlePos(iat), coords.getAllParticlePos(), r.data(), dr,
                                           first, last, iat);
  }

  /** compute distances from particles in [range_begin, range_end) to all the particles into caller-owned dist_ranged.
   * Although [range_begin, range_end) can be any particle [0, num_sources), it is only necessary to compute
   * half of the table due to the symmetry of AA table:
   * for original particle index i (row) and source particle id j (col),
   *   j < i: dist(r_i - r_j)
   *   j > i: dist(r_(n - 1 - i) - r_(n - 1 - j))
   */
  void mw_evalDistsInRange(const RefVectorWithLeader<DistanceTable>& dt_list,
                           const RefVectorWithLeader<ParticleSet>& p_list,
                           size_t range_begin,
                           size_t range_end,
                           OffloadVector& mw_dist) const override
  {
    assert(use_offload_);
    auto& dt_leader          = dt_list.getCastedLeader<SoaDistanceTableAA>();
    const size_t subset_size = range_end - range_begin;

    ScopedTimer local_timer(dt_leader.evaluate_timer_);

    auto& pset_leader = p_list.getLeader();

    const size_t nw              = dt_list.size();
    const auto num_sources_local = pset_leader.getTotalNum();
    const auto num_padded        = dt_leader.num_targets_padded_;
    mw_dist.resize(nw * subset_size * num_padded);
    auto* dist_ranged = mw_dist.data();

    const int ChunkSizePerTeam = 512;
    const size_t num_teams     = (num_sources_local + ChunkSizePerTeam - 1) / ChunkSizePerTeam;

    auto& coordinates_leader = static_cast<const RealSpacePositionsOMPTarget&>(pset_leader.getCoordinates());

    auto* rsoa_dev_list_ptr = coordinates_leader.getMultiWalkerRSoADevicePtrs().data();
    {
      ScopedTimer offload(dt_leader.offload_timer_);
      PRAGMA_OFFLOAD("omp target teams distribute collapse(2) num_teams(nw * num_teams)")
      for (int iw = 0; iw < nw; ++iw)
        for (int team_id = 0; team_id < num_teams; team_id++)
        {
          auto* source_pos_ptr = rsoa_dev_list_ptr[iw];
          const size_t first   = ChunkSizePerTeam * team_id;
          const size_t last    = omptarget::min(first + ChunkSizePerTeam, num_sources_local);

          PRAGMA_OFFLOAD("omp parallel for")
          for (int iel = first; iel < last; iel++)
          {
            for (int irow = 0; irow < subset_size; irow++)
            {
              T* dist          = dist_ranged + (irow + subset_size * iw) * num_padded;
              size_t id_target = irow + range_begin;

              T dx, dy, dz;
              if (id_target < iel)
              {
                dx = source_pos_ptr[id_target] - source_pos_ptr[iel];
                dy = source_pos_ptr[id_target + num_padded] - source_pos_ptr[iel + num_padded];
                dz = source_pos_ptr[id_target + num_padded * 2] - source_pos_ptr[iel + num_padded * 2];
              }
              else
              {
                const size_t id_target_reverse = num_sources_local - 1 - id_target;
                const size_t iel_reverse       = num_sources_local - 1 - iel;
                dx                             = source_pos_ptr[id_target_reverse] - source_pos_ptr[iel_reverse];
                dy = source_pos_ptr[id_target_reverse + num_padded] - source_pos_ptr[iel_reverse + num_padded];
                dz = source_pos_ptr[id_target_reverse + num_padded * 2] - source_pos_ptr[iel_reverse + num_padded * 2];
              }

              dist[iel] = DTD_BConds<T, D, SC>::computeDist(dx, dy, dz);
            }
          }
        }
    }
  }

  /// evaluate multi-walker new distances and displacements on device into caller-provided buffer
  void mw_evalNewDists(const RefVectorWithLeader<ParticleSet>& p_list,
                       IndexType iat,
                       OffloadVector& mw_dist_displ) const override
  {
    assert(use_offload_);
    ScopedTimer local_timer(move_timer_);

    auto& pset_leader            = p_list.getLeader();
    const size_t nw              = p_list.size();
    const size_t num_sources_loc = pset_leader.getTotalNum();
    const size_t num_padded      = num_targets_padded_;
    const size_t stride_size     = num_padded * (D + 1);
    mw_dist_displ.resize(nw * stride_size);
    auto* r_dr_ptr = mw_dist_displ.data();

    const int ChunkSizePerTeam = 512;
    const size_t num_teams     = (num_sources_loc + ChunkSizePerTeam - 1) / ChunkSizePerTeam;

    auto& coordinates_leader    = static_cast<const RealSpacePositionsOMPTarget&>(pset_leader.getCoordinates());
    auto* rsoa_dev_list_ptr     = coordinates_leader.getMultiWalkerRSoADevicePtrs().data();
    auto* new_pos_ptr           = coordinates_leader.getFusedNewPosBuffer().data();
    const size_t new_pos_stride = coordinates_leader.getFusedNewPosBuffer().capacity();

    {
      ScopedTimer offload(offload_timer_);
      PRAGMA_OFFLOAD("omp target teams distribute collapse(2) num_teams(nw * num_teams)")
      for (int iw = 0; iw < nw; ++iw)
        for (int team_id = 0; team_id < num_teams; team_id++)
        {
          auto* source_pos_ptr = rsoa_dev_list_ptr[iw];
          const size_t first   = ChunkSizePerTeam * team_id;
          const size_t last    = omptarget::min(first + ChunkSizePerTeam, num_sources_loc);

          auto* r_iw_ptr  = r_dr_ptr + iw * stride_size;
          auto* dr_iw_ptr = r_dr_ptr + iw * stride_size + num_padded;

          T pos[D];
          for (int idim = 0; idim < D; idim++)
            pos[idim] = new_pos_ptr[idim * new_pos_stride + iw];

          PRAGMA_OFFLOAD("omp parallel for")
          for (int iel = first; iel < last; iel++)
            DTD_BConds<T, D, SC>::computeDistancesOffload(pos, source_pos_ptr, num_padded, r_iw_ptr, dr_iw_ptr,
                                                          num_padded, iel, iat);
        }
    }
  }

  /// evaluate multi-walker old distances and displacements on device into caller-provided buffer
  void mw_evalOldDists(const RefVectorWithLeader<ParticleSet>& p_list,
                       IndexType iat,
                       OffloadVector& mw_dist_displ) const override
  {
    assert(use_offload_);
    ScopedTimer local_timer(move_timer_);

    auto& pset_leader            = p_list.getLeader();
    const size_t nw              = p_list.size();
    const size_t num_sources_loc = pset_leader.getTotalNum();
    const size_t num_padded      = num_targets_padded_;
    const size_t stride_size     = num_padded * (D + 1);
    mw_dist_displ.resize(nw * stride_size);
    auto* r_dr_ptr = mw_dist_displ.data();

    const int ChunkSizePerTeam = 512;
    const size_t num_teams     = (num_sources_loc + ChunkSizePerTeam - 1) / ChunkSizePerTeam;

    auto& coordinates_leader = static_cast<const RealSpacePositionsOMPTarget&>(pset_leader.getCoordinates());
    auto* rsoa_dev_list_ptr  = coordinates_leader.getMultiWalkerRSoADevicePtrs().data();

    {
      ScopedTimer offload(offload_timer_);
      PRAGMA_OFFLOAD("omp target teams distribute collapse(2) num_teams(nw * num_teams)")
      for (int iw = 0; iw < nw; ++iw)
        for (int team_id = 0; team_id < num_teams; team_id++)
        {
          auto* source_pos_ptr = rsoa_dev_list_ptr[iw];
          const size_t first   = ChunkSizePerTeam * team_id;
          const size_t last    = omptarget::min(first + ChunkSizePerTeam, num_sources_loc);

          auto* r_iw_ptr  = r_dr_ptr + iw * stride_size;
          auto* dr_iw_ptr = r_dr_ptr + iw * stride_size + num_padded;

          T pos[D];
          for (int idim = 0; idim < D; idim++)
            pos[idim] = source_pos_ptr[idim * num_padded + iat];

          PRAGMA_OFFLOAD("omp parallel for")
          for (int iel = first; iel < last; iel++)
            DTD_BConds<T, D, SC>::computeDistancesOffload(pos, source_pos_ptr, num_padded, r_iw_ptr, dr_iw_ptr,
                                                          num_padded, iel, iat);
          r_iw_ptr[iat] = std::numeric_limits<T>::max(); //assign a big number
        }
    }
  }

  ///evaluate the temporary pair relations on host
  inline void move(const ParticleSet& P, const PosType& rnew, const IndexType iat, bool prepare_old) override
  {
    const size_t n = P.getTotalNum();
    assert(n > 0);
    ScopedTimer local_timer(move_timer_);

    if (temp_r_.size() != n)
    {
      temp_r_.resize(n);
      temp_dr_.resize(n);
    }
    DTD_BConds<T, D, SC>::computeDistances(rnew, P.getCoordinates().getAllParticlePos(), temp_r_.data(), temp_dr_, 0, n,
                                           iat);
    // set up old_r_ and old_dr_ for moves may get accepted.
    if (prepare_old)
    {
      if (old_r_.size() != n)
      {
        old_r_.resize(n);
        old_dr_.resize(n);
      }
      //recompute from scratch
      DTD_BConds<T, D, SC>::computeDistances(P.R[iat], P.getCoordinates().getAllParticlePos(), old_r_.data(), old_dr_,
                                             0, n, iat);
      old_r_[iat] = std::numeric_limits<T>::max(); //assign a big number
    }
  }

  /// evaluate host temporary pair relations across walkers when NEED_TEMP_DATA_ON_HOST is requested
  void mw_move(const RefVectorWithLeader<DistanceTable>& dt_list,
               const RefVectorWithLeader<ParticleSet>& p_list,
               const std::vector<PosType>& rnew_list,
               const IndexType iat,
               bool prepare_old = true) const override
  {
    if (!(modes_ & DTModes::NEED_TEMP_DATA_ON_HOST))
      return;

    for (int iw = 0; iw < dt_list.size(); iw++)
      dt_list[iw].move(p_list[iw], rnew_list[iw], iat, prepare_old);
  }

  inline void update(IndexType iat) override {}

  void updatePartial(IndexType jat, bool from_temp) override {}

  void mw_updatePartial(const RefVectorWithLeader<DistanceTable>& dt_list,
                        IndexType jat,
                        const std::vector<bool>& from_temp) override
  {}

  void mw_finalizePbyP(const RefVectorWithLeader<DistanceTable>& dt_list,
                       const RefVectorWithLeader<ParticleSet>& p_list) const override
  {}

private:
  void resize(const size_t num_targets) override { num_targets_ = num_targets; }

  /// whether the owning ParticleSet uses OpenMP target offload coordinates
  const bool use_offload_;
  /// number of targets with padding
  const size_t num_targets_padded_;
  /// timer for offload portion
  NewTimer& offload_timer_;
  /// timer for evaluate()
  NewTimer& evaluate_timer_;
  /// timer for move()
  NewTimer& move_timer_;
};
} // namespace qmcplusplus
#endif

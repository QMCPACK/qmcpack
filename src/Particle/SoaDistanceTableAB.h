//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Jeongnim Kim, jeongnim.kim@intel.com, Intel Corp.
//                    Amrita Mathuriya, amrita.mathuriya@intel.com, Intel Corp.
//
// File created by: Jeongnim Kim, jeongnim.kim@intel.com, Intel Corp.
//////////////////////////////////////////////////////////////////////////////////////
// -*- C++ -*-
#ifndef QMCPLUSPLUS_DTDIMPL_AB_H
#define QMCPLUSPLUS_DTDIMPL_AB_H

#include "Lattice/ParticleBConds3DSoa.h"
#include "DistanceTable.h"
#include "Particle/RealSpacePositionsOMPTarget.h"
#include "OMPTarget/OMPTargetMath.hpp"
#include "Utilities/FairDivide.h"
#include "Concurrency/OpenMP.h"

namespace qmcplusplus
{
/**@ingroup nnlist
 * @brief A derived class from DistanceTableAB, specialized for dense case on host and OpenMP target offload
 */
template<typename T, unsigned D, int SC>
struct SoaDistanceTableAB : public DTD_BConds<T, D, SC>, public DistanceTableAB
{
  SoaDistanceTableAB(const ParticleSet& source, const std::string& target_name)
      : DTD_BConds<T, D, SC>(source.getLattice()),
        DistanceTableAB(source, target_name, DTModes::ALL_OFF),
        use_offload_(source.getCoordinates().getKind() == DynamicCoordinateKind::DC_POS_OFFLOAD),
        num_sources_padded_(getAlignedSize<T>(num_sources_)),
        evaluate_timer_(createGlobalTimer("DTAB::evaluate_" + name_, timer_level_fine)),
        mw_evalDists_timer_(createGlobalTimer("DTAB::mw_evalDists_" + name_, timer_level_fine)),
        move_timer_(createGlobalTimer("DTAB::move_" + name_, timer_level_fine)),
        update_timer_(createGlobalTimer("DTAB::update_" + name_, timer_level_fine))
  {
    if (use_offload_)
    {
      PRAGMA_OFFLOAD("omp target enter data map(to : this[:1])")
    }
  }

  SoaDistanceTableAB()                          = delete;
  SoaDistanceTableAB(const SoaDistanceTableAB&) = delete;
  ~SoaDistanceTableAB() override
  {
    if (use_offload_)
    {
      PRAGMA_OFFLOAD("omp target exit data map(delete : this[:1])")
    }
  }

  /** evaluate the full table */
  inline void evaluate(const DynamicCoordinates& coords) override
  {
    ScopedTimer local_timer(evaluate_timer_);
    if (num_targets_ != coords.size())
      resize(coords.size());
#pragma omp parallel
    {
      int first, last;
      FairDivideAligned(num_sources_, getAlignment<T>(), omp_get_num_threads(), omp_get_thread_num(), first, last);

      //be aware of the sign of Displacement
      for (int iat = 0; iat < num_targets_; ++iat)
        DTD_BConds<T, D, SC>::computeDistances(coords.getOneParticlePos(iat),
                                               origin_.getCoordinates().getAllParticlePos(), distances_[iat].data(),
                                               displacements_[iat], first, last);
    }
  }

  void mw_evalDists(const RefVectorWithLeader<const DistanceTableAB>& dt_list,
                    const RefVectorWithLeader<const DynamicCoordinates>& coords_list,
                    OffloadVector& mw_dist,
                    OffloadPinnedBuffer& offload_input) const override
  { mw_evalDistsImpl(dt_list, coords_list, mw_dist, offload_input); }

#ifndef MIXED_PRECISION
  void mw_evalDists(const RefVectorWithLeader<const DistanceTableAB>& dt_list,
                    const RefVectorWithLeader<const DynamicCoordinates>& coords_list,
                    OffloadVectorT<float>& mw_dist,
                    OffloadPinnedBuffer& offload_input) const override
  { mw_evalDistsImpl(dt_list, coords_list, mw_dist, offload_input); }
#endif

  ///evaluate the temporary pair relations
  inline void move(const ParticleSet& P, const PosType& rnew, const IndexType iat, bool prepare_old) override
  {
    ScopedTimer local_timer(move_timer_);

    DTD_BConds<T, D, SC>::computeDistances(rnew, origin_.getCoordinates().getAllParticlePos(), temp_r_.data(), temp_dr_,
                                           0, num_sources_);
    // If the full table is not ready all the time, overwrite the current value.
    // If this step is missing, DT values can be undefined in case a move is rejected.
    if (!(modes_ & DTModes::NEED_FULL_TABLE_ANYTIME) && prepare_old)
      DTD_BConds<T, D, SC>::computeDistances(P.R[iat], origin_.getCoordinates().getAllParticlePos(),
                                             distances_[iat].data(), displacements_[iat], 0, num_sources_);
  }

  ///update the row for iat-th particle
  inline void update(IndexType iat) override
  {
    ScopedTimer local_timer(update_timer_);
    std::copy_n(temp_r_.data(), num_sources_, distances_[iat].data());
    for (int idim = 0; idim < D; ++idim)
      std::copy_n(temp_dr_.data(idim), num_sources_, displacements_[iat].data(idim));
  }

private:
  template<typename OUT_T>
  void mw_evalDistsImpl(const RefVectorWithLeader<const DistanceTableAB>& dt_list,
                        const RefVectorWithLeader<const DynamicCoordinates>& coords_list,
                        OffloadVectorT<OUT_T>& mw_dist,
                        OffloadPinnedBuffer& offload_input) const
  {
    static_assert(D == 3, "SoaDistanceTableAB::mw_evalDists requires 3D coordinates");
    assert(this == &dt_list.getLeader());
    assert(use_offload_);
    assert(dt_list.size() == coords_list.size());
    ScopedTimer local_timer(mw_evalDists_timer_);

    const size_t nw      = dt_list.size();
    size_t total_targets = 0;
    for (const DynamicCoordinates& coords : coords_list)
      total_targets += coords.size();

    if (total_targets == 0 || num_sources_ == 0)
      return;

    const size_t num_padded    = num_sources_padded_;
    const size_t required_size = total_targets * num_padded;
    if (mw_dist.size() < required_size)
      mw_dist.resize(required_size);

    const size_t realtype_size = sizeof(RealType);
    const size_t int_size      = sizeof(int);
    const size_t ptr_size      = sizeof(RealType*);
    const size_t input_size    = nw * ptr_size + total_targets * D * realtype_size + total_targets * int_size;
    if (offload_input.size() < input_size)
      offload_input.resize(input_size);

    auto* source_ptrs      = reinterpret_cast<RealType**>(offload_input.data());
    auto* target_positions = reinterpret_cast<RealType*>(offload_input.data() + ptr_size * nw);
    auto* walker_id_ptr =
        reinterpret_cast<int*>(offload_input.data() + ptr_size * nw + total_targets * D * realtype_size);

    size_t count_targets = 0;
    for (size_t iw = 0; iw < nw; ++iw)
    {
      const auto& dt     = dt_list.getCastedElement<const SoaDistanceTableAB>(iw);
      const auto& coords = coords_list[iw];
      assert(num_sources_ == dt.num_sources_);
      assert(dt.use_offload_);

      const auto& RSoA_OMPTarget = static_cast<const RealSpacePositionsOMPTarget&>(dt.origin_.getCoordinates());
      assert(RSoA_OMPTarget.getAllParticlePos().capacity() == num_padded);
      source_ptrs[iw] = const_cast<RealType*>(RSoA_OMPTarget.getDevicePtr());

      const auto& positions = coords.getAllParticlePos();
      for (size_t iat = 0; iat < coords.size(); ++iat, ++count_targets)
      {
        walker_id_ptr[count_targets] = static_cast<int>(iw);
        for (size_t idim = 0; idim < D; ++idim)
          target_positions[count_targets * D + idim] = positions[iat][idim];
      }
    }
    assert(count_targets == total_targets);

    const int ChunkSizePerTeam  = 512;
    const size_t num_teams      = (num_sources_ + ChunkSizePerTeam - 1) / ChunkSizePerTeam;
    auto* dist_ptr              = mw_dist.data();
    auto* input_ptr             = offload_input.data();
    const int num_sources_local = static_cast<int>(num_sources_);

    PRAGMA_OFFLOAD("omp target teams distribute collapse(2) num_teams(total_targets * num_teams) \
                    map(always, to : input_ptr[:input_size])")
    for (int iat = 0; iat < static_cast<int>(total_targets); ++iat)
      for (int team_id = 0; team_id < static_cast<int>(num_teams); ++team_id)
      {
        const auto* target_pos_ptr = reinterpret_cast<const RealType*>(input_ptr + ptr_size * nw);
        const int walker_id =
            reinterpret_cast<const int*>(input_ptr + ptr_size * nw + total_targets * D * realtype_size)[iat];
        const auto* source_pos_ptr = reinterpret_cast<const RealType* const*>(input_ptr)[walker_id];
        auto* r_iat_ptr            = dist_ptr + iat * num_padded;

        const int first = ChunkSizePerTeam * team_id;
        const int last  = omptarget::min(first + ChunkSizePerTeam, num_sources_local);

        const T pos_x = target_pos_ptr[iat * D];
        const T pos_y = target_pos_ptr[iat * D + 1];
        const T pos_z = target_pos_ptr[iat * D + 2];

        PRAGMA_OFFLOAD("omp parallel for")
        for (int iel = first; iel < last; ++iel)
        {
          const T dx     = source_pos_ptr[iel] - pos_x;
          const T dy     = source_pos_ptr[iel + num_padded] - pos_y;
          const T dz     = source_pos_ptr[iel + num_padded * 2] - pos_z;
          r_iat_ptr[iel] = DTD_BConds<T, D, SC>::template computeDist<OUT_T>(dx, dy, dz);
        }
      }
  }

  void resize(const size_t num_targets) override
  {
    num_targets_ = num_targets;

    if (num_sources_ * num_targets_ == 0)
      return;

    // initialize memory containers and views
    const int num_sources_padded = getAlignedSize<T>(num_sources_);
    distances_.resize(num_targets_);
    displacements_.resize(num_targets_);
    for (int i = 0; i < num_targets_; ++i)
    {
      distances_[i].resize(num_sources_padded);
      displacements_[i].resize(num_sources_padded);
    }

    // The padding of temp_r_ and temp_dr_ is necessary for the memory copy in the update function
    // temp_r_ is padded explicitly while temp_dr_ is padded internally
    temp_r_.resize(num_sources_padded);
    temp_dr_.resize(num_sources_);
  }

  /// whether the source ParticleSet uses OpenMP target offload coordinates
  const bool use_offload_;
  /// number of sources with padding
  const size_t num_sources_padded_;
  /// timer for evaluate()
  NewTimer& evaluate_timer_;
  /// timer for mw_evalDists()
  NewTimer& mw_evalDists_timer_;
  /// timer for move()
  NewTimer& move_timer_;
  /// timer for update()
  NewTimer& update_timer_;
};
} // namespace qmcplusplus
#endif

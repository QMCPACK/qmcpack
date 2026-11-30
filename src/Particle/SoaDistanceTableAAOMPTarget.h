//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2021 QMCPACK developers.
//
// File developed by: Jeongnim Kim, jeongnim.kim@intel.com, Intel Corp.
//                    Amrita Mathuriya, amrita.mathuriya@intel.com, Intel Corp.
//                    Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//////////////////////////////////////////////////////////////////////////////////////
// -*- C++ -*-
#ifndef QMCPLUSPLUS_DTDIMPL_AA_OMPTARGET_H
#define QMCPLUSPLUS_DTDIMPL_AA_OMPTARGET_H

#include "Lattice/ParticleBConds3DSoa.h"
#include "DistanceTable.h"
#include "OMPTarget/OffloadAlignedAllocators.hpp"
#include "Particle/RealSpacePositionsOMPTarget.h"
#include "ResourceCollection.h"
#include "OMPTarget/OMPTargetMath.hpp"

namespace qmcplusplus
{
/**@ingroup nnlist
 * @brief A derived classe from DistacneTableData, specialized for dense case
 */
template<typename T, unsigned D, int SC>
struct SoaDistanceTableAAOMPTarget : public DTD_BConds<T, D, SC>, public DistanceTableAA
{
  template<typename DT>
  using OffloadPinnedVector = Vector<DT, OffloadPinnedAllocator<DT>>;

  /// actual memory for dist and displacements_
  aligned_vector<RealType> memory_pool_;
  /// actual memory for temp_r_
  DistRow temp_r_mem_;
  /// actual memory for temp_dr_
  DisplRow temp_dr_mem_;
  /// actual memory for old_r_
  DistRow old_r_mem_;
  /// actual memory for old_dr_
  DisplRow old_dr_mem_;

  ///multi walker shared memory buffer
  struct DTAAMultiWalkerMem : public Resource
  {
    ///dist displ for temporary and old pairs
    OffloadPinnedVector<RealType> mw_new_old_dist_displ;

    /** distances from a range of indics to the source.
     * for original particle index i (row) and source particle id j (col)
     * j < i,  the element data is dist(r_i - r_j)
     * j > i,  the element data is dist(r_(n - 1 - i) - r_(n - 1 - j))
     */
    OffloadPinnedVector<RealType> mw_distances_subset;

    DTAAMultiWalkerMem() : Resource("DTAAMultiWalkerMem") {}

    DTAAMultiWalkerMem(const DTAAMultiWalkerMem&) : DTAAMultiWalkerMem() {}

    std::unique_ptr<Resource> makeClone() const override { return std::make_unique<DTAAMultiWalkerMem>(*this); }
  };

  ResourceHandle<DTAAMultiWalkerMem> mw_mem_handle_;

  SoaDistanceTableAAOMPTarget(const ParticleSet& target)
      : DTD_BConds<T, D, SC>(target.getLattice()),
        DistanceTableAA(target, DTModes::ALL_OFF),
        num_targets_padded_(getAlignedSize<T>(num_sources_)),
#if !defined(NDEBUG)
        old_prepared_elec_id_(-1),
#endif
        offload_timer_(createGlobalTimer("DTAAOMPTarget::offload_" + name_, timer_level_fine)),
        evaluate_timer_(createGlobalTimer("DTAAOMPTarget::evaluate_" + name_, timer_level_fine)),
        move_timer_(createGlobalTimer("DTAAOMPTarget::move_" + name_, timer_level_fine)),
        update_timer_(createGlobalTimer("DTAAOMPTarget::update_" + name_, timer_level_fine))

  {
    auto* coordinates_soa = dynamic_cast<const RealSpacePositionsOMPTarget*>(&target.getCoordinates());
    if (!coordinates_soa)
      throw std::runtime_error("Source particle set doesn't have OpenMP offload. Contact developers!");
    PRAGMA_OFFLOAD("omp target enter data map(to : this[:1])")
  }

  SoaDistanceTableAAOMPTarget()                                   = delete;
  SoaDistanceTableAAOMPTarget(const SoaDistanceTableAAOMPTarget&) = delete;
  ~SoaDistanceTableAAOMPTarget() { PRAGMA_OFFLOAD("omp target exit data map(delete : this[:1])") }

  const RealType* getMultiWalkerTempDataPtr() const override
  {
    return mw_mem_handle_.getResource().mw_new_old_dist_displ.data();
  }

  void createResource(ResourceCollection& collection) const override
  {
    auto resource_index = collection.addResource(std::make_unique<DTAAMultiWalkerMem>());
  }

  void acquireResource(ResourceCollection& collection, const RefVectorWithLeader<DistanceTable>& dt_list) const override
  {
    assert(this == &dt_list.getLeader());
    auto& dt_leader          = dt_list.getCastedLeader<SoaDistanceTableAAOMPTarget>();
    dt_leader.mw_mem_handle_ = collection.lendResource<DTAAMultiWalkerMem>();
    const size_t nw          = dt_list.size();
    const size_t stride_size = num_targets_padded_ * (D + 1);

    for (int iw = 0; iw < nw; iw++)
    {
      auto& dt = dt_list.getCastedElement<SoaDistanceTableAAOMPTarget>(iw);
      dt.temp_r_.free();
      dt.temp_dr_.free();
      dt.old_r_.free();
      dt.old_dr_.free();
    }

    auto& mw_new_old_dist_displ = dt_leader.mw_mem_handle_.getResource().mw_new_old_dist_displ;
    mw_new_old_dist_displ.resize(nw * 2 * stride_size);
    for (int iw = 0; iw < nw; iw++)
    {
      auto& dt = dt_list.getCastedElement<SoaDistanceTableAAOMPTarget>(iw);
      dt.temp_r_.attachReference(mw_new_old_dist_displ.data() + stride_size * iw, num_targets_padded_);
      dt.temp_dr_.attachReference(num_targets_, num_targets_padded_,
                                  mw_new_old_dist_displ.data() + stride_size * iw + num_targets_padded_);
      dt.old_r_.attachReference(mw_new_old_dist_displ.data() + stride_size * (iw + nw), num_targets_padded_);
      dt.old_dr_.attachReference(num_targets_, num_targets_padded_,
                                 mw_new_old_dist_displ.data() + stride_size * (iw + nw) + num_targets_padded_);
    }
  }

  void releaseResource(ResourceCollection& collection, const RefVectorWithLeader<DistanceTable>& dt_list) const override
  {
    collection.takebackResource(dt_list.getCastedLeader<SoaDistanceTableAAOMPTarget>().mw_mem_handle_);
    const size_t nw = dt_list.size();
    for (int iw = 0; iw < nw; iw++)
    {
      auto& dt = dt_list.getCastedElement<SoaDistanceTableAAOMPTarget>(iw);
      dt.temp_r_.free();
      dt.temp_dr_.free();
      dt.old_r_.free();
      dt.old_dr_.free();
    }
  }

  inline void evaluate(const DynamicCoordinates& coords) override
  {
    ScopedTimer local_timer(evaluate_timer_);
    if (num_targets_ != coords.size())
      resize(coords.size());

    constexpr T BigR = std::numeric_limits<T>::max();
    for (int iat = 1; iat < num_targets_; ++iat)
      DTD_BConds<T, D, SC>::computeDistances(coords.getOneParticlePos(iat), coords.getAllParticlePos(),
                                             distances_[iat].data(), displacements_[iat], 0, iat, iat);
  }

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

  void evalPair(const DynamicCoordinates& coords, IndexType iat, IndexType jat, RealType& r, PosType& dr) const override
  {
    assert(iat >= 0 && static_cast<size_t>(iat) < coords.size());
    assert(jat >= 0 && static_cast<size_t>(jat) < coords.size());
    struct SinglePointSoa
    {
      struct alignas(QMC_SIMD_ALIGNMENT) AlignedScalar
      {
        T val;
      };
      AlignedScalar data_[D];
      T* data(unsigned d) { return &data_[d].val; }
      const T* data(unsigned d) const { return &data_[d].val; }
    };
    const PosType pos_i = coords.getOneParticlePos(iat);
    const PosType pos_j = coords.getOneParticlePos(jat);
    SinglePointSoa r0_soa;
    SinglePointSoa dr_soa;
    for (unsigned d = 0; d < D; ++d)
      r0_soa.data_[d].val = pos_j[d];
    alignas(QMC_SIMD_ALIGNMENT) T r_buf[1];
    const int flip_ind = (jat < iat) ? 1 : 0;
    DTD_BConds<T, D, SC>::computeDistances(pos_i, r0_soa, r_buf, dr_soa, 0, 1, flip_ind);
    r = r_buf[0];
    for (unsigned d = 0; d < D; ++d)
      dr[d] = dr_soa.data_[d].val;
  }

  /** compute distances from particles in [range_begin, range_end) to all the particles.
   * Although [range_begin, range_end) and be any particle [0, num_sources), it is only necessary to compute
   * half of the table due to the symmetry of AA table. See note of the output data object mw_distances_subset
   * To keep resident memory minimal on the device, range_end - range_begin < num_particls_stored is required.
   */
  const RealType* mw_evalDistsInRange(const RefVectorWithLeader<DistanceTable>& dt_list,
                                      const RefVectorWithLeader<ParticleSet>& p_list,
                                      size_t range_begin,
                                      size_t range_end) const override
  {
    auto& dt_leader          = dt_list.getCastedLeader<SoaDistanceTableAAOMPTarget>();
    const size_t subset_size = range_end - range_begin;
    if (subset_size > dt_leader.num_particls_stored)
      throw std::runtime_error("not enough internal buffer");

    ScopedTimer local_timer(dt_leader.evaluate_timer_);

    DTAAMultiWalkerMem& mw_mem = dt_leader.mw_mem_handle_;
    auto& pset_leader          = p_list.getLeader();

    const size_t nw              = dt_list.size();
    const auto num_sources_local = dt_leader.num_targets_;
    const auto num_padded        = dt_leader.num_targets_padded_;
    mw_mem.mw_distances_subset.resize(nw * subset_size * num_padded);

    const int ChunkSizePerTeam = 512;
    const size_t num_teams     = (num_sources_local + ChunkSizePerTeam - 1) / ChunkSizePerTeam;

    auto& coordinates_leader = static_cast<const RealSpacePositionsOMPTarget&>(pset_leader.getCoordinates());

    auto* rsoa_dev_list_ptr = coordinates_leader.getMultiWalkerRSoADevicePtrs().data();
    auto* dist_ranged       = mw_mem.mw_distances_subset.data();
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
    return mw_mem.mw_distances_subset.data();
  }

  ///evaluate the temporary pair relations
  inline void move(const ParticleSet& P, const PosType& rnew, const IndexType iat, bool prepare_old) override
  {
    assert(num_targets_ > 0);
    ScopedTimer local_timer(move_timer_);

#if !defined(NDEBUG)
    old_prepared_elec_id_ = prepare_old ? iat : -1;
#endif
    temp_r_.attachReference(temp_r_mem_.data(), temp_r_mem_.size());
    temp_dr_.attachReference(temp_dr_mem_.size(), temp_dr_mem_.capacity(), temp_dr_mem_.data());

    assert((prepare_old && iat >= 0 && iat < num_targets_) || !prepare_old);
    DTD_BConds<T, D, SC>::computeDistances(rnew, P.getCoordinates().getAllParticlePos(), temp_r_.data(), temp_dr_, 0,
                                           num_targets_, iat);
    // set up old_r_ and old_dr_ for moves may get accepted.
    if (prepare_old)
    {
      old_r_.attachReference(old_r_mem_.data(), old_r_mem_.size());
      old_dr_.attachReference(old_dr_mem_.size(), old_dr_mem_.capacity(), old_dr_mem_.data());
      //recompute from scratch
      DTD_BConds<T, D, SC>::computeDistances(P.R[iat], P.getCoordinates().getAllParticlePos(), old_r_.data(), old_dr_,
                                             0, num_targets_, iat);
      old_r_[iat] = std::numeric_limits<T>::max(); //assign a big number
    }
  }

  /** evaluate the temporary pair relations when a move is proposed
   * this implementation is asynchronous and the synchronization is managed at ParticleSet.
   * Transferring results to host depends on DTModes::NEED_TEMP_DATA_ON_HOST.
   * If the temporary pair distance are consumed on the device directly, the device to host data transfer can be
   * skipped as an optimization.
   */
  void mw_move(const RefVectorWithLeader<DistanceTable>& dt_list,
               const RefVectorWithLeader<ParticleSet>& p_list,
               const std::vector<PosType>& rnew_list,
               const IndexType iat,
               bool prepare_old = true) const override
  {
    assert(this == &dt_list.getLeader());
    auto& dt_leader             = dt_list.getCastedLeader<SoaDistanceTableAAOMPTarget>();
    auto& pset_leader           = p_list.getLeader();
    DTAAMultiWalkerMem& mw_mem  = dt_leader.mw_mem_handle_;
    auto& mw_new_old_dist_displ = mw_mem.mw_new_old_dist_displ;
    const size_t nw             = dt_list.size();

    ScopedTimer local_timer(move_timer_);

    for (int iw = 0; iw < nw; iw++)
    {
      auto& dt = dt_list.getCastedElement<SoaDistanceTableAAOMPTarget>(iw);
#if !defined(NDEBUG)
      dt.old_prepared_elec_id_ = prepare_old ? iat : -1;
#endif
      assert(dt.num_targets_ > 0);
    }

    const int ChunkSizePerTeam = 512;
    const size_t num_teams     = (num_targets_ + ChunkSizePerTeam - 1) / ChunkSizePerTeam;

    auto& coordinates_leader = static_cast<const RealSpacePositionsOMPTarget&>(pset_leader.getCoordinates());

    const auto num_sources_local = num_targets_;
    const auto num_padded        = num_targets_padded_;
    auto* rsoa_dev_list_ptr      = coordinates_leader.getMultiWalkerRSoADevicePtrs().data();
    auto* r_dr_ptr               = mw_new_old_dist_displ.data();
    auto* new_pos_ptr            = coordinates_leader.getFusedNewPosBuffer().data();
    const size_t new_pos_stride  = coordinates_leader.getFusedNewPosBuffer().capacity();
    const size_t stride_size     = num_targets_padded_ * (D + 1);

    {
      ScopedTimer offload(offload_timer_);
      PRAGMA_OFFLOAD("omp target teams distribute collapse(2) num_teams(nw * num_teams) \
                          depend(out: r_dr_ptr[:mw_new_old_dist_displ.size()])")
      for (int iw = 0; iw < nw; ++iw)
        for (int team_id = 0; team_id < num_teams; team_id++)
        {
          auto* source_pos_ptr = rsoa_dev_list_ptr[iw];
          const size_t first   = ChunkSizePerTeam * team_id;
          const size_t last    = omptarget::min(first + ChunkSizePerTeam, num_sources_local);

          { // temp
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

          if (prepare_old)
          { // old
            auto* r_iw_ptr  = r_dr_ptr + (iw + nw) * stride_size;
            auto* dr_iw_ptr = r_dr_ptr + (iw + nw) * stride_size + num_padded;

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

    if (modes_ & DTModes::NEED_TEMP_DATA_ON_HOST)
    {
      PRAGMA_OFFLOAD("omp target update nowait depend(inout: r_dr_ptr[:mw_new_old_dist_displ.size()]) \
                      from(r_dr_ptr[:mw_new_old_dist_displ.size()])")
    }
  }

  /** After accepting the iat-th particle, update the iat-th row of distances_ and displacements_.
   * Upper triangle is not needed in the later computation and thus not updated
   */
  inline void update(IndexType iat) override
  {
    ScopedTimer local_timer(update_timer_);
    //update [0, iat) columns
    const int nupdate = iat;
    //copy row
    assert(nupdate <= temp_r_.size());
    std::copy_n(temp_r_.data(), nupdate, distances_[iat].data());
    for (int idim = 0; idim < D; ++idim)
      std::copy_n(temp_dr_.data(idim), nupdate, displacements_[iat].data(idim));
    //copy column
    for (size_t i = iat + 1; i < num_targets_; ++i)
    {
      distances_[i][iat]     = temp_r_[i];
      displacements_[i](iat) = -temp_dr_[i];
    }
  }

  void updatePartial(IndexType jat, bool from_temp) override
  {
    ScopedTimer local_timer(update_timer_);

    //update [0, jat)
    const int nupdate = jat;
    if (from_temp)
    {
      //copy row
      assert(nupdate <= temp_r_.size());
      std::copy_n(temp_r_.data(), nupdate, distances_[jat].data());
      for (int idim = 0; idim < D; ++idim)
        std::copy_n(temp_dr_.data(idim), nupdate, displacements_[jat].data(idim));
    }
    else
    {
      assert(old_prepared_elec_id_ == jat);
      //copy row
      assert(nupdate <= old_r_.size());
      std::copy_n(old_r_.data(), nupdate, distances_[jat].data());
      for (int idim = 0; idim < D; ++idim)
        std::copy_n(old_dr_.data(idim), nupdate, displacements_[jat].data(idim));
    }
  }

  void mw_updatePartial(const RefVectorWithLeader<DistanceTable>& dt_list,
                        IndexType jat,
                        const std::vector<bool>& from_temp) override
  {
    // if temp data on host is not updated by mw_move during p-by-p moves, there is no need to update distance table
    if (!(modes_ & DTModes::NEED_TEMP_DATA_ON_HOST))
      return;

    for (int iw = 0; iw < dt_list.size(); iw++)
      dt_list[iw].updatePartial(jat, from_temp[iw]);
  }

  void mw_finalizePbyP(const RefVectorWithLeader<DistanceTable>& dt_list,
                       const RefVectorWithLeader<ParticleSet>& p_list) const override
  {
    // if the distance table is not updated by mw_move during p-by-p, needs to recompute the whole table
    // before being used by Hamiltonian if requested
    if (!(modes_ & DTModes::NEED_TEMP_DATA_ON_HOST) && (modes_ & DTModes::NEED_FULL_TABLE_ON_HOST_AFTER_DONEPBYP))
      mw_evaluate(dt_list, p_list);
  }

  size_t get_num_particls_stored() const override { return num_particls_stored; }

  /// compute internal storage size
  size_t compute_size(int N) const
  {
    const size_t num_padded = getAlignedSize<T>(N);
    const size_t Alignment  = getAlignment<T>();
    return (num_padded * (2 * N - num_padded + 1) + (Alignment - 1) * num_padded) / 2;
  }

private:
  void resize(const size_t num_targets) override
  {
    num_targets_ = num_targets;
    // initialize memory containers and views
    const size_t total_size = compute_size(num_targets_);
    memory_pool_.resize(total_size * (1 + D));
    distances_.resize(num_targets_);
    displacements_.resize(num_targets_);
    for (int i = 0; i < num_targets_; ++i)
    {
      distances_[i].attachReference(memory_pool_.data() + compute_size(i), i);
      displacements_[i].attachReference(i, total_size, memory_pool_.data() + total_size + compute_size(i));
    }

    old_r_mem_.resize(num_targets_);
    old_dr_mem_.resize(num_targets_);
    temp_r_mem_.resize(num_targets_);
    temp_dr_mem_.resize(num_targets_);
  }

  ///number of targets with padding
  const size_t num_targets_padded_;
#if !defined(NDEBUG)
  /** set to particle id after move() with prepare_old = true. -1 means not prepared.
   * It is intended only for safety checks, not for codepath selection.
   */
  int old_prepared_elec_id_;
#endif
  /// timer for offload portion
  NewTimer& offload_timer_;
  /// timer for evaluate()
  NewTimer& evaluate_timer_;
  /// timer for move()
  NewTimer& move_timer_;
  /// timer for update()
  NewTimer& update_timer_;
  /// the particle count of the internal stored distances.
  const size_t num_particls_stored = 64;
};
} // namespace qmcplusplus
#endif

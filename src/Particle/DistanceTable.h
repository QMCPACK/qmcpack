//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Jaron T. Krogel, krogeljt@ornl.gov, Oak Ridge National Laboratory
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#ifndef QMCPLUSPLUS_DISTANCETABLEDATAIMPL_H
#define QMCPLUSPLUS_DISTANCETABLEDATAIMPL_H

#include "Particle/ParticleSet.h"
#include <limits>
#include "OhmmsPETE/OhmmsVector.h"
#include "OhmmsPETE/OhmmsMatrix.h"
#include "CPU/SIMD/aligned_allocator.hpp"
#include "OMPTarget/OffloadAlignedAllocators.hpp"
#include "OhmmsSoA/VectorSoaContainer.h"
#include "DTModes.h"

namespace qmcplusplus
{
class ResourceCollection;

/** @ingroup nnlist
 * @brief Abstract class to manage operations on pair data between two sets of particles
 * 'target' always refers to the set of particles being moved during random walking.
 * 'source' can be the same set of particles as 'target' or a different set of stationary particles.
 * This base class doesn't contain storage. It is intended for update/compute invoked by ParticleSet.
 * Derived AA/AB classes handle the actual storage and data access.
 */
class DistanceTable
{
public:
  static constexpr unsigned DIM = OHMMS_DIM;

  using IndexType           = QMCTraits::IndexType;
  using RealType            = QMCTraits::RealType;
  using PosType             = QMCTraits::PosType;
  using DistRow             = Vector<RealType, aligned_allocator<RealType>>;
  using DisplRow            = VectorSoaContainer<RealType, DIM>;
  using OffloadVector       = Vector<RealType, OffloadAllocator<RealType>>;
  using OffloadPinnedBuffer = Vector<char, OffloadPinnedAllocator<char>>;

protected:
  /// source particleset
  const ParticleSet& origin_;

  const size_t num_sources_;
  size_t num_targets_ = 0;

  ///name of the table
  const std::string name_;

  ///operation modes defined by DTModes
  DTModes modes_;

public:
  ///constructor using source and target ParticleSet
  DistanceTable(const ParticleSet& source, const std::string& target_name, DTModes modes)
      : origin_(source), num_sources_(source.getTotalNum()), name_(source.getName() + "_" + target_name), modes_(modes)
  {}

  /// copy constructor. deleted
  DistanceTable(const DistanceTable&) = delete;

  ///virutal destructor
  virtual ~DistanceTable() = default;

  ///get modes
  inline DTModes getModes() const { return modes_; }

  ///set modes
  inline void setModes(DTModes modes) { modes_ = modes; }

  ///return the name of table
  inline const std::string& getName() const { return name_; }

  ///returns the reference the origin particleset
  const ParticleSet& get_origin() const { return origin_; }

  ///returns the number of centers
  inline size_t centers() const { return origin_.getTotalNum(); }

  ///returns the number of centers
  inline size_t targets() const { return num_targets_; }

  ///returns the number of source particles
  inline size_t sources() const { return num_sources_; }

  /** evaluate the full Distance Table. Legacy API
   * @param P the target particle set
   */
  void evaluate(ParticleSet& P) { evaluate(P.getCoordinates()); }
  void mw_evaluate(const RefVectorWithLeader<DistanceTable>& dt_list,
                   const RefVectorWithLeader<ParticleSet>& p_list) const
  {
    RefVectorWithLeader<const DynamicCoordinates> coords_list(p_list.getLeader().getCoordinates());
    for (int iw = 0; iw < dt_list.size(); iw++)
      coords_list.push_back(p_list[iw].getCoordinates());
    mw_evaluate(dt_list, coords_list);
  }

  /** evaluate the full Distance Table.
   * @param coords the coordinates of target particles
   */
  virtual void evaluate(const DynamicCoordinates& coords) = 0;
  virtual void mw_evaluate(const RefVectorWithLeader<DistanceTable>& dt_list,
                           const RefVectorWithLeader<const DynamicCoordinates>& coords_list) const
  {
    for (int iw = 0; iw < dt_list.size(); iw++)
      dt_list[iw].evaluate(coords_list[iw]);
  }

  /** recompute multi walker internal data, recompute
   * @param dt_list the distance table batch
   * @param p_list the target particle set batch
   * @param recompute if true, must recompute. Otherwise, implementation dependent.
   */
  virtual void mw_recompute(const RefVectorWithLeader<DistanceTable>& dt_list,
                            const RefVectorWithLeader<ParticleSet>& p_list,
                            const std::vector<bool>& recompute) const
  {
    for (int iw = 0; iw < dt_list.size(); iw++)
      if (recompute[iw])
        dt_list[iw].evaluate(p_list[iw]);
  }

  /** evaluate the temporary pair relations when a move is proposed
   * @param P the target particle set
   * @param rnew proposed new position
   * @param iat the particle to be moved
   * @param prepare_old if true, prepare (temporary) old distances and displacements for using getOldDists and getOldDispls functions in acceptMove.
   *
   * Note: some distance table consumers (WaveFunctionComponent) have optimized code paths which require prepare_old = true for accepting a move.
   * Drivers/Hamiltonians know whether moves will be accepted or not and manage this flag when calling ParticleSet::makeMoveXXX functions.
   */
  virtual void move(const ParticleSet& P, const PosType& rnew, const IndexType iat, bool prepare_old = true) = 0;

  /** walker batched version of move. this function may be implemented asynchronously.
   * Additional synchroniziation for collecting results should be handled by the caller.
   * If DTModes::NEED_TEMP_DATA_ON_HOST, host data will be updated.
   * If no consumer requests data on the host, the transfer is skipped.
   */
  virtual void mw_move(const RefVectorWithLeader<DistanceTable>& dt_list,
                       const RefVectorWithLeader<ParticleSet>& p_list,
                       const std::vector<PosType>& rnew_list,
                       const IndexType iat,
                       bool prepare_old = true) const
  {
    for (int iw = 0; iw < dt_list.size(); iw++)
      dt_list[iw].move(p_list[iw], rnew_list[iw], iat, prepare_old);
  }

  /** update the distance table by the pair relations from the temporal position.
   *  Used when a move is accepted in regular mode.
   *  No-op for DistanceTableAA (which computes rows on the fly).
   * @param jat the particle with an accepted move
   */
  virtual void update(IndexType jat) = 0;

  /** fill partially the distance table by the pair relations from the temporary or old particle position.
   *  Used in forward mode when a move is accepted or rejected.
   *  No-op for DistanceTableAA.
   * @param jat the particle with an accepted or rejected move
   * @param from_temp if true, copy from temp. if false, copy from old
   */
  virtual void updatePartial(IndexType jat, bool from_temp)
  {
    if (from_temp)
      update(jat);
  }

  /** walker batched version of updatePartial.
   * If not DTModes::NEED_TEMP_DATA_ON_HOST, host data is not up-to-date and host distance table will not be updated.
   * No-op for DistanceTableAA.
   */
  virtual void mw_updatePartial(const RefVectorWithLeader<DistanceTable>& dt_list,
                                IndexType jat,
                                const std::vector<bool>& from_temp)
  {
    for (int iw = 0; iw < dt_list.size(); iw++)
      dt_list[iw].updatePartial(jat, from_temp[iw]);
  }

  /** finalize distance table calculation after particle-by-particle moves
   * if update() doesn't make the table up-to-date during p-by-p moves
   * finalizePbyP takes action to bring the table up-to-date
   */
  virtual void finalizePbyP(const ParticleSet& P) {}

  /** walker batched version of finalizePbyP
   * If not DTModes::NEED_TEMP_DATA_ON_HOST, host distance table data is not updated during p-by-p.
   * No-op for DistanceTableAA (which computes rows on the fly).
   */
  virtual void mw_finalizePbyP(const RefVectorWithLeader<DistanceTable>& dt_list,
                               const RefVectorWithLeader<ParticleSet>& p_list) const
  {
    for (int iw = 0; iw < dt_list.size(); iw++)
      dt_list[iw].finalizePbyP(p_list[iw]);
  }

  /** find the first nearest neighbor
   * @param iat source particle id
   * @param r distance
   * @param dr displacement
   * @param newpos if true, use the data in temp_r_ and temp_dr_ for the proposed move.
   *        if false, use the current particle positions (stored table for AB, evaluated on the fly for AA)
   * @return the id of the nearest particle, -1 not found
   */
  virtual int get_first_neighbor(IndexType iat, RealType& r, PosType& dr, bool newpos) const = 0;

  [[noreturn]] inline void print(std::ostream& os)
  {
    throw std::runtime_error("DistanceTable::print is not supported");
  }

  /// initialize a shared resource and hand it to a collection
  virtual void createResource(ResourceCollection& collection) const {}

  /// acquire a shared resource from a collection
  virtual void acquireResource(ResourceCollection& collection, const RefVectorWithLeader<DistanceTable>& dt_list) const
  {}

  /// return a shared resource to a collection
  virtual void releaseResource(ResourceCollection& collection, const RefVectorWithLeader<DistanceTable>& dt_list) const
  {}
};

/** AA type of DistanceTable. 'source' and 'target' are the same set of particles.
 * Full-table distances/displacements are not stored; consumers compute rows on the fly via evalRow().
 */
class DistanceTableAA : public DistanceTable
{
protected:
  /// temp_r
  DistRow temp_r_;

  /// temp_dr
  DisplRow temp_dr_;

  /// old distances
  DistRow old_r_;

  /// old displacements
  DisplRow old_dr_;

public:
  ///constructor using source and target ParticleSet
  DistanceTableAA(const ParticleSet& target, DTModes modes) : DistanceTable(target, target.getName(), modes)
  {
    num_targets_ = num_sources_;
  }

  /** return the temporary distances when a move is proposed
   */
  const DistRow& getTempDists() const { return temp_r_; }

  /** return the temporary displacements when a move is proposed
   */
  const DisplRow& getTempDispls() const { return temp_dr_; }

  /** return old distances set up by move() for optimized distance table consumers
   */
  const DistRow& getOldDists() const { return old_r_; }

  /** return old displacements set up by move() for optimized distance table consumers
   */
  const DisplRow& getOldDispls() const { return old_dr_; }

  /** compute multi-walker new and old distances & displacements for moving particle iat into caller-provided buffer
   * @param p_list particle sets across walkers (must use DC_POS_OFFLOAD)
   * @param iat moving particle index
   * @param mw_new_old_dist_displ caller-owned offload output buffer, resized to at least 2 * nw * (DIM + 1) * num_padded
   *        with layout [2 (new, old)][nw][DIM + 1][num_padded]
   */
  virtual void mw_evalNewOldDists(const RefVectorWithLeader<ParticleSet>& p_list,
                                  IndexType iat,
                                  OffloadVector& mw_new_old_dist_displ) const = 0;

  /** compute multi-walker distances for target particles in [range_begin, range_end) into caller-provided buffer
   * @param dt_list distance tables across walkers
   * @param p_list particle sets across walkers
   * @param range_begin start of target particle range (inclusive)
   * @param range_end end of target particle range (exclusive)
   * @param mw_dist caller-owned offload output buffer, resized to at least nw * (range_end - range_begin) * num_padded
   */
  virtual void mw_evalDistsInRange(const RefVectorWithLeader<DistanceTable>& dt_list,
                                   const RefVectorWithLeader<ParticleSet>& p_list,
                                   size_t range_begin,
                                   size_t range_end,
                                   OffloadVector& mw_dist) const = 0;

  /** compute a row of distances and displacements for particle iat against [first, last)
   * @param coords particle coordinates
   * @param iat reference particle index
   * @param r caller-owned output distances (must have size >= last)
   * @param dr caller-owned output displacements (must have size >= last)
   * @param first start of target particle range (inclusive)
   * @param last end of target particle range (exclusive)
   *
   * Thread-safe when each thread supplies its own r and dr buffers.
   * Displacement convention: dr[j] = r_j - r_iat (minimum image).
   */
  virtual void evalRow(const DynamicCoordinates& coords,
                       IndexType iat,
                       DistRow& r,
                       DisplRow& dr,
                       IndexType first,
                       IndexType last) const = 0;

  /// convenience overload accepting ParticleSet
  void evalRow(const ParticleSet& P, IndexType iat, DistRow& r, DisplRow& dr, IndexType first, IndexType last) const
  {
    evalRow(P.getCoordinates(), iat, r, dr, first, last);
  }

  int get_first_neighbor(IndexType iat, RealType& r, PosType& dr, bool newpos) const final
  {
    const size_t n = origin_.getTotalNum();
    //ensure there are neighbors
    assert(n > 1);
    RealType min_dist = std::numeric_limits<RealType>::max();
    int index         = -1;
    if (newpos)
    {
      assert(temp_r_.size() == n);
      for (int jat = 0; jat < static_cast<int>(n); ++jat)
        if (temp_r_[jat] < min_dist && jat != iat)
        {
          min_dist = temp_r_[jat];
          index    = jat;
        }
      assert(index >= 0);
      dr = temp_dr_[index];
    }
    else
    {
      DistRow row_r(n);
      DisplRow row_dr(n);
      evalRow(origin_.getCoordinates(), iat, row_r, row_dr, 0, static_cast<IndexType>(n));
      for (int jat = 0; jat < static_cast<int>(n); ++jat)
        if (row_r[jat] < min_dist && jat != iat)
        {
          min_dist = row_r[jat];
          index    = jat;
        }
      assert(index != iat && index >= 0);
      dr = row_dr[index];
    }
    r = min_dist;
    return index;
  }
};

/** AB type of DistanceTable containing storage. 'source' and 'target' are different sets of particles. */
class DistanceTableAB : public DistanceTable
{
private:
  /// resize based on number of target particles
  virtual void resize(const size_t num_targets) = 0;

protected:
  /** distances_[num_targets_][num_sources_], [i][3][j] = |r_A2[j] - r_A1[i]|
   *  Note: Derived classes decide if it is a memory view or the actual storage
   */
  std::vector<DistRow> distances_;

  /** displacements_[num_targets_][3][num_sources_], [i][3][j] = r_A2[j] - r_A1[i]
   *  Note: Derived classes decide if it is a memory view or the actual storage
   */
  std::vector<DisplRow> displacements_;

  /// temp_r
  DistRow temp_r_;

  /// temp_dr
  DisplRow temp_dr_;

public:
  ///constructor using source and target ParticleSet
  DistanceTableAB(const ParticleSet& source, const std::string& target_name, DTModes modes)
      : DistanceTable(source, target_name, modes)
  {}

  /** return full table distances
   */
  const std::vector<DistRow>& getDistances() const { return distances_; }

  /** return full table displacements
   */
  const std::vector<DisplRow>& getDisplacements() const { return displacements_; }

  /** return a row of distances for a given target particle
   */
  const DistRow& getDistRow(int iel) const { return distances_[iel]; }

  /** return a row of displacements for a given target particle
   */
  const DisplRow& getDisplRow(int iel) const { return displacements_[iel]; }

  /** return the temporary distances when a move is proposed
   */
  const DistRow& getTempDists() const { return temp_r_; }

  /** return the temporary displacements when a move is proposed
   */
  const DisplRow& getTempDispls() const { return temp_dr_; }

  int get_first_neighbor(IndexType iat, RealType& r, PosType& dr, bool newpos) const final
  {
    RealType min_dist = std::numeric_limits<RealType>::max();
    int index         = -1;
    if (newpos)
    {
      for (int jat = 0; jat < num_sources_; ++jat)
        if (temp_r_[jat] < min_dist)
        {
          min_dist = temp_r_[jat];
          index    = jat;
        }
      if (index >= 0)
      {
        r  = min_dist;
        dr = temp_dr_[index];
      }
    }
    else
    {
      for (int jat = 0; jat < num_sources_; ++jat)
        if (distances_[iat][jat] < min_dist)
        {
          min_dist = distances_[iat][jat];
          index    = jat;
        }
      if (index >= 0)
      {
        r  = min_dist;
        dr = displacements_[iat][index];
      }
    }
    assert(index >= 0 && index < num_sources_);
    return index;
  }

  /// return multi-walker full (all pairs) distance table data pointer
  [[noreturn]] virtual const RealType* getMultiWalkerDataPtr() const
  {
    throw std::runtime_error(name_ + " multi walker data pointer not supported");
  }

  /// return stride of per target pctl data. full table data = stride * num of target particles
  [[noreturn]] virtual size_t getPerTargetPctlStrideSize() const
  {
    throw std::runtime_error(name_ + " getPerTargetPctlStrideSize not supported");
  }

  /** compute multi-walker distances from source particles to target coordinates into caller-provided buffer
   * @param dt_list distance tables across walkers (source particle sets must use DC_POS_OFFLOAD)
   * @param coords_list target particle coordinates across walkers
   * @param mw_dist caller-owned offload output buffer, resized to at least total_targets * num_padded
   *        with layout [total_targets][num_padded] where targets are flattened across walkers
   * @param offload_input caller-owned offload pinned scratch buffer for packed H2D inputs
   */
  [[noreturn]] virtual void mw_evalDists(const RefVectorWithLeader<const DistanceTableAB>& dt_list,
                                         const RefVectorWithLeader<const DynamicCoordinates>& coords_list,
                                         OffloadVector& mw_dist,
                                         OffloadPinnedBuffer& offload_input) const
  {
    throw std::runtime_error(name_ + " mw_evalDists not supported");
  }
};
} // namespace qmcplusplus
#endif

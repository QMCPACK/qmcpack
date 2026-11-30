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
#ifndef QMCPLUSPLUS_DTDIMPL_AA_H
#define QMCPLUSPLUS_DTDIMPL_AA_H

#include "Lattice/ParticleBConds3DSoa.h"
#include "DistanceTable.h"

namespace qmcplusplus
{
/**@ingroup nnlist
 * @brief A derived classe from DistacneTableData, specialized for dense case
 */
template<typename T, unsigned D, int SC>
struct SoaDistanceTableAA : public DTD_BConds<T, D, SC>, public DistanceTableAA
{
  SoaDistanceTableAA(const ParticleSet& target)
      : DTD_BConds<T, D, SC>(target.getLattice()),
        DistanceTableAA(target, DTModes::ALL_OFF),
        move_timer_(createGlobalTimer("DTAA::move_" + name_, timer_level_fine))
  {}

  SoaDistanceTableAA()                          = delete;
  SoaDistanceTableAA(const SoaDistanceTableAA&) = delete;
  ~SoaDistanceTableAA() override {}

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

  ///evaluate the temporary pair relations
  inline void move(const ParticleSet& P, const PosType& rnew, const IndexType iat, bool prepare_old) override
  {
    assert(num_targets_ > 0);
    ScopedTimer local_timer(move_timer_);

    DTD_BConds<T, D, SC>::computeDistances(rnew, P.getCoordinates().getAllParticlePos(), temp_r_.data(), temp_dr_, 0,
                                           num_targets_, iat);
    // set up old_r_ and old_dr_ for moves may get accepted.
    if (prepare_old)
    {
      //recompute from scratch
      DTD_BConds<T, D, SC>::computeDistances(P.R[iat], P.getCoordinates().getAllParticlePos(), old_r_.data(), old_dr_,
                                             0, num_targets_, iat);
      old_r_[iat] = std::numeric_limits<T>::max(); //assign a big number
    }
  }

  inline void update(IndexType iat) override {}

  void updatePartial(IndexType jat, bool from_temp) override {}

private:
  void resize(const size_t num_targets) override
  {
    num_targets_ = num_targets;
    old_r_.resize(num_targets_);
    old_dr_.resize(num_targets_);
    temp_r_.resize(num_targets_);
    temp_dr_.resize(num_targets_);
  }

  /// timer for move()
  NewTimer& move_timer_;
};
} // namespace qmcplusplus
#endif

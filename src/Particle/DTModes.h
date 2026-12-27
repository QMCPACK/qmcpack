//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2021 QMCPACK developers.
//
// File developed by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//////////////////////////////////////////////////////////////////////////////////////


#ifndef QMCPLUSPLUS_DTMODES_H
#define QMCPLUSPLUS_DTMODES_H

#include <cstdint>

namespace qmcplusplus
{
enum class DTModes : uint_fast8_t
{
  ALL_OFF = 0x0,
  /** whether full table needs to be ready at anytime or not during PbyP (DistanceTableAB only)
   * When unset, ParticleSet::loadWalker skips full-table evaluation and row iat is populated on demand
   * during PbyP moves (in DistanceTableAB::move when prepare_old is true).
   * DT consumers should know if the full table is needed at anytime and request via addTable.
   */
  NEED_FULL_TABLE_ANYTIME = 0x1,
  /** For distance tables of virtual particle (VP) sets constructed based on this table, whether full table is needed on host.
   * VirtualParticleSet::mw_makeMoves skips host table evaluation when this flag is not set.
   */
  NEED_VP_FULL_TABLE_ON_HOST = 0x2,
  /** whether temporary data set on the host is updated or not when a move is proposed.
   * Only request this when host temporary pair data is needed by a consumer.
   * This flag affects mw_move in DistanceTableAA.
   */
  NEED_TEMP_DATA_ON_HOST = 0x4,
};

constexpr bool operator&(DTModes x, DTModes y)
{
  return (static_cast<uint_fast8_t>(x) & static_cast<uint_fast8_t>(y)) != 0x0;
}

constexpr DTModes operator|(DTModes x, DTModes y)
{
  return static_cast<DTModes>(static_cast<uint_fast8_t>(x) | static_cast<uint_fast8_t>(y));
}

constexpr DTModes operator~(DTModes x) { return static_cast<DTModes>(~static_cast<uint_fast8_t>(x)); }

inline DTModes& operator|=(DTModes& x, DTModes y)
{
  x = x | y;
  return x;
}
} // namespace qmcplusplus
#endif

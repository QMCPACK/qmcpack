//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by:  Mark Dewing, markdewing@gmail.com, University of Illinois at Urbana-Champaign
//
// File created by: Mark Dewing, markdewing@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_test_macros.hpp>
#include "Utilities/for_testing/Catch2Approx.h"

#include <vector>
#include <iostream>
#include "ParticleSet.h"
#include "Lattice/ParticleBConds3DSoa.h"
#include "SoaDistanceTableAA.h"

namespace qmcplusplus
{
TEST_CASE("SoaDistanceTableAA evalRow", "[distance_table]")
{
  const SimulationCell simulation_cell;
  ParticleSet elec(simulation_cell);

  elec.setName("e");
  elec.create({6, 4});
  for (int i = 0; i < elec.getTotalNum(); ++i)
    elec.R[i] = {static_cast<ParticleSet::RealType>(i), 0.0, 0.0};
  elec.update();

  // using open BC
  SoaDistanceTableAA<OHMMS_PRECISION, OHMMS_DIM, SUPERCELL_OPEN + SOA_OFFSET> dt_ee(elec);

  DistanceTable::DistRow dist(elec.getTotalNum());
  DistanceTable::DisplRow displ(elec.getTotalNum());
  for (int i = 1; i < elec.getTotalNum(); ++i)
  {
    dt_ee.evalRow(elec, i, dist, displ, 0, i);
    for (int j = 0; j < i; ++j)
    {
      CHECK(dist[j] == Approx(static_cast<double>(i - j)));
      CHECK(displ[j][0] == Approx(static_cast<double>(j - i)));
    }
  }
}
} // namespace qmcplusplus

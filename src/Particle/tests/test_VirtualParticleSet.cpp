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

#include <MinimalParticlePool.h>
#include "Particle/VirtualParticleSet.h"
#include "QMCHamiltonians/NLPPJob.h"
#include "ResourceCollection.h"
#include "DistanceTable.h"

namespace qmcplusplus
{
TEST_CASE("VirtualParticleSet", "[particle]")
{
  auto pset_pool = MinimalParticlePool::make_NiO_a4(*OHMMS::Controller);

  auto& ions  = *pset_pool.getParticleSet("i");
  auto& elecs = *pset_pool.getParticleSet("e");

  elecs.R[0] = {1, 2, 3};
  elecs.R[1] = {2, 1, 3};
  elecs.R[2] = {3, 1, 2};
  elecs.R[3] = {3, 2, 1};

  ions.addTable(ions);
  ions.update();
  elecs.addTable(ions);
  elecs.addTable(elecs);
  elecs.update();


  ParticleSet elecs_clone(elecs);
  elecs_clone.update();

  VirtualParticleSet vp_Ni(elecs);
  VirtualParticleSet vp_O(elecs);

  VirtualParticleSet vp_Ni_clone(elecs_clone);
  VirtualParticleSet vp_O_clone(elecs_clone);

  vp_Ni_clone.makeMoves(elecs_clone, 3, {{0.1, 0.2, 0.3}, {0.2, 0.1, 0.3}, {0.3, 0.1, 0.2}});
  const DistanceTableAB& dt_vp_ion = vp_Ni_clone.getDistTableAB(0);
  CHECK(Approx(dt_vp_ion.getDistances()[2][1]) == 2.5020600118);

  // two walkers form a workgroup.
  // One electron of the first walker gets inside O sphere and one electron of the other gets inside Ni sphere.
  RefVectorWithLeader<VirtualParticleSet> vp_list(vp_Ni, {vp_O, vp_Ni_clone});
  ResourceCollection collection{"NLPPcollection"};
  vp_Ni.createResource(collection);

  {
    ResourceCollectionTeamLock<VirtualParticleSet> vp_res_lock(collection, vp_list);
  }

  vp_Ni_clone.makeMoves(elecs_clone, 3, {{0.1, 0.2, 0.3}, {0.3, 0.1, 0.2}, {0.2, 0.1, 0.3}});
  CHECK(Approx(vp_Ni_clone.R[2][0]) == 3.2);
  CHECK(Approx(vp_Ni_clone.R[2][1]) == 2.1);
  CHECK(Approx(vp_Ni_clone.R[2][2]) == 1.3);

  REQUIRE(dt_vp_ion.getDistances().size() == 3);
  CHECK(Approx(dt_vp_ion.getDistances()[2][1]) == 2.5784519198);
}

TEST_CASE("VirtualParticleSet mw_makeMoves selective host evaluation and extractCoordsRefList", "[particle]")
{
  const SimulationCell simulation_cell;
  ParticleSet ions(simulation_cell, DynamicCoordinateKind::DC_POS_OFFLOAD);
  ions.setName("i");
  ions.create({2});
  ions.R[0] = {0.0, 0.0, 0.0};
  ions.R[1] = {1.5, -0.5, 0.8};
  ions.update();

  ParticleSet elecs0(simulation_cell, DynamicCoordinateKind::DC_POS_OFFLOAD);
  elecs0.setName("e");
  elecs0.setSpinor(true);
  elecs0.create({3});
  elecs0.R[0]     = {0.2, 0.3, 0.4};
  elecs0.R[1]     = {-0.6, 1.1, 0.2};
  elecs0.R[2]     = {1.2, 0.4, -0.9};
  elecs0.spins[0] = 0.1;
  elecs0.spins[1] = 0.2;
  elecs0.spins[2] = 0.3;

  // Table 0 (ions): host VP table requested; Table 1 (elecs): host VP table NOT requested
  const int ei_tid = elecs0.addTable(ions, DTModes::NEED_VP_FULL_TABLE_ON_HOST);
  const int ee_tid = elecs0.addTable(elecs0, DTModes::ALL_OFF);
  elecs0.update();

  ParticleSet elecs1(elecs0);
  elecs1.R[1] = {0.7, -0.3, 1.2};
  elecs1.update();

  VirtualParticleSet vp0(elecs0), vp1(elecs1);
  RefVectorWithLeader<VirtualParticleSet> vp_list(vp0, {vp0, vp1});
  RefVectorWithLeader<const VirtualParticleSet> const_vp_list(vp0, {vp0, vp1});
  RefVectorWithLeader<ParticleSet> refp_list(elecs0, {elecs0, elecs1});

  ResourceCollection vp_res("test_vp_selective_res");
  vp0.createResource(vp_res);
  ResourceCollectionTeamLock<VirtualParticleSet> vp_lock(vp_res, vp_list);

  using PosType  = ParticleSet::SingleParticlePos;
  using RealType = ParticleSet::RealType;
  const std::vector<PosType> deltaV0{{0.1, 0.2, -0.1}, {-0.2, 0.3, 0.4}, {0.5, -0.1, 0.2}};
  const std::vector<PosType> deltaV1{{0.3, -0.2, 0.1}, {0.0, 0.4, -0.3}};
  const std::vector<RealType> deltaS0{0.05, -0.1, 0.2};
  const std::vector<RealType> deltaS1{-0.05, 0.15};
  const NLPPJob<RealType> job0(0, 0, 0.0, PosType(0));
  const NLPPJob<RealType> job1(1, 2, 0.0, PosType(0));

  // Reference single-walker VP moves (always evaluate all tables on host)
  VirtualParticleSet vp0_ref(elecs0), vp1_ref(elecs1);
  vp0_ref.makeMovesWithSpin(elecs0, job0.electron_id, deltaV0, deltaS0, false, job0.ion_id);
  vp1_ref.makeMovesWithSpin(elecs1, job1.electron_id, deltaV1, deltaS1, false, job1.ion_id);

  // Test mw_makeMoves
  VirtualParticleSet::mw_makeMoves(vp_list, refp_list, {deltaV0, deltaV1}, {job0, job1}, false);

  // Host table evaluated for NEED_VP_FULL_TABLE_ON_HOST (ei_tid)
  REQUIRE(vp0.getDistTableAB(ei_tid).targets() == deltaV0.size());
  REQUIRE(vp1.getDistTableAB(ei_tid).targets() == deltaV1.size());
  for (size_t k = 0; k < deltaV0.size(); ++k)
    for (size_t j = 0; j < ions.getTotalNum(); ++j)
      CHECK(vp0.getDistTableAB(ei_tid).getDistRow(k)[j] == Approx(vp0_ref.getDistTableAB(ei_tid).getDistRow(k)[j]));
  for (size_t k = 0; k < deltaV1.size(); ++k)
    for (size_t j = 0; j < ions.getTotalNum(); ++j)
      CHECK(vp1.getDistTableAB(ei_tid).getDistRow(k)[j] == Approx(vp1_ref.getDistTableAB(ei_tid).getDistRow(k)[j]));

  // Host table skipped when NEED_VP_FULL_TABLE_ON_HOST is unset (ee_tid)
  CHECK(vp0.getDistTableAB(ee_tid).targets() == 0);
  CHECK(vp1.getDistTableAB(ee_tid).targets() == 0);
  CHECK(vp0.getDistTableAB(ee_tid).getDistances().empty());
  CHECK(vp1.getDistTableAB(ee_tid).getDistances().empty());

  // extractCoordsRefList exposes updated VP coordinates and works with mw_evalDists
  const auto coords_list = VirtualParticleSet::extractCoordsRefList(const_vp_list);
  REQUIRE(coords_list.size() == 2);
  REQUIRE(coords_list[0].size() == deltaV0.size());
  REQUIRE(coords_list[1].size() == deltaV1.size());
  for (size_t k = 0; k < deltaV0.size(); ++k)
    for (int d = 0; d < OHMMS_DIM; ++d)
      CHECK(coords_list[0].getOneParticlePos(k)[d] == Approx(vp0_ref.R[k][d]));

  const auto ee_dt_list = VirtualParticleSet::extractDTRefList(const_vp_list, ee_tid);
  DistanceTable::OffloadVector mw_dist;
  DistanceTable::OffloadPinnedBuffer offload_input;
  ee_dt_list.getLeader().mw_evalDists(ee_dt_list, coords_list, mw_dist, offload_input);
  mw_dist.updateFrom();
  const size_t n_padded = getAlignedSize<RealType>(elecs0.getTotalNum());
  for (size_t k = 0; k < deltaV0.size(); ++k)
    for (size_t j = 0; j < elecs0.getTotalNum(); ++j)
      CHECK(mw_dist[k * n_padded + j] == Approx(vp0_ref.getDistTableAB(ee_tid).getDistRow(k)[j]));
  for (size_t k = 0; k < deltaV1.size(); ++k)
    for (size_t j = 0; j < elecs1.getTotalNum(); ++j)
      CHECK(mw_dist[(deltaV0.size() + k) * n_padded + j] == Approx(vp1_ref.getDistTableAB(ee_tid).getDistRow(k)[j]));

  // Test mw_makeMovesWithSpin preserves selective host evaluation and updates spins
  VirtualParticleSet::mw_makeMovesWithSpin(vp_list, refp_list, {deltaV0, deltaV1}, {deltaS0, deltaS1}, {job0, job1},
                                           false);
  CHECK(vp0.getDistTableAB(ee_tid).targets() == 0);
  CHECK(vp1.getDistTableAB(ee_tid).targets() == 0);
  for (size_t k = 0; k < deltaV0.size(); ++k)
    CHECK(vp0.spins[k] == Approx(vp0_ref.spins[k]));
  for (size_t k = 0; k < deltaV1.size(); ++k)
    CHECK(vp1.spins[k] == Approx(vp1_ref.spins[k]));
}
} // namespace qmcplusplus

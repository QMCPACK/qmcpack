//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2019 and QMCPACK developers.
//
// File developed by: Yubo "Paul" Yang, yubo.paul.yang@gmail.com, University of Illinois Urbana-Champaign
//
// File created by: Yubo "Paul" Yang, yubo.paul.yang@gmail.com, University of Illinois Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_test_macros.hpp>
#include "Utilities/for_testing/Catch2Approx.h"

#include <vector>
#include <complex>
#include "ParticleSet.h"
#include "ResourceCollection.h"
#include "LongRange/StructFact.h"

namespace qmcplusplus
{
/** evalaute bare Coulomb in 3D using LRHandlerTemp
 */
TEST_CASE("StructFact", "[lrhandler]")
{
  Lattice lattice;
  lattice.BoxBConds     = true;
  lattice.LR_dim_cutoff = 30.;
  lattice.R.diagonal(5.0);
  lattice.reset();
  CHECK(Approx(lattice.Volume) == 125);
  lattice.SetLRCutoffs(lattice.Rv);
  lattice.printCutoffs(app_log());
  CHECK(Approx(lattice.LR_rc) == 2.5);
  CHECK(Approx(lattice.LR_kc) == 12);

  lattice.LR_dim_cutoff = 125;
  const SimulationCell simulation_cell(lattice);
  ParticleSet ref(simulation_cell); // handler needs ref.getSimulationCell().getKLists()

  SpeciesSet& tspecies = ref.getSpeciesSet();
  tspecies.addSpecies("u");
  tspecies.addSpecies("d");

  ref.create({3, 1});
  ref.R[0] = {0.0, 1.0, 2.0};
  ref.R[1] = {1.0, 0.2, 3.0};
  ref.R[2] = {0.3, 4.0, 1.4};
  ref.R[3] = {3.2, 4.7, 0.7};

  ref.update();
  REQUIRE(simulation_cell.getKLists().getNumK() == 263786);
  StructFact sk(simulation_cell.getKLists());
  sk.updateAllPart(ref);

  CHECK(sk.rhok_r.rows() == ref.groups());
  CHECK(sk.rhok_i.rows() == ref.groups());
  CHECK(sk.rhok_r.cols() == simulation_cell.getKLists().getNumK());
  CHECK(sk.rhok_i.cols() == simulation_cell.getKLists().getNumK());

  std::vector<std::complex<double>> rhok_sum_ref{-125.80618630936, 68.199075127271};

  for (int i = 0; i < ref.groups(); i++)
  {
    std::complex<QMCTraits::FullPrecRealType> rhok_sum;
    for (int ik = 0; ik < simulation_cell.getKLists().getNumK(); ik++)
      rhok_sum += std::complex<QMCTraits::FullPrecRealType>(sk.rhok_r[i][ik], sk.rhok_i[i][ik]);

    //app_log() << std::setprecision(14) << rhok_sum << std::endl;
    CHECK(ComplexApprox(rhok_sum).epsilon(5e-5) == rhok_sum_ref[i]);
  }
}

TEST_CASE("StructFact mw_updateAllPart offload", "[lrhandler]")
{
  Lattice lattice;
  lattice.BoxBConds     = true;
  lattice.LR_dim_cutoff = 30.0;
  lattice.R.diagonal(5.0);
  lattice.reset();
  lattice.SetLRCutoffs(lattice.Rv);

  const SimulationCell simulation_cell(lattice);
  const int nk = simulation_cell.getKLists().getNumK();
  REQUIRE(nk > 512); // exercise multiple kblock_size=512 blocks

  auto make_pset = [&](DynamicCoordinateKind kind, const std::vector<ParticleSet::SingleParticlePos>& positions) {
    ParticleSet p(simulation_cell, kind);
    SpeciesSet& tspecies = p.getSpeciesSet();
    tspecies.addSpecies("u");
    tspecies.addSpecies("d");
    p.create({3, 1});
    for (size_t i = 0; i < positions.size(); ++i)
      p.R[i] = positions[i];
    p.createSK();
    p.update();
    return p;
  };

  const std::vector<ParticleSet::SingleParticlePos> init_pos0 = {
      {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, {2.0, 2.0, 2.0}, {3.0, 3.0, 3.0}};
  const std::vector<ParticleSet::SingleParticlePos> init_pos1 = {
      {0.5, 0.5, 0.5}, {1.5, 1.5, 1.5}, {2.5, 2.5, 2.5}, {3.5, 3.5, 3.5}};

  const std::vector<ParticleSet::SingleParticlePos> new_pos0 = {
      {0.0, 1.0, 2.0}, {1.0, 0.2, 3.0}, {0.3, 4.0, 1.4}, {3.2, 4.7, 0.7}};
  const std::vector<ParticleSet::SingleParticlePos> new_pos1 = {
      {4.1, 0.4, 2.3}, {1.7, 3.5, 0.8}, {2.9, 1.1, 4.2}, {0.6, 2.8, 3.9}};

  // Reference walkers on CPU (DC_POS)
  ParticleSet ref0 = make_pset(DynamicCoordinateKind::DC_POS, new_pos0);
  ParticleSet ref1 = make_pset(DynamicCoordinateKind::DC_POS, new_pos1);

  // Offload walkers (DC_POS_OFFLOAD)
  ParticleSet p0 = make_pset(DynamicCoordinateKind::DC_POS_OFFLOAD, init_pos0);
  ParticleSet p1 = make_pset(DynamicCoordinateKind::DC_POS_OFFLOAD, init_pos1);

  RefVectorWithLeader<ParticleSet> p_list(p0, {p0, p1});
  ResourceCollection pset_res("test_sk_offload_res");
  p0.createResource(pset_res);
  ResourceCollectionTeamLock<ParticleSet> pset_res_lock(pset_res, p_list);

  // Move to new positions without updating SK, then trigger mw_updateAllPart via mw_donePbyP
  for (size_t i = 0; i < new_pos0.size(); ++i)
  {
    p0.R[i] = new_pos0[i];
    p1.R[i] = new_pos1[i];
  }
  ParticleSet::mw_update(p_list, true);
  ParticleSet::mw_donePbyP(p_list);

  const std::array<const ParticleSet*, 2> refs = {&ref0, &ref1};
  for (size_t iw = 0; iw < 2; ++iw)
  {
    const StructFact& sk_got = p_list[iw].getSK();
    const StructFact& sk_ref = refs[iw]->getSK();
    REQUIRE(sk_got.rhok_r.rows() == sk_ref.rhok_r.rows());
    REQUIRE(sk_got.rhok_r.cols() == nk);
    for (int s = 0; s < sk_ref.rhok_r.rows(); ++s)
      for (int ik = 0; ik < nk; ++ik)
      {
        CHECK(sk_got.rhok_r[s][ik] == Approx(sk_ref.rhok_r[s][ik]));
        CHECK(sk_got.rhok_i[s][ik] == Approx(sk_ref.rhok_i[s][ik]));
      }
  }
}

TEST_CASE("StructFact multi-block particles", "[lrhandler]")
{
  Lattice lattice;
  lattice.BoxBConds     = true;
  lattice.LR_dim_cutoff = 15.0;
  lattice.R.diagonal(5.0);
  lattice.reset();
  lattice.SetLRCutoffs(lattice.Rv);

  const SimulationCell simulation_cell(lattice);
  const auto& klists = simulation_cell.getKLists();
  const int nk       = klists.getNumK();
  const auto& kpts   = klists.getKptsCart();

  ParticleSet p(simulation_cell);
  SpeciesSet& tspecies = p.getSpeciesSet();
  tspecies.addSpecies("u");
  tspecies.addSpecies("d");
  // Exceed block_size = 128 in both species to cover multi-block + remainder
  p.create({140, 130});
  for (int i = 0; i < p.getTotalNum(); ++i)
    p.R[i] = {static_cast<QMCTraits::RealType>(std::fmod(0.37 * i, 5.0)),
              static_cast<QMCTraits::RealType>(std::fmod(0.73 * i + 0.2, 5.0)),
              static_cast<QMCTraits::RealType>(std::fmod(1.13 * i + 0.5, 5.0))};

  p.update();
  StructFact sk(klists);
  sk.updateAllPart(p);

  constexpr double tol      = std::is_same_v<QMCTraits::RealType, float> ? 1e-4 : 1e-10;
  const auto& group_offsets = p.get_group_offsets();
  for (int s = 0; s < p.groups(); ++s)
    for (int ik = 0; ik < nk; ++ik)
    {
      double ref_r = 0.0;
      double ref_i = 0.0;
      for (int ip = group_offsets[s]; ip < group_offsets[s + 1]; ++ip)
      {
        const double phase = dot(kpts[ik], p.R[ip]);
        ref_r += std::cos(phase);
        ref_i += std::sin(phase);
      }
      CHECK(sk.rhok_r[s][ik] == Approx(ref_r).margin(tol));
      CHECK(sk.rhok_i[s][ik] == Approx(ref_i).margin(tol));
    }
}

TEST_CASE("StructFact and PhaseFactors1D with nonzero twist", "[lrhandler]")
{
  Lattice lattice;
  lattice.BoxBConds     = true;
  lattice.LR_dim_cutoff = 15.0;
  lattice.R.diagonal(5.0);
  lattice.reset();
  lattice.SetLRCutoffs(lattice.Rv);

  const SimulationCell simulation_cell(lattice);
  const ParticleSet::SingleParticlePos twist{0.25, -0.3, 0.15};
  KContainer klists;
  klists.updateKLists(simulation_cell.getLRBox(), simulation_cell.getLRBox().LR_kc, 3, twist);

  ParticleSet p(simulation_cell);
  SpeciesSet& tspecies = p.getSpeciesSet();
  tspecies.addSpecies("u");
  tspecies.addSpecies("d");
  p.create({4, 3});
  for (int i = 0; i < p.getTotalNum(); ++i)
    p.R[i] = {static_cast<QMCTraits::RealType>(0.4 + 0.7 * i), static_cast<QMCTraits::RealType>(1.1 + 0.5 * i),
              static_cast<QMCTraits::RealType>(0.3 + 0.9 * i)};
  p.update();

  // Verify batched StructFact::updateAllPart with nonzero twist
  StructFact sk(klists);
  sk.updateAllPart(p);

  const auto& kpts_cart     = klists.getKptsCart();
  const auto& kpts          = klists.getKpts();
  const int nk              = klists.getNumK();
  constexpr double tol      = std::is_same_v<QMCTraits::RealType, float> ? 1e-4 : 1e-10;
  const auto& group_offsets = p.get_group_offsets();
  for (int s = 0; s < p.groups(); ++s)
    for (int ik = 0; ik < nk; ++ik)
    {
      double ref_r = 0.0;
      double ref_i = 0.0;
      for (int ip = group_offsets[s]; ip < group_offsets[s + 1]; ++ip)
      {
        const double phase = dot(kpts_cart[ik], p.R[ip]);
        ref_r += std::cos(phase);
        ref_i += std::sin(phase);
      }
      CHECK(sk.rhok_r[s][ik] == Approx(ref_r).margin(tol));
      CHECK(sk.rhok_i[s][ik] == Approx(ref_i).margin(tol));
    }

  // Verify batched PhaseFactors1D::evalBatch with nonzero twist
  PhaseFactors1D<QMCTraits::DIM, 64> phase1d(klists.getMMax(), klists.getTwist());
  const size_t nptcl = p.getTotalNum();
  phase1d.compute(p.getLRBox(), p.getCoordinates().getAllParticlePos(), 0, nptcl);
  std::vector<QMCTraits::RealType> cr(nptcl), ci(nptcl);
  for (int ik = 0; ik < nk; ++ik)
  {
    phase1d.evalBatch(kpts[ik], nptcl, cr.data(), ci.data());
    for (size_t ip = 0; ip < nptcl; ++ip)
    {
      const double phase = dot(kpts_cart[ik], p.R[ip]);
      CHECK(cr[ip] == Approx(std::cos(phase)).margin(tol));
      CHECK(ci[ip] == Approx(std::sin(phase)).margin(tol));
    }
  }
}

} // namespace qmcplusplus

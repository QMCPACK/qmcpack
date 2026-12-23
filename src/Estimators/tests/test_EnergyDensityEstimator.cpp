//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2025 QMCPACK developers.
//
// File developed by: Peter Doak, doakpw@ornl.gov, Oak Ridge National Lab
//
// File created by: Peter Doak, doakpw@ornl.gov, Oak Ridge National Lab
//////////////////////////////////////////////////////////////////////////////////////


#include "MockGoldWalkerElements.h"
#include <catch2/catch_test_macros.hpp>
#include "Utilities/for_testing/Catch2Approx.h"

#include "EnergyDensityEstimator.h"
#include <iostream>
#include "EstimatorTesting.h"
#include "EnergyDensityTest.h"
#include "PerParticleHamiltonianLogger.h"
#include "ValidEnergyDensityInput.h"
#include "Particle/Walker.h"
#include "Message/UniformCommunicateError.h"
#include <MinimalParticlePool.h>
#include <MinimalWaveFunctionPool.h>
#include <MinimalHamiltonianPool.h>
#include "Utilities/for_testing/NativeInitializerPrint.hpp"

constexpr bool generate_test_data = false;

namespace qmcplusplus
{

TEST_CASE("NEEnergyDensityEstimator::Constructor", "[estimators]")
{
  Communicate& comm(*OHMMS::Controller);

  ParticleSetPool particle_pool{MinimalParticlePool::make_diamondC_1x1x1(comm)};

  ParticleSet pset_elec{*(particle_pool.getParticleSet("e"))};
  ParticleSet pset_ions{*(particle_pool.getParticleSet("ion"))};

  pset_elec.R =
      ParticleSet::ParticlePos{{1.451870349, 1.381521229, 1.165202269}, {1.244515371, 1.382273176, 1.21105285},
                               {0.000459944, 1.329603408, 1.265030556}, {0.748660329, 1.63420622, 1.393637791},
                               {0.033228526, 1.391869137, 0.654413566}, {1.114198787, 1.654334594, 0.231075822},
                               {1.657151589, 0.883870516, 1.201243939}, {0.97317591, 1.245644974, 0.284564732}};

  Libxml2Document doc;
  using Input = testing::EnergyDensityInputs;
  REQUIRE(doc.parseFromString(Input::getXml(Input::valid::CELL)));
  xmlNodePtr node = doc.getRoot();
  EnergyDensityInput edein{node};
  {
    NEEnergyDensityEstimator e_den_est(edein, particle_pool.getPool());
    PooledData<QMCTraits::RealType> buffer;
    e_den_est.packData(buffer);
    REQUIRE(buffer.size() == e_den_est.getFullDataSize());
    CHECK(buffer[buffer.size() - 1] == Approx(0.0));
  }
}

TEST_CASE("NEEnergyDensityEstimator::spawnCrowdClone", "[estimators]")
{
  Communicate& comm(*OHMMS::Controller);

  ParticleSetPool particle_pool{MinimalParticlePool::make_diamondC_1x1x1(comm)};

  ParticleSet pset_elec{*(particle_pool.getParticleSet("e"))};
  ParticleSet pset_ions{*(particle_pool.getParticleSet("ion"))};

  pset_elec.R =
      ParticleSet::ParticlePos{{1.451870349, 1.381521229, 1.165202269}, {1.244515371, 1.382273176, 1.21105285},
                               {0.000459944, 1.329603408, 1.265030556}, {0.748660329, 1.63420622, 1.393637791},
                               {0.033228526, 1.391869137, 0.654413566}, {1.114198787, 1.654334594, 0.231075822},
                               {1.657151589, 0.883870516, 1.201243939}, {0.97317591, 1.245644974, 0.284564732}};

  Libxml2Document doc;
  using Input = testing::EnergyDensityInputs;
  REQUIRE(doc.parseFromString(Input::getXml(Input::valid::CELL)));
  xmlNodePtr node = doc.getRoot();
  EnergyDensityInput edein{node};
  {
    NEEnergyDensityEstimator original_e_den_est(edein, particle_pool.getPool());

    auto clone = original_e_den_est.spawnCrowdClone();
    REQUIRE(clone != nullptr);
    REQUIRE(clone.get() != &original_e_den_est);
    auto* clone_e_den_est = dynamic_cast<decltype(&original_e_den_est)>(clone.get());
    REQUIRE(clone_e_den_est != nullptr);

    PooledData<QMCTraits::RealType> buffer;
    clone_e_den_est->packData(buffer);
    REQUIRE(buffer.size() == clone_e_den_est->getFullDataSize());
    CHECK(buffer[buffer.size() - 1] == Approx(0.0));
  }
}

TEST_CASE("NEEnergyDensityEstimator::AccumulateIntegration", "[estimators]")
{
  Communicate& comm(*OHMMS::Controller);

#ifndef ENABLE_OFFLOAD
  testing::EnergyDensityTest eden_test(comm, 4 /*num_walkers*/, generate_test_data);
#else
  testing::EnergyDensityTest eden_test(comm, 4 /*num_walkers*/, &testing::makeGoldWalkerElementsWithEI,
                                       generate_test_data);
#endif
  auto ham_list    = eden_test.getHamList();
  auto& ham_leader = ham_list.getLeader();
  auto ham_lock    = ResourceCollectionTeamLock(eden_test.getHamRes(), ham_list);
  eden_test.getEnergyDensityEstimator().registerListeners(ham_leader);

  PerParticleHamiltonianLogger pph_logger({}, 0);
  pph_logger.registerListeners(ham_leader);

  auto pset_list = eden_test.getPSetList();
  auto pset_lock = ResourceCollectionTeamLock(eden_test.getPSetRes(), pset_list);

  pset_list[0].L[0] = 1.0;
  pset_list[1].L[1] = 1.0;
  pset_list[2].L[2] = 1.0;
  pset_list[3].L[3] = 1.0;

  ParticleSet::mw_update(pset_list);

  auto twf_list = eden_test.getTwfList();
  auto twf_lock = ResourceCollectionTeamLock(eden_test.getTwfRes(), twf_list);
  TrialWaveFunction::mw_evaluateLog(twf_list, pset_list);
  QMCHamiltonian::mw_evaluate(ham_list, twf_list, pset_list);

  hdf_archive hd;
  std::string test_file{"ede_test.hdf"};
  bool okay = hd.create(test_file);
  REQUIRE(okay);
  std::vector<ObservableHelper> h5desc;

  auto& e_den_est = eden_test.getEnergyDensityEstimator();
  e_den_est.registerOperatorEstimator(hd);

  StdRandom<double> rng;
  rng.init(101);

  e_den_est.accumulate(eden_test.getWalkerList(), pset_list, twf_list, ham_list, rng);
  auto spacegrids = e_den_est.getSpaceGrids();

  decltype(spacegrids)::value_type::type& grid = spacegrids[0];

  double summed_grid = 0;
  // grid memory layout is (W)eight (T) Kinetic (V) potential
  for (int i = 0; i < 16000; i++)
    summed_grid += *(grid.getDataVector().begin() + i * 3 + 2) + *(grid.getDataVector().begin() + i * 3 + 1);

  using namespace std::string_literals;
  auto expected_sum = pph_logger.sumOverSome({"local_potential"s, "kinetic_energy"s, "ion_potential"s});
  //Here we check the sum of logged energies against the total energy in the grid.
  CHECK(summed_grid == Approx(expected_sum));

  e_den_est.write(hd);

  PooledData<QMCTraits::RealType> buffer;
  e_den_est.packData(buffer);
  REQUIRE(buffer.size() == e_den_est.getFullDataSize());
  CHECK(buffer[buffer.size() - 1] == Approx(4.0));

  e_den_est.zero();
  buffer.clear();
  e_den_est.packData(buffer);
  CHECK(buffer[buffer.size() - 1] == Approx(0.0));
  app_log() << "wrote success\n";
}

TEST_CASE("NEEnergyDensityEstimator writes ion points separately from the grid", "[estimators]")
{
  Communicate& comm(*OHMMS::Controller);
  auto make_gold = [](Communicate& comm, RuntimeOptions options) {
    return testing::MockGoldWalkerElements(comm, options, MinimalWaveFunctionPool::make_diamondC_1x1x1,
                                          MinimalHamiltonianPool::makeHamWithEEEIII);
  };
  testing::EnergyDensityTest run(comm, 2, make_gold, false);
  const auto& gold = run.getGoldElements();

  using Input = testing::EnergyDensityInputs;
  std::string xml(Input::getXml(Input::valid::CELL));
  xml.insert(xml.find(" static="), " ion_points=\"yes\"");
  Libxml2Document doc;
  REQUIRE(doc.parseFromString(xml));
  const EnergyDensityInput input(doc.getRoot());
  NEEnergyDensityEstimator estimator(input, gold.particle_pool.getPool());
  auto crowd = estimator.spawnCrowdClone();

  REQUIRE(gold.pset_ions.getTotalNum() > 1);
  auto fewer_ions = std::make_unique<ParticleSet>(gold.pset_ions.getSimulationCell());
  fewer_ions->setName(gold.pset_ions.getName());
  fewer_ions->getSpeciesSet() = gold.pset_ions.getSpeciesSet();
  fewer_ions->create({1});
  fewer_ions->R[0] = gold.pset_ions.R[0];
  NEEnergyDensityEstimator::PSPool mismatched_pool;
  mismatched_pool.emplace("ion", std::move(fewer_ions));
  mismatched_pool.emplace("e", std::make_unique<ParticleSet>(gold.pset_elec));
  NEEnergyDensityEstimator mismatched_estimator(input, mismatched_pool);
  auto mismatched_crowd = mismatched_estimator.spawnCrowdClone();

  auto hams = run.getHamList();
  auto psets = run.getPSetList();
  auto wfns = run.getTwfList();
  auto walkers = run.getWalkerList();
  const ResourceCollectionTeamLock ham_lock(run.getHamRes(), hams);
  const ResourceCollectionTeamLock pset_lock(run.getPSetRes(), psets);
  const ResourceCollectionTeamLock wfn_lock(run.getTwfRes(), wfns);
  crowd->registerListeners(hams.getLeader());
  mismatched_crowd->registerListeners(hams.getLeader());
  PerParticleHamiltonianLogger logger({}, 0);
  logger.registerListeners(hams.getLeader());
  ParticleSet::mw_update(psets);
  TrialWaveFunction::mw_evaluateLog(wfns, psets);
  const auto energies = QMCHamiltonian::mw_evaluate(hams, wfns, psets);
  walkers[0].Weight = walkers[1].Weight = 1;
  FakeRandom<QMCTraits::FullPrecRealType> rng;
  CHECK_THROWS_AS(mismatched_crowd->accumulate(walkers, psets, wfns, hams, rng), UniformCommunicateError);
  crowd->accumulate(walkers, psets, wfns, hams, rng);
  estimator.collect({*crowd});
  estimator.normalize(0.5);

  const std::string filename = "ede_ion_points.h5";
  hdf_archive output;
  REQUIRE(output.create(filename));
  estimator.registerOperatorEstimator(output);
  estimator.write(output);
  output.close();

  hdf_archive saved;
  REQUIRE(saved.open(filename));
  int nions = 0;
  saved.read(nions, "EDcell/variables/nions");
  REQUIRE(nions == gold.pset_ions.getTotalNum());
  std::vector<double> ion_values;
  saved.readSlabReshaped(ion_values, std::array<size_t, 3>{1, static_cast<size_t>(nions), 3}, "EDcell/ions/value");
  REQUIRE(ion_values.size() == 3 * nions);
  double ion_energy = 0;
  for (int i = 0; i < nions; ++i)
  {
    CHECK(ion_values[3 * i] == Approx(1));
    CHECK(ion_values[3 * i + 1] == 0);
    ion_energy += ion_values[3 * i + 2];
  }
  const double expected_ion_energy = 0.5 * logger.sumOverSome({"ion_potential"});
  REQUIRE(std::abs(expected_ion_energy) > 0.01);
  CHECK(ion_energy == Approx(expected_ion_energy));

  const auto& grid = estimator.getSpaceGrids().front().get().getDataVector();
  double grid_energy = 0;
  for (int i = 0; i < grid.size(); i += 3)
    grid_energy += grid[i + 1] + grid[i + 2];
  CHECK(grid_energy + ion_energy == Approx(0.5 * (energies[0] + energies[1])).epsilon(1e-5));
}

TEST_CASE("NEEnergyDensityEstimator::Collect", "[estimators]")
{
  Communicate& comm(*OHMMS::Controller);

#ifndef ENABLE_OFFLOAD
  testing::EnergyDensityTest eden_test(comm, 4 /*num_walkers*/, generate_test_data);
#else
  testing::EnergyDensityTest eden_test(comm, 4 /*num_walkers*/, &testing::makeGoldWalkerElementsWithEI,
                                       generate_test_data);
#endif

  auto ham_list    = eden_test.getHamList();
  auto& ham_leader = ham_list.getLeader();
  auto ham_lock    = ResourceCollectionTeamLock(eden_test.getHamRes(), ham_list);
  eden_test.getEnergyDensityEstimator().registerListeners(ham_leader);

  PerParticleHamiltonianLogger pph_logger({}, 0);
  pph_logger.registerListeners(ham_leader);

  auto pset_list = eden_test.getPSetList();
  auto pset_lock = ResourceCollectionTeamLock(eden_test.getPSetRes(), pset_list);

  pset_list[0].L[0] = 1.0;
  pset_list[1].L[1] = 1.0;
  pset_list[2].L[2] = 1.0;
  pset_list[3].L[3] = 1.0;

  ParticleSet::mw_update(pset_list);

  auto twf_list = eden_test.getTwfList();
  auto twf_lock = ResourceCollectionTeamLock(eden_test.getTwfRes(), twf_list);
  TrialWaveFunction::mw_evaluateLog(twf_list, pset_list);
  QMCHamiltonian::mw_evaluate(ham_list, twf_list, pset_list);

  hdf_archive hd;
  std::string test_file{"ede_test.hdf"};
  bool okay = hd.create(test_file);
  REQUIRE(okay);
  std::vector<ObservableHelper> h5desc;

  auto& e_den_est = eden_test.getEnergyDensityEstimator();
  e_den_est.registerOperatorEstimator(hd);

  StdRandom<double> rng;
  rng.init(101);

  e_den_est.accumulate(eden_test.getWalkerList(), pset_list, twf_list, ham_list, rng);
  auto spacegrids = e_den_est.getSpaceGrids();

  decltype(spacegrids)::value_type::type& grid = spacegrids[0];

  double summed_grid = 0;
  // grid memory layout is (W)eight (T) Kinetic (V) potential
  for (int i = 0; i < 16000; i++)
    summed_grid += *(grid.getDataVector().begin() + i * 3 + 2) + *(grid.getDataVector().begin() + i * 3 + 1);

  using namespace std::string_literals;
  auto expected_sum = pph_logger.sumOverSome({"local_potential"s, "kinetic_energy"s, "ion_potential"s});
  //Here we check the sum of logged energies against the total energy in the grid.
  CHECK(summed_grid == Approx(expected_sum));

  e_den_est.write(hd);
  app_log() << "wrote success\n";
}

} // namespace qmcplusplus

//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2024 QMCPACK developers.
//
// File developed by: Peter Doak, doakpw@ornl.gov, Oak Ridge National Lab
//
// File refactored from: Refactored from test_manager.cpp
//////////////////////////////////////////////////////////////////////////////////////


#include "OperatorEstBase.h"
#include <catch2/catch_test_macros.hpp>
#include "Utilities/for_testing/Catch2Approx.h"

#include "Message/Communicate.h"
#include "OhmmsData/Libxml2Doc.h"
#include "QMCHamiltonians/QMCHamiltonian.h"
#include "Estimators/EstimatorManagerNew.h"
#include "Estimators/ScalarEstimatorBase.h"
#include "Estimators/tests/EstimatorManagerNewTest.h"
#include "Estimators/EstimatorInputDelegates.h"
#include "Estimators/PairCorrelationEstimator.h"
#include "Utilities/FakeRandom.h"
#include "EstimatorManagerInputTest.h"
#include <MinimalParticlePool.h>
#include <MinimalHamiltonianPool.h>
#include <MinimalWaveFunctionPool.h>
#include "Utilities/ProjectData.h"
#include <stdio.h>
#include <sstream>

namespace qmcplusplus
{

TEST_CASE("EstimatorManagerNew::EstimatorManager(comm)", "[estimators]")
{
  Communicate& c(*OHMMS::Controller);
  using namespace testing;

  QMCHamiltonian ham;
  testing::EstimatorManagerNewTest embt(ham, c, 1);

  // Just checking here that we have an empty estimator manager in embt.

  CHECK(embt.em.getNumEstimators() == 0);
  CHECK(embt.em.getNumScalarEstimators() == 0);
}

TEST_CASE("EstimatorManagerNew::EstimatorManagerNew(EstimatorManagerInput,...)", "[estimators]")
{
  ProjectData test_project;
  Communicate& comm(*OHMMS::Controller);

  using namespace testing;
  Libxml2Document estimators_doc = createEstimatorManagerNewVMCInputXML();
  EstimatorManagerInput emi(estimators_doc.getRoot());

  CHECK(emi.get_estimator_inputs().size() == 3);
  CHECK(emi.get_scalar_estimator_inputs().size() == 1);

  auto particle_pool = MinimalParticlePool::make_diamondC_1x1x1(comm);
  auto wavefunction_pool =
      MinimalWaveFunctionPool::make_diamondC_1x1x1(test_project.getRuntimeOptions(), comm, particle_pool);
  auto& pset            = *(particle_pool.getParticleSet("e"));
  auto hamiltonian_pool = MinimalHamiltonianPool::make_hamWithEE(comm, particle_pool, wavefunction_pool);
  TrialWaveFunction& twf(wavefunction_pool.getWaveFunction().value());
  QMCHamiltonian& ham(hamiltonian_pool.getHamiltonian().value());
  EstimatorManagerNew emn(ham, comm);
  emn.constructEstimators(std::move(emi), pset, twf, ham, particle_pool.getPool());

  CHECK(emn.getNumEstimators() == 3);
  // Because the only scalar estimator becomes the main estimator.
  CHECK(emn.getNumScalarEstimators() == 0);
  EstimatorManagerNewTestAccess emnta(emn);
  CHECK(emnta.getMainEstimator().getName() == "LocalEnergyEstimator");

  // Check behavior when multiple "main" estimators are in the input
  // Each should override the previous main input as this is the behavior of legacy.
  Libxml2Document estimators_doc2 = createEstimatorManagerNewInputXML();
  EstimatorManagerInput emi2(estimators_doc2.getRoot());

  CHECK(emi2.get_estimator_inputs().size() == n_opest_new_input_xml);
  CHECK(emi2.get_scalar_estimator_inputs().size() == 4);

  EstimatorManagerNew emn2(ham, comm);
  emn2.constructEstimators(std::move(emi2), pset, twf, ham, particle_pool.getPool());
  CHECK(emn2.getNumEstimators() == n_opest_new_input_xml);
  // Because the only scalar estimator becomes the main estimator.
  CHECK(emn2.getNumScalarEstimators() == 0);
  EstimatorManagerNewTestAccess emnta2(emn2);
  CHECK(emnta2.getMainEstimator().getName() == "RMCLocalEnergyEstimator");
}

TEST_CASE("EstimatorManagerNew_estimator_naming", "[estimators]")
{
  ProjectData test_project;
  Communicate& comm(*OHMMS::Controller);

  using namespace testing;
  Libxml2Document estimators_doc = createEstimatorManagerNewVMCInputXML();
  EstimatorManagerInput emi_l(estimators_doc.getRoot());
  Libxml2Document estimators_doc2 = createEstimatorNewGlobalOperatorEstInputXML();
  EstimatorManagerInput emi_g(estimators_doc2.getRoot());
  EstimatorManagerInput emi{emi_l, emi_g};

  CHECK(emi.get_estimator_inputs().size() == n_opest_new_vmc_xml + n_opest_new_global_input_xml);

  auto particle_pool = MinimalParticlePool::make_diamondC_1x1x1(comm);
  auto wavefunction_pool =
      MinimalWaveFunctionPool::make_diamondC_1x1x1(test_project.getRuntimeOptions(), comm, particle_pool);
  auto& pset            = *(particle_pool.getParticleSet("e"));
  auto hamiltonian_pool = MinimalHamiltonianPool::make_hamWithEE(comm, particle_pool, wavefunction_pool);
  TrialWaveFunction& twf(wavefunction_pool.getWaveFunction().value());
  QMCHamiltonian& ham(hamiltonian_pool.getHamiltonian().value());
  EstimatorManagerNew emn(ham, comm);
  emn.constructEstimators(std::move(emi), pset, twf, ham, particle_pool.getPool());
  EstimatorManagerNewTestAccess emnta(emn);
  auto operator_estimators = emnta.getOperatorEstimators();
  std::vector<std::string> names{"OneBodyDensityMatrices", "nofk", "EDcell", "sk1"};
  auto it_names = names.begin();
  for (OperatorEstBase& opest : operator_estimators)
  {
    CHECK(opest.getMyName() == *it_names);
    ++it_names;
  }
}

TEST_CASE("PairCorrelation resolves both species of the requested source", "[estimators]")
{
  const SimulationCell cell;
  ParticleSet electrons(cell);
  electrons.setName("e");
  electrons.getSpeciesSet().addSpecies("u");
  electrons.getSpeciesSet().addSpecies("d");
  electrons.create({2, 1});
  electrons.R[0] = {0, 0, 0};
  electrons.R[1] = {1.25, 0, 0};
  electrons.R[2] = {2, 0, 0};

  ParticleSet unrequested(cell);
  unrequested.setName("other");
  unrequested.create({1});
  unrequested.R[0] = {4, 0, 0};
  unrequested.update();
  electrons.addTable(unrequested);

  PairCorrelationEstimator::PSPool pool;
  auto selected = std::make_unique<ParticleSet>(cell);
  selected->setName("selected");
  selected->getSpeciesSet().addSpecies("H");
  selected->getSpeciesSet().addSpecies("C");
  selected->create({1, 2});
  selected->R[0] = {0.5, 0, 0};
  selected->R[1] = {0.125, 0, 0};
  selected->R[2] = {0.75, 0, 0};
  selected->update();
  pool.emplace("selected", std::move(selected));

  Libxml2Document doc;
  REQUIRE(doc.parseFromString(
      R"(<estimator type="PairCorrelation" name="pairs" sources="selected" num_bin="2" rmax="2"/>)"));
  PairCorrelationInput input(doc.getRoot());
  PairCorrelationEstimator estimator(input, pool, electrons);
  electrons.update();

  OperatorEstBase::MCPWalker walker(3);
  walker.Weight = 1;
  FakeRandom<QMCTraits::FullPrecRealType> rng;
  estimator.accumulate({walker}, {electrons}, {}, {}, rng);

  // Two blocks exercise the common history writer. Verify channel indexing and
  // normalization together for populations of one H, two C, two u and one d.
  hdf_archive file;
  const auto filename = "pair_blocks_" + std::to_string(OHMMS::Controller->rank()) + ".h5";
  REQUIRE(file.create(filename));
  file.push("parent", true);
  estimator.registerOperatorEstimator(file);
  estimator.write(file);
  estimator.write(file);
  CHECK(file.group_path_as_string() == "parent");

  const double shell = 4.0 * M_PI / 3;
  Matrix<double> bins;
  REQUIRE(file.readEntry(bins, "pairs/fixed_species/1/0/value"));
  REQUIRE(bins.rows() == 2);
  REQUIRE(bins.cols() == 2);
  // Three of the four C-u pairs are in the first shell, one in the second.
  CHECK(bins(0, 0) * shell == Approx(0.75).epsilon(1e-6));
  CHECK(bins(1, 1) * 7 * shell == Approx(0.25).epsilon(1e-6));
  REQUIRE(file.readEntry(bins, "pairs/fixed_species/0/1/value"));
  CHECK(bins(0, 1) * 7 * shell == Approx(1).epsilon(1e-6));
  REQUIRE(file.readEntry(bins, "pairs/species/1/1/value"));
  CHECK(bins(0, 0) == 0);
  CHECK(bins(0, 1) == 0);
  double population;
  file.read(population, "pairs/output_metadata/fixed_species/1/0/pair_population");
  CHECK(population == 4);
  file.pop();
}

TEST_CASE("EstimatorManagerNew::collectMainEstimators", "[estimators]")
{
  Communicate& c(*OHMMS::Controller);

  QMCHamiltonian ham;
  testing::EstimatorManagerNewTest embt(ham, c, 1);
  // by design we have done no averaging here
  // the division by total weight happens only when a block is over and the
  // accumulated data has been reduced down.  So here there should just be simple sums.

  REQUIRE(embt.testReplaceMainEstimator());

  embt.fakeMainScalarSamples();
  embt.collectMainEstimators();
  double correct_value = 5.0;
  CHECK(embt.em.get_AverageCache()[0] == Approx(correct_value));
  correct_value = 8.0;
  CHECK(embt.em.get_AverageCache()[1] == Approx(correct_value));
  correct_value = 11.0;
  CHECK(embt.em.get_AverageCache()[2] == Approx(correct_value));
  correct_value = 14.0;
  CHECK(embt.em.get_AverageCache()[3] == Approx(correct_value));
}

TEST_CASE("EstimatorManagerNew::collectScalarEstimators", "[estimators]")
{
  Communicate& c(*OHMMS::Controller);

  QMCHamiltonian ham;
  testing::EstimatorManagerNewTest embt(ham, c, 1);
  // by design we have done no averaging here
  // the division by total weight happens only when a block is over and the
  // accumulated data has been reduced down.  So here there should just be simple sums.

  embt.fakeScalarSamplesAndCollect();
  double correct_value = 11.0;
  CHECK(embt.em.get_AverageCache()[0] == Approx(correct_value));
  correct_value = 20.0;
  CHECK(embt.em.get_AverageCache()[1] == Approx(correct_value));
  correct_value = 29.0;
  CHECK(embt.em.get_AverageCache()[2] == Approx(correct_value));
  correct_value = 38.0;
  CHECK(embt.em.get_AverageCache()[3] == Approx(correct_value));
}

TEST_CASE("EstimatorManagerNew adhoc addVector operator", "[estimators]")
{
  int num_scalars = 3;
  std::vector<double> vec_a{1.0, 2.0, 3.0};
  std::vector<double> vec_b{2.0, 3.0, 4.0};
  std::vector<std::vector<double>> est{vec_a, vec_b};
  auto addVectors = [](const auto& vec_a, const auto& vec_b) {
    std::vector<ScalarEstimatorBase::RealType> result_vector(vec_a.size(), 0.0);
    for (int i = 0; i < vec_a.size(); ++i)
      result_vector[i] = vec_a[i] + vec_b[i];
    return result_vector;
  };

  std::vector<double> reduced_scalars(num_scalars);
  reduced_scalars = std::accumulate(est.begin(), est.end(), std::vector<double>(num_scalars, 0.0), addVectors);
  std::vector<double> correct{3.0, 5.0, 7.0};
  REQUIRE(reduced_scalars == correct);
}

} // namespace qmcplusplus

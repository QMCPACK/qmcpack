//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2026 QMCPACK developers.
//////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_test_macros.hpp>
#include "Utilities/for_testing/Catch2Approx.h"
#include "Estimators/PairCorrelationEstimator.h"
#include "Message/UniformCommunicateError.h"
#include "OhmmsData/Libxml2Doc.h"
#include "Utilities/FakeRandom.h"

namespace qmcplusplus
{

TEST_CASE("PairCorrelation uses uniform shells up to the cutoff", "[estimators][pair_contract]")
{
  const SimulationCell cell;
  ParticleSet electrons(cell);
  electrons.setName("e");
  electrons.getSpeciesSet().addSpecies("u");
  electrons.create({2});
  electrons.R[0] = {0, 0, 0};
  electrons.R[1] = {3, 0, 0};

  auto input_xml = R"(<estimator type="PairCorrelation" dr="0.4" rmax="3"/>)";
  int count      = 8;
  SECTION("derive bin count from dr")
  {}
  SECTION("explicit bin count")
  {
    input_xml = R"(<estimator type="PairCorrelation" dr="0.375" rmax="3" num_bin="8"/>)";
  }
  SECTION("near-integer ratio")
  {
    input_xml = R"(<estimator type="PairCorrelation" dr="0.29999999999999993" rmax="3"/>)";
    count     = 10;
  }
  SECTION("spacing larger than cutoff")
  {
    input_xml = R"(<estimator type="PairCorrelation" dr="4" rmax="3"/>)";
    count     = 1;
  }
  Libxml2Document doc;
  REQUIRE(doc.parseFromString(input_xml));
  PairCorrelationInput input(doc.getRoot());
  PairCorrelationEstimator estimator(input, {}, electrons);
  electrons.update();

  OperatorEstBase::MCPWalker walker(2);
  walker.Weight = 1;
  FakeRandom<QMCTraits::FullPrecRealType> rng;
  auto accumulate = [&] { estimator.accumulate({walker}, {electrons}, {}, {}, rng); };
  accumulate();
  const auto& bins = estimator.get_data();
  REQUIRE(bins.size() == count);
  for (auto value : bins)
    CHECK(value == 0);

  electrons.R[1] = {2.9, 0, 0};
  electrons.update();
  accumulate();
  const double inner_radius = 3.0 * (count - 1) / count;
  const double shell_volume = 4 * M_PI / 3 * (27 - inner_radius * inner_radius * inner_radius);
  CHECK(bins.back() * shell_volume == Approx(1).epsilon(1e-6));
}

TEST_CASE("PairCorrelation rejects invalid bin parameters", "[estimators]")
{
  const SimulationCell cell;
  ParticleSet electrons(cell);
  electrons.setName("e");
  electrons.getSpeciesSet().addSpecies("u");
  electrons.create({2});

  const char* invalid_inputs[] = {
      R"(<estimator type="PairCorrelation" rmax="0"/>)",
      R"(<estimator type="PairCorrelation" rmax="-1"/>)",
      R"(<estimator type="PairCorrelation" dr="0" rmax="3"/>)",
      R"(<estimator type="PairCorrelation" dr="-0.4" rmax="3"/>)",
      R"(<estimator type="PairCorrelation" num_bin="0" rmax="3"/>)",
      R"(<estimator type="PairCorrelation" num_bin="-2" rmax="3"/>)",
      R"(<estimator type="PairCorrelation" dr="0.4" rmax="2.95" num_bin="7"/>)",
      R"(<estimator type="PairCorrelation" num_bin="1" rmax="1e-105"/>)",
      R"(<estimator type="PairCorrelation" dr="1e-12" rmax="1e3"/>)",
  };

  for (const char* input_xml : invalid_inputs)
  {
    CAPTURE(input_xml);
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(input_xml));
    CHECK_THROWS_AS(PairCorrelationEstimator(PairCorrelationInput(doc.getRoot()), {}, electrons),
                    UniformCommunicateError);
  }
}

} // namespace qmcplusplus

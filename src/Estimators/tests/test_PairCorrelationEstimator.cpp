//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2026 QMCPACK developers.
//////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_test_macros.hpp>
#include "Estimators/PairCorrelationEstimator.h"
#include "OhmmsData/Libxml2Doc.h"
#include "Utilities/FakeRandom.h"

namespace qmcplusplus
{

TEST_CASE("PairCorrelation excludes distances beyond the allocated bins", "[estimators]")
{
  const SimulationCell cell;
  ParticleSet electrons(cell);
  electrons.setName("e");
  electrons.getSpeciesSet().addSpecies("u");
  electrons.create({2});
  electrons.R[0] = {0, 0, 0};
  electrons.R[1] = {2.9, 0, 0};

  auto input_xml = R"(<estimator type="PairCorrelation" dr="0.4" rmax="3"/>)";
  SECTION("derive bin count from dr")
  {}
  SECTION("explicit bin count")
  {
    input_xml = R"(<estimator type="PairCorrelation" dr="0.4" rmax="2.95" num_bin="7"/>)";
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
  REQUIRE(bins.size() == 7);
  for (auto value : bins)
    CHECK(value == 0);

  electrons.R[1] = {2.6, 0, 0};
  electrons.update();
  accumulate();
  CHECK(bins.back() > 0);
}

} // namespace qmcplusplus

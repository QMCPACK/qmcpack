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
#include <catch2/catch_test_macros.hpp>
#include "Utilities/for_testing/Catch2Approx.h"

#include "EnergyDensityInput.h"
#include "EstimatorTesting.h"
#include "ValidEnergyDensityInput.h"
#include <iostream>
#include "OhmmsData/Libxml2Doc.h"

namespace qmcplusplus
{
using Input = testing::EnergyDensityInputs;

TEST_CASE("EnergyDensityInput::parseXML::valid", "[estimators]")
{
  Input input;
  int test_num = 0;
  for (auto input_xml : input)
  {
    app_log() << "input number: " << test_num++ << '\n';
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(input_xml));
    xmlNodePtr node = doc.getRoot();
    EnergyDensityInput edi(node);
  }
}

TEST_CASE("EnergyDensityInput::parseXML::invalid", "[estimators]")
{
  using InvalidInput = qmcplusplus::testing::InvalidEnergyDensityInput;
  InvalidInput input;
  for (auto input_xml : input)
  {
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(input_xml));
    xmlNodePtr node                     = doc.getRoot();
    auto constructBadEnergyDensityInput = [](xmlNodePtr cur) { EnergyDensityInput edi(cur); };
    CHECK_THROWS_AS(constructBadEnergyDensityInput(node), UniformCommunicateError);
  }
}

TEST_CASE("EnergyDensityInput::parseXML::axes", "[estimators]")
{
  Libxml2Document doc;
  REQUIRE(doc.parseFromString(Input::getXml(Input::valid::ION)));
  xmlNodePtr node = doc.getRoot();
  EnergyDensityInput edi(node);
  auto sgis = edi.get_space_grid_inputs();
  auto rpts = edi.get_ref_points_input();
  CHECK(sgis.size() == 2);
  const ReferencePointsInput::Points expected_points{{"r1", {1.0, 0.0, 0.0}},
                                                     {"r2", {0.0, 1.0, 0.0}},
                                                     {"r3", {0.0, 0.0, 1.0}}};
  CHECK(rpts.get_points() == expected_points);
}

TEST_CASE("EnergyDensityInput::default_reference_points", "[estimators]")
{
  Libxml2Document doc;
  REQUIRE(doc.parseFromString(Input::getXml(Input::valid::CELL)));
  xmlNodePtr node = doc.getRoot();
  EnergyDensityInput edi(node);
  auto sgis = edi.get_space_grid_inputs();
  auto rpts = edi.get_ref_points_input();
  CHECK(sgis.size() == 1);
  CHECK(rpts.get_coord_form() == ReferencePointsInput::Coord::CELL);
}

TEST_CASE("EnergyDensityInput::copy_construction", "[estimators]")
{
  Libxml2Document doc;
  REQUIRE(doc.parseFromString(Input::getXml(Input::valid::CELL)));
  xmlNodePtr node = doc.getRoot();
  EnergyDensityInput edi(node);

  static_assert(std::is_copy_constructible_v<EnergyDensityInput>);

  EnergyDensityInput edi2(edi);
}


} // namespace qmcplusplus

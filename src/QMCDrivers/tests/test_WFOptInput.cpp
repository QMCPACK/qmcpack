//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2019 QMCPACK developers.
//
// File developed by: Peter Doak, doakpw@ornl.gov, Oak Ridge National Laboratory
//                    Mark Dewing, mdewing@anl.gov, Argonne National Laboratory
//
// File created by: Peter Doak, doakpw@ornl.gov, Oak Ridge National Laboratory
//////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_test_macros.hpp>

#include "QMCDrivers/WFOpt/WFOptInput.h"
#include "QMCDrivers/tests/ValidQMCInputSections.h"
#include "OhmmsData/Libxml2Doc.h"

namespace qmcplusplus
{
TEST_CASE("WFOptInput Instantiation", "[drivers]") { WFOptInput driver_input; }

TEST_CASE("WFOptInput readXML", "[drivers]")
{
  auto xml_test = [](const char* driver_xml) {
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(driver_xml));
    xmlNodePtr node = doc.getRoot();
    WFOptInput wfopt_input;
    wfopt_input.readXML(node);

    if (wfopt_input.get_opt_method() == "")
    {
      REQUIRE(wfopt_input.get_opt_num_crowds() == 0);
      REQUIRE(wfopt_input.get_opt_crowd_size() == 1);
    }
    else if (wfopt_input.get_opt_method() == "test")
    {
      REQUIRE(wfopt_input.get_opt_num_crowds() == 4);
      REQUIRE(wfopt_input.get_opt_crowd_size() == 8);
    }
    else
    {
      app_log() << "Unknown opt method: " << wfopt_input.get_opt_method() << std::endl;
      REQUIRE(false); // optimizer method name not one of the two options
    }
  };

  std::for_each(testing::valid_opt_input_sections.begin(), testing::valid_opt_input_sections.end(), xml_test);
}
} // namespace qmcplusplus

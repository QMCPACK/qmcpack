//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Mark Dewing, markdewing@gmail.com, University of Illinois at Urbana-Champaign
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_test_macros.hpp>
#include "Utilities/for_testing/Catch2Approx.h"

#include "OhmmsData/Libxml2Doc.h"
#include <string>
#include <vector>

using std::string;
using std::vector;

TEST_CASE("read_file", "[xml]")
{
  Libxml2Document doc;
  bool okay = doc.parse("bad.xml");
  REQUIRE(okay == false);

  okay = doc.parse("simple.xml");
  REQUIRE(okay == true);
}

TEST_CASE("parseString", "[xml]")
{
  string s1(R"(<?xml version="1.0"?>
    <simulation></simulation>
    )");

  Libxml2Document doc;
  REQUIRE(doc.parseFromString(s1));

  xmlNodePtr root = doc.getRoot();
  REQUIRE(root != NULL);

  REQUIRE((char*)root->name == string("simulation"));

  std::string root_name(getNodeName(root));

  REQUIRE(root_name == "simulation");
}

TEST_CASE("XMLParsingString", "[xml]")
{
  string s1(R"(<?xml version="1.0"?>
    <simulation name="qmc"> aa </simulation>
    )");

  Libxml2Document doc;
  REQUIRE(doc.parseFromString(s1));

  xmlNodePtr root = doc.getRoot();
  REQUIRE(root != NULL);

  const XMLNodeString node_string(root);
  REQUIRE(node_string == " aa ");

  const std::string attr_string(getXMLAttributeValue(root, "name"));
  REQUIRE(attr_string == "qmc");

  const std::string attr_string_missing(getXMLAttributeValue(root, "not_here"));
  REQUIRE(attr_string_missing.empty());
}

TEST_CASE("putContent", "[xml]")
{
  string s1(R"(<?xml version="1.0"?>
    <simulation>
      <item1>2</item1>
      <item2>3.5</item2>
      <item3>4.0</item3>
      <item4>4.0 5.1</item4>
      <item5>4.0 5.1,</item5>
    </simulation>
    )");

  Libxml2Document doc;
  REQUIRE(doc.parseFromString(s1));

  xmlNodePtr root = doc.getRoot();

  int a;
  xmlNodePtr item = xmlFirstElementChild(root);
  REQUIRE(string((char*)item->name) == "item1");
  putContent(a, item);
  REQUIRE(a == 2);

  double b;
  item = xmlNextElementSibling(item);
  REQUIRE(string((char*)item->name) == "item2");
  putContent(b, item);
  REQUIRE(b == 3.5);

  float c;
  putContent(c, item);
  CHECK(c == Approx(3.5));

  vector<double> d;
  item = xmlNextElementSibling(item);
  REQUIRE(string((char*)item->name) == "item3");
  putContent(d, item);
  REQUIRE(d.size() == 1);
  vector<double> e;
  item = xmlNextElementSibling(item);
  REQUIRE(string((char*)item->name) == "item4");
  putContent(e, item);
  REQUIRE(e.size() == 2);

  item = xmlNextElementSibling(item);
  REQUIRE(string((char*)item->name) == "item5");
  // Will hang, don't test for now
  //putContent(f, item);
  //REQUIRE(f.size() == 2);
}

TEST_CASE("write_file", "[xml]")
{
  Libxml2Document doc;
  doc.newDoc("root");

  xmlNodePtr node1 = doc.addChild(doc.getRoot(), "node1");
  doc.addChild(node1, "value1", 1);
  doc.addChild(node1, "value2", 3.2);
  doc.addChild(node1, "boolvalue3", true);
  doc.addChild(node1, "boolvalue4", false);
  doc.dump("tmp.out.xml");
}

TEST_CASE("XPathObject", "[xml]")
{
  const char* content = R"(
    <simulation>
      <parameter name="p1">1</parameter>
      <p2>2</p2>
    </simulation>
    )";
  Libxml2Document doc;
  REQUIRE(doc.parseFromString(content));

  xmlXPathContextPtr path_ctx = doc.getXPathContext();
  OhmmsXPathObject xpath("//parameter", path_ctx);
  REQUIRE(xpath.empty() == false);
  REQUIRE(xpath.size() == 1);
  REQUIRE(xpath[0] != NULL);

  const std::string expression = "//parameter[" + std::string(130, ' ') + "@name='p1']";
  OhmmsXPathObject relative_xpath(expression.c_str(), doc.getRoot());
  REQUIRE(relative_xpath.size() == 1);
  CHECK(relative_xpath[0] == xpath[0]);
  CHECK_THROWS_AS(OhmmsXPathObject("//parameter[", doc.getRoot()), std::runtime_error);
}

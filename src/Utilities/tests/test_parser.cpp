#//////////////////////////////////////////////////////////////////////////////////////
#// This file is distributed under the University of Illinois/NCSA Open Source License.
#// See LICENSE file in top directory for details.
#//
#// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
#//
#// File developed by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
#//
#// File created by: Mark Dewing, markdewing@gmail.com, University of Illinois at Urbana-Champaign
#//////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_test_macros.hpp>

#include "Utilities/SimpleParser.h"
#include "Utilities/string_utils.h"
#include <stdio.h>
#include <string>
#include <sstream>
#include <vector>

using std::string;
using std::vector;
namespace qmcplusplus
{
TEST_CASE("parsewords_empty", "[utilities]")
{
  string input = "";
  vector<string> outlist;
  unsigned int num = parsewords(input.c_str(), outlist);

  REQUIRE(num == 0);
  REQUIRE(outlist.size() == 0);
}

struct ParseCase
{
  string input;          // input string
  vector<string> output; // expected tokens
  string extra_split;    // extra characters to split on

  ParseCase(const string& in) : input(in) {}
  ParseCase(const string& in, const vector<string>& out) : input(in), output(out) {}
  ParseCase(const string& in, const vector<string>& out, const string& extra)
      : input(in), output(out), extra_split(extra)
  {}
};
using ParseCaseVector_t = vector<ParseCase>;


TEST_CASE("parsewords", "[utilities]")
{
  ParseCaseVector_t tlist = {// Input string, list of expected tokens, extra  split characters
                             {
                                 "a",
                                 {"a"},
                             },
                             {
                                 "b=",
                                 {"b"},
                             },
                             {
                                 "=c",
                                 {"c"},
                             },
                             {
                                 "d=e",
                                 {"d", "e"},
                             },
                             {
                                 "f,g",
                                 {"f", "g"},
                             },
                             {
                                 "h\ti,j",
                                 {"h", "i", "j"},
                             },
                             {
                                 "k|m",
                                 {"k|m"},
                             },
                             {"n|o", {"n", "o"}, "|"}};
  for (auto& tc : tlist)
  {
    SECTION(string("Parsing string: ") + tc.input)
    {
      vector<string> outlist;
      unsigned int num = parsewords(tc.input.c_str(), outlist, tc.extra_split);
      REQUIRE(num == tc.output.size());
      REQUIRE(outlist.size() == tc.output.size());
      for (int i = 0; i < tc.output.size(); i++)
      {
        REQUIRE(outlist[i] == tc.output[i]);
      }
    }
  }
}


TEST_CASE("readLine", "[utilities]")
{
  ParseCaseVector_t tlist = {
      // Input string, list of expected tokens, extra  split characters
      {"", {""}},
      {"one", {"one"}},
      {"one\ntwo", {"one", "two"}},
      {"one;two", {"one", "two"}},
      {"one\\\ntwo", {"onetwo"}},
      {"one\\ two", {"one\\ two"}},
      {"12345678901234567890extra", {"1234567890123456789"}}, // assuming bufLen=20 below
  };

  for (auto& tc : tlist)
  {
    SECTION(string("Parsing string: ") + tc.input)
    {
      const int bufLen = 20;
      char buf[bufLen];
      std::istringstream input(tc.input);
      for (int i = 0; i < tc.output.size(); i++)
      {
        char* out = readLine(buf, bufLen, input);
        REQUIRE(buf == tc.output[i]);
        if (i == tc.output.size() - 1)
        {
          REQUIRE(out == nullptr);
        }
        else
        {
          REQUIRE(out != nullptr);
        }
      }
    }
  }

  SECTION("empty input legacy side effect")
  {
    char buf[1];
    buf[0] = '\n';
    std::istringstream input;
    char* out = readLine(buf, 1, input);
    CHECK(out == nullptr);
    CHECK(buf[0] == '\0');
  }

  SECTION("line continuation character corner cases")
  {
    {
      char buf[1];
      buf[0] = '\n';
      std::istringstream input{"\\"};
      char* out = readLine(buf, 1, input);
      CHECK(out == nullptr);
      CHECK(buf[0] == '\0');
    }
    {
      char buf[2];
      buf[0] = '\n';
      std::istringstream input{"\\\n"};
      char* out = readLine(buf, 2, input);
      CHECK(out == buf);
      CHECK(buf[0] == '\0');
    }
    {
      char buf[2];
      buf[0] = '\n';
      std::istringstream input{"\\;"};
      char* out = readLine(buf, 2, input);
      CHECK(out == buf);
      CHECK(buf[0] == '\\');
      CHECK(buf[1] == '\0');
    }
  }
  SECTION("semicolon corner case")
  {
    char buf[2];
    buf[0] = '\n';
    std::istringstream input{";"};
    char* out = readLine(buf, 2, input);
    CHECK(out == buf);
    CHECK(buf[0] == '\0');
  }
}


TEST_CASE("Parsers preserve long input lines", "[utilities]")
{
  const std::string word(1200, 'x');
  std::vector<std::string> words;
  std::istringstream input(word + "\\\n tail;next\n");
  std::string line;
  REQUIRE(getwords(words, input, line) == 2);
  CHECK(line == word + " tail");
  CHECK(words == std::vector<std::string>{word, "tail"});
  REQUIRE(getwords(words, input) == 1);
  CHECK(words.front() == "next");

  const std::string field(140, 'f');
  std::istringstream tagged(word + "\n</" + field + ">\n");
  REQUIRE(getwords(words, tagged, field.c_str(), "<end>") == 1);
  CHECK(words.front() == word);
  std::istringstream missing_end(word + "\n");
  CHECK_THROWS_AS(getwords(words, missing_end, field.c_str(), "<end>"), std::runtime_error);

  OhmmsAsciiParser parser;
  std::istringstream values(word + "\n" + std::string(220, ' ') + "17 23\n");
  parser.skiplines(values, 1);
  int first, second;
  parser.getValue(values, first, second);
  CHECK(first == 17);
  CHECK(second == 23);

  qmcplusplus::astring text;
  std::istringstream attr(word + " tail\n");
  REQUIRE(static_cast<bool>(attr >> text));
  CHECK(text.s == word + " tail");
}

TEST_CASE("getwords", "[utilities]")
{
  ParseCaseVector_t tlist = {
      // Input string, list of expected tokens, extra  split characters
      {"one\n", {"one"}},
      {"one,two\n", {"one", "two"}},
      {"one|two\n", {"one|two"}},
      {"a|b\n", {"a", "b"}, "|"},
  };

  for (auto& tc : tlist)
  {
    SECTION(string("Parsing input: ") + tc.input)
    {
      vector<string> outlist;
      std::istringstream input(tc.input);
      int num = getwords(outlist, input, 0, tc.extra_split);
      REQUIRE(num == tc.output.size());
      REQUIRE(outlist.size() == tc.output.size());
      for (int i = 0; i < tc.output.size(); i++)
      {
        REQUIRE(outlist[i] == tc.output[i]);
      }
    }
  }
}

TEST_CASE("getwordsWithMergedNumbers", "[utilities]")
{
  // 1.0-2.0 -> 1.0 -2.0
  // 105 C 5 Z 0.000000 0.000000 -0.567800-103.884284 -2.142253

  ParseCaseVector_t tlist = {// Input string, list of expected tokens, extra  split characters
                             {"1\n", {"1"}},
                             {"1 2\n", {"1", "2"}},
                             {"1.0 -2.0\n", {"1.0", "-2.0"}},
                             {"1.0-2.0\n", {"1.0", "-2.0"}},
                             {"-1.0-2.0-3.0\n", {"-1.0", "-2.0", "-3.0"}},
                             {"105 C 5 Z 0.000000 0.000000 -0.567800-103.884284 -2.142253\n",
                              {"105", "C", "5", "Z", "0.000000", "0.000000", "-0.567800", "-103.884284", "-2.142253"}}};

  for (auto& tc : tlist)
  {
    SECTION(string("Parsing input: ") + tc.input)
    {
      vector<string> outlist;
      std::istringstream input(tc.input);
      int num = getwordsWithMergedNumbers(outlist, input);
      REQUIRE(num == tc.output.size());
      REQUIRE(outlist.size() == tc.output.size());
      for (int i = 0; i < tc.output.size(); i++)
      {
        REQUIRE(outlist[i] == tc.output[i]);
      }
    }
  }
}

} // namespace qmcplusplus

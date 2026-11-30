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
#include <catch2/matchers/catch_matchers.hpp>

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

  SECTION("zero capacity consumes the line without writing")
  {
    char buf = 'x';
    std::istringstream input("discard;next\n");
    CHECK(readLine(&buf, 0, input) == &buf);
    CHECK(buf == 'x');
    char next[5];
    REQUIRE(readLine(next, sizeof(next), input) == next);
    CHECK(std::string(next) == "next");
    CHECK(readLine(&buf, 0, input) == nullptr);
    CHECK(buf == 'x');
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

TEST_CASE("getwords handles EOF and long logical lines in every overload", "[utilities]")
{
  for (int mode = 0; mode < 3; ++mode)
  {
    INFO("Reader overload: " << mode);
    std::vector<std::string> words;
    std::string line;
    auto read = [&](std::istream& input) {
      if (mode == 0)
        return getwords(words, input, line);
      if (mode == 1)
        return getwords(words, input);
      return getwordsWithMergedNumbers(words, input);
    };

    std::istringstream empty;
    CHECK(read(empty) == -1);
    std::istringstream unterminated("last word");
    CHECK(read(unterminated) == -1);

    const std::string word(1200, 'x');
    std::istringstream input(word + "\\\n tail;next\n");
    REQUIRE(read(input) == 2);
    CHECK(words == std::vector<std::string>{word, "tail"});
    if (mode == 0)
      CHECK(line == word + " tail");
    REQUIRE(read(input) == 1);
    CHECK(words == std::vector<std::string>{"next"});
    CHECK(read(input) == -1);
  }

  std::vector<std::string> words;
  std::istringstream merged(std::string(1200, ' ') + "1.0-2.0|-3.0\n");
  REQUIRE(getwordsWithMergedNumbers(words, merged, 0, "|") == 3);
  CHECK(words == std::vector<std::string>{"1.0", "-2.0", "-3.0"});
}

TEST_CASE("getwords skips empty field lines and honors an explicit terminator", "[utilities]")
{
  std::vector<std::string> words{"old"};
  std::istringstream input("\n# comment\nfirst second\n \t\nthird\n<end>\nafter\n");
  REQUIRE(getwords(words, input, "field", "<end>") == 3);
  CHECK(words == std::vector<std::string>{"first", "second", "third"});
  REQUIRE(getwords(words, input) == 1);
  CHECK(words == std::vector<std::string>{"after"});
}

TEST_CASE("OhmmsAsciiParser skips complete lines", "[utilities]")
{
  OhmmsAsciiParser parser;
  std::istringstream input(std::string(1200, 'x') + "\n\n17\n");
  parser.skiplines(input, 0);
  CHECK(input.tellg() == std::streampos(0));
  parser.skiplines(input, 2);
  int value = 0;
  parser.getValue(input, value);
  CHECK(value == 17);
  CHECK_THROWS_WITH(parser.skiplines(input, 1), "Unexpected end of input while skipping lines");
}

TEST_CASE("OhmmsAsciiParser reads values from long lines", "[utilities]")
{
  OhmmsAsciiParser parser;
  std::istringstream input(std::string(1200, ' ') + "17\n" + std::string(1200, ' ') + "23 29\n31\n");
  int first = 0, second = 0;
  parser.getValue(input, first);
  CHECK(first == 17);
  parser.getValue(input, first, second);
  CHECK(first == 23);
  CHECK(second == 29);
  parser.getValue(input, first);
  CHECK(first == 31);
}

TEST_CASE("OhmmsAsciiParser reports unreadable and invalid values", "[utilities]")
{
  OhmmsAsciiParser parser;
  int first = 0, second = 0;

  SECTION("single value at EOF")
  {
    std::istringstream input;
    CHECK_THROWS_WITH(parser.getValue(input, first), "Could not read input line");
  }
  SECTION("two values at EOF")
  {
    std::istringstream input;
    CHECK_THROWS_WITH(parser.getValue(input, first, second), "Could not read input line");
  }
  SECTION("invalid single value")
  {
    std::istringstream input("invalid\n");
    CHECK_THROWS_WITH(parser.getValue(input, first), "Could not read value from input line");
  }
  SECTION("invalid first value of a pair")
  {
    std::istringstream input("invalid 23\n");
    CHECK_THROWS_WITH(parser.getValue(input, first, second), "Could not read values from input line");
  }
  SECTION("invalid second value of a pair")
  {
    std::istringstream input("17 invalid\n");
    CHECK_THROWS_WITH(parser.getValue(input, first, second), "Could not read values from input line");
  }
  SECTION("missing second value does not consume the next line")
  {
    std::istringstream input("17\n23\n");
    CHECK_THROWS_WITH(parser.getValue(input, first, second), "Could not read values from input line");
    parser.getValue(input, first);
    CHECK(first == 23);
  }
}

TEST_CASE("OhmmsAsciiParser reads a range across lines", "[utilities]")
{
  OhmmsAsciiParser parser;
  std::vector<int> values(4);

  SECTION("long lines and blank lines")
  {
    std::istringstream input(std::string(1200, ' ') + "1 2\n\n3 4 99\n5\n");
    parser.getValues(input, values.begin(), values.end());
    CHECK(values == std::vector<int>{1, 2, 3, 4});
    int next = 0;
    parser.getValue(input, next);
    CHECK(next == 5);
  }
  SECTION("empty destination does not consume input")
  {
    std::istringstream input("1 2\n");
    parser.getValues(input, values.begin(), values.begin());
    CHECK(input.tellg() == std::streampos(0));
  }
  SECTION("EOF before filling the range")
  {
    std::istringstream input("1 2\n3\n");
    CHECK_THROWS_WITH(parser.getValues(input, values.begin(), values.end()),
                      "Unexpected end of input while reading values");
  }
}

} // namespace qmcplusplus

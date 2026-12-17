//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
// Copyright (c) 2026 QMCPACK developers.
//////////////////////////////////////////////////////////////////////////////////////

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include "QMCTools/XmlRep.h"
#include <sstream>
#include <stdexcept>
#include <string>

namespace
{
// XmlStream scans tags with get(), then reads three characters at a time while
// checking the text between tags for comment delimiters. Fail only that read.
class ShortCommentReadBuffer : public std::stringbuf
{
public:
  using std::stringbuf::stringbuf;

  bool short_read = false;

protected:
  std::streamsize xsgetn(char* buffer, std::streamsize count) override
  {
    if (count == 3)
    {
      short_read = true;
      return std::stringbuf::xsgetn(buffer, count - 1);
    }
    return std::stringbuf::xsgetn(buffer, count);
  }
};
} // namespace

TEST_CASE("XmlStream identifies text between tags", "[tools][xml]")
{
  std::istringstream input("<root>payload</root>\n");
  XmlStream stream(&input);
  REQUIRE(stream.elements.size() == 3);
  CHECK(stream.elements[0].type == tagType::opening);
  CHECK(stream.elements[0].name == "root");
  CHECK(stream.elements[1].type == tagType::pod);
  CHECK(stream.getTag(1) == "payload");
  CHECK(stream.elements[2].type == tagType::closing);
  CHECK(stream.elements[2].name == "root");
}

TEST_CASE("XmlStream reports a short comment delimiter read", "[tools][xml]")
{
  ShortCommentReadBuffer buffer("<root>payload</root>\n");
  std::istream input(&buffer);
  CHECK_THROWS_WITH(XmlStream(&input), "Could not read XML comment closer");
  CHECK(buffer.short_read);
}

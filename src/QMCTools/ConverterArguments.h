//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2026 QMCPACK developers.
//////////////////////////////////////////////////////////////////////////////////////
#ifndef QMCPLUSPLUS_CONVERTER_ARGUMENTS_H
#define QMCPLUSPLUS_CONVERTER_ARGUMENTS_H

#include "Platforms/CPU/math.hpp"
#include <cerrno>
#include <cctype>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <string>

namespace qmcplusplus::converter
{
struct BasisOptions
{
  std::string grid_type  = "log";
  std::string grid_first = "1.e-6";
  std::string grid_last  = "1.e2";
  std::string grid_size  = "1001";
  int num_mo            = -1;
};

inline const char* takeArgument(int argc, char** argv, int& index, const std::string& option)
{
  if (index + 1 >= argc)
    throw std::invalid_argument("Missing argument for " + option);
  return argv[++index];
}

inline bool consumedNumber(const char* begin, const char* end)
{
  if (begin == end)
    return false;
  while (std::isspace(static_cast<unsigned char>(*end)))
    ++end;
  return *end == '\0';
}

inline int parseInteger(const char* value, const std::string& option)
{
  char* end;
  errno             = 0;
  const long result = std::strtol(value, &end, 10);
  if (errno == ERANGE || !consumedNumber(value, end) || result < std::numeric_limits<int>::min() ||
      result > std::numeric_limits<int>::max())
    throw std::invalid_argument("Invalid integer for " + option + ": '" + value + "'");
  return static_cast<int>(result);
}

inline double parseReal(const char* value, const std::string& option)
{
  char* end;
  errno               = 0;
  const double result = std::strtod(value, &end);
  if (errno == ERANGE || !consumedNumber(value, end) || !qmcplusplus::isfinite(result))
    throw std::invalid_argument("Invalid real number for " + option + ": '" + value + "'");
  return result;
}
} // namespace qmcplusplus::converter

#endif

//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2021 QMCPACK developers.
//
// File developed by: Peter Doak, doakpw@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Peter Doak, doakpw@ornl.gov, Oak Ridge National Laboratory
//////////////////////////////////////////////////////////////////////////////////////
#include "EstimatorInput.h"
#include "CPU/math.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

/** \file
 *  collected input checks common across estimators
 */
namespace qmcplusplus
{
namespace estimatorinput
{

void checkCenterCorner(InputSection& input_section, const std::string& error_tag)
{
  if (input_section.has("center") && input_section.has("corner"))
    throw UniformCommunicateError(error_tag + " cannot defined both center and corner.");
}

int uniformBinCount(QMCTraits::FullPrecRealType extent, QMCTraits::FullPrecRealType spacing)
{
  using Real       = QMCTraits::FullPrecRealType;
  const Real count = extent / spacing;
  // Roundoff in an integral ratio must not add an extra bin.
  const Real nearest   = std::round(count);
  const Real tolerance = 32 * std::numeric_limits<Real>::epsilon() * std::max(Real(1), count);
  const Real bins      = std::abs(count - nearest) <= tolerance ? nearest : std::ceil(count);
  if (!qmcplusplus::isfinite(count) || count <= 0 || bins > std::numeric_limits<int>::max())
    throw UniformCommunicateError("Histogram extent and spacing produce an invalid bin count");
  return std::max(1, static_cast<int>(bins));
}

} // namespace estimatorinput
} // namespace qmcplusplus

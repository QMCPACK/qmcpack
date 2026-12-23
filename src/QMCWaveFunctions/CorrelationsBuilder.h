//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2026 QMCPACK developers.
//
// File developed by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//////////////////////////////////////////////////////////////////////////////////////

#ifndef QMCPLUSPLUS_CORRELATIONSBUILDER_H
#define QMCPLUSPLUS_CORRELATIONSBUILDER_H

#include <string>
#include "OhmmsData/OhmmsElementBase.h"

namespace qmcplusplus
{
/// return the id of the first coefficients child node. If not found, return an empty string
std::string extractCoefficientsID(xmlNodePtr cur);
} // namespace qmcplusplus

#endif

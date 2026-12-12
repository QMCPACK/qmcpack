//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Luke Shulenburger, lshulen@sandia.gov, Sandia National Laboratories
//
// File created by: Luke Shulenburger, lshulen@sandia.gov, Sandia National Laboratories
//////////////////////////////////////////////////////////////////////////////////////

#include "RadialFunctor.h"
#include "OhmmsData/XMLParsingString.h"

namespace qmcplusplus
{
std::string extractCoefficientsID(xmlNodePtr cur)
{
  xmlNodePtr xmlCoefs = cur->xmlChildrenNode;
  while (xmlCoefs != NULL)
  {
    std::string cname((const char*)xmlCoefs->name);
    if (cname == "coefficients")
      return getXMLAttributeValue(xmlCoefs, "id");
    xmlCoefs = xmlCoefs->next;
  }
  return "";
}
} // namespace qmcplusplus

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

#ifndef QMCPLUSPLUS_MULTISLATERDET_BASE_H
#define QMCPLUSPLUS_MULTISLATERDET_BASE_H

#include <string>
#include <vector>

#include "QMCWaveFunctions/WaveFunctionComponent.h"
#include "QMCWaveFunctions/OptimizableObject.h"
#include "QMCWaveFunctions/TWFFastDerivWrapper.h"

namespace qmcplusplus
{
/** Abstract base class for multi-Slater determinant wavefunction components
 *  (e.g. MultiSlaterDetTableMethod and MultiSlaterDetAdjoint).
 */
class MultiSlaterDetBase : public WaveFunctionComponent, public OptimizableObject
{
public:
  explicit MultiSlaterDetBase(const std::string& obj_name) : OptimizableObject(obj_name) {}
  ~MultiSlaterDetBase() override = default;

  bool isFermionic() const final { return true; }
  bool isMultiDet() const final { return true; }

  virtual void calcIndividualDetRatios(Vector<ValueType>& ratios)                           = 0;
  virtual const std::vector<ValueType>& getLinearExpansionCoefs() const                     = 0;
  virtual int getNumSlaterDets() const                                                      = 0;
  virtual const std::vector<ValueType>& get_C() const                                       = 0;
  virtual const std::vector<std::vector<size_t>>& get_C2node() const                        = 0;
  virtual std::vector<TWFFastDerivWrapper::MultiDiracDetView> getMultiDiracDetViews() const = 0;
};
} // namespace qmcplusplus
#endif

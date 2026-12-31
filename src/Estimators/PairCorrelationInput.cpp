//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2025 QMCPACK developers.
//
// File developed by: Peter W. Doak, doakpw@ornl.gov, Oak Ridge National Laboratory
//
// Some code refactored from: QMCHamiltonian/PairCorrEstimator.cpp
//////////////////////////////////////////////////////////////////////////////////////

#include "PairCorrelationInput.h"
#include "EstimatorInput.h"
#include "InputSectionHDF.h"
#include "CPU/math.hpp"

namespace qmcplusplus
{

PairCorrelationInput::PairCorrelationInput(xmlNodePtr cur)
{
  input_section_.readXML(cur);
  auto setIfInInput = LAMBDA_setIfInInput;
  setIfInInput(name_, "name");
  explicit_set_nbins_ = setIfInInput(nbins_, "num_bin");
  explicit_set_rmax_  = setIfInInput(rmax_, "rmax");
  explicit_set_delta_ = setIfInInput(delta_, "dr");
  setIfInInput(sources_, "sources");
  if (nbins_ <= 0 || !qmcplusplus::isfinite(rmax_) || rmax_ <= 0 || !qmcplusplus::isfinite(delta_) || delta_ <= 0)
    throw UniformCommunicateError("PairCorrelation input: bins, cutoff and spacing must be finite and positive");
}

void PairCorrelationInput::writeHDF(hdf_archive& file) const
{
  writeInputParameter(file, input_section_, "dr", delta_);
  writeInputParameter(file, input_section_, "num_bin", nbins_);
  writeInputParameter(file, input_section_, "rmax", rmax_);
  writeInputParameter(file, input_section_, "sources", sources_);
}

} // namespace qmcplusplus

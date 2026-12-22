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

#include "QMCWaveFunctions/Fermion/MultiSlaterDetBase.h"

#include <cassert>

namespace qmcplusplus
{
const std::vector<WaveFunctionComponent::ValueType>& MultiSlaterDetBase::getLinearExpansionCoefs() const
{
  assert(!csf_data_);
  return *C;
}

void MultiSlaterDetBase::checkInVariablesExclusive(OptVariables& active)
{
  if (CI_Optimizable && myVars && myVars->size())
  {
    myVars->setIndexDefault();
    active.insertFrom(*myVars);
  }
}

void MultiSlaterDetBase::resetParametersExclusive(const OptVariables& active)
{
  if (!CI_Optimizable || !myVars)
    return;

  if (csf_data_)
  {
    ValueType* restrict CSFcoeff_p = csf_data_->coeffs.data();
    for (size_t i = 0; i < csf_data_->coeffs.size() - 1; ++i)
    {
      const int loc = myVars->where(i);
      if (loc >= 0)
        CSFcoeff_p[i + 1] = (*myVars)[i] = active[loc];
    }
    size_t cnt                              = 0;
    ValueType* restrict C_p                 = C->data();
    const RealType* restrict CSFexpansion_p = csf_data_->expansion.data();
    for (size_t i = 0; i < csf_data_->dets_per_csf.size(); ++i)
      for (size_t k = 0; k < csf_data_->dets_per_csf[i]; ++k)
      {
        C_p[cnt] = CSFcoeff_p[i] * CSFexpansion_p[cnt];
        ++cnt;
      }
  }
  else
  {
    ValueType* restrict C_p = C->data();
    for (size_t i = 0; i < C->size() - 1; ++i)
    {
      const int loc = myVars->where(i);
      if (loc >= 0)
        C_p[i + 1] = (*myVars)[i] = active[loc];
    }
  }
}

void MultiSlaterDetBase::initializeCI(std::shared_ptr<const std::vector<std::vector<size_t>>> C2node_in,
                                      std::shared_ptr<std::vector<ValueType>> C_in,
                                      std::shared_ptr<OptVariables> myVars_in,
                                      std::shared_ptr<CSFData> csf_data_in,
                                      bool ci_optimizable)
{
  C2node         = std::move(C2node_in);
  C              = std::move(C_in);
  myVars         = std::move(myVars_in);
  csf_data_      = std::move(csf_data_in);
  CI_Optimizable = ci_optimizable;
}

void MultiSlaterDetBase::copyCIStateFrom(const MultiSlaterDetBase& other)
{
  C2node         = other.C2node;
  C              = other.C;
  myVars         = other.myVars;
  csf_data_      = other.csf_data_;
  CI_Optimizable = other.CI_Optimizable;
}

void MultiSlaterDetBase::checkOutCIVariables(const OptVariables& active)
{
  if (CI_Optimizable && myVars)
    myVars->getIndex(active);
}

bool MultiSlaterDetBase::hasActiveCIVars() const
{
  if (!CI_Optimizable || !myVars)
    return false;
  for (int k = 0; k < myVars->size(); ++k)
    if (myVars->where(k) >= 0)
      return true;
  return false;
}
} // namespace qmcplusplus

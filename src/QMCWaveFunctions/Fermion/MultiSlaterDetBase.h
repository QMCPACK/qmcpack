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

#include <memory>
#include <string>
#include <vector>

#include "QMCWaveFunctions/WaveFunctionComponent.h"
#include "QMCWaveFunctions/OptimizableObject.h"
#include "QMCWaveFunctions/TWFFastDerivWrapper.h"

namespace qmcplusplus
{
/// CSF related dataset
struct CSFData
{
  using RealType  = WaveFunctionComponent::RealType;
  using ValueType = WaveFunctionComponent::ValueType;

  // coefficients of csfs, these are only used during optm
  std::vector<ValueType> coeffs;
  // number of dets per csf
  std::vector<size_t> dets_per_csf;
  // coefficient of csf expansion (smaller dimension)
  std::vector<RealType> expansion;
};

/** Abstract base class for multi-Slater determinant wavefunction components
 *  (e.g. MultiSlaterDetTableMethod and MultiSlaterDetAdjoint).
 *
 *  Owns the shared CI/CSF expansion state and common optimization plumbing.
 */
class MultiSlaterDetBase : public WaveFunctionComponent, public OptimizableObject
{
public:
  explicit MultiSlaterDetBase(const std::string& obj_name) : OptimizableObject(obj_name) {}
  ~MultiSlaterDetBase() override = default;

  bool isFermionic() const final { return true; }
  bool isMultiDet() const final { return true; }
  bool isOptimizable() const override { return true; }

  int getNumSlaterDets() const { return static_cast<int>(C->size()); }
  const std::vector<ValueType>& get_C() const { return *C; }
  const std::vector<std::vector<size_t>>& get_C2node() const { return *C2node; }
  const std::vector<ValueType>& getLinearExpansionCoefs() const;

  void checkInVariablesExclusive(OptVariables& active) override;
  void resetParametersExclusive(const OptVariables& active) override;

  virtual void calcIndividualDetRatios(Vector<ValueType>& ratios)                           = 0;
  virtual std::vector<TWFFastDerivWrapper::MultiDiracDetView> getMultiDiracDetViews() const = 0;

protected:
  void initializeCI(std::shared_ptr<const std::vector<std::vector<size_t>>> C2node_in,
                    std::shared_ptr<std::vector<ValueType>> C_in,
                    std::shared_ptr<OptVariables> myVars_in,
                    std::shared_ptr<CSFData> csf_data_in,
                    bool ci_optimizable);
  void copyCIStateFrom(const MultiSlaterDetBase& other);
  void checkOutCIVariables(const OptVariables& active);
  bool hasActiveCIVars() const;

  /** Map determinant in linear combination to unique det list: [spin, global det id] = unique det id */
  std::shared_ptr<const std::vector<std::vector<size_t>>> C2node;
  /// CI coefficients
  std::shared_ptr<std::vector<ValueType>> C;
  /// Optimizable CI/CSF variables shared with clones
  std::shared_ptr<OptVariables> myVars;
  /// CSF data set; nullptr when not using CSFs
  std::shared_ptr<CSFData> csf_data_;
  /// True if CI/CSF coefficients are optimized
  bool CI_Optimizable = false;
};
} // namespace qmcplusplus
#endif

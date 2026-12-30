//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Ken Esler, kpesler@gmail.com, University of Illinois at Urbana-Champaign
//                    Miguel Morales, moralessilva2@llnl.gov, Lawrence Livermore National Laboratory
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#ifndef QMCPLUSPLUS_COSTFUNCTION_H
#define QMCPLUSPLUS_COSTFUNCTION_H

#include "Configuration.h"
#include "QMCHamiltonians/QMCHamiltonian.h"
#include "QMCWaveFunctions/TrialWaveFunction.h"
#include "QMCWaveFunctions/OrbitalSetTraits.h"
#include "Message/MPIObjectBase.h"
#include "libxml/xpath.h"
#include "EngineHandle.h"

#include <memory>

namespace qmcplusplus
{
class CostFunctionCrowdData;
class SampleStack;

namespace testing
{
class LinearMethodTestSupport;
}

/** @ingroup QMCDrivers
 * @brief Implements wave-function optimization
 *
 * Optimization by correlated sampling method with configurations
 * generated from batched VMC.
 */
class CostFunction : public MPIObjectBase, public QMCTraits
{
public:
  enum FieldIndex_OPT
  {
    LOGPSI_FIXED = 0,
    LOGPSI_FREE  = 1,
    ENERGY_TOT   = 2,
    ENERGY_FIXED = 3,
    ENERGY_NEW   = 4,
    REWEIGHT     = 5
  };
  enum SumIndex_OPT
  {
    SUM_E_BARE = 0,
    SUM_ESQ_BARE,
    SUM_ABSE_BARE,
    SUM_E_WGT,
    SUM_ESQ_WGT,
    SUM_ABSE_WGT,
    SUM_WGT,
    SUM_WGTSQ,
    SUM_INDEX_SIZE
  };

  using Return_t  = qmcplusplus::QMCTraits::ValueType;
  using Return_rt = qmcplusplus::QMCTraits::RealType;

  using EffectiveWeight  = QMCTraits::QTFull::RealType;
  using FullPrecRealType = QMCTraits::FullPrecRealType;

  ///Constructor.
  CostFunction(ParticleSet& w,
                  TrialWaveFunction& psi,
                  const QMCHamiltonian& h,
                  SampleStack& samples,
                  const std::vector<int>& walkers_per_crowd,
                  Communicate& comm);

  ///Destructor
  virtual ~CostFunction();

  ///process xml node
  bool put(xmlNodePtr cur);
  void resetCostFunction(std::vector<xmlNodePtr>& cset);
  ///Save opt parameters to HDF5
  bool reportH5;
  bool CI_Opt;
  ///Path and name of the HDF5 prefix where CI coeffs are saved
  std::string newh5;
  ///assign optimization parameter i
  Return_rt& Params(int i) { return opt_vars[i]; }
  ///return optimization parameter i
  Return_t Params(int i) const { return opt_vars[i]; }
  int getType(int i) const { return opt_vars.getType(i); }

  ///return the cost value for CGMinimization
  Return_rt computedCost();
  void printEstimates();
  /**
   * @brief compute the derivatives of cost function with respect to parameters
   * @param[out] PGradient derivatives
   * @param[in] PM parameters with which derivatives are evaluated
   */
  virtual void GradCost(std::vector<Return_rt>& PGradient,
                        const std::vector<Return_rt>& PM,
                        Return_rt FiniteDiff = 0);
  ///return the number of optimizable parameters
  inline int getNumParams() const { return opt_vars.size(); }
  ///return the global number of samples
  inline int getNumSamples() const { return NumSamples; }
  inline void setNumSamples(int newNumSamples) { NumSamples = newNumSamples; }
  ///reset the wavefunction
  virtual void resetPsi(bool final_reset = false);

  /** run correlated sampling
   * return effective walkers (\sum_i w_i)^2/(Nw * \sum_i w^2_i)
   */
  virtual EffectiveWeight correlatedSampling(bool needGrad = true);

  /// check the validity of the effective weight calculated by correlatedSampling
  bool isEffectiveWeightValid(EffectiveWeight effective_weight) const;

  Return_rt getMinNumWalkers() const { return MinNumWalkers; }
  void setMinNumWalkers(Return_rt min_walkers) { MinNumWalkers = min_walkers; }

  inline void getParameterTypes(std::vector<int>& types) const { return opt_vars.getParameterTypeList(types); }

  ///report parameters at the end
  void reportParameters();

  ///report parameters in HDF5 at the end
  void reportParametersH5();

  void setWaveFunctionNode(xmlNodePtr cur) { m_wfPtr = cur; }

  void setTargetEnergy(Return_rt et);

  void setRootName(const std::string& aroot) { RootName = aroot; }

  void setStream(std::ostream* os) { msg_stream = os; }

  void addCoefficients(xmlXPathContextPtr acontext, const char* cname);

  void printCJParams(xmlNodePtr cur, std::string& rname);

  void addCJParams(xmlXPathContextPtr acontext, const char* cname);

  virtual Return_rt fillOverlapHamiltonianMatrices(Matrix<Return_rt>& Left,
                                                   Matrix<Return_rt>& Right,
                                                   bool compute_overlap_neff = false);

  /// Effective sample count N_eff for each parameter's overlap diagonal S_ii (populated when compute_overlap_neff is true)
  const std::vector<FullPrecRealType>& getOverlapEffectiveSamples() const { return overlap_neff_; }

  virtual Return_rt fillHamVec(std::vector<Return_rt>& ham);
  virtual void calcOvlParmVec(const std::vector<Return_rt>& param, std::vector<Return_rt>& ovlParmVec);

  virtual void getConfigurations(const std::string& aroot);

  virtual void checkConfigurations(EngineHandle& handle);
  //for SR method
  virtual void checkConfigurationsSR(EngineHandle& handle);

  void setRng(RefVector<RandomBase<FullPrecRealType>> r);

  inline bool getneedGrads() const { return needGrads; }

  inline void setneedGrads(bool tf) { needGrads = tf; }

  inline const OptVariables& getOptVariables() const { return opt_vars; }

  /// return variance after checkConfigurations
  inline Return_rt getVariance() const
  {
    return SumValue[SUM_ESQ_WGT] / SumValue[SUM_WGT] -
        (SumValue[SUM_E_WGT] / SumValue[SUM_WGT]) * (SumValue[SUM_E_WGT] / SumValue[SUM_WGT]);
  }

protected:
  ///Particle set
  ParticleSet& W;

  ///Trial function
  TrialWaveFunction& Psi;

  ///Hamiltonian
  const QMCHamiltonian& H;

  /** |E-E_T|^PowerE is used for the cost function
   *
   * default PowerE=1
   */
  int PowerE;
  /// global number of samples to use in correlated sampling
  int NumSamples;
  ///weights for energy and variance in the cost function
  Return_rt w_en, w_var, w_abs, w_w;
  ///value of the cost function
  Return_rt CostValue;
  ///target energy
  Return_rt Etarget;
  ///real target energy with the Correlation Factor
  Return_rt EtargetEff;
  ///fraction of the number of walkers below which the costfunction becomes invalid
  Return_rt MinNumWalkers;
  ///maximum weight beyond which the weight is set to 1
  Return_rt MaxWeight;
  ///current Average
  Return_rt curAvg;
  ///current Variance
  Return_rt curVar;
  ///current weighted average (correlated sampling)
  Return_rt curAvg_w;
  ///current weighted variance (correlated sampling)
  Return_rt curVar_w;
  ///current variance of SUM_ABSE_WGT/SUM_WGT
  Return_rt curVar_abs;

  Return_rt w_beta;
  Return_rt vmc_or_dmc;
  bool needGrads;
  ///whether we are targeting an excited state
  std::string targetExcitedStr;
  ///whether we are targeting an excited state
  bool targetExcited;
  ///the shift to use when targeting an excited state
  double omega_shift;

  ///list of optimizables
  OptVariables opt_vars;
  // unchanged initial checked-in variables
  OptVariables InitVariables;

  ///stream to which progress is sent
  std::ostream* msg_stream;
  ///xml node to be dumped
  xmlNodePtr m_wfPtr;
  ///document node to be dumped
  xmlDocPtr m_doc_out;
  ///parameters to be updated
  std::map<std::string, xmlNodePtr> paramNodes;
  ///coefficients to be updated
  std::map<std::string, xmlNodePtr> coeffNodes;
  ///attributes to be updated
  std::map<std::string, std::pair<xmlNodePtr, std::string>> attribNodes;
  ///string for the file root
  std::string RootName;

  ///Random number generators
  UPtrVector<RandomBase<FullPrecRealType>> RngSaved;
  std::vector<RandomBase<FullPrecRealType>*> MoverRng;

  /// optimized parameter names
  std::vector<std::string> variational_subset_names;

  /** Sum of energies and weights for averages
   *
   * SumValues[k] where k is one of SumIndex_opt
   */
  std::vector<Return_rt> SumValue;
  /** Saved properties of all the walkers
   *
   * Records(iw,field_id) returns the field_id value of the iw-th walker
   * field_id is one of FieldIndex_opt
   */
  Matrix<Return_rt> Records;

  Matrix<Return_rt> RecordsOnNode_;

  /** Temp derivative properties and Hderivative properties of all the walkers
  */
  Matrix<Return_t> DerivRecords_;
  Matrix<Return_rt> HDerivRecords_;

  /// Effective sample count N_eff for each parameter's overlap diagonal S_ii
  std::vector<FullPrecRealType> overlap_neff_;

  SampleStack& samples_;

  // Number of samples local to each MPI rank
  int rank_local_num_samples_;

  // Positive batch capacities of active optimization crowds; empty sampling crowds are omitted.
  std::vector<int> walkers_per_crowd_;

  NewTimer& check_config_timer_;
  NewTimer& corr_sampling_timer_;
  NewTimer& fill_timer_;

  using ParticleGradient  = ParticleSet::ParticleGradient;
  using ParticleLaplacian = ParticleSet::ParticleLaplacian;
  /** Fixed Gradients, \f$\nabla\ln\Psi\f$, components */
  std::vector<ParticleGradient*> dLogPsi;
  /** Fixed Laplacian, \f$\nabla^2\ln\Psi\f$, components */
  std::vector<ParticleLaplacian*> d2LogPsi;

  void updateXmlNodes();

  /// Flag on whether the variational parameter override is output to the new wavefunction
  bool do_override_output;

  /// survey all the optimizable objects
  UniqueOptObjRefs extractOptimizableObjects(TrialWaveFunction& psi) const;

  void resetOptimizableObjects(TrialWaveFunction& psi, const OptVariables& opt_variables) const;

  friend testing::LinearMethodTestSupport;
};
} // namespace qmcplusplus
#endif

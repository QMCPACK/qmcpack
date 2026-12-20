//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2020 QMCPACK developers.
//
// File developed by: Ken Esler, kpesler@gmail.com, University of Illinois at Urbana-Champaign
//                    Miguel Morales, moralessilva2@llnl.gov, Lawrence Livermore National Laboratory
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Jaron T. Krogel, krogeljt@ornl.gov, Oak Ridge National Laboratory
//                    Raymond Clay III, j.k.rofling@gmail.com, Lawrence Livermore National Laboratory
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//                    Anouar Benali, abenali.sci@gmail.com, Qubit Pharmaceuticals
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


/**@file TrialWaveFunction.h
 *@brief Declaration of a TrialWaveFunction
 */
#ifndef QMCPLUSPLUS_TRIALWAVEFUNCTION_H
#define QMCPLUSPLUS_TRIALWAVEFUNCTION_H

#include "Message/MPIObjectBase.h"
#include "Particle/VirtualParticleSet.h"
#include "QMCWaveFunctions/WaveFunctionComponent.h"
#include "Utilities/TimerManager.h"
#include "type_traits/template_types.hpp"
#include "Containers/MinimalContainers/RecordArray.hpp"
#include "QMCWaveFunctions/TWFFastDerivWrapper.h"
#include "TWFGrads.hpp"
#include "Utilities/RuntimeOptions.h"

/**@defgroup MBWfs Many-body wave function group
 * @brief Classes to handle many-body trial wave functions
 */

namespace qmcplusplus
{
class SlaterDet;
class MultiSlaterDetBase;
class TWFFastDerivWrapper;

/** @ingroup MBWfs
 * @brief Class to represent a many-body trial wave function
 *
 *A many-body trial wave function is represented by
 *\f$\Psi({\bf R}) = \prod_i \psi_i({\bf R})\f$,
 *where each function \f$\psi_i({\bf R})\f$ is an WaveFunctionComponent
 (see WaveFunctionComponent).
 *A Composite Pattern is used to handle \f$\prod\f$ operations.
 *Each WaveFunctionComponent should provide proper evaluate functions
 *for the value, gradient and laplacian values.
 *
 * mw_ prefix is a function name signature indicating it is for handling
 * a batch of TrialWaveFunction objects in a lock-step fashion. These functions
 * are defined statically because they should not have access to a
 * concrete TWF object except through the passed RefVectorWithLeader<TWF>&.
 * It dispatches to mw_ functions of WaveFunctionComponent
 */
class TrialWaveFunction
{
public:
  // derived types from WaveFunctionComponent
  using RealType    = WaveFunctionComponent::RealType;
  using ComplexType = WaveFunctionComponent::ComplexType;

#ifndef NDEBUG
  using FullPrecRealType = WaveFunctionComponent::FullPrecRealType;
#endif

  using ValueType    = WaveFunctionComponent::ValueType;
  using ValueVector  = WaveFunctionComponent::ValueVector;
  using GradType     = WaveFunctionComponent::GradType;
  using BufferType   = WaveFunctionComponent::BufferType;
  using WFBufferType = WaveFunctionComponent::WFBufferType;
  using HessType     = WaveFunctionComponent::HessType;
  using HessVector   = WaveFunctionComponent::HessVector;
  using LogValue     = WaveFunctionComponent::LogValue;
  using PsiValue     = WaveFunctionComponent::PsiValue;

  using SPOMap = SPOSet::SPOMap;

  /// enum type for computing partial WaveFunctionComponents
  enum class ComputeType
  {
    ALL,
    FERMIONIC,
    NONFERMIONIC
  };

  /// wavefunction log value, gradient, and laplacian
  struct LogGL
  {
    LogValue log_psi_{0.0};
    ParticleSet::ParticleGradient G;
    ParticleSet::ParticleLaplacian L;

    void resize(size_t n)
    {
      G.resize(n);
      L.resize(n);
    }

    void reset()
    {
      log_psi_ = LogValue(0.0);
      G        = 0.0;
      L        = 0.0;
    }

    void resizeAndReset(size_t n)
    {
      resize(n);
      reset();
    }
  };

  TrialWaveFunction(const RuntimeOptions& runtime_options, const std::string_view aname = "psi0", bool tasking = false);

  // delete copy constructor
  TrialWaveFunction(const TrialWaveFunction&) = delete;
  // deleteFassign operator
  TrialWaveFunction& operator=(const TrialWaveFunction&) = delete;

  ~TrialWaveFunction();

  inline int size() const { return Z.size(); }
  inline RealType getPhase() const { return std::imag(log_gl_.log_psi_); }

  inline void setPhase(RealType PhaseValue_new)
  {
    log_gl_.log_psi_ = LogValue(std::real(log_gl_.log_psi_), PhaseValue_new);
  }
  void getLogs(std::vector<RealType>& lvals);
  void getPhases(std::vector<RealType>& pvals);

  inline RealType getPhaseDiff() const { return PhaseDiff; }
  inline void resetPhaseDiff() { PhaseDiff = 0.0; }
  inline RealType getLogPsi() const { return std::real(log_gl_.log_psi_); }
  inline void setLogPsi(RealType LogPsi_new)
  {
    log_gl_.log_psi_ = LogValue(LogPsi_new, std::imag(log_gl_.log_psi_));
  }
  inline LogValue getLogPsiValue() const { return log_gl_.log_psi_; }

  inline ParticleSet::ParticleGradient& getG() { return log_gl_.G; }
  inline const ParticleSet::ParticleGradient& getG() const { return log_gl_.G; }
  inline ParticleSet::ParticleLaplacian& getL() { return log_gl_.L; }
  inline const ParticleSet::ParticleLaplacian& getL() const { return log_gl_.L; }

  /** add a WaveFunctionComponent
   * @param aterm a WaveFunctionComponent pointer
   */
  void addComponent(std::unique_ptr<WaveFunctionComponent>&& aterm);

  ///read from xmlNode
  bool put(xmlNodePtr cur);

  // Wavefunction Parameter Optimization
  //
  // The wavefunction consists of a set of components (derived from WaveFunctionComponent).
  // Each of these components may or may not have variational parameters.
  // In order to perform optimization:
  //  1. Parameters are collected into a single list.
  //  2. Optimization algorithm computes new values for those parameters.
  //  3. Changed parameters are propagated back to each of the components.
  //
  // The collection of variables is of type VariableSet (OptVariables is a typedef).
  // The variables local to each component are stored in WaveFunctionComponent::myVars, which
  // is set to the local parameters when the component is set up.
  // The call to checkInVariables collects all the local parameters into a global list (step 1).
  // The resetIndex function on VariableSet then computes indices for this global list.
  // The call to checkOutVariables sets up the mapping from global index to local index in each component's 'myVars'.
  // Finally, the call to resetParameters progates the new values (step 3).
  // The call to checkOutVariables is a prerequisite for resetParameters to set the local values successfully.

  /** extract underlying OptimizableObject references
   * @param opt_obj_refs aggregated list of optimizable object references
   */
  UniqueOptObjRefs extractOptimizableObjectRefs();

  /** Check in an optimizable parameter
   * @param o aggregated list of optimizable variables
   *
   * Gather all the optimizable parameters from wavefunction components into a single list
   */
  void checkInVariables(OptVariables& o);

  /** Check out optimizable variables
   * Assign index mappings from global list (o) to local values in each component
   */
  void checkOutVariables(const OptVariables& o);

  /**  Set values of parameters in each component from the global list
   */
  void resetParameters(const OptVariables& active);


  /** print out state of the trial wavefunction
   */
  void reportStatus(std::ostream& os);

  /** Initialize a TWF wrapper for fast derivative evaluation
   */
  void initializeTWFFastDerivWrapper(const ParticleSet& P, TWFFastDerivWrapper& twf) const;

  /** Get or create the TWF wrapper for fast force evaluation
 *  @param P particle set for initialization if wrapper doesn't exist
 *  @return reference to the wrapper (created if necessary)
 *  
 *  Creates the wrapper on first call and initializes it with SPOSets/Jastrows.
 *  Subsequent calls return the existing wrapper, re-initializing only if the 
 *  particle set or wave function components have changed.
 *  Used by ACForce to enable fast derivative computation for force evaluation.
 */
  TWFFastDerivWrapper& getOrCreateTWFFastDerivWrapper(const ParticleSet& P);

  /** evalaute the log (internally gradients and laplacian) of the trial wavefunction. gold reference */
  RealType evaluateLog(ParticleSet& P);

  /** batched version of evaluateLog. gold reference */
  static void mw_evaluateLog(const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                             const RefVectorWithLeader<ParticleSet>& p_list);

  /** Evaluate selected walkers after an all-particle move.
   * The nonempty wf_list, p_list, and evaluate_mask are complete, same-size,
   * index-aligned lists from the all-particle ParticleSet transaction.
   */
  static void mw_evaluateLogAllParticles(const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                                         const RefVectorWithLeader<ParticleSet>& p_list,
                                         const std::vector<bool>& evaluate_mask);

  /** Resolve a TrialWaveFunction all-particle move after ParticleSet resolution.
   * The nonempty wf_list, p_list, and accepted lists are complete, same-size,
   * index-aligned lists from the all-particle ParticleSet transaction.
   * Rejected walkers are re-evaluated; accepted walker state is retained.
   */
  static void mw_accept_rejectMoveAllParticles(const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                                               const RefVectorWithLeader<ParticleSet>& p_list,
                                               const std::vector<bool>& accepted);

  /** recompute the value of the orbitals which require critical accuracy */
  void recompute(const ParticleSet& P);

  /** batched version of recompute*/
  static void mw_recompute(const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                           const RefVectorWithLeader<ParticleSet>& p_list,
                           const std::vector<bool>& recompute);

  /** evaluate the log value of a many-body wave function
   * @param P input configuration containing N particles
   * @param recomputeall recompute all orbitals from scratch
   * @return the value of \f$ \log( \Pi_i \Psi_i) \f$  many-body wave function
   *
   * @if recompute == true
   *   all orbitals have "evaluateLog" called on them, including the non-optimized ones.
   * @else
   *   default value.  call evaluateLog only on optimizable orbitals.  OK if nonlocal pp's aren't used.
   *
   * To save time, logpsi, G, and L are only computed for orbitals that change over the course of the optimization.
   * It is assumed that the fixed components are stored elsewhere.  See evaluateDeltaLog(P,logpsi_fixed_r,logpsi_opt,fixedG,fixedL)
   * defined below.  Nonlocal pseudopotential evaluation requires temporary information like matrix inverses, so while
   * the logpsi, G, and L don't change, evaluateLog is called anyways to compute these auxiliary quantities from scratch.
   * logpsi, G, and L associated with these non-optimizable orbitals are discarded explicitly and with dummy variables.
   */

  RealType evaluateDeltaLog(ParticleSet& P, bool recompute = false);

  /** evaluate the sum of log value of optimizable many-body wavefunctions
   * @param P  input configuration containing N particles
   * @param logpsi_fixed log(std::abs(psi)) of the invariant orbitals
   * @param logpsi_opt log(std::abs(psi)) of the variable orbitals
   * @param fixedG gradients of log(psi) of the fixed wave functions
   * @param fixedL laplacians of log(psi) of the fixed wave functions
   *
   * This function is introduced for optimization only.
   * fixedG and fixedL save the terms coming from the wave functions
   * that are invariant during optimizations.
   * It is expected that evaluateDeltaLog(P,false) is called later
   * and the external object adds the varying G and L and the fixed terms.
   */
  void evaluateDeltaLogSetup(ParticleSet& P,
                             RealType& logpsi_fixed,
                             RealType& logpsi_opt,
                             ParticleSet::ParticleGradient& fixedG,
                             ParticleSet::ParticleLaplacian& fixedL);

  /** evaluate the sum of log value of optimizable many-body wavefunctions
   * @param wf_list vector of wavefunctions
   * @param p_list vector of input particle configurations
   * @param logpsi_fixed_list vector of log(std::abs(psi)) of the invariant orbitals
   * @param logpsi_opt_list vector of log(std::abs(psi)) of the variable orbitals
   * @param fixedG_list vector of gradients of log(psi) of the fixed wave functions
   * @param fixedL_list vector of laplacians of log(psi) of the fixed wave functions
   *
   * For wavefunction optimization, it can speed evaluation to split the log value,
   * the gradient, and the laplacian computed from wavefunction components with optimizable
   * parameters from components that do not.  This function computes the log value of
   * both parts, and the gradient and laplacian of the fixed components.
   * During correlated sampling steps only the components with optimizable
   * parameters need to have the gradient and laplacian re-evaluated.
   *
   * Parameters fixedG_list and fixedL_list save the terms coming from the components
   * that do not have optimizable parameters.
   * It is expected that mw_evaluateDeltaLog(P,false) is called later
   * and the external object adds the varying G and L and the fixed terms.
   */
  static void mw_evaluateDeltaLogSetup(const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                                       const RefVectorWithLeader<ParticleSet>& p_list,
                                       std::vector<RealType>& logpsi_fixed_list,
                                       std::vector<RealType>& logpsi_opt_list,
                                       RefVector<ParticleSet::ParticleGradient>& fixedG_list,
                                       RefVector<ParticleSet::ParticleLaplacian>& fixedL_list);

  /** evaluate the log value for optimizable parts of a many-body wave function
   * @param wf_list vector of wavefunctions
   * @param p_list vector of input particle configurations
   * @param logpsi_list vector of log(std::abs(psi)) of the variable orbitals
   * @param dummyG_list vector of gradients of log(psi) of the fixed wave functions.
   * @param dummyL_list vector of laplacians of log(psi) of the fixed wave functions
   *
   * The dummyG_list and dummyL_list are only referenced if recompute is true.
   * If recompute is false, the storage of these lists are needed, but the values can be discarded.
   *
   * @if recompute == true
   *   all orbitals have "evaluateLog" called on them, including the non-optimized ones.
   * @else
   *   default value.  call evaluateLog only on optimizable orbitals.  OK if nonlocal pp's aren't used.
   *
   * To save time, logpsi, G, and L are only computed for orbitals that change over the course of the optimization.
   * It is assumed that the fixed components are stored elsewhere.  See mw_evaluateDeltaLogSetup defined above.
   * Nonlocal pseudopotential evaluation requires temporary information like matrix inverses, so while
   * the logpsi, G, and L don't change, evaluateLog is called anyways to compute these auxiliary quantities from scratch.
   * logpsi, G, and L associated with these non-optimizable orbitals are discarded explicitly and with dummy variables.
   */


  static void mw_evaluateDeltaLog(const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                                  const RefVectorWithLeader<ParticleSet>& p_list,
                                  std::vector<RealType>& logpsi_list,
                                  RefVector<ParticleSet::ParticleGradient>& dummyG_list,
                                  RefVector<ParticleSet::ParticleLaplacian>& dummyL_list,
                                  bool recompute = false);


  /** compute psi(R_new) / psi(R_current) ratio
   * It returns a complex value if the wavefunction is complex.
   * @param P the active ParticleSet
   * @param iat the index of a particle moved to the new position.
   * @param ct select ComputeType
   * @return ratio value
   */
  ValueType calcRatio(ParticleSet& P, int iat, ComputeType ct = ComputeType::ALL);

  /** batched version of calcRatio */
  static void mw_calcRatio(const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                           const RefVectorWithLeader<ParticleSet>& p_list,
                           int iat,
                           std::vector<PsiValue>& ratios,
                           ComputeType ct = ComputeType::ALL);

  /** compulte multiple ratios to handle non-local moves and other virtual moves
   */
  void evaluateRatios(const VirtualParticleSet& VP, std::vector<ValueType>& ratios, ComputeType ct = ComputeType::ALL);

  /** Used by SOECPComponent to do faster SOC evaluation
   */
  void evaluateSpinorRatios(const VirtualParticleSet& VP,
                            const std::pair<ValueVector, ValueVector>& spinor_multiplier,
                            std::vector<ValueType>& ratios) const;

  /** batched version of evaluateRatios
   * Note: unlike other mw_ static functions, *this is the batch leader instead of wf_list[0].
   */
  static void mw_evaluateRatios(const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                                const RefVectorWithLeader<const VirtualParticleSet>& Vp_list,
                                const RefVector<std::vector<ValueType>>& ratios_list,
                                ComputeType ct = ComputeType::ALL);

  // batched version of evaluateSpinorRatios
  static void mw_evaluateSpinorRatios(const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                                      const RefVectorWithLeader<const VirtualParticleSet>& Vp_list,
                                      const RefVector<std::pair<ValueVector, ValueVector>>& spinor_multiplier_list,
                                      const RefVector<std::vector<ValueType>>& ratios_list);

  /** compute ratios and accumulate weighted parameter derivatives into dhpsioverpsi */
  void evaluateWeightedDerivRatios(const VirtualParticleSet& VP,
                                   const OptVariables& optvars,
                                   const std::vector<ValueType>& weights,
                                   std::vector<ValueType>& ratios,
                                   Vector<ValueType>& dhpsioverpsi);

  /** compute spinor ratios and accumulate weighted parameter derivatives into dhpsioverpsi.
   * Used by SOECP for exact spin integration. spinor_multiplier contains the contribution of the SOECP
   * for the up/down components that needs to be multiplied by up/down components of spinor orbital.
   */
  void evaluateWeightedSpinorDerivRatios(const VirtualParticleSet& VP,
                                         const std::pair<ValueVector, ValueVector>& spinor_multiplier,
                                         const OptVariables& optvars,
                                         std::vector<ValueType>& ratios,
                                         Vector<ValueType>& dhpsioverpsi);

  void printGL(ParticleSet::ParticleGradient& G, ParticleSet::ParticleLaplacian& L, std::string tag = "GL");

  /** Returns the logarithmic gradient of the trial wave function
   *  with respect to the iat^th atom of the source ParticleSet. */
  GradType evalGradSource(ParticleSet& P, ParticleSet& source, int iat);
  /** Returns the logarithmic gradient of the w.r.t. the iat^th atom
   * of the source ParticleSet of the sum of laplacians w.r.t. the
   * electrons (target ParticleSet) of the trial wave function. */
  GradType evalGradSource(ParticleSet& P,
                          ParticleSet& source,
                          int iat,
                          TinyVector<ParticleSet::ParticleGradient, OHMMS_DIM>& grad_grad,
                          TinyVector<ParticleSet::ParticleLaplacian, OHMMS_DIM>& lapl_grad);

  /** compute psi(R_new) / psi(R_current) ratio and \nabla ln(psi(R_new)) gradients
   * It returns a complex value if the wavefunction is complex.
   * @param P the active ParticleSet
   * @param iat the index of a particle moved to the new position.
   * @param grad_iat gradients. The consumer must verify if ratio is non-zero.
   * @return ratio value. The caller must reject zero ratio moves.
   */
  ValueType calcRatioGrad(ParticleSet& P, int iat, GradType& grad_iat);

  /** compute psi(R_new) / psi(R_current) ratio and d/ds ln(psi(R_new)) spin gradient
   * It returns a complex value if the wavefunction is complex.
   * @param P the active ParticleSet
   * @param iat the index of a particle moved to the new position.
   * @param grad_iat real space gradient for iat. The consumer must verify if ratio is non-zero.
   * @param spingrad_iat spin gradient for iat. The consumer must verify if ratio is non-zero.
   * @return ratio value. The caller must reject zero ratio moves.
   */
  ValueType calcRatioGradWithSpin(ParticleSet& P, int iat, GradType& grad_iat, ComplexType& spingrad_iat);

  /** batched version of ratioGrad
   *
   *  all vector sizes must match
   *  implements switch between normal and WithSpin version
   */
  template<CoordsType CT>
  static void mw_calcRatioGrad(const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                               const RefVectorWithLeader<ParticleSet>& p_list,
                               int iat,
                               std::vector<PsiValue>& ratios,
                               TWFGrads<CT>& grads);

  /** Prepare internal data for updating WFC correspond to a particle group
   *  Particle groups usually correspond to determinants of different spins.
   *  This call can be used to handle precomputation for PbyP moves.
   * @param P quantum particle set
   * @param ig particle group index
   */
  void prepareGroup(ParticleSet& P, int ig);
  /** batched version of prepareGroup
   *
   *  all vector sizes must match
   */
  static void mw_prepareGroup(const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                              const RefVectorWithLeader<ParticleSet>& p_list,
                              int ig);

  GradType evalGrad(ParticleSet& P, int iat);

  /** compute d/ds ln(psi) spin gradient at current particle position for iat electron
   *
   * @param P active particle set.
   * @param iat index of the particle moved to the new position.
   * @param spingrad spingrad value.  Zeroed out first, then filled with d/ds ln(psi).
   * @return \nabla ln(psi) (complex)
   *
   */
  GradType evalGradWithSpin(ParticleSet& P, int iat, ComplexType& spingrad);

  /** batched version of evalGrad
    *
    * This is static because it should have no direct access
    * to any TWF.
    * implements switch between normal and WithSpin version
    */
  template<CoordsType CT>
  static void mw_evalGrad(const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                          const RefVectorWithLeader<ParticleSet>& p_list,
                          int iat,
                          TWFGrads<CT>& grads);

  void rejectMove(int iat);

  void acceptMove(ParticleSet& P, int iat, bool safe_to_delay = false);
  /* batched version of acceptMove */
  static void mw_accept_rejectMove(const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                                   const RefVectorWithLeader<ParticleSet>& p_list,
                                   int iat,
                                   const std::vector<bool>& isAccepted,
                                   bool safe_to_delay = false);

  /** complete all the delayed or asynchronous operations before leaving the p-by-p move region.
   *  See WaveFunctionComponent::completeUpdates for more detail */
  void completeUpdates();
  /* batched version of completeUpdates.  */
  static void mw_completeUpdates(const RefVectorWithLeader<TrialWaveFunction>& wf_list);

  /** compute gradients and laplacian of the TWF with respect to each particle.
   *  See WaveFunctionComponent::evaluateGL for more detail */
  LogValue evaluateGL(ParticleSet& P, bool fromscratch);
  /* batched version of evaluateGL.
   */
  static void mw_evaluateGL(const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                            const RefVectorWithLeader<ParticleSet>& p_list,
                            bool fromscratch);

  /** register all the wavefunction components in buffer.
   *  See WaveFunctionComponent::registerData for more detail */
  void registerData(ParticleSet& P, WFBufferType& buf);

  /** update all the wavefunction components in buffer.
   *  See WaveFunctionComponent::updateBuffer for more detail */
  RealType updateBuffer(ParticleSet& P, WFBufferType& buf, bool fromscratch = false);

  /** copy all the wavefunction components from buffer.
   *  See WaveFunctionComponent::updateBuffer for more detail */
  void copyFromBuffer(ParticleSet& P, WFBufferType& buf);

  /// initialize a shared resource and hand it to a collection
  void createResource(ResourceCollection& collection) const;
  /** acquire external resource
   * Note: use RAII ResourceCollectionLock whenever possible
   */
  static void acquireResource(ResourceCollection& collection, const RefVectorWithLeader<TrialWaveFunction>& wf_list);
  /** release external resource
   * Note: use RAII ResourceCollectionLock whenever possible
   */
  static void releaseResource(ResourceCollection& collection, const RefVectorWithLeader<TrialWaveFunction>& wf_list);

  RealType KECorrection() const;

  void evaluateDerivatives(ParticleSet& P,
                           const OptVariables& optvars,
                           Vector<ValueType>& dlogpsi,
                           Vector<ValueType>& dhpsioverpsi);

  static void mw_evaluateParameterDerivatives(const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                                              const RefVectorWithLeader<ParticleSet>& p_list,
                                              const OptVariables& optvars,
                                              RecordArray<ValueType>& dlogpsi,
                                              RecordArray<ValueType>& dhpsioverpsi);

  /** Compute the derivatives of the log of the wavefunction with respect to optimizable parameters.
   *  parameters
   *  @param P particle set
   *  @param optvars optimizable parameters
   *  @param dlogpsi array of derivatives of the log of the wavefunction.
   *  Note: this function differs from the evaluateDerivatives function in the way that it only computes
   *        the derivative of the log of the wavefunction.
  */
  void evaluateDerivativesWF(ParticleSet& P, const OptVariables& optvars, Vector<ValueType>& dlogpsi);
  /// batched version of evaluateDerivativesWF
  static void mw_evaluateParameterDerivativesWF(const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                                                const RefVectorWithLeader<ParticleSet>& p_list,
                                                const OptVariables& optvars,
                                                RecordArray<ValueType>& dlogpsi);

  /** evaluate the hessian w.r.t. electronic coordinates of particle iat **/
  // void evaluateHessian(ParticleSet & P, int iat, HessType& grad_grad_psi);
  /** evaluate the hessian hessian w.r.t. electronic coordinates of particle iat **/
  void evaluateHessian(ParticleSet& P, HessVector& all_grad_grad_psi);

  std::unique_ptr<TrialWaveFunction> makeClone(ParticleSet& tqp) const;

  std::vector<std::unique_ptr<WaveFunctionComponent>> const& getOrbitals() const { return Z; }

  void evaluateRatiosAlltoOne(ParticleSet& P, std::vector<ValueType>& ratios);

  void setTwist(const std::vector<RealType>& t) { myTwist = t; }
  void setTwist(std::vector<RealType>&& t) { myTwist = std::move(t); }
  const std::vector<RealType>& twist() const { return myTwist; }

  const std::string& getName() const { return myName; }

  bool use_tasking() const { return use_tasking_; }

  void storeXMLNode(xmlNodePtr node) { myNode_ = xmlCopyNode(node, 1); }

  xmlNodePtr getNode() const { return myNode_; }

  /// store an SPOSet map
  void storeSPOMap(SPOMap&& spomap) { *spomap_ = std::move(spomap); }

  /// look up SPOSet named 'name', if not found, throw exception.
  const SPOSet& getSPOSet(const std::string& name) const;

  /// spomap_ reference accessor
  const SPOMap& getSPOMap() const { return *spomap_; }

  /// find SD WFCs if exist
  RefVector<SlaterDet> findSD() const;

  /// find MSD WFCs if exist
  RefVector<MultiSlaterDetBase> findMSD() const;


private:
  static void debugOnlyCheckBuffer(WFBufferType& buffer);

  /// @brief top-level runtime options from project data information > WaveFunctionPool
  const RuntimeOptions& runtime_options_;

  /** XML input node for a many-body wavefunction. Copied from the original one.
   * WFOpt driver needs to look it up and make its own copies.
   * YL: updating parameters in an XML file is extremely messy. Better to make WFOpt using h5 only.
   */
  xmlNodePtr myNode_;

  /// Owned SPOSets. Once a TWF is fully built, SPOSet lookup should be done via TWF.
  const std::shared_ptr<SPOMap> spomap_;

  ///getName is in the way
  const std::string myName;

  ///starting index of the buffer
  size_t BufferCursor;

  ///starting index of the scalar buffer
  size_t BufferCursor_scalar;

  ///diff of the phase of the trial wave function during ratio calls
  RealType PhaseDiff;

  ///log psi value, gradient, and laplacian of the trial wave function
  LogGL log_gl_;

  /// if true, using internal tasking implementation
  const bool use_tasking_;

  ///a list of WaveFunctionComponents constituting many-body wave functions
  std::vector<std::unique_ptr<WaveFunctionComponent>> Z;

  //TWFFastDerivWrapper twf_prototype;
  /// timers at TrialWaveFunction function call level
  TimerList_t TWF_timers_;
  /// timers at WaveFunctionComponent function call level
  std::vector<std::reference_wrapper<NewTimer>> WFC_timers_;
  std::vector<RealType> myTwist;

  /** @{
   *  @brief helper function for extracting a list of WaveFunctionComponent from a list of TrialWaveFunction
   */
  static std::vector<WaveFunctionComponent*> extractWFCPtrList(const UPtrVector<TrialWaveFunction>& wf_list, int id);

  static RefVectorWithLeader<WaveFunctionComponent> extractWFCRefList(
      const RefVectorWithLeader<TrialWaveFunction>& wf_list,
      int id);
  /** }@ */

  // helper function for extrating a list of gradients from a list of TrialWaveFunction
  static RefVector<ParticleSet::ParticleGradient> extractGRefList(
      const RefVectorWithLeader<TrialWaveFunction>& wf_list);

  // helper function for extracting a list of laplacian from a list of TrialWaveFunction
  static RefVector<ParticleSet::ParticleLaplacian> extractLRefList(
      const RefVectorWithLeader<TrialWaveFunction>& wf_list);

  std::unique_ptr<TWFFastDerivWrapper> twf_fastderiv_;
};

} // namespace qmcplusplus
#endif

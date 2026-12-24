//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2019 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Raymond Clay, Sandia National Laboratories
//
// File created by: Raymond Clay, rclay@sandia.gov, Sandia National Laboratories
//////////////////////////////////////////////////////////////////////////////////////


/**@file ACForce.h
 *@brief Declaration of ACForce, Assaraf-Caffarel ZVZB style force estimation.
 */
#ifndef QMCPLUSPLUS_ACFORCE_H
#define QMCPLUSPLUS_ACFORCE_H

#include "QMCHamiltonians/OperatorBase.h"
#include "QMCWaveFunctions/TrialWaveFunction.h"
#include "QMCHamiltonians/QMCHamiltonian.h"
#include "QMCHamiltonians/SpaceWarpTransformation.h"

namespace qmcplusplus
{
/** Assaraf-Caffarel force operator
 * Unlike most OperatorBase derived classes, it requires call Hamiltonian functions.
 * To workaround the limitation of OperatorBase, it captures a QMCHamiltonian object reference via the constructor
 * or add2Hamiltonian which wraps the usual makeClone function with a QMCHamiltonian object reference added.
 * This is quite ungly but that is how things currently work.
 */
class ACForce : public OperatorBase
{
public:
  using Forces           = ParticleSet::ParticlePos;
  using ParticleGradient = ParticleSet::ParticleGradient;
  /** Constructor **/
  ACForce(ParticleSet& source, ParticleSet& target, TrialWaveFunction& psi, QMCHamiltonian& H);

  /** Destructor, "final" triggers a clang warning **/
  ~ACForce() override = default;

  std::string getClassName() const override { return "ACForce"; }

  /** I/O Routines */
  bool put(xmlNodePtr cur) final;

  bool get(std::ostream& os) const final;

  /** Cloning **/
  //We don't actually use this makeClone method.  We just put an APP_ABORT here
  std::unique_ptr<OperatorBase> makeClone(ParticleSet& qp, const TrialWaveFunction& psi) const final;

  //Not derived from base class.  But we need it to properly set the Hamiltonian reference.
  std::unique_ptr<OperatorBase> makeClone(ParticleSet& qp, TrialWaveFunction& psi, QMCHamiltonian& H) const;

  void addObservables(PropertySetType& plist, BufferType& collectables) final;

  void setObservables(PropertySetType& plist) final;

  void setParticlePropertyList(PropertySetType& plist, int offset) final;

  /** Since we store a reference to QMCHamiltonian, the baseclass method add2Hamiltonian 
 *  isn't sufficient.  We override it here. **/
  void add2Hamiltonian(ParticleSet& qp, TrialWaveFunction& psi, QMCHamiltonian& targetH) const final;

  /** Computes multiplicative regularizer f(G,epsilon) according to Pathak-Wagner arXiv:2002.01434 .
  * G estimates proximity to node, and f(G,epsilon) in that paper is used to scale all values.   
  * \param[in] G, nabla_i ln(Psi), so vector of all electron gradients. 
  * \param[in] epsilon, regularizer parameter.
  * \return Value of regularizer f(G,epsilon).
  */
  static RealType compute_regularizer_f(const ParticleGradient& G, const RealType epsilon);

  /** Evaluate **/
  Return_t evaluate(TrialWaveFunction& psi, ParticleSet& P) final;

private:
  ///Finite difference timestep
  RealType delta_;

  //** Internal variables **/
  //  I'm assuming that ions and the hamiltonian are bound to this
  //  instantiation.  Making sure no crosstalk happens is the job of whatever clones this.
  ParticleSet& ions_; // can ions_ make const?
  QMCHamiltonian& ham_;

  ///For indexing observables
  IndexType first_force_index_;

  ///Algorithm/feature switches
  bool useSpaceWarp_;
  bool fastDerivatives_;

  ///The space warp transformation class.
  SpaceWarpTransformation swt_;

  //Pathak-Wagner regularizer parameters.
  RealType reg_epsilon_;
  RealType f_epsilon_;

  ///Temporary Nion x 3 dimensional arrays for force storage.
  Forces hf_force_;
  Forces pulay_force_;
  Forces wf_grad_;
  Forces sw_pulay_;
  Forces sw_grad_;
};

} // namespace qmcplusplus
#endif

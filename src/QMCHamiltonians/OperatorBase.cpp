//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2022 QMCPACK developers.
//
// File developed by: Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Jaron T. Krogel, krogeljt@ornl.gov, Oak Ridge National Laboratory
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//                    Peter W. Doak, doakpw@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


/**@file
 *@brief Definition of OperatorBase
 */
#include "Message/Communicate.h"
#include "OperatorBase.h"
#include "QMCHamiltonians/QMCHamiltonian.h"

namespace qmcplusplus
{
// PUBLIC

OperatorBase::OperatorBase()
    : value_(0.0),
      my_index_(-1),
      t_walker_(0),
#if !defined(REMOVE_TRACEMANAGER)
      streaming_particles_(false),
      have_required_traces_(false),
      streaming_scalars_(false),
#endif
      quantum_domain_(NO_QUANTUM_DOMAIN),
      energy_domain_(NO_ENERGY_DOMAIN)
{
  update_mode_.set(PRIMARY, 1);
}

std::bitset<8>& OperatorBase::getUpdateMode() noexcept { return update_mode_; }

OperatorBase::Return_t OperatorBase::getValue() const noexcept { return value_; }

std::string OperatorBase::getName() const noexcept { return name_; }

void OperatorBase::setName(const std::string name) noexcept { name_ = name; }

#if !defined(REMOVE_TRACEMANAGER)
TraceRequest& OperatorBase::getRequest() noexcept { return request_; }
#endif

////////  FUNCTIONS ////////////////
void OperatorBase::addObservables(PropertySetType& plist, BufferType& collectables) { addValue(plist); }

void OperatorBase::registerObservables(std::vector<ObservableHelper>& h5desc, hdf_archive& file) const
{
  const bool collect = update_mode_.test(COLLECTABLE);
  //exclude collectables
  if (!collect)
  {
    h5desc.emplace_back(hdf_path{name_});
    auto& oh = h5desc.back();
    std::vector<int> onedim(1, 1);
    oh.set_dimensions(onedim, my_index_);
  }
}

void OperatorBase::registerCollectables(std::vector<ObservableHelper>& h5desc, hdf_archive& file) const {}

void OperatorBase::setObservables(PropertySetType& plist) { plist[my_index_] = value_; }

void OperatorBase::setParticlePropertyList(PropertySetType& plist, int offset) { plist[my_index_ + offset] = value_; }

void OperatorBase::setHistories(Walker_t& ThisWalker) { t_walker_ = &(ThisWalker); }

OperatorBase::Return_t OperatorBase::evaluateDeterministic(TrialWaveFunction& psi, ParticleSet& P)
{
  return evaluate(psi, P);
}

void OperatorBase::mw_evaluate(const RefVectorWithLeader<OperatorBase>& o_list,
                               const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                               const RefVectorWithLeader<ParticleSet>& p_list) const
{
  assert(this == &o_list.getLeader());
  for (int iw = 0; iw < o_list.size(); iw++)
    o_list[iw].evaluate(wf_list[iw], p_list[iw]);
}

void OperatorBase::mw_evaluatePerParticle(const RefVectorWithLeader<OperatorBase>& o_list,
                                          const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                                          const RefVectorWithLeader<ParticleSet>& p_list,
                                          const std::vector<ListenerVector<RealType>>& listeners,
                                          const std::vector<ListenerVector<RealType>>& listeners_ions) const
{
  assert(this == &o_list.getLeader());
  mw_evaluate(o_list, wf_list, p_list);
}


void OperatorBase::mw_evaluateWithParameterDerivatives(const RefVectorWithLeader<OperatorBase>& o_list,
                                                       const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                                                       const RefVectorWithLeader<ParticleSet>& p_list,
                                                       const OptVariables& optvars,
                                                       const RecordArray<ValueType>& dlogpsi,
                                                       RecordArray<ValueType>& dhpsioverpsi) const
{
  const int nparam = dlogpsi.getNumOfParams();
  for (int iw = 0; iw < o_list.size(); iw++)
  {
    const Vector<ValueType> dlogpsi_record_view(const_cast<ValueType*>(dlogpsi[iw]), nparam);
    Vector<ValueType> dhpsioverpsi_record_view(dhpsioverpsi[iw], nparam);

    o_list[iw].evaluateValueAndDerivatives(wf_list[iw], p_list[iw], optvars, dlogpsi_record_view,
                                           dhpsioverpsi_record_view);
  }
}

OperatorBase::Return_t OperatorBase::rejectedMove(ParticleSet& P) { return 0; }

OperatorBase::Return_t OperatorBase::evaluateWithToperator(TrialWaveFunction& psi, ParticleSet& P)
{
  return evaluate(psi, P);
}

void OperatorBase::mw_evaluateWithToperator(const RefVectorWithLeader<OperatorBase>& o_list,
                                            const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                                            const RefVectorWithLeader<ParticleSet>& p_list) const
{
  // Only in NLPP evaluateWithToperator doesn't decay to evaluate. All other derived classes don't
  // provide evaluateWithToperator specialization but may provide mw_evaluate optimization.
  // Thus decaying to mw_evaluate is better than decalying to a loop over evaluateWithToperator
  mw_evaluate(o_list, wf_list, p_list);
}

void OperatorBase::mw_evaluatePerParticleWithToperator(
    const RefVectorWithLeader<OperatorBase>& o_list,
    const RefVectorWithLeader<TrialWaveFunction>& wf_list,
    const RefVectorWithLeader<ParticleSet>& p_list,
    const std::vector<ListenerVector<RealType>>& listeners,
    const std::vector<ListenerVector<RealType>>& listeners_ions) const
{
  // This may or may not be what is expected.
  // It the responsibility of the derived type to override this if the
  // desired behavior is instead to call mw_evaluatePerParticle
  mw_evaluateWithToperator(o_list, wf_list, p_list);
}

OperatorBase::Return_t OperatorBase::evaluateValueAndDerivatives(TrialWaveFunction& psi,
                                                                 ParticleSet& P,
                                                                 const OptVariables& optvars,
                                                                 const Vector<ValueType>& dlogpsi,
                                                                 Vector<ValueType>& dhpsioverpsi)
{
  if (dependsOnWaveFunction())
    throw std::logic_error("Bug!! " + getClassName() +
                           "::evaluateValueAndDerivatives"
                           "must be overloaded when the OperatorBase depends on a wavefunction.");

  return evaluate(psi, P);
}

void OperatorBase::evaluateIonDerivs(ParticleSet& P,
                                     ParticleSet& ions,
                                     TrialWaveFunction& psi,
                                     ParticleSet::ParticlePos& hf_term,
                                     ParticleSet::ParticlePos& pulay_term)
{}

void OperatorBase::evaluateStressDerivs(ParticleSet& P,
                                        const int mu,
                                        const int nu,
                                        TrialWaveFunction& psi,
                                        ValueType& hf_term,
                                        ValueType& pulay_term)
{
  hf_term    = ValueType(0.0);
  pulay_term = ValueType(0.0);
}

void OperatorBase::evaluateStressDerivsTensor(ParticleSet& P,
                                              TrialWaveFunction& psi,
                                              Tensor<RealType, OHMMS_DIM>& hf_term,
                                              Tensor<RealType, OHMMS_DIM>& pulay_term)
{
  for (int mu = 0; mu < OHMMS_DIM; ++mu)
    for (int nu = 0; nu < OHMMS_DIM; ++nu)
    {
      ValueType hf_tmp(0.0), pulay_tmp(0.0);
      evaluateStressDerivs(P, mu, nu, psi, hf_tmp, pulay_tmp);
      hf_term(mu, nu)    = std::real(hf_tmp);
      pulay_term(mu, nu) = std::real(pulay_tmp);
    }
}

void OperatorBase::evaluateOneBodyOpMatrixStrainDerivs(ParticleSet& P,
                                                       const TWFFastDerivWrapper& psi,
                                                       StrainBMatrices& Bstrain)
{
  for (int mu = 0; mu < OHMMS_DIM; ++mu)
    for (int nu = 0; nu < OHMMS_DIM; ++nu)
      evaluateOneBodyOpMatrixStrainDeriv(P, psi, mu, nu, Bstrain[mu * OHMMS_DIM + nu]);
}

void OperatorBase::updateSource(ParticleSet& s) {}

OperatorBase::Return_t OperatorBase::getEnsembleAverage() { return 0.0; }

void OperatorBase::createResource(ResourceCollection& collection) const {}

void OperatorBase::acquireResource(ResourceCollection& collection,
                                   const RefVectorWithLeader<OperatorBase>& o_list) const
{}

void OperatorBase::releaseResource(ResourceCollection& collection,
                                   const RefVectorWithLeader<OperatorBase>& o_list) const
{}

void OperatorBase::setRandomGenerator(RandomBase<FullPrecRealType>* rng) {}

void OperatorBase::add2Hamiltonian(ParticleSet& qp, TrialWaveFunction& psi, QMCHamiltonian& targetH) const
{
  std::unique_ptr<OperatorBase> myclone = makeClone(qp, psi);
  if (myclone)
  {
    targetH.addOperator(std::move(myclone), name_, update_mode_[PHYSICAL]);
  }
}

#if !defined(REMOVE_TRACEMANAGER)
void OperatorBase::getRequiredTraces(TraceManager& tm) {};
#endif

// END  FUNCTIONS //

bool OperatorBase::isClassical() const noexcept { return quantum_domain_ == CLASSICAL; }

bool OperatorBase::isQuantum() const noexcept { return quantum_domain_ == QUANTUM; }

bool OperatorBase::isClassicalClassical() const noexcept { return quantum_domain_ == CLASSICAL_CLASSICAL; }

bool OperatorBase::isQuantumClassical() const noexcept { return quantum_domain_ == QUANTUM_CLASSICAL; }

bool OperatorBase::isQuantumQuantum() const noexcept { return quantum_domain_ == QUANTUM_QUANTUM; }

bool OperatorBase::getMode(const int i) const noexcept { return update_mode_[i]; }

bool OperatorBase::isNonLocal() const noexcept { return update_mode_[NONLOCAL]; }

bool OperatorBase::hasListener() const noexcept { return has_listener_; }

#if !defined(REMOVE_TRACEMANAGER)

void OperatorBase::contributeTraceQuantities()
{
  contributeScalarQuantities();
  contributeParticleQuantities();
}

void OperatorBase::checkoutTraceQuantities(TraceManager& tm)
{
  checkoutScalarQuantities(tm);
  checkoutParticleQuantities(tm);
}

void OperatorBase::collectScalarTraces() { collectScalarQuantities(); }

void OperatorBase::deleteTraceQuantities()
{
  deleteScalarQuantities();
  deleteParticleQuantities();
  streaming_scalars_    = false;
  streaming_particles_  = false;
  have_required_traces_ = false;
  request_.reset();
}
#endif

////// PROTECTED FUNCTIONS
#if !defined(REMOVE_TRACEMANAGER)
void OperatorBase::contributeScalarQuantities() { request_.contribute_scalar(name_); }

void OperatorBase::checkoutScalarQuantities(TraceManager& tm)
{
  streaming_scalars_ = request_.streaming_scalar(name_);
  if (streaming_scalars_)
    value_sample_ = tm.checkout_real<1>(name_);
}

void OperatorBase::collectScalarQuantities()
{
  if (streaming_scalars_)
    (*value_sample_)(0) = value_;
}

void OperatorBase::deleteScalarQuantities()
{
  if (streaming_scalars_)
    delete value_sample_;
}

void OperatorBase::contributeParticleQuantities() {};
void OperatorBase::checkoutParticleQuantities(TraceManager& tm) {};
void OperatorBase::deleteParticleQuantities() {};
#endif

void OperatorBase::setEnergyDomain(EnergyDomains edomain)
{
  if (energyDomainValid(edomain))
    energy_domain_ = edomain;
  else
    APP_ABORT("QMCHamiltonainBase::setEnergyDomain\n  input energy domain is invalid");
}

void OperatorBase::setQuantumDomain(QuantumDomains qdomain)
{
  if (quantumDomainValid(qdomain))
    quantum_domain_ = qdomain;
  else
    APP_ABORT("QMCHamiltonainBase::setQuantumDomain\n  input quantum domain is invalid");
}

void OperatorBase::oneBodyQuantumDomain(const ParticleSet& P)
{
  if (P.is_classical())
    quantum_domain_ = CLASSICAL;
  else if (P.is_quantum())
    quantum_domain_ = QUANTUM;
  else
    APP_ABORT("OperatorBase::oneBodyQuantumDomain\n  quantum domain of input particles is invalid");
}

void OperatorBase::twoBodyQuantumDomain(const ParticleSet& P)
{
  if (P.is_classical())
    quantum_domain_ = CLASSICAL_CLASSICAL;
  else if (P.is_quantum())
    quantum_domain_ = QUANTUM_QUANTUM;
  else
    APP_ABORT("OperatorBase::twoBodyQuantumDomain(P)\n  quantum domain of input particles is invalid");
}

void OperatorBase::twoBodyQuantumDomain(const ParticleSet& P1, const ParticleSet& P2)
{
  const bool c1 = P1.is_classical();
  const bool c2 = P2.is_classical();
  const bool q1 = P1.is_quantum();
  const bool q2 = P2.is_quantum();
  if (c1 && c2)
    quantum_domain_ = CLASSICAL_CLASSICAL;
  else if ((q1 && c2) || (c1 && q2))
    quantum_domain_ = QUANTUM_CLASSICAL;
  else if (q1 && q2)
    quantum_domain_ = QUANTUM_QUANTUM;
  else
    APP_ABORT("OperatorBase::twoBodyQuantumDomain(P1,P2)\n  quantum domain of input particles is invalid");
}

void OperatorBase::addValue(PropertySetType& plist)
{
  if (!update_mode_[COLLECTABLE])
    my_index_ = plist.add(name_.c_str());
}

////// PRIVATE FUNCTIONS
bool OperatorBase::energyDomainValid(EnergyDomains edomain) const noexcept { return edomain != NO_ENERGY_DOMAIN; }

bool OperatorBase::quantumDomainValid(QuantumDomains qdomain) const noexcept { return qdomain != NO_QUANTUM_DOMAIN; }

} // namespace qmcplusplus

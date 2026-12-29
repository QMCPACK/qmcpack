//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2025 QMCPACK developers.
//
// File developed by: Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//                    Jaron T. Krogel, krogeljt@ornl.gov, Oak Ridge National Laboratory
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//                    Peter W. Doak, doakpw@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#include "CoulombPotential.h"
#include <numeric>
#include <Resource.h>
#include <ResourceCollection.h>

namespace qmcplusplus
{
using WP       = WalkerProperties::Indexes;
using Return_t = CoulombPotential::Return_t;

struct CoulombPotential::CoulombPotentialMultiWalkerResource : public Resource
{
  CoulombPotentialMultiWalkerResource() : Resource("CoulombPotential") {}

  std::unique_ptr<Resource> makeClone() const override
  {
    return std::make_unique<CoulombPotentialMultiWalkerResource>(*this);
  }

  Vector<RealType> va_samples;
  Vector<RealType> vb_samples;
};

/** Hamiltonian operator for simple particle particle coulomb interaction.
 *
 *  This is more of a problem than you might thing because A can be either electron or ion for AA.
 *  A is ion and B is elec for AB interactions
 *
 *  Because ion (static particles) and elec (dynamic or target particles) aren't on equal footing.
 *  ion's are almost entirely state, elec are passed as arguements.
 *
 *  So this class tries to generically support any particle particle coulomb interaction but consistency isn't
 *  really possible.
 */
CoulombPotential::CoulombPotential(ParticleSet& s, bool active, bool computeForces, bool copy)
    : ForceBase(s, s),
      Pa(active ? nullptr : &s),
      pa_name_(s.getName()),
#if !defined(REMOVE_TRACEMANAGER)
      pa_parent_name_(s.parentName()),
      pb_parent_name_(s.parentName()),
#endif
      myTableIndex(s.addTable(s, DTModes::ALL_OFF)),
      is_AA(true),
      is_active(active),
      nTargets(s.getTotalNum()),
      ComputeForces(computeForces)
{
  setEnergyDomain(POTENTIAL);
  twoBodyQuantumDomain(s, s);
  nCenters = s.getTotalNum();
  prefix_  = "F_AA";

  if (!is_active) //precompute the value
  {
    if (!copy)
      s.update();
    value_ = evaluateAA(s.getDistTableAA(myTableIndex), s.Z.first_address());
    if (ComputeForces)
      evaluateAAForces(s.getDistTableAA(myTableIndex), s.Z.first_address());
  }
}

/** constructor for AB
   * @param s source particleset
   * @param t target particleset
   * @param active if true, new Value is computed whenver evaluate is used.
   * @param ComputeForces is not implemented for AB
   */
CoulombPotential::CoulombPotential(ParticleSet& s, ParticleSet& t, bool active, bool copy)
    : ForceBase(s, t),
      Pa(&s),
      pa_name_(s.getName()),
#if !defined(REMOVE_TRACEMANAGER)
      pa_parent_name_(s.parentName()),
      pb_parent_name_(t.parentName()),
#endif
      myTableIndex(t.addTable(s)),
      is_AA(false),
      is_active(active),
      nTargets(t.getTotalNum()),
      ComputeForces(false)
{
  setEnergyDomain(POTENTIAL);
  twoBodyQuantumDomain(s, t);
  nCenters = s.getTotalNum();
}

std::string CoulombPotential::getClassName() const { return "CoulombPotential"; }

#if !defined(REMOVE_TRACEMANAGER)
void CoulombPotential::contributeParticleQuantities() { request_.contribute_array(name_); }

void CoulombPotential::checkoutParticleQuantities(TraceManager& tm)
{
  streaming_particles_ = request_.streaming_array(name_);
  if (streaming_particles_)
  {
    Va_sample = tm.checkout_real<1>(pa_parent_name_, name_, nCenters);
    if (!is_AA)
    {
      Vb_sample = tm.checkout_real<1>(pb_parent_name_, name_, nTargets);
    }
    else if (!is_active)
    {
      assert(Pa);
      evaluate_spAA(Pa->getDistTableAA(myTableIndex), Pa->Z.first_address());
    }
  }
}

void CoulombPotential::deleteParticleQuantities()
{
  if (streaming_particles_)
  {
    delete Va_sample;
    if (!is_AA)
      delete Vb_sample;
  }
}
#endif

void CoulombPotential::addObservables(PropertySetType& plist, BufferType& collectables)
{
  addValue(plist);
  if (ComputeForces)
    addObservablesF(plist);
}

/** evaluate AA-type interactions */
Return_t CoulombPotential::evaluateAA(const DistanceTableAA& d, const ParticleScalar* restrict Z)
{
  Return_t res = 0.0;
#if !defined(REMOVE_TRACEMANAGER)
  if (streaming_particles_)
    res = evaluate_spAA(d, Z);
  else
#endif
  {
    DistanceTable::DistRow dist(nCenters);
    DistanceTable::DisplRow displ(nCenters);
    for (size_t iat = 1; iat < nCenters; ++iat)
    {
      d.evalRow(d.get_origin(), iat, dist, displ, 0, iat);
      Return_t q = Z[iat];
      for (size_t j = 0; j < iat; ++j)
        res += q * Z[j] / dist[j];
    }
  }
  return res;
}


/** evaluate AA-type forces */
void CoulombPotential::evaluateAAForces(const DistanceTableAA& d, const ParticleScalar* restrict Z)
{
  forces_ = 0.0;
  DistanceTable::DistRow dist(nCenters);
  DistanceTable::DisplRow displ(nCenters);
  for (size_t iat = 1; iat < nCenters; ++iat)
  {
    d.evalRow(d.get_origin(), iat, dist, displ, 0, iat);
    Return_t q = Z[iat];
    for (size_t j = 0; j < iat; ++j)
    {
      forces_[iat] += -q * Z[j] * displ[j] / (dist[j] * dist[j] * dist[j]);
      forces_[j] -= -q * Z[j] * displ[j] / (dist[j] * dist[j] * dist[j]);
    }
  }
}


/** JNKIM: Need to check the precision */
Return_t CoulombPotential::evaluateAB(const DistanceTableAB& d,
                                      const ParticleScalar* restrict Za,
                                      const ParticleScalar* restrict Zb)
{
  constexpr Return_t czero(0);
  Return_t res = czero;
#if !defined(REMOVE_TRACEMANAGER)
  if (streaming_particles_)
    res = evaluate_spAB(d, Za, Zb);
  else
#endif
  {
    const size_t nTargets = d.targets();
    for (size_t b = 0; b < nTargets; ++b)
    {
      const auto& dist = d.getDistRow(b);
      Return_t e       = czero;
      for (size_t a = 0; a < nCenters; ++a)
        e += Za[a] / dist[a];
      res += e * Zb[b];
    }
  }
  return res;
}

Return_t CoulombPotential::evaluate_spAA(const DistanceTableAA& d,
                                         const ParticleScalar* restrict Z,
                                         Vector<RealType>& va_sample)
{
  Return_t res = 0.0;
  Return_t pairpot;
  int num_centers = d.centers();
  std::fill(va_sample.begin(), va_sample.end(), 0.0);
  DistanceTable::DistRow dist(num_centers);
  DistanceTable::DisplRow displ(num_centers);

  for (size_t iat = 1; iat < num_centers; ++iat)
  {
    d.evalRow(d.get_origin(), iat, dist, displ, 0, iat);
    Return_t q = Z[iat];
    for (size_t j = 0; j < iat; ++j)
    {
      pairpot = 0.5 * q * Z[j] / dist[j];
      va_sample[iat] += pairpot;
      va_sample[j] += pairpot;
      res += pairpot;
    }
  }
  res *= 2.0;
  return res;
}

Return_t CoulombPotential::evaluate_spAB(const DistanceTableAB& d,
                                         const ParticleScalar* restrict Za,
                                         const ParticleScalar* restrict Zb,
                                         Vector<RealType>& va_sample,
                                         Vector<RealType>& vb_sample)
{
  Return_t res = 0.0;
  Return_t pairpot;
  std::fill(va_sample.begin(), va_sample.end(), 0.0);
  std::fill(vb_sample.begin(), vb_sample.end(), 0.0);
  const size_t num_targets = d.targets();
  const int num_sources    = d.sources();
  for (size_t b = 0; b < num_targets; ++b)
  {
    const auto& dist = d.getDistRow(b);
    Return_t z       = 0.5 * Zb[b];
    for (size_t a = 0; a < num_sources; ++a)
    {
      pairpot = z * Za[a] / dist[a];
      vb_sample[b] += pairpot;
      va_sample[a] += pairpot;
      res += pairpot;
    }
  }
  res *= 2.0;
  return res;
}

#if !defined(REMOVE_TRACEMANAGER)
/** evaluate AA-type interactions */
Return_t CoulombPotential::evaluate_spAA(const DistanceTableAA& d, const ParticleScalar* restrict Z)
{
  Return_t res = 0.0;
  Return_t pairpot;
  Array<RealType, 1>& Va_samp = *Va_sample;
  Va_samp                     = 0.0;
  DistanceTable::DistRow dist(nCenters);
  DistanceTable::DisplRow displ(nCenters);
  for (size_t iat = 1; iat < nCenters; ++iat)
  {
    d.evalRow(d.get_origin(), iat, dist, displ, 0, iat);
    Return_t q = Z[iat];
    for (size_t j = 0; j < iat; ++j)
    {
      pairpot = 0.5 * q * Z[j] / dist[j];
      Va_samp(iat) += pairpot;
      Va_samp(j) += pairpot;
      res += pairpot;
    }
  }
  res *= 2.0;
#if defined(TRACE_CHECK)
  auto sptmp           = streaming_particles_;
  streaming_particles_ = false;
  Return_t Vnow        = res;
  Return_t Vsum        = Va_samp.sum();
  Return_t Vorig       = evaluateAA(d, Z);
  if (std::abs(Vorig - Vnow) > TraceManager::trace_tol)
  {
    app_log() << "versiontest: CoulombPotential::evaluateAA()" << std::endl;
    app_log() << "versiontest:   orig:" << Vorig << std::endl;
    app_log() << "versiontest:    mod:" << Vnow << std::endl;
    APP_ABORT("Trace check failed");
  }
  if (std::abs(Vsum - Vnow) > TraceManager::trace_tol)
  {
    app_log() << "accumtest: CoulombPotential::evaluateAA()" << std::endl;
    app_log() << "accumtest:   tot:" << Vnow << std::endl;
    app_log() << "accumtest:   sum:" << Vsum << std::endl;
    APP_ABORT("Trace check failed");
  }
  streaming_particles_ = sptmp;
#endif
  return res;
}


Return_t CoulombPotential::evaluate_spAB(const DistanceTableAB& d,
                                         const ParticleScalar* restrict Za,
                                         const ParticleScalar* restrict Zb)
{
  Return_t res = 0.0;
  Return_t pairpot;
  Array<RealType, 1>& Va_samp = *Va_sample;
  Array<RealType, 1>& Vb_samp = *Vb_sample;
  Va_samp                     = 0.0;
  Vb_samp                     = 0.0;
  const size_t nTargets       = d.targets();
  for (size_t b = 0; b < nTargets; ++b)
  {
    const auto& dist = d.getDistRow(b);
    Return_t z       = 0.5 * Zb[b];
    for (size_t a = 0; a < nCenters; ++a)
    {
      pairpot = z * Za[a] / dist[a];
      Va_samp(a) += pairpot;
      Vb_samp(b) += pairpot;
      res += pairpot;
    }
  }
  res *= 2.0;

#if defined(TRACE_CHECK)
  auto sptmp           = streaming_particles_;
  streaming_particles_ = false;
  Return_t Vnow        = res;
  Return_t Vasum       = Va_samp.sum();
  Return_t Vbsum       = Vb_samp.sum();
  Return_t Vsum        = Vasum + Vbsum;
  Return_t Vorig       = evaluateAB(d, Za, Zb);
  if (std::abs(Vorig - Vnow) > TraceManager::trace_tol)
  {
    app_log() << "versiontest: CoulombPotential::evaluateAB()" << std::endl;
    app_log() << "versiontest:   orig:" << Vorig << std::endl;
    app_log() << "versiontest:    mod:" << Vnow << std::endl;
    APP_ABORT("Trace check failed");
  }
  if (std::abs(Vsum - Vnow) > TraceManager::trace_tol)
  {
    app_log() << "accumtest: CoulombPotential::evaluateAB()" << std::endl;
    app_log() << "accumtest:   tot:" << Vnow << std::endl;
    app_log() << "accumtest:   sum:" << Vsum << std::endl;
    APP_ABORT("Trace check failed");
  }
  if (std::abs(Vasum - Vbsum) > TraceManager::trace_tol)
  {
    app_log() << "sharetest: CoulombPotential::evaluateAB()" << std::endl;
    app_log() << "sharetest:   a share:" << Vasum << std::endl;
    app_log() << "sharetest:   b share:" << Vbsum << std::endl;
    APP_ABORT("Trace check failed");
  }
  streaming_particles_ = sptmp;
#endif
  return res;
}
#endif

void CoulombPotential::updateSource(ParticleSet& s)
{
  if (is_AA)
  {
    value_ = evaluateAA(s.getDistTableAA(myTableIndex), s.Z.first_address());
  }
}

Return_t CoulombPotential::evaluate(ParticleSet& P)
{
  if (is_active)
  {
    if (is_AA)
      value_ = evaluateAA(P.getDistTableAA(myTableIndex), P.Z.first_address());
    else
    {
      assert(Pa);
      value_ = evaluateAB(P.getDistTableAB(myTableIndex), Pa->Z.first_address(), P.Z.first_address());
    }
  }
  return value_;
}

void CoulombPotential::mw_evaluatePerParticle(const RefVectorWithLeader<OperatorBase>& o_list,
                                              const RefVectorWithLeader<ParticleSet>& p_list,
                                              const std::vector<ListenerVector<RealType>>& listeners,
                                              const std::vector<ListenerVector<RealType>>& ion_listeners) const
{
  assert(this == &o_list.getLeader());
  auto& o_leader              = o_list.getCastedLeader<CoulombPotential>();
  auto& mw_res                = o_leader.mw_res_handle_.getResource();
  Vector<RealType>& va_sample = mw_res.va_samples;
  Vector<RealType>& vb_sample = mw_res.vb_samples;
  if (is_AA && !is_active)
    assert(Pa);
  const Return_t static_energy =
      is_AA && !is_active ? evaluate_spAA(Pa->getDistTableAA(myTableIndex), Pa->Z.first_address(), va_sample) : 0;
  for (int iw = 0; iw < o_list.size(); ++iw)
  {
    auto& coulomb_pot = o_list.getCastedElement<CoulombPotential>(iw);
    const ParticleSet& pset = p_list[iw];
    if (is_AA)
    {
      coulomb_pot.value_ = is_active
          ? evaluate_spAA(pset.getDistTableAA(myTableIndex), pset.Z.first_address(), va_sample)
          : static_energy;
      for (const auto& listener : is_active ? listeners : ion_listeners)
        listener.report(iw, name_, va_sample);
    }
    else if (coulomb_pot.is_active)
    {
      assert(coulomb_pot.Pa);
      coulomb_pot.value_ = evaluate_spAB(pset.getDistTableAB(myTableIndex), coulomb_pot.Pa->Z.first_address(),
                                         pset.Z.first_address(), va_sample, vb_sample);
      for (const auto& listener : listeners)
        listener.report(iw, name_, vb_sample);
      for (const auto& listener : ion_listeners)
        listener.report(iw, name_, va_sample);
    }
  }
}

void CoulombPotential::createResource(ResourceCollection& collection, bool has_per_particle_listener) const
{
  auto resource = std::make_unique<CoulombPotentialMultiWalkerResource>();
  resource->va_samples.resize(nCenters);
  if (!is_AA)
    resource->vb_samples.resize(nTargets);
  collection.addResource(std::move(resource));
}

void CoulombPotential::acquireResource(ResourceCollection& collection,
                                       const RefVectorWithLeader<OperatorBase>& o_list) const
{
  o_list.getCastedLeader<CoulombPotential>().mw_res_handle_ =
      collection.lendResource<CoulombPotentialMultiWalkerResource>();
}

void CoulombPotential::releaseResource(ResourceCollection& collection,
                                       const RefVectorWithLeader<OperatorBase>& o_list) const
{
  collection.takebackResource(o_list.getCastedLeader<CoulombPotential>().mw_res_handle_);
}

void CoulombPotential::evaluateIonDerivs(ParticleSet& P,
                                         ParticleSet& ions,
                                         TrialWaveFunction& psi,
                                         ParticleSet::ParticlePos& hf_terms,
                                         ParticleSet::ParticlePos& pulay_terms)
{
  if (!is_active)
    hf_terms -= forces_;
  // No Pulay here
}

bool CoulombPotential::put(xmlNodePtr cur) { return true; }

bool CoulombPotential::get(std::ostream& os) const
{
  if (myTableIndex)
    os << "CoulombAB source=" << pa_name_ << std::endl;
  else
    os << "CoulombAA source/target " << pa_name_ << std::endl;
  return true;
}

void CoulombPotential::setObservables(PropertySetType& plist)
{
  OperatorBase::setObservables(plist);
  if (ComputeForces)
    setObservablesF(plist);
}

void CoulombPotential::setParticlePropertyList(PropertySetType& plist, int offset)
{
  OperatorBase::setParticlePropertyList(plist, offset);
  if (ComputeForces)
    setParticleSetF(plist, offset);
}


std::unique_ptr<OperatorBase> CoulombPotential::makeClone(ParticleSet& qp) const
{
  if (is_AA)
  {
    if (is_active)
      return std::make_unique<CoulombPotential>(qp, true, ComputeForces);
    else
    {
      // Ye Luo April 16th, 2015
      // avoid recomputing ion-ion DistanceTable when reusing ParticleSet
      assert(Pa);
      return std::make_unique<CoulombPotential>(*Pa, false, ComputeForces, true);
    }
  }
  else
  {
    assert(Pa);
    return std::make_unique<CoulombPotential>(*Pa, qp, is_active);
  }
}

} // namespace qmcplusplus

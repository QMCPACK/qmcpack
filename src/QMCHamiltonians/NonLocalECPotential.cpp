//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2022 QMCPACK developers.
//
// File developed by: Ken Esler, kpesler@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Jaron T. Krogel, krogeljt@ornl.gov, Oak Ridge National Laboratory
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//                    Peter W. Doak, doakpw@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#include "NonLocalECPotential.h"

#include <optional>
#include <stdexcept>

#include <DistanceTable.h>
#include <IteratorUtility.h>
#include <ResourceCollection.h>
#include "NonLocalECPComponent.h"
#include "NonLocalTOperator.h"
#include "NLPPJob.h"

namespace qmcplusplus
{

struct NonLocalECPotential::NonLocalECPotentialMultiWalkerResource : public Resource
{
  NonLocalECPotentialMultiWalkerResource() : Resource("NonLocalECPotential") {}

  std::unique_ptr<Resource> makeClone() const override
  { return std::make_unique<NonLocalECPotentialMultiWalkerResource>(*this); }

  ResourceCollection collection{"NLPPcollection"};
  /// a crowds worth of per particle nonlocal ecp potential values
  Matrix<Real> ve_samples;
  Matrix<Real> vi_samples;
};

/** constructor
 *\param ions the positions of the ions
 *\param els the positions of the electrons
 *\param psi trial wavefunction
 */
NonLocalECPotential::NonLocalECPotential(ParticleSet& ions, ParticleSet& els, bool enable_DLA, bool use_VP)
    : ForceBase(ions, els),
      myRNG(nullptr),
      IonConfig(ions),
      use_DLA(enable_DLA),
      vp_(use_VP ? std::make_unique<VirtualParticleSet>(els) : nullptr),
      Peln(els),
      neighbor_lists(els.getTotalNum(), ions.getTotalNum(), PP)
{
  setEnergyDomain(POTENTIAL);
  twoBodyQuantumDomain(IonConfig, els);
  myTableIndex  = els.addTable(IonConfig);
  auto num_ions = IonConfig.getTotalNum();
  PP.resize(num_ions, nullptr);
  prefix_ = "FNL";
  PPset.resize(IonConfig.getSpeciesSet().getTotalNum());
  PulayTerm.resize(num_ions);
  update_mode_.set(NONLOCAL, 1);
  nlpp_jobs.resize(els.groups());
  for (size_t ig = 0; ig < els.groups(); ig++)
  {
    // this should be enough in most calculations assuming that every electron cannot be in more than two pseudo regions.
    nlpp_jobs[ig].reserve(2 * els.groupsize(ig));
  }
}

NonLocalECPotential::NonLocalECPotential(const NonLocalECPotential& nlpp, ParticleSet& els)
    : ForceBase(nlpp.IonConfig, els),
      myRNG(nullptr),
      IonConfig(nlpp.IonConfig),
      use_DLA(nlpp.use_DLA),
      vp_(nlpp.vp_ ? std::make_unique<VirtualParticleSet>(els, nlpp.vp_->getNumDistTables()) : nullptr),
      Peln(els),
      neighbor_lists(nlpp.neighbor_lists)
{
  setEnergyDomain(POTENTIAL);
  twoBodyQuantumDomain(IonConfig, els);
  myTableIndex  = els.addTable(IonConfig);
  auto num_ions = IonConfig.getTotalNum();
  PP.resize(num_ions, nullptr);
  prefix_ = "FNL";
  PPset.resize(IonConfig.getSpeciesSet().getTotalNum());
  PulayTerm.resize(num_ions);
  update_mode_.set(NONLOCAL, 1);
  nlpp_jobs.resize(els.groups());
  for (size_t ig = 0; ig < els.groups(); ig++)
  {
    // this should be enough in most calculations assuming that every electron cannot be in more than two pseudo regions.
    nlpp_jobs[ig].reserve(2 * els.groupsize(ig));
  }
  for (int ig = 0; ig < nlpp.PPset.size(); ++ig)
    if (nlpp.PPset[ig])
      addComponent(ig, std::make_unique<NonLocalECPComponent>(*nlpp.PPset[ig], els));
}

NonLocalECPotential::~NonLocalECPotential() = default;

#if !defined(REMOVE_TRACEMANAGER)
void NonLocalECPotential::contributeParticleQuantities() { request_.contribute_array(name_); }

void NonLocalECPotential::checkoutParticleQuantities(TraceManager& tm)
{
  streaming_particles_ = request_.streaming_array(name_);
  if (streaming_particles_)
  {
    Ve_sample = tm.checkout_real<1>(name_, Peln);
    Vi_sample = tm.checkout_real<1>(name_, IonConfig);
  }
}

void NonLocalECPotential::deleteParticleQuantities()
{
  if (streaming_particles_)
  {
    delete Ve_sample;
    delete Vi_sample;
  }
}
#endif

NonLocalECPotential::Return_t NonLocalECPotential::evaluate(TrialWaveFunction& psi, ParticleSet& P)
{
  evaluateImpl(psi, P, false);
  return value_;
}

NonLocalECPotential::Return_t NonLocalECPotential::evaluateDeterministic(TrialWaveFunction& psi, ParticleSet& P)
{
  evaluateImpl(psi, P, false, true);
  return value_;
}

void NonLocalECPotential::mw_evaluate(const RefVectorWithLeader<OperatorBase>& o_list,
                                      const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                                      const RefVectorWithLeader<ParticleSet>& p_list) const
{ mw_evaluateImpl(o_list, wf_list, p_list, false, std::nullopt); }

NonLocalECPotential::Return_t NonLocalECPotential::evaluateWithToperator(TrialWaveFunction& psi, ParticleSet& P)
{
  evaluateImpl(psi, P, true);
  return value_;
}

void NonLocalECPotential::mw_evaluateWithToperator(const RefVectorWithLeader<OperatorBase>& o_list,
                                                   const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                                                   const RefVectorWithLeader<ParticleSet>& p_list) const
{ mw_evaluateImpl(o_list, wf_list, p_list, true, std::nullopt); }

void NonLocalECPotential::mw_evaluatePerParticle(const RefVectorWithLeader<OperatorBase>& o_list,
                                                 const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                                                 const RefVectorWithLeader<ParticleSet>& p_list,
                                                 const std::vector<ListenerVector<Real>>& listeners,
                                                 const std::vector<ListenerVector<Real>>& listeners_ions) const
{
  std::optional<ListenerOption<Real>> l_opt(std::in_place, listeners, listeners_ions);
  mw_evaluateImpl(o_list, wf_list, p_list, false, l_opt);
}

void NonLocalECPotential::mw_evaluatePerParticleWithToperator(
    const RefVectorWithLeader<OperatorBase>& o_list,
    const RefVectorWithLeader<TrialWaveFunction>& wf_list,
    const RefVectorWithLeader<ParticleSet>& p_list,
    const std::vector<ListenerVector<Real>>& listeners,
    const std::vector<ListenerVector<Real>>& listeners_ions) const
{
  std::optional<ListenerOption<Real>> l_opt(std::in_place, listeners, listeners_ions);
  mw_evaluateImpl(o_list, wf_list, p_list, true, l_opt);
}

void NonLocalECPotential::evaluateImpl(TrialWaveFunction& psi, ParticleSet& P, bool compute_txy_all, bool keep_grid)
{
  if (compute_txy_all)
    tmove_xy_all_.clear();

  value_ = 0.0;
#if !defined(REMOVE_TRACEMANAGER)
  auto& Ve_samp = *Ve_sample;
  auto& Vi_samp = *Vi_sample;
  if (streaming_particles_)
  {
    Ve_samp = 0.0;
    Vi_samp = 0.0;
  }
#endif

  if (!keep_grid)
    for (int ipp = 0; ipp < PPset.size(); ipp++)
      if (PPset[ipp])
        PPset[ipp]->rotateQuadratureGrid(generateRandomRotationMatrix(*myRNG));

  neighbor_lists.clear();
  const auto& myTable = P.getDistTableAB(myTableIndex);
  for (int ig = 0; ig < P.groups(); ++ig) //loop over species
  {
    psi.prepareGroup(P, ig);
    for (int jel = P.first(ig); jel < P.last(ig); ++jel)
    {
      const auto& dist  = myTable.getDistRow(jel);
      const auto& displ = myTable.getDisplRow(jel);
      for (int iat = 0; iat < PP.size(); iat++)
        if (PP[iat] != nullptr && dist[iat] < PP[iat]->getRmax())
        {
          Real pairpot =
              PP[iat]->evaluateOne(P, vp_ ? makeOptionalRef<VirtualParticleSet>(*vp_) : std::nullopt, iat, psi, jel,
                                   dist[iat], -displ[iat],
                                   compute_txy_all ? makeOptionalRef<std::vector<NonLocalData>>(tmove_xy_all_)
                                                   : std::nullopt,
                                   use_DLA);
          neighbor_lists.addElecIonPair(jel, iat);

          value_ += pairpot;
#if !defined(REMOVE_TRACEMANAGER)
          if (streaming_particles_)
          {
            Ve_samp(jel) += 0.5 * pairpot;
            Vi_samp(iat) += 0.5 * pairpot;
          }
#endif
        }
    }
  }

#if !defined(TRACE_CHECK) && !defined(REMOVE_TRACEMANAGER)
  if (streaming_particles_)
  {
    Return_t Vnow = value_;
    Real Visum    = Vi_sample->sum();
    Real Vesum    = Ve_sample->sum();
    Real Vsum     = Vesum + Visum;
    if (std::abs(Vsum - Vnow) > TraceManager::trace_tol)
    {
      app_log() << "accumtest: NonLocalECPotential::evaluate()" << std::endl;
      app_log() << "accumtest:   tot:" << Vnow << std::endl;
      app_log() << "accumtest:   sum:" << Vsum << std::endl;
      APP_ABORT("Trace check failed");
    }
    if (std::abs(Vesum - Visum) > TraceManager::trace_tol)
    {
      app_log() << "sharetest: NonLocalECPotential::evaluate()" << std::endl;
      app_log() << "sharetest:   e share:" << Vesum << std::endl;
      app_log() << "sharetest:   i share:" << Visum << std::endl;
      APP_ABORT("Trace check failed");
    }
  }
#endif
}

void NonLocalECPotential::mw_evaluateImpl(const RefVectorWithLeader<OperatorBase>& o_list,
                                          const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                                          const RefVectorWithLeader<ParticleSet>& p_list,
                                          bool compute_txy_all,
                                          const std::optional<ListenerOption<Real>> listeners,
                                          bool keep_grid)
{
  auto& O_leader           = o_list.getCastedLeader<NonLocalECPotential>();
  ParticleSet& pset_leader = p_list.getLeader();
  const size_t nw          = o_list.size();

  for (size_t iw = 0; iw < nw; iw++)
  {
    auto& O = o_list.getCastedElement<NonLocalECPotential>(iw);
    const ParticleSet& P(p_list[iw]);

    if (compute_txy_all)
      O.tmove_xy_all_.clear();

    if (!keep_grid)
      for (int ipp = 0; ipp < O.PPset.size(); ipp++)
        if (O.PPset[ipp])
          O.PPset[ipp]->rotateQuadratureGrid(generateRandomRotationMatrix(*O.myRNG));

    O.neighbor_lists.clear();
    const auto& myTable = P.getDistTableAB(O.myTableIndex);
    for (int ig = 0; ig < P.groups(); ++ig) //loop over species
    {
      auto& joblist = O.nlpp_jobs[ig];
      joblist.clear();

      for (int jel = P.first(ig); jel < P.last(ig); ++jel)
      {
        const auto& dist  = myTable.getDistRow(jel);
        const auto& displ = myTable.getDisplRow(jel);
        for (int iat = 0; iat < O.PP.size(); iat++)
          if (O.PP[iat] != nullptr && dist[iat] < O.PP[iat]->getRmax())
          {
            O.neighbor_lists.addElecIonPair(jel, iat);
            joblist.emplace_back(iat, jel, dist[iat], -displ[iat]);
          }
      }
    }

    O.value_ = 0.0;
  }

  if (listeners)
  {
    auto& ve_samples = O_leader.mw_res_handle_.getResource().ve_samples;
    auto& vi_samples = O_leader.mw_res_handle_.getResource().vi_samples;
    ve_samples.resize(nw, pset_leader.getTotalNum());
    vi_samples.resize(nw, O_leader.IonConfig.getTotalNum());
  }

  // the VP of the first NonLocalECPComponent is responsible for holding the shared resource.
  auto pp_component = std::find_if(O_leader.PPset.begin(), O_leader.PPset.end(), [](auto& ptr) { return bool(ptr); });
  assert(pp_component != std::end(O_leader.PPset));

  RefVector<NonLocalECPotential> ecp_potential_list;
  RefVectorWithLeader<NonLocalECPComponent> ecp_component_list(**pp_component);
  RefVectorWithLeader<ParticleSet> pset_list(pset_leader);
  RefVectorWithLeader<TrialWaveFunction> psi_list(wf_list.getLeader());

  RefVector<const NLPPJob<Real>> batch_list;
  RefVector<VirtualParticleSet> vp_list;
  std::vector<Real> pairpots(nw);
  RefVector<std::vector<NonLocalData>> tmove_xy_all_batch_list;

  ecp_potential_list.reserve(nw);
  ecp_component_list.reserve(nw);
  pset_list.reserve(nw);
  psi_list.reserve(nw);
  batch_list.reserve(nw);
  tmove_xy_all_batch_list.reserve(nw);
  // crowd walker index of each batch slot; the batch lists are compacted
  std::vector<size_t> walker_index_list;
  walker_index_list.reserve(nw);

  for (int ig = 0; ig < pset_leader.groups(); ++ig) //loop over species
  {
    TrialWaveFunction::mw_prepareGroup(wf_list, p_list, ig);

    // find the max number of jobs of all the walkers
    size_t max_num_jobs = 0;
    for (size_t iw = 0; iw < nw; iw++)
    {
      const auto& O = o_list.getCastedElement<NonLocalECPotential>(iw);
      max_num_jobs  = std::max(max_num_jobs, O.nlpp_jobs[ig].size());
    }

    for (size_t jobid = 0; jobid < max_num_jobs; jobid++)
    {
      ecp_potential_list.clear();
      ecp_component_list.clear();
      pset_list.clear();
      psi_list.clear();
      batch_list.clear();
      tmove_xy_all_batch_list.clear();
      walker_index_list.clear();
      vp_list.reserve(nw);
      for (size_t iw = 0; iw < nw; iw++)
      {
        auto& O = o_list.getCastedElement<NonLocalECPotential>(iw);
        if (jobid < O.nlpp_jobs[ig].size())
        {
          const auto& job = O.nlpp_jobs[ig][jobid];
          ecp_potential_list.push_back(O);
          walker_index_list.push_back(iw);
          ecp_component_list.push_back(*O.PP[job.ion_id]);
          pset_list.push_back(p_list[iw]);
          if (O.vp_)
            vp_list.push_back(*O.vp_);
          psi_list.push_back(wf_list[iw]);
          batch_list.push_back(job);
          if (compute_txy_all)
            tmove_xy_all_batch_list.push_back(O.tmove_xy_all_);
        }
      }

      if (O_leader.vp_)
        NonLocalECPComponent::mw_evaluateOne(ecp_component_list, pset_list, {*O_leader.vp_, std::move(vp_list)},
                                             psi_list, batch_list, pairpots, tmove_xy_all_batch_list,
                                             O_leader.mw_res_handle_.getResource().collection, O_leader.use_DLA);
      else
        // The batch lists are compacted: a walker with no job at this jobid
        // is absent, so they can be shorter than nw. Index by batch slot,
        // matching the accumulation loop below.
        for (size_t j = 0; j < ecp_component_list.size(); j++)
          pairpots[j] =
              ecp_component_list[j].evaluateOne(pset_list[j], std::nullopt, batch_list[j].get().ion_id, psi_list[j],
                                                batch_list[j].get().electron_id, batch_list[j].get().ion_elec_dist,
                                                batch_list[j].get().ion_elec_displ,
                                                compute_txy_all ? makeOptionalRef<std::vector<NonLocalData>>(
                                                                      tmove_xy_all_batch_list[j])
                                                                : std::nullopt,
                                                O_leader.use_DLA);

      // Right now this is just over walker but could and probably should be over a set
      // larger than the walker count.  The easiest way to not complicate the per particle
      // reporting code would be to add the crowd walker index to the nlpp job meta data.
      for (size_t j = 0; j < ecp_potential_list.size(); j++)
      {
        NonLocalECPotential& ecp = ecp_potential_list[j];
        ecp.value_ += pairpots[j];

        if (listeners)
        {
          auto& ve_samples = O_leader.mw_res_handle_.getResource().ve_samples;
          auto& vi_samples = O_leader.mw_res_handle_.getResource().vi_samples;
          const size_t iw  = walker_index_list[j];
          ve_samples(iw, batch_list[j].get().electron_id) += 0.5 * pairpots[j];
          vi_samples(iw, batch_list[j].get().ion_id) += 0.5 * pairpots[j];
        }

#ifdef DEBUG_NLPP_BATCHED
        std::vector<NonLocalData> tmove_xy_dummy;
        Real check_value =
            ecp_component_list[j].evaluateOne(pset_list[j],
                                              ecp.vp_ ? makeOptionalRef<VirtualParticleSet>(*ecp.vp_) : std::nullopt,
                                              batch_list[j].get().ion_id, psi_list[j], batch_list[j].get().electron_id,
                                              batch_list[j].get().ion_elec_dist, batch_list[j].get().ion_elec_displ,
                                              compute_txy_all
                                                  ? makeOptionalRef<std::vector<NonLocalData>>(tmove_xy_dummy)
                                                  : std::nullopt,
                                              O_leader.use_DLA);
        if (std::abs(check_value - pairpots[j]) > 1e-5)
          std::cout << "check " << check_value << " wrong " << pairpots[j] << " diff "
                    << std::abs(check_value - pairpots[j]) << std::endl;
#endif
      }
    }
  }

  if (listeners)
  {
    // Motivation for this repeated definition is to make factoring this listener code out easy
    // and making it ignorable when reading this function.
    auto& ve_samples  = O_leader.mw_res_handle_.getResource().ve_samples;
    auto& vi_samples  = O_leader.mw_res_handle_.getResource().vi_samples;
    int num_electrons = pset_leader.getTotalNum();
    const std::string ion_listener_operator_name{O_leader.getName() + "Ion"};
    for (int iw = 0; iw < nw; ++iw)
    {
      Vector<Real> ve_sample(ve_samples.begin(iw), num_electrons);
      Vector<Real> vi_sample(vi_samples.begin(iw), O_leader.IonConfig.getTotalNum());
      for (const ListenerVector<Real>& listener : listeners->electron_values)
        listener.report(iw, O_leader.getName(), ve_sample);

      for (const ListenerVector<Real>& listener : listeners->ion_values)
        listener.report(iw, ion_listener_operator_name, vi_sample);
    }
    ve_samples = 0.0;
    vi_samples = 0.0;
  }
}

void NonLocalECPotential::evaluateIonDerivs(ParticleSet& P,
                                            ParticleSet& ions,
                                            TrialWaveFunction& psi,
                                            ParticleSet::ParticlePos& hf_terms,
                                            ParticleSet::ParticlePos& pulay_terms)
{
  value_    = 0.0;
  forces_   = 0;
  PulayTerm = 0;

  const auto& myTable = P.getDistTableAB(myTableIndex);
  for (int ig = 0; ig < P.groups(); ++ig) //loop over species
  {
    psi.prepareGroup(P, ig);
    for (int jel = P.first(ig); jel < P.last(ig); ++jel)
    {
      const auto& dist  = myTable.getDistRow(jel);
      const auto& displ = myTable.getDisplRow(jel);
      for (int iat = 0; iat < PP.size(); iat++)
        if (PP[iat] != nullptr && dist[iat] < PP[iat]->getRmax())
          value_ +=
              PP[iat]->evaluateOneWithForces(P, vp_ ? makeOptionalRef<VirtualParticleSet>(*vp_) : std::nullopt, ions,
                                             iat, psi, jel, dist[iat], -displ[iat], forces_[iat], PulayTerm);
    }
  }

  hf_terms -= forces_;
  pulay_terms -= PulayTerm;
}

void NonLocalECPotential::computeOneElectronTxy(TrialWaveFunction& psi,
                                                ParticleSet& P,
                                                const int ref_elec,
                                                std::vector<NonLocalData>& tmove_xy)
{
  tmove_xy.clear();
  const auto& myTable = P.getDistTableAB(myTableIndex);
  const auto& dist    = myTable.getDistRow(ref_elec);
  const auto& displ   = myTable.getDisplRow(ref_elec);
  for (const int iat : neighbor_lists.getNeighboringIons(ref_elec))
    PP[iat]->evaluateOne(P, vp_ ? makeOptionalRef<VirtualParticleSet>(*vp_) : std::nullopt, iat, psi, ref_elec,
                         dist[iat], -displ[iat], tmove_xy, use_DLA);
}

void NonLocalECPotential::evaluateOneBodyOpMatrix(ParticleSet& P,
                                                  const TWFFastDerivWrapper& psi,
                                                  std::vector<ValueMatrix>& B)
{
  bool keepGrid = true;
  for (int ipp = 0; ipp < PPset.size(); ipp++)
    if (PPset[ipp])
      if (!keepGrid)
        PPset[ipp]->rotateQuadratureGrid(generateRandomRotationMatrix(*myRNG));

  const auto& myTable = P.getDistTableAB(myTableIndex);
  for (int ig = 0; ig < P.groups(); ++ig) //loop over species
  {
    for (int jel = P.first(ig); jel < P.last(ig); ++jel)
    {
      const auto& dist  = myTable.getDistRow(jel);
      const auto& displ = myTable.getDisplRow(jel);
      for (int iat = 0; iat < PP.size(); iat++)
        if (PP[iat] != nullptr && dist[iat] < PP[iat]->getRmax())
          PP[iat]->evaluateOneBodyOpMatrixContribution(P, iat, psi, jel, dist[iat], -displ[iat], B);
    }
  }
}

void NonLocalECPotential::evaluateOneBodyOpMatrixForceDeriv(ParticleSet& P,
                                                            ParticleSet& source,
                                                            const TWFFastDerivWrapper& psi,
                                                            const int iat_source,
                                                            std::vector<std::vector<ValueMatrix>>& Bforce)
{
  bool keepGrid = true;
  for (int ipp = 0; ipp < PPset.size(); ipp++)
    if (PPset[ipp])
      if (!keepGrid)
        PPset[ipp]->rotateQuadratureGrid(generateRandomRotationMatrix(*myRNG));

  const auto& myTable = P.getDistTableAB(myTableIndex);
  for (int ig = 0; ig < P.groups(); ++ig) //loop over species
  {
    for (int jel = P.first(ig); jel < P.last(ig); ++jel)
    {
      const auto& dist  = myTable.getDistRow(jel);
      const auto& displ = myTable.getDisplRow(jel);
      for (int iat = 0; iat < PP.size(); iat++)
        if (PP[iat] != nullptr && dist[iat] < PP[iat]->getRmax())
          PP[iat]->evaluateOneBodyOpMatrixdRContribution(P, source, iat, iat_source, psi, jel, dist[iat], -displ[iat],
                                                         Bforce);
    }
  }
}

void NonLocalECPotential::evaluateOneBodyOpMatrixStrainDerivs(ParticleSet& P,
                                                              const TWFFastDerivWrapper& psi,
                                                              StrainBMatrices& Bstrain)
{
  if (!vp_)
    throw std::runtime_error("NonLocalECPotential::evaluateOneBodyOpMatrixStrainDeriv requires a "
                             "VirtualParticleSet. Set algorithm=\"batched\" on the pseudopotential pairpot "
                             "when using the strain estimator.");

  // The strain kernels read the virtual-move distance tables only on the host (Jastrow strain ratios); offload
  // tables would cost two kernel launches per electron-ion pair.  Same table order as vp_.
  if (!strain_vp_)
    strain_vp_ = std::make_unique<VirtualParticleSet>(P, vp_->getNumDistTables(), true);

  struct StrainPair
  {
    int jel;
    int iat;
    RealType r;
    PosType dr;
    int row;
  };
  const int ngroups = psi.numGroups(); // indexed by TWF group (sid), like Bstrain[c]
  std::vector<std::vector<StrainPair>> pairs(ngroups);
  std::vector<std::vector<PosType>> positions(ngroups);
  const auto& myTable = P.getDistTableAB(myTableIndex);
  for (int ig = 0; ig < P.groups(); ++ig)
  {
    const int sid = psi.getTWFGroupIndex(ig);
    for (int jel = P.first(ig); jel < P.last(ig); ++jel)
    {
      const auto& dist  = myTable.getDistRow(jel);
      const auto& displ = myTable.getDisplRow(jel);
      for (int iat = 0; iat < PP.size(); iat++)
        if (PP[iat] != nullptr && dist[iat] < PP[iat]->getRmax())
        {
          pairs[sid].push_back({jel, iat, dist[iat], -displ[iat], static_cast<int>(positions[sid].size())});
          PP[iat]->appendQuadraturePositions(P, jel, dist[iat], -displ[iat], positions[sid]);
        }
    }
  }
  // orbitals at every quadrature point of a group in one call where supported (offload splines)
  std::vector<ValueMatrix> phi_all(ngroups), lapl_all(ngroups);
  std::vector<GradMatrix> grad_all(ngroups);
  std::vector<char> have_all(ngroups, 0);
  for (int sid = 0; sid < ngroups; ++sid)
    if (!positions[sid].empty())
    {
      // the outputs are sized by the orbital set only if it supports the call: orbital sets without a batched
      // evaluation return false and must not cost the (number of quadrature points) x (number of orbitals) storage
      have_all[sid] =
          psi.getSPOSet(sid)->evaluateVGLAtPositions(positions[sid], phi_all[sid], grad_all[sid], lapl_all[sid]);
    }
  for (int sid = 0; sid < ngroups; ++sid)
    for (const auto& pr : pairs[sid])
      PP[pr.iat]->evaluateOneBodyOpMatrixStrainContributions(P, *strain_vp_, pr.iat, psi, pr.jel, pr.r, pr.dr, Bstrain,
                                                             have_all[sid] ? &phi_all[sid] : nullptr,
                                                             have_all[sid] ? &grad_all[sid] : nullptr, pr.row);
}

void NonLocalECPotential::evaluateOneBodyOpMatrixStrainDeriv(ParticleSet& P,
                                                             const TWFFastDerivWrapper& psi,
                                                             const int mu,
                                                             const int nu,
                                                             std::vector<ValueMatrix>& Bstrain)
{
  // Single-component entry point: evaluate every component into scratch matrices shaped like Bstrain,
  // then add the requested one.
  StrainBMatrices scratch;
  for (auto& comp : scratch)
  {
    comp.resize(Bstrain.size());
    for (size_t ig = 0; ig < Bstrain.size(); ++ig)
    {
      comp[ig].resize(Bstrain[ig].rows(), Bstrain[ig].cols());
      comp[ig] = ValueType(0.0);
    }
  }
  evaluateOneBodyOpMatrixStrainDerivs(P, psi, scratch);
  const auto& mine = scratch[mu * OHMMS_DIM + nu];
  for (size_t ig = 0; ig < Bstrain.size(); ++ig)
    for (int i = 0; i < Bstrain[ig].rows(); ++i)
      for (int j = 0; j < Bstrain[ig].cols(); ++j)
        Bstrain[ig](i, j) += mine[ig](i, j);
}

int NonLocalECPotential::makeNonLocalMovesPbyP(TrialWaveFunction& psi, ParticleSet& P, NonLocalTOperator& move_op)
{
  auto& RandomGen(*myRNG);
  auto& nonLocalOps = move_op;

  int NonLocalMoveAccepted = 0;
  if (move_op.getMoveKind() == TmoveKind::V0)
  {
    const NonLocalData* oneTMove = nonLocalOps.selectMove(RandomGen(), tmove_xy_all_);
    //make a non-local move
    if (oneTMove)
    {
      const int iat = oneTMove->PID;
      psi.prepareGroup(P, P.getGroupID(iat));
      GradType grad_iat;
      if (P.makeMoveAndCheck(iat, oneTMove->Delta) && psi.calcRatioGrad(P, iat, grad_iat) != ValueType(0))
      {
        psi.acceptMove(P, iat, true);
        P.acceptMove(iat);
        NonLocalMoveAccepted++;
      }
    }
  }
  else if (move_op.getMoveKind() == TmoveKind::V1)
  {
    GradType grad_iat;
    std::vector<NonLocalData> tmove_xy;
    //make a non-local move per particle
    for (int ig = 0; ig < P.groups(); ++ig) //loop over species
    {
      psi.prepareGroup(P, ig);
      for (int iat = P.first(ig); iat < P.last(ig); ++iat)
      {
        computeOneElectronTxy(psi, P, iat, tmove_xy);
        const NonLocalData* oneTMove = nonLocalOps.selectMove(RandomGen(), tmove_xy);
        if (oneTMove)
        {
          if (P.makeMoveAndCheck(iat, oneTMove->Delta) && psi.calcRatioGrad(P, iat, grad_iat) != ValueType(0))
          {
            psi.acceptMove(P, iat, true);
            P.acceptMove(iat);
            NonLocalMoveAccepted++;
          }
        }
      }
    }
  }
  else if (move_op.getMoveKind() == TmoveKind::V3)
  {
    elecTMAffected.assign(P.getTotalNum(), false);
    nonLocalOps.groupByElectron(P.getTotalNum(), tmove_xy_all_);
    GradType grad_iat;
    std::vector<NonLocalData> tmove_xy;
    //make a non-local move per particle
    for (int ig = 0; ig < P.groups(); ++ig) //loop over species
    {
      psi.prepareGroup(P, ig);
      for (int iat = P.first(ig); iat < P.last(ig); ++iat)
      {
        const NonLocalData* oneTMove;
        if (elecTMAffected[iat])
        {
          // recompute Txy for the given electron effected by T-moves
          computeOneElectronTxy(psi, P, iat, tmove_xy);
          oneTMove = nonLocalOps.selectMove(RandomGen(), tmove_xy);
        }
        else
          oneTMove = nonLocalOps.selectMove(RandomGen(), iat);
        if (oneTMove)
        {
          if (P.makeMoveAndCheck(iat, oneTMove->Delta) && psi.calcRatioGrad(P, iat, grad_iat) != ValueType(0))
          {
            psi.acceptMove(P, iat, true);
            // mark all affected electrons
            neighbor_lists.markAffectedElecs(P.getDistTableAB(myTableIndex), iat, elecTMAffected);
            P.acceptMove(iat);
            NonLocalMoveAccepted++;
          }
        }
      }
    }
  }

  if (NonLocalMoveAccepted > 0)
  {
    psi.completeUpdates();
    // this step also updates electron positions on the device.
    P.donePbyP(true);
  }

  return NonLocalMoveAccepted;
}

std::vector<int> NonLocalECPotential::mw_makeNonLocalMovesPbyP(const RefVectorWithLeader<OperatorBase>& o_list,
                                                               const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                                                               const RefVectorWithLeader<ParticleSet>& p_list,
                                                               NonLocalTOperator& move_op)
{
  const size_t nw = o_list.size();
  std::vector<int> num_accepted(nw, 0);

  if (move_op.getMoveKind() != TmoveKind::V1)
  {
    for (size_t iw = 0; iw < nw; iw++)
      num_accepted[iw] =
          o_list.getCastedElement<NonLocalECPotential>(iw).makeNonLocalMovesPbyP(wf_list[iw], p_list[iw], move_op);
    return num_accepted;
  }

  auto& O_leader           = o_list.getCastedLeader<NonLocalECPotential>();
  ParticleSet& pset_leader = p_list.getLeader();

  // per-walker candidate lists and single-electron job lists, rebuilt per electron
  std::vector<std::vector<NonLocalData>> tmove_xy(nw);
  std::vector<std::vector<NLPPJob<Real>>> jel_jobs(nw);

  auto pp_component = std::find_if(O_leader.PPset.begin(), O_leader.PPset.end(), [](auto& ptr) { return bool(ptr); });
  assert(pp_component != std::end(O_leader.PPset));

  // generate random numbers in the order exactly the same as serialization code path.
  // Note that: O.myRNG of the same batch are exactly identical and thus the order matters.
  // ad-hoc allocating rng_vals memory is sub-optimal and needs to be taken care.
  Matrix<RealType> rng_vals(nw, pset_leader.getTotalNum());
  for (int iw = 0; iw < rng_vals.rows(); iw++)
  {
    auto& O = o_list.getCastedElement<NonLocalECPotential>(iw);
    for (int jel = 0; jel < rng_vals.cols(); jel++)
      rng_vals[iw][jel] = (*O.myRNG)();
  }

  RefVectorWithLeader<NonLocalECPComponent> ecp_component_list(**pp_component);
  RefVectorWithLeader<ParticleSet> pset_list(pset_leader);
  RefVectorWithLeader<TrialWaveFunction> psi_list(wf_list.getLeader());
  RefVector<const NLPPJob<Real>> batch_list;
  RefVector<std::vector<NonLocalData>> tmove_xy_batch_list;
  RefVector<VirtualParticleSet> vp_list;
  std::vector<Real> pairpots(nw);

  ecp_component_list.reserve(nw);
  pset_list.reserve(nw);
  psi_list.reserve(nw);
  batch_list.reserve(nw);
  tmove_xy_batch_list.reserve(nw);

  for (int ig = 0; ig < pset_leader.groups(); ++ig) //loop over species
  {
    TrialWaveFunction::mw_prepareGroup(wf_list, p_list, ig);

    for (int jel = pset_leader.first(ig); jel < pset_leader.last(ig); ++jel)
    {
      // candidate ratio evaluations of this electron, batched across walkers.
      // Neighbor lists are the ones built at the preceding energy evaluation,
      // matching the single-walker sweep; distances are read fresh so accepts
      // of earlier electrons in this sweep are seen.
      size_t max_num_jobs = 0;
      for (size_t iw = 0; iw < nw; iw++)
      {
        auto& O = o_list.getCastedElement<NonLocalECPotential>(iw);
        const ParticleSet& P(p_list[iw]);
        auto& jobs = jel_jobs[iw];
        jobs.clear();
        tmove_xy[iw].clear();
        const auto& myTable = P.getDistTableAB(O.myTableIndex);
        const auto& dist    = myTable.getDistRow(jel);
        const auto& displ   = myTable.getDisplRow(jel);
        for (const int iat : O.neighbor_lists.getNeighboringIons(jel))
          jobs.emplace_back(iat, jel, dist[iat], -displ[iat]);
        max_num_jobs = std::max(max_num_jobs, jobs.size());
      }

      for (size_t jobid = 0; jobid < max_num_jobs; jobid++)
      {
        ecp_component_list.clear();
        pset_list.clear();
        psi_list.clear();
        batch_list.clear();
        tmove_xy_batch_list.clear();
        vp_list.clear();
        vp_list.reserve(nw);
        for (size_t iw = 0; iw < nw; iw++)
        {
          auto& O = o_list.getCastedElement<NonLocalECPotential>(iw);
          if (jobid < jel_jobs[iw].size())
          {
            const auto& job = jel_jobs[iw][jobid];
            ecp_component_list.push_back(*O.PP[job.ion_id]);
            pset_list.push_back(p_list[iw]);
            if (O.vp_)
              vp_list.push_back(*O.vp_);
            psi_list.push_back(wf_list[iw]);
            batch_list.push_back(job);
            tmove_xy_batch_list.push_back(tmove_xy[iw]);
          }
        }

        if (O_leader.vp_)
          NonLocalECPComponent::mw_evaluateOne(ecp_component_list, pset_list, {*O_leader.vp_, std::move(vp_list)},
                                               psi_list, batch_list, pairpots, tmove_xy_batch_list,
                                               O_leader.mw_res_handle_.getResource().collection, O_leader.use_DLA);
        else
          for (size_t j = 0; j < ecp_component_list.size(); j++)
            ecp_component_list[j].evaluateOne(pset_list[j], std::nullopt, batch_list[j].get().ion_id, psi_list[j],
                                              batch_list[j].get().electron_id, batch_list[j].get().ion_elec_dist,
                                              batch_list[j].get().ion_elec_displ,
                                              makeOptionalRef<std::vector<NonLocalData>>(tmove_xy_batch_list[j]),
                                              O_leader.use_DLA);
      }

      // selection and accepts per walker: identical calls, RNG draw order,
      // and accept bookkeeping as the single-walker v1 sweep
      for (size_t iw = 0; iw < nw; iw++)
      {
        auto& O                      = o_list.getCastedElement<NonLocalECPotential>(iw);
        const NonLocalData* oneTMove = move_op.selectMove(rng_vals[iw][jel], tmove_xy[iw]);
        if (oneTMove)
        {
          TrialWaveFunction& psi = wf_list[iw];
          ParticleSet& P         = p_list[iw];
          GradType grad_iat;
          if (P.makeMoveAndCheck(jel, oneTMove->Delta) && psi.calcRatioGrad(P, jel, grad_iat) != ValueType(0))
          {
            psi.acceptMove(P, jel, true);
            P.acceptMove(jel);
            num_accepted[iw]++;
          }
        }
      }
    }
  }

  for (size_t iw = 0; iw < nw; iw++)
    if (num_accepted[iw] > 0)
    {
      wf_list[iw].completeUpdates();
      // this step also updates electron positions on the device.
      p_list[iw].donePbyP(true);
    }

  return num_accepted;
}

void NonLocalECPotential::addComponent(int groupID, std::unique_ptr<NonLocalECPComponent>&& ppot)
{
  for (int iat = 0; iat < PP.size(); iat++)
    if (IonConfig.GroupID[iat] == groupID)
      PP[iat] = ppot.get();
  PPset[groupID] = std::move(ppot);
}

void NonLocalECPotential::createResource(ResourceCollection& collection) const
{
  auto new_res = std::make_unique<NonLocalECPotentialMultiWalkerResource>();
  if (vp_)
    vp_->createResource(new_res->collection);
  auto resource_index = collection.addResource(std::move(new_res));
}

void NonLocalECPotential::acquireResource(ResourceCollection& collection,
                                          const RefVectorWithLeader<OperatorBase>& o_list) const
{
  auto& O_leader          = o_list.getCastedLeader<NonLocalECPotential>();
  O_leader.mw_res_handle_ = collection.lendResource<NonLocalECPotentialMultiWalkerResource>();
}

void NonLocalECPotential::releaseResource(ResourceCollection& collection,
                                          const RefVectorWithLeader<OperatorBase>& o_list) const
{
  auto& O_leader = o_list.getCastedLeader<NonLocalECPotential>();
  collection.takebackResource(O_leader.mw_res_handle_);
}

std::unique_ptr<OperatorBase> NonLocalECPotential::makeClone(ParticleSet& qp, TrialWaveFunction& psi) const
{ return std::make_unique<NonLocalECPotential>(*this, qp); }

} // namespace qmcplusplus

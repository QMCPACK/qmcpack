//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Raymond Clay III, j.k.rofling@gmail.com, Lawrence Livermore National Laboratory
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#include "RMCUpdateAll.h"
#include "QMCDrivers/DriftOperators.h"
#include "CPU/VectorOps.h"
#include "Concurrency/OpenMP.h"
#include "Configuration.h"
#include "Particle/Reptile.h"
#include <cmath>
#include "OhmmsData/ParameterSet.h"

//////////////////////////////////////////////////////////////////////////
//
//  This driver proposes all-electron moves like in DMCUpdateAll.cpp.
//
//  For H4 and H2 systems, it appears as though the Umrigar pbyp scaled drift has similar instabilities
//  as in the RQMCMultiple.cpp driver.  Hence, the bare propagator with filtered local energies is used.
//
//  The symmetric link action (Ceperley and Pierleoni) is hardcoded into this driver.
//
//////////////////////////////////////////////////////////////////////////////

namespace qmcplusplus
{
using WP = WalkerProperties::Indexes;

/// Constructor.
RMCUpdateAllWithDrift::RMCUpdateAllWithDrift(MCWalkerConfiguration& w,
                                             TrialWaveFunction& psi,
                                             QMCHamiltonian& h,
                                             RandomBase<FullPrecRealType>& rg,
                                             std::vector<int> act,
                                             std::vector<int> tp)
    : QMCUpdateBase(w, psi, h, rg), Action(act), TransProb(tp)
{
  scaleDrift     = false;
  actionType     = SYM_ACTION;
  vmcToDoSteps   = 0;
  equilToDoSteps = 0;
  vmcSteps       = 0;
  equilSteps     = 0;
}

RMCUpdateAllWithDrift::~RMCUpdateAllWithDrift() {}

bool RMCUpdateAllWithDrift::put(xmlNodePtr cur)
{
  QMCUpdateBase::put(cur);
  ParameterSet m_param;
  std::string action   = "SLA";
  std::string usedrift = "no";
  m_param.add(usedrift, "useScaledDrift");
  m_param.add(action, "Action");
  m_param.add(equilSteps, "equilsteps");
  m_param.add(equilSteps, "equilSteps");
  m_param.put(cur);

  bool driftoption = (usedrift == "yes" || usedrift == "Yes" || usedrift == "True" || usedrift == "true");

  if (driftoption)
  {
    scaleDrift = true;
    if (omp_get_thread_num() == 0)
      app_log() << "  Using Umrigar scaled drift\n";
  }
  else
  {
    if (omp_get_thread_num() == 0)
      app_log() << "  Using non-scaled drift\n";
  }

  if (action == "DMC")
  {
    actionType = DMC_ACTION;
    if (omp_get_thread_num() == 0)
      app_log() << "  Using DMC link-action\n";
  }
  else
  {
    if (omp_get_thread_num() == 0)
      app_log() << "  Using Symmetrized Link-Action\n";
  }

  return true;
}

//This performs an all electron VMC step in the current direction of the reptile.
//Performs all evaluations to update the action
void RMCUpdateAllWithDrift::advanceWalkersVMC()
{
  Walker_t& curhead = W.reptile->getHead();
  W.loadWalker(curhead, false);
  if (scaleDrift == true)
    setScaledDriftPbyPandNodeCorr(m_tauovermass, curhead.G, drift);
  else
    assignDrift(m_tauovermass, curhead.G, drift);
  makeGaussRandomWithEngine(deltaR, RandomGen);
  if (!W.makeMoveAllParticlesWithDrift(curhead, drift, deltaR, m_sqrttau))
  {
    ++nReject;
    H.rejectedMove(W, curhead);
    return;
  }

  RealType logpsi(Psi.evaluateLog(W));
  RealType logGf = -0.5 * Dot(deltaR, deltaR);

  W.reptile->saveTransProb(curhead, +1, logGf);

  Walker_t::ParticlePos fromdeltaR(deltaR);

  if (scaleDrift == true)
    setScaledDrift(m_tauovermass, Psi.getG(), drift);
  else
    assignDrift(m_tauovermass, Psi.getG(), drift);
  fromdeltaR     = curhead.R - W.R - drift;
  RealType logGb = -m_oneover2tau * Dot(fromdeltaR, fromdeltaR);

  W.reptile->saveTransProb(W, -1, logGb);

  //Implementing the fixed-node approximation.  If phase difference is not a multiple of 2pi, bounce away from node.
  if (branchEngine->phaseChanged(Psi.getPhaseDiff()))
  {
    ++nReject;
    H.rejectedMove(W, curhead);
    return;
  }
  RealType eloc       = H.evaluate(Psi, W);
  RealType acceptProb = std::exp(logGb - logGf + 2.0 * (logpsi - curhead.Properties(WP::LOGPSI)));

  if (RandomGen() < acceptProb)
  {
    //Assuming the VMC step is fine, we are forcing the move.
    MCWalkerConfiguration::Walker_t& overwriteWalker(W.reptile->getNewHead());

    W.saveWalker(overwriteWalker);
    overwriteWalker.G = Psi.getG();
    overwriteWalker.L = Psi.getL();
    overwriteWalker.Properties(WP::LOCALENERGY) = eloc;
    W.reptile->saveTransProb(overwriteWalker, +1, 0);
    W.reptile->saveTransProb(overwriteWalker, -1, logGb);
    overwriteWalker.resetProperty(logpsi, Psi.getPhase(), eloc);
    H.auxHevaluate(Psi, W, overwriteWalker, true, false); //properties but not collectables.
    H.saveProperty(overwriteWalker.getPropertyBase());
    overwriteWalker.Age = 0;
    ++nAccept;
  }
  else
  {
    ++nReject;
    H.rejectedMove(W, curhead);
    return;
  }
}


void RMCUpdateAllWithDrift::initWalkers(WalkerIter_t it, WalkerIter_t it_end)
{
  IndexType initsteps = W.reptile->nbeads * 2;
  vmcSteps            = W.reptile->nbeads + 1;

  for (; it != it_end; ++it)
  {
    W.R = (*it)->R;
    W.update();
    RealType logpsi(Psi.evaluateLog(W));
    (*it)->G          = Psi.getG();
    (*it)->L          = Psi.getL();
    RealType nodecorr = setScaledDriftPbyPandNodeCorr(Tau, MassInvP, Psi.getG(), drift);
    RealType ene      = H.evaluate(Psi, W);
    H.auxHevaluate(Psi, W);
    (*it)->resetProperty(logpsi, Psi.getPhase(), ene, 0.0, 0.0, nodecorr);
    (*it)->Weight = 1;
    H.saveProperty((*it)->getPropertyBase());
  }


  for (int n = 0; n < initsteps; n++)
    advanceWalkersVMC();
}

void RMCUpdateAllWithDrift::advanceWalker(Walker_t& thisWalker, bool recompute) {}

void RMCUpdateAllWithDrift::advanceWalkers(WalkerIter_t it, WalkerIter_t it_end, bool measure)
{
  if (vmcToDoSteps > 0)
  {
    advanceWalkersVMC();
    vmcToDoSteps--;
  }
  else if (vmcToDoSteps == 0 && equilToDoSteps > 0)
  {
    advanceWalkersRMC();
    equilToDoSteps--;
  }
  else
  {
    advanceWalkersRMC();
  }
}

void RMCUpdateAllWithDrift::advanceWalkersRMC()
{
  Walker_t& curhead    = W.reptile->getHead();
  Walker_t& centerbead = W.reptile->getCenter();

  W.loadWalker(curhead, false);
  if (scaleDrift == true)
    setScaledDrift(m_tauovermass, curhead.G, drift);
  else
    assignDrift(m_tauovermass, curhead.G, drift);
  makeGaussRandomWithEngine(deltaR, RandomGen);
  RealType r2proposed = Dot(deltaR, deltaR);
  if (!W.makeMoveAllParticlesWithDrift(curhead, drift, deltaR, m_sqrttau))
  {
    ++nReject;
    H.rejectedMove(W, curhead);
    curhead.Age += 1;
    W.reptile->flip();
    return;
  }
  RealType logpsi(Psi.evaluateLog(W));
  RealType logGf = -0.5 * Dot(deltaR, deltaR);
  W.reptile->saveTransProb(curhead, +1, logGf);

  Walker_t::ParticlePos fromdeltaR(deltaR);

  if (scaleDrift == true)
    setScaledDrift(m_tauovermass, Psi.getG(), drift);
  else
    assignDrift(m_tauovermass, Psi.getG(), drift);
  fromdeltaR     = curhead.R - W.R - drift;
  RealType logGb = -m_oneover2tau * Dot(fromdeltaR, fromdeltaR);

  W.reptile->saveTransProb(W, -1, logGb);

  Walker_t &lastbead(W.reptile->getTail()), nextlastbead(W.reptile->getNext());
  //Implementing the fixed-node approximation.  If phase difference is not a multiple of 2pi, bounce away from node.
  if (branchEngine->phaseChanged(Psi.getPhaseDiff()))
  {
    ++nReject;
    H.rejectedMove(W, curhead);
    curhead.Age += 1;
    W.reptile->flip();
    return;
  }
  RealType eloc       = H.evaluate(Psi, W);
  RealType acceptProb = 0;

  if (actionType == SYM_ACTION)
  {
    RealType oldhead_e = curhead.Properties(WP::LOCALENERGY);
    RealType oldtail_e = lastbead.Properties(WP::LOCALENERGY);
    RealType newhead_e = eloc;
    RealType newtail_e = nextlastbead.Properties(WP::LOCALENERGY);

    RealType head_forward  = W.reptile->getTransProb(curhead, +1);
    RealType head_backward = W.reptile->getTransProb(W, -1);
    RealType tail_backward = W.reptile->getTransProb(nextlastbead, -1);

    RealType dS_head = branchEngine->symLinkAction(head_forward, head_backward, newhead_e, oldhead_e);
    RealType dS_tail = branchEngine->symLinkAction(W.reptile->getTransProb(lastbead, +1), tail_backward, newtail_e, oldtail_e);

    RealType dS_0 = dS_head - dS_tail +
        (curhead.Properties(WP::LOGPSI) + lastbead.Properties(WP::LOGPSI) - logpsi -
         nextlastbead.Properties(WP::LOGPSI));

    acceptProb = std::exp(-dS_0 + (tail_backward - head_forward));
  }
  else
  {
    RealType dS_head = branchEngine->DMCLinkAction(eloc, curhead.Properties(WP::LOCALENERGY));
    RealType dS_tail =
        branchEngine->DMCLinkAction(lastbead.Properties(WP::LOCALENERGY), nextlastbead.Properties(WP::LOCALENERGY));
    acceptProb = std::min((RealType)1.0, std::exp(-(dS_head - dS_tail)));
  }

  if ((RandomGen() < acceptProb) || curhead.Age >= MaxAge)
  {
    RealType r2accept = r2proposed;
    MCWalkerConfiguration::Walker_t& overwriteWalker(W.reptile->getNewHead());
    if (curhead.Age >= MaxAge)
    {
      app_log() << "\tForce Acceptance...\n";
      equilToDoSteps = equilSteps;
    }
    W.saveWalker(overwriteWalker);
    overwriteWalker.G = Psi.getG();
    overwriteWalker.L = Psi.getL();
    overwriteWalker.Properties(WP::LOCALENERGY) = eloc;
    W.reptile->saveTransProb(overwriteWalker, +1, 0);
    W.reptile->saveTransProb(overwriteWalker, -1, logGb);
    overwriteWalker.resetProperty(logpsi, Psi.getPhase(), eloc);
    overwriteWalker.Properties(WP::R2ACCEPTED) = r2accept;
    overwriteWalker.Properties(WP::R2PROPOSED) = r2proposed;

    H.auxHevaluate(Psi, W, overwriteWalker, true, false); //evaluate properties but not collectables.
    H.saveProperty(overwriteWalker.getPropertyBase());
    overwriteWalker.Age = 0;

    ++nAccept;
  }
  else
  {
    curhead.Properties(WP::R2ACCEPTED)  = 0;
    curhead.Properties(WP::R2PROPOSED)  = r2proposed;
    lastbead.Properties(WP::R2ACCEPTED) = 0;
    ++nReject;
    H.rejectedMove(W, curhead);
    curhead.Age += 1;
    W.reptile->flip();
    return;
  }
  W.loadWalker(centerbead, true);
  W.update(false);                                 //skip S(k) evaluation?  False
  if (!H.getAuxTWFDependentComponents(false, true).empty())
    Psi.evaluateLog(W);
  H.auxHevaluate(Psi, W, centerbead, false, true); //collectables, but not properties
}

void RMCUpdateAllWithDrift::accumulate(WalkerIter_t it, WalkerIter_t it_end)
{
  if (vmcToDoSteps == 0 && equilToDoSteps == 0)
    Estimators->accumulate(W, it, it_end);
}


} // namespace qmcplusplus

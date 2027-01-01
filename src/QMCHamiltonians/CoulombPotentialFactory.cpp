//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Raymond Clay III, j.k.rofling@gmail.com, Lawrence Livermore National Laboratory
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


/**@file HamiltonianFactory.cpp
 *@brief Manage instantiation of Coulomb-related potentials
 */
#include "QMCHamiltonians/HamiltonianFactory.h"
#include "QMCHamiltonians/QMCHamiltonian.h"
#include "QMCHamiltonians/CoulombPotential.h"
#include "QMCHamiltonians/CoulombPBCAA.h"
#include "QMCHamiltonians/CoulombPBCAB.h"
#include "QMCHamiltonians/ForceChiesaPBCAA.h"
#include "OhmmsData/AttributeSet.h"
#include <PlatformSelector.hpp>
#include "Message/UniformCommunicateError.h"

#if OHMMS_DIM == 3
#include "QMCHamiltonians/ECPotentialBuilder.h"
#include "QMCHamiltonians/ForceBase.h"
#include "QMCHamiltonians/BareForce.h"
#include "QMCHamiltonians/ForceCeperley.h"
#include "QMCHamiltonians/ACForce.h"
#include "QMCHamiltonians/ACStress.h"

#if defined(HAVE_LIBFFTW)
#include "QMCHamiltonians/MPC.h"
#endif
#endif

//#include <iostream>
namespace qmcplusplus
{
void HamiltonianFactory::addMPCPotential(xmlNodePtr cur, bool isphysical)
{
#if OHMMS_DIM == 3 && defined(HAVE_LIBFFTW)
  std::string a("e"), title("MPC"), physical("no");
  OhmmsAttributeSet hAttrib;
  double cutoff = 30.0;
  hAttrib.add(title, "id");
  hAttrib.add(title, "name");
  hAttrib.add(cutoff, "cutoff");
  hAttrib.add(physical, "physical");
  hAttrib.put(cur);
  isphysical = (physical == "yes" || physical == "true");

  app_summary() << std::endl;
  app_summary() << "   MPC Potential" << std::endl;
  app_summary() << "   -------------" << std::endl;
  app_summary() << "    Name: " << title << "   Physical : " << physical << std::endl;
  app_summary() << std::endl;

  if (targetPtcl.Density_G.size() == 0)
    throw UniformCommunicateError("HamiltonianFactory::addMPCPotential\n"
                                  "************************\n"
                                  "** Error in MPC setup **\n"
                                  "************************\n"
                                  "    The electron density was not setup by the "
                                  "wave function builder.\n");

  auto mpc = std::make_unique<MPC>(targetPtcl, cutoff);
  targetH->addOperator(std::move(mpc), "MPC", isphysical);
#else
  APP_ABORT(
      "HamiltonianFactory::addMPCPotential MPC is disabled because FFTW3 was not found during the build process.");
#endif // defined(HAVE_LIBFFTW)
}


void HamiltonianFactory::addCoulombPotential(xmlNodePtr cur)
{
  using Return_t = QMCHamiltonian::FullPrecRealType;
  std::string targetInp(targetPtcl.getName());
  std::string sourceInp(targetPtcl.getName());
  std::string title("ElecElec"), pbc("yes");
  bool physical = true;
  OhmmsAttributeSet hAttrib;
  hAttrib.add(title, "id");
  hAttrib.add(title, "name");
  hAttrib.add(targetInp, "target");
  hAttrib.add(sourceInp, "source");
  hAttrib.add(pbc, "pbc");
  hAttrib.add(physical, "physical");
  hAttrib.put(cur);
  const bool applyPBC = (PBCType && pbc == "yes");

  app_summary() << std::endl;
  app_summary() << "   Coulomb Potential" << std::endl;
  app_summary() << "   -----------------" << std::endl;
  app_summary() << "    Name: " << title << "   Type: " << (sourceInp == targetInp ? "AA" : "AB")
                << "   PBC: " << (applyPBC ? "yes" : "no") << std::endl;
  app_summary() << std::endl;

  ParticleSet* ptclA = &targetPtcl;
  if (sourceInp != targetPtcl.getName())
  {
    auto pit(ptclPool.find(sourceInp));
    if (pit == ptclPool.end())
    {
      app_error() << "Missing source ParticleSet" << sourceInp << std::endl;
      APP_ABORT("HamiltonianFactory::addCoulombPotential");
      return;
    }
    ptclA = pit->second.get();
  }

  if (sourceInp == targetInp) // AA type
  {
    std::string forces("no");
    std::string use_gpu;
    std::string precision;
    int offload_dist_rows = 64;
    OhmmsAttributeSet aaAttrib;
    aaAttrib.add(forces, "forces");
    aaAttrib.add(use_gpu, "gpu", CPUOMPTargetSelector::candidate_values);
    aaAttrib.add(precision, "precision");
    aaAttrib.add(offload_dist_rows, "offload_dist_rows");
    aaAttrib.put(cur);
    const bool doForces = (forces == "yes") || (forces == "true");
    if (offload_dist_rows <= 0)
      throw UniformCommunicateError("CoulombPBCAA offload_dist_rows must be positive.");

    if (!applyPBC && ptclA->getTotalNum() == 1)
    {
      app_log() << "  CoulombAA for " << sourceInp << " is not created.  Number of particles == 1 and nonPeriodic"
                << std::endl;
      return;
    }
    // In my opion the ParticleSet should know whether its quantum or
    // not.  In fact in CoulombPBCAA's attached to quantum particule
    // sets are refered to as active and ones with classical
    // particlesets are not.  The assumption here is that classic
    // particles never change position during a qmcrun.
    bool quantum = (sourceInp == targetPtcl.getName());
    app_summary() << "    AA ParticleSet: " << sourceInp << " dynamic particle set: " << (quantum ? "true" : "false")
                  << std::endl;

    if (applyPBC)
    {
      if (use_gpu.empty())
        use_gpu = ptclA->getCoordinates().getKind() == DynamicCoordinateKind::DC_POS_OFFLOAD ? "yes" : "no";

      const bool use_offload = CPUOMPTargetSelector::selectPlatform(use_gpu) == PlatformKind::OMPTARGET;
      Precision dist_prec    = runtime_options_.precision;
      if (!precision.empty())
      {
        if (precision == "fp32")
          dist_prec = Precision::FP32;
        else if (precision == "fp64")
          dist_prec = Precision::FP64;
        else
          throw UniformCommunicateError("CoulombPBCAA precision must be 'fp32' or 'fp64'.");
      }
#if defined(MIXED_PRECISION)
      dist_prec = Precision::FP32;
#endif
      const bool use_fp32_dist = (dist_prec == Precision::FP32);

      if (use_offload)
        app_summary() << "    Running OpenMP offload code path (offload_dist_rows = " << offload_dist_rows
                      << ", precision = " << (use_fp32_dist ? "fp32" : "fp64") << ")." << std::endl;
      if (use_offload && ptclA->getCoordinates().getKind() != DynamicCoordinateKind::DC_POS_OFFLOAD)
        throw std::runtime_error("Requested OpenMP offload in CoulombPBCAA but the particle set has gpu=no.");

      targetH->addOperator(std::make_unique<CoulombPBCAA>(*ptclA, quantum, doForces, use_offload,
                                                          static_cast<size_t>(offload_dist_rows), use_fp32_dist),
                           title, physical);
    }
    else
    {
      targetH->addOperator(std::make_unique<CoulombPotential>(*ptclA, quantum, doForces), title, physical);
    }
  }
  else //X-e type, for X=some other source
  {
    if (applyPBC)
      targetH->addOperator(std::make_unique<CoulombPBCAB>(*ptclA, targetPtcl), title);
    else
      targetH->addOperator(std::make_unique<CoulombPotential>(*ptclA, targetPtcl, true), title);
  }
}

void HamiltonianFactory::addForceHam(xmlNodePtr cur)
{
#if OHMMS_DIM == 3
  std::string a("ion0"), targetName("e"), title("ForceBase"), pbc("yes"), PsiName = "psi0";
  OhmmsAttributeSet hAttrib;
  std::string mode("bare");
  //hAttrib.add(title,"id");
  hAttrib.add(title, "name");
  hAttrib.add(a, "source");
  hAttrib.add(targetName, "target");
  hAttrib.add(pbc, "pbc");
  hAttrib.add(mode, "mode");
  hAttrib.add(PsiName, "psi");
  hAttrib.put(cur);
  app_log() << "HamFac forceBase mode " << mode << std::endl;
  bool applyPBC = (PBCType && pbc == "yes");

  bool quantum = (a == targetPtcl.getName());

  auto pit(ptclPool.find(a));
  if (pit == ptclPool.end())
  {
    app_error() << "Missing source ParticleSet" << a << std::endl;
    return;
  }
  ParticleSet* source = pit->second.get();
  pit                 = ptclPool.find(targetName);
  if (pit == ptclPool.end())
  {
    app_error() << "Missing target ParticleSet" << targetName << std::endl;
    return;
  }
  ParticleSet* target = pit->second.get();
  //bool applyPBC= (PBCType && pbc=="yes");
  if (mode == "bare")
  {
    std::unique_ptr<BareForce> bareforce = std::make_unique<BareForce>(*source, *target);
    bareforce->put(cur);
    targetH->addOperator(std::move(bareforce), title, false);
  }
  else if (mode == "cep")
  {
    if (applyPBC == true)
    {
      std::unique_ptr<ForceChiesaPBCAA> force_chi = std::make_unique<ForceChiesaPBCAA>(*source, *target, true);
      force_chi->put(cur);
      targetH->addOperator(std::move(force_chi), title, false);
    }
    else
    {
      std::unique_ptr<ForceCeperley> force_cep = std::make_unique<ForceCeperley>(*source, *target);
      force_cep->put(cur);
      targetH->addOperator(std::move(force_cep), title, false);
    }
  }
  else if (mode == "acforce")
  {
    app_log() << "Adding Assaraf-Caffarel total force.\n";
    if (!psi_optional_)
      throw UniformCommunicateError(
          "Self-heading overlap estimator requires an explicitly associated wavefunction. Please specify the "
          "wavefunction attribute of the hamiltonian node in the xml input.");
    else
    {
      std::unique_ptr<ACForce> acforce = std::make_unique<ACForce>(*source, *target, *psi_optional_, *targetH);
      acforce->put(cur);
      targetH->addOperator(std::move(acforce), title, false);
    }
  }
  else if (mode == "acstress")
  {
    app_log() << "Adding Assaraf-Caffarel Stress Estimator.\n";
    if (!psi_optional_)
      throw UniformCommunicateError(
          "Assaraf-Caffarel stress estimator requires an explicitly associated wavefunction. Please specify the "
          "wavefunction attribute of the hamiltonian node in the xml input.");
    else
    {
      std::unique_ptr<ACStress> acstress = std::make_unique<ACStress>(*target, *psi_optional_, *targetH);
      acstress->put(cur);
      targetH->addOperator(std::move(acstress), title, false);
    }
  }
  else
  {
    app_error() << "Failed to recognize Force mode " << mode << std::endl;
  }
#endif
}

void HamiltonianFactory::addPseudoPotential(xmlNodePtr cur)
{
#if OHMMS_DIM == 3
  std::string src("i"), title("PseudoPot"), format("xml");
  OhmmsAttributeSet pAttrib;
  pAttrib.add(title, "name");
  pAttrib.add(src, "source");
  pAttrib.add(format, "format"); //temperary tag to switch between format
  pAttrib.put(cur);
  if (format == "old")
  {
    APP_ABORT("pseudopotential Table format is not supported.");
  }
  auto pit(ptclPool.find(src));
  if (pit == ptclPool.end())
  {
    app_error() << "Missing source ParticleSet" << src << std::endl;
    return;
  }
  ParticleSet* ion = pit->second.get();

  app_summary() << std::endl;
  app_summary() << "   Pseudo Potential" << std::endl;
  app_summary() << "   ----------------" << std::endl;
  app_summary() << "    Name: " << title << std::endl;
  app_summary() << std::endl;

  ECPotentialBuilder ecp(*targetH, *ion, targetPtcl, myComm);
  ecp.put(cur);
#else
  APP_ABORT("HamiltonianFactory::addPseudoPotential\n pairpot@type=\"pseudo\" is invalid if DIM != 3");
#endif
}

} // namespace qmcplusplus

//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Yubo "Paul" Yang, yyang173@illinois.edu, University of Illinois at Urbana-Champaign
//
// File created by: Yubo "Paul" Yang, yyang173@illinois.edu, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_test_macros.hpp>
#include "Utilities/for_testing/Catch2Approx.h"

#include "OhmmsData/Libxml2Doc.h"
#include "OhmmsPETE/OhmmsMatrix.h"
#include "Particle/ParticleSet.h"
#include "LongRange/EwaldHandler3D.h"
#include "QMCWaveFunctions/TrialWaveFunction.h"
#include "QMCHamiltonians/StressPBC.h"
#include "Utilities/RuntimeOptions.h"
#include "QMCHamiltonians/CoulombPBCAA.h"
#include "QMCHamiltonians/CoulombPBCAB.h"

#include <algorithm>
#include <cmath>
#include <stdio.h>
#include <string>

using std::string;

namespace qmcplusplus
{
// PBC case
TEST_CASE("Stress BCC H Ewald3D", "[hamiltonian]")
{
  Lattice lattice;
  lattice.BoxBConds = true; // periodic
  lattice.R.diagonal(3.24957306);
  lattice.LR_dim_cutoff = 40;
  lattice.reset();

  const SimulationCell simulation_cell(lattice);
  ParticleSet ions(simulation_cell);
  ParticleSet elec(simulation_cell);

  ions.setName("ion");
  ions.create({2});
  ions.R[0]                     = {0.0, 0.0, 0.0};
  ions.R[1]                     = {1.62478653, 1.62478653, 1.62478653};
  SpeciesSet& ion_species       = ions.getSpeciesSet();
  int pIdx                      = ion_species.addSpecies("H");
  int pChargeIdx                = ion_species.addAttribute("charge");
  ion_species(pChargeIdx, pIdx) = 1;
  ions.resetGroups();
  ions.createSK();
  ions.update();

  elec.setName("elec");
  elec.create({2});
  elec.R[0]                  = {0.4, 0.4, 0.4};
  elec.R[1]                  = {2.02478653, 2.02478653, 2.02478653};
  SpeciesSet& tspecies       = elec.getSpeciesSet();
  int upIdx                  = tspecies.addSpecies("u");
  int chargeIdx              = tspecies.addAttribute("charge");
  int massIdx                = tspecies.addAttribute("mass");
  tspecies(chargeIdx, upIdx) = -1;
  tspecies(massIdx, upIdx)   = 1.0;

  // The call to resetGroups is needed transfer the SpeciesSet
  // settings to the ParticleSet
  elec.resetGroups();
  elec.createSK();

  RuntimeOptions runtime_options;
  TrialWaveFunction psi(runtime_options);

  LRCoulombSingleton::CoulombHandler = std::make_unique<EwaldHandler3D>(ions);
  LRCoulombSingleton::CoulombHandler->initBreakup(ions);
  LRCoulombSingleton::CoulombDerivHandler = std::make_unique<EwaldHandler3D>(ions);
  LRCoulombSingleton::CoulombDerivHandler->initBreakup(ions);

  StressPBC est(ions, elec);

  elec.update();
  psi.evaluateLog(elec);
  est.evaluate(psi, elec);

  // i-i = e-e stress is validated against Quantum Espresso's ewald method
  //  they are also double checked using finite-difference
  CHECK(est.getStressEE()(0, 0) == Approx(-0.01087883));
  CHECK(est.getStressEE()(0, 1) == Approx(0.0));
  CHECK(est.getStressEE()(0, 2) == Approx(0.0));
  CHECK(est.getStressEE()(1, 0) == Approx(0.0));
  CHECK(est.getStressEE()(1, 1) == Approx(-0.01087883));
  CHECK(est.getStressEE()(1, 2) == Approx(0.0));
  CHECK(est.getStressEE()(2, 0) == Approx(0.0));
  CHECK(est.getStressEE()(2, 1) == Approx(0.0));
  CHECK(est.getStressEE()(2, 2) == Approx(-0.01087883));

  //Electron-Ion stress diagonal is internally validated using fd.
  CHECK(est.getStressEI()(0, 0) == Approx(-0.00745376));
  //CHECK(est.getStressEI()(0, 1) == Approx(0.0));
  //CHECK(est.getStressEI()(0, 2) == Approx(0.0));
  //CHECK(est.getStressEI()(1, 0) == Approx(0.0));
  CHECK(est.getStressEI()(1, 1) == Approx(-0.00745376));
  //CHECK(est.getStressEI()(1, 2) == Approx(0.0));
  //CHECK(est.getStressEI()(2, 0) == Approx(0.0));
  //CHECK(est.getStressEI()(2, 1) == Approx(0.0));
  CHECK(est.getStressEI()(2, 2) == Approx(-0.00745376));

  LRCoulombSingleton::CoulombHandler.reset(nullptr);

  LRCoulombSingleton::CoulombDerivHandler.reset(nullptr);
}

TEST_CASE("Coulomb stress derivatives vs StressPBC reference", "[hamiltonian]")
{
  using ValueType = QMCTraits::ValueType;
  using RealType  = QMCTraits::RealType;

  Lattice lattice;
  lattice.BoxBConds = true; // periodic
  lattice.R.diagonal(3.24957306);
  lattice.LR_dim_cutoff = 40;
  lattice.reset();

  const SimulationCell simulation_cell(lattice);
  ParticleSet ions(simulation_cell);
  ParticleSet elec(simulation_cell);

  ions.setName("ion");
  ions.create({2});
  ions.R[0]                           = {0.0, 0.0, 0.0};
  ions.R[1]                           = {1.62478653, 1.62478653, 1.62478653};
  SpeciesSet& ion_species             = ions.getSpeciesSet();
  int ion_sp                          = ion_species.addSpecies("H");
  int ion_charge_idx                  = ion_species.addAttribute("charge");
  ion_species(ion_charge_idx, ion_sp) = 1;
  ions.resetGroups();
  ions.createSK();
  ions.update();

  elec.setName("elec");
  elec.create({2});
  elec.R[0]                            = {0.4, 0.4, 0.4};
  elec.R[1]                            = {2.02478653, 2.02478653, 2.02478653};
  SpeciesSet& elec_species             = elec.getSpeciesSet();
  int upIdx                            = elec_species.addSpecies("u");
  int elec_charge_idx                  = elec_species.addAttribute("charge");
  int elec_mass_idx                    = elec_species.addAttribute("mass");
  elec_species(elec_charge_idx, upIdx) = -1;
  elec_species(elec_mass_idx, upIdx)   = 1.0;
  elec.resetGroups();
  elec.createSK();
  elec.update();

  RuntimeOptions runtime_options;
  TrialWaveFunction psi(runtime_options);

  LRCoulombSingleton::CoulombHandler = std::make_unique<EwaldHandler3D>(ions);
  LRCoulombSingleton::CoulombHandler->initBreakup(ions);
  LRCoulombSingleton::CoulombDerivHandler = std::make_unique<EwaldHandler3D>(ions);
  LRCoulombSingleton::CoulombDerivHandler->initBreakup(ions);

  // Trusted reference
  StressPBC stress_ref(ions, elec);
  elec.update();
  psi.evaluateLog(elec);
  stress_ref.evaluate(psi, elec);

  // New operator-level implementations
  CoulombPBCAA caa_elec(elec, true, true, false);
  // computeForces=false mirrors production runs without forces; dAB must be built lazily for stress
  CoulombPBCAB cab(ions, elec, false);

  for (int mu = 0; mu < OHMMS_DIM; ++mu)
    for (int nu = 0; nu < OHMMS_DIM; ++nu)
    {
      ValueType hf_tmp(0.0), pulay_tmp(0.0);
      app_log() << " mu=" << mu << " nu=" << nu << std::endl;
      // electron-electron
      caa_elec.evaluateStressDerivs(elec, mu, nu, psi, hf_tmp, pulay_tmp);
      CHECK(std::real(hf_tmp) == Approx(-34.3145981159 * stress_ref.getStressEE()(mu, nu)));
      CHECK(std::real(pulay_tmp) == Approx(0.0));

      // electron-ion
      hf_tmp    = ValueType(0.0);
      pulay_tmp = ValueType(0.0);
      cab.evaluateStressDerivs(elec, mu, nu, psi, hf_tmp, pulay_tmp);
      CHECK(std::real(hf_tmp) == Approx(-34.3145981159 * stress_ref.getStressEI()(mu, nu)));
      CHECK(std::real(pulay_tmp) == Approx(0.0));
    }

  // The all-components entry point evaluateStressDerivsTensor must reproduce evaluateStressDerivs for every
  // component (electron-electron and electron-ion).
  {
    Tensor<RealType, OHMMS_DIM> hf_ee, pulay_ee, hf_ei, pulay_ei;
    hf_ee    = 0.0;
    pulay_ee = 0.0;
    hf_ei    = 0.0;
    pulay_ei = 0.0;
    caa_elec.evaluateStressDerivsTensor(elec, psi, hf_ee, pulay_ee);
    cab.evaluateStressDerivsTensor(elec, psi, hf_ei, pulay_ei);
    for (int mu = 0; mu < OHMMS_DIM; ++mu)
      for (int nu = 0; nu < OHMMS_DIM; ++nu)
      {
        CAPTURE(mu, nu);
        ValueType hf_single(0.0), pulay_single(0.0);
        caa_elec.evaluateStressDerivs(elec, mu, nu, psi, hf_single, pulay_single);
        CHECK(hf_ee(mu, nu) == std::real(hf_single));
        CHECK(pulay_ee(mu, nu) == std::real(pulay_single));
        cab.evaluateStressDerivs(elec, mu, nu, psi, hf_single, pulay_single);
        CHECK(hf_ei(mu, nu) == std::real(hf_single));
        CHECK(pulay_ei(mu, nu) == std::real(pulay_single));
      }
  }

  // The ion-ion tensor depends only on the ions and the lattice: the operator caches it.  Repeated calls return the
  // same tensor, the tensor equals a fresh evaluation, and moving an ion invalidates the cache.
  {
    CoulombPBCAA caa_ion(ions, false, true, false);
    ions.update();

    auto compare_with_fresh = [&](const Tensor<RealType, OHMMS_DIM>& t) {
      const SymTensor<RealType, OHMMS_DIM> fresh = caa_ion.evaluateStressTensor(ions);
      for (int mu = 0; mu < OHMMS_DIM; ++mu)
        for (int nu = 0; nu < OHMMS_DIM; ++nu)
        {
          CAPTURE(mu, nu);
          CHECK(t(mu, nu) == fresh(mu, nu));
        }
    };

    Tensor<RealType, OHMMS_DIM> hf1, hf2, hf3, pulay;
    hf1 = hf2 = hf3 = pulay = 0.0;
    caa_ion.evaluateStressDerivsTensor(ions, psi, hf1, pulay);
    caa_ion.evaluateStressDerivsTensor(ions, psi, hf2, pulay);
    compare_with_fresh(hf1);
    for (int mu = 0; mu < OHMMS_DIM; ++mu)
      for (int nu = 0; nu < OHMMS_DIM; ++nu)
        CHECK(hf1(mu, nu) == hf2(mu, nu));

    // move one ion: the cached tensor must be recomputed, not returned stale
    ions.R[1] += ParticleSet::PosType(0.1, -0.05, 0.07);
    ions.update();
    caa_ion.evaluateStressDerivsTensor(ions, psi, hf3, pulay);
    compare_with_fresh(hf3);
    RealType max_change = 0.0;
    for (int mu = 0; mu < OHMMS_DIM; ++mu)
      for (int nu = 0; nu < OHMMS_DIM; ++nu)
        max_change = std::max(max_change, std::abs(hf3(mu, nu) - hf1(mu, nu)));
    CHECK(max_change > 1e-6);
  }

  LRCoulombSingleton::CoulombHandler.reset(nullptr);
  LRCoulombSingleton::CoulombDerivHandler.reset(nullptr);
}

} // namespace qmcplusplus

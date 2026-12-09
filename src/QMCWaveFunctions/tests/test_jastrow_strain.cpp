//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2026 QMCPACK developers.
//////////////////////////////////////////////////////////////////////////////////////

/** @file test_jastrow_strain.cpp
 *  @brief Strain derivatives of the Jastrow factors checked against central finite differences.
 *
 *  A homogeneous strain of the (open) system maps every electron and ion position to r'_nu = r_nu + h r_mu
 *  (all other components unchanged).  This is the SPOSet convention, in which the gradient transforms as
 *  d(d_lambda f) = -delta_{lambda,mu} d_nu f; the symmetric quantities (log psi, laplacian, ratios) do not depend on
 *  the orientation, the gradient does.  For each Jastrow component the
 *  analytic strain derivatives
 *    WaveFunctionComponent::evalStrainGrad             d/dh of log(psi), of grad log(psi) and of laplacian log(psi)
 *    WaveFunctionComponent::evaluateStrainDerivRatios  d/dh of the ratios psi(R with electron moved to q)/psi(R)
 *  are compared with (f(+h) - f(-h)) / (2h) of the same quantities evaluated at the strained configurations
 *  (gradient and laplacian are taken with respect to the strained coordinates).  evaluateStrainDerivRatiosAll must
 *  reproduce the per-component results to rounding (the sums are accumulated in a different loop structure).
 */

#include <catch2/catch_test_macros.hpp>
#include "Utilities/for_testing/Catch2Approx.h"

#include "OhmmsData/Libxml2Doc.h"
#include "Particle/ParticleSet.h"
#include "Particle/VirtualParticleSet.h"
#include "QMCWaveFunctions/WaveFunctionComponent.h"
#include "QMCWaveFunctions/Jastrow/RadialJastrowBuilder.h"
#include "QMCWaveFunctions/Jastrow/eeI_JastrowBuilder.h"

#include <array>
#include <memory>
#include <string>
#include <vector>

namespace qmcplusplus
{
using ValueType = WaveFunctionComponent::ValueType;

namespace
{
#if defined(MIXED_PRECISION)
constexpr double fd_step = 1e-3;
constexpr double fd_eps  = 1e-3;
constexpr double fd_mar  = 1e-5;
constexpr double rnd_eps = 1e-5; // all-components vs per-component: rounding level in single precision
constexpr double rnd_mar = 1e-7;
#else
constexpr double fd_step = 1e-5;
constexpr double fd_eps  = 1e-6;
constexpr double fd_mar  = 1e-8;
constexpr double rnd_eps = 1e-12; // all-components vs per-component: rounding level in double precision
constexpr double rnd_mar = 1e-15;
#endif

/// the quantities of one configuration needed for the finite differences
struct Snapshot
{
  double logpsi;
  std::vector<std::array<double, OHMMS_DIM>> G;
  std::vector<double> L;
  std::vector<double> ratios;
};

/// small open-boundary test system: 4 electrons (2 up, 2 down) and 2 ions
struct StrainSystem
{
  const SimulationCell simulation_cell;
  ParticleSet ions;
  ParticleSet elec;
  ParticleSet::ParticlePos R0_elec;
  ParticleSet::ParticlePos R0_ions;
  std::vector<TinyVector<double, OHMMS_DIM>> deltaV; // virtual moves of electron 1

  StrainSystem(const std::string& ion_species) : ions(simulation_cell), elec(simulation_cell)
  {
    ions.setName("ion");
    ions.create({2});
    ions.R[0]                    = {1.9, -0.3, 0.4};
    ions.R[1]                    = {-1.6, -0.9, -0.5};
    SpeciesSet& ispecies         = ions.getSpeciesSet();
    const int ionIdx             = ispecies.addSpecies(ion_species);
    const int ichargeIdx         = ispecies.addAttribute("charge");
    ispecies(ichargeIdx, ionIdx) = 4;
    ions.resetGroups();
    ions.update();

    elec.setName("elec");
    elec.create({2, 2});
    elec.R[0]                    = {0.7, 0.3, -0.2};
    elec.R[1]                    = {-1.1, 0.5, 0.9};
    elec.R[2]                    = {0.2, -0.8, 1.3};
    elec.R[3]                    = {1.4, 1.0, -0.6};
    SpeciesSet& tspecies         = elec.getSpeciesSet();
    const int upIdx              = tspecies.addSpecies("u");
    const int downIdx            = tspecies.addSpecies("d");
    const int chargeIdx          = tspecies.addAttribute("charge");
    tspecies(chargeIdx, upIdx)   = -1;
    tspecies(chargeIdx, downIdx) = -1;
    elec.resetGroups();

    R0_elec = elec.R;
    R0_ions = ions.R;

    deltaV = {{0.35, -0.2, 0.15}, {-0.5, 0.4, 0.3}, {0.1, 0.6, -0.45}};
  }

  /// set all positions to r'_nu = r_nu + h r_mu (SPOSet strain convention) from R0 and refresh the distance tables
  void setStrained(int mu, int nu, double h)
  {
    for (size_t i = 0; i < R0_elec.size(); ++i)
    {
      elec.R[i] = R0_elec[i];
      elec.R[i][nu] += h * R0_elec[i][mu];
    }
    for (size_t i = 0; i < R0_ions.size(); ++i)
    {
      ions.R[i] = R0_ions[i];
      ions.R[i][nu] += h * R0_ions[i][mu];
    }
    ions.update();
    elec.update();
  }
};

/** evaluate log(psi), G, L and the virtual-move ratios of electron 1 at the current configuration of sys;
 *  the virtual moves are strained together with the system: moving electron 1 of the strained system by the strained
 *  displacement is the same as straining the virtual point.
 */
Snapshot evaluateSnapshot(WaveFunctionComponent& wfc,
                          StrainSystem& sys,
                          VirtualParticleSet& vp,
                          int mu,
                          int nu,
                          double h)
{
  const int nel = sys.elec.getTotalNum();
  ParticleSet::ParticleGradient G;
  ParticleSet::ParticleLaplacian L;
  G.resize(nel);
  L.resize(nel);
  G = 0.0;
  L = 0.0;

  Snapshot s;
  s.logpsi = std::real(wfc.evaluateLog(sys.elec, G, L));
  s.G.resize(nel);
  s.L.resize(nel);
  for (int i = 0; i < nel; ++i)
  {
    for (int d = 0; d < OHMMS_DIM; ++d)
      s.G[i][d] = std::real(G[i][d]);
    s.L[i] = std::real(L[i]);
  }

  std::vector<TinyVector<double, OHMMS_DIM>> dV = sys.deltaV;
  for (auto& d : dV)
    d[nu] += h * d[mu];
  std::vector<ParticleSet::PosType> moves(dV.begin(), dV.end());
  vp.makeMoves(sys.elec, 1, moves);
  std::vector<ValueType> ratios(moves.size());
  wfc.evaluateRatios(vp, ratios);
  for (const auto& r : ratios)
    s.ratios.push_back(std::real(r));
  return s;
}

/// compare the analytic strain derivatives of wfc with central finite differences, for all (mu,nu)
void check_strain_derivatives(WaveFunctionComponent& wfc, StrainSystem& sys)
{
  const int nel = sys.elec.getTotalNum();
  const int nvp = sys.deltaV.size();
  VirtualParticleSet vp(sys.elec);

  // per-component ratio derivatives, kept to compare with the all-components call
  std::array<std::vector<ValueType>, OHMMS_DIM * OHMMS_DIM> dratios_single;
  std::vector<ValueType> ratios_ref;

  for (int mu = 0; mu < OHMMS_DIM; ++mu)
    for (int nu = 0; nu < OHMMS_DIM; ++nu)
    {
      CAPTURE(mu, nu);
      const int comp = mu * OHMMS_DIM + nu;

      sys.setStrained(mu, nu, +fd_step);
      Snapshot sp = evaluateSnapshot(wfc, sys, vp, mu, nu, +fd_step);
      sys.setStrained(mu, nu, -fd_step);
      Snapshot sm = evaluateSnapshot(wfc, sys, vp, mu, nu, -fd_step);

      // unstrained configuration: build the state of wfc, then the analytic derivatives
      sys.setStrained(mu, nu, 0.0);
      Snapshot s0 = evaluateSnapshot(wfc, sys, vp, mu, nu, 0.0);

      ParticleSet::ParticleGradient dG;
      ParticleSet::ParticleLaplacian dL;
      dG.resize(nel);
      dL.resize(nel);
      dG                      = 0.0;
      dL                      = 0.0;
      const ValueType dlogpsi = wfc.evalStrainGrad(sys.elec, mu, nu, dG, dL);

      const double fd_logpsi = (sp.logpsi - sm.logpsi) / (2 * fd_step);
      CHECK(std::real(dlogpsi) == Approx(fd_logpsi).epsilon(fd_eps).margin(fd_mar));
      for (int i = 0; i < nel; ++i)
      {
        CAPTURE(i);
        for (int d = 0; d < OHMMS_DIM; ++d)
        {
          CAPTURE(d);
          const double fd_G = (sp.G[i][d] - sm.G[i][d]) / (2 * fd_step);
          CHECK(std::real(dG[i][d]) == Approx(fd_G).epsilon(fd_eps).margin(fd_mar));
        }
        const double fd_L = (sp.L[i] - sm.L[i]) / (2 * fd_step);
        CHECK(std::real(dL[i]) == Approx(fd_L).epsilon(fd_eps).margin(fd_mar));
      }

      // virtual-move ratios at the unstrained configuration and their strain derivatives
      std::vector<ValueType> moves_ratios(nvp), dratios(nvp);
      std::vector<ParticleSet::PosType> moves(sys.deltaV.begin(), sys.deltaV.end());
      vp.makeMoves(sys.elec, 1, moves);
      wfc.evaluateStrainDerivRatios(vp, mu, nu, moves_ratios, dratios);
      for (int k = 0; k < nvp; ++k)
      {
        CAPTURE(k);
        // the ratios agree with the ordinary ratio evaluation
        CHECK(std::real(moves_ratios[k]) == Approx(s0.ratios[k]).epsilon(fd_eps).margin(fd_mar));
        const double fd_ratio = (sp.ratios[k] - sm.ratios[k]) / (2 * fd_step);
        CHECK(std::real(dratios[k]) == Approx(fd_ratio).epsilon(fd_eps).margin(fd_mar));
      }
      dratios_single[comp] = dratios;
      ratios_ref           = moves_ratios;
    }

  // the all-components call reproduces the per-component results exactly
  sys.setStrained(0, 0, 0.0);
  {
    ParticleSet::ParticleGradient G;
    ParticleSet::ParticleLaplacian L;
    G.resize(nel);
    L.resize(nel);
    G = 0.0;
    L = 0.0;
    wfc.evaluateLog(sys.elec, G, L);
  }
  std::vector<ParticleSet::PosType> moves(sys.deltaV.begin(), sys.deltaV.end());
  vp.makeMoves(sys.elec, 1, moves);
  std::vector<ValueType> ratios_all(nvp);
  std::array<std::vector<ValueType>, OHMMS_DIM * OHMMS_DIM> dratios_all;
  for (auto& d : dratios_all)
    d.resize(nvp);
  wfc.evaluateStrainDerivRatiosAll(vp, ratios_all, dratios_all);
  for (int k = 0; k < nvp; ++k)
  {
    CAPTURE(k);
    CHECK(std::real(ratios_all[k]) == Approx(std::real(ratios_ref[k])).epsilon(rnd_eps).margin(rnd_mar));
    for (int comp = 0; comp < OHMMS_DIM * OHMMS_DIM; ++comp)
    {
      CAPTURE(comp);
      CHECK(std::real(dratios_all[comp][k]) ==
            Approx(std::real(dratios_single[comp][k])).epsilon(rnd_eps).margin(rnd_mar));
      CHECK(std::imag(dratios_all[comp][k]) == Approx(std::imag(dratios_single[comp][k])).margin(rnd_mar));
    }
  }
}
} // namespace

TEST_CASE("Jastrow strain derivatives J1 bspline", "[wavefunction]")
{
  Communicate& c(*OHMMS::Controller);
  StrainSystem sys("C");

  const char* xml = R"XML(<tmp>
   <jastrow type="One-Body" name="J1" function="bspline" source="ion" print="no" gpu="no">
       <correlation elementType="C" rcut="10" size="8" cusp="0.0">
               <coefficients id="eC" type="Array">
-0.2032153051 -0.1625595974 -0.143124599 -0.1216434956 -0.09919771951 -0.07111729038 -0.04445345869 -0.02135082917
               </coefficients>
            </correlation>
         </jastrow>
</tmp>)XML";
  Libxml2Document doc;
  REQUIRE(doc.parseFromString(xml));
  RadialJastrowBuilder jastrow(c, sys.elec, sys.ions);
  auto j1 = jastrow.buildComponent(xmlFirstElementChild(doc.getRoot()));
  REQUIRE(j1);
  sys.elec.update();

  check_strain_derivatives(*j1, sys);
}

TEST_CASE("Jastrow strain derivatives J2 bspline", "[wavefunction]")
{
  Communicate& c(*OHMMS::Controller);
  StrainSystem sys("C");

  const char* xml = R"XML(<tmp>
<jastrow name="J2" type="Two-Body" function="Bspline" print="no" gpu="no">
   <correlation rcut="10" size="10" speciesA="u" speciesB="u">
      <coefficients id="uu" type="Array"> 0.01904699284 -0.0504179 -0.0952703883 -0.1232576505 -0.1528029201 -0.1853286875 -0.2124525145 -0.2358223107 -0.2568582166 -0.2694531176</coefficients>
    </correlation>
   <correlation rcut="10" size="10" speciesA="u" speciesB="d">
      <coefficients id="ud" type="Array"> 0.02904699284 -0.1004179 -0.1752703883 -0.2232576505 -0.2728029201 -0.3253286875 -0.3624525145 -0.3958223107 -0.4268582166 -0.4394531176</coefficients>
    </correlation>
</jastrow>
</tmp>)XML";
  Libxml2Document doc;
  REQUIRE(doc.parseFromString(xml));
  RadialJastrowBuilder jastrow(c, sys.elec);
  auto j2 = jastrow.buildComponent(xmlFirstElementChild(doc.getRoot()));
  REQUIRE(j2);
  sys.elec.update();

  check_strain_derivatives(*j2, sys);
}

TEST_CASE("Jastrow strain derivatives J3 polynomial", "[wavefunction]")
{
  Communicate& c(*OHMMS::Controller);
  StrainSystem sys("O");

  // the coefficients of test_polynomial_eeI_jastrow.cpp
  const char* xml = R"(<tmp>
    <jastrow name="J3" type="eeI" function="polynomial" source="ion" print="no">
      <correlation ispecies="O" especies="u" isize="3" esize="3" rcut="10">
        <coefficients id="uuO" type="Array" optimize="yes"> 8.227710241e-06 2.480817653e-06 -5.354068112e-06 -1.112644787e-05 -2.208006078e-06 5.213121933e-06 -1.537865869e-05 8.899030233e-06 6.257255156e-06 3.214580988e-06 -7.716743107e-06 -5.275682077e-06 -1.778457637e-06 7.926231121e-06 1.767406868e-06 5.451359059e-08 2.801423724e-06 4.577282736e-06 7.634608083e-06 -9.510673173e-07 -2.344131575e-06 -1.878777219e-06 3.937363358e-07 5.065353773e-07 5.086724869e-07 -1.358768154e-07</coefficients>
      </correlation>
      <correlation ispecies="O" especies1="u" especies2="d" isize="3" esize="3" rcut="10">
        <coefficients id="udO" type="Array" optimize="yes"> -6.939530224e-06 2.634169299e-05 4.046077477e-05 -8.002682388e-06 -5.396795988e-06 6.697370507e-06 5.433953051e-05 -6.336849668e-06 3.680471431e-05 -2.996059772e-05 1.99365828e-06 -3.222705626e-05 -8.091669063e-06 4.15738535e-06 4.843939112e-06 3.563650208e-07 3.786332474e-05 -1.418336941e-05 2.282691374e-05 1.29239286e-06 -4.93580873e-06 -3.052539228e-06 9.870288001e-08 1.844286407e-06 2.970561871e-07 -4.364303677e-08</coefficients>
      </correlation>
    </jastrow>
</tmp>
)";
  Libxml2Document doc;
  REQUIRE(doc.parseFromString(xml));
  eeI_JastrowBuilder jastrow(c, sys.elec, sys.ions);
  auto j3 = jastrow.buildComponent(xmlFirstElementChild(doc.getRoot()));
  REQUIRE(j3);
  sys.elec.update();

  check_strain_derivatives(*j3, sys);
}
} // namespace qmcplusplus

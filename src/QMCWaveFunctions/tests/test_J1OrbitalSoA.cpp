//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2021 QMCPACK developers.
//
// File developed by: Shiv Upadhyay, shivnupadhyay@gmail.com, University of Pittsburgh
//
// File created by: Shiv Upadhyay, shivnupadhyay@gmail.com, University of Pittsburgh
//////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_test_macros.hpp>
#include "Utilities/for_testing/Catch2Approx.h"

#include "Particle/ParticleSetPool.h"
#include "Particle/VirtualParticleSet.h"
#include "QMCWaveFunctions/Jastrow/J1OrbitalSoA.h"
#include "QMCWaveFunctions/Jastrow/RadialJastrowBuilder.h"
#include "QMCWaveFunctions/WaveFunctionFactory.h"
#include "Utilities/RuntimeOptions.h"
#include "OhmmsData/Libxml2Doc.h"

namespace qmcplusplus
{
TEST_CASE("J1 evaluate derivatives Jastrow", "[wavefunction]")
{
  Communicate& c(*OHMMS::Controller);

  ParticleSetPool ptcl = ParticleSetPool(c);
  auto ions_uptr       = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
  auto elec_uptr       = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
  ParticleSet& ions_(*ions_uptr);
  ParticleSet& elec_(*elec_uptr);

  ions_.setName("ion0");
  ptcl.addParticleSet(std::move(ions_uptr));
  ions_.create({1});
  ions_.R[0]                 = {0.0, 0.0, 0.0};
  SpeciesSet& ispecies       = ions_.getSpeciesSet();
  int HIdx                   = ispecies.addSpecies("H");
  int ichargeIdx             = ispecies.addAttribute("charge");
  ispecies(ichargeIdx, HIdx) = 1.0;

  elec_.setName("e");
  ptcl.addParticleSet(std::move(elec_uptr));
  elec_.create({1, 1});
  elec_.R[0] = {0.5, 0.5, 0.5};
  elec_.R[1] = {-0.5, -0.5, -0.5};

  SpeciesSet& tspecies       = elec_.getSpeciesSet();
  int upIdx                  = tspecies.addSpecies("u");
  int downIdx                = tspecies.addSpecies("d");
  int massIdx                = tspecies.addAttribute("mass");
  int chargeIdx              = tspecies.addAttribute("charge");
  tspecies(massIdx, upIdx)   = 1.0;
  tspecies(massIdx, downIdx) = 1.0;
  tspecies(chargeIdx, upIdx) = -1.0;
  tspecies(massIdx, downIdx) = -1.0;
  // Necessary to set mass
  elec_.resetGroups();

  ions_.update();
  elec_.addTable(elec_);
  elec_.addTable(ions_);
  elec_.update();

  ions_.get(app_log());
  elec_.get(app_log());

  const char* jasxml = R"(<wavefunction name="psi0" target="e">
  <jastrow name="J1" type="One-Body" function="Bspline" print="yes" source="ion0">
    <correlation elementType="H" cusp="0.0" size="2" rcut="5.0">
      <coefficients id="J1H" type="Array"> 0.5 0.1 </coefficients>
    </correlation>
  </jastrow>
</wavefunction>
)";
  Libxml2Document doc;
  REQUIRE(doc.parseFromString(jasxml));

  xmlNodePtr jas1 = doc.getRoot();

  // update all distance tables
  elec_.update();
  RuntimeOptions runtime_options;
  WaveFunctionFactory wf_factory(elec_, ptcl.getPool(), c);
  auto twf_ptr = wf_factory.buildTWF(jas1, runtime_options);
  auto& twf(*twf_ptr);
  twf.evaluateLog(elec_);
  twf.prepareGroup(elec_, 0);

  auto& twf_component_list = twf.getOrbitals();

  OptVariables active;
  twf.checkInVariables(active);
  active.resetIndex();
  int nparam = active.size_of_active();
  REQUIRE(nparam == 2);

  using ValueType = QMCTraits::ValueType;
  Vector<ValueType> dlogpsi(nparam);
  Vector<ValueType> dhpsioverpsi(nparam);
  //twf.evaluateDerivatives(elec_, active, dlogpsi, dhpsioverpsi);
  WaveFunctionComponent::LogGL _d_log_gl_0;
  _d_log_gl_0.G = twf.getG();
  _d_log_gl_0.L = twf.getL();
  twf_component_list[0]->evaluateDerivatives(elec_, _d_log_gl_0, active, dlogpsi, dhpsioverpsi);

  // Numbers not validated
  std::vector<ValueType> expected_dlogpsi      = {-0.9336294487, -1.0196051794};
  std::vector<ValueType> expected_dhpsioverpsi = {-1.1596433096, 0.7595492539};
  for (int i = 0; i < nparam; i++)
  {
    CHECK(dlogpsi[i] == ValueApprox(expected_dlogpsi[i]));
    CHECK(dhpsioverpsi[i] == ValueApprox(expected_dhpsioverpsi[i]));
  }
}

TEST_CASE("J1 evaluate derivatives Jastrow with two species", "[wavefunction]")
{
  Communicate& c(*OHMMS::Controller);
  ParticleSetPool ptcl = ParticleSetPool(c);
  auto ions_uptr       = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
  auto elec_uptr       = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
  ParticleSet& ions_(*ions_uptr);
  ParticleSet& elec_(*elec_uptr);

  ions_.setName("ion0");
  ptcl.addParticleSet(std::move(ions_uptr));
  ions_.create({1, 1});
  ions_.R[0]                 = {0.0, 0.0, 1.0};
  ions_.R[1]                 = {0.0, 0.0, 0.0};
  SpeciesSet& ispecies       = ions_.getSpeciesSet();
  int OIdx                   = ispecies.addSpecies("O");
  int HIdx                   = ispecies.addSpecies("H");
  int imassIdx               = ispecies.addAttribute("mass");
  int ichargeIdx             = ispecies.addAttribute("charge");
  ispecies(ichargeIdx, HIdx) = 1.0;
  ispecies(ichargeIdx, OIdx) = 8.0;
  ispecies(imassIdx, HIdx)   = 1.0;
  ispecies(imassIdx, OIdx)   = 16.0;

  elec_.setName("e");
  ptcl.addParticleSet(std::move(elec_uptr));
  elec_.create({1, 1});
  elec_.R[0] = {0.5, 0.5, 0.5};
  elec_.R[1] = {-0.5, -0.5, -0.5};

  SpeciesSet& tspecies       = elec_.getSpeciesSet();
  int upIdx                  = tspecies.addSpecies("u");
  int downIdx                = tspecies.addSpecies("d");
  int massIdx                = tspecies.addAttribute("mass");
  int chargeIdx              = tspecies.addAttribute("charge");
  tspecies(massIdx, upIdx)   = 1.0;
  tspecies(massIdx, downIdx) = 1.0;
  tspecies(chargeIdx, upIdx) = -1.0;
  tspecies(massIdx, downIdx) = -1.0;
  // Necessary to set mass
  elec_.resetGroups();

  ions_.update();
  elec_.addTable(elec_);
  elec_.addTable(ions_);
  elec_.update();

  ions_.get(app_log());
  elec_.get(app_log());

  const char* jasxml = R"(<wavefunction name="psi0" target="e">
  <jastrow name="J1" type="One-Body" function="Bspline" print="yes" source="ion0">
    <correlation elementType="H" cusp="0.0" size="2" rcut="5.0">
      <coefficients id="J1H" type="Array"> 0.5 0.1 </coefficients>
    </correlation>
    <correlation elementType="O" cusp="0.0" size="2" rcut="5.0">
      <coefficients id="J1O" type="Array"> 0.2 0.1 </coefficients>
    </correlation>
  </jastrow>
</wavefunction>
)";
  Libxml2Document doc;
  REQUIRE(doc.parseFromString(jasxml));

  xmlNodePtr jas1 = doc.getRoot();

  // update all distance tables
  elec_.update();
  RuntimeOptions runtime_options;
  WaveFunctionFactory wf_factory(elec_, ptcl.getPool(), c);
  auto twf_ptr = wf_factory.buildTWF(jas1, runtime_options);
  auto& twf(*twf_ptr);
  twf.evaluateLog(elec_);
  twf.prepareGroup(elec_, 0);

  auto& twf_component_list = twf.getOrbitals();

  OptVariables active;
  twf.checkInVariables(active);
  active.resetIndex();
  twf.checkOutVariables(active);
  int nparam = active.size_of_active();
  REQUIRE(nparam == 4);

  using ValueType = QMCTraits::ValueType;
  using PosType   = QMCTraits::PosType;
  Vector<ValueType> dlogpsi(nparam);
  Vector<ValueType> dhpsioverpsi(nparam);
  //twf.evaluateDerivatives(elec_, active, dlogpsi, dhpsioverpsi);
  WaveFunctionComponent::LogGL _d_log_gl_1;
  _d_log_gl_1.G = twf.getG();
  _d_log_gl_1.L = twf.getL();
  twf_component_list[0]->evaluateDerivatives(elec_, _d_log_gl_1, active, dlogpsi, dhpsioverpsi);

  // Numbers not validated independently
  std::vector<ValueType> expected_dlogpsi      = {-0.6360001724, -1.1764442146, -0.9336294487, -1.0196051794};
  std::vector<ValueType> expected_dhpsioverpsi = {-0.6225838942, 0.0099980417, -1.1853702074, 0.7798000176};
  for (int i = 0; i < nparam; i++)
  {
    CHECK(dlogpsi[i] == ValueApprox(expected_dlogpsi[i]));
    CHECK(dhpsioverpsi[i] == ValueApprox(expected_dhpsioverpsi[i]));
  }

  VirtualParticleSet VP(elec_);
  std::vector<PosType> newpos(2);
  newpos[0] = PosType(0.3, 0.2, 0.5) - elec_.R[1];
  newpos[1] = PosType(0.2, 0.6, 0.4) - elec_.R[1];
  VP.makeMoves(elec_, 1, newpos);

  std::vector<ValueType> ratios(2, ValueType(0));
  twf_component_list[0]->evaluateRatios(VP, ratios);
  const std::vector<ValueType> expected_ratios = {0.913011087942, 0.940061633863};
  CHECK(ratios[0] == ValueApprox(expected_ratios[0]));
  CHECK(ratios[1] == ValueApprox(expected_ratios[1]));

  const std::vector<ValueType> weights = {ValueType(0.7), ValueType(-1.3)};
  Vector<ValueType> dhpsioverpsi_vp(nparam);
  dhpsioverpsi_vp = ValueType(0);
  twf_component_list[0]->evaluateWeightedDerivRatios(VP, active, weights, ratios, dhpsioverpsi_vp);

  std::vector<std::vector<ValueType>> expected_dratios = {
      {-0.3859799737, 0.230239964934, -0.0883506973616, 0.0734009298155},
      {-0.295436903689, 0.155115871586, -0.0435110300439, 0.0352147067252},
  };
  for (int i = 0; i < nparam; ++i)
    CHECK(dhpsioverpsi_vp[i] == ValueApprox(weights[0] * expected_ratios[0] * expected_dratios[0][i] +
                                            weights[1] * expected_ratios[1] * expected_dratios[1][i]));
}

TEST_CASE("J1 evaluate derivatives Jastrow with two species one without Jastrow", "[wavefunction]")
{
  Communicate& c(*OHMMS::Controller);
  ParticleSetPool ptcl = ParticleSetPool(c);
  auto ions_uptr       = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
  auto elec_uptr       = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
  ParticleSet& ions_(*ions_uptr);
  ParticleSet& elec_(*elec_uptr);

  ions_.setName("ion0");
  ptcl.addParticleSet(std::move(ions_uptr));
  ions_.create({1, 1});
  ions_.R[0]                 = {0.0, 0.0, 1.0};
  ions_.R[1]                 = {0.0, 0.0, 0.0};
  SpeciesSet& ispecies       = ions_.getSpeciesSet();
  int OIdx                   = ispecies.addSpecies("O");
  int HIdx                   = ispecies.addSpecies("H");
  int imassIdx               = ispecies.addAttribute("mass");
  int ichargeIdx             = ispecies.addAttribute("charge");
  ispecies(ichargeIdx, HIdx) = 1.0;
  ispecies(ichargeIdx, OIdx) = 8.0;
  ispecies(imassIdx, HIdx)   = 1.0;
  ispecies(imassIdx, OIdx)   = 16.0;

  elec_.setName("e");
  ptcl.addParticleSet(std::move(elec_uptr));
  elec_.create({1, 1});
  elec_.R[0] = {0.5, 0.5, 0.5};
  elec_.R[1] = {-0.5, -0.5, -0.5};

  SpeciesSet& tspecies       = elec_.getSpeciesSet();
  int upIdx                  = tspecies.addSpecies("u");
  int downIdx                = tspecies.addSpecies("d");
  int massIdx                = tspecies.addAttribute("mass");
  int chargeIdx              = tspecies.addAttribute("charge");
  tspecies(massIdx, upIdx)   = 1.0;
  tspecies(massIdx, downIdx) = 1.0;
  tspecies(chargeIdx, upIdx) = -1.0;
  tspecies(massIdx, downIdx) = -1.0;
  // Necessary to set mass
  elec_.resetGroups();

  ions_.update();
  elec_.addTable(elec_);
  elec_.addTable(ions_);
  elec_.update();

  ions_.get(app_log());
  elec_.get(app_log());

  const char* jasxml = R"(<wavefunction name="psi0" target="e">
  <jastrow name="J1" type="One-Body" function="Bspline" print="yes" source="ion0">
    <correlation elementType="H" cusp="0.0" size="2" rcut="5.0">
      <coefficients id="J1H" type="Array"> 0.5 0.1 </coefficients>
    </correlation>
  </jastrow>
</wavefunction>
)";
  Libxml2Document doc;
  REQUIRE(doc.parseFromString(jasxml));

  xmlNodePtr jas1 = doc.getRoot();

  // update all distance tables
  elec_.update();
  RuntimeOptions runtime_options;
  WaveFunctionFactory wf_factory(elec_, ptcl.getPool(), c);
  auto twf_ptr = wf_factory.buildTWF(jas1, runtime_options);
  auto& twf(*twf_ptr);
  twf.evaluateLog(elec_);
  twf.prepareGroup(elec_, 0);

  auto& twf_component_list = twf.getOrbitals();

  OptVariables active;
  twf.checkInVariables(active);
  active.resetIndex();
  twf.checkOutVariables(active);
  int nparam = active.size_of_active();
  REQUIRE(nparam == 2);

  using ValueType = QMCTraits::ValueType;
  using PosType   = QMCTraits::PosType;
  Vector<ValueType> dlogpsi(nparam);
  Vector<ValueType> dhpsioverpsi(nparam);
  //twf.evaluateDerivatives(elec_, active, dlogpsi, dhpsioverpsi);
  WaveFunctionComponent::LogGL _d_log_gl_2;
  _d_log_gl_2.G = twf.getG();
  _d_log_gl_2.L = twf.getL();
  twf_component_list[0]->evaluateDerivatives(elec_, _d_log_gl_2, active, dlogpsi, dhpsioverpsi);

  // Numbers not validated independently
  std::vector<ValueType> expected_dlogpsi      = {-0.9336294487, -1.0196051794};
  std::vector<ValueType> expected_dhpsioverpsi = {-1.1596433096, 0.7595492539};
  for (int i = 0; i < nparam; i++)
  {
    CHECK(dlogpsi[i] == ValueApprox(expected_dlogpsi[i]));
    CHECK(dhpsioverpsi[i] == ValueApprox(expected_dhpsioverpsi[i]));
  }

  VirtualParticleSet VP(elec_);
  std::vector<PosType> newpos(2);
  newpos[0] = PosType(0.3, 0.2, 0.5) - elec_.R[1];
  newpos[1] = PosType(0.2, 0.6, 0.4) - elec_.R[1];
  VP.makeMoves(elec_, 1, newpos);

  std::vector<ValueType> ratios(2, ValueType(0));
  twf_component_list[0]->evaluateRatios(VP, ratios);
  const std::vector<ValueType> expected_ratios = {0.963834908578, 0.981931190016};
  CHECK(ratios[0] == ValueApprox(expected_ratios[0]));
  CHECK(ratios[1] == ValueApprox(expected_ratios[1]));

  const std::vector<ValueType> weights = {ValueType(0.7), ValueType(-1.3)};
  Vector<ValueType> dhpsioverpsi_vp(nparam);
  dhpsioverpsi_vp = ValueType(0);
  twf_component_list[0]->evaluateWeightedDerivRatios(VP, active, weights, ratios, dhpsioverpsi_vp);

  std::vector<std::vector<ValueType>> expected_dratios = {
      {-0.0883506973616, 0.0734009298155},
      {-0.0435110300439, 0.0352147067252},
  };
  for (int i = 0; i < nparam; ++i)
    CHECK(dhpsioverpsi_vp[i] == ValueApprox(weights[0] * expected_ratios[0] * expected_dratios[0][i] +
                                            weights[1] * expected_ratios[1] * expected_dratios[1][i]));
}
} // namespace qmcplusplus

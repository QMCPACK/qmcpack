//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2026 QMCPACK developers.
//
// File developed by: Yubo "Paul Yang", yubo.paul.yang@gmail.com, University of Illinois at Urbana-Champaign
//
// File created by: Yubo "Paul Yang", yubo.paul.yang@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#include "OptimizableObject.h"
#include <catch2/catch_test_macros.hpp>
#include "Utilities/for_testing/Catch2Approx.h"

#include "Message/UniformCommunicateError.h"
#include "OhmmsData/Libxml2Doc.h"
#include "OhmmsPETE/OhmmsMatrix.h"
#include "Particle/ParticleSet.h"
#include "Particle/ParticleSetPool.h"
#include "Particle/VirtualParticleSet.h"
#include "QMCWaveFunctions/WaveFunctionComponent.h"
#include "QMCWaveFunctions/Jastrow/kSpaceJastrow.h"
#include "QMCWaveFunctions/Jastrow/kSpaceJastrowBuilder.h"
#include "ParticleIO/LatticeIO.h"

#include <stdio.h>
#include <array>
#include <cmath>
#include <string>

using std::string;

namespace qmcplusplus
{
TEST_CASE("kspace jastrow", "[wavefunction]")
{
  Communicate& c(*OHMMS::Controller);

  // initialize simulationcell for kvectors
  const char* xmltext = R"(<tmp>
  <simulationcell>
     <parameter name="lattice" units="bohr">
              6.00000000        0.00000000        0.00000000
              0.00000000        6.00000000        0.00000000
              0.00000000        0.00000000        6.00000000
     </parameter>
     <parameter name="bconds">
        p p p
     </parameter>
     <parameter name="LR_dim_cutoff"> 15 </parameter>
  </simulationcell>
</tmp>)";
  Libxml2Document doc;
  REQUIRE(doc.parseFromString(xmltext));

  xmlNodePtr root  = doc.getRoot();
  xmlNodePtr part1 = xmlFirstElementChild(root);

  // read lattice
  Lattice lattice;
  LatticeParser lp(lattice);
  lp.put(part1);
  lattice.print(app_log(), 0);

  const SimulationCell simulation_cell(lattice);
  ParticleSet ions_(simulation_cell);
  ParticleSet elec_(simulation_cell);

  ions_.setName("ion");
  ions_.create({1});
  ions_.R[0] = {0.0, 0.0, 0.0};
  elec_.setName("elec");
  elec_.create({2, 0});
  elec_.R[0]                   = {-0.28, 0.0225, -2.709};
  elec_.R[1]                   = {-1.08389, 1.9679, -0.0128914};
  SpeciesSet& tspecies         = elec_.getSpeciesSet();
  int upIdx                    = tspecies.addSpecies("u");
  int downIdx                  = tspecies.addSpecies("d");
  int chargeIdx                = tspecies.addAttribute("charge");
  tspecies(chargeIdx, upIdx)   = -1;
  tspecies(chargeIdx, downIdx) = -1;
  // initialize SK
  elec_.createSK();

  const char* particles = R"(<tmp>
<jastrow name="Jk" type="kSpace" source="ion">
  <correlation kc="1.5" type="Two-Body" symmetry="isotropic">
    <coefficients id="cG2" type="Array">
      -100. -50.
    </coefficients>
  </correlation>
</jastrow>
</tmp>
)";
  REQUIRE(doc.parseFromString(particles));

  root            = doc.getRoot();
  xmlNodePtr jas1 = xmlFirstElementChild(root);

  kSpaceJastrowBuilder jastrow(c, elec_, ions_);
  std::unique_ptr<WaveFunctionComponent> jas(jastrow.buildComponent(jas1));

  // update all distance tables
  elec_.update();

  WaveFunctionComponent::LogGL _log_gl_p0;
  _log_gl_p0.resizeAndReset(elec_.getTotalNum());
  double logpsi_real = std::real(jas->evaluateLog(elec_, _log_gl_p0));
  CHECK(logpsi_real == Approx(-4.4088303951));

  // Cached accepted/rejected moves must match independent full evaluations.
#if defined(MIXED_PRECISION)
  const double tolerance = 1e-5;
#else
  const double tolerance = 1e-11;
#endif
  ParticleSet reference(simulation_cell);
  reference.setName("reference");
  reference.create({2, 0});
  reference.R = elec_.R;
  reference.update();
  kSpaceJastrowBuilder reference_builder(c, reference, ions_);
  auto reference_jas = reference_builder.buildComponent(jas1);
  // Independently expand |rho_G|^2 = 2 + 2 cos(G . (r_0 - r_1)).
  // The cutoff includes the first two shells, with one vector from each +/- pair.
  const std::array<std::array<int, 3>, 9> reciprocal_indices = {
      {{0, 0, 1}, {0, 1, -1}, {0, 1, 0}, {0, 1, 1}, {1, -1, 0}, {1, 0, -1}, {1, 0, 0}, {1, 0, 1}, {1, 1, 0}}};
  const auto check_full_evaluation = [&](double log_value, const WaveFunctionComponent::LogGL& ref_log_gl) {
    const double wave_number = 2.0 * M_PI / 6.0;
    double expected_log = 0.0, expected_laplacian = 0.0;
    std::array<double, 3> expected_gradient{};
    for (const auto& index : reciprocal_indices)
    {
      const int shell          = index[0] * index[0] + index[1] * index[1] + index[2] * index[2];
      const double coefficient = (shell == 1 ? -100.0 : -50.0) / 216.0;
      double phase             = 0.0;
      for (int dim = 0; dim < 3; ++dim)
        phase += wave_number * index[dim] * (reference.R[0][dim] - reference.R[1][dim]);
      expected_log += coefficient * (2.0 + 2.0 * std::cos(phase));
      expected_laplacian -= 2.0 * coefficient * wave_number * wave_number * shell * std::cos(phase);
      for (int dim = 0; dim < 3; ++dim)
        expected_gradient[dim] -= 2.0 * coefficient * wave_number * index[dim] * std::sin(phase);
    }
    CHECK(log_value == Approx(expected_log).margin(tolerance));
    for (int particle = 0; particle < 2; ++particle)
    {
      const double sign = particle == 0 ? 1.0 : -1.0;
      for (int dim = 0; dim < 3; ++dim)
        CHECK(std::real(ref_log_gl.G[particle][dim]) == Approx(sign * expected_gradient[dim]).margin(tolerance));
      CHECK(std::real(ref_log_gl.L[particle]) == Approx(expected_laplacian).margin(tolerance));
    }
  };
  CHECK(std::real(jas->get_log_value()) == Approx(logpsi_real));
  for (int step = 0; step < 8; ++step)
  {
    CAPTURE(step);
    const int iat = step % 2;
    reference.R   = elec_.R;
    reference.update();
    WaveFunctionComponent::LogGL _log_gl_p1;
    _log_gl_p1.resizeAndReset(reference.getTotalNum());
    const double old_log = std::real(reference_jas->evaluateLog(reference, _log_gl_p1));
    check_full_evaluation(old_log, _log_gl_p1);
    const ParticleSet::PosType displacement(0.11 + 0.02 * step, -0.09, 0.07);
    elec_.makeMove(iat, displacement);
    reference.R[iat] += displacement;
    reference.update();
    WaveFunctionComponent::LogGL _log_gl_p2;
    _log_gl_p2.resizeAndReset(reference.getTotalNum());
    const double new_log = std::real(reference_jas->evaluateLog(reference, _log_gl_p2));
    check_full_evaluation(new_log, _log_gl_p2);
    const double expected_ratio = std::exp(new_log - old_log);
    if (step % 2 == 0)
      CHECK(std::real(jas->ratio(elec_, iat)) == Approx(expected_ratio).epsilon(tolerance));
    else
    {
      WaveFunctionComponent::GradType proposed_gradient;
      proposed_gradient = 0;
      CHECK(std::real(jas->ratioGrad(elec_, iat, proposed_gradient)) == Approx(expected_ratio).epsilon(tolerance));
      for (int dim = 0; dim < 3; ++dim)
        CHECK(std::real(proposed_gradient[dim]) == Approx(std::real(_log_gl_p2.G[iat][dim])).margin(tolerance));
    }
    if (step % 3 == 2)
    {
      jas->restore(iat);
      elec_.rejectMove(iat);
      CHECK(std::real(jas->get_log_value()) == Approx(old_log).margin(tolerance));
    }
    else
    {
      jas->acceptMove(elec_, iat);
      elec_.acceptMove(iat);
      CHECK(std::real(jas->get_log_value()) == Approx(new_log).margin(tolerance));
    }
  }
  // Verify unrecognized correlation type throws
  const char* bad_type_xml = R"(<tmp>
<jastrow name="Jk" type="kSpace" source="ion">
  <correlation kc="1.5" type="TwoBody" symmetry="isotropic">
    <coefficients id="cG2" type="Array">
      -100. -50.
    </coefficients>
  </correlation>
</jastrow>
</tmp>
)";
  REQUIRE(doc.parseFromString(bad_type_xml));
  CHECK_THROWS_AS(jastrow.buildComponent(xmlFirstElementChild(doc.getRoot())), UniformCommunicateError);
}

TEST_CASE("kspace jastrow derivatives", "[wavefunction]")
{
  Communicate& c(*OHMMS::Controller);

  // initialize simulationcell for kvectors
  const char* xmltext = R"(<tmp>
  <simulationcell>
     <parameter name="lattice" units="bohr">
              1.00000000        0.00000000        0.00000000
             -0.27834620        1.98053614        0.00000000
              0.31358539        1.32438627        2.67351177
     </parameter>
     <parameter name="bconds">
        p p p
     </parameter>
     <parameter name="LR_dim_cutoff"> 15 </parameter>
  </simulationcell>
</tmp>)";
  Libxml2Document doc;
  REQUIRE(doc.parseFromString(xmltext));

  xmlNodePtr root  = doc.getRoot();
  xmlNodePtr part1 = xmlFirstElementChild(root);

  // read lattice
  Lattice lattice;
  LatticeParser lp(lattice);
  lp.put(part1);
  lattice.print(app_log(), 0);

  const SimulationCell simulation_cell(lattice);
  ParticleSet ions_(simulation_cell);
  ParticleSet elec_(simulation_cell);

  ions_.setName("ion");
  ions_.create({1});
  ions_.R[0] = {0.7, 0.8, 0.9};
  elec_.setName("elec");
  elec_.create({2, 0});
  elec_.R[0]                   = {0.1, 0.2, 0.3};
  elec_.R[1]                   = {0.4, 0.5, 0.6};
  SpeciesSet& tspecies         = elec_.getSpeciesSet();
  int upIdx                    = tspecies.addSpecies("u");
  int downIdx                  = tspecies.addSpecies("d");
  int chargeIdx                = tspecies.addAttribute("charge");
  tspecies(chargeIdx, upIdx)   = -1;
  tspecies(chargeIdx, downIdx) = -1;
  // initialize SK
  elec_.createSK();


  const char* jk1input = R"(<tmp>
<jastrow name="Jk" type="kSpace" source="ion0">
  <correlation kc="5.0" type="One-Body" symmetry="crystal">
    <coefficients id="cG1" type="Array">
0.8137632591137914 0.44470998182408406  0.5401857355121155 0.25752329923480577  0.8232477489081528 0.44767385249164526 0.6464929258779923 0.4929171993220475  0.7846576485476944 0.662660459182017
    </coefficients>
  </correlation>
</jastrow>
</tmp>
)";
  REQUIRE(doc.parseFromString(jk1input));

  root            = doc.getRoot();
  xmlNodePtr jas1 = xmlFirstElementChild(root);

  kSpaceJastrowBuilder jastrow(c, elec_, ions_);
  std::unique_ptr<WaveFunctionComponent> wfc(jastrow.buildComponent(jas1));
  kSpaceJastrow* jas = dynamic_cast<kSpaceJastrow*>(wfc.get());

  // update all distance tables
  elec_.update();

  WaveFunctionComponent::LogGL _log_gl_p3;
  _log_gl_p3.resizeAndReset(elec_.getTotalNum());
  double logpsi_real = std::real(jas->evaluateLog(elec_, _log_gl_p3));
  CHECK(logpsi_real == Approx(0.7137163755813973));
  CHECK(std::real(_log_gl_p3.G[0][0]) == Approx(0.0));
  CHECK(std::real(_log_gl_p3.G[0][1]) == Approx(-0.35067397));
  CHECK(std::real(_log_gl_p3.G[0][2]) == Approx(-1.18746358));
  CHECK(std::real(_log_gl_p3.G[1][0]) == Approx(0.0));
  CHECK(std::real(_log_gl_p3.G[1][1]) == Approx(-0.5971649));
  CHECK(std::real(_log_gl_p3.G[1][2]) == Approx(-1.30622405));
  CHECK(std::real(_log_gl_p3.L[0]) == Approx(-9.23735526));
  CHECK(std::real(_log_gl_p3.L[1]) == Approx(2.37396869));

  OptVariables opt_vars;
  UniqueOptObjRefs opt_objs;
  jas->extractOptimizableObjectRefs(opt_objs);
  REQUIRE(opt_objs.size() == 1);
  CHECK(opt_objs[0].getName() == "cG1");
  opt_objs[0].checkInVariablesExclusive(opt_vars);
  opt_vars.resetIndex();
  jas->checkOutVariables(opt_vars);
  opt_objs[0].resetParametersExclusive(opt_vars);

  const int nopt = opt_vars.size();
  Vector<ParticleSet::ValueType> dlogpsi(nopt);
  Vector<ParticleSet::ValueType> dhpsioverpsi(nopt);

  std::vector<double> refvals1 = {0.17404927, 0.30881786,  0.03441212, 0.31140348,  0.3374628,
                                  0.14393708, -0.17959687, 0.12910817, -0.14896848, 0.2460836};
  std::vector<double> refvals2 = {-0.433200292526692,  1.3469998192405797, -0.5970340626326731, 1.6549156762746264,
                                  2.155972109951776,   0.7377064401570266, -2.33721875453341,   0.20791372534745278,
                                  -3.0523924081649056, 1.7868809500942717};


  dlogpsi = 0;
  jas->evaluateDerivativesWF(elec_, opt_vars, dlogpsi);
  for (int i = 0; i < nopt; i++)
    CHECK(std::real(dlogpsi[i]) == Approx(refvals1[i]));

  dlogpsi = 0;
  jas->evaluateDerivatives(elec_, _log_gl_p3, opt_vars, dlogpsi, dhpsioverpsi);
  for (int i = 0; i < nopt; i++)
    CHECK(std::real(dlogpsi[i]) == Approx(refvals1[i]));
  for (int i = 0; i < nopt; i++)
    CHECK(std::real(dhpsioverpsi[i]) == Approx(refvals2[i]));

  // Twobody check
  const char* jk2input = R"(<tmp>
<jastrow name="Jk" type="kSpace" source="ion0">
  <correlation kc="5.0" type="Two-Body" symmetry="crystal">
    <coefficients id="cG2" type="Array">
    0.9531019536367156  0.18148850587408794  0.20772539137877666  0.9340655612889098  0.50544913283957
    </coefficients>
  </correlation>
</jastrow>
</tmp>
)";
  REQUIRE(doc.parseFromString(jk2input));

  root            = doc.getRoot();
  xmlNodePtr jas2 = xmlFirstElementChild(root);

  kSpaceJastrowBuilder jastrow2(c, elec_, ions_);
  std::unique_ptr<WaveFunctionComponent> wfc2(jastrow2.buildComponent(jas2));
  kSpaceJastrow* j2 = dynamic_cast<kSpaceJastrow*>(wfc2.get());

  // update all distance tables
  elec_.update();
  //reference values from python code in test directory
  WaveFunctionComponent::LogGL _log_gl_p4;
  _log_gl_p4.resizeAndReset(elec_.getTotalNum());
  logpsi_real = std::real(j2->evaluateLog(elec_, _log_gl_p4));
  CHECK(logpsi_real == Approx(1.3399793683));
  CHECK(std::real(_log_gl_p4.G[0][0]) == Approx(0.0));
  CHECK(std::real(_log_gl_p4.G[0][1]) == Approx(1.37913407));
  CHECK(std::real(_log_gl_p4.G[0][2]) == Approx(2.47457664));
  CHECK(std::real(_log_gl_p4.G[1][0]) == Approx(0.0));
  CHECK(std::real(_log_gl_p4.G[1][1]) == Approx(-1.37913407));
  CHECK(std::real(_log_gl_p4.G[1][2]) == Approx(-2.47457664));
  CHECK(std::real(_log_gl_p4.L[0]) == Approx(-1.13586493));
  CHECK(std::real(_log_gl_p4.L[1]) == Approx(-1.13586493));

  OptVariables opt_vars2;
  UniqueOptObjRefs opt_objs2;
  j2->extractOptimizableObjectRefs(opt_objs2);
  REQUIRE(opt_objs2.size() == 1);
  CHECK(opt_objs2[0].getName() == "cG2");
  opt_objs2[0].checkInVariablesExclusive(opt_vars2);
  opt_vars2.resetIndex();
  j2->checkOutVariables(opt_vars2);
  opt_objs2[0].resetParametersExclusive(opt_vars2);

  const int nopt2 = opt_vars2.size();
  Vector<ParticleSet::ValueType> dlogpsi2(nopt2);
  Vector<ParticleSet::ValueType> dhpsioverpsi2(nopt2);

  std::vector<double> refvals3 = {0.66537659, 0.51973641, 0.71270004, 0.25905169, 0.4381535};
  std::vector<double> refvals4 = {-1.2583630528695267, -2.8959032092323866, 4.02906470009512, -11.046492939481567,
                                  -7.338195726624974};

  dlogpsi2 = 0.0;
  j2->evaluateDerivativesWF(elec_, opt_vars2, dlogpsi2);
  for (int i = 0; i < nopt2; i++)
    CHECK(std::real(dlogpsi2[i]) == Approx(refvals3[i]));

  dlogpsi2      = 0.0;
  dhpsioverpsi2 = 0.0;
  j2->evaluateDerivatives(elec_, _log_gl_p4, opt_vars2, dlogpsi2, dhpsioverpsi2);
  for (int i = 0; i < nopt2; i++)
    CHECK(std::real(dlogpsi2[i]) == Approx(refvals3[i]));
  for (int i = 0; i < nopt2; i++)
    CHECK(std::real(dhpsioverpsi2[i]) == Approx(refvals4[i]));
}

TEST_CASE("kspace jastrow combined one-body and two-body pbyp", "[wavefunction]")
{
  // Non-orthogonal triclinic lattice with multi-species ions and 3 electrons.
  // Exercises evalGrad, ratio, ratioGrad, acceptMove, restore, evaluateRatiosAlltoOne,
  // and combined One-Body + Two-Body evaluateDerivatives / evaluateDerivativesWF.
  const char* xmltext = R"(<tmp>
  <simulationcell>
     <parameter name="lattice" units="bohr">
              2.20000000        0.00000000        0.00000000
             -0.35000000        2.40000000        0.00000000
              0.25000000        0.45000000        2.60000000
     </parameter>
     <parameter name="bconds">
        p p p
     </parameter>
     <parameter name="LR_dim_cutoff"> 15 </parameter>
  </simulationcell>
</tmp>)";
  Libxml2Document doc;
  REQUIRE(doc.parseFromString(xmltext));

  Lattice lattice;
  LatticeParser lp(lattice);
  lp.put(xmlFirstElementChild(doc.getRoot()));

  const SimulationCell simulation_cell(lattice);
  ParticleSet ions(simulation_cell);
  ParticleSet elec(simulation_cell);

  ions.setName("ion");
  ions.create({1, 2});
  ions.R[0] = {0.1, 0.2, 0.3};
  ions.R[1] = {1.1, 0.8, 0.4};
  ions.R[2] = {0.5, 1.5, 1.7};

  elec.setName("elec");
  elec.create({2, 1});
  elec.R[0] = {0.15, 0.25, 0.35};
  elec.R[1] = {0.85, 1.10, 0.60};
  elec.R[2] = {1.45, 0.40, 1.90};
  elec.update();

  auto make_jastrow = [&](ParticleSet& target) {
    auto j = std::make_unique<kSpaceJastrow>(ions, target, kSpaceJastrow::CRYSTAL, 3.5, "cG1", kSpaceJastrow::CRYSTAL,
                                             3.5, "cG2");
    OptVariables vars;
    UniqueOptObjRefs opt_objs;
    j->extractOptimizableObjectRefs(opt_objs);
    for (OptimizableObject& obj : opt_objs)
      obj.checkInVariablesExclusive(vars);
    vars.resetIndex();
    j->checkOutVariables(vars);

    // Populate deterministic non-zero coefficients for all 1-body and 2-body symmetry groups.
    OptVariables init_vars(vars);
    for (int i = 0; i < init_vars.size(); ++i)
      init_vars[i] = 0.25 * std::sin(0.7 * (i + 1)) + 0.1 * std::cos(0.3 * (i + 1));
    for (OptimizableObject& obj : opt_objs)
      obj.resetParametersExclusive(init_vars);
    return j;
  };

  auto jas = make_jastrow(elec);

  ParticleSet ref_elec(simulation_cell);
  ref_elec.setName("ref_elec");
  ref_elec.create({2, 1});
  ref_elec.R = elec.R;
  ref_elec.update();
  auto ref_jas = make_jastrow(ref_elec);

#if defined(MIXED_PRECISION)
  const double tol = 1e-4;
#else
  const double tol = 1e-10;
#endif

  WaveFunctionComponent::LogGL _log_gl_p5;
  _log_gl_p5.resizeAndReset(elec.getTotalNum());
  const double init_log = std::real(jas->evaluateLog(elec, _log_gl_p5));
  WaveFunctionComponent::LogGL _log_gl_p6;
  _log_gl_p6.resizeAndReset(ref_elec.getTotalNum());
  const double ref_log = std::real(ref_jas->evaluateLog(ref_elec, _log_gl_p6));
  CHECK(init_log == Approx(ref_log).margin(tol));

  // Verify initial evalGrad for every electron.
  for (int iat = 0; iat < elec.getTotalNum(); ++iat)
  {
    const auto g = jas->evalGrad(elec, iat);
    for (int dim = 0; dim < 3; ++dim)
      CHECK(std::real(g[dim]) == Approx(std::real(_log_gl_p6.G[iat][dim])).margin(tol));
  }

  // Exercise PbyP sequence: evalGrad -> ratio / ratioGrad -> acceptMove / restore.
  for (int step = 0; step < 9; ++step)
  {
    CAPTURE(step);
    const int iat = step % 3;

    ref_elec.R = elec.R;
    ref_elec.update();
    WaveFunctionComponent::LogGL _log_gl_p7;
    _log_gl_p7.resizeAndReset(ref_elec.getTotalNum());
    const double old_log = std::real(ref_jas->evaluateLog(ref_elec, _log_gl_p7));

    // Check evalGrad before move (must use current cached TwoBody_rhoG).
    const auto grad_before = jas->evalGrad(elec, iat);
    for (int dim = 0; dim < 3; ++dim)
      CHECK(std::real(grad_before[dim]) == Approx(std::real(_log_gl_p7.G[iat][dim])).margin(tol));

    const ParticleSet::PosType disp(0.13 - 0.02 * step, -0.07 + 0.03 * step, 0.09);
    elec.makeMove(iat, disp);
    ref_elec.R[iat] += disp;
    ref_elec.update();
    WaveFunctionComponent::LogGL _log_gl_p8;
    _log_gl_p8.resizeAndReset(ref_elec.getTotalNum());
    const double new_log = std::real(ref_jas->evaluateLog(ref_elec, _log_gl_p8));
    const double exp_rat = std::exp(new_log - old_log);

    if (step % 2 == 0)
    {
      CHECK(std::real(jas->ratio(elec, iat)) == Approx(exp_rat).epsilon(tol));
    }
    else
    {
      // Non-zero initial grad_iat to verify additive (+=) accumulation.
      WaveFunctionComponent::GradType grad_iat(0.5, -0.25, 0.75);
      const auto rat = jas->ratioGrad(elec, iat, grad_iat);
      CHECK(std::real(rat) == Approx(exp_rat).epsilon(tol));
      CHECK(std::real(grad_iat[0]) == Approx(0.5 + std::real(_log_gl_p8.G[iat][0])).margin(tol));
      CHECK(std::real(grad_iat[1]) == Approx(-0.25 + std::real(_log_gl_p8.G[iat][1])).margin(tol));
      CHECK(std::real(grad_iat[2]) == Approx(0.75 + std::real(_log_gl_p8.G[iat][2])).margin(tol));
    }

    if (step % 3 == 1)
    {
      jas->restore(iat);
      elec.rejectMove(iat);
      CHECK(std::real(jas->get_log_value()) == Approx(old_log).margin(tol));
    }
    else
    {
      jas->acceptMove(elec, iat);
      elec.acceptMove(iat);
      CHECK(std::real(jas->get_log_value()) == Approx(new_log).margin(tol));
    }
  }

  // Verify evalGrad for all electrons after PbyP moves.
  ref_elec.R = elec.R;
  ref_elec.update();
  WaveFunctionComponent::LogGL _log_gl_p9;
  _log_gl_p9.resizeAndReset(ref_elec.getTotalNum());
  const double post_pbyp_log = std::real(ref_jas->evaluateLog(ref_elec, _log_gl_p9));
  for (int iat = 0; iat < elec.getTotalNum(); ++iat)
  {
    const auto g = jas->evalGrad(elec, iat);
    for (int dim = 0; dim < 3; ++dim)
      CHECK(std::real(g[dim]) == Approx(std::real(_log_gl_p9.G[iat][dim])).margin(tol));
  }

  // Verify evaluateRatiosAlltoOne against single-particle ratio() and full evaluateLog().
  const ParticleSet::PosType vpos(0.62, 1.31, 0.94);
  elec.makeVirtualMoves(vpos);
  std::vector<WaveFunctionComponent::ValueType> all_ratios(elec.getTotalNum());
  jas->evaluateRatiosAlltoOne(elec, all_ratios);
  for (int iat = 0; iat < elec.getTotalNum(); ++iat)
  {
    elec.makeMove(iat, vpos - elec.R[iat]);
    const double r_single = std::real(jas->ratio(elec, iat));
    jas->restore(iat);
    elec.rejectMove(iat);
    CHECK(std::real(all_ratios[iat]) == Approx(r_single).epsilon(tol));

    ref_elec.R      = elec.R;
    ref_elec.R[iat] = vpos;
    ref_elec.update();
    WaveFunctionComponent::LogGL _log_gl_p10;
    _log_gl_p10.resizeAndReset(ref_elec.getTotalNum());
    const double v_log = std::real(ref_jas->evaluateLog(ref_elec, _log_gl_p10));
    CHECK(std::real(all_ratios[iat]) == Approx(std::exp(v_log - post_pbyp_log)).epsilon(tol));
  }

  // Verify evaluateRatios(VirtualParticleSet, ratios) against single-particle ratio().
  VirtualParticleSet VP(elec);
  const std::vector<ParticleSet::PosType> vp_disps = {
      {0.21, -0.14, 0.33}, {-0.18, 0.27, -0.09}, {0.05, 0.12, -0.25}};
  std::vector<WaveFunctionComponent::ValueType> vp_ratios(vp_disps.size());
  VP.makeMoves(elec, 1, vp_disps);
  jas->evaluateRatios(VP, vp_ratios);
  for (size_t k = 0; k < vp_disps.size(); ++k)
  {
    elec.makeMove(1, vp_disps[k]);
    const double r_single = std::real(jas->ratio(elec, 1));
    jas->restore(1);
    elec.rejectMove(1);
    CHECK(std::real(vp_ratios[k]) == Approx(r_single).epsilon(tol));
  }

  // Verify combined One-Body + Two-Body evaluateDerivativesWF and evaluateDerivatives
  // against central finite differences, as well as independent One-Body-only and Two-Body-only optimization.
  WaveFunctionComponent::LogGL _log_gl_p11;
  _log_gl_p11.resizeAndReset(elec.getTotalNum());
  jas->evaluateLog(elec, _log_gl_p11);

  OptVariables opt_vars;
  UniqueOptObjRefs opt_objs;
  jas->extractOptimizableObjectRefs(opt_objs);
  REQUIRE(opt_objs.size() == 2);
  CHECK(opt_objs[0].getName() == "cG1");
  CHECK(opt_objs[1].getName() == "cG2");
  for (OptimizableObject& obj : opt_objs)
    obj.checkInVariablesExclusive(opt_vars);
  opt_vars.resetIndex();
  jas->checkOutVariables(opt_vars);
  const int nopt = opt_vars.size();
  REQUIRE(nopt > 0);

  Vector<ParticleSet::ValueType> dlogpsi_wf(nopt), dlogpsi(nopt), dhpsioverpsi(nopt);
  dlogpsi_wf   = 0;
  dlogpsi      = 0;
  dhpsioverpsi = 0;
  jas->evaluateDerivativesWF(elec, opt_vars, dlogpsi_wf);
  jas->evaluateDerivatives(elec, _log_gl_p11, opt_vars, dlogpsi, dhpsioverpsi);

  for (int p = 0; p < nopt; ++p)
    CHECK(std::real(dlogpsi_wf[p]) == Approx(std::real(dlogpsi[p])).margin(tol));

  // Independent one-body-only optimization (only cG1 checked in).
  OptVariables opt_vars_j1;
  opt_objs[0].checkInVariablesExclusive(opt_vars_j1);
  opt_vars_j1.resetIndex();
  const int nopt_j1 = opt_vars_j1.size();
  REQUIRE(nopt_j1 > 0);
  REQUIRE(nopt_j1 < nopt);
  jas->checkOutVariables(opt_vars_j1);
  Vector<ParticleSet::ValueType> dlogpsi_j1_wf(nopt_j1), dlogpsi_j1(nopt_j1), dhpsioverpsi_j1(nopt_j1);
  dlogpsi_j1_wf   = 0;
  dlogpsi_j1      = 0;
  dhpsioverpsi_j1 = 0;
  jas->evaluateDerivativesWF(elec, opt_vars_j1, dlogpsi_j1_wf);
  jas->evaluateDerivatives(elec, _log_gl_p11, opt_vars_j1, dlogpsi_j1, dhpsioverpsi_j1);
  for (int p = 0; p < nopt_j1; ++p)
  {
    CHECK(std::real(dlogpsi_j1_wf[p]) == Approx(std::real(dlogpsi[p])).margin(tol));
    CHECK(std::real(dlogpsi_j1[p]) == Approx(std::real(dlogpsi[p])).margin(tol));
    CHECK(std::real(dhpsioverpsi_j1[p]) == Approx(std::real(dhpsioverpsi[p])).margin(tol));
  }

  // Independent two-body-only optimization (only cG2 checked in).
  OptVariables opt_vars_j2;
  opt_objs[1].checkInVariablesExclusive(opt_vars_j2);
  opt_vars_j2.resetIndex();
  const int nopt_j2 = opt_vars_j2.size();
  REQUIRE(nopt_j2 == nopt - nopt_j1);
  jas->checkOutVariables(opt_vars_j2);
  Vector<ParticleSet::ValueType> dlogpsi_j2_wf(nopt_j2), dlogpsi_j2(nopt_j2), dhpsioverpsi_j2(nopt_j2);
  dlogpsi_j2_wf   = 0;
  dlogpsi_j2      = 0;
  dhpsioverpsi_j2 = 0;
  jas->evaluateDerivativesWF(elec, opt_vars_j2, dlogpsi_j2_wf);
  jas->evaluateDerivatives(elec, _log_gl_p11, opt_vars_j2, dlogpsi_j2, dhpsioverpsi_j2);
  for (int p = 0; p < nopt_j2; ++p)
  {
    CHECK(std::real(dlogpsi_j2_wf[p]) == Approx(std::real(dlogpsi[nopt_j1 + p])).margin(tol));
    CHECK(std::real(dlogpsi_j2[p]) == Approx(std::real(dlogpsi[nopt_j1 + p])).margin(tol));
    CHECK(std::real(dhpsioverpsi_j2[p]) == Approx(std::real(dhpsioverpsi[nopt_j1 + p])).margin(tol));
  }

#if !defined(MIXED_PRECISION)
  UniqueOptObjRefs ref_opt_objs;
  ref_jas->extractOptimizableObjectRefs(ref_opt_objs);
  const double dh = 1e-6;
  const auto eval_log_and_ke = [&](const OptVariables& v, double& ke_out) {
    for (OptimizableObject& obj : ref_opt_objs)
      obj.resetParametersExclusive(v);
    ref_elec.R = elec.R;
    ref_elec.update();
    WaveFunctionComponent::LogGL _log_gl_p12;
    _log_gl_p12.resizeAndReset(ref_elec.getTotalNum());
    const double lv = std::real(ref_jas->evaluateLog(ref_elec, _log_gl_p12));
    double ke        = 0.0;
    for (int iat = 0; iat < ref_elec.getTotalNum(); ++iat)
      ke += -0.5 * (std::real(_log_gl_p12.L[iat]) + std::real(dot(_log_gl_p12.G[iat], _log_gl_p12.G[iat])));
    ke_out = ke;
    return lv;
  };

  for (int p = 0; p < nopt; ++p)
  {
    OptVariables vp(opt_vars), vm(opt_vars);
    vp[p] = std::real(opt_vars[p]) + dh;
    vm[p] = std::real(opt_vars[p]) - dh;
    double ke_p = 0.0, ke_m = 0.0;
    const double lp = eval_log_and_ke(vp, ke_p);
    const double lm = eval_log_and_ke(vm, ke_m);
    CHECK(std::real(dlogpsi[p]) == Approx((lp - lm) / (2.0 * dh)).margin(1e-6));
    CHECK(std::real(dhpsioverpsi[p]) == Approx((ke_p - ke_m) / (2.0 * dh)).margin(1e-5));
  }
#endif
}

TEST_CASE("kspace jastrow buffer and clone", "[wavefunction]")
{
  const char* xmltext = R"(<tmp>
  <simulationcell>
     <parameter name="lattice" units="bohr">
              4.00000000        0.00000000        0.00000000
              0.00000000        4.00000000        0.00000000
              0.00000000        0.00000000        4.00000000
     </parameter>
     <parameter name="bconds">
        p p p
     </parameter>
     <parameter name="LR_dim_cutoff"> 15 </parameter>
  </simulationcell>
</tmp>)";
  Libxml2Document doc;
  REQUIRE(doc.parseFromString(xmltext));

  Lattice lattice;
  LatticeParser lp(lattice);
  lp.put(xmlFirstElementChild(doc.getRoot()));

  const SimulationCell simulation_cell(lattice);
  ParticleSet ions(simulation_cell);
  ParticleSet elec(simulation_cell);

  ions.setName("ion");
  ions.create({1, 1});
  ions.R[0] = {0.0, 0.0, 0.0};
  ions.R[1] = {1.3, 0.7, 2.1};

  elec.setName("elec");
  elec.create({2, 1});
  elec.R[0] = {0.3, 1.2, 2.4};
  elec.R[1] = {2.1, 0.5, 1.1};
  elec.R[2] = {3.2, 2.8, 0.4};
  elec.update();

  auto jas = std::make_unique<kSpaceJastrow>(ions, elec, kSpaceJastrow::ISOTROPIC, 2.5, "cG1",
                                             kSpaceJastrow::ISOTROPIC, 2.5, "cG2");
  OptVariables vars;
  UniqueOptObjRefs opt_objs;
  jas->extractOptimizableObjectRefs(opt_objs);
  for (OptimizableObject& obj : opt_objs)
    obj.checkInVariablesExclusive(vars);
  vars.resetIndex();
  jas->checkOutVariables(vars);
  for (int i = 0; i < vars.size(); ++i)
    vars[i] = 0.2 * (i + 1) * ((i % 2 == 0) ? 1.0 : -0.5);
  for (OptimizableObject& obj : opt_objs)
    obj.resetParametersExclusive(vars);

#if defined(MIXED_PRECISION)
  const double tol = 1e-4;
#else
  const double tol = 1e-10;
#endif

  // Full WFBuffer lifecycle matching QMCUpdateBase:
  // registerData -> allocate -> copyFromBuffer -> evaluateLog -> updateBuffer -> copyFromBuffer -> PbyP -> updateBuffer.
  WaveFunctionComponent::WFBufferType buf;
  jas->registerData(elec, buf);
  buf.allocate();
  buf.rewind();
  jas->copyFromBuffer(elec, buf);
  WaveFunctionComponent::LogGL _log_gl_p13;
  _log_gl_p13.resizeAndReset(elec.getTotalNum());
  jas->evaluateLog(elec, _log_gl_p13);
  buf.rewind();
  _log_gl_p13.reset();
  jas->updateBuffer(elec, _log_gl_p13, buf, false);
  buf.rewind();
  jas->copyFromBuffer(elec, buf);

  // Perform accepted and rejected moves.
  const ParticleSet::PosType d0(0.2, -0.15, 0.1);
  elec.makeMove(0, d0);
  WaveFunctionComponent::GradType g0(0.0);
  jas->ratioGrad(elec, 0, g0);
  jas->acceptMove(elec, 0);
  elec.acceptMove(0);

  const ParticleSet::PosType d1(-0.1, 0.25, -0.2);
  elec.makeMove(1, d1);
  jas->ratio(elec, 1);
  jas->restore(1);
  elec.rejectMove(1);

  const ParticleSet::PosType d2(0.15, 0.1, -0.3);
  elec.makeMove(2, d2);
  WaveFunctionComponent::GradType g2(0.0);
  jas->ratioGrad(elec, 2, g2);
  jas->acceptMove(elec, 2);
  elec.acceptMove(2);

  buf.rewind();
  _log_gl_p13.reset();
  const double upd_lv = std::real(jas->updateBuffer(elec, _log_gl_p13, buf));

  // Verify against a fresh clone evaluated from scratch and loaded via copyFromBuffer.
  ParticleSet elec_clone(simulation_cell);
  elec_clone.setName("elec_clone");
  elec_clone.create({2, 1});
  elec_clone.R = elec.R;
  elec_clone.update();

  auto clone = jas->makeClone(elec_clone);
  WaveFunctionComponent::LogGL _log_gl_p14;
  _log_gl_p14.resizeAndReset(elec_clone.getTotalNum());
  const double ref_lv = std::real(clone->evaluateLog(elec_clone, _log_gl_p14));

  CHECK(upd_lv == Approx(ref_lv).margin(tol));
  for (int iat = 0; iat < elec.getTotalNum(); ++iat)
  {
    for (int dim = 0; dim < 3; ++dim)
      CHECK(std::real(_log_gl_p13.G[iat][dim]) == Approx(std::real(_log_gl_p14.G[iat][dim])).margin(tol));
    CHECK(std::real(_log_gl_p13.L[iat]) == Approx(std::real(_log_gl_p14.L[iat])).margin(tol));
  }

  // Test evaluateGL consistency.
  ParticleSet::ParticleGradient gl_G(elec.getTotalNum());
  ParticleSet::ParticleLaplacian gl_L(elec.getTotalNum());
  gl_G              = 0;
  gl_L              = 0;
  WaveFunctionComponent::LogGL _log_gl_p15;
  _log_gl_p15.G = gl_G;
  _log_gl_p15.L = gl_L;
  const double gl_lv = std::real(jas->evaluateGL(elec, _log_gl_p15, false));
  gl_G = _log_gl_p15.G;
  gl_L = _log_gl_p15.L;
  CHECK(gl_lv == Approx(ref_lv).margin(tol));
  for (int iat = 0; iat < elec.getTotalNum(); ++iat)
  {
    for (int dim = 0; dim < 3; ++dim)
      CHECK(std::real(gl_G[iat][dim]) == Approx(std::real(_log_gl_p14.G[iat][dim])).margin(tol));
    CHECK(std::real(gl_L[iat]) == Approx(std::real(_log_gl_p14.L[iat])).margin(tol));
  }

  // Test copyFromBuffer on the clone followed by evalGrad and ratioGrad.
  auto clone2 = jas->makeClone(elec_clone);
  buf.rewind();
  clone2->copyFromBuffer(elec_clone, buf);
  for (int iat = 0; iat < elec.getTotalNum(); ++iat)
  {
    const auto g_orig  = jas->evalGrad(elec, iat);
    const auto g_clone = clone2->evalGrad(elec_clone, iat);
    for (int dim = 0; dim < 3; ++dim)
      CHECK(std::real(g_clone[dim]) == Approx(std::real(g_orig[dim])).margin(tol));
  }

  const ParticleSet::PosType dtest(0.08, -0.12, 0.17);
  elec.makeMove(1, dtest);
  elec_clone.makeMove(1, dtest);
  WaveFunctionComponent::GradType g_orig_new(0.0), g_clone_new(0.0);
  const auto r_orig  = jas->ratioGrad(elec, 1, g_orig_new);
  const auto r_clone = clone2->ratioGrad(elec_clone, 1, g_clone_new);
  CHECK(std::real(r_clone) == Approx(std::real(r_orig)).epsilon(tol));
  for (int dim = 0; dim < 3; ++dim)
    CHECK(std::real(g_clone_new[dim]) == Approx(std::real(g_orig_new[dim])).margin(tol));
  jas->restore(1);
  elec.rejectMove(1);
  clone2->restore(1);
  elec_clone.rejectMove(1);
}

TEST_CASE("kspace jastrow symmetry modes", "[wavefunction]")
{
  const char* xmltext = R"(<tmp>
  <simulationcell>
     <parameter name="lattice" units="bohr">
              4.00000000        0.00000000        0.00000000
              0.00000000        4.00000000        0.00000000
              0.00000000        0.00000000        4.00000000
     </parameter>
     <parameter name="bconds">
        p p p
     </parameter>
     <parameter name="LR_dim_cutoff"> 15 </parameter>
  </simulationcell>
</tmp>)";
  Libxml2Document doc;
  REQUIRE(doc.parseFromString(xmltext));

  Lattice lattice;
  LatticeParser lp(lattice);
  lp.put(xmlFirstElementChild(doc.getRoot()));

  const SimulationCell simulation_cell(lattice);
  ParticleSet ions(simulation_cell);
  ParticleSet elec(simulation_cell);

  // Two distinct ion species at asymmetric positions to exercise CRYSTAL symmetry comparator.
  ions.setName("ion");
  ions.create({1, 2});
  ions.R[0] = {0.0, 0.0, 0.0};
  ions.R[1] = {0.9, 1.4, 0.3};
  ions.R[2] = {2.2, 0.6, 1.8};

  elec.setName("elec");
  elec.create({2, 0});
  elec.R[0] = {0.5, 1.1, 2.2};
  elec.R[1] = {2.7, 0.4, 1.5};
  elec.update();

#if defined(MIXED_PRECISION)
  const double tol = 1e-4;
#else
  const double tol = 1e-10;
#endif

  const auto count_vars = [&](kSpaceJastrow::SymmetryType symm) {
    kSpaceJastrow j(ions, elec, symm, 2.5, "cG1", symm, 2.5, "cG2");
    OptVariables v;
    UniqueOptObjRefs opt_objs;
    j.extractOptimizableObjectRefs(opt_objs);
    for (OptimizableObject& obj : opt_objs)
      obj.checkInVariablesExclusive(v);
    return v.size();
  };

  const int n_iso   = count_vars(kSpaceJastrow::ISOTROPIC);
  const int n_cryst = count_vars(kSpaceJastrow::CRYSTAL);
  const int n_none  = count_vars(kSpaceJastrow::NOSYMM);
  REQUIRE(n_iso > 0);
  CHECK(n_iso <= n_cryst);
  CHECK(n_cryst <= n_none);

  // Verify NOSYMM evaluation and PbyP consistency.
  kSpaceJastrow j_nosymm(ions, elec, kSpaceJastrow::NOSYMM, 2.5, "cG1", kSpaceJastrow::NOSYMM, 2.5, "cG2");
  OptVariables vars;
  UniqueOptObjRefs opt_objs;
  j_nosymm.extractOptimizableObjectRefs(opt_objs);
  for (OptimizableObject& obj : opt_objs)
    obj.checkInVariablesExclusive(vars);
  vars.resetIndex();
  j_nosymm.checkOutVariables(vars);
  for (int i = 0; i < vars.size(); ++i)
    vars[i] = 0.15 * std::cos(0.4 * (i + 1));
  for (OptimizableObject& obj : opt_objs)
    obj.resetParametersExclusive(vars);

  WaveFunctionComponent::LogGL _log_gl_0;
  _log_gl_0.resizeAndReset(elec.getTotalNum());
  const double old_lv = std::real(j_nosymm.evaluateLog(elec, _log_gl_0));
  const auto g_eval   = j_nosymm.evalGrad(elec, 0);
  for (int dim = 0; dim < 3; ++dim)
    CHECK(std::real(g_eval[dim]) == Approx(std::real(_log_gl_0.G[0][dim])).margin(tol));

  const ParticleSet::PosType disp(0.14, -0.19, 0.11);
  elec.makeMove(0, disp);
  WaveFunctionComponent::GradType g_new(0.0);
  const double rat = std::real(j_nosymm.ratioGrad(elec, 0, g_new));
  j_nosymm.acceptMove(elec, 0);
  elec.acceptMove(0);

  WaveFunctionComponent::LogGL _log_gl_1;
  _log_gl_1.resizeAndReset(elec.getTotalNum());
  const double new_lv = std::real(j_nosymm.evaluateLog(elec, _log_gl_1));
  CHECK(rat == Approx(std::exp(new_lv - old_lv)).epsilon(tol));
  for (int dim = 0; dim < 3; ++dim)
    CHECK(std::real(g_new[dim]) == Approx(std::real(_log_gl_1.G[0][dim])).margin(tol));
}

TEST_CASE("kspace jastrow partial one-body variable checkout", "[wavefunction]")
{
  const char* xmltext = R"(<tmp>
  <simulationcell>
     <parameter name="lattice" units="bohr">
              4.00000000        0.00000000        0.00000000
              0.00000000        4.00000000        0.00000000
              0.00000000        0.00000000        4.00000000
     </parameter>
     <parameter name="bconds">
        p p p
     </parameter>
     <parameter name="LR_dim_cutoff"> 15 </parameter>
  </simulationcell>
</tmp>)";
  Libxml2Document doc;
  REQUIRE(doc.parseFromString(xmltext));

  Lattice lattice;
  LatticeParser lp(lattice);
  lp.put(xmlFirstElementChild(doc.getRoot()));

  const SimulationCell simulation_cell(lattice);
  ParticleSet ions(simulation_cell);
  ParticleSet elec(simulation_cell);

  ions.setName("ion");
  ions.create({1, 1});
  ions.R[0] = {0.0, 0.0, 0.0};
  ions.R[1] = {1.25, 0.5, 2.25};

  elec.setName("elec");
  elec.create({2, 1});
  elec.R[0] = {0.3, 1.2, 2.4};
  elec.R[1] = {2.1, 0.5, 1.1};
  elec.R[2] = {3.2, 2.8, 0.4};
  elec.update();

  kSpaceJastrow jas(ions, elec, kSpaceJastrow::CRYSTAL, 2.5, "cG1", kSpaceJastrow::CRYSTAL, 2.5, "cG2");
  OptVariables vars;
  UniqueOptObjRefs opt_objs;
  jas.extractOptimizableObjectRefs(opt_objs);
  REQUIRE(opt_objs.size() == 2);
  for (OptimizableObject& obj : opt_objs)
    obj.checkInVariablesExclusive(vars);
  vars.resetIndex();
  jas.checkOutVariables(vars);
  const int nvars = vars.size();
  REQUIRE(nvars > 2);

  for (int i = 0; i < nvars; ++i)
    vars[i] = 0.08 * std::cos(0.5 * (i + 1));
  for (OptimizableObject& obj : opt_objs)
    obj.resetParametersExclusive(vars);

#if defined(MIXED_PRECISION)
  const double tol = 1e-3;
#else
  const double tol = 1e-7;
#endif

  // Full reference derivatives
  WaveFunctionComponent::LogGL log_gl;
  log_gl.resizeAndReset(elec.getTotalNum());
  jas.evaluateLog(elec, log_gl);
  Vector<WaveFunctionComponent::ValueType> dlog_full(nvars), dh_full(nvars);
  dlog_full = WaveFunctionComponent::ValueType(0);
  dh_full   = WaveFunctionComponent::ValueType(0);
  jas.evaluateDerivatives(elec, log_gl, vars, dlog_full, dh_full);

  // Split real/imag one-body subset: imag-only (shell 0) + real-only (shell 1)
  OptVariables one_all;
  opt_objs[0].checkInVariablesExclusive(one_all);
  one_all.resetIndex();
  REQUIRE(one_all.size() >= 4);
  OptVariables one_subset;
  one_subset.insert(one_all.name(1), std::real(vars[vars.getIndex(one_all.name(1))]), true, optimize::LOGLINEAR_P);
  one_subset.insert(one_all.name(2), std::real(vars[vars.getIndex(one_all.name(2))]), true, optimize::LOGLINEAR_P);
  one_subset.resetIndex();

  jas.checkOutVariables(one_subset);
  log_gl.reset();
  jas.evaluateLog(elec, log_gl);

  Vector<WaveFunctionComponent::ValueType> dlog_sub(one_subset.size()), dh_sub(one_subset.size());
  dlog_sub = WaveFunctionComponent::ValueType(0);
  dh_sub   = WaveFunctionComponent::ValueType(0);
  jas.evaluateDerivatives(elec, log_gl, one_subset, dlog_sub, dh_sub);

  Vector<WaveFunctionComponent::ValueType> dlog_wf_sub(one_subset.size());
  dlog_wf_sub = WaveFunctionComponent::ValueType(0);
  jas.evaluateDerivativesWF(elec, one_subset, dlog_wf_sub);

  for (int i = 0; i < one_subset.size(); ++i)
  {
    const int full_idx = vars.getIndex(one_subset.name(i));
    REQUIRE(full_idx >= 0);
    CHECK(std::real(dlog_sub[i]) == Approx(std::real(dlog_full[full_idx])).margin(tol));
    CHECK(std::real(dh_sub[i]) == Approx(std::real(dh_full[full_idx])).margin(tol));
    CHECK(std::real(dlog_wf_sub[i]) == Approx(std::real(dlog_full[full_idx])).margin(tol));
  }

  // Verify partial one-body resetParametersExclusive updates only checked-out indices without misaligning pairs
  one_subset[0] = 0.25;
  one_subset[1] = -0.35;
  opt_objs[0].resetParametersExclusive(one_subset);

  OptVariables expected_vars = vars;
  expected_vars[vars.getIndex(one_all.name(1))] = 0.25;
  expected_vars[vars.getIndex(one_all.name(2))] = -0.35;
  kSpaceJastrow jas_ref(ions, elec, kSpaceJastrow::CRYSTAL, 2.5, "cG1", kSpaceJastrow::CRYSTAL, 2.5, "cG2");
  UniqueOptObjRefs ref_objs;
  jas_ref.extractOptimizableObjectRefs(ref_objs);
  jas_ref.checkOutVariables(expected_vars);
  for (OptimizableObject& obj : ref_objs)
    obj.resetParametersExclusive(expected_vars);

  WaveFunctionComponent::LogGL log_gl_sub, log_gl_ref;
  log_gl_sub.resizeAndReset(elec.getTotalNum());
  log_gl_ref.resizeAndReset(elec.getTotalNum());
  const double lv_sub = std::real(jas.evaluateLog(elec, log_gl_sub));
  const double lv_ref = std::real(jas_ref.evaluateLog(elec, log_gl_ref));
  CHECK(lv_sub == Approx(lv_ref).margin(tol));
}

TEST_CASE("kspace jastrow evaluateWeightedDerivRatios", "[wavefunction]")
{
  const char* xmltext = R"(<tmp>
  <simulationcell>
     <parameter name="lattice" units="bohr">
              4.00000000        0.00000000        0.00000000
              0.00000000        4.00000000        0.00000000
              0.00000000        0.00000000        4.00000000
     </parameter>
     <parameter name="bconds">
        p p p
     </parameter>
     <parameter name="LR_dim_cutoff"> 15 </parameter>
  </simulationcell>
</tmp>)";
  Libxml2Document doc;
  REQUIRE(doc.parseFromString(xmltext));

  Lattice lattice;
  LatticeParser lp(lattice);
  lp.put(xmlFirstElementChild(doc.getRoot()));

  const SimulationCell simulation_cell(lattice);
  ParticleSet ions(simulation_cell);
  ParticleSet elec(simulation_cell);

  ions.setName("ion");
  ions.create({1, 1});
  ions.R[0] = {0.0, 0.0, 0.0};
  ions.R[1] = {1.25, 0.5, 2.25};

  elec.setName("elec");
  elec.create({2, 1});
  elec.R[0] = {0.3, 1.2, 2.4};
  elec.R[1] = {2.1, 0.5, 1.1};
  elec.R[2] = {3.2, 2.8, 0.4};
  elec.update();

  kSpaceJastrow jas(ions, elec, kSpaceJastrow::CRYSTAL, 2.5, "cG1", kSpaceJastrow::CRYSTAL, 2.5, "cG2");
  OptVariables vars;
  UniqueOptObjRefs opt_objs;
  jas.extractOptimizableObjectRefs(opt_objs);
  REQUIRE(opt_objs.size() == 2);
  for (OptimizableObject& obj : opt_objs)
    obj.checkInVariablesExclusive(vars);
  vars.resetIndex();
  jas.checkOutVariables(vars);
  const int nvars = vars.size();
  REQUIRE(nvars > 2);

  for (int i = 0; i < nvars; ++i)
    vars[i] = 0.08 * std::cos(0.5 * (i + 1));
  for (OptimizableObject& obj : opt_objs)
    obj.resetParametersExclusive(vars);

  WaveFunctionComponent::LogGL log_gl;
  log_gl.resizeAndReset(elec.getTotalNum());
  jas.evaluateLog(elec, log_gl);

  VirtualParticleSet vp(elec);
  std::vector<ParticleSet::SingleParticlePos> deltaV = {
      {0.25, -0.35, 0.15},
      {-0.40, 0.20, 0.30},
      {0.10, 0.45, -0.25},
  };
  const int ref_ptcl = 1;
  vp.makeMoves(elec, ref_ptcl, deltaV);

  const size_t nq = deltaV.size();
  std::vector<WaveFunctionComponent::ValueType> ratios(nq);
  jas.evaluateRatios(vp, ratios);

  const std::vector<WaveFunctionComponent::ValueType> weights = {
      WaveFunctionComponent::ValueType(0.7),
      WaveFunctionComponent::ValueType(-1.3),
      WaveFunctionComponent::ValueType(0.45),
  };

  Vector<WaveFunctionComponent::ValueType> dhpsioverpsi(nvars);
  for (int i = 0; i < nvars; ++i)
    dhpsioverpsi[i] = WaveFunctionComponent::ValueType(0.1 * (i + 1));
  const Vector<WaveFunctionComponent::ValueType> initial = dhpsioverpsi;

  jas.evaluateWeightedDerivRatios(vp, vars, weights, ratios, dhpsioverpsi);

  // Reference derivatives verified against double-precision central finite differences (< 1.1e-11)
  const std::array<double, 24> ref_derivs = {
      9.037623900654546e-03,  2.820425725743148e-03,  -2.301841872411337e-04, -1.745038310961711e-02,
      3.584803200377795e-03,  -6.846249124584869e-03, 6.414769619485061e-03,  2.005240910604722e-03,
      5.032408396451693e-03,  1.553822257698356e-02,  -2.346989486980511e-02, 9.900170444247847e-03,
      -1.494684277482095e-02, -1.576310654348267e-02, 6.916708288815965e-03,  4.379058043003647e-03,
      0.000000000000000e+00,  1.679553196275196e-02,  -4.431060441625778e-03, -5.145607379581518e-02,
      -3.656892455714100e-02, 4.513328828536345e-02,  -1.625347236523478e-02, -8.040200649065188e-03,
  };
  REQUIRE(nvars == static_cast<int>(ref_derivs.size()));

#if defined(MIXED_PRECISION)
  const double tol = 1e-5;
#else
  const double tol = 1e-10;
#endif
  for (int p = 0; p < nvars; ++p)
  {
    const double analytic = std::real(dhpsioverpsi[p] - initial[p]);
    CAPTURE(p, analytic, ref_derivs[p]);
    CHECK(analytic == Approx(ref_derivs[p]).margin(tol));
  }

  // Verify partial checkout (only two-body active leaves one-body slots untouched)
  OptVariables two_only;
  opt_objs[1].checkInVariablesExclusive(two_only);
  two_only.resetIndex();
  for (int i = 0; i < two_only.size(); ++i)
    two_only[i] = vars[vars.getIndex(two_only.name(i))];
  jas.checkOutVariables(two_only);
  log_gl.reset();
  jas.evaluateLog(elec, log_gl);
  jas.evaluateRatios(vp, ratios);

  Vector<WaveFunctionComponent::ValueType> dh_two(two_only.size());
  dh_two = WaveFunctionComponent::ValueType(0);
  jas.evaluateWeightedDerivRatios(vp, two_only, weights, ratios, dh_two);
  for (int i = 0; i < two_only.size(); ++i)
  {
    const int full_idx = vars.getIndex(two_only.name(i));
    REQUIRE(full_idx >= 0);
    CHECK(std::real(dh_two[i]) == Approx(std::real(dhpsioverpsi[full_idx] - initial[full_idx])).margin(tol));
  }

  // Verify split real/imag one-body partial checkout (shell 0 imag-only + shell 1 real-only)
  OptVariables one_all;
  opt_objs[0].checkInVariablesExclusive(one_all);
  one_all.resetIndex();
  REQUIRE(one_all.size() >= 4);
  OptVariables one_subset;
  one_subset.insert(one_all.name(1), std::real(vars[vars.getIndex(one_all.name(1))]), true, optimize::LOGLINEAR_P);
  one_subset.insert(one_all.name(2), std::real(vars[vars.getIndex(one_all.name(2))]), true, optimize::LOGLINEAR_P);
  one_subset.resetIndex();

  jas.checkOutVariables(one_subset);
  log_gl.reset();
  jas.evaluateLog(elec, log_gl);
  jas.evaluateRatios(vp, ratios);

  Vector<WaveFunctionComponent::ValueType> dh_one_sub(one_subset.size());
  dh_one_sub = WaveFunctionComponent::ValueType(0);
  jas.evaluateWeightedDerivRatios(vp, one_subset, weights, ratios, dh_one_sub);
  for (int i = 0; i < one_subset.size(); ++i)
  {
    const int full_idx = vars.getIndex(one_subset.name(i));
    REQUIRE(full_idx >= 0);
    CHECK(std::real(dh_one_sub[i]) == Approx(std::real(dhpsioverpsi[full_idx] - initial[full_idx])).margin(tol));
  }
}
} // namespace qmcplusplus

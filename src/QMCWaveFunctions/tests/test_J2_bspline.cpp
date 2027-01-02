//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Mark Dewing, markdewing@gmail.com, University of Illinois at Urbana-Champaign
//
// File created by: Mark Dewing, markdewing@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_test_macros.hpp>
#include "Utilities/for_testing/Catch2Approx.h"

#include "OhmmsData/Libxml2Doc.h"
#include "OhmmsPETE/OhmmsMatrix.h"
#include "Particle/ParticleSet.h"
#include "Particle/VirtualParticleSet.h"
#include "QMCHamiltonians/NLPPJob.h"
#include "ResourceCollection.h"
#include "QMCWaveFunctions/WaveFunctionComponent.h"
#include "QMCWaveFunctions/Jastrow/BsplineFunctor.h"
#include "QMCWaveFunctions/Jastrow/RadialJastrowBuilder.h"
#include "CPU/VectorOps.h"
#include "QMCWaveFunctions/Jastrow/TwoBodyJastrow.h"

#include <cstdio>
#include <string>


// Uncomment to print information and values from the underlying functor
//#define PRINT_SPLINE_DATA

using std::string;

namespace qmcplusplus
{
using RealType = WaveFunctionComponent::RealType;
using PsiValue = WaveFunctionComponent::PsiValue;

TEST_CASE("BSpline builder Jastrow J2", "[wavefunction]")
{
  Communicate& c(*OHMMS::Controller);

  const SimulationCell simulation_cell;
  ParticleSet ions_(simulation_cell);
  ParticleSet elec_(simulation_cell);

  ions_.setName("ion");
  ions_.create({1});
  ions_.R[0] = {2.0, 0.0, 0.0};
  elec_.setName("elec");
  elec_.create({1, 1});
  elec_.R[0]                   = {1.00, 0.0, 0.0};
  elec_.R[1]                   = {0.0, 0.0, 0.0};
  SpeciesSet& tspecies         = elec_.getSpeciesSet();
  int upIdx                    = tspecies.addSpecies("u");
  int downIdx                  = tspecies.addSpecies("d");
  int chargeIdx                = tspecies.addAttribute("charge");
  tspecies(chargeIdx, upIdx)   = -1;
  tspecies(chargeIdx, downIdx) = -1;
  elec_.resetGroups();

  const char* particles = R"(<tmp>
<jastrow name="J2" type="Two-Body" function="Bspline" print="yes" gpu="no">
   <correlation rcut="10" size="10" speciesA="u" speciesB="d">
      <coefficients id="ud" type="Array"> 0.02904699284 -0.1004179 -0.1752703883 -0.2232576505 -0.2728029201 -0.3253286875 -0.3624525145 -0.3958223107 -0.4268582166 -0.4394531176</coefficients>
    </correlation>
</jastrow>
</tmp>
)";
  Libxml2Document doc;
  REQUIRE(doc.parseFromString(particles));

  xmlNodePtr root = doc.getRoot();

  xmlNodePtr jas1 = xmlFirstElementChild(root);

  RadialJastrowBuilder jastrow(c, elec_);

  using J2Type = TwoBodyJastrow<RealType>;
  auto j2_uptr = jastrow.buildComponent(jas1);
  J2Type* j2   = dynamic_cast<J2Type*>(j2_uptr.get());
  REQUIRE(j2);

  // update all distance tables
  elec_.update();

  WaveFunctionComponent::LogGL log_gl;
  log_gl.resizeAndReset(elec_.getTotalNum());
  double logpsi_real = std::real(j2->evaluateLog(elec_, log_gl));
  CHECK(logpsi_real == Approx(0.1012632641)); // note: number not validated

  double KE = -0.5 * (Dot(log_gl.G, log_gl.G) + Sum(log_gl.L));
  CHECK(KE == Approx(-0.1616624771)); // note: number not validated

  UniqueOptObjRefs opt_obj_refs;
  j2->extractOptimizableObjectRefs(opt_obj_refs);
  REQUIRE(opt_obj_refs.size() == 1);

  OptVariables optvars;
  Vector<WaveFunctionComponent::ValueType> dlogpsi;
  Vector<WaveFunctionComponent::ValueType> dhpsioverpsi;

  for (OptimizableObject& obj : opt_obj_refs)
    obj.checkInVariablesExclusive(optvars);
  optvars.resetIndex();
  const int num_opt_vars(optvars.size());
  j2->checkOutVariables(optvars);
  dlogpsi.resize(num_opt_vars);
  dhpsioverpsi.resize(num_opt_vars);
  j2->evaluateDerivatives(elec_, log_gl, optvars, dlogpsi, dhpsioverpsi);

  app_log() << std::endl << "reporting dlogpsi and dhpsioverpsi" << std::scientific << std::endl;
  for (int iparam = 0; iparam < num_opt_vars; iparam++)
    app_log() << "param=" << iparam << " : " << dlogpsi[iparam] << "  " << dhpsioverpsi[iparam] << std::endl;
  app_log() << std::endl;

  CHECK(std::real(dlogpsi[2]) == Approx(-0.2211666667));
  CHECK(std::real(dhpsioverpsi[3]) == Approx(0.1331717179));


  // now test evaluateHessian
  WaveFunctionComponent::HessVector grad_grad_psi;
  grad_grad_psi.resize(elec_.getTotalNum());
  grad_grad_psi = 0.0;

  app_log() << "eval hess" << std::endl;
  j2->evaluateHessian(elec_, grad_grad_psi);
  std::vector<double> hess_values = {
      -0.0627236, 0, 0, 0, 0.10652, 0, 0, 0, 0.10652, -0.0627236, 0, 0, 0, 0.10652, 0, 0, 0, 0.10652,
  };

  int m = 0;
  for (int n = 0; n < elec_.getTotalNum(); n++)
    for (int i = 0; i < OHMMS_DIM; i++)
      for (int j = 0; j < OHMMS_DIM; j++, m++)
      {
        CHECK(std::real(grad_grad_psi[n](i, j)) == Approx(hess_values[m]));
      }


  struct JValues
  {
    double r;
    double u;
    double du;
    double ddu;
  };

  // Cut and paste from output of gen_bspline_jastrow.py
  const int N     = 20;
  JValues Vals[N] = {{0.00, 0.1374071801, -0.5, 0.7866949593},
                     {0.60, -0.04952403966, -0.1706645865, 0.3110897524},
                     {1.20, -0.121361995, -0.09471371432, 0.055337302},
                     {1.80, -0.1695590431, -0.06815900213, 0.0331784053},
                     {2.40, -0.2058414025, -0.05505192964, 0.01049597156},
                     {3.00, -0.2382237097, -0.05422744821, -0.002401552969},
                     {3.60, -0.2712606182, -0.05600918024, -0.003537553803},
                     {4.20, -0.3047843679, -0.05428535477, 0.0101841028},
                     {4.80, -0.3347515004, -0.04506573714, 0.01469003611},
                     {5.40, -0.3597048574, -0.03904232165, 0.005388015505},
                     {6.00, -0.3823503292, -0.03657502025, 0.003511355265},
                     {6.60, -0.4036800017, -0.03415678101, 0.007891305516},
                     {7.20, -0.4219818468, -0.02556305518, 0.02075444724},
                     {7.80, -0.4192355508, 0.06799438701, 0.3266190181},
                     {8.40, -0.3019238309, 0.32586994, 0.2880861726},
                     {9.00, -0.09726352421, 0.2851358014, -0.4238666348},
                     {9.60, -0.006239062395, 0.04679296796, -0.2339648398},
                     {10.20, 0, 0, 0},
                     {10.80, 0, 0, 0},
                     {11.40, 0, 0, 0}};


  auto* bf = dynamic_cast<BsplineFunctor<RealType>*>(j2->getPairFunctions()[0]);
  REQUIRE(bf);

  for (int i = 0; i < N; i++)
  {
    RealType dv  = 0.0;
    RealType ddv = 0.0;
    RealType val = bf->evaluate(Vals[i].r, dv, ddv);
    CHECK(Vals[i].u == Approx(val));
    CHECK(Vals[i].du == Approx(dv));
    CHECK(Vals[i].ddu == Approx(ddv));
  }

#ifdef PRINT_SPLINE_DATA
  // write out values of the Bspline functor
  //BsplineFunctor<double> *bf = j2->F[0];
  printf("NumParams = %d\n", bf->NumParams);
  printf("CuspValue = %g\n", bf->CuspValue);
  printf("DeltaR = %g\n", bf->DeltaR);
  printf("SplineCoeffs size = %d\n", bf->SplineCoefs.size());
  for (int j = 0; j < bf->SplineCoefs.size(); j++)
  {
    printf("%d %g\n", j, bf->SplineCoefs[j]);
  }
  printf("\n");

  for (int i = 0; i < 20; i++)
  {
    double r      = 0.6 * i;
    elec_.R[0][0] = r;
    elec_.update();
    WaveFunctionComponent::LogGL log_gl;
    log_gl.resizeAndReset(elec_.getTotalNum());
    double logpsi_real = std::real(j2->evaluateLog(elec_, log_gl));
    //double alt_val = bf->evaluate(r);
    double dv      = 0.0;
    double ddv     = 0.0;
    double alt_val = bf->evaluate(r, dv, ddv);
    printf("%g %g %g %g %g\n", r, logpsi_real, alt_val, dv, ddv);
  }
#endif

  using ValueType = QMCTraits::ValueType;
  using PosType   = QMCTraits::PosType;

  // set virtutal particle position
  PosType newpos(0.3, 0.2, 0.5);

  elec_.makeVirtualMoves(newpos);
  std::vector<ValueType> ratios(elec_.getTotalNum());
  j2->evaluateRatiosAlltoOne(elec_, ratios);

  CHECK(std::real(ratios[0]) == Approx(0.9522052017));
  CHECK(std::real(ratios[1]) == Approx(0.9871985577));

  elec_.makeMove(0, newpos - elec_.R[0]);
  PsiValue ratio_0 = j2->ratio(elec_, 0);
  elec_.rejectMove(0);

  CHECK(std::real(ratio_0) == Approx(0.9522052017));

  VirtualParticleSet VP(elec_);
  std::vector<PosType> newpos2(2);
  std::vector<ValueType> ratios2(2);
  newpos2[0] = newpos - elec_.R[1];
  newpos2[1] = PosType(0.2, 0.5, 0.3) - elec_.R[1];
  VP.makeMoves(elec_, 1, newpos2);
  j2->evaluateRatios(VP, ratios2);

  CHECK(std::real(ratios2[0]) == Approx(0.9871985577));
  CHECK(std::real(ratios2[1]) == Approx(0.9989268241));

  const std::vector<ValueType> weights2 = {ValueType(0.7), ValueType(-1.3)};
  Vector<ValueType> dhpsioverpsi_vp(num_opt_vars);
  dhpsioverpsi_vp = ValueType(0);
  j2->evaluateWeightedDerivRatios(VP, optvars, weights2, ratios2, dhpsioverpsi_vp);

  std::vector<std::vector<ValueType>> expected_dratio = {
      {-5.981454147688e-02, -8.702833586384e-03, 6.835070839660e-02, 1.666666666667e-04, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
      {-4.532727188475e-03, -1.940710866367e-03, 6.424046325443e-03, 4.939172939967e-05, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
  };
  for (int i = 0; i < num_opt_vars; ++i)
    CHECK(dhpsioverpsi_vp[i] == ValueApprox(weights2[0] * ValueType(0.9871985577) * expected_dratio[0][i] +
                                            weights2[1] * ValueType(0.9989268241) * expected_dratio[1][i]));

  //test acceptMove
  elec_.makeMove(1, newpos - elec_.R[1]);
  PsiValue ratio_1 = j2->ratio(elec_, 1);
  j2->acceptMove(elec_, 1);
  elec_.acceptMove(1);

  CHECK(std::real(ratio_1) == Approx(0.9871985577));
  CHECK(std::real(j2->get_log_value()) == Approx(0.0883791773));
}

TEST_CASE("BSpline Jastrow J2 mw_evaluateRatios", "[wavefunction]")
{
  Communicate& c(*OHMMS::Controller);
  using ValueType = QMCTraits::ValueType;
  using PosType   = QMCTraits::PosType;

  auto run_case = [&](DynamicCoordinateKind kind, bool use_offload) {
    const SimulationCell simulation_cell;
    ParticleSet elec0(simulation_cell, kind);
    elec0.setName("elec");
    elec0.create({2, 2});
    elec0.R[0]                    = {1.0, 0.2, -0.1};
    elec0.R[1]                    = {-0.3, 0.8, 0.4};
    elec0.R[2]                    = {0.0, 0.0, 0.0};
    elec0.R[3]                    = {0.6, -0.7, 0.9};
    SpeciesSet& tspecies          = elec0.getSpeciesSet();
    int upIdx                     = tspecies.addSpecies("u");
    int downIdx                   = tspecies.addSpecies("d");
    int chargeIdx                 = tspecies.addAttribute("charge");
    tspecies(chargeIdx, upIdx)    = -1;
    tspecies(chargeIdx, downIdx)  = -1;
    elec0.resetGroups();

    const std::string xml = std::string(R"(<tmp>
<jastrow name="J2" type="Two-Body" function="Bspline" gpu=")") +
                            (use_offload ? "yes" : "no") + R"(">
   <correlation rcut="10" size="10" speciesA="u" speciesB="d">
      <coefficients id="ud" type="Array"> 0.02904699284 -0.1004179 -0.1752703883 -0.2232576505 -0.2728029201 -0.3253286875 -0.3624525145 -0.3958223107 -0.4268582166 -0.4394531176</coefficients>
    </correlation>
</jastrow>
</tmp>)";

    Libxml2Document doc;
    REQUIRE(doc.parseFromString(xml));
    xmlNodePtr jas = xmlFirstElementChild(doc.getRoot());

    RadialJastrowBuilder jastrow(c, elec0);
    auto j2_0 = jastrow.buildComponent(jas);
    REQUIRE(j2_0);
    elec0.update();

    ParticleSet elec1(elec0);
    elec1.R[0] += PosType(0.25, -0.15, 0.3);
    elec1.R[2] += PosType(-0.1, 0.2, 0.15);
    elec1.update();
    auto j2_1 = j2_0->makeClone(elec1);

    RefVectorWithLeader<ParticleSet> p_list(elec0, {elec0, elec1});
    RefVectorWithLeader<WaveFunctionComponent> wfc_list(*j2_0, {*j2_0, *j2_1});

    ResourceCollection pset_res("test_j2_pset_res");
    ResourceCollection wfc_res("test_j2_wfc_res");
    elec0.createResource(pset_res);
    j2_0->createResource(wfc_res);
    ResourceCollectionTeamLock<ParticleSet> pset_lock(pset_res, p_list);
    ResourceCollectionTeamLock<WaveFunctionComponent> wfc_lock(wfc_res, wfc_list);

    ParticleSet::mw_update(p_list);
    j2_0->mw_recompute(wfc_list, p_list, {true, true});

    VirtualParticleSet vp0(elec0), vp1(elec1);
    RefVectorWithLeader<VirtualParticleSet> vp_list(vp0, {vp0, vp1});
    RefVectorWithLeader<const VirtualParticleSet> const_vp_list(vp0, {vp0, vp1});
    ResourceCollection vp_res("test_j2_vp_res");
    vp0.createResource(vp_res);
    ResourceCollectionTeamLock<VirtualParticleSet> vp_lock(vp_res, vp_list);

    // Ragged VP counts across walkers; both ref particles belong to the same spin group (up: 0 and 1)
    const std::vector<PosType> deltaV0{{0.1, 0.2, -0.1}, {-0.2, 0.3, 0.4}, {0.4, -0.2, 0.1}};
    const std::vector<PosType> deltaV1{{0.3, -0.1, 0.2}, {-0.15, 0.25, -0.3}};
    const NLPPJob<RealType> job0(0, 0, 0.0, PosType(0));
    const NLPPJob<RealType> job1(0, 1, 0.0, PosType(0));

    VirtualParticleSet::mw_makeMoves(vp_list, p_list, {deltaV0, deltaV1}, {job0, job1}, false);
    std::vector<std::vector<ValueType>> mw_ratios{std::vector<ValueType>(deltaV0.size()),
                                                  std::vector<ValueType>(deltaV1.size())};
    j2_0->mw_evaluateRatios(wfc_list, const_vp_list, mw_ratios);

    // Compare against single-walker host evaluateRatios
    VirtualParticleSet vp0_ref(elec0), vp1_ref(elec1);
    vp0_ref.makeMoves(elec0, job0.electron_id, deltaV0, false, job0.ion_id);
    vp1_ref.makeMoves(elec1, job1.electron_id, deltaV1, false, job1.ion_id);
    std::vector<ValueType> ref_ratios0(deltaV0.size()), ref_ratios1(deltaV1.size());
    j2_0->evaluateRatios(vp0_ref, ref_ratios0);
    j2_1->evaluateRatios(vp1_ref, ref_ratios1);

    for (size_t k = 0; k < deltaV0.size(); ++k)
      CHECK(mw_ratios[0][k] == ValueApprox(ref_ratios0[k]));
    for (size_t k = 0; k < deltaV1.size(); ++k)
      CHECK(mw_ratios[1][k] == ValueApprox(ref_ratios1[k]));
  };

  run_case(DynamicCoordinateKind::DC_POS, false);
  run_case(DynamicCoordinateKind::DC_POS_OFFLOAD, false);
  run_case(DynamicCoordinateKind::DC_POS_OFFLOAD, true);
}

#ifndef MIXED_PRECISION
TEST_CASE("BSpline Jastrow J2 fp32 stride and buffer layout", "[wavefunction]")
{
  Communicate& c(*OHMMS::Controller);
  using ValueType = QMCTraits::ValueType;
  using PosType   = QMCTraits::PosType;
  using LogValue  = WaveFunctionComponent::LogValue;

  // N = 17 has distinct SIMD-padded sizes for float (32) vs double (24) at 64-byte alignment.
  constexpr int n_up   = 9;
  constexpr int n_down = 8;
  constexpr int n_elec = n_up + n_down;

  const SimulationCell simulation_cell;
  auto make_electrons = [&](DynamicCoordinateKind kind) {
    ParticleSet elec(simulation_cell, kind);
    elec.setName("elec");
    elec.create({n_up, n_down});
    for (int i = 0; i < n_elec; ++i)
      elec.R[i] = {0.37 * (i % 5) - 0.7, 0.41 * ((i / 5) % 4) - 0.5, 0.29 * i - 2.1};
    SpeciesSet& tspecies         = elec.getSpeciesSet();
    int upIdx                    = tspecies.addSpecies("u");
    int downIdx                  = tspecies.addSpecies("d");
    int chargeIdx                = tspecies.addAttribute("charge");
    tspecies(chargeIdx, upIdx)   = -1;
    tspecies(chargeIdx, downIdx) = -1;
    elec.resetGroups();
    return elec;
  };

  auto build_j2 = [&](ParticleSet& elec, bool use_offload) {
    const std::string xml = std::string(R"(<tmp>
<jastrow name="J2" type="Two-Body" function="Bspline" precision="fp32" gpu=")") +
                            (use_offload ? "yes" : "no") + R"(">
   <correlation rcut="10" size="10" speciesA="u" speciesB="d">
      <coefficients id="ud" type="Array"> 0.02904699284 -0.1004179 -0.1752703883 -0.2232576505 -0.2728029201 -0.3253286875 -0.3624525145 -0.3958223107 -0.4268582166 -0.4394531176</coefficients>
    </correlation>
</jastrow>
</tmp>)";
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(xml));
    xmlNodePtr jas = xmlFirstElementChild(doc.getRoot());
    RadialJastrowBuilder jastrow(c, elec);
    auto j2 = jastrow.buildComponent(jas);
    REQUIRE(j2);
    REQUIRE(dynamic_cast<TwoBodyJastrow<float>*>(j2.get()) != nullptr);
    return j2;
  };

  SECTION("registerData and copyFromBuffer cursor match")
  {
    ParticleSet elec = make_electrons(DynamicCoordinateKind::DC_POS);
    auto j2          = build_j2(elec, false);
    elec.update();

    WaveFunctionComponent::LogGL log_gl_ref;
    log_gl_ref.resizeAndReset(n_elec);
    const LogValue ref_log = j2->evaluateLog(elec, log_gl_ref);

    WaveFunctionComponent::WFBufferType buf;
    buf.rewind();
    j2->registerData(elec, buf);
    const size_t registered_bytes = buf.current();
    REQUIRE(registered_bytes > 0);

    buf.allocate();
    buf.rewind();
    j2->copyFromBuffer(elec, buf);
    CHECK(buf.current() == registered_bytes);

    // Recompute into the buffer-backed SoA gradient planes and verify values match.
    WaveFunctionComponent::LogGL log_gl_buf;
    log_gl_buf.resizeAndReset(n_elec);
    const LogValue buf_log = j2->evaluateLog(elec, log_gl_buf);
    CHECK(std::real(buf_log) == Approx(std::real(ref_log)).epsilon(1e-5));
    for (int i = 0; i < n_elec; ++i)
    {
      for (int d = 0; d < OHMMS_DIM; ++d)
        CHECK(std::real(log_gl_buf.G[i][d]) == Approx(std::real(log_gl_ref.G[i][d])).epsilon(1e-5));
      CHECK(std::real(log_gl_buf.L[i]) == Approx(std::real(log_gl_ref.L[i])).epsilon(1e-5));
    }
  }

  SECTION("multi-walker offload with separate distance and state strides")
  {
    ParticleSet elec0 = make_electrons(DynamicCoordinateKind::DC_POS_OFFLOAD);
    auto j2_0         = build_j2(elec0, true);
    elec0.update();

    ParticleSet elec1(elec0);
    elec1.R[0] += PosType(0.15, -0.2, 0.1);
    elec1.R[10] += PosType(-0.1, 0.25, -0.15);
    elec1.update();
    auto j2_1 = j2_0->makeClone(elec1);

    // Single-walker reference (non-offload)
    ParticleSet ref_elec0 = make_electrons(DynamicCoordinateKind::DC_POS);
    auto ref_j2_0         = build_j2(ref_elec0, false);
    ref_elec0.update();
    ParticleSet ref_elec1(ref_elec0);
    ref_elec1.R[0] += PosType(0.15, -0.2, 0.1);
    ref_elec1.R[10] += PosType(-0.1, 0.25, -0.15);
    ref_elec1.update();
    auto ref_j2_1 = ref_j2_0->makeClone(ref_elec1);

    RefVectorWithLeader<ParticleSet> p_list(elec0, {elec0, elec1});
    RefVectorWithLeader<WaveFunctionComponent> wfc_list(*j2_0, {*j2_0, *j2_1});

    ResourceCollection pset_res("test_j2_fp32_pset_res");
    ResourceCollection wfc_res("test_j2_fp32_wfc_res");
    elec0.createResource(pset_res);
    j2_0->createResource(wfc_res);
    ResourceCollectionTeamLock<ParticleSet> pset_lock(pset_res, p_list);
    ResourceCollectionTeamLock<WaveFunctionComponent> wfc_lock(wfc_res, wfc_list);

    ParticleSet::mw_update(p_list);
    WaveFunctionComponent::LogGL log_gl0, log_gl1;
    log_gl0.resizeAndReset(n_elec);
    log_gl1.resizeAndReset(n_elec);
    RefVector<WaveFunctionComponent::LogGL> log_gl_list{log_gl0, log_gl1};
    j2_0->mw_evaluateLog(wfc_list, p_list, log_gl_list);

    WaveFunctionComponent::LogGL ref_gl0, ref_gl1;
    ref_gl0.resizeAndReset(n_elec);
    ref_gl1.resizeAndReset(n_elec);
    ref_j2_0->evaluateLog(ref_elec0, ref_gl0);
    ref_j2_1->evaluateLog(ref_elec1, ref_gl1);

    // Move particle 3 and accept walker 0, reject walker 1
    const int iat = 3;
    const std::vector<PosType> displ{{0.12, -0.08, 0.19}, {-0.14, 0.11, -0.09}};
    ParticleSet::mw_makeMove(p_list, iat, displ);
    std::vector<WaveFunctionComponent::PsiValue> mw_ratios(2);
    std::vector<QMCTraits::GradType> mw_grads(2, QMCTraits::GradType(0));
    j2_0->mw_ratioGrad(wfc_list, p_list, iat, mw_ratios, mw_grads);

    ref_elec0.makeMove(iat, displ[0]);
    QMCTraits::GradType ref_grad0(0);
    const auto ref_ratio0 = ref_j2_0->ratioGrad(ref_elec0, iat, ref_grad0);
    ref_elec1.makeMove(iat, displ[1]);
    QMCTraits::GradType ref_grad1(0);
    const auto ref_ratio1 = ref_j2_1->ratioGrad(ref_elec1, iat, ref_grad1);

    CHECK(std::real(mw_ratios[0]) == Approx(std::real(ref_ratio0)).epsilon(1e-5));
    CHECK(std::real(mw_ratios[1]) == Approx(std::real(ref_ratio1)).epsilon(1e-5));
    for (int d = 0; d < OHMMS_DIM; ++d)
    {
      CHECK(std::real(mw_grads[0][d]) == Approx(std::real(ref_grad0[d])).epsilon(1e-5));
      CHECK(std::real(mw_grads[1][d]) == Approx(std::real(ref_grad1[d])).epsilon(1e-5));
    }

    const std::vector<bool> accepted{true, false};
    j2_0->mw_accept_rejectMove(wfc_list, p_list, iat, accepted);
    ParticleSet::mw_accept_rejectMove(p_list, iat, accepted);
    ref_j2_0->acceptMove(ref_elec0, iat);
    ref_elec0.acceptMove(iat);
    ref_j2_1->restore(iat);
    ref_elec1.rejectMove(iat);

    WaveFunctionComponent::LogGL after_gl0, after_gl1;
    after_gl0.resizeAndReset(n_elec);
    after_gl1.resizeAndReset(n_elec);
    RefVector<WaveFunctionComponent::LogGL> after_gl_list{after_gl0, after_gl1};
    j2_0->mw_evaluateGL(wfc_list, p_list, after_gl_list, false);

    WaveFunctionComponent::LogGL ref_after_gl0, ref_after_gl1;
    ref_after_gl0.resizeAndReset(n_elec);
    ref_after_gl1.resizeAndReset(n_elec);
    ref_j2_0->evaluateGL(ref_elec0, ref_after_gl0, false);
    ref_j2_1->evaluateGL(ref_elec1, ref_after_gl1, false);

    for (int i = 0; i < n_elec; ++i)
    {
      for (int d = 0; d < OHMMS_DIM; ++d)
      {
        CHECK(std::real(after_gl0.G[i][d]) == Approx(std::real(ref_after_gl0.G[i][d])).epsilon(1e-4));
        CHECK(std::real(after_gl1.G[i][d]) == Approx(std::real(ref_after_gl1.G[i][d])).epsilon(1e-4));
      }
      CHECK(std::real(after_gl0.L[i]) == Approx(std::real(ref_after_gl0.L[i])).epsilon(1e-4));
      CHECK(std::real(after_gl1.L[i]) == Approx(std::real(ref_after_gl1.L[i])).epsilon(1e-4));
    }

    // Verify mw_evaluateRatios uses the distance-table stride (N_dist_padded) with N = 17.
    VirtualParticleSet vp0(elec0), vp1(elec1);
    RefVectorWithLeader<VirtualParticleSet> vp_list(vp0, {vp0, vp1});
    RefVectorWithLeader<const VirtualParticleSet> const_vp_list(vp0, {vp0, vp1});
    ResourceCollection vp_res("test_j2_fp32_vp_res");
    vp0.createResource(vp_res);
    ResourceCollectionTeamLock<VirtualParticleSet> vp_lock(vp_res, vp_list);

    const std::vector<PosType> deltaV0{{0.1, 0.2, -0.1}, {-0.2, 0.3, 0.4}};
    const std::vector<PosType> deltaV1{{0.3, -0.1, 0.2}};
    const NLPPJob<RealType> job0(0, 0, 0.0, PosType(0));
    const NLPPJob<RealType> job1(0, 1, 0.0, PosType(0));
    VirtualParticleSet::mw_makeMoves(vp_list, p_list, {deltaV0, deltaV1}, {job0, job1}, false);
    std::vector<std::vector<ValueType>> mw_vp_ratios{std::vector<ValueType>(deltaV0.size()),
                                                     std::vector<ValueType>(deltaV1.size())};
    j2_0->mw_evaluateRatios(wfc_list, const_vp_list, mw_vp_ratios);

    VirtualParticleSet ref_vp0(ref_elec0), ref_vp1(ref_elec1);
    ref_vp0.makeMoves(ref_elec0, job0.electron_id, deltaV0, false, job0.ion_id);
    ref_vp1.makeMoves(ref_elec1, job1.electron_id, deltaV1, false, job1.ion_id);
    std::vector<ValueType> ref_vp_ratios0(deltaV0.size()), ref_vp_ratios1(deltaV1.size());
    ref_j2_0->evaluateRatios(ref_vp0, ref_vp_ratios0);
    ref_j2_1->evaluateRatios(ref_vp1, ref_vp_ratios1);

    for (size_t k = 0; k < deltaV0.size(); ++k)
      CHECK(std::real(mw_vp_ratios[0][k]) == Approx(std::real(ref_vp_ratios0[k])).epsilon(1e-5));
    for (size_t k = 0; k < deltaV1.size(); ++k)
      CHECK(std::real(mw_vp_ratios[1][k]) == Approx(std::real(ref_vp_ratios1[k])).epsilon(1e-5));
  }
}
#endif
} // namespace qmcplusplus

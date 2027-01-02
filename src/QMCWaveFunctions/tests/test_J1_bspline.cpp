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
#include <catch2/matchers/catch_matchers_exception.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "Utilities/for_testing/Catch2Approx.h"
#include "Message/UniformCommunicateError.h"

#include "OhmmsData/Libxml2Doc.h"
#include "Particle/ParticleSet.h"
#include "QMCWaveFunctions/WaveFunctionComponent.h"
#include "QMCWaveFunctions/Jastrow/BsplineFunctor.h"
#include "QMCWaveFunctions/Jastrow/RadialJastrowBuilder.h"
#include "CPU/VectorOps.h"
#include "QMCWaveFunctions/Jastrow/J1OrbitalSoA.h"
#include <ResourceCollection.h>
#include "QMCHamiltonians/NLPPJob.h"

#include <cstdio>
#include <string>


// Uncomment to print information and values from the underlying functor
//#define PRINT_SPLINE_DATA

using std::string;

namespace qmcplusplus
{
using RealType = WaveFunctionComponent::RealType;
using PsiValue = WaveFunctionComponent::PsiValue;

TEST_CASE("BSpline functor zero", "[wavefunction]")
{
  // What is being tested here is different depending on QMC_MIXED_PRECISION
  // double with either match the real_type of the RadialFunctor or not
  BsplineFunctor<double> bf("test_functor");

  double r = 1.2;
  double u = bf.evaluate(r);
  REQUIRE(u == 0.0);
}

TEST_CASE("BSpline functor one", "[wavefunction]")
{
  BsplineFunctor<double> bf("test_functor");

  bf.resize(1);

  double r = 1.2;
  double u = bf.evaluate(r);
  REQUIRE(u == 0.0);
}

void test_J1_spline(const DynamicCoordinateKind kind_selected)
{
  Communicate& c(*OHMMS::Controller);

  const SimulationCell simulation_cell;
  ParticleSet ions_(simulation_cell, kind_selected);
  ParticleSet elec_(simulation_cell);

  ions_.setName("ion");
  ions_.create({1});
  ions_.R[0]                 = {2.0, 0.0, 0.0};
  SpeciesSet& ispecies       = ions_.getSpeciesSet();
  int CIdx                   = ispecies.addSpecies("C");
  int ichargeIdx             = ispecies.addAttribute("charge");
  ispecies(ichargeIdx, CIdx) = 4;
  ions_.resetGroups();
  ions_.update();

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

  const char* j1_xml_char = R"XML(<tmp>
   <jastrow type="One-Body" name="J1" function="bspline" source="ion" print="yes" gpu="no">
       <correlation elementType="C" rcut="10" size="8" cusp="0.0">
               <coefficients id="eC" type="Array">
-0.2032153051 -0.1625595974 -0.143124599 -0.1216434956 -0.09919771951 -0.07111729038 -0.04445345869 -0.02135082917
               </coefficients>
            </correlation>
         </jastrow>
</tmp>)XML";

  const char* j1_omptarget_xml_char = R"XML(<tmp>
   <jastrow type="One-Body" name="J1" function="bspline" source="ion" print="yes" gpu="omptarget" precision="fp64">
       <correlation elementType="C" rcut="10" size="8" cusp="0.0">
               <coefficients id="eC" type="Array">
-0.2032153051 -0.1625595974 -0.143124599 -0.1216434956 -0.09919771951 -0.07111729038 -0.04445345869 -0.02135082917
               </coefficients>
            </correlation>
         </jastrow>
</tmp>)XML";

  Libxml2Document doc;
  REQUIRE(doc.parseFromString(kind_selected == DynamicCoordinateKind::DC_POS_OFFLOAD ? j1_omptarget_xml_char
                                                                                     : j1_xml_char));

  xmlNodePtr root = doc.getRoot();

  xmlNodePtr jas1 = xmlFirstElementChild(root);

  RadialJastrowBuilder jastrow(c, elec_, ions_);

  using J1Type = J1OrbitalSoA<RealType>;
  auto j1_uptr = jastrow.buildComponent(jas1);
  J1Type* j1   = dynamic_cast<J1Type*>(j1_uptr.get());
  REQUIRE(j1);

  // update all distance tables
  elec_.update();

  WaveFunctionComponent::LogGL log_gl;
  log_gl.resizeAndReset(elec_.getTotalNum());
  double logpsi_real = std::real(j1->evaluateLog(elec_, log_gl));
  CHECK(logpsi_real == Approx(0.3160552244)); // note: number not validated

  //Ionic Derivative Test.
  QMCTraits::GradType gsource(0.0);
  TinyVector<ParticleSet::ParticleGradient, OHMMS_DIM> grad_grad_source;
  TinyVector<ParticleSet::ParticleLaplacian, OHMMS_DIM> lapl_grad_source;
  int nelecs = elec_.getTotalNum();

  for (int dim = 0; dim < OHMMS_DIM; dim++)
  {
    grad_grad_source[dim].resize(nelecs);
    lapl_grad_source[dim].resize(nelecs);
  }

  /////////////////////////////////////////
  //Testing the ion gradient w.r.t. ion # 0
  /////////////////////////////////////////
  //NOTE:  All test values in this section are validated against finite differences
  //       for this configuration.

  //First we test evalGradSource(P,ions,ionid);

  gsource = j1->evalGradSource(elec_, ions_, 0);

  //Gradient comparison
  CHECK(std::real(gsource[0]) == Approx(-0.04695203659));
  CHECK(std::real(gsource[1]) == Approx(0.00000000000));
  CHECK(std::real(gsource[2]) == Approx(0.00000000000));

  //Now we test evalGradSource that returns higher order derivatives.
  gsource = j1->evalGradSource(elec_, ions_, 0, grad_grad_source, lapl_grad_source);

  //Gradient comparison
  CHECK(std::real(gsource[0]) == Approx(-0.04695203659));
  CHECK(std::real(gsource[1]) == Approx(0.00000000000));
  CHECK(std::real(gsource[2]) == Approx(0.00000000000));

  //Ion gradient of electron gradient comparison.
  CHECK(std::real(grad_grad_source[0][0][0]) == Approx(-0.008883672));
  CHECK(std::real(grad_grad_source[0][1][0]) == Approx(-0.002111879));
  CHECK(std::real(grad_grad_source[1][0][1]) == Approx(0.028489287));
  CHECK(std::real(grad_grad_source[1][1][1]) == Approx(0.009231375));
  CHECK(std::real(grad_grad_source[2][0][2]) == Approx(0.028489287));
  CHECK(std::real(grad_grad_source[2][1][2]) == Approx(0.009231375));

  //Ion gradient of electron laplacians.
  CHECK(std::real(lapl_grad_source[0][0]) == Approx(0.1494918378));
  CHECK(std::real(lapl_grad_source[0][1]) == Approx(-0.0056182539));
  CHECK(std::real(lapl_grad_source[1][0]) == Approx(0.0000000000));
  CHECK(std::real(lapl_grad_source[1][1]) == Approx(0.0000000000));
  CHECK(std::real(lapl_grad_source[2][0]) == Approx(0.0000000000));
  CHECK(std::real(lapl_grad_source[2][1]) == Approx(0.0000000000));


  // now test evaluateHessian
  WaveFunctionComponent::HessVector grad_grad_psi;
  grad_grad_psi.resize(elec_.getTotalNum());
  grad_grad_psi = 0.0;

  j1->evaluateHessian(elec_, grad_grad_psi);

  std::vector<double> hess_values = {
      0.00888367, 0, 0, 0, -0.0284893, 0, 0, 0, -0.0284893, 0.00211188, 0, 0, 0, -0.00923137, 0, 0, 0, -0.00923137,
  };

  int m = 0;
  for (int n = 0; n < elec_.getTotalNum(); n++)
    for (int i = 0; i < OHMMS_DIM; i++)
      for (int j = 0; j < OHMMS_DIM; j++, m++)
      {
        CHECK(std::real(grad_grad_psi[n](i, j)) == Approx(hess_values[m]));
      }

  log_gl.reset();
  j1->evaluateLog(elec_, log_gl); // evaluateHessian has side effects


  struct JValues
  {
    double r;
    double u;
    double du;
    double ddu;
  };

  // Cut and paste from output of gen_bspline_jastrow.py
  const int N     = 20;
  JValues Vals[N] = {{0.00, -0.1896634025, 0, 0.06586224647},
                     {0.60, -0.1804990512, 0.02606308248, 0.02101469513},
                     {1.20, -0.1637586749, 0.0255799351, -0.01568108497},
                     {1.80, -0.1506226948, 0.01922435549, -0.005504180392},
                     {2.40, -0.1394848415, 0.01869442683, 0.001517191423},
                     {3.00, -0.128023472, 0.01946283614, 0.00104417293},
                     {3.60, -0.1161729491, 0.02009651096, 0.001689229059},
                     {4.20, -0.1036884223, 0.02172284322, 0.003731878464},
                     {4.80, -0.08992443283, 0.0240346508, 0.002736384838},
                     {5.40, -0.07519614609, 0.02475121662, -0.000347832122},
                     {6.00, -0.06054074137, 0.02397053075, -0.001842295859},
                     {6.60, -0.04654631918, 0.0225837382, -0.002780345968},
                     {7.20, -0.03347994129, 0.02104406699, -0.00218107833},
                     {7.80, -0.0211986378, 0.01996899618, -0.00173646255},
                     {8.40, -0.01004416026, 0.01635533409, -0.01030907776},
                     {9.00, -0.002594125744, 0.007782377232, -0.01556475446},
                     {9.60, -0.0001660240476, 0.001245180357, -0.006225901786},
                     {10.20, 0, 0, 0},
                     {10.80, 0, 0, 0},
                     {11.40, 0, 0, 0}};

  auto* bf = dynamic_cast<BsplineFunctor<RealType>*>(j1->getFunctors()[0]);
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
  //BsplineFunctor<double> *bf = j1->J1Functors[0];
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
    double logpsi_real = std::real(j1->evaluateLog(elec_, log_gl));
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
  j1->evaluateRatiosAlltoOne(elec_, ratios);

  CHECK(std::real(ratios[0]) == Approx(0.9819208747));
  CHECK(std::real(ratios[1]) == Approx(1.0040884258));

  elec_.makeMove(0, newpos - elec_.R[0]);
  PsiValue ratio_0 = j1->ratio(elec_, 0);
  elec_.rejectMove(0);

  CHECK(std::real(ratio_0) == Approx(0.9819208747));

  // test acceptMove results
  elec_.makeMove(1, newpos - elec_.R[1]);
  PsiValue ratio_1 = j1->ratio(elec_, 1);
  j1->acceptMove(elec_, 1);
  elec_.acceptMove(1);

  CHECK(std::real(ratio_1) == Approx(1.0040884258));
  CHECK(std::real(j1->get_log_value()) == Approx(0.32013531536));

  // test to make sure that setting cusp for J1 works properly
  const char* j1_xml_char_2 = R"XML(<tmp>
<jastrow type="One-Body" name="J1" function="bspline" source="ion" print="yes" gpu="no">
    <correlation elementType="C" rcut="10" size="8" cusp="2.0">
        <coefficients id="eC" type="Array">
 -0.2032153051 -0.1625595974 -0.143124599 -0.1216434956 -0.09919771951 -0.07111729038 -0.04445345869 -0.02135082917
        </coefficients>
    </correlation>
</jastrow>
</tmp>)XML";

  const char* j1_omptarget_xml_char_2 = R"XML(<tmp>
<jastrow type="One-Body" name="J1" function="bspline" source="ion" print="yes" gpu="omptarget" precision="fp64">
    <correlation elementType="C" rcut="10" size="8" cusp="2.0">
        <coefficients id="eC" type="Array">
 -0.2032153051 -0.1625595974 -0.143124599 -0.1216434956 -0.09919771951 -0.07111729038 -0.04445345869 -0.02135082917
        </coefficients>
    </correlation>
</jastrow>
</tmp>)XML";

  Libxml2Document doc2;
  REQUIRE(doc2.parseFromString(kind_selected == DynamicCoordinateKind::DC_POS_OFFLOAD ? j1_omptarget_xml_char_2
                                                                                      : j1_xml_char_2));

  xmlNodePtr root2 = doc2.getRoot();

  xmlNodePtr jas2 = xmlFirstElementChild(root2);

  RadialJastrowBuilder jastrow2(c, elec_, ions_);

  auto j12_uptr = jastrow2.buildComponent(jas2);
  J1Type* j12   = dynamic_cast<J1Type*>(j12_uptr.get());
  REQUIRE(j12);

  // Cut and paste from output of gen_bspline_jastrow.py
  // note only the first two rows should change from above
  const int N2      = 20;
  JValues Vals2[N2] = {{0.00, -0.9304041433, 2, -3.534137754},
                       {0.60, -0.252599792, 0.4492630825, -1.634985305},
                       {1.20, -0.1637586749, 0.0255799351, -0.01568108497},
                       {1.80, -0.1506226948, 0.01922435549, -0.005504180392},
                       {2.40, -0.1394848415, 0.01869442683, 0.001517191423},
                       {3.00, -0.128023472, 0.01946283614, 0.00104417293},
                       {3.60, -0.1161729491, 0.02009651096, 0.001689229059},
                       {4.20, -0.1036884223, 0.02172284322, 0.003731878464},
                       {4.80, -0.08992443283, 0.0240346508, 0.002736384838},
                       {5.40, -0.07519614609, 0.02475121662, -0.000347832122},
                       {6.00, -0.06054074137, 0.02397053075, -0.001842295859},
                       {6.60, -0.04654631918, 0.0225837382, -0.002780345968},
                       {7.20, -0.03347994129, 0.02104406699, -0.00218107833},
                       {7.80, -0.0211986378, 0.01996899618, -0.00173646255},
                       {8.40, -0.01004416026, 0.01635533409, -0.01030907776},
                       {9.00, -0.002594125744, 0.007782377232, -0.01556475446},
                       {9.60, -0.0001660240476, 0.001245180357, -0.006225901786},
                       {10.20, 0, 0, 0},
                       {10.80, 0, 0, 0},
                       {11.40, 0, 0, 0}};

  auto* bf2 = dynamic_cast<BsplineFunctor<RealType>*>(j12->getFunctors()[0]);
  REQUIRE(bf2);

  for (int i = 0; i < N2; i++)
  {
    RealType dv  = 0.0;
    RealType ddv = 0.0;
    RealType val = bf2->evaluate(Vals2[i].r, dv, ddv);
    CHECK(Vals2[i].du == Approx(dv));
    CHECK(Vals2[i].u == Approx(val));
    CHECK(Vals2[i].ddu == Approx(ddv));
  }

  UniqueOptObjRefs opt_obj_refs;
  j12->extractOptimizableObjectRefs(opt_obj_refs);
  REQUIRE(opt_obj_refs.size() == 1);

  // testing batched interfaces
  ResourceCollection pset_res("test_pset_res");
  ResourceCollection wfc_res("test_wfc_res");

  elec_.createResource(pset_res);
  j12->createResource(wfc_res);

  // make a clones
  ParticleSet elec_clone(elec_);
  auto j12_clone = j12->makeClone(elec_clone);

  // testing batched interfaces
  RefVectorWithLeader<ParticleSet> p_ref_list(elec_, {elec_, elec_clone});
  RefVectorWithLeader<WaveFunctionComponent> j1_ref_list(*j12, {*j12, *j12_clone});

  ResourceCollectionTeamLock<ParticleSet> mw_pset_lock(pset_res, p_ref_list);
  ResourceCollectionTeamLock<WaveFunctionComponent> mw_wfc_lock(wfc_res, j1_ref_list);

  std::vector<bool> isAccepted(2, true);
  ParticleSet::mw_update(p_ref_list);
  j12->mw_recompute(j1_ref_list, p_ref_list, isAccepted);

  // test NLPP related APIs
  const int nknot = 3;
  VirtualParticleSet vp(elec_), vp_clone(elec_clone);
  RefVectorWithLeader<VirtualParticleSet> vp_list(vp, {vp, vp_clone});
  ResourceCollection vp_res("test_vp_res");
  vp.createResource(vp_res);
  ResourceCollectionTeamLock<VirtualParticleSet> mw_vp_lock(vp_res, vp_list);

  const int ei_table_index = elec_.addTable(ions_);
  const auto& ei_table1    = elec_.getDistTableAB(ei_table_index);
  // make virtual move of elec 0, reference ion 1
  NLPPJob<RealType> job1(1, 0, ei_table1.getDistances()[0][1], -ei_table1.getDisplacements()[0][1]);
  const auto& ei_table2 = elec_clone.getDistTableAB(ei_table_index);
  // make virtual move of elec 1, reference ion 3
  NLPPJob<RealType> job2(3, 1, ei_table2.getDistances()[1][3], -ei_table2.getDisplacements()[1][3]);

  std::vector<PosType> deltaV1{{0.1, 0.2, 0.3}, {0.1, 0.3, 0.2}, {0.2, 0.1, 0.3}};
  std::vector<PosType> deltaV2{{0.02, 0.01, 0.03}, {0.02, 0.03, 0.01}, {0.03, 0.01, 0.02}};

  VirtualParticleSet::mw_makeMoves(vp_list, p_ref_list, {deltaV1, deltaV2}, {job1, job2}, false);

  std::vector<std::vector<ValueType>> nlpp_ratios(2);
  nlpp_ratios[0].resize(nknot);
  nlpp_ratios[1].resize(nknot);
  j12->mw_evaluateRatios(j1_ref_list, RefVectorWithLeader<const VirtualParticleSet>(vp, {vp, vp_clone}), nlpp_ratios);

  CHECK(ValueApprox(nlpp_ratios[0][0]) == ValueType(1.0016646504));
  CHECK(ValueApprox(nlpp_ratios[0][1]) == ValueType(1.0016646504));
  CHECK(ValueApprox(nlpp_ratios[0][2]) == ValueType(1.011890802));
  CHECK(ValueApprox(nlpp_ratios[1][0]) == ValueType(1.0001773019));
  CHECK(ValueApprox(nlpp_ratios[1][1]) == ValueType(1.000242931));
  CHECK(ValueApprox(nlpp_ratios[1][2]) == ValueType(1.0004189199));
}

TEST_CASE("BSpline builder Jastrow J1", "[wavefunction]")
{
  test_J1_spline(DynamicCoordinateKind::DC_POS);
  test_J1_spline(DynamicCoordinateKind::DC_POS_OFFLOAD);
}

TEST_CASE("RadialJastrowBuilder throws", "[wavefunction]")
{
  Communicate& c(*OHMMS::Controller);

  const SimulationCell simulation_cell;
  ParticleSet ions_(simulation_cell, DynamicCoordinateKind::DC_POS);
  ParticleSet elec_(simulation_cell, DynamicCoordinateKind::DC_POS);

  ions_.setName("ion");
  ions_.create({1});
  ions_.R[0]                 = {2.0, 0.0, 0.0};
  SpeciesSet& ispecies       = ions_.getSpeciesSet();
  int CIdx                   = ispecies.addSpecies("C");
  int ichargeIdx             = ispecies.addAttribute("charge");
  ispecies(ichargeIdx, CIdx) = 4;
  ions_.resetGroups();
  ions_.update();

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

  SECTION("J1 offload requires gpu particleset")
  {
    const char* j1_xml = R"(
      <jastrow type="One-Body" name="J1" function="bspline" source="ion" gpu="omptarget">
        <correlation elementType="C" rcut="10" size="8" cusp="0.0">
          <coefficients id="eC" type="Array">
            -0.2 -0.16 -0.14 -0.12 -0.09 -0.07 -0.04 -0.02
          </coefficients>
        </correlation>
      </jastrow>
    )";
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(j1_xml));
    RadialJastrowBuilder jastrow(c, elec_, ions_);
    CHECK_THROWS_MATCHES(jastrow.buildComponent(doc.getRoot()), UniformCommunicateError,
                         Catch::Matchers::Message("Offload enabled Jastrow needs the gpu=\"yes\" attribute in the \"ion\" particleset\n"));
  }

  SECTION("J2 offload requires gpu particleset")
  {
    const char* j2_xml = R"(
      <jastrow type="Two-Body" name="J2" function="bspline" gpu="omptarget">
        <correlation speciesA="u" speciesB="u" size="8">
          <coefficients id="uu" type="Array">
            0.5 0.4 0.3 0.2 0.1 0.05 0.02 0.01
          </coefficients>
        </correlation>
      </jastrow>
    )";
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(j2_xml));
    RadialJastrowBuilder jastrow(c, elec_);
    CHECK_THROWS_MATCHES(jastrow.buildComponent(doc.getRoot()), UniformCommunicateError,
                         Catch::Matchers::Message("Offload enabled Jastrow needs the gpu=\"yes\" attribute in the \"elec\" particleset\n"));
  }
}

#ifndef MIXED_PRECISION
TEST_CASE("BSpline builder Jastrow J1 fp32", "[wavefunction]")
{
  Communicate& c(*OHMMS::Controller);
  using ValueType = QMCTraits::ValueType;
  using PosType   = QMCTraits::PosType;

  auto run_case = [&](DynamicCoordinateKind kind, bool use_offload) {
    const SimulationCell simulation_cell;
    ParticleSet ions(simulation_cell, kind);
    ParticleSet elec(simulation_cell, kind);

    ions.setName("ion");
    ions.create({4});
    ions.R[0]                  = {2.0, 0.0, 0.0};
    ions.R[1]                  = {0.0, 2.0, 0.0};
    ions.R[2]                  = {0.0, 0.0, 2.0};
    ions.R[3]                  = {2.0, 2.0, 2.0};
    SpeciesSet& ispecies       = ions.getSpeciesSet();
    int CIdx                   = ispecies.addSpecies("C");
    int ichargeIdx             = ispecies.addAttribute("charge");
    ispecies(ichargeIdx, CIdx) = 4;
    ions.resetGroups();
    ions.update();

    elec.setName("elec");
    elec.create({2, 2});
    elec.R[0]                    = {1.0, 0.2, -0.1};
    elec.R[1]                    = {-0.3, 0.8, 0.4};
    elec.R[2]                    = {0.1, 0.5, 0.2};
    elec.R[3]                    = {0.6, -0.7, 0.9};
    SpeciesSet& tspecies         = elec.getSpeciesSet();
    int upIdx                    = tspecies.addSpecies("u");
    int downIdx                  = tspecies.addSpecies("d");
    int chargeIdx                = tspecies.addAttribute("charge");
    tspecies(chargeIdx, upIdx)   = -1;
    tspecies(chargeIdx, downIdx) = -1;
    elec.resetGroups();

    auto make_xml = [&](const std::string& precision) {
      return std::string(R"(<tmp>
<jastrow type="One-Body" name="J1" function="bspline" source="ion" gpu=")") +
             (use_offload ? "omptarget" : "no") + R"(" precision=")" + precision + R"(">
    <correlation elementType="C" rcut="10" size="8" cusp="0.0">
        <coefficients id="eC" type="Array">
 -0.2032153051 -0.1625595974 -0.143124599 -0.1216434956 -0.09919771951 -0.07111729038 -0.04445345869 -0.02135082917
        </coefficients>
    </correlation>
</jastrow>
</tmp>)";
    };

    Libxml2Document doc_fp32, doc_fp64;
    REQUIRE(doc_fp32.parseFromString(make_xml("fp32")));
    REQUIRE(doc_fp64.parseFromString(make_xml("fp64")));

    RadialJastrowBuilder jastrow(c, elec, ions);
    auto j1_fp32_uptr = jastrow.buildComponent(xmlFirstElementChild(doc_fp32.getRoot()));
    auto j1_fp64_uptr = jastrow.buildComponent(xmlFirstElementChild(doc_fp64.getRoot()));
    REQUIRE(j1_fp32_uptr);
    REQUIRE(j1_fp64_uptr);
    REQUIRE(dynamic_cast<J1OrbitalSoA<float>*>(j1_fp32_uptr.get()) != nullptr);
    REQUIRE(dynamic_cast<J1OrbitalSoA<double>*>(j1_fp64_uptr.get()) != nullptr);

    elec.update();

    WaveFunctionComponent::LogGL log_gl_fp32, log_gl_fp64;
    log_gl_fp32.resizeAndReset(elec.getTotalNum());
    log_gl_fp64.resizeAndReset(elec.getTotalNum());
    const auto log_fp32 = j1_fp32_uptr->evaluateLog(elec, log_gl_fp32);
    const auto log_fp64 = j1_fp64_uptr->evaluateLog(elec, log_gl_fp64);
    CHECK(std::real(log_fp32) == Approx(std::real(log_fp64)).epsilon(1e-5));
    for (int i = 0; i < elec.getTotalNum(); ++i)
    {
      for (int d = 0; d < OHMMS_DIM; ++d)
        CHECK(std::real(log_gl_fp32.G[i][d]) == Approx(std::real(log_gl_fp64.G[i][d])).epsilon(1e-5));
      CHECK(std::real(log_gl_fp32.L[i]) == Approx(std::real(log_gl_fp64.L[i])).epsilon(1e-5));
    }

    // Check ratioGrad and acceptMove against FP64
    const PosType disp(0.15, -0.2, 0.25);
    elec.makeMove(0, disp);
    QMCTraits::GradType grad_fp32(0), grad_fp64(0);
    const PsiValue ratio_fp32 = j1_fp32_uptr->ratioGrad(elec, 0, grad_fp32);
    const PsiValue ratio_fp64 = j1_fp64_uptr->ratioGrad(elec, 0, grad_fp64);
    CHECK(std::real(ratio_fp32) == Approx(std::real(ratio_fp64)).epsilon(1e-5));
    for (int d = 0; d < OHMMS_DIM; ++d)
      CHECK(std::real(grad_fp32[d]) == Approx(std::real(grad_fp64[d])).epsilon(1e-5));
    j1_fp32_uptr->acceptMove(elec, 0);
    j1_fp64_uptr->acceptMove(elec, 0);
    elec.acceptMove(0);

    // Check multi-walker VP mw_evaluateRatios
    ParticleSet elec_clone(elec);
    elec_clone.R[1] += PosType(0.2, -0.1, 0.15);
    elec_clone.update();
    auto j1_fp32_clone = j1_fp32_uptr->makeClone(elec_clone);
    auto j1_fp64_clone = j1_fp64_uptr->makeClone(elec_clone);

    RefVectorWithLeader<ParticleSet> p_list(elec, {elec, elec_clone});
    RefVectorWithLeader<WaveFunctionComponent> wfc_fp32_list(*j1_fp32_uptr, {*j1_fp32_uptr, *j1_fp32_clone});
    RefVectorWithLeader<WaveFunctionComponent> wfc_fp64_list(*j1_fp64_uptr, {*j1_fp64_uptr, *j1_fp64_clone});

    ResourceCollection pset_res("test_j1_fp32_pset_res");
    ResourceCollection fp32_res("test_j1_fp32_res");
    ResourceCollection fp64_res("test_j1_fp64_res");
    elec.createResource(pset_res);
    j1_fp32_uptr->createResource(fp32_res);
    j1_fp64_uptr->createResource(fp64_res);
    ResourceCollectionTeamLock<ParticleSet> pset_lock(pset_res, p_list);
    ResourceCollectionTeamLock<WaveFunctionComponent> fp32_lock(fp32_res, wfc_fp32_list);
    ResourceCollectionTeamLock<WaveFunctionComponent> fp64_lock(fp64_res, wfc_fp64_list);

    ParticleSet::mw_update(p_list);
    j1_fp32_uptr->mw_recompute(wfc_fp32_list, p_list, {true, true});
    j1_fp64_uptr->mw_recompute(wfc_fp64_list, p_list, {true, true});

    VirtualParticleSet vp0(elec), vp1(elec_clone);
    RefVectorWithLeader<VirtualParticleSet> vp_list(vp0, {vp0, vp1});
    RefVectorWithLeader<const VirtualParticleSet> const_vp_list(vp0, {vp0, vp1});
    ResourceCollection vp_res("test_j1_fp32_vp_res");
    vp0.createResource(vp_res);
    ResourceCollectionTeamLock<VirtualParticleSet> vp_lock(vp_res, vp_list);

    const std::vector<PosType> deltaV0{{0.1, 0.2, -0.1}, {-0.2, 0.3, 0.4}};
    const std::vector<PosType> deltaV1{{0.3, -0.1, 0.2}};
    const NLPPJob<RealType> job0(1, 0, 0.0, PosType(0));
    const NLPPJob<RealType> job1(3, 1, 0.0, PosType(0));
    VirtualParticleSet::mw_makeMoves(vp_list, p_list, {deltaV0, deltaV1}, {job0, job1}, false);

    std::vector<std::vector<ValueType>> ratios_fp32{std::vector<ValueType>(deltaV0.size()),
                                                    std::vector<ValueType>(deltaV1.size())};
    std::vector<std::vector<ValueType>> ratios_fp64{std::vector<ValueType>(deltaV0.size()),
                                                    std::vector<ValueType>(deltaV1.size())};
    j1_fp32_uptr->mw_evaluateRatios(wfc_fp32_list, const_vp_list, ratios_fp32);
    j1_fp64_uptr->mw_evaluateRatios(wfc_fp64_list, const_vp_list, ratios_fp64);

    for (size_t k = 0; k < deltaV0.size(); ++k)
      CHECK(std::real(ratios_fp32[0][k]) == Approx(std::real(ratios_fp64[0][k])).epsilon(1e-5));
    for (size_t k = 0; k < deltaV1.size(); ++k)
      CHECK(std::real(ratios_fp32[1][k]) == Approx(std::real(ratios_fp64[1][k])).epsilon(1e-5));
  };

  run_case(DynamicCoordinateKind::DC_POS, false);
  run_case(DynamicCoordinateKind::DC_POS_OFFLOAD, true);
}
#endif
} // namespace qmcplusplus

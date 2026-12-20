//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_test_macros.hpp>
#include "Utilities/for_testing/Catch2Approx.h"

#include "OhmmsData/Libxml2Doc.h"
#include "OhmmsPETE/OhmmsMatrix.h"
#include "Particle/ParticleSet.h"
#include "QMCWaveFunctions/WaveFunctionComponent.h"
#include "QMCWaveFunctions/Jastrow/PolynomialFunctor3D.h"
#include "QMCWaveFunctions/Jastrow/JeeIOrbitalSoA.h"
#include "QMCWaveFunctions/Jastrow/eeI_JastrowBuilder.h"
#include "CPU/VectorOps.h"
#include <ResourceCollection.h>
#include "QMCHamiltonians/NLPPJob.h"

#include <stdio.h>
#include <string>

using std::string;

namespace qmcplusplus
{
using RealType = WaveFunctionComponent::RealType;
using LogValue = WaveFunctionComponent::LogValue;
using PsiValue = WaveFunctionComponent::PsiValue;

TEST_CASE("PolynomialFunctor3D functor zero", "[wavefunction]")
{
  PolynomialFunctor3D functor("test_functor");

  double r = 1.2;
  double u = functor.evaluate(r, r, r);
  REQUIRE(u == 0.0);
}

void create_J3_ion_reference_values(TinyVector<ParticleSet::ParticleGradient, 3>& igr_egrad,
                                    TinyVector<ParticleSet::ParticleLaplacian, 3>& igr_lapl,
                                    int ionid)
{
  const int Nelec = 4; //This was the size of the electron set generated.

  //Incidentally, two ions were used for reference values.
  for (int i = 0; i < 3; i++)
  {
    igr_egrad[i].resize(4);
    igr_lapl[i].resize(4);
    igr_egrad[i] = 0;
    igr_lapl[i]  = 0;
  }

  if (ionid == 0)
  {
    ////////////////////////////////
    // Test Derivatives w.r.t Ion 0
    ////////////////////////////////
    // d/dR_0
    ////////////////////////////////
    igr_egrad[0][0][0] = 1.385610e-01;
    igr_egrad[0][0][1] = 0.000000e+00;
    igr_egrad[0][0][2] = -7.296107e-02;
    igr_egrad[0][1][0] = -9.073855e-02;
    igr_egrad[0][1][1] = 0.000000e+00;
    igr_egrad[0][1][2] = -3.106353e-02;
    igr_egrad[0][2][0] = 1.297277e-02;
    igr_egrad[0][2][1] = 0.000000e+00;
    igr_egrad[0][2][2] = 4.133443e-03;
    igr_egrad[0][3][0] = 1.416451e-02;
    igr_egrad[0][3][1] = 0.000000e+00;
    igr_egrad[0][3][2] = -4.392479e-02;
    igr_lapl[0][0]     = 9.355446e-01;
    igr_lapl[0][1]     = 2.150360e-01;
    igr_lapl[0][2]     = -5.127206e-02;
    igr_lapl[0][3]     = -7.065001e-02;

    // d/dR_1
    ////////////////////////////////
    igr_egrad[1][0][0] = 0.000000e+00;
    igr_egrad[1][0][1] = 8.411349e-02;
    igr_egrad[1][0][2] = 0.000000e+00;
    igr_egrad[1][1][0] = 0.000000e+00;
    igr_egrad[1][1][1] = -3.824645e-02;
    igr_egrad[1][1][2] = 0.000000e+00;
    igr_egrad[1][2][0] = 0.000000e+00;
    igr_egrad[1][2][1] = -8.098260e-02;
    igr_egrad[1][2][2] = 0.000000e+00;
    igr_egrad[1][3][0] = 0.000000e+00;
    igr_egrad[1][3][1] = -9.110417e-02;
    igr_egrad[1][3][2] = 0.000000e+00;
    igr_lapl[1][0]     = 0.000000e+00;
    igr_lapl[1][1]     = 0.000000e+00;
    igr_lapl[1][2]     = 0.000000e+00;
    igr_lapl[1][3]     = 0.000000e+00;

    // d/dR_2
    ////////////////////////////////
    igr_egrad[2][0][0] = -4.715708e-02;
    igr_egrad[2][0][1] = 0.000000e+00;
    igr_egrad[2][0][2] = 9.679753e-02;
    igr_egrad[2][1][0] = -2.559180e-02;
    igr_egrad[2][1][1] = 0.000000e+00;
    igr_egrad[2][1][2] = -3.513951e-02;
    igr_egrad[2][2][0] = -1.603880e-02;
    igr_egrad[2][2][1] = 0.000000e+00;
    igr_egrad[2][2][2] = -8.253370e-02;
    igr_egrad[2][3][0] = -5.502826e-02;
    igr_egrad[2][3][1] = 0.000000e+00;
    igr_egrad[2][3][2] = -4.319823e-02;
    igr_lapl[2][0]     = 1.613281e-01;
    igr_lapl[2][1]     = 5.972737e-02;
    igr_lapl[2][2]     = 2.801520e-03;
    igr_lapl[2][3]     = 1.414764e-01;
  }
  else if (ionid == 1)
  {
    ////////////////////////////////
    // Test Derivatives w.r.t Ion 1
    ////////////////////////////////
    // d/dR_0
    ////////////////////////////////
    igr_egrad[0][0][0] = 5.790416e-02;
    igr_egrad[0][0][1] = 0.000000e+00;
    igr_egrad[0][0][2] = 1.675537e-03;
    igr_egrad[0][1][0] = -1.028276e-02;
    igr_egrad[0][1][1] = 0.000000e+00;
    igr_egrad[0][1][2] = 3.106353e-02;
    igr_egrad[0][2][0] = 2.250537e-01;
    igr_egrad[0][2][1] = 0.000000e+00;
    igr_egrad[0][2][2] = 1.847021e-02;
    igr_egrad[0][3][0] = 1.205085e-02;
    igr_egrad[0][3][1] = 0.000000e+00;
    igr_egrad[0][3][2] = 4.321063e-02;
    igr_lapl[0][0]     = 1.671657e-01;
    igr_lapl[0][1]     = 8.572653e-03;
    igr_lapl[0][2]     = -7.744252e-01;
    igr_lapl[0][3]     = 1.543136e-01;

    // d/dR_1
    ////////////////////////////////
    igr_egrad[1][0][0] = 0.000000e+00;
    igr_egrad[1][0][1] = -7.975566e-02;
    igr_egrad[1][0][2] = 0.000000e+00;
    igr_egrad[1][1][0] = 0.000000e+00;
    igr_egrad[1][1][1] = -8.732100e-02;
    igr_egrad[1][1][2] = 0.000000e+00;
    igr_egrad[1][2][0] = 0.000000e+00;
    igr_egrad[1][2][1] = 7.768116e-02;
    igr_egrad[1][2][2] = 0.000000e+00;
    igr_egrad[1][3][0] = 0.000000e+00;
    igr_egrad[1][3][1] = -7.397172e-02;
    igr_egrad[1][3][2] = 0.000000e+00;
    igr_lapl[1][0]     = 0.000000e+00;
    igr_lapl[1][1]     = 0.000000e+00;
    igr_lapl[1][2]     = 0.000000e+00;
    igr_lapl[1][3]     = 0.000000e+00;

    // d/dR_2
    ////////////////////////////////
    igr_egrad[2][0][0] = 3.179015e-02;
    igr_egrad[2][0][1] = 0.000000e+00;
    igr_egrad[2][0][2] = -7.764732e-02;
    igr_egrad[2][1][0] = 2.559180e-02;
    igr_egrad[2][1][1] = 0.000000e+00;
    igr_egrad[2][1][2] = -8.421406e-02;
    igr_egrad[2][2][0] = 1.162496e-02;
    igr_egrad[2][2][1] = 0.000000e+00;
    igr_egrad[2][2][2] = 7.923212e-02;
    igr_egrad[2][3][0] = 2.541299e-02;
    igr_egrad[2][3][1] = 0.000000e+00;
    igr_egrad[2][3][2] = -5.560366e-02;
    igr_lapl[2][0]     = 2.159518e-02;
    igr_lapl[2][1]     = 5.972737e-02;
    igr_lapl[2][2]     = 3.744006e-02;
    igr_lapl[2][3]     = 1.398887e-01;
  }
  else
    throw std::runtime_error("create_J3_ion_reference_values: ionid can only be 0 or 1");
}

void test_J3_polynomial3D(const DynamicCoordinateKind kind_selected)
{
  Communicate& c(*OHMMS::Controller);

  const SimulationCell simulation_cell;
  ParticleSet ions_(simulation_cell, kind_selected);
  ParticleSet elec_(simulation_cell, kind_selected);

  ions_.setName("ion");
  ions_.create({2});
  ions_.R[0] = {2.0, 0.0, 0.0};
  ions_.R[1] = {-2.0, 0.0, 0.0};
  SpeciesSet& source_species(ions_.getSpeciesSet());
  source_species.addSpecies("O");
  ions_.update();

  elec_.setName("elec");
  elec_.create({2, 2});
  elec_.R[0] = {1.00, 0.0, 0.0};
  elec_.R[1] = {0.0, 0.0, 0.0};
  elec_.R[2] = {-1.00, 0.0, 0.0};
  elec_.R[3] = {0.0, 0.0, 2.0};
  SpeciesSet& target_species(elec_.getSpeciesSet());
  int upIdx                          = target_species.addSpecies("u");
  int downIdx                        = target_species.addSpecies("d");
  int chargeIdx                      = target_species.addAttribute("charge");
  target_species(chargeIdx, upIdx)   = -1;
  target_species(chargeIdx, downIdx) = -1;
  //elec_.resetGroups();

  const char* particles = R"(<tmp>
    <jastrow name="J3" type="eeI" function="polynomial" source="ion" print="yes">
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
  REQUIRE(doc.parseFromString(particles));

  xmlNodePtr root = doc.getRoot();

  xmlNodePtr jas_eeI = xmlFirstElementChild(root);

  eeI_JastrowBuilder jastrow(c, elec_, ions_);
  std::unique_ptr<WaveFunctionComponent> jas(jastrow.buildComponent(jas_eeI));

  using J3Type              = JeeIOrbitalSoA<PolynomialFunctor3D>;
  auto j3_uptr              = jastrow.buildComponent(jas_eeI);
  WaveFunctionComponent* j3 = dynamic_cast<J3Type*>(j3_uptr.get());
  REQUIRE(j3 != nullptr);

  // update all distance tables
  elec_.update();

  WaveFunctionComponent::LogGL log_gl;
  log_gl.G           = elec_.G;
  log_gl.L           = elec_.L;
  double logpsi_real = std::real(j3->evaluateLog(elec_, log_gl));
  elec_.G            = log_gl.G;
  elec_.L            = log_gl.L;
  CHECK(logpsi_real == Approx(-1.193457749)); // note: number not validated

  double KE = -0.5 * (Dot(elec_.G, elec_.G) + Sum(elec_.L));
  CHECK(KE == Approx(-0.058051245)); // note: number not validated

  // now test evaluateHessian
  WaveFunctionComponent::HessVector grad_grad_psi;
  grad_grad_psi.resize(elec_.getTotalNum());
  grad_grad_psi = 0.0;

  j3->evaluateHessian(elec_, grad_grad_psi);
  // Reference values from finite differences of the scalar log J3 polynomial.
  std::vector<double> hess_values = {
      -0.162856192412, 0, 0.047282328904, 0, -0.077502933625, 0, 0.047282328904, 0, -0.050647923817,
      0.193310694590, 0, 0, 0, 0.057357438500, 0, 0, 0, 0.070070662163,
      -0.186406064531, 0, -0.023429438653, 0, -0.103001229143, 0, -0.023429438653, 0, -0.110856922801,
      0.070602250282, 0, 0.004786276888, 0, 0.139454792098, 0, 0.004786276888, 0, 0.125899468466,
  };

  int m = 0;
  for (int n = 0; n < elec_.getTotalNum(); n++)
    for (int i = 0; i < OHMMS_DIM; i++)
      for (int j = 0; j < OHMMS_DIM; j++, m++)
      {
        CHECK(std::real(grad_grad_psi[n](i, j)) == Approx(hess_values[m]));
      }

  for (int n = 0; n < elec_.getTotalNum(); n++)
    CHECK(std::real(trace(grad_grad_psi[n])) == Approx(std::real(elec_.L[n])));

  using ValueType = QMCTraits::ValueType;
  using PosType   = QMCTraits::PosType;

  // set virtutal particle position
  PosType newpos(0.3, 0.2, 0.5);

  elec_.makeVirtualMoves(newpos);
  std::vector<ValueType> ratios(elec_.getTotalNum());
  j3->evaluateRatiosAlltoOne(elec_, ratios);

  CHECK(std::real(ratios[0]) == Approx(0.8744938582));
  CHECK(std::real(ratios[1]) == Approx(1.0357541137));
  CHECK(std::real(ratios[2]) == Approx(0.8302245609));
  CHECK(std::real(ratios[3]) == Approx(0.7987703724));

  elec_.makeMove(0, newpos - elec_.R[0]);
  PsiValue ratio_0 = j3->ratio(elec_, 0);
  elec_.rejectMove(0);

  elec_.makeMove(1, newpos - elec_.R[1]);
  PsiValue ratio_1 = j3->ratio(elec_, 1);
  elec_.rejectMove(1);

  elec_.makeMove(2, newpos - elec_.R[2]);
  PsiValue ratio_2 = j3->ratio(elec_, 2);
  elec_.rejectMove(2);

  elec_.makeMove(3, newpos - elec_.R[3]);
  PsiValue ratio_3 = j3->ratio(elec_, 3);
  elec_.rejectMove(3);

  CHECK(std::real(ratio_0) == Approx(0.8744938582));
  CHECK(std::real(ratio_1) == Approx(1.0357541137));
  CHECK(std::real(ratio_2) == Approx(0.8302245609));
  CHECK(std::real(ratio_3) == Approx(0.7987703724));

  UniqueOptObjRefs opt_obj_refs;
  j3->extractOptimizableObjectRefs(opt_obj_refs);
  REQUIRE(opt_obj_refs.size() == 2);

  OptVariables optvars;
  Vector<WaveFunctionComponent::ValueType> dlogpsi;
  Vector<WaveFunctionComponent::ValueType> dhpsioverpsi;

  for (OptimizableObject& obj : opt_obj_refs)
    obj.checkInVariablesExclusive(optvars);
  optvars.resetIndex();
  const int num_opt_vars(optvars.size());
  j3->checkOutVariables(optvars);
  dlogpsi.resize(num_opt_vars);
  dhpsioverpsi.resize(num_opt_vars);
  WaveFunctionComponent::LogGL _d_log_gl_0;
  _d_log_gl_0.G = elec_.G;
  _d_log_gl_0.L = elec_.L;
  j3->evaluateDerivatives(elec_, _d_log_gl_0, optvars, dlogpsi, dhpsioverpsi);

  app_log() << std::endl << "reporting dlogpsi and dhpsioverpsi" << std::scientific << std::endl;
  for (int iparam = 0; iparam < num_opt_vars; iparam++)
    app_log() << "param=" << iparam << " : " << dlogpsi[iparam] << "  " << dhpsioverpsi[iparam] << std::endl;
  app_log() << std::endl;

  CHECK(std::real(dlogpsi[43]) == Approx(1.3358726814e+05));
  CHECK(std::real(dhpsioverpsi[43]) == Approx(-2.3246270644e+05));

  Vector<WaveFunctionComponent::ValueType> dlogpsiWF;
  dlogpsiWF.resize(num_opt_vars);
  j3->evaluateDerivativesWF(elec_, optvars, dlogpsiWF);
  for (int i = 0; i < num_opt_vars; i++)
    CHECK(dlogpsi[i] == ValueApprox(dlogpsiWF[i]));

  VirtualParticleSet VP(elec_);
  std::vector<PosType> newpos2(2);
  std::vector<ValueType> ratios2(2);
  newpos2[0] = newpos - elec_.R[1];
  newpos2[1] = PosType(0.2, 0.5, 0.3) - elec_.R[1];
  VP.makeMoves(elec_, 1, newpos2);
  j3->evaluateRatios(VP, ratios2);

  CHECK(std::real(ratios2[0]) == Approx(1.0357541137));
  CHECK(std::real(ratios2[1]) == Approx(1.0257141422));

  const std::vector<ValueType> weights2{ValueType(0.7), ValueType(-1.3)};
  Vector<ValueType> dhpsioverpsi_vp(num_opt_vars);
  dhpsioverpsi_vp = ValueType(0);
  j3->evaluateWeightedDerivRatios(VP, optvars, weights2, ratios2, dhpsioverpsi_vp);

  CHECK(std::real(dhpsioverpsi_vp[0]) == Approx(8.111255420032e+02));
  CHECK(std::real(dhpsioverpsi_vp[20]) == Approx(9.532669440979e+02));
  CHECK(std::real(dhpsioverpsi_vp[43]) == Approx(-2.700254730282e+03));

  // testing batched interfaces
  ResourceCollection pset_res("test_pset_res");
  ResourceCollection wfc_res("test_wfc_res");

  elec_.createResource(pset_res);
  j3->createResource(wfc_res);

  // make a clones
  ParticleSet elec_clone(elec_);
  auto j3_clone = j3->makeClone(elec_clone);

  // testing batched interfaces
  RefVectorWithLeader<ParticleSet> p_ref_list(elec_, {elec_, elec_clone});
  RefVectorWithLeader<WaveFunctionComponent> j3_ref_list(*j3, {*j3, *j3_clone});

  ResourceCollectionTeamLock<ParticleSet> mw_pset_lock(pset_res, p_ref_list);
  ResourceCollectionTeamLock<WaveFunctionComponent> mw_wfc_lock(wfc_res, j3_ref_list);

  std::vector<bool> isAccepted(2, true);
  ParticleSet::mw_update(p_ref_list);
  j3->mw_recompute(j3_ref_list, p_ref_list, isAccepted);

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
  j3->mw_evaluateRatios(j3_ref_list, RefVectorWithLeader<const VirtualParticleSet>(vp, {vp, vp_clone}), nlpp_ratios);

  CHECK(ValueApprox(nlpp_ratios[0][0]) == ValueType(1.0273599625));
  CHECK(ValueApprox(nlpp_ratios[0][1]) == ValueType(1.0227555037));
  CHECK(ValueApprox(nlpp_ratios[0][2]) == ValueType(1.0473958254));
  CHECK(ValueApprox(nlpp_ratios[1][0]) == ValueType(1.0013145208));
  CHECK(ValueApprox(nlpp_ratios[1][1]) == ValueType(1.0011137724));
  CHECK(ValueApprox(nlpp_ratios[1][2]) == ValueType(1.0017225742));

  //Now to test the J3 ion derivatives
  using GradType  = QMCTraits::GradType;
  GradType g0_ref = {ValueType(0.4175355519), ValueType(0.0), ValueType(-0.1822083424)};
  GradType g1_ref = {ValueType(-0.4841712529), ValueType(0.0), ValueType(-0.1479434372)};

  GradType g0(0), g1(0);

  g0 = j3->evalGradSource(elec_, ions_, 0);
  g1 = j3->evalGradSource(elec_, ions_, 1);

  for (int idim = 0; idim < 3; idim++)
  {
    CHECK(g0[idim] == ValueApprox(g0_ref[idim]));
    CHECK(g1[idim] == ValueApprox(g1_ref[idim]));
  }

  TinyVector<ParticleSet::ParticleGradient, 3> g_grad_ref;
  TinyVector<ParticleSet::ParticleLaplacian, 3> g_lapl_ref;
  TinyVector<ParticleSet::ParticleGradient, 3> g_grad;
  TinyVector<ParticleSet::ParticleLaplacian, 3> g_lapl;

  const int nelec = elec_.getTotalNum();
  for (int idim = 0; idim < 3; idim++)
  {
    g_grad_ref[idim].resize(nelec);
    g_lapl_ref[idim].resize(nelec);
    g_grad[idim].resize(nelec);
    g_lapl[idim].resize(nelec);
  }

  //check ion 0
  create_J3_ion_reference_values(g_grad_ref, g_lapl_ref, 0);
  j3->evalGradSource(elec_, ions_, 0, g_grad, g_lapl);
  for (int igdim = 0; igdim < 3; igdim++)
  {
    for (int ielec = 0; ielec < nelec; ielec++)
    {
      for (int idim = 0; idim < 3; idim++)
        CHECK(g_grad[igdim][ielec][idim] == ValueApprox(g_grad_ref[igdim][ielec][idim]));

      CHECK(g_lapl[igdim][ielec] == ValueApprox(g_lapl_ref[igdim][ielec]));
    }
  }

  //clear reference values
  for (int igdim = 0; igdim < 3; igdim++)
  {
    g_grad_ref[igdim] = 0;
    g_lapl_ref[igdim] = 0;
    g_grad[igdim]     = 0;
    g_lapl[igdim]     = 0;
  }

  //check ion 1
  create_J3_ion_reference_values(g_grad_ref, g_lapl_ref, 1);
  j3->evalGradSource(elec_, ions_, 1, g_grad, g_lapl);
  for (int igdim = 0; igdim < 3; igdim++)
  {
    for (int ielec = 0; ielec < nelec; ielec++)
    {
      for (int idim = 0; idim < 3; idim++)
        CHECK(g_grad[igdim][ielec][idim] == ValueApprox(g_grad_ref[igdim][ielec][idim]));

      CHECK(g_lapl[igdim][ielec] == ValueApprox(g_lapl_ref[igdim][ielec]));
    }
  }
}

// Reference d(log J3)/d(param) from evaluateDerivativesWF, cross-checked against central finite differences of
// evaluateLog (log J3 is linear in the parameters) to ~1e-15 relative accuracy.
// rcut = 5 (cutoff radius L = 2.5); configurations are the reference geometry with one electron moved to a knot.
namespace J3_cutoff_ref
{
const double ref[52] = {
    -1.1953125, -1.6875, -0.4921875, -3.375, -1.6875, -2.19140625,
    -0.3515625, -1.1953125, -2.19140625, -2.8828125, -0.703125, -3.87890625,
    -4.2890625, -4.5703125, -5.9765625, -7.3828125, -1.6875, 1.095703125,
    -1.6875, -1.6875, -5.0625, -5.0625, -5.0625, -3.375,
    -3.375, -3.375, -1.1953125, -1.6875, -0.4921875, -3.375,
    -1.6875, -2.19140625, -0.3515625, -1.1953125, -2.19140625, -2.8828125,
    -0.703125, -3.87890625, -4.2890625, -4.5703125, -5.9765625, -7.3828125,
    -1.6875, 1.095703125, -1.6875, -1.6875, -5.0625, -5.0625,
    -5.0625, -3.375, -3.375, -3.375,
};
const double knot_e1_0[52] = {
    -2.6495174564, -4.22518658452, -0.955655077315, -7.43368762659, -2.88764102139, -5.96133990542,
    -0.899131166045, -2.44191391256, -4.10663202203, -6.97560341849, -1.93542144035, -7.39096271526,
    -7.23086462011, -9.97650091672, -10.2072001545, -11.1400013353, -3.95179215846, 1.89037120968,
    -3.0823978836, -2.72230010028, -10.9988470623, -8.57910070863, -7.57685659068, -7.04705490389,
    -5.49670282503, -4.8545564904, -0.0487552140939, -0.0406215908005, -0.0118260824171, -0.100626588024,
    -0.0860645473775, -0.0517349702006, -0.0153437151645, -0.0618058959189, -0.14413916062, -0.0847066346158,
    -0.0462033072596, -0.224889692679, -0.330315158466, -0.157762313664, -0.406682795147, -0.673173044827,
    -0.0492757557971, 0.0702437699471, -0.0975659964782, -0.137287526251, -0.16567506254, -0.32803662383,
    -0.461588445063, -0.116399306743, -0.230470627352, -0.324300918812,
};
const double knot_e1_1[52] = {
    -20.244748031, -14.7234531134, 6.48987625296, -14.7234531134, -1.47942651433, -45.8707859296,
    -13.8693058171, -17.532466088, -29.7939494299, -32.9956324586, -33.3566375835, -39.3571127507,
    -29.4005947096, -30.2833505157, -30.6818156541, -27.638915911, -11.0425898351, 10.8551063118,
    -8.28194237631, -7.17237249056, -20.6057531558, -15.4543148669, -13.3838292728, -9.56316332075,
    -7.17237249056, -6.21145678223, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0,
    0, 0, 0, 0,
};
const double knot_e1_2[52] = {
    0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0,
    0, 0, 0, 0,
};
const double knot_e1_3[52] = {
    0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0,
    0, 0, -17.8298828673, -19.4507813098, 2.88224042834, -19.4507813098,
    -2.84850097313, -54.931733612, -10.9529931855, -12.6076310832, -19.4213006697, -31.5836622308,
    -21.1868734578, -26.2981903514, -16.8972522705, -26.3614104468, -18.9114466248, -15.0509074457,
    -9.72539065489, 7.69645598052, -4.86269532745, -3.43844484088, -16.6022803367, -8.30114016833,
    -5.8697925046, -6.87688968176, -3.43844484088, -2.43134766372,
};
const double knot_e3_0[52] = {
    -1.24406771409, -1.7281215908, -0.504013582417, -3.47562658802, -1.77356454738, -2.2431412202,
    -0.366906215164, -1.25711839592, -2.33554541062, -2.96751913462, -0.74932830726, -4.10379594268,
    -4.61937765847, -4.72807481366, -6.38324529515, -8.05598554483, -1.7367757558, 1.16594689495,
    -1.78506599648, -1.82478752625, -5.22817506254, -5.39053662383, -5.52408844506, -3.49139930674,
    -3.60547062735, -3.69930091881, -3.91536116355, -6.22867237528, -1.5244388217, -11.4339671543,
    -4.73872828705, -8.4969288924, -1.27012152057, -3.70923984665, -6.3786622976, -10.5008646181,
    -2.69260858485, -11.5502314345, -11.7321017334, -15.7492777281, -16.7023815552, -18.926546966,
    -6.23204296057, 3.00941857388, -4.9951431884, -4.54865063138, -18.3081011422, -14.495367259,
    -13.1656536385, -12.5445598552, -9.67825470653, -8.72674846164,
};
const double knot_e3_1[52] = {
    -1.1953125, -1.6875, -0.4921875, -3.375, -1.6875, -2.19140625,
    -0.3515625, -1.1953125, -2.19140625, -2.8828125, -0.703125, -3.87890625,
    -4.2890625, -4.5703125, -5.9765625, -7.3828125, -1.6875, 1.095703125,
    -1.6875, -1.6875, -5.0625, -5.0625, -5.0625, -3.375,
    -3.375, -3.375, -24.5008360059, -17.50157927, 8.07418873145, -20.3283255221,
    -4.32542873492, -50.687792721, -16.1325372546, -23.3975338478, -43.9590369672, -39.8351102956,
    -41.9990466094, -58.3466169349, -55.8781776851, -41.4124381907, -58.839715638, -73.4062807958,
    -14.3660290699, 16.7910443396, -14.4682752721, -16.3203428455, -30.3568965619, -33.4105842335,
    -39.8282268341, -15.7716931936, -18.3395796408, -22.5083704853,
};
const double knot_e3_2[52] = {
    -1.1953125, -1.6875, -0.4921875, -3.375, -1.6875, -2.19140625,
    -0.3515625, -1.1953125, -2.19140625, -2.8828125, -0.703125, -3.87890625,
    -4.2890625, -4.5703125, -5.9765625, -7.3828125, -1.6875, 1.095703125,
    -1.6875, -1.6875, -5.0625, -5.0625, -5.0625, -3.375,
    -3.375, -3.375, -1.1953125, -1.6875, -0.4921875, -3.375,
    -1.6875, -2.19140625, -0.3515625, -1.1953125, -2.19140625, -2.8828125,
    -0.703125, -3.87890625, -4.2890625, -4.5703125, -5.9765625, -7.3828125,
    -1.6875, 1.095703125, -1.6875, -1.6875, -5.0625, -5.0625,
    -5.0625, -3.375, -3.375, -3.375,
};
const double knot_e3_3[52] = {
    -19.0251953673, -21.1382813098, 2.39005292834, -22.8257813098, -4.53600097313, -57.123139862,
    -11.3045556855, -13.8029435832, -21.6127069197, -34.4664747308, -21.8899984578, -30.1770966014,
    -21.1863147705, -30.9317229468, -24.8880091248, -22.4337199457, -11.4128906549, 8.79215910552,
    -6.55019532745, -5.12594484088, -21.6647803367, -13.3636401683, -10.9322925046, -10.2518896818,
    -6.81344484088, -5.80634766372, -4.72401072255, -3.12829861554, 1.48517774047, -6.5452657833,
    -3.91790786485, -5.33564689446, -2.32420489562, -6.11533225902, -14.6201086852, -7.1416406417,
    -8.00365499316, -19.1754447537, -25.8696060249, -11.5279292018, -28.1166514156, -45.3281871876,
    -3.12829861554, 6.64281352835, -5.28949653885, -7.3827565934, -8.96289570245, -14.8134892561,
    -20.4801677446, -5.41259694274, -8.46899235686, -11.4293091156,
};
const double* const knots_e1[4] = {knot_e1_0, knot_e1_1, knot_e1_2, knot_e1_3};
const double* const knots_e3[4] = {knot_e3_0, knot_e3_1, knot_e3_2, knot_e3_3};
} // namespace J3_cutoff_ref

/** Check evaluateWeightedDerivRatios with virtual-move knots on both sides of the J3 cutoff.
 *
 * dhpsioverpsi_vp = sum_k w_k * (dlogJ(knot k) - dlogJ(ref)) is rebuilt independently by moving the
 * electron to every knot and calling evaluateDerivativesWF. rcut is small so that, for each ion,
 * some knots (and optionally the reference electron) are inside the cutoff and some are outside.
 */
void test_J3_weighted_VP_cutoff(const DynamicCoordinateKind kind_selected, const int ref_electron)
{
  Communicate& c(*OHMMS::Controller);

  const SimulationCell simulation_cell;
  ParticleSet ions_(simulation_cell, kind_selected);
  ParticleSet elec_(simulation_cell, kind_selected);

  ions_.setName("ion");
  ions_.create({2});
  ions_.R[0] = {2.0, 0.0, 0.0};
  ions_.R[1] = {-2.0, 0.0, 0.0};
  SpeciesSet& source_species(ions_.getSpeciesSet());
  source_species.addSpecies("O");
  ions_.update();

  elec_.setName("elec");
  elec_.create({2, 2});
  elec_.R[0] = {1.00, 0.0, 0.0};
  elec_.R[1] = {0.0, 0.0, 0.0};
  elec_.R[2] = {-1.00, 0.0, 0.0};
  elec_.R[3] = {0.0, 0.0, 2.0};
  SpeciesSet& target_species(elec_.getSpeciesSet());
  int upIdx                          = target_species.addSpecies("u");
  int downIdx                        = target_species.addSpecies("d");
  int chargeIdx                      = target_species.addAttribute("charge");
  target_species(chargeIdx, upIdx)   = -1;
  target_species(chargeIdx, downIdx) = -1;

  // rcut = 5 -> L = 2.5. Electrons 0,1 (and 2 for ion 1) are inside; electron 3 (2.83 from both ions) is outside.
  const char* particles = R"(<tmp>
    <jastrow name="J3" type="eeI" function="polynomial" source="ion" print="yes">
      <correlation ispecies="O" especies="u" isize="3" esize="3" rcut="5">
        <coefficients id="uuO" type="Array" optimize="yes"> 8.227710241e-06 2.480817653e-06 -5.354068112e-06 -1.112644787e-05 -2.208006078e-06 5.213121933e-06 -1.537865869e-05 8.899030233e-06 6.257255156e-06 3.214580988e-06 -7.716743107e-06 -5.275682077e-06 -1.778457637e-06 7.926231121e-06 1.767406868e-06 5.451359059e-08 2.801423724e-06 4.577282736e-06 7.634608083e-06 -9.510673173e-07 -2.344131575e-06 -1.878777219e-06 3.937363358e-07 5.065353773e-07 5.086724869e-07 -1.358768154e-07</coefficients>
      </correlation>
      <correlation ispecies="O" especies1="u" especies2="d" isize="3" esize="3" rcut="5">
        <coefficients id="udO" type="Array" optimize="yes"> -6.939530224e-06 2.634169299e-05 4.046077477e-05 -8.002682388e-06 -5.396795988e-06 6.697370507e-06 5.433953051e-05 -6.336849668e-06 3.680471431e-05 -2.996059772e-05 1.99365828e-06 -3.222705626e-05 -8.091669063e-06 4.15738535e-06 4.843939112e-06 3.563650208e-07 3.786332474e-05 -1.418336941e-05 2.282691374e-05 1.29239286e-06 -4.93580873e-06 -3.052539228e-06 9.870288001e-08 1.844286407e-06 2.970561871e-07 -4.364303677e-08</coefficients>
      </correlation>
    </jastrow>
</tmp>
)";
  Libxml2Document doc;
  REQUIRE(doc.parseFromString(particles));
  xmlNodePtr jas_eeI = xmlFirstElementChild(doc.getRoot());

  eeI_JastrowBuilder jastrow(c, elec_, ions_);
  using J3Type              = JeeIOrbitalSoA<PolynomialFunctor3D>;
  auto j3_uptr              = jastrow.buildComponent(jas_eeI);
  WaveFunctionComponent* j3 = dynamic_cast<J3Type*>(j3_uptr.get());
  REQUIRE(j3 != nullptr);

  using ValueType = QMCTraits::ValueType;
  using PosType   = QMCTraits::PosType;

  UniqueOptObjRefs opt_obj_refs;
  j3->extractOptimizableObjectRefs(opt_obj_refs);
  REQUIRE(opt_obj_refs.size() == 2);
  OptVariables optvars;
  for (OptimizableObject& obj : opt_obj_refs)
    obj.checkInVariablesExclusive(optvars);
  optvars.resetIndex();
  const int num_opt_vars(optvars.size());
  j3->checkOutVariables(optvars);

  // knots: both inside, inside ion 0 only, outside both ions
  const std::vector<PosType> knots{PosType(0.3, 0.2, 0.5), PosType(1.5, 0.5, 0.5), PosType(0.0, 0.0, 3.0),
                                   PosType(-1.5, 0.4, -0.3)};
  const int nknots = knots.size();
  const std::vector<ValueType> weights{ValueType(0.7), ValueType(-1.3), ValueType(0.4), ValueType(1.1)};
  const std::vector<ValueType> comp_ratios{ValueType(1.2), ValueType(0.8), ValueType(0.9), ValueType(1.5)};

  const PosType ref_pos = elec_.R[ref_electron];

  // independent reference: dlogpsi of the whole J3 at every knot position and at the reference position
  auto dlogpsi_at = [&](const PosType& pos) {
    elec_.R[ref_electron] = pos;
    elec_.update();
    Vector<ValueType> dlogpsi(num_opt_vars);
    dlogpsi = ValueType(0);
    j3->evaluateDerivativesWF(elec_, optvars, dlogpsi);
    return dlogpsi;
  };

  const Vector<ValueType> dlogpsi_ref = dlogpsi_at(ref_pos);
  std::vector<Vector<ValueType>> dlogpsi_knot;
  for (const auto& knot : knots)
    dlogpsi_knot.push_back(dlogpsi_at(knot));

  // evaluateDerivativesWF against stored reference values, with electrons on both sides of the cutoff
  {
    REQUIRE(num_opt_vars == 52);
    const double* const* knot_ref = ref_electron == 1 ? J3_cutoff_ref::knots_e1 : J3_cutoff_ref::knots_e3;
    for (int i = 0; i < num_opt_vars; i++)
    {
      CHECK(std::real(dlogpsi_ref[i]) == Approx(J3_cutoff_ref::ref[i]).margin(1e-8));
      for (int ik = 0; ik < nknots; ik++)
        CHECK(std::real(dlogpsi_knot[ik][i]) == Approx(knot_ref[ik][i]).margin(1e-8));
    }
  }

  Vector<ValueType> expected(num_opt_vars);
  expected = ValueType(0);
  for (int ik = 0; ik < nknots; ik++)
    for (int i = 0; i < num_opt_vars; i++)
      expected[i] += weights[ik] * comp_ratios[ik] * (dlogpsi_knot[ik][i] - dlogpsi_ref[i]);

  // restore the reference configuration and let J3 rebuild its compact lists there
  elec_.R[ref_electron] = ref_pos;
  elec_.update();
  Vector<ValueType> dlogpsi_check = dlogpsi_at(ref_pos);

  VirtualParticleSet VP(elec_);
  std::vector<PosType> deltas(nknots);
  for (int ik = 0; ik < nknots; ik++)
    deltas[ik] = knots[ik] - ref_pos;
  VP.makeMoves(elec_, ref_electron, deltas);

  Vector<ValueType> dhpsioverpsi_vp(num_opt_vars);
  dhpsioverpsi_vp = ValueType(0);
  j3->evaluateWeightedDerivRatios(VP, optvars, weights, comp_ratios, dhpsioverpsi_vp);

  bool any_nonzero = false;
  for (int i = 0; i < num_opt_vars; i++)
  {
    CHECK(dhpsioverpsi_vp[i] == ValueApprox(expected[i]));
    any_nonzero = any_nonzero || std::abs(expected[i]) > 0;
  }
  CHECK(any_nonzero);
}

TEST_CASE("PolynomialFunctor3D weighted VP with knots across cutoff", "[wavefunction]")
{
  // reference electron inside the cutoff of both ions
  test_J3_weighted_VP_cutoff(DynamicCoordinateKind::DC_POS, 1);
  // reference electron outside the cutoff of both ions
  test_J3_weighted_VP_cutoff(DynamicCoordinateKind::DC_POS, 3);
}

TEST_CASE("PolynomialFunctor3D Jastrow", "[wavefunction]")
{
  test_J3_polynomial3D(DynamicCoordinateKind::DC_POS);
  test_J3_polynomial3D(DynamicCoordinateKind::DC_POS_OFFLOAD);
}
} // namespace qmcplusplus

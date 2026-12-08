//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2020 QMCPACK developers.
//
// File developed by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_test_macros.hpp>
#include "Utilities/for_testing/Catch2Approx.h"

#include <cstdio>
#include <string>
#include <limits>
#include "OhmmsData/Libxml2Doc.h"
#include "OhmmsPETE/OhmmsMatrix.h"
#include "Particle/ParticleSet.h"
#include "Particle/ParticleSetPool.h"
#include "WaveFunctionFactory.h"
#include "LCAO/LCAOrbitalSet.h"
#include "TWFGrads.hpp"
#include "Utilities/RuntimeOptions.h"
#include <ResourceCollection.h>
#include <Fermion/MultiSlaterDetTableMethod.h>
#include <Fermion/MultiSlaterDetAdjoint.h>
#include "QMCWaveFunctions/ElectronGas/FreeOrbital.h"

using std::string;

namespace qmcplusplus
{
using PosType   = ParticleSet::PosType;
using RealType  = ParticleSet::RealType;
using ValueType = ParticleSet::ValueType;
using GradType  = ParticleSet::GradType;
using LogValue  = WaveFunctionComponent::LogValue;
using PsiValue  = WaveFunctionComponent::PsiValue;

void test_LiH_msd(const std::string& spo_xml_string,
                  const std::string& check_sponame,
                  int check_spo_size,
                  int check_basisset_size,
                  int test_nlpp_algorithm_batched,
                  int test_batched_api)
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
  ions_.R[0]           = {0.0, 0.0, 0.0};
  ions_.R[1]           = {0.0, 0.0, 3.0139239693};
  SpeciesSet& ispecies = ions_.getSpeciesSet();
  int LiIdx            = ispecies.addSpecies("Li");
  int HIdx             = ispecies.addSpecies("H");

  elec_.setName("elec");
  ptcl.addParticleSet(std::move(elec_uptr));
  elec_.create({2, 2});
  elec_.R[0] = {0.5, 0.5, 0.5};
  elec_.R[1] = {0.1, 0.1, 1.1};
  elec_.R[2] = {-0.5, -0.5, -0.5};
  elec_.R[3] = {-0.1, -0.1, 1.5};

  SpeciesSet& tspecies       = elec_.getSpeciesSet();
  int upIdx                  = tspecies.addSpecies("u");
  int downIdx                = tspecies.addSpecies("d");
  int massIdx                = tspecies.addAttribute("mass");
  tspecies(massIdx, upIdx)   = 1.0;
  tspecies(massIdx, downIdx) = 1.0;
  // Necessary to set mass
  elec_.resetGroups();

  Libxml2Document doc;
  REQUIRE(doc.parseFromString(spo_xml_string));

  xmlNodePtr ein_xml = doc.getRoot();

  WaveFunctionFactory wf_factory(elec_, ptcl.getPool(), c);
  RuntimeOptions runtime_options;
  auto twf_ptr = wf_factory.buildTWF(ein_xml, runtime_options);

  auto& spo = dynamic_cast<const LCAOrbitalSet&>(twf_ptr->getSPOSet(check_sponame));
  CHECK(spo.getOrbitalSetSize() == check_spo_size);
  CHECK(spo.getBasisSetSize() == check_basisset_size);

  ions_.update();
  elec_.update();

  auto& twf(*twf_ptr);
  auto msd_refvec = twf.findMSD();

  twf.evaluateLog(elec_);

  app_log() << "twf.evaluateLog logpsi " << std::setprecision(16) << twf.getLogPsi() << " " << twf.getPhase()
            << std::endl;
  CHECK(std::complex<double>(twf.getLogPsi(), twf.getPhase()) ==
        LogComplexApprox(std::complex<double>(-7.646027846242066, 3.141592653589793)));
  CHECK(elec_.G[0][0] == ValueApprox(-2.181896934));
  CHECK(elec_.G[1][1] == ValueApprox(0.120821033));
  CHECK(elec_.G[2][2] == ValueApprox(1.2765987657));
  CHECK(elec_.L[0] == ValueApprox(-15.460736911));
  CHECK(elec_.L[3] == ValueApprox(-0.328013327566));

  if (msd_refvec.size() == 1)
  {
    MultiSlaterDetBase& msd = msd_refvec[0];
    Vector<ValueType> individual_det_ratios;
    msd.calcIndividualDetRatios(individual_det_ratios);
    CHECK(individual_det_ratios[0] == ValueApprox(-1.4357837882));
    CHECK(individual_det_ratios[3] == ValueApprox(-0.013650987));
  }

  twf.prepareGroup(elec_, 0);
  auto grad_old = twf.evalGrad(elec_, 1);
  app_log() << "twf.evalGrad grad_old " << std::setprecision(16) << grad_old << std::endl;
  CHECK(grad_old[0] == ValueApprox(0.1204183219));
  CHECK(grad_old[1] == ValueApprox(0.120821033));
  CHECK(grad_old[2] == ValueApprox(2.05904174));

  PosType delta(0.1, 0.1, 0.2);
  elec_.makeMove(1, delta);

  ParticleSet::GradType grad_new;
  auto ratio = twf.calcRatioGrad(elec_, 1, grad_new);
  app_log() << "twf.calcRatioGrad ratio " << ratio << " grad_new " << grad_new << std::endl;
  CHECK(ratio == ValueApprox(1.374307585));
  CHECK(grad_new[0] == ValueApprox(0.05732804333));
  CHECK(grad_new[1] == ValueApprox(0.05747775029));
  CHECK(grad_new[2] == ValueApprox(1.126889742));

  ratio = twf.calcRatio(elec_, 1);
  app_log() << "twf.calcRatio ratio " << ratio << std::endl;
  CHECK(ratio == ValueApprox(1.374307585));


  OptVariables active;
  twf.checkInVariables(active);

  const int nparam = active.size_of_active();
  REQUIRE(nparam == 1486);

  using ValueType = QMCTraits::ValueType;
  Vector<ValueType> dlogpsi(nparam);
  Vector<ValueType> dhpsioverpsi(nparam);
  twf.evaluateDerivatives(elec_, active, dlogpsi, dhpsioverpsi);

  // Numbers not validated
  CHECK(dlogpsi[0] == ValueApprox(0.006449058893092842));
  CHECK(dlogpsi[1] == ValueApprox(-0.01365690177395768));
  CHECK(dlogpsi[nparam - 1] == ValueApprox(0.1641910574099575));

  CHECK(dhpsioverpsi[0] == ValueApprox(0.2207480131794138));
  CHECK(dhpsioverpsi[1] == ValueApprox(0.009316665149067847));
  CHECK(dhpsioverpsi[nparam - 1] == ValueApprox(0.982665984797896));

  if (test_nlpp_algorithm_batched)
  {
    // set virtutal particle position
    PosType newpos(0.3, 0.2, 0.5);

    //elec_.makeVirtualMoves(newpos);
    //std::vector<ValueType> ratios(elec_.getTotalNum());
    //twf.evaluateRatiosAlltoOne(elec_, ratios);

    //CHECK(std::real(ratios[0]) == Approx());
    //CHECK(std::real(ratios[1]) == Approx());
    //CHECK(std::real(ratios[2]) == Approx());

    elec_.makeMove(0, newpos - elec_.R[0]);
    ValueType ratio_0 = twf.calcRatio(elec_, 0);
    elec_.rejectMove(0);

    CHECK(std::real(ratio_0) == Approx(2.350046921));

    VirtualParticleSet VP(elec_);
    std::vector<PosType> newpos2(2);
    std::vector<ValueType> ratios2(2);
    newpos2[0] = newpos - elec_.R[1];
    newpos2[1] = PosType(0.2, 0.5, 0.3) - elec_.R[1];
    VP.makeMoves(elec_, 1, newpos2);
    twf.evaluateRatios(VP, ratios2);

    CHECK(std::real(ratios2[0]) == Approx(-0.8544310407));
    CHECK(std::real(ratios2[1]) == Approx(-1.0830708458));

    std::fill(ratios2.begin(), ratios2.end(), 0);
    std::vector<ValueType> weights2{ValueType(1), ValueType(0)};
    Vector<ValueType> dhpsioverpsi_vp(nparam);
    dhpsioverpsi_vp = ValueType(0);
    twf.evaluateWeightedDerivRatios(VP, active, weights2, ratios2, dhpsioverpsi_vp);

    CHECK(std::real(ratios2[0]) == Approx(-0.8544310407));
    CHECK(std::real(ratios2[1]) == Approx(-1.0830708458));

    CHECK(std::real(dhpsioverpsi_vp[0]) == Approx(-0.8544310407 * 0.248887465));
    CHECK(std::real(dhpsioverpsi_vp[1]) == Approx(-0.8544310407 * 0.135021218));
  }

  //test acceptMove
  {
    PosType newpos(0.3, 0.2, 0.5);
    elec_.makeMove(1, newpos - elec_.R[1]);
    ValueType ratio_1 = twf.calcRatio(elec_, 1);
    twf.acceptMove(elec_, 1);
    elec_.acceptMove(1);

    CHECK(std::real(ratio_1) == Approx(-0.8544310407));
    CHECK(twf.getLogPsi() == Approx(-7.8033473273));

    twf.evaluateLog(elec_);

    app_log() << "twf.evaluateLog logpsi " << std::setprecision(16) << twf.getLogPsi() << " " << twf.getPhase()
              << std::endl;
    CHECK(std::complex<double>(twf.getLogPsi(), twf.getPhase()) ==
          LogComplexApprox(std::complex<double>(-7.803347327300154, 0.0)));
    CHECK(elec_.G[0][0] == ValueApprox(1.63020975849953));
    CHECK(elec_.G[1][1] == ValueApprox(-1.795375999646262));
    CHECK(elec_.G[2][2] == ValueApprox(1.215768958589418));
    CHECK(elec_.L[0] == ValueApprox(-21.84021387509693));
    CHECK(elec_.L[3] == ValueApprox(-1.332448295858972));
  }

  // testing batched interfaces
  if (test_batched_api)
  {
    ParticleSet elec_clone(elec_);
    elec_clone.update();

    std::unique_ptr<TrialWaveFunction> twf_clone(twf.makeClone(elec_clone));

    std::vector<PosType> displ(2);
    displ[0] = {0.1, 0.2, 0.3};
    displ[1] = {-0.2, -0.3, 0.0};

    // testing batched interfaces
    ResourceCollection pset_res("test_pset_res");
    ResourceCollection twf_res("test_twf_res");

    elec_.createResource(pset_res);
    twf.createResource(twf_res);

    // testing batched interfaces
    RefVectorWithLeader<ParticleSet> p_ref_list(elec_, {elec_, elec_clone});
    RefVectorWithLeader<TrialWaveFunction> wf_ref_list(twf, {twf, *twf_clone});

    ResourceCollectionTeamLock<ParticleSet> mw_pset_lock(pset_res, p_ref_list);
    ResourceCollectionTeamLock<TrialWaveFunction> mw_twf_lock(twf_res, wf_ref_list);

    ParticleSet::mw_update(p_ref_list);
    TrialWaveFunction::mw_evaluateLog(wf_ref_list, p_ref_list);
    app_log() << "before YYY [0] getLogPsi getPhase " << std::setprecision(16) << wf_ref_list[0].getLogPsi() << " "
              << wf_ref_list[0].getPhase() << std::endl;
    app_log() << "before YYY [1] getLogPsi getPhase " << std::setprecision(16) << wf_ref_list[1].getLogPsi() << " "
              << wf_ref_list[1].getPhase() << std::endl;
    CHECK(std::complex<RealType>(wf_ref_list[0].getLogPsi(), wf_ref_list[0].getPhase()) ==
          LogComplexApprox(std::complex<RealType>(-7.803347327300153, 0.0)));
    CHECK(std::complex<RealType>(wf_ref_list[1].getLogPsi(), wf_ref_list[1].getPhase()) ==
          LogComplexApprox(std::complex<RealType>(-7.803347327300153, 0.0)));

    TrialWaveFunction::mw_prepareGroup(wf_ref_list, p_ref_list, 0);

    TWFGrads<CoordsType::POS> grad_old(2);

    const int moved_elec_id = 1;
    TrialWaveFunction::mw_evalGrad(wf_ref_list, p_ref_list, moved_elec_id, grad_old);

    CHECK(grad_old.grads_positions[0][0] == ValueApprox(-2.6785305398));
    CHECK(grad_old.grads_positions[0][1] == ValueApprox(-1.7953759996));
    CHECK(grad_old.grads_positions[0][2] == ValueApprox(-5.8209379274));
    CHECK(grad_old.grads_positions[1][0] == ValueApprox(-2.6785305398));
    CHECK(grad_old.grads_positions[1][1] == ValueApprox(-1.7953759996));
    CHECK(grad_old.grads_positions[1][2] == ValueApprox(-5.8209379274));

    TWFGrads<CoordsType::POS> grad_new(2);
    std::vector<PsiValue> ratios(2);

    ParticleSet::mw_makeMove(p_ref_list, moved_elec_id, displ);
    TrialWaveFunction::mw_calcRatio(wf_ref_list, p_ref_list, moved_elec_id, ratios);

    CHECK(ratios[0] == ValueApprox(PsiValue(-0.6181619459)));
    CHECK(ratios[1] == ValueApprox(PsiValue(1.6186330488)));

    TrialWaveFunction::mw_calcRatioGrad(wf_ref_list, p_ref_list, moved_elec_id, ratios, grad_new);

    CHECK(ratios[0] == ValueApprox(PsiValue(-0.6181619459)));
    CHECK(ratios[1] == ValueApprox(PsiValue(1.6186330488)));

    CHECK(grad_new.grads_positions[0][0] == ValueApprox(1.2418467899));
    CHECK(grad_new.grads_positions[0][1] == ValueApprox(1.2425653495));
    CHECK(grad_new.grads_positions[0][2] == ValueApprox(4.4273237873));
    CHECK(grad_new.grads_positions[1][0] == ValueApprox(-0.8633778143));
    CHECK(grad_new.grads_positions[1][1] == ValueApprox(0.8245347691));
    CHECK(grad_new.grads_positions[1][2] == ValueApprox(-5.1513380151));

    std::vector<bool> isAccepted{false, true};
    TrialWaveFunction::mw_accept_rejectMove(wf_ref_list, p_ref_list, moved_elec_id, isAccepted);
    ParticleSet::mw_accept_rejectMove(p_ref_list, moved_elec_id, isAccepted);

    CHECK(wf_ref_list[0].getLogPsi() == Approx(-7.803347327300152));
    CHECK(wf_ref_list[1].getLogPsi() == Approx(-7.321765331299484));

    // move the next electron
    TrialWaveFunction::mw_prepareGroup(wf_ref_list, p_ref_list, 1);
    const int moved_elec_id_next = 2;
    TrialWaveFunction::mw_evalGrad(wf_ref_list, p_ref_list, moved_elec_id_next, grad_old);

    CHECK(grad_old.grads_positions[0][0] == ValueApprox(1.3325558736));
    CHECK(grad_old.grads_positions[0][1] == ValueApprox(1.3327966725));
    CHECK(grad_old.grads_positions[0][2] == ValueApprox(1.2157689586));
    CHECK(grad_old.grads_positions[1][0] == ValueApprox(1.3222514142));
    CHECK(grad_old.grads_positions[1][1] == ValueApprox(1.3230108868));
    CHECK(grad_old.grads_positions[1][2] == ValueApprox(1.2035047435));

    ParticleSet::mw_makeMove(p_ref_list, moved_elec_id_next, displ);
    TrialWaveFunction::mw_calcRatio(wf_ref_list, p_ref_list, moved_elec_id_next, ratios);

    CHECK(ratios[0] == ValueApprox(PsiValue(2.1080036144)));
    CHECK(ratios[1] == ValueApprox(PsiValue(0.4947158435)));

    TrialWaveFunction::mw_calcRatioGrad(wf_ref_list, p_ref_list, moved_elec_id_next, ratios, grad_new);

    CHECK(ratios[0] == ValueApprox(PsiValue(2.1080036144)));
    CHECK(ratios[1] == ValueApprox(PsiValue(0.4947158435)));

    CHECK(grad_new.grads_positions[0][0] == ValueApprox(1.8412365668));
    CHECK(grad_new.grads_positions[0][1] == ValueApprox(1.3736370007));
    CHECK(grad_new.grads_positions[0][2] == ValueApprox(0.8043818454));
    CHECK(grad_new.grads_positions[1][0] == ValueApprox(1.3553132105));
    CHECK(grad_new.grads_positions[1][1] == ValueApprox(1.5552132255));
    CHECK(grad_new.grads_positions[1][2] == ValueApprox(0.804301246));
  }
}

TEST_CASE("LiH multi Slater dets table_method", "[wavefunction]")
{
  app_log() << "-----------------------------------------------------------------" << std::endl;
  app_log() << "LiH_msd using the table method no precomputation" << std::endl;
  app_log() << "-----------------------------------------------------------------" << std::endl;
  const char* spo_xml_string1 = R"(<wavefunction name="psi0" target="e">
    <sposet_collection type="MolecularOrbital" name="LCAOBSet" source="ion0" cuspCorrection="no" href="LiH.orbs.h5">
      <basisset name="LCAOBSet" key="GTO" transform="yes">
        <grid type="log" ri="1.e-6" rf="1.e2" npts="1001"/>
      </basisset>
      <sposet basisset="LCAOBSet" name="spo-up" size="85">
        <occupation mode="ground"/>
        <coefficient size="85" spindataset="0"/>
      </sposet>
      <sposet basisset="LCAOBSet" name="spo-dn" size="85">
        <occupation mode="ground"/>
        <coefficient size="85" spindataset="0"/>
      </sposet>
    </sposet_collection>
    <determinantset>
      <multideterminant optimize="yes" spo_up="spo-up" spo_dn="spo-dn" algorithm="table_method">
        <detlist size="1487" type="DETS" cutoff="1e-20" href="LiH.orbs.h5"/>
      </multideterminant>
    </determinantset>
</wavefunction>
)";
  test_LiH_msd(spo_xml_string1, "spo-up", 85, 105, true, true);
}

TEST_CASE("LiH multi Slater dets precomputed_table_method", "[wavefunction]")
{
  app_log() << "-----------------------------------------------------------------" << std::endl;
  app_log() << "LiH_msd using the table method with new optimization" << std::endl;
  app_log() << "-----------------------------------------------------------------" << std::endl;
  const char* spo_xml_string1_new = R"(<wavefunction name="psi0" target="e">
    <sposet_collection type="MolecularOrbital" name="LCAOBSet" source="ion0" cuspCorrection="no" href="LiH.orbs.h5">
      <basisset name="LCAOBSet" key="GTO" transform="yes">
        <grid type="log" ri="1.e-6" rf="1.e2" npts="1001"/>
      </basisset>
      <sposet basisset="LCAOBSet" name="spo-up" size="85"> 
        <occupation mode="ground"/>
        <coefficient size="85" spindataset="0"/>
      </sposet>
      <sposet basisset="LCAOBSet" name="spo-dn" size="85">
        <occupation mode="ground"/>
        <coefficient size="85" spindataset="0"/>
      </sposet>
    </sposet_collection>
    <determinantset>
      <multideterminant optimize="yes" spo_up="spo-up" spo_dn="spo-dn" algorithm="precomputed_table_method">
        <detlist size="1487" type="DETS" cutoff="1e-20" href="LiH.orbs.h5"/>
      </multideterminant>
    </determinantset>
</wavefunction>
)";
  test_LiH_msd(spo_xml_string1_new, "spo-up", 85, 105, true, true);
}

#ifdef QMC_COMPLEX
void test_Bi_msd(const std::string& spo_xml_string,
                 const std::string& check_sponame,
                 int check_spo_size,
                 int check_basisset_size)
{
  Communicate& c(*OHMMS::Controller);

  ParticleSetPool ptcl = ParticleSetPool(c);
  auto ions_uptr       = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
  auto elec_uptr       = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
  ParticleSet& ions_(*ions_uptr);
  ParticleSet& elec_(*elec_uptr);

  ions_.setName("ion0");
  ptcl.addParticleSet(std::move(ions_uptr));
  ions_.create(std::vector<int>{1});
  ions_.R[0]           = {0.0, 0.0, 0.0};
  SpeciesSet& ispecies = ions_.getSpeciesSet();
  int LiIdx            = ispecies.addSpecies("Bi");

  elec_.setName("elec");
  ptcl.addParticleSet(std::move(elec_uptr));
  elec_.create(std::vector<int>{5});
  elec_.R[0] = {1.592992772, -2.241313928, -0.7315193518};
  elec_.R[1] = {0.07621077199, 0.8497557547, 1.604678718};
  elec_.R[2] = {2.077473445, 0.680621113, -0.5251243321};
  elec_.R[3] = {-1.488849594, 0.7470552741, 0.6659555498};
  elec_.R[4] = {-1.448485879, 0.7337274141, 0.02687190951};

  elec_.spins[0] = 4.882003828;
  elec_.spins[1] = 0.06469299507;
  elec_.spins[2] = 5.392168887;
  elec_.spins[3] = 5.33941214;
  elec_.spins[4] = 3.127416326;
  elec_.setSpinor(true);

  SpeciesSet& tspecies     = elec_.getSpeciesSet();
  int upIdx                = tspecies.addSpecies("u");
  int massIdx              = tspecies.addAttribute("mass");
  tspecies(massIdx, upIdx) = 1.0;
  // Necessary to set mass
  elec_.resetGroups();

  Libxml2Document doc;
  REQUIRE(doc.parseFromString(spo_xml_string));

  xmlNodePtr ein_xml = doc.getRoot();

  RuntimeOptions runtime_options;
  WaveFunctionFactory wf_factory(elec_, ptcl.getPool(), c);
  auto twf_ptr = wf_factory.buildTWF(ein_xml, runtime_options);

  auto& spo = twf_ptr->getSPOSet(check_sponame);
  CHECK(spo.getOrbitalSetSize() == check_spo_size);

  ions_.update();
  elec_.update();

  auto& twf(*twf_ptr);
  twf.evaluateLog(elec_);

  //Reference values from QWalk with SOC

  app_log() << "twf.evaluateLog logpsi " << std::setprecision(16) << twf.getLogPsi() << " " << twf.getPhase()
            << std::endl;
  CHECK(std::complex<double>(twf.getLogPsi(), twf.getPhase()) ==
        LogComplexApprox(std::complex<double>(-9.653087, 3.311467)));

  twf.prepareGroup(elec_, 0);
  ParticleSet::ComplexType spingrad_old;
  auto grad_old = twf.evalGradWithSpin(elec_, 1, spingrad_old);
  app_log() << "twf.evalGrad grad_old " << std::setprecision(16) << grad_old << std::endl;
  CHECK(grad_old[0] == ComplexApprox(ValueType(0.060932, -0.285244)).epsilon(1e-4));
  CHECK(grad_old[1] == ComplexApprox(ValueType(-0.401769, 0.180544)).epsilon(1e-4));
  CHECK(grad_old[2] == ComplexApprox(ValueType(0.174010, 0.140642)).epsilon(1e-4));
  CHECK(spingrad_old == ComplexApprox(ValueType(0.6766137, -0.8366186)).epsilon(1e-4));

  PosType delta(0.464586, 0.75017, 1.184383);
  double ds = 0.12;
  elec_.makeMoveWithSpin(0, delta, ds);

  ParticleSet::GradType grad_new;
  ParticleSet::ComplexType spingrad_new;
  auto ratio = twf.calcRatioGradWithSpin(elec_, 0, grad_new, spingrad_new);
  app_log() << "twf.calcRatioGrad ratio " << ratio << " grad_new " << grad_new << std::endl;
  CHECK(ValueType(std::abs(ratio)) == ValueApprox(0.991503).epsilon(1e-4));
  CHECK(grad_new[0] == ComplexApprox(ValueType(-0.631184, -0.136918)).epsilon(1e-4));
  CHECK(grad_new[1] == ComplexApprox(ValueType(0.074214, -0.080204)).epsilon(1e-4));
  CHECK(grad_new[2] == ComplexApprox(ValueType(-0.073180, -0.133539)).epsilon(1e-4));
  CHECK(spingrad_new == ComplexApprox(ValueType(-0.135438, -0.6085006)).epsilon(1e-4));

  ratio = twf.calcRatio(elec_, 0);
  app_log() << "twf.calcRatio ratio " << ratio << std::endl;
  CHECK(ValueType(std::abs(ratio)) == ValueApprox(0.991503).epsilon(1e-4));

  elec_.accept_rejectMove(0, false);

  //now lets test batched interface
  const int num_walkers = 2;
  ResourceCollection pset_res("test_pset_res");
  elec_.createResource(pset_res);
  ParticleSet elec_clone(elec_);
  RefVectorWithLeader<ParticleSet> p_list(elec_, {elec_, elec_clone});
  ResourceCollectionTeamLock<ParticleSet> mw_pset_lock(pset_res, p_list);

  ResourceCollection twf_res("test_twf_res");
  twf.createResource(twf_res);
  auto twf_clone = twf.makeClone(elec_clone);
  RefVectorWithLeader<TrialWaveFunction> twf_list(twf, {twf, *twf_clone});
  ResourceCollectionTeamLock<TrialWaveFunction> mw_twf_lock(twf_res, twf_list);

  ParticleSet::mw_update(p_list);
  TrialWaveFunction::mw_evaluateLog(twf_list, p_list);

  for (int iw = 0; iw < num_walkers; iw++)
  {
    CHECK(std::complex<double>(twf_list[iw].getLogPsi(), twf_list[iw].getPhase()) ==
          LogComplexApprox(std::complex<double>(-9.653087, 3.311467)));
  }

  TrialWaveFunction::mw_prepareGroup(twf_list, p_list, 0);

  int moved_elec_id = 1;
  TWFGrads<CoordsType::POS_SPIN> grads_old(num_walkers);
  TrialWaveFunction::mw_evalGrad(twf_list, p_list, moved_elec_id, grads_old);
  for (int iw = 0; iw < num_walkers; iw++)
  {
    CHECK(grads_old.grads_positions[iw][0] == ComplexApprox(ValueType(0.060932, -0.285244)).epsilon(1e-4));
    CHECK(grads_old.grads_positions[iw][1] == ComplexApprox(ValueType(-0.401769, 0.180544)).epsilon(1e-4));
    CHECK(grads_old.grads_positions[iw][2] == ComplexApprox(ValueType(0.174010, 0.140642)).epsilon(1e-4));
    CHECK(grads_old.grads_spins[iw] == ComplexApprox(ValueType(0.6766137, -0.8366186)).epsilon(1e-4));
  }

  moved_elec_id = 0;
  MCCoords<CoordsType::POS_SPIN> displs(num_walkers);
  displs.positions = {delta, delta};
  displs.spins     = {ds, ds};
  ParticleSet::mw_makeMove(p_list, moved_elec_id, displs);

  std::vector<PsiValue> ratios(num_walkers);
  TrialWaveFunction::mw_calcRatio(twf_list, p_list, moved_elec_id, ratios);
  for (int iw = 0; iw < num_walkers; iw++)
    CHECK(ValueType(std::abs(ratios[iw])) == ValueApprox(0.991503).epsilon(1e-4));
  std::fill(ratios.begin(), ratios.end(), ValueType(0));

  TWFGrads<CoordsType::POS_SPIN> grads_new(num_walkers);
  TrialWaveFunction::mw_calcRatioGrad(twf_list, p_list, moved_elec_id, ratios, grads_new);
  for (int iw = 0; iw < num_walkers; iw++)
  {
    CHECK(ValueType(std::abs(ratios[iw])) == ValueApprox(0.991503).epsilon(1e-4));
    CHECK(grads_new.grads_positions[iw][0] == ComplexApprox(ValueType(-0.631184, -0.136918)).epsilon(1e-4));
    CHECK(grads_new.grads_positions[iw][1] == ComplexApprox(ValueType(0.074214, -0.080204)).epsilon(1e-4));
    CHECK(grads_new.grads_positions[iw][2] == ComplexApprox(ValueType(-0.073180, -0.133539)).epsilon(1e-4));
    CHECK(grads_new.grads_spins[iw] == ComplexApprox(ValueType(-0.135438, -0.6085006)).epsilon(1e-4));
  }
}

TEST_CASE("Bi-spinor multi Slater dets", "[wavefunction]")
{
  app_log() << "-----------------------------------------------------------------" << std::endl;
  app_log() << "Bi using the table method no precomputation" << std::endl;
  app_log() << "-----------------------------------------------------------------" << std::endl;
  const char* spo_xml_string1 = R"(<wavefunction name="psi0" target="e">
    <sposet_builder name="spinorbuilder" type="molecularorbital" source="ion0" transform="yes" href="Bi.orbs.h5" precision="double">
        <sposet name="myspo" size="16">
            <occupation mode="ground"/>
        </sposet>
    </sposet_builder>
    <determinantset>
        <multideterminant optimize="no" spo_0="myspo" algorithm="table_method">
            <detlist size="4" type="DETS" nc0="0" ne0="5" nstates="16" cutoff="1e-20">
               <ci coeff=" 0.8586" occ0="1110110000000000"/>
               <ci coeff="-0.2040" occ0="1101110000000000"/>
               <ci coeff=" 0.4081" occ0="1110101000000000"/>
               <ci coeff="-0.2340" occ0="1101101000000000"/>
            </detlist>
        </multideterminant>
    </determinantset>
</wavefunction>)";
  test_Bi_msd(spo_xml_string1, "myspo", 16, 123);

  app_log() << "-----------------------------------------------------------------" << std::endl;
  app_log() << "Bi using the table method with new optimization" << std::endl;
  app_log() << "-----------------------------------------------------------------" << std::endl;
  const char* spo_xml_string1_new = R"(<wavefunction name="psi0" target="e">
    <sposet_builder name="spinorbuilder" type="molecularorbital" source="ion0" transform="yes" href="Bi.orbs.h5" precision="double">
        <sposet name="myspo" size="16">
            <occupation mode="ground"/>
        </sposet>
    </sposet_builder>
    <determinantset>
        <multideterminant optimize="no" spo_0="myspo" algorithm="precomputed_table_method">
            <detlist size="4" type="DETS" nc0="0" ne0="5" nstates="16" cutoff="1e-20">
               <ci coeff=" 0.8586" occ0="1110110000000000"/>
               <ci coeff="-0.2040" occ0="1101110000000000"/>
               <ci coeff=" 0.4081" occ0="1110101000000000"/>
               <ci coeff="-0.2340" occ0="1101101000000000"/>
            </detlist>
        </multideterminant>
    </determinantset>
</wavefunction>)";
  test_Bi_msd(spo_xml_string1_new, "myspo", 16, 123);

  app_log() << "-----------------------------------------------------------------" << std::endl;
  app_log() << "Bi using the table method with new optimization, read from hdf5" << std::endl;
  app_log() << "-----------------------------------------------------------------" << std::endl;
  const char* spo_xml_string2_new = R"(<wavefunction name="psi0" target="e">
    <sposet_builder name="spinorbuilder" type="molecularorbital" source="ion0" transform="yes" href="Bi.orbs.h5" precision="double">
        <sposet name="myspo" size="16">
            <occupation mode="ground"/>
        </sposet>
    </sposet_builder>
    <determinantset>
        <multideterminant optimize="no" spo_0="myspo" algorithm="precomputed_table_method">
            <detlist size="4" type="DETS" nc0="0" ne0="5" nstates="16" cutoff="1e-20" href="Bi.orbs.h5"/>
        </multideterminant>
    </determinantset>
</wavefunction>)";
  test_Bi_msd(spo_xml_string2_new, "myspo", 16, 123);

  app_log() << "-----------------------------------------------------------------" << std::endl;
  app_log() << "Bi using the adjoint method" << std::endl;
  app_log() << "-----------------------------------------------------------------" << std::endl;
  const char* spo_xml_string_adjoint = R"(<wavefunction name="psi0" target="e">
    <sposet_builder name="spinorbuilder" type="molecularorbital" source="ion0" transform="yes" href="Bi.orbs.h5" precision="double">
        <sposet name="myspo" size="16">
            <occupation mode="ground"/>
        </sposet>
    </sposet_builder>
    <determinantset>
        <multideterminant optimize="no" spo_0="myspo" algorithm="adjoint">
            <detlist size="4" type="DETS" nc0="0" ne0="5" nstates="16" cutoff="1e-20">
               <ci coeff=" 0.8586" occ0="1110110000000000"/>
               <ci coeff="-0.2040" occ0="1101110000000000"/>
               <ci coeff=" 0.4081" occ0="1110101000000000"/>
               <ci coeff="-0.2340" occ0="1101101000000000"/>
            </detlist>
        </multideterminant>
    </determinantset>
</wavefunction>)";
  test_Bi_msd(spo_xml_string_adjoint, "myspo", 16, 123);

  const char* spo_xml_string_adjoint_h5 = R"(<wavefunction name="psi0" target="e">
    <sposet_builder name="spinorbuilder" type="molecularorbital" source="ion0" transform="yes" href="Bi.orbs.h5" precision="double">
        <sposet name="myspo" size="16">
            <occupation mode="ground"/>
        </sposet>
    </sposet_builder>
    <determinantset>
        <multideterminant optimize="no" spo_0="myspo" algorithm="adjoint">
            <detlist size="4" type="DETS" nc0="0" ne0="5" nstates="16" cutoff="1e-20" href="Bi.orbs.h5"/>
        </multideterminant>
    </determinantset>
</wavefunction>)";
  test_Bi_msd(spo_xml_string_adjoint_h5, "myspo", 16, 123);
}
#endif

namespace
{
void test_high_excitation_msd(const std::string& algorithm)
{
  Communicate& c(*OHMMS::Controller);

  ParticleSetPool ptcl(c);
  const RealType L = 6.0;
  Lattice lattice;
  lattice.R         = {L, 0.0, 0.0, 0.0, L, 0.0, 0.0, 0.0, L};
  lattice.BoxBConds = {1, 1, 1};
  lattice.reset();
  ptcl.createSimulationCellByLattice(lattice);

  auto elec_uptr     = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
  ParticleSet& elec_ = *elec_uptr;
  elec_.setName("e");
  elec_.create({6, 6});
  elec_.R[0]  = {0.4, 0.7, 1.1};
  elec_.R[1]  = {1.8, 0.3, 2.5};
  elec_.R[2]  = {3.2, 1.9, 0.6};
  elec_.R[3]  = {4.7, 2.8, 1.4};
  elec_.R[4]  = {2.3, 4.1, 3.7};
  elec_.R[5]  = {5.1, 4.9, 4.3};
  elec_.R[6]  = {0.9, 1.5, 2.2};
  elec_.R[7]  = {2.6, 0.8, 3.9};
  elec_.R[8]  = {4.1, 2.1, 0.4};
  elec_.R[9]  = {1.3, 3.6, 5.2};
  elec_.R[10] = {3.7, 4.4, 2.9};
  elec_.R[11] = {5.4, 5.3, 1.7};

  SpeciesSet& tspecies       = elec_.getSpeciesSet();
  int upIdx                  = tspecies.addSpecies("u");
  int downIdx                = tspecies.addSpecies("d");
  int massIdx                = tspecies.addAttribute("mass");
  tspecies(massIdx, upIdx)   = 1.0;
  tspecies(massIdx, downIdx) = 1.0;
  elec_.resetGroups();
  ptcl.addParticleSet(std::move(elec_uptr));

  // 6 up + 6 down electrons with 13 orbitals: covers excitation levels n = 0, 1, 2, 3, 4, 5, and 6 (> MaxSmallDet)
  const std::string wf_xml = R"(<wavefunction name="psi0" target="e">
    <sposet_collection type="free">
      <sposet name="spo-ud" size="13"/>
    </sposet_collection>
    <determinantset>
      <multideterminant optimize="no" spo_up="spo-ud" spo_dn="spo-ud" algorithm=")" +
      algorithm + R"(">
        <detlist size="10" type="DETS" nca="0" ncb="0" nea="6" neb="6" nstates="13" cutoff="1e-20">
          <ci id="CI_0" coeff=" 0.72" occ0="1111110000000" occ1="1111110000000"/>
          <ci id="CI_1" coeff="-0.25" occ0="1111101000000" occ1="1111110000000"/>
          <ci id="CI_2" coeff=" 0.19" occ0="1111001100000" occ1="1111101000000"/>
          <ci id="CI_3" coeff="-0.16" occ0="1110001110000" occ1="1111001100000"/>
          <ci id="CI_4" coeff=" 0.14" occ0="1100001111000" occ1="1110001110000"/>
          <ci id="CI_5" coeff="-0.12" occ0="1000001111100" occ1="1100001111000"/>
          <ci id="CI_6" coeff=" 0.11" occ0="0000001111110" occ1="1000001111100"/>
          <ci id="CI_7" coeff="-0.13" occ0="1111100000001" occ1="0000001111110"/>
          <ci id="CI_8" coeff=" 0.09" occ0="1101001010100" occ1="1010100101010"/>
          <ci id="CI_9" coeff="-0.08" occ0="0101010101010" occ1="0010101010110"/>
        </detlist>
      </multideterminant>
    </determinantset>
  </wavefunction>)";

  Libxml2Document doc;
  REQUIRE(doc.parseFromString(wf_xml));
  WaveFunctionFactory wf_factory(elec_, ptcl.getPool(), c);
  RuntimeOptions runtime_options;
  auto twf_ptr = wf_factory.buildTWF(doc.getRoot(), runtime_options);
  REQUIRE(twf_ptr != nullptr);
  auto& twf = *twf_ptr;

  ParticleSet elec_ref(elec_);
  auto twf_ref = twf.makeClone(elec_ref);

  auto evalLogComplex = [](TrialWaveFunction& wf, ParticleSet& p) {
    wf.evaluateLog(p);
    return LogValue(wf.getLogPsi(), wf.getPhase());
  };

  elec_.update();
  const LogValue log_init = evalLogComplex(twf, elec_);
  elec_ref.update();
  const LogValue log_ref_init = evalLogComplex(*twf_ref, elec_ref);
  CHECK(log_init == LogComplexApprox(log_ref_init));

#if defined(MIXED_PRECISION)
  const double eps = 5e-3;
  // High-order (6-fold) excitations with large CI weights amplify float rounding in adjoint gradient cancellation.
  const double grad_eps = (algorithm == "adjoint") ? 0.15 : eps;
#else
  const double eps      = 1e-5;
  const double grad_eps = 1e-5;
#endif

  auto checkGrad = [&](const GradType& a, const GradType& b) {
    for (int d = 0; d < OHMMS_DIM; ++d)
      CHECK(a[d] == ValueApprox(b[d]).epsilon(grad_eps));
  };

  auto checkLogMatchesRef = [&](const ParticleSet& p_cur, TrialWaveFunction& wf_cur) {
    elec_ref.R = p_cur.R;
    elec_ref.update();
    const LogValue log_ref = evalLogComplex(*twf_ref, elec_ref);
    CHECK(wf_cur.getLogPsi() == Approx(std::real(log_ref)).epsilon(eps));
    std::vector<RealType> lvals(wf_cur.size()), pvals(wf_cur.size());
    wf_cur.getLogs(lvals);
    wf_cur.getPhases(pvals);
    CHECK(LogValue(lvals[0], pvals[0]) == LogComplexApprox(log_ref).epsilon(eps));
    return log_ref;
  };

  SECTION("Multi-step pbyp reject/accept across both spin groups and NLPP evaluateRatios")
  {
    // Group 0 (up spin)
    twf.prepareGroup(elec_, 0);
    const GradType g1_before = twf.evalGrad(elec_, 1);
    checkGrad(g1_before, elec_ref.G[1]);

    // 1) Proposed calcRatio + rejectMove must have zero side effects
    {
      const PosType disp(0.14, -0.11, 0.08);
      elec_ref.R[1] = elec_.R[1] + disp;
      elec_ref.update();
      const LogValue log_moved = evalLogComplex(*twf_ref, elec_ref);
      const PsiValue exp_ratio = LogToValue<PsiValue>::convert(log_moved - log_init);

      elec_.makeMove(1, disp);
      const PsiValue r = twf.calcRatio(elec_, 1);
      CHECK(r == ValueApprox(exp_ratio).epsilon(eps));
      twf.rejectMove(1);
      elec_.rejectMove(1);

      checkGrad(twf.evalGrad(elec_, 1), g1_before);
    }

    // 2) Proposed calcRatioGrad + rejectMove must have zero side effects
    {
      const PosType disp(-0.09, 0.13, -0.07);
      elec_ref.R[1] = elec_.R[1] + disp;
      elec_ref.update();
      const LogValue log_moved = evalLogComplex(*twf_ref, elec_ref);
      const PsiValue exp_ratio = LogToValue<PsiValue>::convert(log_moved - log_init);

      elec_.makeMove(1, disp);
      GradType g_new;
      const PsiValue r = twf.calcRatioGrad(elec_, 1, g_new);
      CHECK(r == ValueApprox(exp_ratio).epsilon(eps));
      checkGrad(g_new, elec_ref.G[1]);
      twf.rejectMove(1);
      elec_.rejectMove(1);

      checkGrad(twf.evalGrad(elec_, 1), g1_before);
    }

    // 3) Sequential accepted moves in group 0: calcRatioGrad -> accept, calcRatio -> accept, reject -> calcRatioGrad -> accept
    LogValue cur_log = log_init;
    {
      const PosType disp(0.11, 0.07, -0.12);
      elec_ref.R    = elec_.R;
      elec_ref.R[0] = elec_.R[0] + disp;
      elec_ref.update();
      const LogValue log_moved = evalLogComplex(*twf_ref, elec_ref);
      const PsiValue exp_ratio = LogToValue<PsiValue>::convert(log_moved - cur_log);

      elec_.makeMove(0, disp);
      GradType g_new;
      const PsiValue r = twf.calcRatioGrad(elec_, 0, g_new);
      CHECK(r == ValueApprox(exp_ratio).epsilon(eps));
      checkGrad(g_new, elec_ref.G[0]);
      twf.acceptMove(elec_, 0);
      elec_.acceptMove(0);
      cur_log = checkLogMatchesRef(elec_, twf);
      checkGrad(twf.evalGrad(elec_, 0), elec_ref.G[0]);
    }
    {
      const PosType disp(-0.08, 0.15, 0.06);
      elec_ref.R    = elec_.R;
      elec_ref.R[3] = elec_.R[3] + disp;
      elec_ref.update();
      const LogValue log_moved = evalLogComplex(*twf_ref, elec_ref);
      const PsiValue exp_ratio = LogToValue<PsiValue>::convert(log_moved - cur_log);

      elec_.makeMove(3, disp);
      const PsiValue r = twf.calcRatio(elec_, 3);
      CHECK(r == ValueApprox(exp_ratio).epsilon(eps));
      twf.acceptMove(elec_, 3);
      elec_.acceptMove(3);
      cur_log = checkLogMatchesRef(elec_, twf);
      // After a ratio-only acceptMove, dpsiM[3] is not updated, so verify evalGrad on another electron (4)
      checkGrad(twf.evalGrad(elec_, 4), elec_ref.G[4]);
    }
    {
      // Reject then accept on electron 5
      elec_.makeMove(5, PosType(0.05, -0.04, 0.09));
      GradType g_rej;
      twf.calcRatioGrad(elec_, 5, g_rej);
      twf.rejectMove(5);
      elec_.rejectMove(5);

      const PosType disp(-0.12, -0.06, 0.10);
      elec_ref.R    = elec_.R;
      elec_ref.R[5] = elec_.R[5] + disp;
      elec_ref.update();
      const LogValue log_moved = evalLogComplex(*twf_ref, elec_ref);
      const PsiValue exp_ratio = LogToValue<PsiValue>::convert(log_moved - cur_log);

      elec_.makeMove(5, disp);
      GradType g_new;
      const PsiValue r = twf.calcRatioGrad(elec_, 5, g_new);
      CHECK(r == ValueApprox(exp_ratio).epsilon(eps));
      checkGrad(g_new, elec_ref.G[5]);
      twf.acceptMove(elec_, 5);
      elec_.acceptMove(5);
      cur_log = checkLogMatchesRef(elec_, twf);
      checkGrad(twf.evalGrad(elec_, 5), elec_ref.G[5]);
    }

    // 4) Switch to group 1 (down spin) without calling evaluateLog
    twf.prepareGroup(elec_, 1);
    checkGrad(twf.evalGrad(elec_, 6), elec_ref.G[6]);

    {
      const PosType disp(0.09, -0.13, 0.05);
      elec_ref.R    = elec_.R;
      elec_ref.R[6] = elec_.R[6] + disp;
      elec_ref.update();
      const LogValue log_moved = evalLogComplex(*twf_ref, elec_ref);
      const PsiValue exp_ratio = LogToValue<PsiValue>::convert(log_moved - cur_log);

      elec_.makeMove(6, disp);
      GradType g_new;
      const PsiValue r = twf.calcRatioGrad(elec_, 6, g_new);
      CHECK(r == ValueApprox(exp_ratio).epsilon(eps));
      checkGrad(g_new, elec_ref.G[6]);
      twf.acceptMove(elec_, 6);
      elec_.acceptMove(6);
      cur_log = checkLogMatchesRef(elec_, twf);
      checkGrad(twf.evalGrad(elec_, 6), elec_ref.G[6]);
    }
    {
      const PosType disp(-0.07, 0.08, -0.11);
      elec_ref.R     = elec_.R;
      elec_ref.R[11] = elec_.R[11] + disp;
      elec_ref.update();
      const LogValue log_moved = evalLogComplex(*twf_ref, elec_ref);
      const PsiValue exp_ratio = LogToValue<PsiValue>::convert(log_moved - cur_log);

      elec_.makeMove(11, disp);
      const PsiValue r = twf.calcRatio(elec_, 11);
      CHECK(r == ValueApprox(exp_ratio).epsilon(eps));
      twf.acceptMove(elec_, 11);
      elec_.acceptMove(11);
      cur_log = checkLogMatchesRef(elec_, twf);
      // Verify evalGrad on another down-spin electron (10) after ratio-only acceptMove on electron 11
      checkGrad(twf.evalGrad(elec_, 10), elec_ref.G[10]);
    }

    // Switch back to group 0 and check evalGrad
    twf.prepareGroup(elec_, 0);
    checkGrad(twf.evalGrad(elec_, 2), elec_ref.G[2]);

    // 5) NLPP evaluateRatios after accepted moves (both up and down electrons)
    for (int ref_ptcl : {2, 8})
    {
      VirtualParticleSet VP(elec_);
      std::vector<PosType> vdispls = {PosType(0.15, -0.1, 0.05), PosType(-0.12, 0.08, 0.14), PosType(0.04, 0.11, -0.09)};
      std::vector<ValueType> vratios(vdispls.size());
      VP.makeMoves(elec_, ref_ptcl, vdispls);
      twf.evaluateRatios(VP, vratios);

      for (size_t q = 0; q < vdispls.size(); ++q)
      {
        elec_ref.R           = elec_.R;
        elec_ref.R[ref_ptcl] = elec_.R[ref_ptcl] + vdispls[q];
        elec_ref.update();
        const LogValue log_q = evalLogComplex(*twf_ref, elec_ref);
        const PsiValue exp_r = LogToValue<PsiValue>::convert(log_q - cur_log);
        CHECK(vratios[q] == ValueApprox(exp_r).epsilon(eps));
      }
    }
  }

  SECTION("Buffer registerData, updateBuffer, copyFromBuffer round-trip")
  {
    WaveFunctionComponent::WFBufferType buf;
    twf.registerData(elec_, buf);
    buf.allocate();
    buf.rewind();
    twf.updateBuffer(elec_, buf, true);
    const LogValue log_buf(twf.getLogPsi(), twf.getPhase());
    CHECK(log_buf == LogComplexApprox(log_init).epsilon(eps));

    twf.prepareGroup(elec_, 0);
    const GradType g0_saved = twf.evalGrad(elec_, 0);
    const PosType saved_r0  = elec_.R[0];

    // Perturb via accepted move
    elec_.makeMove(0, PosType(0.22, -0.18, 0.13));
    twf.calcRatio(elec_, 0);
    twf.acceptMove(elec_, 0);
    elec_.acceptMove(0);
    REQUIRE(std::abs(twf.getLogPsi() - std::real(log_buf)) > 1e-3);

    // Restore via copyFromBuffer
    elec_.R[0] = saved_r0;
    elec_.update();
    buf.rewind();
    twf.copyFromBuffer(elec_, buf);
    CHECK(std::complex<double>(twf.getLogPsi(), twf.getPhase()) == LogComplexApprox(log_buf).epsilon(eps));

    twf.prepareGroup(elec_, 0);
    checkGrad(twf.evalGrad(elec_, 0), g0_saved);

    // Verify subsequent calcRatioGrad matches fresh evaluateLog
    const PosType disp(0.08, -0.05, 0.07);
    elec_ref.R    = elec_.R;
    elec_ref.R[0] = elec_.R[0] + disp;
    elec_ref.update();
    const LogValue log_moved = evalLogComplex(*twf_ref, elec_ref);
    const PsiValue exp_ratio = LogToValue<PsiValue>::convert(log_moved - log_buf);

    elec_.makeMove(0, disp);
    GradType g_new;
    const PsiValue r = twf.calcRatioGrad(elec_, 0, g_new);
    CHECK(r == ValueApprox(exp_ratio).epsilon(eps));
    checkGrad(g_new, elec_ref.G[0]);
    twf.rejectMove(0);
    elec_.rejectMove(0);
  }

  SECTION("Batched mw_evaluateRatios matches single-walker evaluateRatios")
  {
    ParticleSet elec_w1(elec_);
    elec_w1.R[0] += PosType(0.15, -0.1, 0.08);
    elec_w1.update();
    auto twf_w1 = twf.makeClone(elec_w1);

    ResourceCollection pset_res("test_msd_pset_res");
    ResourceCollection twf_res("test_msd_twf_res");
    elec_.createResource(pset_res);
    twf.createResource(twf_res);

    RefVectorWithLeader<ParticleSet> p_list(elec_, {elec_, elec_w1});
    RefVectorWithLeader<TrialWaveFunction> wf_list(twf, {twf, *twf_w1});
    ResourceCollectionTeamLock<ParticleSet> mw_pset_lock(pset_res, p_list);
    ResourceCollectionTeamLock<TrialWaveFunction> mw_twf_lock(twf_res, wf_list);

    ParticleSet::mw_update(p_list);
    TrialWaveFunction::mw_evaluateLog(wf_list, p_list);

    VirtualParticleSet vp0(elec_), vp1(elec_w1);
    std::vector<PosType> displs0 = {PosType(0.1, -0.05, 0.07), PosType(-0.08, 0.12, -0.04)};
    std::vector<PosType> displs1 = {PosType(-0.06, 0.09, 0.11), PosType(0.13, -0.07, 0.05)};
    vp0.makeMoves(elec_, 1, displs0);
    vp1.makeMoves(elec_w1, 1, displs1);

    std::vector<ValueType> ref_r0(2), ref_r1(2);
    twf.evaluateRatios(vp0, ref_r0);
    twf_w1->evaluateRatios(vp1, ref_r1);

    std::vector<ValueType> mw_r0(2), mw_r1(2);
    RefVectorWithLeader<const VirtualParticleSet> vp_list(vp0, {vp0, vp1});
    RefVector<std::vector<ValueType>> ratios_list{mw_r0, mw_r1};
    TrialWaveFunction::mw_evaluateRatios(wf_list, vp_list, ratios_list);

    for (int q = 0; q < 2; ++q)
    {
      CHECK(mw_r0[q] == ValueApprox(ref_r0[q]).epsilon(eps));
      CHECK(mw_r1[q] == ValueApprox(ref_r1[q]).epsilon(eps));
    }
  }
}
} // namespace

TEST_CASE("LiH multi Slater dets adjoint", "[wavefunction]")
{
  const char* spo_xml_string = R"(<wavefunction name="psi0" target="e">
    <sposet_collection type="MolecularOrbital" name="LCAOBSet" source="ion0" cuspCorrection="no" href="LiH.orbs.h5">
      <basisset name="LCAOBSet" key="GTO" transform="yes">
        <grid type="log" ri="1.e-6" rf="1.e2" npts="1001"/>
      </basisset>
      <sposet basisset="LCAOBSet" name="spo-up" size="85">
        <occupation mode="ground"/>
        <coefficient size="85" spindataset="0"/>
      </sposet>
      <sposet basisset="LCAOBSet" name="spo-dn" size="85">
        <occupation mode="ground"/>
        <coefficient size="85" spindataset="0"/>
      </sposet>
    </sposet_collection>
    <determinantset>
      <multideterminant optimize="yes" spo_up="spo-up" spo_dn="spo-dn" algorithm="adjoint">
        <detlist size="1487" type="DETS" cutoff="1e-20" href="LiH.orbs.h5"/>
      </multideterminant>
    </determinantset>
  </wavefunction>)";
  test_LiH_msd(spo_xml_string, "spo-up", 85, 105, true, true);
}

TEST_CASE("MultiSlaterDet high-excitation pbyp, buffer, and mw_evaluateRatios", "[wavefunction]")
{
  SECTION("table_method") { test_high_excitation_msd("table_method"); }
  SECTION("precomputed_table_method") { test_high_excitation_msd("precomputed_table_method"); }
  SECTION("adjoint") { test_high_excitation_msd("adjoint"); }
}

TEST_CASE("MultiSlaterDetAdjoint direct", "[wavefunction]")
{
  SimulationCell simulation_cell;
  ParticleSet elec(simulation_cell);
  elec.setName("e");
  elec.create({3, 3});
  elec.R[0] = {0.4, 0.7, 1.1};
  elec.R[1] = {1.8, 0.3, 2.5};
  elec.R[2] = {3.2, 1.9, 0.6};
  elec.R[3] = {0.9, 1.5, 2.2};
  elec.R[4] = {2.6, 0.8, 3.9};
  elec.R[5] = {4.1, 2.1, 0.4};
  SpeciesSet& tspecies       = elec.getSpeciesSet();
  int upIdx                  = tspecies.addSpecies("u");
  int downIdx                = tspecies.addSpecies("d");
  int massIdx                = tspecies.addAttribute("mass");
  tspecies(massIdx, upIdx)   = 1.0;
  tspecies(massIdx, downIdx) = 1.0;
  elec.resetGroups();
  elec.update();

  std::vector<PosType> kpts = {
      {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0},
      {0.0, 0.0, 1.0}, {1.0, 1.0, 0.0}, {1.0, 0.0, 1.0},
      {0.0, 1.0, 1.0},
  };

  std::vector<ci_configuration2> up_cfgs(4), dn_cfgs(4);
  up_cfgs[0].occup = {0, 1, 2};
  up_cfgs[1].occup = {0, 1, 3};
  up_cfgs[2].occup = {0, 3, 4};
  up_cfgs[3].occup = {3, 4, 5};
  dn_cfgs[0].occup = {0, 1, 2};
  dn_cfgs[1].occup = {0, 1, 4};
  dn_cfgs[2].occup = {0, 4, 5};
  dn_cfgs[3].occup = {4, 5, 6};

  auto C_ptr              = std::make_shared<std::vector<ValueType>>(std::initializer_list<ValueType>{
      ValueType(0.72), ValueType(-0.25), ValueType(0.19), ValueType(-0.14), ValueType(0.11)});
  std::vector<size_t> C2u = {0, 1, 2, 3, 2};
  std::vector<size_t> C2d = {0, 0, 1, 2, 3};

  auto C2nodes_sorted = std::make_shared<std::vector<std::vector<size_t>>>(2);
  std::vector<std::unique_ptr<MultiDiracDeterminantAdjoint>> dets;
  dets.emplace_back(
      std::make_unique<MultiDiracDeterminantAdjoint>(std::make_unique<FreeOrbital>("spo_u", kpts), false, 0, 3));
  dets.emplace_back(
      std::make_unique<MultiDiracDeterminantAdjoint>(std::make_unique<FreeOrbital>("spo_d", kpts), false, 3, 3));
  dets[0]->createDetData(0, up_cfgs, C2u, (*C2nodes_sorted)[0]);
  dets[1]->createDetData(0, dn_cfgs, C2d, (*C2nodes_sorted)[1]);

  MultiSlaterDetAdjoint msd(elec, std::move(dets));
  msd.initialize(C2nodes_sorted, C_ptr);

  ParticleSet elec_ref(elec);
  auto msd_ref_base = msd.makeClone(elec_ref);
  auto& msd_ref     = *msd_ref_base;

  ParticleSet::ParticleGradient G(6), G_ref(6);
  ParticleSet::ParticleLaplacian L(6), L_ref(6);
  const LogValue log_init = msd.evaluateLog(elec, G, L);
  const LogValue log_ref  = msd_ref.evaluateLog(elec_ref, G_ref, L_ref);

#if defined(MIXED_PRECISION)
  const double eps = 5e-3;
#else
  const double eps = 1e-6;
#endif
  CHECK(log_init == LogComplexApprox(log_ref).epsilon(eps));

  // Proposed move + restore in group 0
  msd.prepareGroup(elec, 0);
  const GradType g1_old = msd.evalGrad(elec, 1);
  for (int d = 0; d < OHMMS_DIM; ++d)
    CHECK(g1_old[d] == ValueApprox(G[1][d]).epsilon(eps));

  const PosType disp0(0.11, -0.08, 0.06);
  elec_ref.R[1] = elec.R[1] + disp0;
  elec_ref.update();
  G_ref = 0;
  L_ref = 0;
  const LogValue log_m0  = msd_ref.evaluateLog(elec_ref, G_ref, L_ref);
  const PsiValue exp_r0  = LogToValue<PsiValue>::convert(log_m0 - log_init);

  elec.makeMove(1, disp0);
  CHECK(msd.ratio(elec, 1) == ValueApprox(exp_r0).epsilon(eps));
  GradType g1_new(0);
  CHECK(msd.ratioGrad(elec, 1, g1_new) == ValueApprox(exp_r0).epsilon(eps));
  for (int d = 0; d < OHMMS_DIM; ++d)
    CHECK(g1_new[d] == ValueApprox(G_ref[1][d]).epsilon(eps));
  msd.restore(1);
  elec.rejectMove(1);
  for (int d = 0; d < OHMMS_DIM; ++d)
    CHECK(msd.evalGrad(elec, 1)[d] == ValueApprox(g1_old[d]).epsilon(eps));

  // Accept move in group 0, then move and accept in group 1
  elec.makeMove(1, disp0);
  g1_new = 0;
  msd.ratioGrad(elec, 1, g1_new);
  msd.acceptMove(elec, 1);
  elec.acceptMove(1);
  CHECK(msd.get_log_value() == LogComplexApprox(log_m0).epsilon(eps));

  msd.prepareGroup(elec, 1);
  const PosType disp1(-0.07, 0.12, -0.05);
  elec_ref.R[4] = elec.R[4] + disp1;
  elec_ref.update();
  G_ref = 0;
  L_ref = 0;
  const LogValue log_m1 = msd_ref.evaluateLog(elec_ref, G_ref, L_ref);
  const PsiValue exp_r1 = LogToValue<PsiValue>::convert(log_m1 - log_m0);

  elec.makeMove(4, disp1);
  GradType g4_new(0);
  CHECK(msd.ratioGrad(elec, 4, g4_new) == ValueApprox(exp_r1).epsilon(eps));
  for (int d = 0; d < OHMMS_DIM; ++d)
    CHECK(g4_new[d] == ValueApprox(G_ref[4][d]).epsilon(eps));
  msd.acceptMove(elec, 4);
  elec.acceptMove(4);
  CHECK(msd.get_log_value() == LogComplexApprox(log_m1).epsilon(eps));

  // NLPP evaluateRatios + buffer round-trip
  VirtualParticleSet VP(elec);
  std::vector<PosType> vp_displs = {PosType(0.09, -0.06, 0.04)};
  VP.makeMoves(elec, 4, vp_displs);
  std::vector<ValueType> vp_ratios(1);
  msd.evaluateRatios(VP, vp_ratios);
  elec_ref.R[4] = elec.R[4] + vp_displs[0];
  elec_ref.update();
  G_ref = 0;
  L_ref = 0;
  const LogValue log_vp = msd_ref.evaluateLog(elec_ref, G_ref, L_ref);
  const PsiValue exp_vp = LogToValue<PsiValue>::convert(log_vp - log_m1);
  CHECK(vp_ratios[0] == ValueApprox(static_cast<ValueType>(exp_vp)).epsilon(eps));

  WaveFunctionComponent::WFBufferType buf;
  msd.registerData(elec, buf);
  buf.allocate();
  buf.rewind();
  elec.G = 0;
  elec.L = 0;
  msd.updateBuffer(elec, buf, false);
  buf.rewind();
  auto msd_buf = msd.makeClone(elec);
  msd_buf->copyFromBuffer(elec, buf);
  CHECK(msd_buf->get_log_value() == LogComplexApprox(log_m1).epsilon(eps));
}
} // namespace qmcplusplus

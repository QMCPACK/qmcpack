//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2020 QMCPACK developers.
//
// File developed by: Mark Dewing, markdewing@gmail.com, University of Illinois at Urbana-Champaign
//                    Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Mark Dewing, markdewing@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_test_macros.hpp>
#include "Utilities/for_testing/Catch2Approx.h"

#include "OhmmsData/Libxml2Doc.h"
#include "Particle/ParticleSet.h"
#include "Particle/ParticleSetPool.h"
#include "Particle/VirtualParticleSet.h"
#include "QMCWaveFunctions/TrialWaveFunction.h"
#include "QMCHamiltonians/NLPPJob.h"
#include "BsplineFactory/EinsplineSetBuilder.h"
#include "QMCWaveFunctions/Fermion/DiracDeterminant.h"
#include "QMCWaveFunctions/Fermion/SlaterDet.h"
#include "QMCWaveFunctions/Jastrow/RadialJastrowBuilder.h"
#include "TWFGrads.hpp"
#include "Utilities/RuntimeOptions.h"
#include <ResourceCollection.h>
#include <MinimalParticlePool.h>
#include <MinimalWaveFunctionPool.h>
#include "Utilities/ProjectData.h"

namespace qmcplusplus
{
#if defined(ENABLE_CUDA)
using DiracDet = DiracDeterminant<PlatformKind::CUDA, QMCTraits::ValueType, QMCTraits::QTFull::ValueType>;
#elif defined(ENABLE_SYCL)
using DiracDet = DiracDeterminant<PlatformKind::SYCL, QMCTraits::ValueType, QMCTraits::QTFull::ValueType>;
#else
using DiracDet = DiracDeterminant<>;
#endif

using LogValue  = TrialWaveFunction::LogValue;
using PsiValue  = TrialWaveFunction::PsiValue;
using GradType  = TrialWaveFunction::GradType;
using PosType   = QMCTraits::PosType;
using RealType  = QMCTraits::RealType;
using ValueType = QMCTraits::ValueType;

TEST_CASE("TrialWaveFunction_diamondC_1x1x1", "[wavefunction]")
{
  Communicate& c(*OHMMS::Controller);

#if defined(ENABLE_OFFLOAD)
  const DynamicCoordinateKind kind_selected = DynamicCoordinateKind::DC_POS_OFFLOAD;
#else
  const DynamicCoordinateKind kind_selected = DynamicCoordinateKind::DC_POS;
#endif
  // diamondC_1x1x1
  Lattice lattice;
  lattice.R         = {3.37316115, 3.37316115, 0.0, 0.0, 3.37316115, 3.37316115, 3.37316115, 0.0, 3.37316115};
  lattice.BoxBConds = {1, 1, 1};
  lattice.reset();

  ParticleSetPool ptcl = ParticleSetPool(c);
  ptcl.createSimulationCellByLattice(lattice);
  auto ions_uptr = std::make_unique<ParticleSet>(ptcl.getSimulationCell(), kind_selected);
  auto elec_uptr = std::make_unique<ParticleSet>(ptcl.getSimulationCell(), kind_selected);
  ParticleSet& ions_(*ions_uptr);
  ParticleSet& elec_(*elec_uptr);

  ions_.setName("ion");
  ptcl.addParticleSet(std::move(ions_uptr));
  ions_.create({2});
  ions_.R[0] = {0.0, 0.0, 0.0};
  ions_.R[1] = {1.68658058, 1.68658058, 1.68658058};
  ions_.update();


  elec_.setName("elec");
  ptcl.addParticleSet(std::move(elec_uptr));
  elec_.create({2, 2});
  elec_.R[0] = {0.0, 0.0, 0.0};
  elec_.R[1] = {0.0, 1.0, 1.0};
  elec_.R[2] = {1.0, 1.0, 0.0};
  elec_.R[3] = {1.0, 0.0, 1.0};

  SpeciesSet& tspecies         = elec_.getSpeciesSet();
  int upIdx                    = tspecies.addSpecies("u");
  int downIdx                  = tspecies.addSpecies("d");
  int chargeIdx                = tspecies.addAttribute("charge");
  tspecies(chargeIdx, upIdx)   = -1;
  tspecies(chargeIdx, downIdx) = -1;

  elec_.addTable(ions_);
  elec_.resetGroups();
  elec_.createSK(); // needed by AoS J2 for ChiesaKEcorrection

  // make a ParticleSet Clone
  ParticleSet elec_clone(elec_);

  //diamondC_1x1x1
  const char* spo_xml = R"(
<sposet_collection type="einspline" href="diamondC_1x1x1.pwscf.h5" tilematrix="1 0 0 0 1 0 0 0 1" twistnum="0" source="ion" meshfactor="1.0" precision="float">
  <sposet name="updet" size="2"/>
</sposet_collection>
)";

  Libxml2Document doc;
  REQUIRE(doc.parseFromString(spo_xml));

  xmlNodePtr spo_root = doc.getRoot();
  xmlNodePtr ein1     = xmlFirstElementChild(spo_root);

  EinsplineSetBuilder einSet(elec_, ptcl.getPool(), c, spo_root);
  auto spo = einSet.createSPOSetFromXML(ein1);
  REQUIRE(spo != nullptr);

  std::vector<std::unique_ptr<DiracDeterminantBase>> dets;
  dets.push_back(std::make_unique<DiracDet>(*spo, 0, 2));
  dets.push_back(std::make_unique<DiracDet>(*spo, 2, 4));

  std::vector<std::unique_ptr<SPOSet>> unique_sposets;
  unique_sposets.emplace_back(std::move(spo));
  auto slater_det = std::make_unique<SlaterDet>(elec_, std::move(unique_sposets), std::move(dets));

  RuntimeOptions runtime_options;
  TrialWaveFunction psi(runtime_options);
  psi.addComponent(std::move(slater_det));

  const char* jas_input = R"(<tmp>
<jastrow name="J2" type="Two-Body" function="Bspline" print="yes">
   <correlation size="10" speciesA="u" speciesB="u">
      <coefficients id="uu" type="Array"> 0.02904699284 -0.1004179 -0.1752703883 -0.2232576505 -0.2728029201 -0.3253286875 -0.3624525145 -0.3958223107 -0.4268582166 -0.4394531176</coefficients>
   </correlation>
</jastrow>
</tmp>
)";
  Libxml2Document doc_jas;
  REQUIRE(doc.parseFromString(jas_input));

  xmlNodePtr jas_root = doc.getRoot();
  xmlNodePtr jas1     = xmlFirstElementChild(jas_root);

  RadialJastrowBuilder jb(c, elec_);
  psi.addComponent(jb.buildComponent(jas1));

  // should not find MSD
  CHECK(psi.findMSD().empty());

  // initialize distance tables.
  elec_.update();
  double logpsi = psi.evaluateLog(elec_);

  //app_log() << "debug before YYY " << std::setprecision(16) << psi.getLogPsi() << " " << psi.getPhase()<< std::endl;
#if defined(QMC_COMPLEX)
  CHECK(logpsi == Approx(-0.1201465271523596));
#else
  CHECK(logpsi == Approx(-1.471840358291562));
#endif

  // make a TrialWaveFunction Clone
  std::unique_ptr<TrialWaveFunction> psi_clone(psi.makeClone(elec_clone));

  elec_clone.update();
  double logpsi_clone = psi_clone->evaluateLog(elec_clone);
#if defined(QMC_COMPLEX)
  CHECK(logpsi_clone == Approx(-0.1201465271523596));
#else
  CHECK(logpsi_clone == Approx(-1.471840358291562));
#endif

  const int moved_elec_id = 0;
  PosType delta(0.1, 0.1, 0.2);

  elec_.makeMove(moved_elec_id, delta);

  ValueType r_all_val       = psi.calcRatio(elec_, moved_elec_id);
  ValueType r_fermionic_val = psi.calcRatio(elec_, moved_elec_id, TrialWaveFunction::ComputeType::FERMIONIC);
  ValueType r_bosonic_val   = psi.calcRatio(elec_, moved_elec_id, TrialWaveFunction::ComputeType::NONFERMIONIC);

  //app_log() << "debug YYY " << std::setprecision(16) << r_all_val << std::endl;
  //app_log() << "debug YYY " << std::setprecision(16) << r_fermionic_val << std::endl;
  //app_log() << "debug YYY " << std::setprecision(16) << r_bosonic_val << std::endl;
#if defined(QMC_COMPLEX)
  CHECK(r_all_val == ComplexApprox(ValueType(1.653821746120792, 0.5484992491019633)));
  CHECK(r_fermionic_val == ComplexApprox(ValueType(1.804065087219802, 0.598328295048828)));
#else
  CHECK(r_all_val == Approx(2.305591774210242));
  CHECK(r_fermionic_val == ValueApprox(2.515045914101833));
#endif
  CHECK(r_bosonic_val == ValueApprox(0.9167195562048454));

  psi.acceptMove(elec_, moved_elec_id);
  elec_.acceptMove(moved_elec_id);
#if defined(QMC_COMPLEX)
  CHECK(psi.getLogPsi() == Approx(0.4351202455204972));
#else
  CHECK(psi.getLogPsi() == Approx(-0.63650297977845492));
#endif

  elec_.update(true);
  psi.evaluateLog(elec_);
#if defined(QMC_COMPLEX)
  CHECK(psi.getLogPsi() == Approx(0.4351202455204972));
#else
  CHECK(psi.getLogPsi() == Approx(-0.63650297977845492));
#endif

  const auto opt_obj_refs = psi.extractOptimizableObjectRefs();
  REQUIRE(opt_obj_refs.size() == 1);

  // testing batched interfaces
  ResourceCollection pset_res("test_pset_res");
  ResourceCollection twf_res("test_twf_res");

  elec_.createResource(pset_res);
  psi.createResource(twf_res);

  //Temporary as switch to std::reference_wrapper proceeds
  // testing batched interfaces
  RefVectorWithLeader<ParticleSet> p_ref_list(elec_, {elec_, elec_clone});
  RefVectorWithLeader<TrialWaveFunction> wf_ref_list(psi, {psi, *psi_clone});

  ResourceCollectionTeamLock<ParticleSet> mw_pset_lock(pset_res, p_ref_list);
  ResourceCollectionTeamLock<TrialWaveFunction> mw_twf_lock(twf_res, wf_ref_list);

  ParticleSet::mw_update(p_ref_list);
  TrialWaveFunction::mw_evaluateLog(wf_ref_list, p_ref_list);
#if defined(QMC_COMPLEX)
  REQUIRE(std::complex<RealType>(wf_ref_list[0].getLogPsi(), wf_ref_list[0].getPhase()) ==
          LogComplexApprox(std::complex<RealType>(0.4351202455204972, 6.665972664860828)));
  REQUIRE(std::complex<RealType>(wf_ref_list[1].getLogPsi(), wf_ref_list[1].getPhase()) ==
          LogComplexApprox(std::complex<RealType>(-0.1201465271523596, 6.345732826640545)));
#else
  REQUIRE(std::complex<RealType>(wf_ref_list[0].getLogPsi(), wf_ref_list[0].getPhase()) ==
          LogComplexApprox(std::complex<RealType>(-0.6365029797784554, 3.141592653589793)));
  REQUIRE(std::complex<RealType>(wf_ref_list[1].getLogPsi(), wf_ref_list[1].getPhase()) ==
          LogComplexApprox(std::complex<RealType>(-1.471840358291562, 3.141592653589793)));
#endif

  TWFGrads<CoordsType::POS> grad_old(2);

  grad_old.grads_positions[0] = wf_ref_list[0].evalGrad(p_ref_list[0], moved_elec_id);
  grad_old.grads_positions[1] = wf_ref_list[1].evalGrad(p_ref_list[1], moved_elec_id);

  app_log() << "evalGrad " << std::setprecision(14) << grad_old.grads_positions[0][0] << " "
            << grad_old.grads_positions[0][1] << " " << grad_old.grads_positions[0][2] << " "
            << grad_old.grads_positions[1][0] << " " << grad_old.grads_positions[1][1] << " "
            << grad_old.grads_positions[1][2] << std::endl;

  TrialWaveFunction::mw_evalGrad(wf_ref_list, p_ref_list, moved_elec_id, grad_old);
#if defined(QMC_COMPLEX)
  CHECK(grad_old.grads_positions[0][0] == ComplexApprox(ValueType(18.817970466022, -6.5837500306076)));
  CHECK(grad_old.grads_positions[0][1] == ComplexApprox(ValueType(-22.840838391977, 3.9963373883645)));
  CHECK(grad_old.grads_positions[0][2] == ComplexApprox(ValueType(3.8805320617146, 1.5825508129169)));
  CHECK(grad_old.grads_positions[1][0] == ComplexApprox(ValueType(47.387717528888, -8.7703065253151e-06)));
  CHECK(grad_old.grads_positions[1][1] == ComplexApprox(ValueType(-54.671696901113, -7.3126138879524)));
  CHECK(grad_old.grads_positions[1][2] == ComplexApprox(ValueType(6.6288917088321, 7.3126230586018)));
#else
  CHECK(grad_old.grads_positions[0][0] == Approx(14.77249702264));
  CHECK(grad_old.grads_positions[0][1] == Approx(-20.385235323777));
  CHECK(grad_old.grads_positions[0][2] == Approx(4.8529516184558));
  CHECK(grad_old.grads_positions[1][0] == Approx(47.38770710732));
  CHECK(grad_old.grads_positions[1][1] == Approx(-63.361119579044));
  CHECK(grad_old.grads_positions[1][2] == Approx(15.318325284049));
#endif

  PosType delta_sign_changed(0.1, 0.1, -0.2);

  std::vector<PosType> displs{delta_sign_changed, delta_sign_changed};
  ParticleSet::mw_makeMove(p_ref_list, moved_elec_id, displs);

  if (kind_selected != DynamicCoordinateKind::DC_POS_OFFLOAD)
  {
    ValueType r_0 = wf_ref_list[0].calcRatio(p_ref_list[0], moved_elec_id);
    GradType grad_temp;
    ValueType r_1 = wf_ref_list[1].calcRatioGrad(p_ref_list[1], moved_elec_id, grad_temp);
#if defined(QMC_COMPLEX)
    CHECK(r_0 == ComplexApprox(ValueType(-0.045474407700114, -0.59956233350555)));
    CHECK(r_1 == ComplexApprox(ValueType(-0.44602867091608, -1.8105588403509)));
    CHECK(grad_temp[0] == ComplexApprox(ValueType(-6.6139971152489, 22.82304260002)));
    CHECK(grad_temp[1] == ComplexApprox(ValueType(8.3367501707711, -23.362154838104)));
    CHECK(grad_temp[2] == ComplexApprox(ValueType(-2.6347597529645, 0.67383144279783)));
#else
    CHECK(r_0 == Approx(-0.4138835449));
    CHECK(r_1 == Approx(-2.5974770159));
    CHECK(grad_temp[0] == Approx(-17.865723259764));
    CHECK(grad_temp[1] == Approx(19.854257889369));
    CHECK(grad_temp[2] == Approx(-2.9669578650441));
#endif
  }

  PosType delta_zero(0, 0, 0);
  displs = {delta_zero, delta};
  ParticleSet::mw_makeMove(p_ref_list, moved_elec_id, displs);

  std::vector<PsiValue> ratios(2);
  TrialWaveFunction::mw_calcRatio(wf_ref_list, p_ref_list, moved_elec_id, ratios);
  app_log() << "calcRatio " << std::setprecision(14) << ratios[0] << " " << ratios[1] << std::endl;
#if defined(QMC_COMPLEX)
  CHECK(ratios[0] == ComplexApprox(PsiValue(1, 0)));
  CHECK(ratios[1] == ComplexApprox(PsiValue(1.6538214581548, 0.54849918598717)));
#else
  CHECK(ratios[0] == Approx(1));
  CHECK(ratios[1] == Approx(2.3055913093424));
#endif

  std::fill(ratios.begin(), ratios.end(), 0);
  TWFGrads<CoordsType::POS> grad_new(2);

  if (kind_selected != DynamicCoordinateKind::DC_POS_OFFLOAD)
  {
    ratios[0] = wf_ref_list[0].calcRatioGrad(p_ref_list[0], moved_elec_id, grad_new.grads_positions[0]);
    ratios[1] = wf_ref_list[1].calcRatioGrad(p_ref_list[1], moved_elec_id, grad_new.grads_positions[1]);

    app_log() << "calcRatioGrad " << std::setprecision(14) << ratios[0] << " " << ratios[1] << std::endl
              << grad_new.grads_positions[0][0] << " " << grad_new.grads_positions[0][1] << " "
              << grad_new.grads_positions[0][2] << " " << grad_new.grads_positions[1][0] << " "
              << grad_new.grads_positions[1][1] << " " << grad_new.grads_positions[1][2] << std::endl;
  }
  //Temporary as switch to std::reference_wrapper proceeds
  // testing batched interfaces

  TrialWaveFunction::mw_calcRatioGrad(wf_ref_list, p_ref_list, moved_elec_id, ratios, grad_new);
#if defined(QMC_COMPLEX)
  CHECK(ratios[0] == ComplexApprox(ValueType(1, 0)));
  CHECK(grad_new.grads_positions[0][0] == ComplexApprox(ValueType(18.817970466022, -6.5837500306076)));
  CHECK(grad_new.grads_positions[0][1] == ComplexApprox(ValueType(-22.840838391977, 3.9963373883645)));
  CHECK(grad_new.grads_positions[0][2] == ComplexApprox(ValueType(3.8805320617146, 1.5825508129169)));
  CHECK(ratios[1] == ComplexApprox(ValueType(1.6538214581548, 0.54849918598717)));
  CHECK(grad_new.grads_positions[1][0] == ComplexApprox(ValueType(18.817970466022, -6.5837500306076)));
  CHECK(grad_new.grads_positions[1][1] == ComplexApprox(ValueType(-22.840838391977, 3.9963373883645)));
  CHECK(grad_new.grads_positions[1][2] == ComplexApprox(ValueType(3.8805320617146, 1.5825508129169)));
#else
  CHECK(ratios[0] == Approx(1));
  CHECK(grad_new.grads_positions[0][0] == Approx(14.77249702264));
  CHECK(grad_new.grads_positions[0][1] == Approx(-20.385235323777));
  CHECK(grad_new.grads_positions[0][2] == Approx(4.8529516184558));
  CHECK(ratios[1] == Approx(2.3055913093424));
  CHECK(grad_new.grads_positions[1][0] == Approx(14.77249702264));
  CHECK(grad_new.grads_positions[1][1] == Approx(-20.385235323777));
  CHECK(grad_new.grads_positions[1][2] == Approx(4.8529516184558));
#endif

  std::vector<bool> isAccepted(2, true);
  TrialWaveFunction::mw_accept_rejectMove(wf_ref_list, p_ref_list, moved_elec_id, isAccepted);
#if defined(QMC_COMPLEX)
  REQUIRE(std::complex<RealType>(wf_ref_list[0].getLogPsi(), wf_ref_list[0].getPhase()) ==
          LogComplexApprox(std::complex<RealType>(0.4351202455204972, 6.665972664860828)));
  REQUIRE(std::complex<RealType>(wf_ref_list[1].getLogPsi(), wf_ref_list[1].getPhase()) ==
          LogComplexApprox(std::complex<RealType>(0.4351202455204972, 6.665972664860828)));
#else
  REQUIRE(std::complex<RealType>(wf_ref_list[0].getLogPsi(), wf_ref_list[0].getPhase()) ==
          LogComplexApprox(std::complex<RealType>(-0.6365029797784554, 3.141592653589793)));
  REQUIRE(std::complex<RealType>(wf_ref_list[1].getLogPsi(), wf_ref_list[1].getPhase()) ==
          LogComplexApprox(std::complex<RealType>(-0.6365029797784554, 3.141592653589793)));
#endif

  TrialWaveFunction::mw_evalGrad(wf_ref_list, p_ref_list, moved_elec_id, grad_old);
#if defined(QMC_COMPLEX)
  CHECK(grad_old.grads_positions[0][0] == ComplexApprox(ValueType(18.817970466022, -6.5837500306076)));
  CHECK(grad_old.grads_positions[0][1] == ComplexApprox(ValueType(-22.840838391977, 3.9963373883645)));
  CHECK(grad_old.grads_positions[0][2] == ComplexApprox(ValueType(3.8805320617146, 1.5825508129169)));
  CHECK(grad_old.grads_positions[1][0] == ComplexApprox(ValueType(18.817970466022, -6.5837500306076)));
  CHECK(grad_old.grads_positions[1][1] == ComplexApprox(ValueType(-22.840838391977, 3.9963373883645)));
  CHECK(grad_old.grads_positions[1][2] == ComplexApprox(ValueType(3.8805320617146, 1.5825508129169)));
#else
  CHECK(grad_old.grads_positions[0][0] == Approx(14.77249702264));
  CHECK(grad_old.grads_positions[0][1] == Approx(-20.385235323777));
  CHECK(grad_old.grads_positions[0][2] == Approx(4.8529516184558));
  CHECK(grad_old.grads_positions[1][0] == Approx(14.77249702264));
  CHECK(grad_old.grads_positions[1][1] == Approx(-20.385235323777));
  CHECK(grad_old.grads_positions[1][2] == Approx(4.8529516184558));
#endif
}

#if defined(QMC_COMPLEX) && !defined(ENABLE_CUDA)
/** This test is intended to catch a bug that was found in the batched code
  * when using spinors and jastrows. The issue came about because WFCs that don't
  * contribute to the spin gradient end up going back to the normal mw_evalGrad
  * In the TWF::mw_evalGrad, it uses TWFGrads to accumulate the spin gradient and normal gradients
  * using a returned variable grads. The individual components are stored in grads_z and the update over the
  * component loop is grads += grads_z. Internally to the WFCs, the position gradients get zeroed and computed.
  * However, for the spins, if they weren't being touched then the spin part is left untouched. But that means that if
  * grads += grads_z didn't account for zeroing out the spin part for that component, then it acctually accumulates the previous ones.
  * This test fails with the buggy code, and now makes sure TWF has the right behavior.
  }
  */
TEST_CASE("TrialWaveFunction spinor mw_evalGrad and evaluateWeightedSpinorDerivRatios", "[wavefunction]")
{
  ProjectData test_project;
  Communicate& comm(*OHMMS::Controller);

  auto particle_pool = MinimalParticlePool::make_O2_spinor(comm);
  auto wavefunction_pool =
      MinimalWaveFunctionPool::make_O2_spinor(test_project.getRuntimeOptions(), comm, particle_pool);

  auto& elec = *(particle_pool).getParticleSet("e");
  TrialWaveFunction& psi_noJ(wavefunction_pool.getWaveFunction().value());

  elec.update();
  auto logpsi = psi_noJ.evaluateLog(elec);

  const int moved_elec_id = 0;
  WaveFunctionComponent::ComplexType spingrad_ref(0), spingrad_ref2(0);
  WaveFunctionComponent::GradType grad = psi_noJ.evalGradWithSpin(elec, moved_elec_id, spingrad_ref);

  PosType delta(0.1, 0.1, 0.2);
  elec.makeMove(moved_elec_id, delta);
  psi_noJ.calcRatioGradWithSpin(elec, moved_elec_id, grad, spingrad_ref2);
  elec.rejectMove(moved_elec_id);

  // Now tack on a jastrow to make sure it is still the same since jastrows don't contribute
  auto wavefunction_pool2 =
      MinimalWaveFunctionPool::make_O2_spinor_J12(test_project.getRuntimeOptions(), comm, particle_pool);
  TrialWaveFunction& psi = wavefunction_pool2.getWaveFunction().value();

  // evaluateWeightedSpinorDerivRatios: ratios must match evaluateSpinorRatios and
  // the weighted parameter derivatives accumulate into dhpsioverpsi.
  {
    elec.update();
    psi.evaluateLog(elec);

    OptVariables optvars;
    psi.checkInVariables(optvars);
    optvars.resetIndex();
    psi.checkOutVariables(optvars);
    const size_t num_vars = optvars.size();
    REQUIRE(num_vars > 0);

    std::vector<PosType> deltaV{{0.1, -0.2, 0.15}, {-0.15, 0.25, -0.1}};
    const size_t nq = deltaV.size();
    VirtualParticleSet vp(elec);
    vp.makeMoves(elec, moved_elec_id, deltaV, true, 0);

    std::pair<WaveFunctionComponent::ValueVector, WaveFunctionComponent::ValueVector> spinor_multiplier;
    spinor_multiplier.first.resize(nq);
    spinor_multiplier.second.resize(nq);
    spinor_multiplier.first[0]  = ValueType(0.8, -0.3);
    spinor_multiplier.first[1]  = ValueType(-0.4, 0.7);
    spinor_multiplier.second[0] = ValueType(-0.5, 0.6);
    spinor_multiplier.second[1] = ValueType(0.9, 0.2);

    std::vector<ValueType> ratios_ref(nq);
    psi.evaluateSpinorRatios(vp, spinor_multiplier, ratios_ref);

    std::vector<ValueType> ratios(nq);
    Vector<ValueType> dhpsioverpsi(num_vars, ValueType(0));
    psi.evaluateWeightedSpinorDerivRatios(vp, spinor_multiplier, optvars, ratios, dhpsioverpsi);

    for (size_t q = 0; q < nq; ++q)
      CHECK(ratios[q] == ComplexApprox(ratios_ref[q]));
    // Reference values were generated with this implementation and are guarded as regression values.
    // Ratios are additionally cross-checked against evaluateSpinorRatios above.
    REQUIRE(num_vars == 18);
    const std::vector<ValueType> dhpsioverpsi_ref{
        ValueType(-0.02334478226879638, -0.01954298302225805),
        ValueType(-0.1945348859698431, -0.1544445066778334),
        ValueType(-0.02499331251680869, 0.1962359343187339),
        ValueType(0.1399695435690378, 0.1709218639883127),
        ValueType(0.09556597915456191, -0.1777554674709191),
        ValueType(0.007337458031848464, -0.01541484113603609),
        ValueType(0, 0),
        ValueType(0, 0),
        ValueType(-6.820285216212641e-05, -5.709572128482028e-05),
        ValueType(0, 0),
        ValueType(0, 0),
        ValueType(-0.04471251115623984, -0.02935502361935677),
        ValueType(-0.2410640776341996, -0.04957737228628416),
        ValueType(-0.3674422854606037, -0.301382403426787),
        ValueType(-0.08564999669789987, 0.4673253998118382),
        ValueType(0.02832574822436779, 0.1718243782494465),
        ValueType(0.1021116507475083, 0.1478423759721237),
        ValueType(0.2777483703349981, -0.2538746780194205)};
    for (size_t v = 0; v < num_vars; ++v)
      CHECK(dhpsioverpsi[v] == ComplexApprox(dhpsioverpsi_ref[v]));
  }

  // make clones
  ParticleSet elec_clone(elec);
  std::unique_ptr<TrialWaveFunction> psi_clone(psi.makeClone(elec_clone));

  ResourceCollection elec_res("test_elec_res");
  ResourceCollection psi_res("test_psi_res");
  elec.createResource(elec_res);
  psi.createResource(psi_res);

  RefVectorWithLeader<ParticleSet> elec_ref_list(elec, {elec, elec_clone});
  RefVectorWithLeader<TrialWaveFunction> psi_ref_list(psi, {psi, *psi_clone});

  ResourceCollectionTeamLock<ParticleSet> mw_elec_lock(elec_res, elec_ref_list);
  ResourceCollectionTeamLock<TrialWaveFunction> mw_psi_lock(psi_res, psi_ref_list);

  ParticleSet::mw_update(elec_ref_list);
  TrialWaveFunction::mw_evaluateLog(psi_ref_list, elec_ref_list);

  TWFGrads<CoordsType::POS_SPIN> grads(2);
  TrialWaveFunction::mw_evalGrad(psi_ref_list, elec_ref_list, moved_elec_id, grads);
  for (size_t iw = 0; iw < 2; iw++)
    CHECK(grads.grads_spins[iw] == ComplexApprox(spingrad_ref));

  // mw_evaluateSpinorRatios must match the single-walker evaluateSpinorRatios for each walker.
  {
    const size_t nq = 2;
    std::vector<PosType> deltaV1{{0.1, -0.2, 0.15}, {-0.15, 0.25, -0.1}};
    std::vector<PosType> deltaV2{{0.05, 0.1, -0.2}, {0.2, -0.1, 0.1}};
    std::vector<RealType> deltaS(nq, 0);
    NLPPJob<RealType> job1(0, moved_elec_id, 1.0, PosType(0, 0, 1));
    NLPPJob<RealType> job2(0, moved_elec_id, 1.0, PosType(0, 0, 1));

    VirtualParticleSet vp(elec), vp_clone(elec_clone);
    using SpinorMult = std::pair<WaveFunctionComponent::ValueVector, WaveFunctionComponent::ValueVector>;
    SpinorMult mult1, mult2;
    for (auto* m : {&mult1, &mult2})
    {
      m->first.resize(nq);
      m->second.resize(nq);
    }
    mult1.first[0]  = ValueType(0.8, -0.3);
    mult1.first[1]  = ValueType(-0.4, 0.7);
    mult1.second[0] = ValueType(-0.5, 0.6);
    mult1.second[1] = ValueType(0.9, 0.2);
    mult2.first[0]  = ValueType(0.3, 0.5);
    mult2.first[1]  = ValueType(0.6, -0.2);
    mult2.second[0] = ValueType(-0.7, 0.1);
    mult2.second[1] = ValueType(0.2, 0.4);

    std::vector<ValueType> ratios1(nq), ratios2(nq);
    {
      RefVectorWithLeader<VirtualParticleSet> vp_list(vp, {vp, vp_clone});
      ResourceCollection vp_res("test_vp_res");
      vp.createResource(vp_res);
      ResourceCollectionTeamLock<VirtualParticleSet> mw_vp_lock(vp_res, vp_list);
      VirtualParticleSet::mw_makeMovesWithSpin(vp_list, elec_ref_list, {deltaV1, deltaV2}, {deltaS, deltaS},
                                               {job1, job2}, false);
      TrialWaveFunction::mw_evaluateSpinorRatios(psi_ref_list,
                                                 RefVectorWithLeader<const VirtualParticleSet>(vp, {vp, vp_clone}),
                                                 {mult1, mult2}, {ratios1, ratios2});
    }

    // Reference values were generated with this implementation and are guarded as regression values.
    const std::vector<ValueType> ratios1_ref{ValueType(-0.1625929346571812, 0.3415820910598031),
                                             ValueType(0.3205714495115362, 0.2683649957874555)};
    const std::vector<ValueType> ratios2_ref{ValueType(-0.4713363889316915, 0.2416686513484757),
                                             ValueType(0.3216056531915945, 0.2547511778587398)};
    for (size_t q = 0; q < nq; ++q)
    {
      CHECK(ratios1[q] == ComplexApprox(ratios1_ref[q]));
      CHECK(ratios2[q] == ComplexApprox(ratios2_ref[q]));
    }
    vp.makeMovesWithSpin(elec, moved_elec_id, deltaV1, deltaS, false, 0);
    vp_clone.makeMovesWithSpin(elec_clone, moved_elec_id, deltaV2, deltaS, false, 0);
    std::vector<ValueType> ref1(nq), ref2(nq);
    psi.evaluateSpinorRatios(vp, mult1, ref1);
    psi_clone->evaluateSpinorRatios(vp_clone, mult2, ref2);
    for (size_t q = 0; q < nq; ++q)
    {
      CHECK(ratios1[q] == ComplexApprox(ref1[q]));
      CHECK(ratios2[q] == ComplexApprox(ref2[q]));
      CHECK(std::abs(ratios1[q]) > 0);
    }
  }

  PosType delta_zero(0, 0, 0);
  std::vector<PosType> displs{delta_zero, delta};
  ParticleSet::mw_makeMove(elec_ref_list, moved_elec_id, displs);
  std::vector<PsiValue> ratios(2);
  TrialWaveFunction::mw_calcRatioGrad(psi_ref_list, elec_ref_list, moved_elec_id, ratios, grads);
  CHECK(grads.grads_spins[0] == ComplexApprox(spingrad_ref));
  CHECK(grads.grads_spins[1] == ComplexApprox(spingrad_ref2));

  std::vector<bool> isAccepted{false, true};
  TrialWaveFunction::mw_accept_rejectMove(psi_ref_list, elec_ref_list, moved_elec_id, isAccepted);
}
#endif

} // namespace qmcplusplus

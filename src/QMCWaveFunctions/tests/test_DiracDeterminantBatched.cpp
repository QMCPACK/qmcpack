//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2020 QMCPACK developers.
//
// File developed by: Mark Dewing, mdewing@anl.gov, Argonne National Laboratory
//                    Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_test_macros.hpp>
#include "Utilities/for_testing/Catch2Approx.h"

#include "OhmmsData/Libxml2Doc.h"
#include "OhmmsPETE/OhmmsMatrix.h"
#include "QMCWaveFunctions/WaveFunctionComponent.h"
#include "QMCWaveFunctions/Fermion/DiracDeterminantBatched.h"
#include "QMCWaveFunctions/Fermion/SlaterDet.h"
#include "QMCWaveFunctions/tests/FakeSPO.h"
#include "QMCWaveFunctions/SpinorSet.h"
#include "QMCWaveFunctions/ElectronGas/FreeOrbital.h"
#include "checkMatrix.hpp"
#include <ResourceCollection.h>

namespace qmcplusplus
{
using Real     = QMCTraits::RealType;
using Value    = QMCTraits::ValueType;
using Complex  = QMCTraits::ComplexType;
using Pos      = QMCTraits::PosType;
using Grad     = QMCTraits::GradType;
using LogValue = std::complex<QMCTraits::QTFull::RealType>;
using PsiValue = QMCTraits::QTFull::ValueType;

template<PlatformKind PL>
void test_DiracDeterminantBatched_first()
{
  using Det      = DiracDeterminantBatched<PL, Value, QMCTraits::QTFull::ValueType>;
  const int norb = 3;
  auto spo_init  = std::make_unique<FakeSPO<Value>>(norb);
  Det ddb(*spo_init, 0, norb);
  auto spo = dynamic_cast<FakeSPO<Value>&>(ddb.getPhi());

  const SimulationCell simulation_cell;
  ParticleSet elec(simulation_cell);

  elec.create({3});
  ddb.recompute(elec);

  Matrix<Value> b;
  b.resize(3, 3);

  b(0, 0) = 0.6159749342;
  b(0, 1) = -0.2408954682;
  b(0, 2) = -0.1646081192;
  b(1, 0) = 0.07923894288;
  b(1, 1) = 0.1496231042;
  b(1, 2) = -0.1428117337;
  b(2, 0) = -0.2974298429;
  b(2, 1) = -0.04586322768;
  b(2, 2) = 0.3927890292;

  auto check = checkMatrix(b, ddb.get_psiMinv());
  CHECKED_ELSE(check.result) { FAIL(check.result_message); }

  ParticleSet::GradType grad;
  PsiValue det_ratio  = ddb.ratioGrad(elec, 0, grad);
  PsiValue det_ratio1 = 0.178276269185;
  CHECK(det_ratio1 == ValueApprox(det_ratio));

  ddb.acceptMove(elec, 0);

  b(0, 0) = 3.455170657;
  b(0, 1) = -1.35124809;
  b(0, 2) = -0.9233316353;
  b(1, 0) = 0.05476311768;
  b(1, 1) = 0.1591951095;
  b(1, 2) = -0.1362710138;
  b(2, 0) = -2.235099338;
  b(2, 1) = 0.7119205298;
  b(2, 2) = 0.9105960265;

  check = checkMatrix(b, ddb.get_psiMinv());
  CHECKED_ELSE(check.result) { FAIL(check.result_message); }

  // set virtutal particle position
  Pos newpos(0.3, 0.2, 0.5);

  elec.makeVirtualMoves(newpos);
  std::vector<Value> ratios(elec.getTotalNum());
  ddb.evaluateRatiosAlltoOne(elec, ratios);

  CHECK(std::real(ratios[0]) == Approx(1.2070809985));
  CHECK(std::real(ratios[1]) == Approx(0.2498726439));
  CHECK(std::real(ratios[2]) == Approx(-1.3145695364));

  elec.makeMove(0, newpos - elec.R[0]);
  PsiValue ratio_0 = ddb.ratio(elec, 0);
  elec.rejectMove(0);

  CHECK(std::real(ratio_0) == Approx(-0.5343861437));

  VirtualParticleSet VP(elec);
  std::vector<Pos> newpos2(2);
  std::vector<Value> ratios2(2);
  newpos2[0] = newpos - elec.R[1];
  newpos2[1] = Pos(0.2, 0.5, 0.3) - elec.R[1];
  VP.makeMoves(elec, 1, newpos2);
  ddb.evaluateRatios(VP, ratios2);

  CHECK(std::real(ratios2[0]) == Approx(0.4880285278));
  CHECK(std::real(ratios2[1]) == Approx(0.9308456444));

  //test acceptMove
  elec.makeMove(1, newpos - elec.R[1]);
  PsiValue ratio_1 = ddb.ratio(elec, 1);
  ddb.acceptMove(elec, 1);
  elec.acceptMove(1);

  CHECK(std::real(ratio_1) == Approx(0.9308456444));
  CHECK(std::real(ddb.get_log_value()) == Approx(1.9891064655));
}

TEST_CASE("DiracDeterminantBatched_first", "[wavefunction][fermion]")
{
#if defined(ENABLE_OFFLOAD) && defined(ENABLE_CUDA)
  test_DiracDeterminantBatched_first<PlatformKind::CUDA>();
#endif
#if defined(ENABLE_OFFLOAD) && defined(ENABLE_SYCL)
  test_DiracDeterminantBatched_first<PlatformKind::SYCL>();
#endif
  test_DiracDeterminantBatched_first<PlatformKind::OMPTARGET>();
}

//#define DUMP_INFO

template<PlatformKind PL>
void test_DiracDeterminantBatched_second()
{
  using Det      = DiracDeterminantBatched<PL, Value, QMCTraits::QTFull::ValueType>;
  const int norb = 4;
  auto spo_init  = std::make_unique<FakeSPO<Value>>(norb);
  Det ddb(*spo_init, 0, norb);
  auto spo = dynamic_cast<FakeSPO<Value>&>(ddb.getPhi());

  const SimulationCell simulation_cell;
  ParticleSet elec(simulation_cell);

  elec.create({4});
  ddb.recompute(elec);

  Matrix<Value> orig_a;
  orig_a.resize(4, 4);
  orig_a = spo.a2;

  for (int i = 0; i < 3; i++)
  {
    for (int j = 0; j < norb; j++)
    {
      orig_a(j, i) = spo.v2(i, j);
    }
  }

  //check_matrix(ddb.getPsiMinv(), b);
  DiracMatrix<Value> dm;

  Matrix<Value> a_update1, scratchT;
  a_update1.resize(4, 4);
  scratchT.resize(4, 4);
  a_update1 = spo.a2;
  for (int j = 0; j < norb; j++)
  {
    a_update1(j, 0) = spo.v2(0, j);
  }

  Matrix<Value> a_update2;
  a_update2.resize(4, 4);
  a_update2 = spo.a2;
  for (int j = 0; j < norb; j++)
  {
    a_update2(j, 0) = spo.v2(0, j);
    a_update2(j, 1) = spo.v2(1, j);
  }

  Matrix<Value> a_update3;
  a_update3.resize(4, 4);
  a_update3 = spo.a2;
  for (int j = 0; j < norb; j++)
  {
    a_update3(j, 0) = spo.v2(0, j);
    a_update3(j, 1) = spo.v2(1, j);
    a_update3(j, 2) = spo.v2(2, j);
  }

  ParticleSet::GradType grad;
  PsiValue det_ratio = ddb.ratioGrad(elec, 0, grad);

  simd::transpose(a_update1.data(), a_update1.rows(), a_update1.cols(), scratchT.data(), scratchT.rows(),
                  scratchT.cols());
  LogValue det_update1;
  dm.invert_transpose(scratchT, a_update1, det_update1);
  PsiValue det_ratio1 = LogToValue<Value>::convert(det_update1 - ddb.get_log_value());
#ifdef DUMP_INFO
  app_log() << "det 0 = " << std::exp(ddb.get_log_value()) << std::endl;
  app_log() << "det 1 = " << std::exp(det_update1) << std::endl;
  app_log() << "det ratio 1 = " << det_ratio1 << std::endl;
#endif
  //double det_ratio1 = 0.178276269185;

  CHECK(det_ratio1 == ValueApprox(det_ratio));

  ddb.acceptMove(elec, 0);

  PsiValue det_ratio2 = ddb.ratioGrad(elec, 1, grad);
  LogValue det_update2;
  simd::transpose(a_update2.data(), a_update2.rows(), a_update2.cols(), scratchT.data(), scratchT.rows(),
                  scratchT.cols());
  dm.invert_transpose(scratchT, a_update2, det_update2);
  PsiValue det_ratio2_val = LogToValue<Value>::convert(det_update2 - det_update1);
#ifdef DUMP_INFO
  app_log() << "det 1 = " << std::exp(ddb.get_log_value()) << std::endl;
  app_log() << "det 2 = " << std::exp(det_update2) << std::endl;
  app_log() << "det ratio 2 = " << det_ratio2 << std::endl;
#endif
  //double det_ratio2_val = 0.178276269185;
  CHECK(det_ratio2 == ValueApprox(det_ratio2_val));

  ddb.acceptMove(elec, 1);

  PsiValue det_ratio3 = ddb.ratioGrad(elec, 2, grad);
  LogValue det_update3;
  simd::transpose(a_update3.data(), a_update3.rows(), a_update3.cols(), scratchT.data(), scratchT.rows(),
                  scratchT.cols());
  dm.invert_transpose(scratchT, a_update3, det_update3);
  PsiValue det_ratio3_val = LogToValue<Value>::convert(det_update3 - det_update2);
#ifdef DUMP_INFO
  app_log() << "det 2 = " << std::exp(ddb.get_log_value()) << std::endl;
  app_log() << "det 3 = " << std::exp(det_update3) << std::endl;
  app_log() << "det ratio 3 = " << det_ratio3 << std::endl;
#endif
  CHECK(det_ratio3 == ValueApprox(det_ratio3_val));
  //check_value(det_ratio3, det_ratio3_val);

  ddb.acceptMove(elec, 2);

  simd::transpose(orig_a.data(), orig_a.rows(), orig_a.cols(), scratchT.data(), scratchT.rows(), scratchT.cols());
  dm.invert_transpose(scratchT, orig_a, det_update3);

#ifdef DUMP_INFO
  app_log() << "original " << std::endl;
  app_log() << orig_a << std::endl;
  app_log() << "block update " << std::endl;
  app_log() << ddb.getPsiMinv() << std::endl;
#endif

  auto check = checkMatrix(orig_a, ddb.get_psiMinv());
  CHECKED_ELSE(check.result) { FAIL(check.result_message); }
}

TEST_CASE("DiracDeterminantBatched_second", "[wavefunction][fermion]")
{
#if defined(ENABLE_OFFLOAD) && defined(ENABLE_CUDA)
  test_DiracDeterminantBatched_second<PlatformKind::CUDA>();
#endif
#if defined(ENABLE_OFFLOAD) && defined(ENABLE_SYCL)
  test_DiracDeterminantBatched_second<PlatformKind::SYCL>();
#endif
  test_DiracDeterminantBatched_second<PlatformKind::OMPTARGET>();
}

template<PlatformKind PL>
void test_DiracDeterminantBatched_delayed_update(int delay_rank, DetMatInvertor matrix_inverter_kind)
{
  using Det      = DiracDeterminantBatched<PL, Value, QMCTraits::QTFull::ValueType>;
  const int norb = 4;
  auto spo_init  = std::make_unique<FakeSPO<Value>>(norb);
  Det ddc(*spo_init, 0, norb, delay_rank, matrix_inverter_kind);
  auto spo = dynamic_cast<FakeSPO<Value>&>(ddc.getPhi());

  const SimulationCell simulation_cell;
  ParticleSet elec(simulation_cell);

  elec.create({4});
  ddc.recompute(elec);

  Matrix<Value> orig_a;
  orig_a.resize(4, 4);
  orig_a = spo.a2;

  for (int i = 0; i < 3; i++)
  {
    for (int j = 0; j < norb; j++)
    {
      orig_a(j, i) = spo.v2(i, j);
    }
  }

  //check_matrix(ddc.getPsiMinv(), b);
  DiracMatrix<Value> dm;

  Matrix<Value> a_update1, scratchT;
  scratchT.resize(4, 4);
  a_update1.resize(4, 4);
  a_update1 = spo.a2;
  for (int j = 0; j < norb; j++)
  {
    a_update1(j, 0) = spo.v2(0, j);
  }

  Matrix<Value> a_update2;
  a_update2.resize(4, 4);
  a_update2 = spo.a2;
  for (int j = 0; j < norb; j++)
  {
    a_update2(j, 0) = spo.v2(0, j);
    a_update2(j, 1) = spo.v2(1, j);
  }

  Matrix<Value> a_update3;
  a_update3.resize(4, 4);
  a_update3 = spo.a2;
  for (int j = 0; j < norb; j++)
  {
    a_update3(j, 0) = spo.v2(0, j);
    a_update3(j, 1) = spo.v2(1, j);
    a_update3(j, 2) = spo.v2(2, j);
  }


  ParticleSet::GradType grad;
  PsiValue det_ratio = ddc.ratioGrad(elec, 0, grad);

  simd::transpose(a_update1.data(), a_update1.rows(), a_update1.cols(), scratchT.data(), scratchT.rows(),
                  scratchT.cols());
  LogValue det_update1;
  dm.invert_transpose(scratchT, a_update1, det_update1);
  PsiValue det_ratio1 = LogToValue<Value>::convert(det_update1 - ddc.get_log_value());
#ifdef DUMP_INFO
  app_log() << "det 0 = " << std::exp(ddc.get_log_value()) << std::endl;
  app_log() << "det 1 = " << std::exp(det_update1) << std::endl;
  app_log() << "det ratio 1 = " << det_ratio1 << std::endl;
#endif
  //double det_ratio1 = 0.178276269185;

  CHECK(det_ratio1 == ValueApprox(det_ratio));

  // update of Ainv in ddc is delayed
  ddc.acceptMove(elec, 0, true);
  // force update Ainv in ddc using SM-1 code path
  ddc.completeUpdates();

  auto check = checkMatrix(a_update1, ddc.get_psiMinv());
  CHECKED_ELSE(check.result) { FAIL(check.result_message); }

  grad = ddc.evalGrad(elec, 1);

  PsiValue det_ratio2 = ddc.ratioGrad(elec, 1, grad);
  simd::transpose(a_update2.data(), a_update2.rows(), a_update2.cols(), scratchT.data(), scratchT.rows(),
                  scratchT.cols());
  LogValue det_update2;
  dm.invert_transpose(scratchT, a_update2, det_update2);
  PsiValue det_ratio2_val = LogToValue<Value>::convert(det_update2 - det_update1);
#ifdef DUMP_INFO
  app_log() << "det 1 = " << std::exp(ddc.get_log_value()) << std::endl;
  app_log() << "det 2 = " << std::exp(det_update2) << std::endl;
  app_log() << "det ratio 2 = " << det_ratio2 << std::endl;
#endif
  // check ratio computed directly and the one computed by ddc with no delay
  //double det_ratio2_val = 0.178276269185;
  CHECK(det_ratio2 == ValueApprox(det_ratio2_val));

  // update of Ainv in ddc is delayed
  ddc.acceptMove(elec, 1, true);

  grad = ddc.evalGrad(elec, 2);

  PsiValue det_ratio3 = ddc.ratioGrad(elec, 2, grad);
  simd::transpose(a_update3.data(), a_update3.rows(), a_update3.cols(), scratchT.data(), scratchT.rows(),
                  scratchT.cols());
  LogValue det_update3;
  dm.invert_transpose(scratchT, a_update3, det_update3);
  PsiValue det_ratio3_val = LogToValue<Value>::convert(det_update3 - det_update2);
#ifdef DUMP_INFO
  app_log() << "det 2 = " << std::exp(ddc.get_log_value()) << std::endl;
  app_log() << "det 3 = " << std::exp(det_update3) << std::endl;
  app_log() << "det ratio 3 = " << det_ratio3 << std::endl;
#endif
  // check ratio computed directly and the one computed by ddc with 1 delay
  CHECK(det_ratio3 == ValueApprox(det_ratio3_val));
  //check_value(det_ratio3, det_ratio3_val);

  // maximal delay reached and Ainv is updated fully
  ddc.acceptMove(elec, 2, true);
  ddc.completeUpdates();

  // fresh invert orig_a
  simd::transpose(orig_a.data(), orig_a.rows(), orig_a.cols(), scratchT.data(), scratchT.rows(), scratchT.cols());
  dm.invert_transpose(scratchT, orig_a, det_update3);

#ifdef DUMP_INFO
  app_log() << "original " << std::endl;
  app_log() << orig_a << std::endl;
  app_log() << "delayed update " << std::endl;
  app_log() << ddc.getPsiMinv() << std::endl;
#endif

  // compare all the elements of get_ref_psiMinv() in ddc and orig_a
  check = checkMatrix(orig_a, ddc.get_psiMinv());
  CHECKED_ELSE(check.result) { FAIL(check.result_message); }

  // testing batched interfaces
  ResourceCollection pset_res("test_pset_res");
  ResourceCollection wfc_res("test_wfc_res");

  elec.createResource(pset_res);
  ddc.createResource(wfc_res);

  // make a clones
  ParticleSet elec_clone(elec);
  auto spo_clone = ddc.getPhi().makeClone();
  std::unique_ptr<WaveFunctionComponent> ddc_clone(ddc.makeCopy(*spo_clone));
  auto& ddc_clone_ref = dynamic_cast<Det&>(*ddc_clone);

  // testing batched interfaces
  RefVectorWithLeader<ParticleSet> p_ref_list(elec, {elec, elec_clone});
  RefVectorWithLeader<WaveFunctionComponent> ddc_ref_list(ddc, {ddc, *ddc_clone});

  ResourceCollectionTeamLock<ParticleSet> mw_pset_lock(pset_res, p_ref_list);
  ResourceCollectionTeamLock<WaveFunctionComponent> mw_wfc_lock(wfc_res, ddc_ref_list);

  std::vector<bool> isAccepted(2, true);
  ParticleSet::mw_update(p_ref_list);
  ddc.mw_recompute(ddc_ref_list, p_ref_list, isAccepted);

  std::vector<PsiValue> ratios(2);
  std::vector<Grad> grad_new(2);
  ddc.mw_ratioGrad(ddc_ref_list, p_ref_list, 0, ratios, grad_new);

  CHECK(det_ratio1 == ValueApprox(ratios[0]));
  CHECK(det_ratio1 == ValueApprox(ratios[1]));

  ddc.mw_accept_rejectMove(ddc_ref_list, p_ref_list, 0, isAccepted, true);
  ddc.mw_completeUpdates(ddc_ref_list);

  check = checkMatrix(a_update1, ddc.get_psiMinv());
  CHECKED_ELSE(check.result) { FAIL(check.result_message); }

  check = checkMatrix(a_update1, ddc_clone_ref.get_psiMinv());
  CHECKED_ELSE(check.result) { FAIL(check.result_message); }

  ddc.mw_evalGrad(ddc_ref_list, p_ref_list, 1, grad_new);
  ddc.mw_ratioGrad(ddc_ref_list, p_ref_list, 1, ratios, grad_new);

  CHECK(det_ratio2 == ValueApprox(ratios[0]));
  CHECK(det_ratio2 == ValueApprox(ratios[1]));

  ddc.mw_accept_rejectMove(ddc_ref_list, p_ref_list, 1, isAccepted, true);
  ddc.mw_evalGrad(ddc_ref_list, p_ref_list, 2, grad_new);
  ddc.mw_ratioGrad(ddc_ref_list, p_ref_list, 2, ratios, grad_new);

  CHECK(det_ratio3 == ValueApprox(ratios[0]));
  CHECK(det_ratio3 == ValueApprox(ratios[1]));

  ddc.mw_accept_rejectMove(ddc_ref_list, p_ref_list, 2, isAccepted, true);
  ddc.mw_completeUpdates(ddc_ref_list);

  check = checkMatrix(orig_a, ddc.get_psiMinv());
  CHECKED_ELSE(check.result) { FAIL(check.result_message); }

  check = checkMatrix(orig_a, ddc_clone_ref.get_psiMinv());
  CHECKED_ELSE(check.result) { FAIL(check.result_message); }
}

TEST_CASE("DiracDeterminantBatched_delayed_update", "[wavefunction][fermion]")
{
  // maximum delay 2
#if defined(ENABLE_OFFLOAD) && defined(ENABLE_CUDA)
  test_DiracDeterminantBatched_delayed_update<PlatformKind::CUDA>(2, DetMatInvertor::ACCEL);
  test_DiracDeterminantBatched_delayed_update<PlatformKind::CUDA>(2, DetMatInvertor::HOST);
#endif
#if defined(ENABLE_OFFLOAD) && defined(ENABLE_SYCL)
  //test_DiracDeterminantBatched_delayed_update<PlatformKind::SYCL>(2, DetMatInvertor::ACCEL);
  test_DiracDeterminantBatched_delayed_update<PlatformKind::SYCL>(2, DetMatInvertor::HOST);
#endif
  test_DiracDeterminantBatched_delayed_update<PlatformKind::OMPTARGET>(2, DetMatInvertor::ACCEL);
  test_DiracDeterminantBatched_delayed_update<PlatformKind::OMPTARGET>(2, DetMatInvertor::HOST);
}


#ifdef QMC_COMPLEX
template<PlatformKind PL>
void test_DiracDeterminantBatched_spinor_update(const int delay_rank, DetMatInvertor matrix_inverter_kind)
{
  using ParticlePos       = ParticleSet::ParticlePos;
  using ParticleGradient  = ParticleSet::ParticleGradient;
  using ParticleLaplacian = ParticleSet::ParticleLaplacian;

  // O2 test example from pwscf non-collinear calculation.
  Lattice lattice;
  lattice.R = {5.10509515, -3.23993545, 0.00000000, 5.10509515, 3.23993545,
               0.00000000, -6.49690625, 0.00000000, 7.08268015};

  //Shamelessly stealing this from test_einset.cpp.  3 particles though.
  const SimulationCell simulation_cell(lattice);
  ParticleSet ions_(simulation_cell);
  ParticleSet elec_(simulation_cell);
  ions_.setName("ion");
  ions_.create({2});

  ions_.R[0] = {0.00000000, 0.00000000, 1.08659253};
  ions_.R[1] = {0.00000000, 0.00000000, -1.08659253};

  elec_.setName("elec");
  elec_.create({3});
  elec_.R[0] = {0.1, -0.3, 1.0};
  elec_.R[1] = {-0.1, 0.3, 1.0};
  elec_.R[2] = {0.1, 0.2, 0.3};

  elec_.spins[0] = 0.0;
  elec_.spins[1] = 0.2;
  elec_.spins[2] = 0.4;
  elec_.setSpinor(true);

  SpeciesSet& tspecies       = elec_.getSpeciesSet();
  int upIdx                  = tspecies.addSpecies("u");
  int chargeIdx              = tspecies.addAttribute("charge");
  tspecies(chargeIdx, upIdx) = -1;

  elec_.addTable(ions_);
  elec_.resetGroups();
  elec_.update();
  // </steal>


  const auto nelec = elec_.R.size();
  //Our test case is going to be three electron gas orbitals distinguished by 3 different kpoints.
  //Independent SPO's for the up and down channels.
  //
  std::vector<Pos> kup, kdn;
  std::vector<Real> k2up, k2dn;


  kup.resize(nelec);
  kup[0] = Pos(0, 0, 0);
  kup[1] = Pos(0.1, 0.2, 0.3);
  kup[2] = Pos(0.4, 0.5, 0.6);

  kdn.resize(nelec);
  kdn[0] = Pos(0, 0, 0);
  kdn[1] = Pos(-0.1, 0.2, -0.3);
  kdn[2] = Pos(0.4, -0.5, 0.6);

  auto spo_up = std::make_unique<FreeOrbital>("free_orb_up", kup);
  auto spo_dn = std::make_unique<FreeOrbital>("free_orb_up", kdn);

  auto spinor_set = std::make_unique<SpinorSet>("free_orb_spinor", std::move(spo_up), std::move(spo_dn));

  using Det   = DiracDeterminantBatched<PL, Value, QMCTraits::QTFull::ValueType>;
  auto dd_ptr = std::make_unique<Det>(*spinor_set, 0, nelec, delay_rank, matrix_inverter_kind);
  app_log() << " nelec=" << nelec << std::endl;

  std::vector<std::unique_ptr<SPOSet>> sposets;
  sposets.emplace_back(std::move(spinor_set));
  std::vector<std::unique_ptr<DiracDeterminantBase>> dds;
  dds.emplace_back(std::move(dd_ptr));
  SlaterDet sd(elec_, std::move(sposets), std::move(dds));

  auto& dd = sd.getDet(0);

  ParticleGradient G;
  ParticleLaplacian L;
  ParticleAttrib<Complex> SG;

  G.resize(nelec);
  L.resize(nelec);
  SG.resize(nelec);

  G  = 0.0;
  L  = 0.0;
  SG = 0.0;

  Pos dr(0.1, -0.05, 0.2);
  Real ds = 0.3;

  app_log() << " BEFORE\n";
  app_log() << " R = " << elec_.R << std::endl;
  app_log() << " s = " << elec_.spins << std::endl;

  //In this section, we're going to test that values and various derivatives come out
  //correctly at the reference configuration.

  WaveFunctionComponent::LogGL log_gl;
  log_gl.G        = G;
  log_gl.L        = L;
  LogValue logref = dd.evaluateLog(elec_, log_gl);
  G               = log_gl.G;
  L               = log_gl.L;

  CHECK(logref == ComplexApprox(Value(-1.1619939279564413, 0.8794794652468605)));
  CHECK(G[0][0] == ComplexApprox(Value(0.13416635, 0.2468612)));
  CHECK(G[0][1] == ComplexApprox(Value(-1.1165475, 0.71497753)));
  CHECK(G[0][2] == ComplexApprox(Value(0.0178403, 0.08212244)));
  CHECK(G[1][0] == ComplexApprox(Value(1.00240841, 0.12371593)));
  CHECK(G[1][1] == ComplexApprox(Value(1.62679698, -0.41080777)));
  CHECK(G[1][2] == ComplexApprox(Value(1.81324632, 0.78589013)));
  CHECK(G[2][0] == ComplexApprox(Value(-1.10994555, 0.15525902)));
  CHECK(G[2][1] == ComplexApprox(Value(-0.46335602, -0.50809713)));
  CHECK(G[2][2] == ComplexApprox(Value(-1.751199, 0.10949589)));
  CHECK(L[0] == ComplexApprox(Value(-2.06554158, 1.18145239)));
  CHECK(L[1] == ComplexApprox(Value(-5.06340536, 0.82126749)));
  CHECK(L[2] == ComplexApprox(Value(-4.82375261, -1.97943258)));

  //This is a workaround for the fact that I haven't implemented
  // evaluateLogWithSpin().  Shouldn't be needed unless we do drifted all-electron moves...
  for (int iat = 0; iat < nelec; iat++)
    dd.evalGradWithSpin(elec_, iat, SG[iat]);

  CHECK(SG[0] == ComplexApprox(Value(-1.05686704, -2.01802154)));
  CHECK(SG[1] == ComplexApprox(Value(1.18922259, 2.80414598)));
  CHECK(SG[2] == ComplexApprox(Value(-0.62617675, -0.51093984)));

  Grad g_singleeval(0.0);
  g_singleeval = dd.evalGrad(elec_, 1);

  CHECK(g_singleeval[0] == ComplexApprox(G[1][0]));
  CHECK(g_singleeval[1] == ComplexApprox(G[1][1]));
  CHECK(g_singleeval[2] == ComplexApprox(G[1][2]));


  //And now we're going to propose a trial spin+particle move and check the ratio and gradients at the
  //new location.
  //
  elec_.makeMoveAndCheckWithSpin(1, dr, ds);

  Value ratio_new;
  Value spingrad_new;
  Grad grad_new;

  //This tests ratio only evaluation.  Indirectly a call to evaluate(P,iat)
  ratio_new = dd.ratio(elec_, 1);
  CHECK(ratio_new == ComplexApprox(Value(1.7472917722050971, 1.1900872950904169)));

  ratio_new = dd.ratioGrad(elec_, 1, grad_new);
  CHECK(ratio_new == ComplexApprox(Value(1.7472917722050971, 1.1900872950904169)));
  CHECK(grad_new[0] == ComplexApprox(Value(0.5496675534224996, -0.07968022499097227)));
  CHECK(grad_new[1] == ComplexApprox(Value(0.4927399293808675, -0.29971549854643653)));
  CHECK(grad_new[2] == ComplexApprox(Value(1.2792642963632226, 0.12110307514989149)));

  grad_new     = 0;
  spingrad_new = 0;
  ratio_new    = dd.ratioGradWithSpin(elec_, 1, grad_new, spingrad_new);
  CHECK(ratio_new == ComplexApprox(Value(1.7472917722050971, 1.1900872950904169)));
  CHECK(grad_new[0] == ComplexApprox(Value(0.5496675534224996, -0.07968022499097227)));
  CHECK(grad_new[1] == ComplexApprox(Value(0.4927399293808675, -0.29971549854643653)));
  CHECK(grad_new[2] == ComplexApprox(Value(1.2792642963632226, 0.12110307514989149)));
  CHECK(spingrad_new == ComplexApprox(Value(1.164708841479661, 0.9576425115390172)));


  //Cool.  Now we test the transition between rejecting a move and accepting a move.
  //Reject the move first.  We want to see if everything stays the same.  evalGrad and evalSpinGrad for ease of use.

  elec_.rejectMove(1);
  //Going to check evalGrad and evalGradWithSpin for simplicity.
  g_singleeval = dd.evalGrad(elec_, 1);
  CHECK(g_singleeval[0] == ComplexApprox(G[1][0]));
  CHECK(g_singleeval[1] == ComplexApprox(G[1][1]));
  CHECK(g_singleeval[2] == ComplexApprox(G[1][2]));

  Value spingrad_old_test;
  g_singleeval = dd.evalGradWithSpin(elec_, 1, spingrad_old_test);

  CHECK(spingrad_old_test == ComplexApprox(SG[1]));
  CHECK(g_singleeval[0] == ComplexApprox(G[1][0]));
  CHECK(g_singleeval[1] == ComplexApprox(G[1][1]));
  CHECK(g_singleeval[2] == ComplexApprox(G[1][2]));

  //Now we test what happens if we accept a move...
  elec_.makeMoveAndCheckWithSpin(1, dr, ds);
  elec_.acceptMove(1);

  LogValue lognew(0.0);
  G      = 0.0; //evalauteLog += onto the G and L arguments.  So we zero them out.
  L      = 0.0;
  SG     = 0.0;
  WaveFunctionComponent::LogGL log_gl_new;
  log_gl_new.G = G;
  log_gl_new.L = L;
  lognew = dd.evaluateLog(elec_, log_gl_new);
  G            = log_gl_new.G;
  L            = log_gl_new.L;

  for (int iat = 0; iat < nelec; iat++)
    dd.evalGradWithSpin(elec_, iat, SG[iat]);
  //logval for the new configuration has been computed with python.
  //The others reference values are computed earlier in this section.  New values equal the previous
  // "new values" associated with the previous trial moves.
  CHECK(lognew == ComplexApprox(Value(-0.41337396772929913, 1.4774106123071726)));
  CHECK(G[1][0] == ComplexApprox(grad_new[0]));
  CHECK(G[1][1] == ComplexApprox(grad_new[1]));
  CHECK(G[1][2] == ComplexApprox(grad_new[2]));
  CHECK(SG[1] == ComplexApprox(spingrad_new));

  //move back to original config
  elec_.makeMoveAndCheckWithSpin(1, -dr, -ds);
  elec_.acceptMove(1);
  dd.acceptMove(elec_, 1, true);

  //test batched APIs
  ResourceCollection pset_res("test_pset_res");
  ResourceCollection wfc_res("test_wfc_res");

  elec_.createResource(pset_res);
  sd.createResource(wfc_res);

  ParticleSet elec_clone(elec_);
  std::unique_ptr<WaveFunctionComponent> sd_clone(sd.makeClone(elec_clone));

  RefVectorWithLeader<ParticleSet> p_ref_list(elec_, {elec_, elec_clone});
  RefVectorWithLeader<WaveFunctionComponent> sd_ref_list(sd, {sd, *sd_clone});

  ResourceCollectionTeamLock<ParticleSet> mw_pset_lock(pset_res, p_ref_list);
  ResourceCollectionTeamLock<WaveFunctionComponent> mw_wfc_lock(wfc_res, sd_ref_list);

  G = 0;
  L = 0;
  ParticleGradient G2;
  ParticleLaplacian L2;
  G2.resize(nelec);
  L2.resize(nelec);

  //Check initial values for both walkers
  WaveFunctionComponent::LogGL log_gl_mw, log_gl_mw2;
  log_gl_mw.G  = G;
  log_gl_mw.L  = L;
  log_gl_mw2.G = G2;
  log_gl_mw2.L = L2;
  RefVector<WaveFunctionComponent::LogGL> log_gl_list = {log_gl_mw, log_gl_mw2};
  ParticleSet::mw_update(p_ref_list);
  sd.mw_evaluateLog(sd_ref_list, p_ref_list, log_gl_list);
  for (int iw = 0; iw < sd_ref_list.size(); iw++)
  {
    PsiValue ref = sd_ref_list[iw].getValue();
    CHECK(std::log(ref) == ComplexApprox(Value(-1.1619939279564413, 0.8794794652468605)));
    CHECK(log_gl_list[iw].get().G[0][0] == ComplexApprox(Value(0.13416635, 0.2468612)));
    CHECK(log_gl_list[iw].get().G[0][1] == ComplexApprox(Value(-1.1165475, 0.71497753)));
    CHECK(log_gl_list[iw].get().G[0][2] == ComplexApprox(Value(0.0178403, 0.08212244)));
    CHECK(log_gl_list[iw].get().G[1][0] == ComplexApprox(Value(1.00240841, 0.12371593)));
    CHECK(log_gl_list[iw].get().G[1][1] == ComplexApprox(Value(1.62679698, -0.41080777)));
    CHECK(log_gl_list[iw].get().G[1][2] == ComplexApprox(Value(1.81324632, 0.78589013)));
    CHECK(log_gl_list[iw].get().G[2][0] == ComplexApprox(Value(-1.10994555, 0.15525902)));
    CHECK(log_gl_list[iw].get().G[2][1] == ComplexApprox(Value(-0.46335602, -0.50809713)));
    CHECK(log_gl_list[iw].get().G[2][2] == ComplexApprox(Value(-1.751199, 0.10949589)));
    CHECK(log_gl_list[iw].get().L[0] == ComplexApprox(Value(-2.06554158, 1.18145239)));
    CHECK(log_gl_list[iw].get().L[1] == ComplexApprox(Value(-5.06340536, 0.82126749)));
    CHECK(log_gl_list[iw].get().L[2] == ComplexApprox(Value(-4.82375261, -1.97943258)));
  }

  //Move particle 1 in each walker
  MCCoords<CoordsType::POS_SPIN> displs(2);
  displs.positions = {dr, dr};
  displs.spins     = {ds, ds};
  ParticleSet::mw_makeMove(p_ref_list, 1, displs);

  //Check ratios and grads for both walkers for proposed move
  std::vector<PsiValue> ratios(2);
  std::vector<Grad> grads(2);
  std::vector<Complex> spingrads(2);
  sd.mw_ratioGrad(sd_ref_list, p_ref_list, 1, ratios, grads);
  for (int iw = 0; iw < grads.size(); iw++)
  {
    CHECK(ratios[iw] == ComplexApprox(Value(1.7472917722050971, 1.1900872950904169)));
    CHECK(grads[iw][0] == ComplexApprox(Value(0.5496675534224996, -0.07968022499097227)));
    CHECK(grads[iw][1] == ComplexApprox(Value(0.4927399293808675, -0.29971549854643653)));
    CHECK(grads[iw][2] == ComplexApprox(Value(1.2792642963632226, 0.12110307514989149)));
  }

  std::fill(ratios.begin(), ratios.end(), 0);
  std::fill(grads.begin(), grads.end(), 0);
  sd.mw_ratioGradWithSpin(sd_ref_list, p_ref_list, 1, ratios, grads, spingrads);
  for (int iw = 0; iw < grads.size(); iw++)
  {
    CHECK(ratios[iw] == ComplexApprox(Value(1.7472917722050971, 1.1900872950904169)));
    CHECK(grads[iw][0] == ComplexApprox(Value(0.5496675534224996, -0.07968022499097227)));
    CHECK(grads[iw][1] == ComplexApprox(Value(0.4927399293808675, -0.29971549854643653)));
    CHECK(grads[iw][2] == ComplexApprox(Value(1.2792642963632226, 0.12110307514989149)));
    CHECK(spingrads[iw] == ComplexApprox(Value(1.164708841479661, 0.9576425115390172)));
  }

  //reject move and check for initial values for mw_evalGrad
  std::fill(grads.begin(), grads.end(), 0);
  ParticleSet::mw_accept_rejectMove<CoordsType::POS_SPIN>(p_ref_list, 1, {false, false});
  sd.mw_evalGrad(sd_ref_list, p_ref_list, 1, grads);
  for (int iw = 0; iw < grads.size(); iw++)
  {
    CHECK(grads[iw][0] == ComplexApprox(log_gl_list[iw].get().G[1][0]));
    CHECK(grads[iw][1] == ComplexApprox(log_gl_list[iw].get().G[1][1]));
    CHECK(grads[iw][2] == ComplexApprox(log_gl_list[iw].get().G[1][2]));
  }

  std::fill(grads.begin(), grads.end(), 0);
  std::fill(spingrads.begin(), spingrads.end(), 0);
  sd.mw_evalGradWithSpin(sd_ref_list, p_ref_list, 1, grads, spingrads);
  for (int iw = 0; iw < grads.size(); iw++)
  {
    CHECK(grads[iw][0] == ComplexApprox(log_gl_list[iw].get().G[1][0]));
    CHECK(grads[iw][1] == ComplexApprox(log_gl_list[iw].get().G[1][1]));
    CHECK(grads[iw][2] == ComplexApprox(log_gl_list[iw].get().G[1][2]));
    CHECK(spingrads[iw] == ComplexApprox(Value(1.18922259, 2.80414598)));
  }

  //now make and accept move, checking new values
  ParticleSet::mw_makeMove(p_ref_list, 1, displs);
  ParticleSet::mw_accept_rejectMove<CoordsType::POS_SPIN>(p_ref_list, 1, {true, true});

  log_gl_mw.reset();
  log_gl_mw2.reset();
  sd.mw_evaluateLog(sd_ref_list, p_ref_list, log_gl_list);
  for (int iw = 0; iw < sd_ref_list.size(); iw++)
  {
    PsiValue ref = sd_ref_list[iw].getValue();
    CHECK(std::log(ref) == ComplexApprox(Value(-0.41337396772929913, 1.4774106123071726)));
    CHECK(log_gl_list[iw].get().G[1][0] == ComplexApprox(Value(0.5496675534224996, -0.07968022499097227)));
    CHECK(log_gl_list[iw].get().G[1][1] == ComplexApprox(Value(0.4927399293808675, -0.29971549854643653)));
    CHECK(log_gl_list[iw].get().G[1][2] == ComplexApprox(Value(1.2792642963632226, 0.12110307514989149)));
  }

  sd.mw_evalGradWithSpin(sd_ref_list, p_ref_list, 1, grads, spingrads);
  for (int iw = 0; iw < grads.size(); iw++)
    CHECK(spingrads[iw] == ComplexApprox(Value(1.164708841479661, 0.9576425115390172)));

  sd.mw_evalGrad(sd_ref_list, p_ref_list, 1, grads);
  for (int iw = 0; iw < grads.size(); iw++)
  {
    CHECK(grads[iw][0] == ComplexApprox(Value(0.5496675534224996, -0.07968022499097227)));
    CHECK(grads[iw][1] == ComplexApprox(Value(0.4927399293808675, -0.29971549854643653)));
    CHECK(grads[iw][2] == ComplexApprox(Value(1.2792642963632226, 0.12110307514989149)));
  }

  //Move particle 1 back and accept the move in the determinants as well.
  //With delay_rank > 1, this update is still pending when the gradients are evaluated below.
  displs.positions = {-dr, -dr};
  displs.spins     = {-ds, -ds};
  ParticleSet::mw_makeMove(p_ref_list, 1, displs);
  sd.mw_ratioGradWithSpin(sd_ref_list, p_ref_list, 1, ratios, grads, spingrads);
  sd.mw_accept_rejectMove(sd_ref_list, p_ref_list, 1, {true, true}, true);
  ParticleSet::mw_accept_rejectMove<CoordsType::POS_SPIN>(p_ref_list, 1, {true, true});

  //All the gradients must be back to their initial values
  const std::vector<Grad> grads_ref =
      {{Value(0.13416635, 0.2468612), Value(-1.1165475, 0.71497753), Value(0.0178403, 0.08212244)},
       {Value(1.00240841, 0.12371593), Value(1.62679698, -0.41080777), Value(1.81324632, 0.78589013)},
       {Value(-1.10994555, 0.15525902), Value(-0.46335602, -0.50809713), Value(-1.751199, 0.10949589)}};
  const std::vector<Complex> spingrads_ref = {{-1.05686704, -2.01802154},
                                              {1.18922259, 2.80414598},
                                              {-0.62617675, -0.51093984}};

  auto check_grads = [&](const std::vector<int>& iats) {
    for (const int iat : iats)
    {
      sd.mw_evalGradWithSpin(sd_ref_list, p_ref_list, iat, grads, spingrads);
      for (int iw = 0; iw < grads.size(); iw++)
      {
        CHECK(grads[iw][0] == ComplexApprox(grads_ref[iat][0]));
        CHECK(grads[iw][1] == ComplexApprox(grads_ref[iat][1]));
        CHECK(grads[iw][2] == ComplexApprox(grads_ref[iat][2]));
        CHECK(spingrads[iw] == ComplexApprox(spingrads_ref[iat]));
      }
    }
  };

  //The inverse row of particle 1 is only available again once its own update is completed
  check_grads({0, 2});
  sd.mw_completeUpdates(sd_ref_list);
  check_grads({0, 1, 2});
}

TEST_CASE("DiracDeterminantBatched_spinor_update", "[wavefunction][fermion]")
{
  // no delay and maximum delay 2
  for (const int delay_rank : {1, 2})
  {
#if defined(ENABLE_OFFLOAD) && defined(ENABLE_CUDA)
    test_DiracDeterminantBatched_spinor_update<PlatformKind::CUDA>(delay_rank, DetMatInvertor::ACCEL);
    test_DiracDeterminantBatched_spinor_update<PlatformKind::CUDA>(delay_rank, DetMatInvertor::HOST);
#endif
    test_DiracDeterminantBatched_spinor_update<PlatformKind::OMPTARGET>(delay_rank, DetMatInvertor::ACCEL);
    test_DiracDeterminantBatched_spinor_update<PlatformKind::OMPTARGET>(delay_rank, DetMatInvertor::HOST);
  }
}
#endif

TEST_CASE("DiracDeterminantBatched_FP32_vs_FP64", "[wavefunction][fermion]")
{
  using SPValue = ValueAlias<float, Value>;
  using DetDP   = DiracDeterminantBatched<PlatformKind::OMPTARGET, Value, QMCTraits::QTFull::ValueType>;
  using DetSP   = DiracDeterminantBatched<PlatformKind::OMPTARGET, SPValue, QMCTraits::QTFull::ValueType>;

  const int norb = 3;
  for (const int delay_rank : {1, 2})
  {
    auto spo_dp = std::make_unique<FakeSPO<Value>>(norb);
    auto spo_sp = std::make_unique<FakeSPO<Value>>(norb);
    DetDP det_dp0(*spo_dp, 0, norb, delay_rank);
    DetDP det_dp1(*spo_dp, 0, norb, delay_rank);
    DetSP det_sp0(*spo_sp, 0, norb, delay_rank);
    DetSP det_sp1(*spo_sp, 0, norb, delay_rank);

    const SimulationCell simulation_cell;
    ParticleSet elec_dp0(simulation_cell), elec_dp1(simulation_cell);
    ParticleSet elec_sp0(simulation_cell), elec_sp1(simulation_cell);
    elec_dp0.create({norb});
    elec_dp1.create({norb});
    elec_sp0.create({norb});
    elec_sp1.create({norb});

    // Multi-walker evaluation with ResourceCollection
    ResourceCollection res_dp("det_dp_res"), res_sp("det_sp_res");
    det_dp0.createResource(res_dp);
    det_sp0.createResource(res_sp);

    RefVectorWithLeader<WaveFunctionComponent> wfc_dp(det_dp0, {det_dp0, det_dp1});
    RefVectorWithLeader<WaveFunctionComponent> wfc_sp(det_sp0, {det_sp0, det_sp1});
    RefVectorWithLeader<ParticleSet> p_dp(elec_dp0, {elec_dp0, elec_dp1});
    RefVectorWithLeader<ParticleSet> p_sp(elec_sp0, {elec_sp0, elec_sp1});

    ResourceCollectionTeamLock<WaveFunctionComponent> lock_dp(res_dp, wfc_dp);
    ResourceCollectionTeamLock<WaveFunctionComponent> lock_sp(res_sp, wfc_sp);

    WaveFunctionComponent::LogGL gl_dp0, gl_dp1;
    WaveFunctionComponent::LogGL gl_sp0, gl_sp1;
    gl_dp0.resize(norb);
    gl_dp1.resize(norb);
    gl_sp0.resize(norb);
    gl_sp1.resize(norb);
    gl_dp0.reset();
    gl_dp1.reset();
    gl_sp0.reset();
    gl_sp1.reset();
    RefVector<WaveFunctionComponent::LogGL> gl_dp_list = {gl_dp0, gl_dp1};
    RefVector<WaveFunctionComponent::LogGL> gl_sp_list = {gl_sp0, gl_sp1};

    det_dp0.mw_evaluateLog(wfc_dp, p_dp, gl_dp_list);
    det_sp0.mw_evaluateLog(wfc_sp, p_sp, gl_sp_list);
    for (int iw = 0; iw < 2; ++iw)
    {
      CHECK(wfc_sp[iw].get_log_value() == LogComplexApprox(wfc_dp[iw].get_log_value()).epsilon(1e-4));
      for (int i = 0; i < norb; ++i)
      {
        for (int d = 0; d < OHMMS_DIM; ++d)
          CHECK(gl_sp_list[iw].get().G[i][d] == ValueApprox(gl_dp_list[iw].get().G[i][d]).epsilon(1e-4));
        CHECK(gl_sp_list[iw].get().L[i] == ValueApprox(gl_dp_list[iw].get().L[i]).epsilon(1e-4));
      }
    }

    // mw_evalGrad
    std::vector<Grad> g_dp(2), g_sp(2);
    det_dp0.mw_evalGrad(wfc_dp, p_dp, 0, g_dp);
    det_sp0.mw_evalGrad(wfc_sp, p_sp, 0, g_sp);
    for (int iw = 0; iw < 2; ++iw)
      for (int d = 0; d < OHMMS_DIM; ++d)
        CHECK(g_sp[iw][d] == ValueApprox(g_dp[iw][d]).epsilon(1e-4));

    // mw_ratioGrad + mw_accept_rejectMove + mw_completeUpdates
    std::vector<PsiValue> ratios_dp(2), ratios_sp(2);
    det_dp0.mw_ratioGrad(wfc_dp, p_dp, 0, ratios_dp, g_dp);
    det_sp0.mw_ratioGrad(wfc_sp, p_sp, 0, ratios_sp, g_sp);
    for (int iw = 0; iw < 2; ++iw)
    {
      CHECK(ratios_sp[iw] == ValueApprox(ratios_dp[iw]).epsilon(1e-4));
      for (int d = 0; d < OHMMS_DIM; ++d)
        CHECK(g_sp[iw][d] == ValueApprox(g_dp[iw][d]).epsilon(1e-4));
    }

    det_dp0.mw_accept_rejectMove(wfc_dp, p_dp, 0, {true, false}, true);
    det_sp0.mw_accept_rejectMove(wfc_sp, p_sp, 0, {true, false}, true);
    det_dp0.mw_completeUpdates(wfc_dp);
    det_sp0.mw_completeUpdates(wfc_sp);
    for (int iw = 0; iw < 2; ++iw)
      CHECK(wfc_sp[iw].get_log_value() == LogComplexApprox(wfc_dp[iw].get_log_value()).epsilon(1e-4));

    // mw_evaluateRatios
    VirtualParticleSet vp_dp0(elec_dp0), vp_dp1(elec_dp1);
    VirtualParticleSet vp_sp0(elec_sp0), vp_sp1(elec_sp1);
    Pos newpos(0.3, 0.2, 0.5);
    std::vector<Pos> deltas = {newpos - elec_dp0.R[1], Pos(0.2, 0.5, 0.3) - elec_dp0.R[1]};
    vp_dp0.makeMoves(elec_dp0, 1, deltas);
    vp_dp1.makeMoves(elec_dp1, 1, deltas);
    vp_sp0.makeMoves(elec_sp0, 1, deltas);
    vp_sp1.makeMoves(elec_sp1, 1, deltas);
    RefVectorWithLeader<const VirtualParticleSet> vp_dp(vp_dp0, {vp_dp0, vp_dp1});
    RefVectorWithLeader<const VirtualParticleSet> vp_sp(vp_sp0, {vp_sp0, vp_sp1});
    std::vector<std::vector<Value>> vp_ratios_dp(2, std::vector<Value>(2));
    std::vector<std::vector<Value>> vp_ratios_sp(2, std::vector<Value>(2));
    det_dp0.mw_evaluateRatios(wfc_dp, vp_dp, vp_ratios_dp);
    det_sp0.mw_evaluateRatios(wfc_sp, vp_sp, vp_ratios_sp);
    for (int iw = 0; iw < 2; ++iw)
      for (size_t q = 0; q < 2; ++q)
        CHECK(vp_ratios_sp[iw][q] == ValueApprox(vp_ratios_dp[iw][q]).epsilon(1e-4));
  }
}
} // namespace qmcplusplus

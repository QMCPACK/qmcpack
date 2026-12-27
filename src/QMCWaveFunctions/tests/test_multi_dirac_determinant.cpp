//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2019 QMCPACK developers.
//
// File developed by: Peter Doak, doakpw@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Peter Doak, doakpw@ornl.gov, Oak Ridge National Laboratory
//////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_test_macros.hpp>
#include "Utilities/for_testing/Catch2Approx.h"

#include "OhmmsPETE/OhmmsMatrix.h"
#include "Particle/ParticleSet.h"
#include "Particle/VirtualParticleSet.h"
#include "QMCWaveFunctions/ElectronGas/FreeOrbital.h"
#include "QMCWaveFunctions/Fermion/MultiDiracDeterminant.h"
#include "QMCWaveFunctions/Fermion/MultiDiracDeterminantAdjoint.h"
#include "ResourceCollection.h"

//#include <stdio.h>
#include <string>

using std::string;


namespace qmcplusplus
{
template<class T>
class TestSmallMatrixDetCalculator
{
  template<typename DT>
  using OffloadMatrix = Matrix<DT, OffloadPinnedAllocator<DT>>;

  SmallMatrixDetCalculator<double> MDDC;
  OffloadMatrix<double> dots;
  std::vector<int> it_things;

public:
  void build_interal_data(int dim_size)
  {
    MDDC.resize(dim_size);
    dots.resize(dim_size, dim_size);
    it_things.resize(2 * dim_size);

    double n = 0.0;
    int i    = 0;
    //Just making some non trivial data
    for (auto& m : dots)
    {
      if (++i % 2 != 0)
        m = -n / (T)dim_size;
      else
        m = n / (T)dim_size;
      if (n > (T)dim_size - 0.5)
        n = 0.0;
      else
        n += 1.0;
    }

    for (size_t i = 0; i < dim_size; i++)
      it_things[i] = it_things[i + dim_size] = i;
  }

  T generic_evaluate(int dim_size)
  {
    build_interal_data(dim_size);
    return MDDC.evaluate(dots, it_things.data(), dim_size);
  }

  template<unsigned EXT_LEVEL>
  T customized_evaluate()
  {
    build_interal_data(EXT_LEVEL);
    return calcSmallDeterminant(EXT_LEVEL, dots.data(), it_things.data(), dots.cols());
  }
};

/** Simple synthetic test case will trip on changes in this method.
 */
TEST_CASE("SmallMatrixDetCalculator::evaluate-Small", "[wavefunction][fermion][multidet]")
{
  TestSmallMatrixDetCalculator<double> double_test;
  CHECK(double_test.generic_evaluate(1) == Approx(0.0));
  CHECK(double_test.generic_evaluate(2) == Approx(0.5));
  CHECK(double_test.generic_evaluate(3) == Approx(-0.7407407407));
  CHECK(double_test.generic_evaluate(4) == Approx(-0.87890625));
  CHECK(double_test.generic_evaluate(5) == Approx(-0.96768));

  CHECK(double_test.customized_evaluate<1>() == Approx(0.0));
  CHECK(double_test.customized_evaluate<2>() == Approx(0.5));
  CHECK(double_test.customized_evaluate<3>() == Approx(-0.7407407407));
  CHECK(double_test.customized_evaluate<4>() == Approx(-0.87890625));
  CHECK(double_test.customized_evaluate<5>() == Approx(-0.96768));

  CHECK(double_test.generic_evaluate(1 << 3) == Approx(-1.1086723208));
  CHECK(double_test.generic_evaluate(1 << 7) == Approx(-1.3432116824));
  CHECK(double_test.generic_evaluate(1 << 12) == Approx(-1.3586431786));
}

/** Excitation levels from 6 up are computed on the host even if the lower levels are offloaded.
 * At every level, the multi-walker ratios and gradients must match the single-walker ones.
 */
TEST_CASE("MultiDiracDeterminant multi-walker high excitation", "[wavefunction][fermion][multidet]")
{
  using ValueType = QMCTraits::ValueType;
  using GradType  = QMCTraits::GradType;
  using PosType   = QMCTraits::PosType;

  const int nelec = 8;
  const int norb  = 16;

  const SimulationCell simulation_cell;
  ParticleSet elec(simulation_cell);
  elec.setName("e");
  elec.create({nelec});
  elec.R[0] = {0.2, 0.5, 0.8};
  elec.R[1] = {1.3, 0.4, 1.9};
  elec.R[2] = {2.5, 1.1, 0.3};
  elec.R[3] = {0.7, 2.2, 1.4};
  elec.R[4] = {1.8, 2.7, 2.6};
  elec.R[5] = {3.1, 0.9, 2.1};
  elec.R[6] = {2.2, 3.0, 1.0};
  elec.R[7] = {0.9, 1.6, 3.3};
  elec.update();

  ParticleSet elec2(elec);
  for (int i = 0; i < nelec; i++)
    elec2.R[i] += PosType(0.05 * i, -0.03 * i, 0.04);
  elec2.update();

  std::vector<PosType> kpts;
  kpts.reserve(norb);
  for (int ix = 0; ix < 2; ++ix)
    for (int iy = 0; iy < 2; ++iy)
      for (int iz = 0; iz < 4; ++iz)
        kpts.emplace_back(1.7 * ix + 0.3 * iz, 1.9 * iy + 0.4 * ix, 1.3 * iz + 0.2 * iy);

  // excitation levels 0, 1, 6, 6 and 8
  std::vector<ci_configuration2> cfgs(5);
  cfgs[0].occup = {0, 1, 2, 3, 4, 5, 6, 7};
  cfgs[1].occup = {0, 1, 2, 3, 4, 5, 6, 8};
  cfgs[2].occup = {0, 1, 8, 9, 10, 11, 12, 13};
  cfgs[3].occup = {2, 3, 9, 10, 11, 12, 14, 15};
  cfgs[4].occup = {8, 9, 10, 11, 12, 13, 14, 15};

  const std::vector<size_t> C2_in = {0, 1, 2, 3, 4};
  std::vector<size_t> C2_sorted;

  MultiDiracDeterminant det(std::make_unique<FreeOrbital>("free_orb", kpts), false, 0, nelec);
  det.createDetData(0, cfgs, C2_in, C2_sorted);
  REQUIRE(det.getMaxExcLevel() == 8);
  REQUIRE(det.getNdetPerExcLevel(6) == 2);
  MultiDiracDeterminant det2(det);
  // single-walker references
  MultiDiracDeterminant det_ref(det);
  MultiDiracDeterminant det2_ref(det);

  det.evaluateForWalkerMove(elec);
  det2.evaluateForWalkerMove(elec2);
  det_ref.evaluateForWalkerMove(elec);
  det2_ref.evaluateForWalkerMove(elec2);

  const RefVectorWithLeader<ParticleSet> p_list(elec, {elec, elec2});
  const RefVectorWithLeader<MultiDiracDeterminant> det_list(det, {det, det2});
  const RefVector<MultiDiracDeterminant> det_ref_list{det_ref, det2_ref};

  ResourceCollection det_res("test_det_res");
  det.createResource(det_res);
  ResourceCollectionTeamLock<MultiDiracDeterminant> mw_det_lock(det_res, det_list);

#if defined(MIXED_PRECISION)
  const double eps = 5e-2;
#else
  const double eps = 1e-6;
#endif

  const int nw    = det_list.size();
  const int ndets = det.getNumDets();
  const int iat   = 2;
  Matrix<ValueType, OffloadAllocator<ValueType>> mw_grads(OHMMS_DIM * nw, ndets);

  auto check_grads = [&](int iw, const Matrix<GradType>& grads_ref) {
    for (int k = 0; k < ndets; ++k)
      for (int d = 0; d < OHMMS_DIM; ++d)
        CHECK(mw_grads(OHMMS_DIM * iw + d, k) == ValueApprox(grads_ref(k, iat)[d]).epsilon(eps));
  };

  auto check_ratios = [&](int iw) {
    const auto& ratios     = det_list[iw].getNewRatiosToRefDet();
    const auto& ratios_ref = det_ref_list[iw].get().getNewRatiosToRefDet();
    for (int k = 0; k < ndets; ++k)
      CHECK(ratios[k] == ValueApprox(ratios_ref[k]).epsilon(eps));
  };

  // gradients at the current positions
  MultiDiracDeterminant::mw_evaluateGrads(det_list, p_list, iat, mw_grads);
  mw_grads.updateFrom();
  for (int iw = 0; iw < nw; ++iw)
  {
    det_ref_list[iw].get().evaluateGrads(p_list[iw], iat);
    check_grads(iw, det_ref_list[iw].get().getGrads());
  }

  // ratios of a proposed move
  const PosType disp(0.08, -0.06, 0.05);
  for (int iw = 0; iw < nw; ++iw)
    p_list[iw].makeMove(iat, disp);

  MultiDiracDeterminant::mw_evaluateDetsForPtclMove(det_list, p_list, iat);
  for (int iw = 0; iw < nw; ++iw)
  {
    det_ref_list[iw].get().evaluateDetsForPtclMove(p_list[iw], iat);
    check_ratios(iw);
  }

  // ratios and gradients of a different proposed move
  const PosType disp2(-0.07, 0.09, -0.04);
  for (int iw = 0; iw < nw; ++iw)
  {
    p_list[iw].rejectMove(iat);
    p_list[iw].makeMove(iat, disp2);
  }

  MultiDiracDeterminant::mw_evaluateDetsAndGradsForPtclMove(det_list, p_list, iat, mw_grads);
  mw_grads.updateFrom();
  for (int iw = 0; iw < nw; ++iw)
  {
    det_ref_list[iw].get().evaluateDetsAndGradsForPtclMove(p_list[iw], iat);
    check_ratios(iw);
    check_grads(iw, det_ref_list[iw].get().getNewGrads());
  }
}

TEST_CASE("MultiDiracDeterminantAdjoint", "[wavefunction]")
{
  using PosType   = ParticleSet::PosType;
  using RealType  = ParticleSet::RealType;
  using ValueType = ParticleSet::ValueType;
  using GradType  = ParticleSet::GradType;
  using PsiValue  = MultiDiracDeterminantAdjoint::PsiValue;
  using LogValue  = MultiDiracDeterminantAdjoint::LogValue;

  SimulationCell simulation_cell;
  ParticleSet elec(simulation_cell);
  elec.setName("e");
  elec.create({4});
  elec.R[0] = {0.4, 0.7, 1.1};
  elec.R[1] = {1.8, 0.3, 2.5};
  elec.R[2] = {3.2, 1.9, 0.6};
  elec.R[3] = {2.3, 4.1, 3.7};
  elec.update();

  // 9 plane-wave k-points for 4 electrons (covers excitations n = 0, 1, 2, 3, 4)
  std::vector<PosType> kpts = {
      {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0},
      {0.0, 0.0, 1.0}, {1.0, 1.0, 0.0}, {1.0, 0.0, 1.0},
      {0.0, 1.0, 1.0}, {1.0, 1.0, 1.0}, {2.0, 0.0, 0.0},
  };

  // 5 unique configurations: ref (n=0), single (n=1), double (n=2), triple (n=3), quad (n=4)
  std::vector<ci_configuration2> configs(5);
  configs[0].occup = {0, 1, 2, 3};
  configs[1].occup = {0, 1, 2, 4};
  configs[2].occup = {0, 1, 4, 5};
  configs[3].occup = {0, 4, 5, 6};
  configs[4].occup = {4, 5, 6, 7};

  std::vector<size_t> C2nodes_in = {0, 1, 2, 3, 4};
  std::vector<size_t> C2nodes_sorted;

  auto spo = std::make_unique<FreeOrbital>("free_spo", kpts);
  MultiDiracDeterminantAdjoint det(std::move(spo), false, 0, 4);
  det.createDetData(0, configs, C2nodes_in, C2nodes_sorted);

  Vector<ValueType> eff_C(5);
  eff_C[C2nodes_sorted[0]] = ValueType(0.75);
  eff_C[C2nodes_sorted[1]] = ValueType(-0.22);
  eff_C[C2nodes_sorted[2]] = ValueType(0.18);
  eff_C[C2nodes_sorted[3]] = ValueType(-0.14);
  eff_C[C2nodes_sorted[4]] = ValueType(0.11);

  det.evaluateForWalkerMove(elec, true);
  det.buildAdjoint(eff_C, false);

  // Reference clone for fresh evaluations
  ParticleSet elec_ref(elec);
  MultiDiracDeterminantAdjoint det_ref(det);
  det_ref.evaluateForWalkerMove(elec_ref, true);
  det_ref.buildAdjoint(eff_C, false);

  auto evalTotalLog = [&](MultiDiracDeterminantAdjoint& d) {
    return convertValueToLog(d.getRAdjoint()) + d.getLogValueRefDet();
  };

#if defined(MIXED_PRECISION)
  const double eps = 5e-3;
#else
  const double eps = 1e-6;
#endif

  // 1) All-particle gradients/Laplacians match single-particle evalGradFromAdjoint
  ParticleSet::ParticleGradient G_all(4);
  ParticleSet::ParticleLaplacian L_all(4);
  det.evalGradLaplAllFromAdjoint(G_all, L_all);
  for (int iat = 0; iat < 4; ++iat)
  {
    const GradType g = det.evalGradFromAdjoint(iat);
    for (int d = 0; d < OHMMS_DIM; ++d)
      CHECK(g[d] == ValueApprox(G_all[iat][d]).epsilon(eps));
  }

  // 2) Proposed move (ratio + ratioGrad) and restore() must have zero side effects
  const LogValue log_init = evalTotalLog(det);
  const PosType disp(0.12, -0.09, 0.07);
  elec_ref.R[1] = elec.R[1] + disp;
  elec_ref.update();
  det_ref.evaluateForWalkerMove(elec_ref, true);
  det_ref.buildAdjoint(eff_C, false);
  const LogValue log_moved = evalTotalLog(det_ref);
  const PsiValue exp_ratio = LogToValue<PsiValue>::convert(log_moved - log_init);
  const GradType exp_grad  = det_ref.evalGradFromAdjoint(1);

  elec.makeMove(1, disp);
  const PsiValue r1 = det.evalRatioFromAdjoint(elec, 1);
  CHECK(r1 == ValueApprox(exp_ratio).epsilon(eps));
  GradType g_new;
  const PsiValue r2 = det.evalRatioGradFromAdjoint(elec, 1, g_new);
  CHECK(r2 == ValueApprox(exp_ratio).epsilon(eps));
  for (int d = 0; d < OHMMS_DIM; ++d)
    CHECK(g_new[d] == ValueApprox(exp_grad[d]).epsilon(eps));

  det.restore(1);
  elec.rejectMove(1);
  const GradType g_after_rej = det.evalGradFromAdjoint(1);
  for (int d = 0; d < OHMMS_DIM; ++d)
    CHECK(g_after_rej[d] == ValueApprox(G_all[1][d]).epsilon(eps));

  // 3) NLPP VirtualParticleSet ratios
  VirtualParticleSet VP(elec);
  std::vector<PosType> vp_displs = {disp, PosType(-0.08, 0.11, -0.05)};
  VP.makeMoves(elec, 1, vp_displs);
  std::vector<ValueType> vp_ratios(2);
  det.evalRatiosVPFromAdjoint(VP, vp_ratios);
  CHECK(vp_ratios[0] == ValueApprox(static_cast<ValueType>(exp_ratio)).epsilon(eps));

  // 4) acceptMove + buildAdjoint(eff_C, true) matches fresh evaluation
  elec.makeMove(1, disp);
  det.evalRatioGradFromAdjoint(elec, 1, g_new);
  det.acceptMove(elec, 1);
  elec.acceptMove(1);
  det.buildAdjoint(eff_C, true);
  CHECK(evalTotalLog(det) == LogComplexApprox(log_moved).epsilon(eps));
  const GradType g_after_acc = det.evalGradFromAdjoint(1);
  for (int d = 0; d < OHMMS_DIM; ++d)
    CHECK(g_after_acc[d] == ValueApprox(exp_grad[d]).epsilon(eps));

  // 5) Buffer round-trip (registerData / updateBuffer / copyFromBuffer)
  MultiDiracDeterminantAdjoint::WFBufferType buf;
  det.registerData(elec, buf);
  buf.allocate();
  buf.rewind();
  det.updateBuffer(elec, buf, false);
  buf.rewind();
  MultiDiracDeterminantAdjoint det_buf(det);
  det_buf.copyFromBuffer(elec, buf);
  det_buf.buildAdjoint(eff_C, false);
  CHECK(evalTotalLog(det_buf) == LogComplexApprox(log_moved).epsilon(eps));
  const GradType g_buf = det_buf.evalGradFromAdjoint(1);
  for (int d = 0; d < OHMMS_DIM; ++d)
    CHECK(g_buf[d] == ValueApprox(exp_grad[d]).epsilon(eps));

  // 6) Ratio-only move (usedrift=no) followed by updateBuffer(fromscratch=false) must refresh SPO derivatives
  const PosType disp2(-0.06, 0.08, -0.05);
  elec_ref.R[2] = elec.R[2] + disp2;
  elec_ref.update();
  det_ref.evaluateForWalkerMove(elec_ref, true);
  det_ref.buildAdjoint(eff_C, false);
  const GradType exp_grad2 = det_ref.evalGradFromAdjoint(2);

  elec.makeMove(2, disp2);
  det.evalRatioFromAdjoint(elec, 2);
  det.acceptMove(elec, 2);
  elec.acceptMove(2);
  buf.rewind();
  det.updateBuffer(elec, buf, false);
  det.buildAdjoint(eff_C, false);
  const GradType g_after_ratio_update = det.evalGradFromAdjoint(2);
  for (int d = 0; d < OHMMS_DIM; ++d)
    CHECK(g_after_ratio_update[d] == ValueApprox(exp_grad2[d]).epsilon(eps));
}

TEST_CASE("MultiDiracDeterminantAdjoint near reference node", "[wavefunction]")
{
  using ValueType = QMCTraits::ValueType;
  using GradType  = QMCTraits::GradType;
  using PosType   = QMCTraits::PosType;
  using PsiValue  = MultiDiracDeterminantAdjoint::PsiValue;

  // Minimal 2-orbital SPO: phi_0(r) = x, phi_1(r) = 1 => Psi(x) = x + 0.5
  class LinearTwoOrbSPO : public SPOSet
  {
  public:
    LinearTwoOrbSPO() : SPOSet("linear_two_orb", 2) {}
    std::string getClassName() const override { return "LinearTwoOrbSPO"; }
    std::unique_ptr<SPOSet> makeClone() const override { return std::make_unique<LinearTwoOrbSPO>(); }
    void evaluateValue(const ParticleSet& P, int iat, ValueVector& psi) override
    {
      psi[0] = ValueType(P.activeR(iat)[0]);
      psi[1] = ValueType(1);
    }
    void evaluateVGL(const ParticleSet& P, int iat, ValueVector& psi, GradVector& dpsi, ValueVector& d2psi) override
    {
      psi[0]   = ValueType(P.activeR(iat)[0]);
      psi[1]   = ValueType(1);
      dpsi[0]  = GradType(ValueType(1), ValueType(0), ValueType(0));
      dpsi[1]  = GradType(ValueType(0));
      d2psi[0] = ValueType(0);
      d2psi[1] = ValueType(0);
    }
    void evaluate_notranspose(const ParticleSet& P,
                              int first,
                              int last,
                              ValueMatrix& logdet,
                              GradMatrix& dlogdet,
                              ValueMatrix& d2logdet) override
    {
      for (int i = first; i < last; ++i)
      {
        const int row       = i - first;
        logdet(row, 0)      = ValueType(P.R[i][0]);
        logdet(row, 1)      = ValueType(1);
        dlogdet(row, 0)     = GradType(ValueType(1), ValueType(0), ValueType(0));
        dlogdet(row, 1)     = GradType(ValueType(0));
        d2logdet(row, 0)    = ValueType(0);
        d2logdet(row, 1)    = ValueType(0);
      }
    }
  };

  SimulationCell simulation_cell;
  ParticleSet elec(simulation_cell);
  elec.setName("e");
  elec.create({1});
  elec.R[0] = {1.0, 0.0, 0.0};
  SpeciesSet& tspecies     = elec.getSpeciesSet();
  int upIdx                = tspecies.addSpecies("u");
  int massIdx              = tspecies.addAttribute("mass");
  tspecies(massIdx, upIdx) = 1.0;
  elec.resetGroups();
  elec.update();

  std::vector<ci_configuration2> cfgs(2);
  cfgs[0].occup = {0};
  cfgs[1].occup = {1};
  std::vector<size_t> C2_in = {0, 1};
  std::vector<size_t> C2_sorted;

  MultiDiracDeterminantAdjoint det(std::make_unique<LinearTwoOrbSPO>(), false, 0, 1);
  det.createDetData(0, cfgs, C2_in, C2_sorted);

  Vector<ValueType> eff_C(2);
  eff_C[0] = ValueType(1.0);
  eff_C[1] = ValueType(0.5);

  det.evaluateForWalkerMove(elec, true);
  det.buildAdjoint(eff_C, false);

  // Move from x = 1.0 to x = 5e-7: |r0| = 5e-7 <= node_tol_ (1e-6), while Psi(5e-7) = 0.5000005 != 0
  const double x_new   = 5e-7;
  const double exp_rat = (x_new + 0.5) / (1.0 + 0.5);
  const double exp_gx  = 1.0 / (x_new + 0.5);
  const PosType disp(x_new - 1.0, 0.0, 0.0);

  elec.makeMove(0, disp);
  const PsiValue r_val = det.evalRatioFromAdjoint(elec, 0);
  CHECK(r_val == ValueApprox(exp_rat).epsilon(1e-5));

  GradType g_new(0);
  const PsiValue r_grad = det.evalRatioGradFromAdjoint(elec, 0, g_new);
  CHECK(r_grad == ValueApprox(exp_rat).epsilon(1e-5));
  CHECK(g_new[0] == ValueApprox(exp_gx).epsilon(1e-5));
  CHECK(g_new[1] == ValueApprox(0.0));
  CHECK(g_new[2] == ValueApprox(0.0));

  // Accept move: triggers near-node invertRefDetFromPsiM + buildFullTableMatrix fallback
  det.acceptMove(elec, 0);
  elec.acceptMove(0);
  det.buildAdjoint(eff_C, true);
  const GradType g_after = det.evalGradFromAdjoint(0);
  CHECK(g_after[0] == ValueApprox(exp_gx).epsilon(1e-4));
  CHECK(g_after[1] == ValueApprox(0.0));
  CHECK(g_after[2] == ValueApprox(0.0));
}

TEST_CASE("ExcitationTree high excitations and adjoint/tangent accuracy", "[wavefunction]")
{
  using RealType = QMCTraits::RealType;
  using PsiValue = MultiDiracDeterminantAdjoint::PsiValue;

  const int nelec = 6;
  const int nvirt = 7;

  // Build a deterministic table T and tangent dT (complex when QMC_COMPLEX is defined)
  Matrix<PsiValue> T(nelec, nvirt);
  Matrix<PsiValue> dT(nelec, nvirt);
  for (int r = 0; r < nelec; ++r)
    for (int c = 0; c < nvirt; ++c)
    {
      const double re  = std::sin(0.37 * (r + 1) + 0.71 * (c + 1)) + 0.25 * (r == c ? 1.0 : 0.0);
      const double dre = std::cos(0.53 * (r + 1) - 0.29 * (c + 1));
#if defined(QMC_COMPLEX)
      const double im  = std::cos(0.19 * (r + 1) + 0.43 * (c + 1));
      const double dim = std::sin(0.61 * (r + 1) - 0.17 * (c + 1));
      T(r, c)          = PsiValue(re, im);
      dT(r, c)         = PsiValue(dre, dim);
#else
      T(r, c)  = PsiValue(re);
      dT(r, c) = PsiValue(dre);
#endif
    }

  // Construct detData with excitations n = 0, 1, 2, 3, 4, 5, 6 including shared prefixes and unsorted indices
  std::vector<int> det_data;
  std::vector<RealType> det_signs;
  auto push_det = [&](const std::vector<int>& rows, const std::vector<int>& cols, RealType s) {
    assert(rows.size() == cols.size());
    const int n = static_cast<int>(rows.size());
    det_data.push_back(n);
    for (int r : rows)
      det_data.push_back(r);
    for (int c : cols)
      det_data.push_back(c);
    for (int r : rows)
      det_data.push_back(r);
    det_signs.push_back(s);
  };

  push_det({}, {}, RealType(1));                                                // ref (n=0)
  push_det({0}, {1}, RealType(1));                                              // n=1
  push_det({2}, {4}, RealType(-1));                                             // n=1
  push_det({0, 1}, {1, 2}, RealType(1));                                        // n=2
  push_det({1, 0}, {3, 2}, RealType(-1));                                       // n=2 (unsorted rows & cols)
  push_det({0, 1, 2}, {0, 1, 2}, RealType(1));                                  // n=3
  push_det({0, 1, 2}, {0, 1, 3}, RealType(-1));                                 // n=3 (shares prefix with above)
  push_det({0, 1, 2, 3}, {0, 1, 2, 3}, RealType(1));                            // n=4
  push_det({0, 1, 2, 3}, {0, 1, 2, 4}, RealType(-1));                           // n=4 (shares prefix)
  push_det({3, 1, 2, 0}, {4, 2, 5, 1}, RealType(1));                            // n=4 (unsorted)
  push_det({0, 1, 2, 3, 4}, {0, 1, 2, 3, 4}, RealType(-1));                     // n=5
  push_det({0, 1, 2, 3, 4}, {0, 1, 2, 3, 5}, RealType(1));                      // n=5 (shares prefix)
  push_det({0, 1, 2, 3, 4, 5}, {0, 1, 2, 3, 4, 5}, RealType(1));                // n=6
  push_det({0, 1, 2, 3, 4, 5}, {0, 1, 2, 3, 4, 6}, RealType(-1));               // n=6 (shares prefix)

  const size_t ndets = det_signs.size();
  ExcitationTree<RealType> tree;
  tree.build(det_data, det_signs);
  CHECK(tree.getMaxLevel() == 6);
  CHECK(tree.getNumNodes() > 0);

  Vector<PsiValue> eff_C(ndets);
  for (size_t k = 0; k < ndets; ++k)
  {
#if defined(QMC_COMPLEX)
    eff_C[k] = PsiValue(0.3 * static_cast<double>(k + 1) - 1.1, -0.2 * static_cast<double>(k) + 0.5);
#else
    eff_C[k] = PsiValue(0.3 * static_cast<double>(k + 1) - 1.1);
#endif
  }

  // Reference computation via SmallMatrixDetCalculator::evaluate on n x n and (n-1) x (n-1) minors
  SmallMatrixDetCalculator<PsiValue> calc;
  calc.resize(6);
  Matrix<PsiValue, OffloadPinnedAllocator<PsiValue>> T_off(nelec, nvirt);
  for (int r = 0; r < nelec; ++r)
    for (int c = 0; c < nvirt; ++c)
      T_off(r, c) = T(r, c);
  Vector<PsiValue> ref_ratios(ndets);
  Matrix<PsiValue> ref_G(nelec, nvirt);
  ref_G = PsiValue(0);
  PsiValue ref_R = eff_C[0];
  ref_ratios[0]  = PsiValue(1);

#if defined(QMC_COMPLEX)
  const PsiValue k0(1.23, -0.45);
#else
  const PsiValue k0(1.23);
#endif
  Vector<PsiValue> ref_k_dets(ndets);
  ref_k_dets[0] = k0;

  std::vector<int> minor_idx(12);
  const int* it = det_data.data();
  for (size_t k = 0; k < ndets; ++k)
  {
    const int n = *it;
    if (k > 0)
    {
      const PsiValue det_k = calc.evaluate(T_off, it + 1, n);
      const PsiValue s_k   = static_cast<PsiValue>(det_signs[k]);
      ref_ratios[k]        = s_k * det_k;
      ref_R += eff_C[k] * ref_ratios[k];
      const int* pos = it + 1;
      const int* uno = it + 1 + n;
      PsiValue tr(0);
      for (int r = 0; r < n; ++r)
        for (int c = 0; c < n; ++c)
        {
          PsiValue cof_rc(1);
          if (n > 1)
          {
            int dst = 0;
            for (int rr = 0; rr < n; ++rr)
              if (rr != r)
                minor_idx[dst++] = pos[rr];
            for (int cc = 0; cc < n; ++cc)
              if (cc != c)
                minor_idx[dst++] = uno[cc];
            cof_rc = calc.evaluate(T_off, minor_idx.data(), n - 1);
            if ((r + c) & 1)
              cof_rc = -cof_rc;
          }
          ref_G(pos[r], uno[c]) += eff_C[k] * s_k * cof_rc;
          tr += cof_rc * dT(pos[r], uno[c]);
        }
      ref_k_dets[k] = s_k * (det_k * k0 + tr);
    }
    it += 3 * n + 1;
  }

  std::vector<PsiValue> node_val(tree.getNumNodes());
  std::vector<PsiValue> node_adj(tree.getNumNodes());
  Vector<PsiValue> tree_ratios(ndets);
  Matrix<PsiValue> tree_G(nelec, nvirt);

  const PsiValue tree_R = tree.evaluateAdjoint(T, eff_C, true, node_val, node_adj, tree_ratios, tree_G);

  CHECK(tree_R == ValueApprox(ref_R).epsilon(1e-11));
  for (size_t k = 0; k < ndets; ++k)
    CHECK(tree_ratios[k] == ValueApprox(ref_ratios[k]).epsilon(1e-11));
  for (int r = 0; r < nelec; ++r)
    for (int c = 0; c < nvirt; ++c)
      CHECK(tree_G(r, c) == ValueApprox(ref_G(r, c)).epsilon(1e-11));

  Vector<PsiValue> tree_k_dets;
  tree.evaluateForwardTangent(T, dT, k0, node_val, node_adj, tree_k_dets);
  for (size_t k = 0; k < ndets; ++k)
    CHECK(tree_k_dets[k] == ValueApprox(ref_k_dets[k]).epsilon(1e-11));

  // Verify rank-1 tangent (evaluateForwardRank1) against dense dT = a * b^T
  Vector<PsiValue> a(nelec), b(nvirt);
  Matrix<PsiValue> dT_rank1(nelec, nvirt);
  for (int r = 0; r < nelec; ++r)
    a[r] = dT(r, 0);
  for (int c = 0; c < nvirt; ++c)
    b[c] = dT(0, c);
  for (int r = 0; r < nelec; ++r)
    for (int c = 0; c < nvirt; ++c)
      dT_rank1(r, c) = a[r] * b[c];

  Vector<PsiValue> ref_rank1, tree_rank1;
  tree.evaluateForwardTangent(T, dT_rank1, k0, node_val, node_adj, ref_rank1);
  tree.evaluateForwardRank1(T, a.data(), b.data(), k0, node_val, node_adj, tree_rank1);
  for (size_t k = 0; k < ndets; ++k)
    CHECK(tree_rank1[k] == ValueApprox(ref_rank1[k]).epsilon(1e-11));
}

TEST_CASE("MultiDiracDeterminantAdjoint high excitation (n = 8)", "[wavefunction]")
{
  using ValueType = QMCTraits::ValueType;
  using RealType  = QMCTraits::RealType;
  using GradType  = QMCTraits::GradType;
  using PosType   = QMCTraits::PosType;
  using PsiValue  = MultiDiracDeterminantAdjoint::PsiValue;

  // End-to-end MultiDiracDeterminantAdjoint test with 8 electrons, 16 orbitals, and
  // two completely disjoint determinants (n = 8) plus a single excitation (n = 1)
  const int nelec = 8;
  const int norb  = 16;

  SimulationCell simulation_cell;
  ParticleSet elec(simulation_cell);
  elec.setName("e");
  elec.create({nelec});
  elec.R[0] = {0.2, 0.5, 0.8};
  elec.R[1] = {1.3, 0.4, 1.9};
  elec.R[2] = {2.5, 1.1, 0.3};
  elec.R[3] = {0.7, 2.2, 1.4};
  elec.R[4] = {1.8, 2.7, 2.6};
  elec.R[5] = {3.1, 0.9, 2.1};
  elec.R[6] = {2.2, 3.0, 1.0};
  elec.R[7] = {0.9, 1.6, 3.3};
  SpeciesSet& tspecies     = elec.getSpeciesSet();
  int upIdx                = tspecies.addSpecies("u");
  int massIdx              = tspecies.addAttribute("mass");
  tspecies(massIdx, upIdx) = 1.0;
  elec.resetGroups();
  elec.update();

  std::vector<PosType> kpts;
  kpts.reserve(norb);
  for (int ix = 0; ix < 2; ++ix)
    for (int iy = 0; iy < 2; ++iy)
      for (int iz = 0; iz < 4; ++iz)
        kpts.emplace_back(1.7 * ix + 0.3 * iz, 1.9 * iy + 0.4 * ix, 1.3 * iz + 0.2 * iy);

  std::vector<ci_configuration2> cfgs(3);
  cfgs[0].occup = {0, 1, 2, 3, 4, 5, 6, 7};
  cfgs[1].occup = {0, 1, 2, 3, 4, 5, 6, 8};       // n = 1 (in DAG)
  cfgs[2].occup = {8, 9, 10, 11, 12, 13, 14, 15}; // n = 8 (disjoint, LU path)

  std::vector<size_t> C2_in = {0, 1, 2};
  std::vector<size_t> C2_sorted;

  MultiDiracDeterminantAdjoint det(std::make_unique<FreeOrbital>("spo_hi", kpts), false, 0, nelec);
  det.createDetData(0, cfgs, C2_in, C2_sorted);

  Vector<ValueType> eff_C(3);
  eff_C[0] = ValueType(0.7);
  eff_C[1] = ValueType(-0.2);
  eff_C[2] = ValueType(0.15);

  ParticleSet elec_ref(elec);
  MultiDiracDeterminantAdjoint det_ref(det);

  det.evaluateForWalkerMove(elec, true);
  det.buildAdjoint(eff_C, false);

  auto evalTotalLog = [&](const MultiDiracDeterminantAdjoint& d) {
    return d.getLogValueRefDet() + convertValueToLog(d.getRAdjoint());
  };

#if defined(MIXED_PRECISION)
  const double eps = 5e-2;
#else
  const double eps = 1e-6;
#endif

  // Proposed move: check ratio and ratioGrad against fresh evaluateForWalkerMove
  const PosType disp(0.08, -0.06, 0.05);
  elec_ref.R[2] = elec.R[2] + disp;
  elec_ref.update();
  det_ref.evaluateForWalkerMove(elec_ref, true);
  det_ref.buildAdjoint(eff_C, false);
  const auto log_init      = evalTotalLog(det);
  const auto log_moved     = evalTotalLog(det_ref);
  const PsiValue exp_ratio = LogToValue<PsiValue>::convert(log_moved - log_init);
  const GradType exp_grad  = det_ref.evalGradFromAdjoint(2);

  elec.makeMove(2, disp);
  CHECK(det.evalRatioFromAdjoint(elec, 2) == ValueApprox(exp_ratio).epsilon(eps));
  GradType g_new(0);
  CHECK(det.evalRatioGradFromAdjoint(elec, 2, g_new) == ValueApprox(exp_ratio).epsilon(eps));
  for (int d = 0; d < OHMMS_DIM; ++d)
    CHECK(g_new[d] == ValueApprox(exp_grad[d]).epsilon(eps));

  // Accept move and verify updated log and gradient
  det.acceptMove(elec, 2);
  elec.acceptMove(2);
  det.buildAdjoint(eff_C, true);
  CHECK(evalTotalLog(det) == LogComplexApprox(log_moved).epsilon(eps));
  const GradType g_after = det.evalGradFromAdjoint(2);
  for (int d = 0; d < OHMMS_DIM; ++d)
    CHECK(g_after[d] == ValueApprox(exp_grad[d]).epsilon(eps));

  // Verify evaluateKineticDriftAllDets matches explicit per-electron grads/lapls
  ParticleSet::ParticleGradient A(nelec);
  for (int e = 0; e < nelec; ++e)
    A[e] = GradType(ValueType(0.1 * (e + 1)), ValueType(-0.05 * (e + 1)), ValueType(0.07 * (e + 1)));
  Vector<ValueType> k_dets;
  det.evaluateKineticDriftAllDets(A, k_dets);
  Matrix<GradType> all_grads;
  Matrix<ValueType> all_lapls;
  det.evaluateGradsLaplsAllDets(all_grads, all_lapls);
  for (int k = 0; k < 3; ++k)
  {
    ValueType ref_k(0);
    for (int e = 0; e < nelec; ++e)
      ref_k += ValueType(-0.5) * all_lapls(k, e) - static_cast<ValueType>(dot(A[e], all_grads(k, e)));
    CHECK(k_dets[k] == ValueApprox(ref_k).epsilon(eps));
  }
}

TEST_CASE("ExcitationTree frequency-based row ordering", "[wavefunction]")
{
  using RealType  = QMCTraits::RealType;
  using ValueType = QMCTraits::ValueType;

  // 4 doubles sharing high-index row 5 (HOMO) with distinct lower rows 0, 1, 2, 3 and cols (0, 1).
  // Ascending row order would peel off row 5 first -> 8 level-1 + 4 level-2 = 12 nodes.
  // Frequency order keeps row 5 as the shared prefix -> 2 level-1 + 4 level-2 = 6 nodes.
  std::vector<int> det_data;
  std::vector<RealType> det_signs = {RealType(1), RealType(1), RealType(-1), RealType(1), RealType(-1)};
  det_data.push_back(0);
  for (int r = 0; r < 4; ++r)
  {
    det_data.push_back(2);
    det_data.push_back(r);
    det_data.push_back(5);
    det_data.push_back(0);
    det_data.push_back(1);
    det_data.push_back(r);
    det_data.push_back(5);
  }

  ExcitationTree<RealType> tree;
  tree.build(det_data, det_signs);
  CHECK(tree.getMaxLevel() == 2);
  CHECK(tree.getNumNodes() == 6);

  Matrix<ValueType> T(6, 2);
  for (int r = 0; r < 6; ++r)
  {
    T(r, 0) = ValueType(0.3 * (r + 1) + 0.1);
    T(r, 1) = ValueType(-0.2 * (r + 1) + 0.7);
  }

  std::vector<ValueType> node_val(tree.getNumNodes());
  std::vector<ValueType> node_adj(tree.getNumNodes());
  Vector<ValueType> ratios(5);
  Vector<ValueType> eff_C(5);
  eff_C[0] = ValueType(0.5);
  eff_C[1] = ValueType(0.2);
  eff_C[2] = ValueType(-0.4);
  eff_C[3] = ValueType(0.3);
  eff_C[4] = ValueType(0.6);

  Matrix<ValueType> G(6, 2);
  const ValueType R = tree.evaluateAdjoint(T, eff_C, true, node_val, node_adj, ratios, G);

  ValueType R_ref = eff_C[0];
  Matrix<ValueType> G_ref(6, 2);
  G_ref = ValueType(0);
  for (int r = 0; r < 4; ++r)
  {
    const int k         = r + 1;
    const ValueType s_k = static_cast<ValueType>(det_signs[k]);
    const ValueType det = T(r, 0) * T(5, 1) - T(r, 1) * T(5, 0);
    CHECK(ratios[k] == ValueApprox(s_k * det));
    R_ref += eff_C[k] * s_k * det;
    const ValueType w = eff_C[k] * s_k;
    G_ref(r, 0) += w * T(5, 1);
    G_ref(r, 1) -= w * T(5, 0);
    G_ref(5, 0) -= w * T(r, 1);
    G_ref(5, 1) += w * T(r, 0);
  }
  CHECK(R == ValueApprox(R_ref));
  for (int r = 0; r < 6; ++r)
    for (int c = 0; c < 2; ++c)
      CHECK(G(r, c) == ValueApprox(G_ref(r, c)));
}

} // namespace qmcplusplus

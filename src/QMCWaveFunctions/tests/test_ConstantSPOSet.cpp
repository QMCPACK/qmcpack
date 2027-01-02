//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2023 QMCPACK developers.
//
// File developed by: Raymond Clay, rclay@sandia.gov, Sandia National Laboratories
//
// File created by: Raymond Clay, rclay@sandia.gov, Sandia National Laboratories
//////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_test_macros.hpp>
#include "Utilities/for_testing/Catch2Approx.h"
#include "QMCWaveFunctions/WaveFunctionTypes.hpp"
#include "QMCWaveFunctions/tests/ConstantSPOSet.h"
#include "Utilities/for_testing/checkMatrix.hpp"
namespace qmcplusplus
{
//Ray:  Figure out how to template me on value type.
TEST_CASE("ConstantSPOSet", "[wavefunction]")
{
  //For now, do a small square case.
  const int nelec   = 2;
  const int norb    = 2;
  using WF          = WaveFunctionTypes<QMCTraits::ValueType, QMCTraits::FullPrecValueType>;
  using Real        = WF::Real;
  using Value       = WF::Value;
  using Grad        = WF::Grad;
  using ValueVector = Vector<Value>;
  using GradVector  = Vector<Grad>;
  using ValueMatrix = Matrix<Value>;
  using GradMatrix  = Matrix<Grad>;

  ValueVector row0{Value(0.92387953), Value(0.92387953)};
  ValueVector row1{Value(0.29131988), Value(0.81078057)};

  GradVector grow0{Grad({-2.22222, -1.11111, 0.33333}), Grad({8.795388, -0.816057, -0.9238793})};
  GradVector grow1{Grad({2.22222, 1.11111, -0.33333}), Grad({-8.795388, 0.816057, 0.9238793})};

  ValueVector lrow0{Value(-0.2234545), Value(0.72340234)};
  ValueVector lrow1{Value(-12.291810), Value(6.879057)};


  ValueMatrix spomat;
  GradMatrix gradspomat;
  ValueMatrix laplspomat;

  spomat.resize(nelec, norb);
  gradspomat.resize(nelec, norb);
  laplspomat.resize(nelec, norb);

  for (int iorb = 0; iorb < norb; iorb++)
  {
    spomat(0, iorb) = row0[iorb];
    spomat(1, iorb) = row1[iorb];

    gradspomat(0, iorb) = grow0[iorb];
    gradspomat(1, iorb) = grow1[iorb];

    laplspomat(0, iorb) = lrow0[iorb];
    laplspomat(1, iorb) = lrow1[iorb];
  }


  const SimulationCell simulation_cell;
  ParticleSet elec(simulation_cell);

  elec.create({nelec});

  ValueVector psiV = {0.0, 0.0};
  ValueVector psiL = {0.0, 0.0};
  GradVector psiG;
  psiG.resize(norb);

  //Test of value only constructor.
  auto sposet = std::make_unique<ConstantSPOSet<Value>>("constant_spo", nelec, norb);
  sposet->setRefVals(spomat);
  sposet->setRefEGrads(gradspomat);
  sposet->setRefELapls(laplspomat);

  sposet->evaluateValue(elec, 0, psiV);

  CHECK(psiV[0] == row0[0]);
  CHECK(psiV[1] == row0[1]);


  psiV = 0.0;

  sposet->evaluateValue(elec, 1, psiV);
  CHECK(psiV[0] == row1[0]);
  CHECK(psiV[1] == row1[1]);

  psiV = 0.0;

  sposet->evaluateVGL(elec, 1, psiV, psiG, psiL);

  for (int iorb = 0; iorb < norb; iorb++)
  {
    CHECK(psiV[iorb] == row1[iorb]);
    CHECK(psiL[iorb] == lrow1[iorb]);

    for (int idim = 0; idim < OHMMS_DIM; idim++)
      CHECK(psiG[iorb][idim] == grow1[iorb][idim]);
  }
  //Test of evaluate_notranspose.
  ValueMatrix phimat, lphimat;
  GradMatrix gphimat;
  phimat.resize(nelec, norb);
  gphimat.resize(nelec, norb);
  lphimat.resize(nelec, norb);

  const int first_index = 0; //Only 2 electrons in this case.
  const int last_index  = 2;
  sposet->evaluate_notranspose(elec, first_index, last_index, phimat, gphimat, lphimat);

  auto check = checkMatrix(phimat, spomat);
  CHECKED_ELSE(check.result) { FAIL(check.result_message); }
  check = checkMatrix(lphimat, laplspomat);
  CHECKED_ELSE(check.result) { FAIL(check.result_message); }

  //Test of makeClone()
  auto sposet_vgl2 = sposet->makeClone();
  phimat           = 0.0;
  gphimat          = 0.0;
  lphimat          = 0.0;

  sposet_vgl2->evaluate_notranspose(elec, first_index, last_index, phimat, gphimat, lphimat);

  check = checkMatrix(phimat, spomat);
  CHECKED_ELSE(check.result) { FAIL(check.result_message); }
  check = checkMatrix(lphimat, laplspomat);
  CHECKED_ELSE(check.result) { FAIL(check.result_message); }

  //Lastly, check if name is correct.
  std::string myname = sposet_vgl2->getClassName();
  std::string targetstring("ConstantSPOSet");
  CHECK(myname == targetstring);
}

TEST_CASE("SPOSet explicit precision APIs", "[wavefunction]")
{
  class DPOnlySPOSet : public SPOSet
  {
  public:
    using SPValue = SPOSet::SPValue;
    using DPValue = SPOSet::DPValue;

    static DPValue makeVal(double r, double im)
    {
#ifdef QMC_COMPLEX
      return DPValue(r, im);
#else
      return DPValue(r);
#endif
    }

    DPOnlySPOSet(size_t norb) : SPOSet("dp_only_spo", norb) {}

    std::string getClassName() const override { return "DPOnlySPOSet"; }

    void evaluateValue(const ParticleSet& P, int iat, ValueVectorT<DPValue>& psi) override
    {
      for (size_t j = 0; j < psi.size(); ++j)
        psi[j] = makeVal(static_cast<double>(iat + 1) * 0.5 + static_cast<double>(j) * 0.25,
                         -0.1 * static_cast<double>(iat + 1) + 0.05 * static_cast<double>(j));
    }

    void evaluateVGL(const ParticleSet& P,
                     int iat,
                     ValueVectorT<DPValue>& psi,
                     GradVectorT<DPValue>& dpsi,
                     ValueVectorT<DPValue>& d2psi) override
    {
      evaluateValue(P, iat, psi);
      for (size_t j = 0; j < psi.size(); ++j)
      {
        for (int d = 0; d < OHMMS_DIM; ++d)
          dpsi[j][d] = makeVal(static_cast<double>(d + 1) * 0.1 + static_cast<double>(j) * 0.2,
                               0.05 * static_cast<double>(d + 1) - 0.03 * static_cast<double>(j));
        d2psi[j] = makeVal(-0.3 * static_cast<double>(iat + j + 1), 0.2 * static_cast<double>(iat + j + 1));
      }
    }

    void evaluate_notranspose(const ParticleSet& P,
                              int first,
                              int last,
                              ValueMatrixT<DPValue>& logdet,
                              GradMatrixT<DPValue>& dlogdet,
                              ValueMatrixT<DPValue>& d2logdet) override
    {
      for (int iat = first, i = 0; iat < last; ++iat, ++i)
      {
        ValueVectorT<DPValue> v(logdet[i], logdet.cols());
        GradVectorT<DPValue> g(dlogdet[i], dlogdet.cols());
        ValueVectorT<DPValue> l(d2logdet[i], d2logdet.cols());
        evaluateVGL(P, iat, v, g, l);
      }
    }

    void evaluate_spin(const ParticleSet& P, int iat, ValueVectorT<DPValue>& psi, ValueVectorT<DPValue>& dpsi) override
    {
      evaluateValue(P, iat, psi);
      for (size_t j = 0; j < dpsi.size(); ++j)
        dpsi[j] = DPValue(0.125 * static_cast<double>(iat + j + 1));
    }

    void evaluateVGL_spin(const ParticleSet& P,
                          int iat,
                          ValueVectorT<DPValue>& psi,
                          GradVectorT<DPValue>& dpsi,
                          ValueVectorT<DPValue>& d2psi,
                          ValueVectorT<DPValue>& dspin) override
    {
      evaluateVGL(P, iat, psi, dpsi, d2psi);
      for (size_t j = 0; j < dspin.size(); ++j)
        dspin[j] = DPValue(0.125 * static_cast<double>(iat + j + 1));
    }

    void evaluate_notranspose_spin(const ParticleSet& P,
                                   int first,
                                   int last,
                                   ValueMatrixT<DPValue>& logdet,
                                   GradMatrixT<DPValue>& dlogdet,
                                   ValueMatrixT<DPValue>& d2logdet,
                                   ValueMatrixT<DPValue>& dspinlogdet) override
    {
      for (int iat = first, i = 0; iat < last; ++iat, ++i)
      {
        ValueVectorT<DPValue> v(logdet[i], logdet.cols());
        GradVectorT<DPValue> g(dlogdet[i], dlogdet.cols());
        ValueVectorT<DPValue> l(d2logdet[i], d2logdet.cols());
        ValueVectorT<DPValue> s(dspinlogdet[i], dspinlogdet.cols());
        evaluateVGL_spin(P, iat, v, g, l, s);
      }
    }

    void evaluateDetSpinorRatios(const VirtualParticleSet& VP,
                                 ValueVectorT<DPValue>& psi,
                                 const std::pair<ValueVectorT<DPValue>, ValueVectorT<DPValue>>& spinor_multiplier,
                                 const ValueVectorT<DPValue>& invrow,
                                 std::vector<DPValue>& ratios) override
    {
      for (int iat = 0; iat < VP.getTotalNum(); ++iat)
      {
        evaluateValue(VP, iat, psi);
        DPValue sum(0.0);
        for (size_t j = 0; j < psi.size(); ++j)
          sum += psi[j] * (spinor_multiplier.first[j] + spinor_multiplier.second[j]) * invrow[j];
        ratios[iat] = sum;
      }
    }
  };

  using SPValue = SPOSet::SPValue;
  using DPValue = SPOSet::DPValue;

  const int nelec = 2;
  const int norb  = 3;

  const SimulationCell simulation_cell;
  ParticleSet elec0(simulation_cell);
  elec0.create({nelec});
  ParticleSet elec1(simulation_cell);
  elec1.create({nelec});

  DPOnlySPOSet spo_impl0(norb);
  DPOnlySPOSet spo_impl1(norb);
  SPOSet& spo0 = spo_impl0;
  SPOSet& spo1 = spo_impl1;

  // Single-walker evaluateValue / evaluateVGL / evaluate_notranspose fallback (float -> double)
  SPOSet::ValueVectorT<SPValue> psi_sp(norb), d2psi_sp(norb), dspin_sp(norb);
  SPOSet::GradVectorT<SPValue> dpsi_sp(norb);
  SPOSet::ValueVectorT<DPValue> psi_dp(norb), d2psi_dp(norb), dspin_dp(norb);
  SPOSet::GradVectorT<DPValue> dpsi_dp(norb);

  spo0.evaluateValue(elec0, 1, psi_dp);
  spo0.evaluateValue(elec0, 1, psi_sp);
  for (int j = 0; j < norb; ++j)
    CHECK(psi_sp[j] == ValueApprox(static_cast<SPValue>(psi_dp[j])));

  spo0.evaluateVGL(elec0, 1, psi_dp, dpsi_dp, d2psi_dp);
  spo0.evaluateVGL(elec0, 1, psi_sp, dpsi_sp, d2psi_sp);
  for (int j = 0; j < norb; ++j)
  {
    CHECK(psi_sp[j] == ValueApprox(static_cast<SPValue>(psi_dp[j])));
    CHECK(d2psi_sp[j] == ValueApprox(static_cast<SPValue>(d2psi_dp[j])));
    for (int d = 0; d < OHMMS_DIM; ++d)
      CHECK(dpsi_sp[j][d] == ValueApprox(static_cast<SPValue>(dpsi_dp[j][d])));
  }

  SPOSet::ValueMatrixT<SPValue> m_sp(nelec, norb), l_sp(nelec, norb), s_sp(nelec, norb);
  SPOSet::GradMatrixT<SPValue> g_sp(nelec, norb);
  SPOSet::ValueMatrixT<DPValue> m_dp(nelec, norb), l_dp(nelec, norb), s_dp(nelec, norb);
  SPOSet::GradMatrixT<DPValue> g_dp(nelec, norb);

  spo0.evaluate_notranspose(elec0, 0, nelec, m_dp, g_dp, l_dp);
  spo0.evaluate_notranspose(elec0, 0, nelec, m_sp, g_sp, l_sp);
  for (int i = 0; i < nelec; ++i)
    for (int j = 0; j < norb; ++j)
    {
      CHECK(m_sp(i, j) == ValueApprox(static_cast<SPValue>(m_dp(i, j))));
      CHECK(l_sp(i, j) == ValueApprox(static_cast<SPValue>(l_dp(i, j))));
      for (int d = 0; d < OHMMS_DIM; ++d)
        CHECK(g_sp(i, j)[d] == ValueApprox(static_cast<SPValue>(g_dp(i, j)[d])));
    }

  // Spinor fallbacks
  spo0.evaluate_spin(elec0, 1, psi_dp, dspin_dp);
  spo0.evaluate_spin(elec0, 1, psi_sp, dspin_sp);
  for (int j = 0; j < norb; ++j)
    CHECK(dspin_sp[j] == ValueApprox(static_cast<SPValue>(dspin_dp[j])));

  spo0.evaluateVGL_spin(elec0, 1, psi_dp, dpsi_dp, d2psi_dp, dspin_dp);
  spo0.evaluateVGL_spin(elec0, 1, psi_sp, dpsi_sp, d2psi_sp, dspin_sp);
  for (int j = 0; j < norb; ++j)
    CHECK(dspin_sp[j] == ValueApprox(static_cast<SPValue>(dspin_dp[j])));

  spo0.evaluate_notranspose_spin(elec0, 0, nelec, m_dp, g_dp, l_dp, s_dp);
  spo0.evaluate_notranspose_spin(elec0, 0, nelec, m_sp, g_sp, l_sp, s_sp);
  for (int i = 0; i < nelec; ++i)
    for (int j = 0; j < norb; ++j)
      CHECK(s_sp(i, j) == ValueApprox(static_cast<SPValue>(s_dp(i, j))));

  // Batched mw_evaluateValue / mw_evaluateVGL / mw_evaluate_notranspose / mw_evaluateVGLandDetRatioGrads in SP and DP
  RefVectorWithLeader<SPOSet> spo_list(spo0, {spo0, spo1});
  RefVectorWithLeader<ParticleSet> P_list(elec0, {elec0, elec1});

  SPOSet::ValueVectorT<SPValue> psi_sp1(norb), d2psi_sp1(norb);
  SPOSet::GradVectorT<SPValue> dpsi_sp1(norb);
  spo0.mw_evaluateValue(spo_list, P_list, 1, {psi_sp, psi_sp1});
  for (int j = 0; j < norb; ++j)
    CHECK(psi_sp1[j] == ValueApprox(static_cast<SPValue>(psi_dp[j])));

  spo0.mw_evaluateVGL(spo_list, P_list, 1, {psi_sp, psi_sp1}, {dpsi_sp, dpsi_sp1}, {d2psi_sp, d2psi_sp1});
  for (int j = 0; j < norb; ++j)
    CHECK(d2psi_sp1[j] == ValueApprox(static_cast<SPValue>(d2psi_dp[j])));

  SPOSet::ValueMatrixT<SPValue> m_sp1(nelec, norb), l_sp1(nelec, norb);
  SPOSet::GradMatrixT<SPValue> g_sp1(nelec, norb);
  spo0.mw_evaluate_notranspose(spo_list, P_list, 0, nelec, {m_sp, m_sp1}, {g_sp, g_sp1}, {l_sp, l_sp1});
  for (int i = 0; i < nelec; ++i)
    for (int j = 0; j < norb; ++j)
      CHECK(m_sp1(i, j) == ValueApprox(static_cast<SPValue>(m_dp(i, j))));

  SPOSet::ValueVectorT<SPValue> inv_sp(norb);
  SPOSet::ValueVectorT<DPValue> inv_dp(norb);
  for (int j = 0; j < norb; ++j)
  {
    inv_dp[j] = DPValue(0.2 + 0.1 * j);
    inv_sp[j] = static_cast<SPValue>(inv_dp[j]);
  }
  SPOSet::OffloadMWVGLArrayT<SPValue> phi_vgl_sp(SPOSet::DIM_VGL, 2, norb);
  SPOSet::OffloadMWVGLArrayT<DPValue> phi_vgl_dp(SPOSet::DIM_VGL, 2, norb);
  std::vector<SPValue> ratios_sp(2);
  std::vector<DPValue> ratios_dp(2);
  std::vector<SPOSet::GradTypeT<SPValue>> grads_sp(2);
  std::vector<SPOSet::GradTypeT<DPValue>> grads_dp(2);

  spo0.mw_evaluateVGLandDetRatioGrads(spo_list, P_list, 1, {inv_dp.data(), inv_dp.data()}, phi_vgl_dp, ratios_dp,
                                      grads_dp);
  spo0.mw_evaluateVGLandDetRatioGrads(spo_list, P_list, 1, {inv_sp.data(), inv_sp.data()}, phi_vgl_sp, ratios_sp,
                                      grads_sp);
  for (int iw = 0; iw < 2; ++iw)
  {
    CHECK(ratios_sp[iw] == ValueApprox(static_cast<SPValue>(ratios_dp[iw])));
    for (int d = 0; d < OHMMS_DIM; ++d)
      CHECK(grads_sp[iw][d] == ValueApprox(static_cast<SPValue>(grads_dp[iw][d])));
  }

  // VirtualParticleSet ratios & spinor ratios in SP and DP
  VirtualParticleSet vp0(elec0);
  VirtualParticleSet vp1(elec1);
  std::vector<ParticleSet::SingleParticlePos> delta(2);
  delta[0] = {0.1, 0.2, 0.3};
  delta[1] = {-0.1, 0.0, 0.2};
  vp0.makeMoves(elec0, 0, delta);
  vp1.makeMoves(elec1, 0, delta);

  std::vector<SPValue> vp_ratios_sp(2), vp_ratios_sp1(2);
  std::vector<DPValue> vp_ratios_dp(2), vp_ratios_dp1(2);
  spo0.evaluateDetRatios(vp0, psi_dp, inv_dp, vp_ratios_dp);
  spo0.evaluateDetRatios(vp0, psi_sp, inv_sp, vp_ratios_sp);
  for (int q = 0; q < 2; ++q)
    CHECK(vp_ratios_sp[q] == ValueApprox(static_cast<SPValue>(vp_ratios_dp[q])));

  RefVectorWithLeader<const VirtualParticleSet> vp_list(vp0, {vp0, vp1});
  std::vector<std::vector<SPValue>> mw_ratios_sp(2, std::vector<SPValue>(2));
  std::vector<std::vector<DPValue>> mw_ratios_dp(2, std::vector<DPValue>(2));
  spo0.mw_evaluateDetRatios(spo_list, vp_list, {psi_dp, psi_dp}, {inv_dp.data(), inv_dp.data()}, mw_ratios_dp);
  spo0.mw_evaluateDetRatios(spo_list, vp_list, {psi_sp, psi_sp1}, {inv_sp.data(), inv_sp.data()}, mw_ratios_sp);
  for (int iw = 0; iw < 2; ++iw)
    for (int q = 0; q < 2; ++q)
      CHECK(mw_ratios_sp[iw][q] == ValueApprox(static_cast<SPValue>(mw_ratios_dp[iw][q])));

  std::pair<SPOSet::ValueVectorT<SPValue>, SPOSet::ValueVectorT<SPValue>> mult_sp{SPOSet::ValueVectorT<SPValue>(norb),
                                                                                  SPOSet::ValueVectorT<SPValue>(norb)};
  std::pair<SPOSet::ValueVectorT<DPValue>, SPOSet::ValueVectorT<DPValue>> mult_dp{SPOSet::ValueVectorT<DPValue>(norb),
                                                                                  SPOSet::ValueVectorT<DPValue>(norb)};
  for (int j = 0; j < norb; ++j)
  {
    mult_dp.first[j]  = DPValue(0.3 + 0.05 * j);
    mult_dp.second[j] = DPValue(0.7 - 0.05 * j);
    mult_sp.first[j]  = static_cast<SPValue>(mult_dp.first[j]);
    mult_sp.second[j] = static_cast<SPValue>(mult_dp.second[j]);
  }
  spo0.mw_evaluateDetSpinorRatios(spo_list, vp_list, {psi_dp, psi_dp}, {mult_dp, mult_dp},
                                  {inv_dp.data(), inv_dp.data()}, mw_ratios_dp);
  spo0.mw_evaluateDetSpinorRatios(spo_list, vp_list, {psi_sp, psi_sp1}, {mult_sp, mult_sp},
                                  {inv_sp.data(), inv_sp.data()}, mw_ratios_sp);
  for (int iw = 0; iw < 2; ++iw)
    for (int q = 0; q < 2; ++q)
      CHECK(mw_ratios_sp[iw][q] == ValueApprox(static_cast<SPValue>(mw_ratios_dp[iw][q])));
}
} // namespace qmcplusplus

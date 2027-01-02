//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2023 QMCPACK developers.
//
// File developed by: Mark Dewing, markdewing@gmail.com
//
// File created by: Mark Dewing, markdewing@gmail.com
//////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_test_macros.hpp>
#include "Utilities/for_testing/Catch2Approx.h"
#include "Host/OutputManager.h"
#include "QMCDrivers/WFOpt/LinearMethod.h"
#include "Utilities/RuntimeOptions.h"
#include <cmath>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>


namespace qmcplusplus
{

using Real = QMCTraits::RealType;

namespace
{
class InfoLogCapture
{
public:
  InfoLogCapture() : active_(infoLog.isActive()), prev_(active_ ? &infoLog.getStream() : nullptr)
  {
    if (active_)
      infoLog.setStream(&stream_);
  }

  ~InfoLogCapture()
  {
    if (active_)
      infoLog.setStream(prev_);
  }

  bool isActive() const { return active_; }
  std::string str() const { return stream_.str(); }

private:
  bool active_;
  std::ostream* prev_;
  std::ostringstream stream_;
};
} // namespace

TEST_CASE("selectEigenvalues", "[drivers]")
{
  const int Ne = 4; // Number of eigenvalues
  const int Nv = 4; // Size of eigenvectors

  // For direct solvers, Ne == Nv, but for iterative solvers we may have Ne <= Nv;

  Matrix<Real> evecs(Ne, Nv);
  evecs       = 1.0;
  evecs(0, 0) = 2.0;
  evecs(1, 0) = 3.0;
  std::vector<Real> evals{-1.2, -1.5}; // size Ne
  std::vector<Real> selected_evec(Nv);
  Real zerozero      = -1.0;
  Real selected_eval = LinearMethod::selectEigenvalue(evals, evecs, zerozero, selected_evec);

  // Selects the closest to zerozero - 2.0
  CHECK(selected_eval == Approx(-1.5));

  CHECK(selected_evec[0] == Approx(1.0));
  CHECK(selected_evec[1] == Approx(1.0 / 3.0));
}

TEST_CASE("selectGroundStateEigenvector", "[drivers]")
{
  SECTION("Skips complex modes and small-c0 spurious modes")
  {
    const int M = 4;
    const int N = 3;
    std::vector<Real> evals{-50.0, -30.0, -10.5, -5.0};
    std::vector<bool> is_real{false, true, true, true};
    // Mode 0: complex (should be ignored even though lowest real part)
    // Mode 1: real, spurious |c_tilde_0| = 0.02 < 0.1 (should be ignored)
    // Mode 2: real, valid |c_tilde_0| = 0.85 >= 0.1 (lowest valid -> selected)
    // Mode 3: real, valid |c_tilde_0| = 0.95 >= 0.1 (higher eigenvalue)
    std::vector<Real> c0_overlaps{0.0, 0.02, 0.85, 0.95};

    Matrix<Real> evecs(M, N);
    evecs = Real(0);
    // Mode 0 (complex)
    evecs(0, 0) = 1.0;
    evecs(0, 1) = 5.0;
    evecs(0, 2) = 6.0;
    // Mode 1 (spurious small c0)
    evecs(1, 0) = 0.02;
    evecs(1, 1) = 10.0;
    evecs(1, 2) = -10.0;
    // Mode 2 (expected winner, negative c0 to test sign normalization)
    evecs(2, 0) = -2.0;
    evecs(2, 1) = 1.0;
    evecs(2, 2) = -3.0;
    // Mode 3 (excited valid mode)
    evecs(3, 0) = 1.0;
    evecs(3, 1) = 0.1;
    evecs(3, 2) = 0.2;

    std::vector<Real> ev(N, Real(0));
    InfoLogCapture capture;
    Real selected = LinearMethod::selectGroundStateEigenvector(evals, is_real, c0_overlaps, evecs, ev, Real(0.1));

    CHECK(selected == Approx(-10.5));
    CHECK(ev[0] == Approx(1.0));
    CHECK(ev[1] == Approx(-0.5));
    CHECK(ev[2] == Approx(1.5));
    if (capture.isActive())
    {
      const std::string log = capture.str();
      CHECK(log.find("Selected subspace eigenmode: eigenvalue = ") != std::string::npos);
      CHECK(log.find("|c_tilde_0| = 8.5e-01 (min_c0 = 1.0e-01, real modes >= min_c0: 2 / 3)") != std::string::npos);
      CHECK(log.find("skipped 1 lower-eigenvalue real mode(s) with |c_tilde_0| < min_c0") != std::string::npos);
      CHECK(log.find("max skipped |c_tilde_0| = 2.0e-02") != std::string::npos);
      CHECK(log.find("QMCPACK WARNING") == std::string::npos);
    }
  }

  SECTION("Scale-free selection outside legacy 100 Ha window")
  {
    const int M = 2;
    const int N = 2;
    std::vector<Real> evals{-5000.0, -4500.0};
    std::vector<bool> is_real{true, true};
    std::vector<Real> c0_overlaps{0.6, 0.8};

    Matrix<Real> evecs(M, N);
    evecs(0, 0) = 0.6;
    evecs(0, 1) = 0.3;
    evecs(1, 0) = 0.8;
    evecs(1, 1) = -0.2;

    std::vector<Real> ev(N, Real(0));
    Real selected = LinearMethod::selectGroundStateEigenvector(evals, is_real, c0_overlaps, evecs, ev, Real(0.1));

    CHECK(selected == Approx(-5000.0));
    CHECK(ev[0] == Approx(1.0));
    CHECK(ev[1] == Approx(0.5));
  }

  SECTION("Fallback to largest c0_overlap when none reach min_c0")
  {
    const int M = 3;
    const int N = 2;
    std::vector<Real> evals{-100.0, -20.0, -5.0};
    std::vector<bool> is_real{false, true, true};
    std::vector<Real> c0_overlaps{0.0, 0.03, 0.07};

    Matrix<Real> evecs(M, N);
    evecs(0, 0) = 1.0;
    evecs(0, 1) = 2.0;
    evecs(1, 0) = 0.03;
    evecs(1, 1) = 0.6;
    evecs(2, 0) = 0.07;
    evecs(2, 1) = -0.14;

    std::vector<Real> ev(N, Real(0));
    InfoLogCapture capture;
    Real selected = LinearMethod::selectGroundStateEigenvector(evals, is_real, c0_overlaps, evecs, ev, Real(0.1));

    CHECK(selected == Approx(-5.0));
    CHECK(ev[0] == Approx(1.0));
    CHECK(ev[1] == Approx(-2.0));
    if (capture.isActive())
    {
      const std::string log = capture.str();
      CHECK(log.find("QMCPACK WARNING") != std::string::npos);
      CHECK(log.find("No real eigenvector reached min_c0 = ") != std::string::npos);
      CHECK(log.find("real modes >= min_c0: 0 / 2") != std::string::npos);
      CHECK(log.find("skipped 1 lower-eigenvalue real mode(s) with |c_tilde_0| < min_c0") != std::string::npos);
    }
  }

  SECTION("Throws when no real mode with non-zero c0 exists")
  {
    const int M = 2;
    const int N = 2;
    std::vector<Real> evals{-1.0, -2.0};
    std::vector<bool> is_real{false, true};
    std::vector<Real> c0_overlaps{0.0, 0.0};

    Matrix<Real> evecs(M, N);
    evecs       = Real(0);
    evecs(1, 1) = Real(1);

    std::vector<Real> ev(N, Real(0));
    CHECK_THROWS_AS(LinearMethod::selectGroundStateEigenvector(evals, is_real, c0_overlaps, evecs, ev, Real(0.1)),
                    std::runtime_error);
  }
}

TEST_CASE("getLowestEigenvector_Subspace", "[drivers]")
{
  SECTION("Matches generalized solver on well-conditioned problem")
  {
    const int N = 4;
    Matrix<Real> Ovlp(N, N);
    Matrix<Real> Ham(N, N);
    Ovlp = Real(0);
    Ham  = Real(0);

    Ovlp(0, 0) = 1.0;
    Ovlp(1, 1) = 2.0;
    Ovlp(2, 2) = 0.8;
    Ovlp(3, 3) = 1.5;
    Ovlp(1, 2) = Ovlp(2, 1) = 0.25;
    Ovlp(1, 3) = Ovlp(3, 1) = -0.3;
    Ovlp(2, 3) = Ovlp(3, 2) = 0.15;

    Ham(0, 0) = -4.0;
    Ham(0, 1) = 0.15;
    Ham(1, 0) = 0.18;
    Ham(0, 2) = -0.12;
    Ham(2, 0) = -0.1;
    Ham(0, 3) = 0.08;
    Ham(3, 0) = 0.07;
    Ham(1, 1) = 1.0;
    Ham(2, 2) = 2.5;
    Ham(3, 3) = 4.0;
    Ham(1, 2) = 0.1;
    Ham(2, 1) = 0.14;
    Ham(1, 3) = -0.05;
    Ham(3, 1) = -0.08;
    Ham(2, 3) = 0.06;
    Ham(3, 2) = 0.04;

    Matrix<Real> Ham_gen(Ham), Ovlp_gen(Ovlp);
    std::vector<Real> ev_gen(N, Real(0));
    Real eval_gen = LinearMethod::getLowestEigenvector_Gen(Ham_gen, Ovlp_gen, ev_gen);

    std::vector<Real> ev_sub(N, Real(0));
    const std::vector<bool> all_active(N - 1, true);
    Real eval_sub = LinearMethod::getLowestEigenvector_Subspace(Ham, Ovlp, all_active, ev_sub, 1e-8, Real(0.1));

    CHECK(eval_sub == Approx(eval_gen).epsilon(1e-4));
    for (int i = 0; i < N; ++i)
      CHECK(ev_sub[i] == Approx(ev_gen[i]).margin(1e-4));
  }

  SECTION("Handles singular overlap and skips lower complex conjugate pair")
  {
    // Index 0: |Psi_0>, indices 1 & 2: complex pair with Re = -10 (lower than real ground state ~ -2.04),
    // index 3: active real coupled mode, index 4: zero overlap (unsampled parameter).
    const int N = 5;
    Matrix<Real> Ovlp(N, N);
    Matrix<Real> Ham(N, N);
    Ovlp = Real(0);
    Ham  = Real(0);

    Ovlp(0, 0) = 1.0;
    Ovlp(1, 1) = 1.0;
    Ovlp(2, 2) = 1.0;
    Ovlp(3, 3) = 2.0;
    // Ovlp(4, 4) = 0.0 (unsampled)

    // Complex pair -10 +/- 3i on (1, 2) decoupled from |Psi_0>
    Ham(1, 1) = -10.0;
    Ham(1, 2) = -3.0;
    Ham(2, 1) = 3.0;
    Ham(2, 2) = -10.0;

    // Ground state on (0, 3)
    Ham(0, 0) = -2.0;
    Ham(0, 3) = 0.3;
    Ham(3, 0) = 0.3;
    Ham(3, 3) = 4.0;

    // Arbitrary entries in unsampled row/col 4
    Ham(4, 4) = -50.0;
    Ham(0, 4) = 1.0;
    Ham(4, 0) = 1.0;

    std::vector<Real> ev_sub(N, Real(0));
    const std::vector<bool> all_active(N - 1, true);
    Real eval_sub = LinearMethod::getLowestEigenvector_Subspace(Ham, Ovlp, all_active, ev_sub, 1e-8, Real(0.1));

    // Exact 2x2 ground-state eigenvalue for H = [[-2, 0.3], [0.3, 4]], S = [[1, 0], [0, 2]]:
    // (-2 - l)(4 - 2l) - 0.09 = 2(l^2 - 4) - 0.09 = 0 => l = -sqrt(4.045)
    const double expected_eval = -std::sqrt(4.045);
    const double expected_dp3  = (expected_eval + 2.0) / 0.3;

    CHECK(eval_sub == Approx(expected_eval).epsilon(1e-4));
    CHECK(ev_sub[0] == Approx(1.0));
    CHECK(ev_sub[1] == Approx(0.0).margin(1e-5));
    CHECK(ev_sub[2] == Approx(0.0).margin(1e-5));
    CHECK(ev_sub[3] == Approx(expected_dp3).margin(1e-4));
    CHECK(ev_sub[4] == Approx(0.0).margin(1e-12));
  }

  SECTION("Freezes under-sampled noisy parameter via active_params mask")
  {
    const int N = 3;
    Matrix<Real> Ovlp(N, N);
    Matrix<Real> Ham(N, N);
    Ovlp = Real(0);
    Ham  = Real(0);

    Ovlp(0, 0) = 1.0;
    Ovlp(1, 1) = 2.0;
    Ovlp(2, 2) = Real(1e-6); // barely sampled knot

    Ham(0, 0) = -2.0;
    Ham(0, 1) = 0.3;
    Ham(1, 0) = 0.3;
    Ham(1, 1) = 4.0;
    // Noisy negative H on barely sampled knot
    Ham(0, 2) = Real(1e-3);
    Ham(2, 0) = Real(1e-3);
    Ham(2, 2) = Real(-1e-2);

    std::vector<Real> ev_sub(N, Real(0));
    const std::vector<bool> active_params{true, false};
    Real eval_sub = LinearMethod::getLowestEigenvector_Subspace(Ham, Ovlp, active_params, ev_sub, 1e-8, Real(0.1));

    const double expected_eval = -std::sqrt(4.045);
    const double expected_dp1  = (expected_eval + 2.0) / 0.3;

    CHECK(eval_sub == Approx(expected_eval).epsilon(1e-4));
    CHECK(ev_sub[0] == Approx(1.0));
    CHECK(ev_sub[1] == Approx(expected_dp1).margin(1e-4));
    CHECK(ev_sub[2] == Approx(0.0).margin(1e-12));
  }

  SECTION("extracts subspace spectral gap with shift_s subtracted and rejects round-off gaps")
  {
    const int N    = 3;
    const Real e0  = Real(-100.0);
    const Real gap = Real(4.0);
    Matrix<Real> Ovlp(N, N);
    Ovlp       = Real(0);
    Ovlp(0, 0) = Real(1);
    Ovlp(1, 1) = Real(2);
    Ovlp(2, 2) = Real(5);
    const std::vector<bool> all_active{true, true};

    for (const Real shift_s : {Real(0.05), Real(2.5)})
    {
      Matrix<Real> Ham(N, N);
      Ham       = Real(0);
      Ham(0, 0) = e0;
      Ham(0, 1) = Ham(1, 0) = Real(0.05);
      Ham(1, 1)             = Ovlp(1, 1) * (e0 + gap + shift_s);
      Ham(2, 2)             = Ovlp(2, 2) * (e0 + Real(12.0) + shift_s);

      std::vector<Real> ev_sub(N, Real(0));
      Real delta_e_min = Real(0);
      LinearMethod::getLowestEigenvector_Subspace(Ham, Ovlp, all_active, ev_sub, 1e-8, Real(0.1), &delta_e_min,
                                                  shift_s);
      CHECK(delta_e_min == Approx(gap).epsilon(1e-3));
    }

    // Well-conditioned excited mode with large |c_tilde_0|^2 > 0.5 must still qualify for delta_e_min
    // Construct exact 2x2 non-symmetric H = V * diag(-10, -5) * V^-1 with B = I_2,
    // v0 = (1, 0.25)^T (|c0|^2 = 16/17), v1 = (2, 1)^T (|c0|^2 = 0.8, param_norm2 = 0.2 < 0.5).
    {
      Matrix<Real> Ovlp2(2, 2);
      Matrix<Real> Ham2(2, 2);
      Ovlp2       = Real(0);
      Ovlp2(0, 0) = Real(1);
      Ovlp2(1, 1) = Real(1);
      Ham2(0, 0)  = Real(-15);
      Ham2(0, 1)  = Real(20);
      Ham2(1, 0)  = Real(-2.5);
      Ham2(1, 1)  = Real(0);

      std::vector<Real> ev2(2, Real(0));
      Real delta_e_min = Real(0);
      const std::vector<bool> active2{true};
      InfoLogCapture capture;
      const Real eval0 =
          LinearMethod::getLowestEigenvector_Subspace(Ham2, Ovlp2, active2, ev2, 1e-8, Real(0.1), &delta_e_min,
                                                      Real(0));
      CHECK(eval0 == Approx(-10.0).epsilon(1e-4));
      CHECK(delta_e_min == Approx(10.0).epsilon(1e-4));
      if (capture.isActive())
        CHECK(capture.str().find("QMCPACK WARNING") == std::string::npos);
    }

    // Round-off-sized positive gap above e0 ≈ -1484 must be filtered out as 0 and log a warning
    {
      const Real large_e0 = Real(-1484.0);
      Matrix<Real> Ham(N, N);
      Ham       = Real(0);
      Ham(0, 0) = large_e0;
      const Real eps_gap = std::numeric_limits<Real>::epsilon() * std::abs(large_e0) * Real(2);
      Ham(1, 1)          = Ovlp(1, 1) * (large_e0 + eps_gap);
      Ham(2, 2)          = Ovlp(2, 2) * (large_e0 + eps_gap);

      std::vector<Real> ev_sub(N, Real(0));
      Real delta_e_min = Real(1);
      InfoLogCapture capture;
      LinearMethod::getLowestEigenvector_Subspace(Ham, Ovlp, all_active, ev_sub, 1e-8, Real(0.1), &delta_e_min,
                                                  Real(0));
      CHECK(delta_e_min == Real(0));
      if (capture.isActive())
      {
        const std::string log = capture.str();
        CHECK(log.find("QMCPACK WARNING") != std::string::npos);
        CHECK(log.find("No well-conditioned positive subspace spectral gap found") != std::string::npos);
      }

      if constexpr (sizeof(Real) == sizeof(float))
      {
        Ham(1, 1)   = Ovlp(1, 1) * (large_e0 + Real(1e-5));
        Ham(2, 2)   = Ovlp(2, 2) * (large_e0 + Real(1e-5));
        delta_e_min = Real(1);
        LinearMethod::getLowestEigenvector_Subspace(Ham, Ovlp, all_active, ev_sub, 1e-8, Real(0.1), &delta_e_min,
                                                    Real(0));
        CHECK(delta_e_min == Real(0));
      }
    }

    // Defensive initialization of selected_idx_out to -1 before throwing
    {
      std::vector<Real> eigenvals{Real(-1.0)};
      std::vector<bool> is_real{false};
      std::vector<Real> c0_overlaps{Real(0.0)};
      Matrix<Real> eigenvectors(1, 2);
      eigenvectors = Real(0);
      std::vector<Real> ev(2, Real(0));
      int selected_idx = 42;
      CHECK_THROWS_AS(LinearMethod::selectGroundStateEigenvector(eigenvals, is_real, c0_overlaps, eigenvectors, ev,
                                                                 Real(0.1), &selected_idx),
                      std::runtime_error);
      CHECK(selected_idx == -1);
    }
  }
}

} // namespace qmcplusplus

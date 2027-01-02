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
#include "CPU/math.hpp"
#include "Host/OutputManager.h"
#include "QMCDrivers/WFOpt/Eigensolver.h"
#include "Utilities/RuntimeOptions.h"
#include <algorithm>
#include <cmath>
#include <random>
#include <sstream>
#include <string>
#include <tuple>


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

TEST_CASE("solveGeneralizedEigenvalues", "[drivers]")
{
  // Eigenvalues and eigenvectors from gen_eigenval.py
  const int N = 2;
  Matrix<Real> Ovlp(N, N);
  Matrix<Real> Ham(N, N);

  Ovlp(0, 0) = 1.0;
  Ovlp(0, 1) = 0.1;
  Ovlp(1, 0) = 0.15;
  Ovlp(1, 1) = 1.0;

  Ham(0, 0) = -4.0;
  Ham(0, 1) = 0.2;
  Ham(1, 0) = 0.3;
  Ham(1, 1) = 1.0;
  std::vector<Real> ev(N);
  Matrix<Real> evec(N, N);
  Eigensolver::solveGeneralizedEigenvalues(Ham, Ovlp, ev, evec);
  CHECK(ev[0] == Approx(-4.10958));
  CHECK(ev[1] == Approx(1.00298));
  app_log() << "ev = " << ev[0] << " " << ev[1] << std::endl;

  app_log() << " evec " << evec(0, 0) << " " << evec(0, 1) << std::endl;
  app_log() << " evec " << evec(1, 0) << " " << evec(1, 1) << std::endl;

  CHECK(evec(0, 0) == Approx(-1.0));
  CHECK(evec(0, 1) == Approx(0.17935662));
  CHECK(evec(1, 0) == Approx(0.01992851));
  CHECK(evec(1, 1) == Approx(1.0));
}

TEST_CASE("solveGeneralizedEigenvaluesInv", "[drivers]")
{
  const int N = 2;
  Matrix<Real> Ovlp(N, N);
  Matrix<Real> Ham(N, N);

  Ovlp(0, 0) = 1.0;
  Ovlp(0, 1) = 0.1;
  Ovlp(1, 0) = 0.15;
  Ovlp(1, 1) = 1.0;

  Ham(0, 0) = -4.0;
  Ham(0, 1) = 0.2;
  Ham(1, 0) = 0.3;
  Ham(1, 1) = 1.0;
  std::vector<Real> ev(N);
  Matrix<Real> evec(N, N);
  Eigensolver::solveGeneralizedEigenvalues_Inv(Ham, Ovlp, ev, evec);
  CHECK(ev[0] == Approx(-4.10958));
  CHECK(ev[1] == Approx(1.00298));
  app_log() << "ev = " << ev[0] << " " << ev[1] << std::endl;

  app_log() << " evec " << evec(0, 0) << " " << evec(0, 1) << std::endl;
  app_log() << " evec " << evec(1, 0) << " " << evec(1, 1) << std::endl;

  CHECK(evec(0, 0) == Approx(-0.98429354));
  CHECK(evec(0, 1) == Approx(0.17653957));
  CHECK(evec(1, 0) == Approx(-0.01992456));
  CHECK(evec(1, 1) == Approx(-0.99980149));
}


TEST_CASE("solveGeneralizedEigenvaluesCompare", "[drivers]")
{
  const int N = 4;
  Matrix<Real> Ovlp(N, N);
  Matrix<Real> Ham(N, N);

  std::mt19937 mt(100);
  std::uniform_real_distribution<Real> rnd(0.0, 1.0);


  for (int i = 0; i < N; i++)
  {
    Ovlp(i, i) = 1.0;
  }

  for (int i = 0; i < N; i++)
  {
    Ovlp(i, i) = 1.0;
    for (int j = 0; j < i; j++)
    {
      Ovlp(i, j) = rnd(mt);
      Ovlp(j, i) = Ovlp(i, j) + 0.1;
    }
  }


  for (int i = 0; i < N; i++)
  {
    Ham(i, i) = 1.0;
    for (int j = 0; j < i; j++)
    {
      Ham(i, j) = rnd(mt);
      Ham(j, i) = Ham(i, j) - 0.1;
    }
  }

  Matrix<Real> Ovlp_copy(N, N);
  Matrix<Real> Ham_copy(N, N);

  Ovlp_copy = Ovlp;
  Ham_copy  = Ham;

  std::vector<Real> ev1(N);
  Matrix<Real> evec1(N, N);
  Eigensolver::solveGeneralizedEigenvalues(Ham_copy, Ovlp_copy, ev1, evec1);

  Ovlp_copy = Ovlp;
  Ham_copy  = Ham;

  std::vector<Real> ev2(N);
  Matrix<Real> evec2(N, N);
  Eigensolver::solveGeneralizedEigenvalues_Inv(Ham_copy, Ovlp_copy, ev2, evec2);

  for (int i = 0; i < N; i++)
  {
    CHECK(ev1[i] == Approx(ev2[i]));
  }
}

TEST_CASE("solveGeneralizedEigenvaluesSubspace well-conditioned", "[drivers]")
{
  const int N = 4;
  Matrix<Real> Ovlp(N, N);
  Matrix<Real> Ham(N, N);
  Ovlp = Real(0);
  Ham  = Real(0);

  // Block-diagonal symmetric positive-definite overlap: diag(1, S_pp)
  Ovlp(0, 0) = 1.0;
  Ovlp(1, 1) = 2.0;
  Ovlp(2, 2) = 0.5;
  Ovlp(3, 3) = 4.0;
  Ovlp(1, 2) = Ovlp(2, 1) = 0.3;
  Ovlp(1, 3) = Ovlp(3, 1) = -0.4;
  Ovlp(2, 3) = Ovlp(3, 2) = 0.25;

  // Non-symmetric Hamiltonian with well-separated real eigenvalues
  Ham(0, 0) = -5.0;
  Ham(0, 1) = 0.2;
  Ham(0, 2) = -0.15;
  Ham(0, 3) = 0.1;
  Ham(1, 0) = 0.25;
  Ham(2, 0) = -0.1;
  Ham(3, 0) = 0.08;
  Ham(1, 1) = 1.5;
  Ham(2, 2) = 3.2;
  Ham(3, 3) = 6.0;
  Ham(1, 2) = 0.12;
  Ham(2, 1) = 0.18;
  Ham(1, 3) = -0.2;
  Ham(3, 1) = -0.15;
  Ham(2, 3) = 0.05;
  Ham(3, 2) = 0.09;

  std::vector<Real> ev_sub;
  std::vector<bool> is_real;
  std::vector<Real> c0_overlaps;
  Matrix<Real> evec_sub;
  const std::vector<bool> all_active(N - 1, true);
  InfoLogCapture capture;
  Eigensolver::solveGeneralizedEigenvalues_Subspace(Ham, Ovlp, all_active, 1e-8, ev_sub, is_real, c0_overlaps,
                                                    evec_sub);

  if (capture.isActive())
  {
    const std::string log = capture.str();
    CHECK(log.find("Subspace overlap modes: kept = 3 / 3, dropped = 0") != std::string::npos);
    CHECK(log.find("max_dropped/lambda_max = ") == std::string::npos);
    CHECK(log.find("QMCPACK WARNING") == std::string::npos);
  }

  REQUIRE(ev_sub.size() == N);
  REQUIRE(is_real.size() == N);
  REQUIRE(c0_overlaps.size() == N);
  REQUIRE(evec_sub.rows() == N);
  REQUIRE(evec_sub.cols() == N);

  // Reference solve via ggev and Inv
  Matrix<Real> Ham_ggev(Ham), Ovlp_ggev(Ovlp);
  std::vector<Real> ev_ggev(N);
  Matrix<Real> evec_ggev(N, N);
  Eigensolver::solveGeneralizedEigenvalues(Ham_ggev, Ovlp_ggev, ev_ggev, evec_ggev);

  Matrix<Real> Ham_inv(Ham), Ovlp_inv(Ovlp);
  std::vector<Real> ev_inv(N);
  Matrix<Real> evec_inv(N, N);
  Eigensolver::solveGeneralizedEigenvalues_Inv(Ham_inv, Ovlp_inv, ev_inv, evec_inv);

  std::vector<Real> ev_sub_sorted(ev_sub), ev_ggev_sorted(ev_ggev), ev_inv_sorted(ev_inv);
  std::sort(ev_sub_sorted.begin(), ev_sub_sorted.end());
  std::sort(ev_ggev_sorted.begin(), ev_ggev_sorted.end());
  std::sort(ev_inv_sorted.begin(), ev_inv_sorted.end());

  for (int k = 0; k < N; ++k)
  {
    CHECK(ev_sub_sorted[k] == Approx(ev_ggev_sorted[k]).epsilon(1e-4));
    CHECK(ev_sub_sorted[k] == Approx(ev_inv_sorted[k]).epsilon(1e-4));
  }

  // Verify every eigenpair satisfies H c = lambda S c, c^T S c = 1, and c0_overlap = |c_0|
  for (int k = 0; k < N; ++k)
  {
    REQUIRE(is_real[k]);
    double s_norm2 = 0.0;
    for (int i = 0; i < N; ++i)
    {
      double hc = 0.0;
      double sc = 0.0;
      for (int j = 0; j < N; ++j)
      {
        hc += static_cast<double>(Ham(i, j)) * static_cast<double>(evec_sub(k, j));
        sc += static_cast<double>(Ovlp(i, j)) * static_cast<double>(evec_sub(k, j));
      }
      CHECK(hc == Approx(static_cast<double>(ev_sub[k]) * sc).margin(1e-4));
      s_norm2 += static_cast<double>(evec_sub(k, i)) * sc;
    }
    CHECK(s_norm2 == Approx(1.0).epsilon(1e-4));
    CHECK(c0_overlaps[k] == Approx(std::abs(evec_sub(k, 0))).epsilon(1e-4));
  }
}

TEST_CASE("solveGeneralizedEigenvaluesSubspace singular and collinear", "[drivers]")
{
  // N = 5: index 0 is |Psi_0>,
  // index 1 & 2 are collinear (d_2 = 2 * d_1),
  // index 3 is a zero row/column (unsampled parameter),
  // index 4 is an independent active parameter with tiny scale (tests Jacobi scaling).
  const int N = 5;
  Matrix<Real> Ovlp(N, N);
  Matrix<Real> Ham(N, N);
  Ovlp = Real(0);
  Ham  = Real(0);

  Ovlp(0, 0) = 1.0;
  // Rank-1 block on (1, 2): v = [1, 2]^T => v v^T
  Ovlp(1, 1) = 1.0;
  Ovlp(1, 2) = 2.0;
  Ovlp(2, 1) = 2.0;
  Ovlp(2, 2) = 4.0;
  // Index 3: zero row & column
  // Index 4: tiny diagonal scale 1e-6 (still well-conditioned after Jacobi scaling)
  Ovlp(4, 4) = Real(1e-6);

  Ham(0, 0) = -3.0;
  Ham(0, 1) = 0.2;
  Ham(1, 0) = 0.25;
  Ham(0, 2) = 0.4;
  Ham(2, 0) = 0.5;
  Ham(1, 1) = 0.5;
  Ham(1, 2) = 1.0;
  Ham(2, 1) = 1.0;
  Ham(2, 2) = 2.0;
  // Put non-zero entries in row/col 3 of H to ensure they are projected out cleanly
  Ham(3, 3) = 10.0;
  Ham(0, 3) = 1.0;
  Ham(3, 0) = 1.0;
  // Scale-consistent coupling for parameter 4 (d_4 has norm 1e-3)
  Ham(0, 4) = Real(3e-4);
  Ham(4, 0) = Real(3e-4);
  Ham(4, 4) = Real(2e-6);

  std::vector<Real> ev_sub;
  std::vector<bool> is_real;
  std::vector<Real> c0_overlaps;
  Matrix<Real> evec_sub;
  const std::vector<bool> all_active(N - 1, true);
  InfoLogCapture capture;
  Eigensolver::solveGeneralizedEigenvalues_Subspace(Ham, Ovlp, all_active, 1e-8, ev_sub, is_real, c0_overlaps,
                                                    evec_sub);

  if (capture.isActive())
  {
    const std::string log = capture.str();
    CHECK(log.find("Subspace overlap modes: kept = 2 / 3, dropped = 1 (svd_tol = 1.0e-08") != std::string::npos);
    CHECK(log.find("max_dropped/lambda_max = ") != std::string::npos);
    CHECK(log.find("min_kept/lambda_max = ") != std::string::npos);
    CHECK(log.find("QMCPACK WARNING") == std::string::npos);
  }

  // Active parameters = {1, 2, 4}; rank of (1, 2) is 1, rank of (4) is 1 => r = 2, M = 3
  REQUIRE(ev_sub.size() == 3);
  REQUIRE(is_real.size() == 3);
  REQUIRE(c0_overlaps.size() == 3);
  REQUIRE(evec_sub.rows() == 3);
  REQUIRE(evec_sub.cols() == N);

  for (int k = 0; k < 3; ++k)
  {
    CHECK(qmcplusplus::isfinite(ev_sub[k]));
    REQUIRE(is_real[k]);
    CHECK(evec_sub(k, 3) == Approx(0.0).margin(1e-12));

    // In Jacobi-scaled coordinates, the retained direction for (1, 2) has s_1*u_1 == s_2*u_2,
    // i.e. 1*c_1 / 1 == 2*c_2 / 1 => c_1 == 2 * c_2 (nullspace direction [-2, 1] has zero weight).
    CHECK(evec_sub(k, 1) == Approx(2.0 * evec_sub(k, 2)).margin(1e-5));

    // S-norm must be 1 and c0_overlap must equal |c_0| despite 1e-6 scale on param 4
    double s_norm2 = 0.0;
    for (int i = 0; i < N; ++i)
    {
      CHECK(qmcplusplus::isfinite(evec_sub(k, i)));
      for (int j = 0; j < N; ++j)
        s_norm2 += static_cast<double>(evec_sub(k, i)) * static_cast<double>(Ovlp(i, j)) *
            static_cast<double>(evec_sub(k, j));
    }
    CHECK(s_norm2 == Approx(1.0).epsilon(1e-4));
    CHECK(c0_overlaps[k] == Approx(std::abs(evec_sub(k, 0))).epsilon(1e-4));
  }
}

TEST_CASE("solveGeneralizedEigenvaluesSubspace complex eigenvalues", "[drivers]")
{
  const int N = 3;
  Matrix<Real> Ovlp(N, N);
  Matrix<Real> Ham(N, N);
  Ovlp = Real(0);
  Ham  = Real(0);

  Ovlp(0, 0) = 1.0;
  Ovlp(1, 1) = 1.0;
  Ovlp(2, 2) = 1.0;

  // Real eigenvalue -2 at index 0; complex conjugate pair 1 +/- 2i on (1, 2) block
  Ham(0, 0) = -2.0;
  Ham(1, 1) = 1.0;
  Ham(1, 2) = -2.0;
  Ham(2, 1) = 2.0;
  Ham(2, 2) = 1.0;

  std::vector<Real> ev_sub;
  std::vector<bool> is_real;
  std::vector<Real> c0_overlaps;
  Matrix<Real> evec_sub;
  const std::vector<bool> all_active(N - 1, true);
  Eigensolver::solveGeneralizedEigenvalues_Subspace(Ham, Ovlp, all_active, 1e-8, ev_sub, is_real, c0_overlaps,
                                                    evec_sub);

  REQUIRE(ev_sub.size() == 3);
  int num_real    = 0;
  int num_complex = 0;
  for (int k = 0; k < 3; ++k)
  {
    if (is_real[k])
    {
      ++num_real;
      CHECK(ev_sub[k] == Approx(-2.0));
      CHECK(c0_overlaps[k] == Approx(1.0));
      CHECK(std::abs(evec_sub(k, 0)) == Approx(1.0));
    }
    else
    {
      ++num_complex;
      CHECK(ev_sub[k] == Approx(1.0));
      CHECK(c0_overlaps[k] == Approx(0.0));
    }
  }
  CHECK(num_real == 1);
  CHECK(num_complex == 2);
}

TEST_CASE("solveGeneralizedEigenvaluesSubspace edge cases", "[drivers]")
{
  SECTION("Single dimension N=1")
  {
    Matrix<Real> Ovlp(1, 1), Ham(1, 1);
    Ovlp(0, 0) = 1.0;
    Ham(0, 0)  = -7.5;

    std::vector<Real> ev;
    std::vector<bool> is_real;
    std::vector<Real> c0_overlaps;
    Matrix<Real> evec;
    const std::vector<bool> active_params;
    Eigensolver::solveGeneralizedEigenvalues_Subspace(Ham, Ovlp, active_params, 1e-8, ev, is_real, c0_overlaps, evec);

    REQUIRE(ev.size() == 1);
    CHECK(ev[0] == Approx(-7.5));
    CHECK(is_real[0] == true);
    CHECK(c0_overlaps[0] == Approx(1.0));
    REQUIRE(evec.rows() == 1);
    REQUIRE(evec.cols() == 1);
    CHECK(evec(0, 0) == Approx(1.0));
  }

  SECTION("All parameter overlaps zero (n_act == 0)")
  {
    const int N = 3;
    Matrix<Real> Ovlp(N, N), Ham(N, N);
    Ovlp       = Real(0);
    Ham        = Real(0);
    Ovlp(0, 0) = 1.0;
    Ham(0, 0)  = -4.25;
    Ham(1, 1)  = 1.0;
    Ham(2, 2)  = 2.0;

    std::vector<Real> ev;
    std::vector<bool> is_real;
    std::vector<Real> c0_overlaps;
    Matrix<Real> evec;
    const std::vector<bool> all_active(N - 1, true);
    InfoLogCapture capture;
    Eigensolver::solveGeneralizedEigenvalues_Subspace(Ham, Ovlp, all_active, 1e-8, ev, is_real, c0_overlaps, evec);

    if (capture.isActive())
    {
      const std::string log = capture.str();
      CHECK(log.find("QMCPACK WARNING") != std::string::npos);
      CHECK(log.find("non-positive overlap diagonal") != std::string::npos);
    }

    REQUIRE(ev.size() == 1);
    CHECK(ev[0] == Approx(-4.25));
    CHECK(is_real[0] == true);
    CHECK(c0_overlaps[0] == Approx(1.0));
    REQUIRE(evec.rows() == 1);
    REQUIRE(evec.cols() == N);
    CHECK(evec(0, 0) == Approx(1.0));
    CHECK(evec(0, 1) == Approx(0.0));
    CHECK(evec(0, 2) == Approx(0.0));
  }

  SECTION("Cutoff filters all parameter modes (r == 0)")
  {
    const int N = 3;
    Matrix<Real> Ovlp(N, N), Ham(N, N);
    Ovlp       = Real(0);
    Ham        = Real(0);
    Ovlp(0, 0) = 1.0;
    Ovlp(1, 1) = 1.0;
    Ovlp(2, 2) = 1.0;
    Ham(0, 0)  = -6.0;

    std::vector<Real> ev;
    std::vector<bool> is_real;
    std::vector<Real> c0_overlaps;
    Matrix<Real> evec;
    // tol > 1 filters out all eigenvalues of B_hat
    const std::vector<bool> all_active(N - 1, true);
    InfoLogCapture capture;
    Eigensolver::solveGeneralizedEigenvalues_Subspace(Ham, Ovlp, all_active, 2.0, ev, is_real, c0_overlaps, evec);

    if (capture.isActive())
    {
      const std::string log = capture.str();
      CHECK(log.find("Subspace overlap modes: kept = 0 / 2, dropped = 2") != std::string::npos);
      CHECK(log.find("QMCPACK WARNING") != std::string::npos);
      CHECK(log.find("All 2 active overlap modes were dropped by svd_tol") != std::string::npos);
    }

    REQUIRE(ev.size() == 1);
    CHECK(ev[0] == Approx(-6.0));
    CHECK(is_real[0] == true);
    CHECK(c0_overlaps[0] == Approx(1.0));
    CHECK(evec(0, 0) == Approx(1.0));
    CHECK(evec(0, 1) == Approx(0.0));
    CHECK(evec(0, 2) == Approx(0.0));
  }

  SECTION("active_params mask freezes selected parameters before Jacobi scaling")
  {
    const int N = 4;
    Matrix<Real> Ovlp(N, N), Ham(N, N);
    Ovlp       = Real(0);
    Ham        = Real(0);
    Ovlp(0, 0) = 1.0;
    Ovlp(1, 1) = 1.0;
    Ovlp(2, 2) = Real(1e-6); // tiny noisy parameter to freeze via mask
    Ovlp(3, 3) = 2.0;

    Ham(0, 0) = -3.0;
    Ham(0, 1) = 0.2;
    Ham(1, 0) = 0.2;
    Ham(1, 1) = 1.0;
    // Spurious negative diagonal on param 2 that would blow up if unfrozen
    Ham(0, 2) = Real(1e-3);
    Ham(2, 0) = Real(1e-3);
    Ham(2, 2) = Real(-1e-2);
    Ham(0, 3) = -0.15;
    Ham(3, 0) = -0.15;
    Ham(3, 3) = 3.0;

    // Mask out parameter index 1 (matrix index 2)
    std::vector<bool> active_params{true, false, true};
    std::vector<Real> ev;
    std::vector<bool> is_real;
    std::vector<Real> c0_overlaps;
    Matrix<Real> evec;
    Eigensolver::solveGeneralizedEigenvalues_Subspace(Ham, Ovlp, active_params, 1e-8, ev, is_real, c0_overlaps, evec);

    REQUIRE(ev.size() == 3);
    REQUIRE(evec.rows() == 3);
    REQUIRE(evec.cols() == N);
    for (int k = 0; k < 3; ++k)
    {
      CHECK(evec(k, 2) == Approx(0.0).margin(1e-12));
      CHECK(ev[k] > -10.0); // spurious -10000 mode completely excluded
    }

    // Masking all parameters returns trivial state
    std::vector<bool> all_frozen{false, false, false};
    Eigensolver::solveGeneralizedEigenvalues_Subspace(Ham, Ovlp, all_frozen, 1e-8, ev, is_real, c0_overlaps, evec);
    REQUIRE(ev.size() == 1);
    CHECK(ev[0] == Approx(-3.0));
    CHECK(evec(0, 0) == Approx(1.0));
    CHECK(evec(0, 1) == Approx(0.0));
    CHECK(evec(0, 2) == Approx(0.0));
    CHECK(evec(0, 3) == Approx(0.0));
  }

  SECTION("Jacobi-scaled shift_i is scale-invariant and damps near-collinear modes by shift_i / lambda_k")
  {
    const int N       = 3;
    const double rho  = 0.999; // B_hat eigenvalues: 1 + rho = 1.999, 1 - rho = 1e-3
    const double shift_s = 1.0;
    const double shift_i = 0.01;

    auto solve_scaled = [&](double s1, double s2, double si) {
      Matrix<Real> Ovlp(N, N), Ham(N, N);
      Ovlp       = Real(0);
      Ham        = Real(0);
      Ovlp(0, 0) = Real(1.0);
      Ovlp(1, 1) = static_cast<Real>(s1 * s1);
      Ovlp(2, 2) = static_cast<Real>(s2 * s2);
      Ovlp(1, 2) = Ovlp(2, 1) = static_cast<Real>(rho * s1 * s2);

      // Base Hamiltonian with gradient along the near-collinear antisymmetric mode
      Ham(0, 0) = Real(-5.0);
      Ham(0, 1) = Ham(1, 0) = static_cast<Real>(0.005 * s1);
      Ham(0, 2) = Ham(2, 0) = static_cast<Real>(-0.005 * s2);
      for (int i = 1; i < N; ++i)
      {
        Ham(i, i) += static_cast<Real>(si) * Ovlp(i, i);
        for (int j = 1; j < N; ++j)
          Ham(i, j) += static_cast<Real>(shift_s) * Ovlp(i, j);
      }

      std::vector<Real> ev;
      std::vector<bool> is_real;
      std::vector<Real> c0_overlaps;
      Matrix<Real> evec;
      const std::vector<bool> all_active{true, true};
      Eigensolver::solveGeneralizedEigenvalues_Subspace(Ham, Ovlp, all_active, 1e-8, ev, is_real, c0_overlaps, evec);
      REQUIRE(ev.size() == 3);

      // Select ground state (lowest eigenvalue)
      int gs = 0;
      for (int k = 1; k < 3; ++k)
        if (ev[k] < ev[gs])
          gs = k;
      const double c0 = static_cast<double>(evec(gs, 0));
      // Return ground-state eigenvalue, sorted spectrum, and Jacobi-scaled parameter update (s_i * dp_i)
      std::vector<double> sorted_ev(ev.begin(), ev.end());
      std::sort(sorted_ev.begin(), sorted_ev.end());
      return std::tuple<double, std::vector<double>, double, double>{
          static_cast<double>(ev[gs]), sorted_ev, s1 * static_cast<double>(evec(gs, 1)) / c0,
          s2 * static_cast<double>(evec(gs, 2)) / c0};
    };

    const auto [e_unshifted, spec_unshifted, dp1_unshifted, dp2_unshifted] = solve_scaled(1.0, 1.0, 0.0);
    const auto [e_unit, spec_unit, dp1_unit, dp2_unit]                     = solve_scaled(1.0, 1.0, shift_i);
    const auto [e_rescaled, spec_rescaled, dp1_rescaled, dp2_rescaled]     = solve_scaled(10.0, 0.1, shift_i);

    // Exact scale invariance under arbitrary parameter rescaling (s1=10, s2=0.1)
    CHECK(e_rescaled == Approx(e_unit).epsilon(1e-4));
    CHECK(dp1_rescaled == Approx(dp1_unit).epsilon(1e-3));
    CHECK(dp2_rescaled == Approx(dp2_unit).epsilon(1e-3));
    for (int k = 0; k < 3; ++k)
      CHECK(spec_rescaled[k] == Approx(spec_unit[k]).epsilon(1e-4));

    // Excited spectrum: symmetric mode shifts by shift_i / (1 + rho) ~= 0.005;
    // near-collinear mode shifts by shift_i / (1 - rho) = 10.0
    CHECK(spec_unit[1] == Approx(shift_s + shift_i / (1.0 + rho)).epsilon(1e-3));
    CHECK(spec_unit[2] > shift_s + 0.9 * (shift_i / (1.0 - rho)));

    // Near-collinear parameter update is strongly damped by Jacobi-scaled shift_i
    CHECK(std::abs(dp1_unit) < 0.5 * std::abs(dp1_unshifted));
    CHECK(std::abs(dp2_unit) < 0.5 * std::abs(dp2_unshifted));
  }

  SECTION("computes well-conditioned weights wc_weights for geev eigenmodes")
  {
    const int N      = 4;
    const double e0  = -5.0;
    const double s1  = 10.0;
    const double s2  = 0.1;
    const double s3  = 1.0;
    const double rho = 0.99999; // antisymmetric mode has lambda / lambda_max = 1e-5 / (1 + rho) < 1e-4

    Matrix<Real> Ovlp(N, N), Ham(N, N);
    Ovlp       = Real(0);
    Ham        = Real(0);
    Ovlp(0, 0) = Real(1.0);
    Ovlp(1, 1) = static_cast<Real>(s1 * s1);
    Ovlp(2, 2) = static_cast<Real>(s2 * s2);
    Ovlp(3, 3) = static_cast<Real>(s3 * s3);
    Ovlp(1, 3) = Ovlp(3, 1) = static_cast<Real>(rho * s1 * s3);

    //   mode + (1,3 symmetric, lam = 1+rho): gap = 2.0  (well-conditioned)
    //   mode 2 (independent,   lam = 1.0):   gap = 10.0 (well-conditioned)
    //   mode - (1,3 antisym,   lam = 1-rho): gap = -50.0 (ill-conditioned noise mode)
    Ham(0, 0) = static_cast<Real>(e0);
    Ham(0, 1) = Ham(1, 0) = static_cast<Real>(0.02 * s1);
    Ham(0, 2) = Ham(2, 0) = static_cast<Real>(-0.03 * s2);

    const double g_sym   = e0 + 2.0;
    const double g_ind   = e0 + 10.0;
    const double g_anti  = e0 - 50.0;
    const double l_sym   = 1.0 + rho;
    const double l_anti  = 1.0 - rho;
    const double h11_hat = 0.5 * (l_sym * g_sym + l_anti * g_anti);
    const double h13_hat = 0.5 * (l_sym * g_sym - l_anti * g_anti);
    Ham(1, 1)            = static_cast<Real>(s1 * s1 * h11_hat);
    Ham(3, 3)            = static_cast<Real>(s3 * s3 * h11_hat);
    Ham(1, 3) = Ham(3, 1) = static_cast<Real>(s1 * s3 * h13_hat);
    Ham(2, 2)             = static_cast<Real>(s2 * s2 * g_ind);

    const Real shift_s = Real(1.5);
    for (int i = 1; i < N; ++i)
      for (int j = 1; j < N; ++j)
        Ham(i, j) += shift_s * Ovlp(i, j);

    const std::vector<bool> all_active{true, true, true};
    std::vector<Real> ev, c0, wc_weights;
    std::vector<bool> is_real;
    Matrix<Real> evec;
    Eigensolver::solveGeneralizedEigenvalues_Subspace(Ham, Ovlp, all_active, 1e-8, ev, is_real, c0, evec, &wc_weights);
    REQUIRE(wc_weights.size() == 4);

    int n_wc_excited = 0;
    Real min_wc_gap  = Real(0);
    for (int k = 0; k < 4; ++k)
    {
      REQUIRE(is_real[k]);
      const Real gap = ev[k] - static_cast<Real>(e0) - shift_s * (Real(1) - c0[k] * c0[k]);
      if (gap < Real(-10.0))
      {
        // Ill-conditioned noise mode must have small wc_weight
        CHECK(wc_weights[k] < Real(0.1));
      }
      else if (c0[k] < Real(0.5) && gap > Real(0))
      {
        // Well-conditioned excited modes have wc_weight near 1
        CHECK(wc_weights[k] > Real(0.9));
        ++n_wc_excited;
        if (min_wc_gap == Real(0) || gap < min_wc_gap)
          min_wc_gap = gap;
      }
    }
    CHECK(n_wc_excited == 2);
    CHECK(min_wc_gap == Approx(2.0).epsilon(1e-3));

    // A mode with large |c0|^2 = 0.8 whose remaining parameter weight is 100% ill-conditioned must still get
    // wc_weights ~= 0 (confirming component 0 is excluded from both numerator and denominator).
    {
      const double l_p = 1.0 + rho;
      const double l_m = 1.0 - rho;
      const double sm  = std::sqrt(0.5 * l_m);
      Matrix<Real> Ovlp3(3, 3), Ham3(3, 3);
      Ovlp3       = Real(0);
      Ham3        = Real(0);
      Ovlp3(0, 0) = Real(1);
      Ovlp3(1, 1) = Real(1);
      Ovlp3(2, 2) = Real(1);
      Ovlp3(1, 2) = Ovlp3(2, 1) = static_cast<Real>(rho);

      Ham3(0, 0) = Real(-15);
      Ham3(0, 1) = static_cast<Real>(20.0 * sm);
      Ham3(0, 2) = static_cast<Real>(-20.0 * sm);
      Ham3(1, 0) = static_cast<Real>(-2.5 * sm);
      Ham3(2, 0) = static_cast<Real>(2.5 * sm);
      Ham3(1, 1) = Ham3(2, 2) = Ham3(1, 2) = Ham3(2, 1) = static_cast<Real>(-1.5 * l_p);

      const std::vector<bool> act3{true, true};
      std::vector<Real> ev3, c0_3, wc3;
      std::vector<bool> is_real3;
      Matrix<Real> evec3;
      Eigensolver::solveGeneralizedEigenvalues_Subspace(Ham3, Ovlp3, act3, 1e-8, ev3, is_real3, c0_3, evec3, &wc3);
      REQUIRE(wc3.size() == 3);
      for (int k = 0; k < 3; ++k)
      {
        REQUIRE(is_real3[k]);
        if (std::abs(ev3[k] - Real(-3)) < Real(0.1))
          CHECK(wc3[k] == Approx(1.0).epsilon(1e-3));
        else
        {
          CHECK(c0_3[k] * c0_3[k] > Real(0.7));
          CHECK(wc3[k] == Approx(0.0).margin(1e-3));
        }
      }
    }
  }
}

} // namespace qmcplusplus

//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2020 QMCPACK developers.
//
// File developed by: Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Jaron T. Krogel, krogeljt@ornl.gov, Oak Ridge National Laboratory
//                    Miguel Morales, moralessilva2@llnl.gov, Lawrence Livermore National Laboratory
//                    Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//                    Mark Dewing, mdewing@anl.gov, Argonne National Laboratory
//
// File created by: Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#include "Eigensolver.h"
#include "Host/OutputManager.h"
#include "Host/ScopedStreamFormat.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>
#include <CPU/BLAS.hpp>
#include "Numerics/MatrixOperators.h"
#include "Numerics/DeterminantOperators.h"


namespace qmcplusplus
{


// A - Hamiltonian
// B - Overlap
void Eigensolver::solveGeneralizedEigenvalues(Matrix<Real>& A,
                                              Matrix<Real>& B,
                                              std::vector<Real>& eigenvals,
                                              Matrix<Real>& eigenvectors)
{
  int Nl = A.rows();
  assert(A.rows() == A.cols());
  assert(Nl == eigenvals.size());
  assert(Nl == eigenvectors.rows());
  assert(Nl == eigenvectors.cols());

  // transpose the A and B (row-major vs. column-major)
  for (int i = 0; i < Nl; i++)
    for (int j = i + 1; j < Nl; j++)
    {
      std::swap(A(i, j), A(j, i));
      std::swap(B(i, j), B(j, i));
    }

  //   Getting the optimal worksize
  char jl('N');
  char jr('V');
  std::vector<Real> alphar(Nl), alphai(Nl), beta(Nl);
  //Matrix<Real> eigenT(Nl, Nl);
  int info;
  int lwork(-1);
  std::vector<Real> work(1);
  Real tt(0);
  int t(1);
  LAPACK::ggev(&jl, &jr, &Nl, A.data(), &Nl, B.data(), &Nl, alphar.data(), alphai.data(), beta.data(), &tt, &t,
               eigenvectors.data(), &Nl, work.data(), &lwork, &info);
  lwork = int(work[0]);
  work.resize(lwork);

  LAPACK::ggev(&jl, &jr, &Nl, A.data(), &Nl, B.data(), &Nl, alphar.data(), alphai.data(), beta.data(), &tt, &t,
               eigenvectors.data(), &Nl, work.data(), &lwork, &info);
  if (info != 0)
    throw std::runtime_error("Invalid Matrix Diagonalization Function, ggev info = " + std::to_string(info));

  for (int i = 0; i < Nl; i++)
    eigenvals[i] = alphar[i] / beta[i];
}


// A - Hamiltonian
// B - Overlap
void Eigensolver::solveGeneralizedEigenvalues_Inv(Matrix<Real>& A,
                                                  Matrix<Real>& B,
                                                  std::vector<Real>& eigenvals,
                                                  Matrix<Real>& eigenvectors)
{
  int Nl = A.rows();
  assert(A.rows() == A.cols());
  assert(Nl == eigenvals.size());
  assert(Nl == eigenvectors.rows());
  assert(Nl == eigenvectors.cols());

  invert_matrix(B, false);

  Matrix<Real> prdMat(Nl, Nl);

  MatrixOperators::product(B, A, prdMat);

  // transpose the result (why?)
  for (int i = 0; i < Nl; i++)
    for (int j = i + 1; j < Nl; j++)
      std::swap(prdMat(i, j), prdMat(j, i));

  //   Getting the optimal worksize
  char jl('N');
  char jr('V');
  std::vector<Real> alphai(Nl);
  Matrix<Real> eigenD(Nl, Nl);
  int info;
  int lwork(-1);
  std::vector<Real> work(1);
  LAPACK::geev(&jl, &jr, &Nl, prdMat.data(), &Nl, eigenvals.data(), alphai.data(), eigenD.data(), &Nl,
               eigenvectors.data(), &Nl, work.data(), &lwork, &info);
  lwork = int(work[0]);
  work.resize(lwork);

  LAPACK::geev(&jl, &jr, &Nl, prdMat.data(), &Nl, eigenvals.data(), alphai.data(), eigenD.data(), &Nl,
               eigenvectors.data(), &Nl, work.data(), &lwork, &info);
  if (info != 0)
    throw std::runtime_error("Invalid Matrix Diagonalization Function, geev info = " + std::to_string(info));
}

void Eigensolver::solveGeneralizedEigenvalues_Subspace(const Matrix<Real>& A,
                                                       const Matrix<Real>& B,
                                                       const std::vector<bool>& active_params,
                                                       FullPrecReal tol,
                                                       std::vector<Real>& eigenvals,
                                                       std::vector<bool>& is_real,
                                                       std::vector<Real>& c0_overlaps,
                                                       Matrix<Real>& eigenvectors,
                                                       std::vector<Real>* wc_weights)
{
  const int N  = A.rows();
  const int Np = N - 1;
  assert(N >= 1);
  assert(A.cols() == N);
  assert(B.rows() == N && B.cols() == N);
  assert(B(0, 0) == Real(1));
  assert(static_cast<int>(active_params.size()) == Np);

  if (tol < FullPrecReal(0))
    throw std::invalid_argument("Subspace eigensolver tolerance must be non-negative");

  auto return_trivial = [&]() {
    eigenvals.assign(1, A(0, 0));
    is_real.assign(1, true);
    c0_overlaps.assign(1, Real(1));
    eigenvectors.resize(1, N);
    eigenvectors       = Real(0);
    eigenvectors(0, 0) = Real(1);
    if (wc_weights != nullptr)
      wc_weights->assign(1, Real(0));
  };

  if (Np == 0)
  {
    return_trivial();
    return;
  }

  // Step 1: Identify active parameters (unfrozen and S_ii > 0) and Jacobi scaling s_i = 1 / sqrt(S_ii)
  std::vector<int> active;
  std::vector<FullPrecReal> scale;
  active.reserve(Np);
  scale.reserve(Np);
  int n_requested = 0;
  for (int i = 1; i < N; ++i)
  {
    if (!active_params[i - 1])
      continue;
    ++n_requested;
    const FullPrecReal sii = static_cast<FullPrecReal>(B(i, i));
    if (sii > FullPrecReal(0))
    {
      active.push_back(i);
      scale.push_back(FullPrecReal(1) / std::sqrt(sii));
    }
  }

  const int n_act = static_cast<int>(active.size());
  if (n_act == 0)
  {
    if (n_requested > 0)
      app_warning() << "  All " << n_requested
                    << " active parameters have non-positive overlap diagonal (S_ii <= 0). Returning zero parameter "
                       "update."
                    << std::endl;
    return_trivial();
    return;
  }

  // Symmetrized, unit-diagonal scaled overlap block B_hat
  Matrix<FullPrecReal> B_hat(n_act, n_act);
  for (int a = 0; a < n_act; ++a)
  {
    const int ia = active[a];
    B_hat(a, a)  = FullPrecReal(1);
    for (int b = a + 1; b < n_act; ++b)
    {
      const int ib           = active[b];
      const FullPrecReal val = FullPrecReal(0.5) * scale[a] *
          (static_cast<FullPrecReal>(B(ia, ib)) + static_cast<FullPrecReal>(B(ib, ia))) * scale[b];
      B_hat(a, b) = val;
      B_hat(b, a) = val;
    }
  }

  // Step 2: Symmetric eigendecomposition of B_hat via LAPACK::hevr (dsyevr)
  char jobz           = 'V';
  char range          = 'A';
  char uplo           = 'U';
  int n_dim           = n_act;
  int lda             = n_act;
  int ldz             = n_act;
  FullPrecReal vl     = 0;
  FullPrecReal vu     = 0;
  int il              = 0;
  int iu              = 0;
  FullPrecReal abstol = 0;
  int m_found         = 0;
  int info            = 0;

  std::vector<FullPrecReal> w(n_act);
  Matrix<FullPrecReal> Z(n_act, n_act);
  std::vector<int> isuppz(2 * n_act);

  int lwork_unused         = 0;
  int lrwork               = -1;
  int liwork               = -1;
  FullPrecReal rwork_query = 0;
  int iwork_query          = 0;

  LAPACK::hevr(jobz, range, uplo, n_dim, B_hat.data(), lda, vl, vu, il, iu, abstol, m_found, w.data(), Z.data(), ldz,
               isuppz.data(), nullptr, lwork_unused, &rwork_query, lrwork, &iwork_query, liwork, info);
  if (info != 0)
    throw std::runtime_error("Subspace overlap workspace query failed, dsyevr info = " + std::to_string(info));

  lrwork = std::max(1, static_cast<int>(rwork_query));
  liwork = std::max(1, iwork_query);
  std::vector<FullPrecReal> rwork(lrwork);
  std::vector<int> iwork(liwork);

  LAPACK::hevr(jobz, range, uplo, n_dim, B_hat.data(), lda, vl, vu, il, iu, abstol, m_found, w.data(), Z.data(), ldz,
               isuppz.data(), nullptr, lwork_unused, rwork.data(), lrwork, iwork.data(), liwork, info);
  if (info != 0)
    throw std::runtime_error("Subspace overlap diagonalization failed, dsyevr info = " + std::to_string(info));

  const FullPrecReal lambda_max = w[n_act - 1];
  const FullPrecReal cutoff     = tol * lambda_max;
  std::vector<int> kept;
  kept.reserve(n_act);
  for (int k = 0; k < n_act; ++k)
    if (w[k] > FullPrecReal(0) && w[k] >= cutoff)
      kept.push_back(k);

  const int r         = static_cast<int>(kept.size());
  const int n_dropped = n_act - r;
  {
    ScopedStreamFormat fmt_guard(app_log());
    app_log() << std::scientific << std::setprecision(1);
    if (lambda_max > FullPrecReal(0))
    {
      app_log() << "  Subspace overlap modes: kept = " << r << " / " << n_act << ", dropped = " << n_dropped
                << " (svd_tol = " << tol << ", lambda_min/lambda_max = " << (w[0] / lambda_max);
      if (r > 0 && n_dropped > 0)
        app_log() << ", max_dropped/lambda_max = " << (w[kept.front() - 1] / lambda_max)
                  << ", min_kept/lambda_max = " << (w[kept.front()] / lambda_max);
      app_log() << ")" << std::endl;
    }
    else
    {
      app_log() << "  Subspace overlap modes: kept = " << r << " / " << n_act << ", dropped = " << n_dropped
                << " (svd_tol = " << tol << ", lambda_max = " << lambda_max << ")" << std::endl;
    }
    if (r == 0)
    {
      app_warning() << "  All " << n_act << " active overlap modes were dropped by svd_tol = " << tol
                    << " (lambda_max = " << lambda_max << ", cutoff = " << cutoff
                    << "). Returning zero parameter update; lower svd_tol." << std::endl;
      return_trivial();
      return;
    }
  }

  // Step 3: Construct projection/whitening matrix P (N x M) with M = 1 + r
  // Row k of Z holds Fortran column k (eigenvector for w[k])
  const int M = 1 + r;
  Matrix<FullPrecReal> P(N, M);
  P       = FullPrecReal(0);
  P(0, 0) = FullPrecReal(1);
  for (int j = 0; j < r; ++j)
  {
    const int k                   = kept[j];
    const FullPrecReal inv_sqrt_w = FullPrecReal(1) / std::sqrt(w[k]);
    for (int a = 0; a < n_act; ++a)
      P(active[a], j + 1) = scale[a] * Z(k, a) * inv_sqrt_w;
  }

  // Step 4: Form H_tilde = P^T H P and solve standard non-symmetric eigenproblem via geev
  Matrix<FullPrecReal> H(N, N);
  for (int i = 0; i < N; ++i)
    for (int j = 0; j < N; ++j)
      H(i, j) = static_cast<FullPrecReal>(A(i, j));

  Matrix<FullPrecReal> HP(N, M);
  MatrixOperators::product(H, P, HP);

  Matrix<FullPrecReal> H_tilde(M, M);
  MatrixOperators::product_AtB(P, HP, H_tilde);

  // Transpose H_tilde for column-major LAPACK::geev
  MatrixOperators::transpose(H_tilde);

  char jl = 'N';
  char jr = 'V';
  int m_dim = M;
  std::vector<FullPrecReal> alphar(M), alphai(M);
  FullPrecReal vl_dummy = 0;
  int ldvl              = 1;
  Matrix<FullPrecReal> vr(M, M);
  int lwork             = -1;
  FullPrecReal work_opt = 0;

  LAPACK::geev(&jl, &jr, &m_dim, H_tilde.data(), &m_dim, alphar.data(), alphai.data(), &vl_dummy, &ldvl, vr.data(),
               &m_dim, &work_opt, &lwork, &info);
  if (info != 0)
    throw std::runtime_error("Subspace geev workspace query failed, info = " + std::to_string(info));

  lwork = std::max(1, static_cast<int>(work_opt));
  std::vector<FullPrecReal> work(lwork);

  LAPACK::geev(&jl, &jr, &m_dim, H_tilde.data(), &m_dim, alphar.data(), alphai.data(), &vl_dummy, &ldvl, vr.data(),
               &m_dim, work.data(), &lwork, &info);
  if (info != 0)
    throw std::runtime_error("Subspace diagonalization failed, geev info = " + std::to_string(info));

  // Normalize real whitened eigenvectors to unit l2 norm (so c^T S c = 1) and record |c_tilde_0|
  eigenvals.resize(M);
  is_real.resize(M);
  c0_overlaps.resize(M);
  const FullPrecReal wc_cutoff = std::max(tol, FullPrecReal(1e-4)) * lambda_max;
  if (wc_weights != nullptr)
    wc_weights->assign(M, Real(0));
  for (int k = 0; k < M; ++k)
  {
    eigenvals[k] = static_cast<Real>(alphar[k]);
    is_real[k]   = (alphai[k] == FullPrecReal(0));
    if (is_real[k])
    {
      FullPrecReal norm2 = 0;
      for (int j = 0; j < M; ++j)
        norm2 += vr(k, j) * vr(k, j);
      const FullPrecReal norm = std::sqrt(norm2);
      if (norm > FullPrecReal(0))
      {
        const FullPrecReal inv_norm = FullPrecReal(1) / norm;
        for (int j = 0; j < M; ++j)
          vr(k, j) *= inv_norm;
        c0_overlaps[k] = static_cast<Real>(std::abs(vr(k, 0)));
        if (wc_weights != nullptr)
        {
          FullPrecReal param_norm2 = 0;
          FullPrecReal wc_w        = 0;
          for (int j = 0; j < r; ++j)
          {
            const FullPrecReal wj = vr(k, j + 1) * vr(k, j + 1);
            param_norm2 += wj;
            if (w[kept[j]] >= wc_cutoff)
              wc_w += wj;
          }
          (*wc_weights)[k] = param_norm2 > FullPrecReal(0) ? static_cast<Real>(wc_w / param_norm2) : Real(0);
        }
      }
      else
      {
        c0_overlaps[k] = Real(0);
      }
    }
    else
    {
      c0_overlaps[k] = Real(0);
    }
  }

  // Back-project eigenvectors: C^T = vr * P^T (row k is c_k = P * c_tilde_k)
  Matrix<FullPrecReal> evecs_fp(M, N);
  MatrixOperators::product_ABt(vr, P, evecs_fp);

  eigenvectors.resize(M, N);
  for (int k = 0; k < M; ++k)
    for (int i = 0; i < N; ++i)
      eigenvectors(k, i) = static_cast<Real>(evecs_fp(k, i));
}

} // namespace qmcplusplus

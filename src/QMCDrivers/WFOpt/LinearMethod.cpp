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


#include "LinearMethod.h"
#include "Eigensolver.h"
#include "Host/ScopedStreamFormat.h"
#include <cassert>
#include <cmath>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <vector>
#include "CostFunction.h"
#include <CPU/BLAS.hpp>
#include "CPU/math.hpp"
#include "Numerics/MatrixOperators.h"
#include "Numerics/DeterminantOperators.h"


namespace qmcplusplus
{

LinearMethod::Real LinearMethod::getLowestEigenvector_Inv(Matrix<Real>& A, Matrix<Real>& B, std::vector<Real>& ev)
{
  int Nl(ev.size());
  std::vector<Real> alphar(Nl);
  Matrix<Real> eigenT(Nl, Nl);
  Real zerozero = A(0, 0);
  Eigensolver::solveGeneralizedEigenvalues_Inv(A, B, alphar, eigenT);
  return selectEigenvalue(alphar, eigenT, zerozero, ev);
}

LinearMethod::Real LinearMethod::getLowestEigenvector_Gen(Matrix<Real>& A, Matrix<Real>& B, std::vector<Real>& ev)
{
  int Nl(ev.size());
  std::vector<Real> alphar(Nl);
  Matrix<Real> eigenT(Nl, Nl);
  Real zerozero = A(0, 0);
  Eigensolver::solveGeneralizedEigenvalues(A, B, alphar, eigenT);
  return selectEigenvalue(alphar, eigenT, zerozero, ev);
}

LinearMethod::Real LinearMethod::getLowestEigenvector_Subspace(const Matrix<Real>& A,
                                                               const Matrix<Real>& B,
                                                               const std::vector<bool>& active_params,
                                                               std::vector<Real>& ev,
                                                               FullPrecReal tol,
                                                               Real min_c0,
                                                               Real* subspace_spectral_gap,
                                                               Real applied_shift_s)
{
  std::vector<Real> eigenvals;
  std::vector<bool> is_real;
  std::vector<Real> c0_overlaps;
  Matrix<Real> eigenvectors;
  std::vector<Real> wc_weights;
  Eigensolver::solveGeneralizedEigenvalues_Subspace(A, B, active_params, tol, eigenvals, is_real, c0_overlaps,
                                                    eigenvectors,
                                                    subspace_spectral_gap != nullptr ? &wc_weights : nullptr);
  int selected_idx       = -1;
  const Real lowest_eval = selectGroundStateEigenvector(eigenvals, is_real, c0_overlaps, eigenvectors, ev, min_c0,
                                                        &selected_idx);

  if (subspace_spectral_gap != nullptr)
  {
    const Real e0               = A(0, 0);
    const Real min_positive_gap = std::numeric_limits<Real>::epsilon() *
        std::max(Real(1), std::abs(e0) + std::abs(applied_shift_s)) * Real(16);
    Real delta_e_min = Real(0);
    int n_wc_modes   = 0;
    const int M      = static_cast<int>(eigenvals.size());
    for (int k = 0; k < M; ++k)
    {
      if (k == selected_idx || !is_real[k] || !qmcplusplus::isfinite(eigenvals[k]))
        continue;
      if (wc_weights[k] < Real(0.5))
        continue;
      const Real gap = eigenvals[k] - e0 - applied_shift_s * (Real(1) - c0_overlaps[k] * c0_overlaps[k]);
      if (gap > min_positive_gap)
      {
        ++n_wc_modes;
        if (delta_e_min == Real(0) || gap < delta_e_min)
          delta_e_min = gap;
      }
    }
    *subspace_spectral_gap = delta_e_min;

    ScopedStreamFormat fmt_guard(app_log());
    app_log() << std::scientific << std::setprecision(4) << "  Subspace spectral gap: delta_e_min = " << delta_e_min
              << " (" << n_wc_modes << " well-conditioned real modes), shift_s = " << applied_shift_s;
    if (delta_e_min > Real(0))
      app_log() << " (shift_s / delta_e_min = " << std::setprecision(2) << (applied_shift_s / delta_e_min) << ")";
    app_log() << std::endl;
    if (delta_e_min == Real(0))
      app_warning() << "  No well-conditioned positive subspace spectral gap found; adaptive shift_i will retain its "
                       "current value and shift_s will fall back to fixed bounds."
                    << std::endl;
  }

  return lowest_eval;
}

LinearMethod::Real LinearMethod::selectGroundStateEigenvector(const std::vector<Real>& eigenvals,
                                                              const std::vector<bool>& is_real,
                                                              const std::vector<Real>& c0_overlaps,
                                                              const Matrix<Real>& eigenvectors,
                                                              std::vector<Real>& ev,
                                                              Real min_c0,
                                                              int* selected_idx_out)
{
  if (selected_idx_out != nullptr)
    *selected_idx_out = -1;

  const int M = static_cast<int>(eigenvals.size());
  const int N = static_cast<int>(ev.size());
  assert(M >= 1);
  assert(N >= 1);
  assert(static_cast<int>(is_real.size()) == M);
  assert(static_cast<int>(c0_overlaps.size()) == M);
  assert(eigenvectors.rows() == M);
  assert(eigenvectors.cols() == N);

  int best_idx         = -1;
  Real best_eval       = std::numeric_limits<Real>::max();
  int fallback_idx     = -1;
  Real fallback_c0     = Real(-1);
  Real fallback_eval   = std::numeric_limits<Real>::max();

  for (int k = 0; k < M; ++k)
  {
    if (!is_real[k] || !qmcplusplus::isfinite(eigenvals[k]))
      continue;
    const Real c0_raw = eigenvectors(k, 0);
    if (c0_raw == Real(0) || !qmcplusplus::isfinite(c0_raw))
      continue;

    const Real overlap = c0_overlaps[k];
    if (overlap >= min_c0)
    {
      if (best_idx < 0 || eigenvals[k] < best_eval)
      {
        best_idx  = k;
        best_eval = eigenvals[k];
      }
    }

    if (fallback_idx < 0 || overlap > fallback_c0 || (overlap == fallback_c0 && eigenvals[k] < fallback_eval))
    {
      fallback_idx  = k;
      fallback_c0   = overlap;
      fallback_eval = eigenvals[k];
    }
  }

  int selected_idx = best_idx;
  if (selected_idx < 0)
  {
    if (fallback_idx < 0)
      throw std::runtime_error("selectGroundStateEigenvector: no real eigenvector with non-zero c0 found");
    ScopedStreamFormat fmt_guard(app_log());
    app_warning() << std::scientific << std::setprecision(1) << "  No real eigenvector reached min_c0 = " << min_c0
                  << " (max |c_tilde_0| = " << fallback_c0
                  << "). Falling back to real mode with largest |c_tilde_0|; consider lowering min_c0 or increasing "
                     "shift_s / samples."
                  << std::endl;
    selected_idx = fallback_idx;
  }

  const Real selected_eval = eigenvals[selected_idx];
  const Real selected_c0   = c0_overlaps[selected_idx];
  int num_real_valid       = 0;
  int num_above_min_c0     = 0;
  int num_skipped_lower    = 0;
  Real max_skipped_c0      = Real(-1);
  Real min_skipped_eval    = std::numeric_limits<Real>::max();
  for (int k = 0; k < M; ++k)
  {
    if (!is_real[k] || !qmcplusplus::isfinite(eigenvals[k]))
      continue;
    const Real c0_raw = eigenvectors(k, 0);
    if (c0_raw == Real(0) || !qmcplusplus::isfinite(c0_raw))
      continue;
    ++num_real_valid;
    if (c0_overlaps[k] >= min_c0)
      ++num_above_min_c0;
    else if (eigenvals[k] < selected_eval)
    {
      ++num_skipped_lower;
      if (c0_overlaps[k] > max_skipped_c0)
        max_skipped_c0 = c0_overlaps[k];
      if (eigenvals[k] < min_skipped_eval)
        min_skipped_eval = eigenvals[k];
    }
  }

  app_log() << "  Selected subspace eigenmode: eigenvalue = " << selected_eval;
  {
    ScopedStreamFormat fmt_guard(app_log());
    app_log() << std::scientific << std::setprecision(1) << ", |c_tilde_0| = " << selected_c0
              << " (min_c0 = " << min_c0 << ", real modes >= min_c0: " << num_above_min_c0 << " / " << num_real_valid
              << ")";
  }
  if (num_skipped_lower > 0)
  {
    app_log() << "; skipped " << num_skipped_lower
              << " lower-eigenvalue real mode(s) with |c_tilde_0| < min_c0 (lowest eigenvalue = " << min_skipped_eval;
    ScopedStreamFormat fmt_guard(app_log());
    app_log() << std::scientific << std::setprecision(1) << ", max skipped |c_tilde_0| = " << max_skipped_c0 << ")";
  }
  app_log() << std::endl;

  if (selected_idx_out != nullptr)
    *selected_idx_out = selected_idx;

  const Real c0 = eigenvectors(selected_idx, 0);
  ev[0]         = Real(1);
  for (int i = 1; i < N; ++i)
    ev[i] = eigenvectors(selected_idx, i) / c0;

  return selected_eval;
}

// Input
//  -eigenvals
//  -eigenvectors
//  Returns selected eigenvalue
//   - ev - scaled eigenvector corresponding to selected eigenvalue

LinearMethod::Real LinearMethod::selectEigenvalue(std::vector<Real>& eigenvals,
                                                  Matrix<Real>& eigenvectors,
                                                  Real zerozero,
                                                  std::vector<Real>& ev)
{
  // Filter and sort to find desired eigenvalue.
  // Filter accepts eigenvalues between E_0 and E_0 - 100.0,
  // where E_0 is H(0,0), the current estimate for the VMC energy.
  // Sort searches for eigenvalue closest to E_0 - 2.0
  int Nl = eigenvals.size();

  bool found_any_eigenvalue = false;
  std::vector<std::pair<Real, int>> mappedEigenvalues(Nl);
  for (int i = 0; i < Nl; i++)
  {
    Real evi(eigenvals[i]);
    if ((evi < zerozero) && (evi > (zerozero - 1e2)))
    {
      mappedEigenvalues[i].first  = (evi - zerozero + 2.0) * (evi - zerozero + 2.0);
      mappedEigenvalues[i].second = i;
      found_any_eigenvalue        = true;
    }
    else
    {
      mappedEigenvalues[i].first  = std::numeric_limits<Real>::max();
      mappedEigenvalues[i].second = i;
    }
  }

  // Sometimes there is no eigenvalue less than E_0, but there is one slightly higher.
  // Run filter and sort again, except this time accept eigenvalues between E_0 + 100.0 and E_0 - 100.0.
  // Since it's already been determined there are no eigenvalues below E_0, the sort
  // finds the eigenvalue closest to E_0.
  if (!found_any_eigenvalue)
  {
    app_log() << "No eigenvalues passed initial filter. Trying broader 100 a.u. filter" << std::endl;

    bool found_higher_eigenvalue = false;
    for (int i = 0; i < Nl; i++)
    {
      Real evi(eigenvals[i]);
      if ((evi < zerozero + 1e2) && (evi > (zerozero - 1e2)))
      {
        mappedEigenvalues[i].first  = (evi - zerozero + 2.0) * (evi - zerozero + 2.0);
        mappedEigenvalues[i].second = i;
        found_higher_eigenvalue     = true;
      }
      else
      {
        mappedEigenvalues[i].first  = std::numeric_limits<Real>::max();
        mappedEigenvalues[i].second = i;
      }
    }
    if (!found_higher_eigenvalue)
    {
      app_log() << "No eigenvalues passed second filter. Optimization is likely to fail." << std::endl;
    }
  }
  std::sort(mappedEigenvalues.begin(), mappedEigenvalues.end());
  //         for (int i=0; i<4; i++) app_log()<<i<<": "<<alphar[mappedEigenvalues[i].second]<< std::endl;
  for (int i = 0; i < Nl; i++)
    ev[i] = eigenvectors(mappedEigenvalues[0].second, i) / eigenvectors(mappedEigenvalues[0].second, 0);
  return eigenvals[mappedEigenvalues[0].second];
}


LinearMethod::Real LinearMethod::getLowestEigenvector(Matrix<Real>& A, std::vector<Real>& ev)
{
  int Nl(ev.size());
  //   Getting the optimal worksize
  Real zerozero = A(0, 0);
  char jl('N');
  char jr('V');
  std::vector<Real> alphar(Nl), alphai(Nl), beta(Nl);
  Matrix<Real> eigenT(Nl, Nl);
  Matrix<Real> eigenD(Nl, Nl);
  int info;
  int lwork(-1);
  std::vector<Real> work(1);
  LAPACK::geev(&jl, &jr, &Nl, A.data(), &Nl, &alphar[0], &alphai[0], eigenD.data(), &Nl, eigenT.data(), &Nl, &work[0],
               &lwork, &info);
  lwork = int(work[0]);
  work.resize(lwork);

  LAPACK::geev(&jl, &jr, &Nl, A.data(), &Nl, &alphar[0], &alphai[0], eigenD.data(), &Nl, eigenT.data(), &Nl, &work[0],
               &lwork, &info);
  if (info != 0)
  {
    APP_ABORT("Invalid Matrix Diagonalization Function!");
  }

  // Filter and sort to find desired eigenvalue.
  // Filter accepts eigenvalues between E_0 and E_0 - 100.0,
  // where E_0 is H(0,0), the current estimate for the VMC energy.
  // Sort searches for eigenvalue closest to E_0 - 2.0

  bool found_any_eigenvalue = false;
  std::vector<std::pair<Real, int>> mappedEigenvalues(Nl);
  for (int i = 0; i < Nl; i++)
  {
    Real evi(alphar[i]);
    if ((evi < zerozero) && (evi > (zerozero - 1e2)))
    {
      mappedEigenvalues[i].first  = (evi - zerozero + 2.0) * (evi - zerozero + 2.0);
      mappedEigenvalues[i].second = i;
      found_any_eigenvalue        = true;
    }
    else
    {
      mappedEigenvalues[i].first  = std::numeric_limits<Real>::max();
      mappedEigenvalues[i].second = i;
    }
  }

  // Sometimes there is no eigenvalue less than E_0, but there is one slightly higher.
  // Run filter and sort again, except this time accept eigenvalues between E_0 + 100.0 and E_0 - 100.0.
  // Since it's already been determined there are no eigenvalues below E_0, the sort
  // finds the eigenvalue closest to E_0.
  if (!found_any_eigenvalue)
  {
    app_log() << "No eigenvalues passed initial filter. Trying broader 100 a.u. filter" << std::endl;

    bool found_higher_eigenvalue = false;
    for (int i = 0; i < Nl; i++)
    {
      Real evi(alphar[i]);
      if ((evi < zerozero + 1e2) && (evi > (zerozero - 1e2)))
      {
        mappedEigenvalues[i].first  = (evi - zerozero + 2.0) * (evi - zerozero + 2.0);
        mappedEigenvalues[i].second = i;
        found_higher_eigenvalue     = true;
      }
      else
      {
        mappedEigenvalues[i].first  = std::numeric_limits<Real>::max();
        mappedEigenvalues[i].second = i;
      }
    }
    if (!found_higher_eigenvalue)
    {
      app_log() << "No eigenvalues passed second filter. Optimization is likely to fail." << std::endl;
    }
  }
  std::sort(mappedEigenvalues.begin(), mappedEigenvalues.end());
  //         for (int i=0; i<4; i++) app_log()<<i<<": "<<alphar[mappedEigenvalues[i].second]<< std::endl;
  for (int i = 0; i < Nl; i++)
    ev[i] = eigenT(mappedEigenvalues[0].second, i) / eigenT(mappedEigenvalues[0].second, 0);
  return alphar[mappedEigenvalues[0].second];
  //     }
}

void LinearMethod::getNonLinearRange(int& first, int& last, const CostFunction& optTarget)
{
  std::vector<int> types;
  optTarget.getParameterTypes(types);
  first = 0;
  last  = types.size();
  //assume all non-linear coeffs are together.
  if (types[0] == optimize::LINEAR_P)
  {
    int i(0);
    while (i < types.size())
    {
      if (types[i] == optimize::LINEAR_P)
        first = i;
      i++;
    }
    first++;
  }
  else
  {
    int i(types.size() - 1);
    while (i >= 0)
    {
      if (types[i] == optimize::LINEAR_P)
        last = i;
      i--;
    }
  }
  //     returns the number of non-linear parameters.
  //    app_log()<<"line params: "<<first<<" "<<last<< std::endl;
}

LinearMethod::Real LinearMethod::getNonLinearRescale(std::vector<Real>& dP,
                                                     Matrix<Real>& S,
                                                     const CostFunction& optTarget)
{
  int first(0), last(0);
  getNonLinearRange(first, last, optTarget);
  if (first == last)
    return 1.0;
  Real rescale(1.0);
  Real xi(0.5);
  Real D(0.0);
  for (int i = first; i < last; i++)
    for (int j = first; j < last; j++)
      D += S(i + 1, j + 1) * dP[i + 1] * dP[j + 1];
  rescale = (1 - xi) * D / ((1 - xi) + xi * std::sqrt(1 + D));
  rescale = 1.0 / (1.0 - rescale);
  //     app_log()<<"rescale: "<<rescale<< std::endl;
  return rescale;
}



} // namespace qmcplusplus

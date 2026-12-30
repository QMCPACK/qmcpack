//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2024 QMCPACK developers.
//
// File developed by: Miguel Morales, moralessilva2@llnl.gov, Lawrence Livermore National Laboratory
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Mark Dewing, markdewing@gmail.com
//////////////////////////////////////////////////////////////////////////////////////


/** @file EigenSolver.h
 * @brief EigenSolver related functions.
 */
#ifndef QMCPLUSPLUS_EIGENSOLVER_H
#define QMCPLUSPLUS_EIGENSOLVER_H

#include <Configuration.h>
#include <OhmmsPETE/OhmmsMatrix.h>

namespace qmcplusplus
{

class Eigensolver
{
  using Real         = QMCTraits::RealType;
  using FullPrecReal = QMCTraits::FullPrecRealType;

public:
  /** Use generalized eigenvalue solver
   *  @param[in]  A Hamiltonian matrix
   *  @param[in]  B Overlap matrix
   *  @param[out] eigenvals Eigenvalues
   *  @param[out] eigenvectors Eigenvectors corresponding to the eigenvalues
   *
   */
  static void solveGeneralizedEigenvalues(Matrix<Real>& A,
                                          Matrix<Real>& B,
                                          std::vector<Real>& eigenvals,
                                          Matrix<Real>& eigenvectors);

  /** Solve by explicitly inverting the overlap matrix
   *  @param[in]  A Hamiltonian matrix
   *  @param[in]  B Overlap matrix
   *  @param[out] eigenvals Eigenvalues
   *  @param[out] eigenvectors Eigenvectors corresponding to the eigenvalues
   *
   */
  static void solveGeneralizedEigenvalues_Inv(Matrix<Real>& A,
                                              Matrix<Real>& B,
                                              std::vector<Real>& eigenvals,
                                              Matrix<Real>& eigenvectors);

  /** Solve generalized eigenvalue problem in the Jacobi-scaled well-conditioned
   *  subspace of symmetric positive-semidefinite overlap matrix B.
   *
   *  Assumes B has block-diagonal structure diag(1, S_pp) with S_pp symmetric PSD.
   *  Internally uses FullPrecReal (double) so tolerances like 1e-8 remain accurate
   *  in mixed-precision builds.
   *
   *  @param[in]  A Hamiltonian matrix (N x N)
   *  @param[in]  B Overlap matrix (N x N)
   *  @param[in]  active_params Per-parameter mask (size N - 1); false entries are frozen before Jacobi scaling
   *  @param[in]  tol Relative eigenvalue cutoff for scaled overlap block (keep lambda >= tol * lambda_max)
   *  @param[out] eigenvals Real parts of eigenvalues (resized to M = 1 + r)
   *  @param[out] is_real True if eigenvalue k is real (alphai[k] == 0) (resized to M)
   *  @param[out] c0_overlaps Whitened/S-norm overlap |c_tilde_0| in [0, 1] for real modes, 0 for complex (resized to M)
   *  @param[out] eigenvectors Back-projected eigenvectors in rows (resized to M x N); real rows satisfy c^T S c = 1
   *  @param[out] wc_weights Optional output (resized to M): fraction of each real whitened eigenvector's
   *              parameter-subspace squared l2 norm (excluding component 0) in the well-conditioned overlap modes
   *              (lambda_k >= max(tol, 1e-4) * lambda_max); 0 for complex modes or pure component-0 modes
   */
  static void solveGeneralizedEigenvalues_Subspace(const Matrix<Real>& A,
                                                   const Matrix<Real>& B,
                                                   const std::vector<bool>& active_params,
                                                   FullPrecReal tol,
                                                   std::vector<Real>& eigenvals,
                                                   std::vector<bool>& is_real,
                                                   std::vector<Real>& c0_overlaps,
                                                   Matrix<Real>& eigenvectors,
                                                   std::vector<Real>* wc_weights = nullptr);
};
} // namespace qmcplusplus
#endif

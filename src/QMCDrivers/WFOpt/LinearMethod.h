//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2022 QMCPACK developers.
//
// File developed by: Miguel Morales, moralessilva2@llnl.gov, Lawrence Livermore National Laboratory
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Miguel Morales, moralessilva2@llnl.gov, Lawrence Livermore National Laboratory
//////////////////////////////////////////////////////////////////////////////////////


/** @file LinearMethod.h
 * @brief LinearMethod related functions.
 */
#ifndef QMCPLUSPLUS_LINEARMETHOD_H
#define QMCPLUSPLUS_LINEARMETHOD_H

#include <Configuration.h>
#include <NewTimer.h>
#include <OhmmsPETE/OhmmsMatrix.h>

namespace qmcplusplus
{
///forward declaration of a cost function
class CostFunction;

class LinearMethod
{
  using Real         = QMCTraits::RealType;
  using FullPrecReal = QMCTraits::FullPrecRealType;

  // obtain the range of non-linear parameters
  static void getNonLinearRange(int& first, int& last, const CostFunction& optTarget);

public:
  /** Select eigenvalue and return corresponding scaled eigenvector
   *  @param[in] eigenvals Eigenvalues
   *  @param[in] eigenvectors Eigenvectors
   *  @param[in] zerozero The H(0,0) element, used to guide eigenvalue selection
   *  @param[out] ev The eigenvector scaled by the reciprocal of the first element
   *  @return The selected eigenvalue
   */
  static Real selectEigenvalue(std::vector<Real>& eigenvals,
                               Matrix<Real>& eigenvectors,
                               Real zerozero,
                               std::vector<Real>& ev);

  /** Scale-free ground-state eigenvalue selection using whitened/S-norm overlaps |c_tilde_0|.
   *
   *  Considers only real eigenpairs (is_real[k] == true). Among modes with
   *  c0_overlaps[k] >= min_c0, selects the one with the lowest real eigenvalue.
   *  If no real mode reaches min_c0, falls back to the real mode with the largest c0_overlaps[k].
   *
   *  @param[in] eigenvals Real parts of eigenvalues (size M)
   *  @param[in] is_real True if eigenvalue k is real (size M)
   *  @param[in] c0_overlaps Whitened/S-norm overlap |c_tilde_0| for each mode (size M)
   *  @param[in] eigenvectors Eigenvectors stored in rows (M x N)
   *  @param[out] ev Selected eigenvector scaled by 1 / c_0 (size N)
   *  @param[in] min_c0 Minimum required |c_tilde_0| overlap (default 0.1)
   *  @param[out] selected_idx_out Optional output for the selected eigenmode index in [0, M)
   *  @return The selected eigenvalue
   */
  static Real selectGroundStateEigenvector(const std::vector<Real>& eigenvals,
                                           const std::vector<bool>& is_real,
                                           const std::vector<Real>& c0_overlaps,
                                           const Matrix<Real>& eigenvectors,
                                           std::vector<Real>& ev,
                                           Real min_c0           = Real(0.1),
                                           int* selected_idx_out = nullptr);

  /** Solve the generalized eigenvalue problem and return a scaled eigenvector corresponding to the selected eigenvalue
   * @param[in] A Hamiltonian matrix
   * @param[in] B Overlap matrix
   * @param[out] ev Scaled eigenvector
   *
   * This uses a regular eigenvalue solver for B^-1 A (LAPACK geev).
   * In theory using the generalized eigenvalue solver is more numerically stable, but
   * in practice this solver is sufficiently stable, and is faster than the generalized solver.
   */
  static Real getLowestEigenvector_Inv(Matrix<Real>& A, Matrix<Real>& B, std::vector<Real>& ev);

  /** Solve the generalized eigenvalue problem and return a scaled eigenvector corresponding to the selected eigenvalue
   * @param[in] A Hamiltonian matrix
   * @param[in] B Overlap matrix
   * @param[out] ev Scaled eigenvector
   *
   * This uses a generalized eigenvalue solver (LAPACK ggev).
   */
  static Real getLowestEigenvector_Gen(Matrix<Real>& A, Matrix<Real>& B, std::vector<Real>& ev);

  /** Solve the generalized eigenvalue problem in the Jacobi-scaled well-conditioned
   *  subspace of B and select the ground-state eigenvector using S-norm overlap |c_tilde_0|.
   * @param[in] A Hamiltonian matrix
   * @param[in] B Overlap matrix
   * @param[in] active_params Per-parameter mask (size N - 1); false entries are frozen
   * @param[out] ev Scaled eigenvector (size N)
   * @param[in] tol Relative eigenvalue cutoff for scaled overlap block (default 1e-8)
   * @param[in] min_c0 Minimum required |c_tilde_0| overlap (default 0.1)
   * @param[out] subspace_spectral_gap Optional output for smallest positive subspace spectral gap
   *             delta_e_min extracted from well-conditioned real geev eigenmodes (wc_weight >= 0.5)
   *             with the shift_s contribution subtracted (retaining any shift_i present in A); 0 if unavailable
   * @param[in] applied_shift_s Overlap shift already added to A_pp (subtracted via shift_s * (1 - c0^2) when computing delta_e_min)
   */
  static Real getLowestEigenvector_Subspace(const Matrix<Real>& A,
                                            const Matrix<Real>& B,
                                            const std::vector<bool>& active_params,
                                            std::vector<Real>& ev,
                                            FullPrecReal tol            = FullPrecReal(1e-8),
                                            Real min_c0                 = Real(0.1),
                                            Real* subspace_spectral_gap = nullptr,
                                            Real applied_shift_s        = Real(0));

  //asymmetric EV
  static Real getLowestEigenvector(Matrix<Real>& A, std::vector<Real>& ev);
  // compute a rescale factor. Ye: Where is the method from?
  static Real getNonLinearRescale(std::vector<Real>& dP, Matrix<Real>& S, const CostFunction& optTarget);
};
} // namespace qmcplusplus
#endif

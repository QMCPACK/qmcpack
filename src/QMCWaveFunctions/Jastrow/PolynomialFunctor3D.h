//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Jeongnim Kim, jeongnim.kim@intel.com, University of Illinois at Urbana-Champaign
//                    Ken Esler, kpesler@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//                    Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@intel.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#ifndef QMCPLUSPLUS_POLYNOMIAL3D_FUNCTOR_H
#define QMCPLUSPLUS_POLYNOMIAL3D_FUNCTOR_H

#include "OptimizableObject.h"
#include "OhmmsPETE/OhmmsArray.h"
#include "OhmmsPETE/OhmmsMatrix.h"
#include "OhmmsPETE/Tensor.h"
#include "OhmmsPETE/TinyVector.h"
#include "OhmmsSoA/VectorSoaContainer.h"
#include "Utilities/ProgressReportEngine.h"
#include "OhmmsData/AttributeSet.h"
#include <algorithm>
#include <sstream>
#include <vector>

namespace qmcplusplus
{
/** Three-body electron-electron-ion polynomial Jastrow functor used by JeeIOrbitalSoA.
 *
 * Represents the symmetric three-body correlation function
 * \f[
 *   u(r_{12}, r_{1I}, r_{2I}) =
 *     (r_{1I} - L)^C (r_{2I} - L)^C
 *     \sum_{l=0}^{N_{eI}} \sum_{m=0}^{N_{eI}} \sum_{n=0}^{N_{ee}}
 *       \gamma_{lmn} \, r_{1I}^l \, r_{2I}^m \, r_{12}^n,
 * \f]
 * for \f$ r_{1I} < L \f$ and \f$ r_{2I} < L \f$ (and \f$ 0 \f$ otherwise), where
 * \f$ L = \tfrac{1}{2} r_{\text{cut}} \f$ and \f$ C = 3 \f$ ensures \f$ C^2 \f$
 * continuity at the cutoff sphere \f$ r_{iI} = L \f$.
 *
 * Symmetry and no-cusp constraints:
 * - Electron exchange symmetry requires \f$ \gamma_{lmn} = \gamma_{mln} \f$, yielding
 *   \f$ N_\gamma = \tfrac{1}{2}(N_{eI}+1)(N_{eI}+2)(N_{ee}+1) \f$ unique coefficients
 *   stored in @c GammaVec and unpacked into the symmetric 3D tensor @c gamma(l,m,n).
 * - Zero e-e cusp (\f$ \partial_{r_{12}} u|_{r_{12}=0} = 0 \f$, \f$ 2 N_{eI} + 1 \f$ equations)
 *   and zero e-I cusp (\f$ \partial_{r_{1I}} u|_{r_{1I}=0} = 0 \f$, \f$ N_{eI} + N_{ee} + 1 \f$
 *   equations) impose \f$ N_c \f$ linear constraints assembled in @c ConstraintMatrix and
 *   Gauss-Jordan row-reduced in resize().
 * - The remaining \f$ N_p = N_\gamma - N_c \f$ independent variational parameters are stored in
 *   @c Parameters (flagged by @c IndepVar); dependent entries of @c GammaVec are reconstructed
 *   linearly from @c Parameters in reset_gamma().
 * - Because the mapping from @c Parameters to @c GammaVec is linear and constant, parameter
 *   derivatives can be accumulated in raw basis space via accumulateDerivVal() /
 *   accumulateDerivValV() / accumulateDerivValFixedR1() / accumulateDerivValAndKinetic()
 *   and projected once via projectDerivatives().
 */
class PolynomialFunctor3D : public OptimizableObject
{
public:
  using real_type  = OptVariables::real_type;
  using value_type = real_type;

  /// Order of continuity at the cutoff radius \f$ L = r_{\text{cut}} / 2 \f$
  static constexpr int C = 3;

  /// Channel indices in the 9-component SoA output buffer filled by evaluateVGL().
  enum VGLChannel : int
  {
    VAL    = 0,
    GRAD0  = 1,
    GRAD1  = 2,
    GRAD2  = 3,
    HESS00 = 4,
    HESS11 = 5,
    HESS22 = 6,
    HESS01 = 7,
    HESS02 = 8,
    NUM_VGL_CHANNELS
  };

private:
  /// Polynomial degree in electron-ion distances \f$ r_{1I}, r_{2I} \f$
  int N_eI;
  /// Polynomial degree in electron-electron distance \f$ r_{12} \f$
  int N_ee;
  /// Total cutoff parameter \f$ r_{\text{cut}} = 2 L \f$ parsed from XML
  real_type cutoff_radius;
  /// Electron-ion cutoff radius \f$ L = \tfrac{1}{2} r_{\text{cut}} \f$
  real_type L_;
  /// Symmetric 3D coefficient tensor \f$ \gamma(l, m, n) = \gamma(m, l, n) \f$
  Array<real_type, 3> gamma;
  /// Maps \f$ (l, m, n) \f$ to the packed symmetric index in \f$ [0, \text{NumGamma}) \f$
  Array<int, 3> index;
  /// True for packed \f$ \gamma \f$ indices chosen as independent variational parameters
  std::vector<bool> IndepVar;
  /// Packed symmetric coefficients \f$ \gamma \f$ of length @c NumGamma
  std::vector<real_type> GammaVec;
  /// Number of linear cusp constraints \f$ N_c \f$
  int NumConstraints;
  /// Number of unique symmetric coefficients \f$ N_\gamma \f$
  int NumGamma;
  /// Row-reduced constraint matrix of shape \f$ (N_c \times N_\gamma) \f$
  Matrix<real_type> ConstraintMatrix;
  /// Independent optimizable parameters of length \f$ N_p = N_\gamma - N_c \f$
  std::vector<real_type> Parameters;
  /// Species labels for logging
  std::string iSpecies, eSpecies1, eSpecies2;
  /// Overall scaling factor applied to @c Parameters when forming @c GammaVec
  real_type scale;
  /// If true, parameters are excluded from optimization (@c optimize="no")
  bool notOpt;

  /** Resize coefficient/constraint storage and row-reduce the no-cusp constraint matrix.
   * @param neI polynomial order in \f$ r_{1I}, r_{2I} \f$
   * @param nee polynomial order in \f$ r_{12} \f$
   */
  void resize(int neI, int nee)
  {
    N_eI           = neI;
    N_ee           = nee;
    L_             = real_type(0.5) * cutoff_radius;
    const double L = L_;
    gamma.resize(N_eI + 1, N_eI + 1, N_ee + 1);
    index.resize(N_eI + 1, N_eI + 1, N_ee + 1);
    NumGamma       = ((N_eI + 1) * (N_eI + 2) / 2 * (N_ee + 1));
    NumConstraints = (2 * N_eI + 1) + (N_eI + N_ee + 1);
    int numParams  = NumGamma - NumConstraints;
    Parameters.resize(numParams);
    GammaVec.resize(NumGamma);
    ConstraintMatrix.resize(NumConstraints, NumGamma);

    // Assign symmetric packed indices: index(l, m, n) == index(m, l, n)
    int num = 0;
    for (int m = 0; m <= N_eI; m++)
      for (int l = m; l <= N_eI; l++)
        for (int n = 0; n <= N_ee; n++)
          index(l, m, n) = index(m, l, n) = num++;
    assert(num == NumGamma);

    // Assemble linear no-cusp constraint matrix
    ConstraintMatrix = 0.0;
    int k;
    // e-e no-cusp constraint: d/dr_12 u|_{r_12=0} = 0
    for (k = 0; k <= 2 * N_eI; k++)
    {
      for (int m = 0; m <= k; m++)
      {
        int l = k - m;
        if (l <= N_eI && m <= N_eI)
        {
          int i = index(l, m, 1);
          if (l > m)
            ConstraintMatrix(k, i) = 2.0;
          else if (l == m)
            ConstraintMatrix(k, i) = 1.0;
        }
      }
    }
    // e-I no-cusp constraint: d/dr_1I u|_{r_1I=0} = 0
    for (int kp = 0; kp <= N_eI + N_ee; kp++)
    {
      if (kp <= N_ee)
      {
        ConstraintMatrix(k + kp, index(0, 0, kp)) = (real_type)C;
        ConstraintMatrix(k + kp, index(0, 1, kp)) = -L;
      }
      for (int l = 1; l <= kp; l++)
      {
        int n = kp - l;
        if (n >= 0 && n <= N_ee && l <= N_eI)
        {
          ConstraintMatrix(k + kp, index(l, 0, n)) = (real_type)C;
          ConstraintMatrix(k + kp, index(l, 1, n)) = -L;
        }
      }
    }

    // Gauss-Jordan row reduction to partition dependent vs. independent variables
    IndepVar.resize(NumGamma, false);
    std::fill(IndepVar.begin(), IndepVar.end(), false);
    int col = -1;
    for (int row = 0; row < NumConstraints; row++)
    {
      int max_loc;
      real_type max_abs;
      do
      {
        col++;
        max_loc = row;
        max_abs = std::abs(ConstraintMatrix(row, col));
        for (int ri = row + 1; ri < NumConstraints; ri++)
        {
          real_type abs_val = std::abs(ConstraintMatrix(ri, col));
          if (abs_val > max_abs)
          {
            max_loc = ri;
            max_abs = abs_val;
          }
        }
        if (max_abs < 1.0e-6)
          IndepVar[col] = true;
      } while (max_abs < 1.0e-6);
      ConstraintMatrix.swap_rows(row, max_loc);
      real_type lead_inv = 1.0 / ConstraintMatrix(row, col);
      for (int c = 0; c < NumGamma; c++)
        ConstraintMatrix(row, c) *= lead_inv;
      // Eliminate column entries in all other rows
      for (int ri = 0; ri < NumConstraints; ri++)
      {
        if (ri != row)
        {
          real_type val = ConstraintMatrix(ri, col);
          for (int c = 0; c < NumGamma; c++)
            ConstraintMatrix(ri, c) -= val * ConstraintMatrix(row, c);
        }
      }
    }
    for (int c = col + 1; c < NumGamma; c++)
      IndepVar[c] = true;
  }

  /// Reconstruct dependent entries of @c GammaVec from @c Parameters and unpack into @c gamma(l,m,n).
  void reset_gamma()
  {
    const double L = L_;
    std::fill(GammaVec.begin(), GammaVec.end(), 0.0);

    // Set independent variables
    int var = 0;
    for (int i = 0; i < NumGamma; i++)
      if (IndepVar[i])
        GammaVec[i] = scale * Parameters[var++];
    assert(var == Parameters.size());

    // Solve for dependent variables using the row-reduced constraint matrix
    var = 0;
    for (int i = 0; i < NumGamma; i++)
      if (!IndepVar[i])
      {
        assert(std::abs(ConstraintMatrix(var, i) - 1.0) < 1.0e-6);
        for (int j = 0; j < NumGamma; j++)
          if (i != j)
            GammaVec[i] -= ConstraintMatrix(var, j) * GammaVec[j];
        var++;
      }

    // Unpack symmetric 3D tensor
    int num = 0;
    for (int m = 0; m <= N_eI; m++)
      for (int l = m; l <= N_eI; l++)
        for (int n = 0; n <= N_ee; n++)
          gamma(m, l, n) = gamma(l, m, n) = GammaVec[num++];

    // Verify e-e no-cusp constraints
    for (int k = 0; k <= 2 * N_eI; k++)
    {
      real_type sum = 0.0;
      for (int l = 0; l <= k; l++)
      {
        int m = k - l;
        if (m <= N_eI && l <= N_eI)
          sum += gamma(l, m, 1);
      }
      if (std::abs(sum) > 1.0e-6)
      {
        app_error() << "e-e constraint not satisfied in PolynomialFunctor3D:  k=" << k << "  sum=" << sum << std::endl;
        abort();
      }
    }
    // Verify e-I no-cusp constraints
    for (int k = 0; k <= N_eI + N_ee; k++)
    {
      real_type sum = 0.0;
      for (int m = 0; m <= k; m++)
      {
        int n = k - m;
        if (m <= N_eI && n <= N_ee)
          sum += (real_type)C * gamma(0, m, n) - L * gamma(1, m, n);
      }
      if (std::abs(sum) > 1.0e-6)
      {
        app_error() << "e-I constraint not satisfied in PolynomialFunctor3D:  k=" << k << "  sum=" << sum << std::endl;
        abort();
      }
    }
  }

public:
  /** Construct an uninitialized three-body polynomial functor.
   * @param my_name functor name
   * @param ee_cusp must be 0 (nonzero e-e cusp is not supported)
   * @param eI_cusp must be 0 (nonzero e-I cusp is not supported)
   * @param i_species ion species label for logging
   * @param e_species1 first electron species label for logging
   * @param e_species2 second electron species label for logging
   */
  PolynomialFunctor3D(const std::string& my_name,
                      real_type ee_cusp      = 0.0,
                      real_type eI_cusp      = 0.0,
                      std::string i_species  = "",
                      std::string e_species1 = "",
                      std::string e_species2 = "")
      : OptimizableObject(my_name),
        N_eI(0),
        N_ee(0),
        cutoff_radius(0.0),
        L_(0.0),
        NumConstraints(0),
        NumGamma(0),
        iSpecies(std::move(i_species)),
        eSpecies1(std::move(e_species1)),
        eSpecies2(std::move(e_species2)),
        scale(1.0),
        notOpt(false)
  {
    if (std::abs(ee_cusp) > 0.0 || std::abs(eI_cusp) > 0.0)
    {
      app_error() << "PolynomialFunctor3D does not support nonzero cusp.\n";
      abort();
    }
  }

  /// Total cutoff parameter \f$ r_{\text{cut}} = 2 L \f$ (XML @c rcut attribute).
  real_type getCutoffRadius() const { return cutoff_radius; }

  /// Electron-ion cutoff radius \f$ L = \tfrac{1}{2} r_{\text{cut}} \f$.
  real_type getElectronIonCutoff() const { return L_; }

  /// Update total cutoff parameter \f$ r_{\text{cut}} \f$ and rebuild constraints and @c gamma.
  void setCutoffRadius(real_type rcut)
  {
    cutoff_radius = rcut;
    L_            = real_type(0.5) * rcut;
    reset();
  }

  /// Rebuild constraint matrix and recompute @c gamma.
  void reset()
  {
    resize(N_eI, N_ee);
    reset_gamma();
  }

  /// Read-only access to this functor's optimizable variable set.
  const OptVariables& getOptVariables() const { return myVars; }

  /// True if this functor has at least one active optimizable variable.
  bool hasOptVariables() const { return !myVars.Index.empty(); }

  /** Evaluate scalar value \f$ u(r_{12}, r_{1I}, r_{2I}) \f$ using Horner's scheme.
   * Returns 0 if \f$ r_{1I} \ge L \f$ or \f$ r_{2I} \ge L \f$.
   */
  inline real_type evaluate(real_type r_12, real_type r_1I, real_type r_2I) const
  {
    constexpr real_type czero(0);

    const real_type L = L_;
    if (r_1I >= L || r_2I >= L)
      return czero;
    real_type val = czero;
    for (int l = N_eI; l >= 0; --l)
    {
      real_type val_m = czero;
      for (int m = N_eI; m >= 0; --m)
      {
        real_type val_n = gamma(l, m, N_ee);
        for (int n = N_ee - 1; n >= 0; --n)
          val_n = val_n * r_12 + gamma(l, m, n);
        val_m = val_m * r_2I + val_n;
      }
      val = val * r_1I + val_m;
    }
    const real_type both_minus_L = (r_1I - L) * (r_2I - L);
    return val * both_minus_L * both_minus_L * both_minus_L;
  }

  /** SIMD-vectorized sum of \f$ u(r_{12}, r_{1I}, r_{2I}) \f$ over @p Nptcl pre-screened triplets.
   * Caller guarantees \f$ r_{1I} < L \f$ and \f$ r_{2I} < L \f$ for all entries.
   */
  inline real_type evaluateV(int Nptcl,
                             const real_type* restrict r_12_array,
                             const real_type* restrict r_1I_array,
                             const real_type* restrict r_2I_array) const
  {
    constexpr real_type czero(0);

    const real_type L = L_;
    real_type val_tot = czero;

#pragma omp simd aligned(r_12_array, r_1I_array, r_2I_array : QMC_SIMD_ALIGNMENT) reduction(+ : val_tot)
    for (int ptcl = 0; ptcl < Nptcl; ptcl++)
    {
      const real_type r_12 = r_12_array[ptcl];
      const real_type r_1I = r_1I_array[ptcl];
      const real_type r_2I = r_2I_array[ptcl];
      real_type val        = czero;
      for (int l = N_eI; l >= 0; --l)
      {
        real_type val_m = czero;
        for (int m = N_eI; m >= 0; --m)
        {
          real_type val_n = gamma(l, m, N_ee);
          for (int n = N_ee - 1; n >= 0; --n)
            val_n = val_n * r_12 + gamma(l, m, n);
          val_m = val_m * r_2I + val_n;
        }
        val = val * r_1I + val_m;
      }
      const real_type both_minus_L = (r_2I - L) * (r_1I - L);
      val_tot += val * both_minus_L * both_minus_L * both_minus_L;
    }

    return val_tot;
  }

  /** Evaluate value and gradient \f$ (\partial_{r_{12}}, \partial_{r_{1I}}, \partial_{r_{2I}}) u \f$
   * without computing second derivatives. Used by the 3-argument JeeIOrbitalSoA::evalGradSource().
   */
  inline real_type evaluateGrad(real_type r_12,
                                real_type r_1I,
                                real_type r_2I,
                                TinyVector<real_type, 3>& grad) const
  {
    constexpr real_type czero(0);
    constexpr real_type cone(1);

    const real_type L = L_;
    if (r_1I >= L || r_2I >= L)
    {
      grad = czero;
      return czero;
    }
    real_type val = czero;
    grad          = czero;
    real_type r2l(cone), r2l_1(czero), lf(czero);
    for (int l = 0; l <= N_eI; l++)
    {
      real_type r2m(cone), r2m_1(czero), mf(czero);
      for (int m = 0; m <= N_eI; m++)
      {
        real_type r2n(cone), r2n_1(czero), nf(czero);
        for (int n = 0; n <= N_ee; n++)
        {
          const real_type g    = gamma(l, m, n);
          const real_type g00x = g * r2l * r2m;
          val += g00x * r2n;
          grad[0] += g00x * r2n_1;
          grad[1] += g * r2l_1 * r2m * r2n;
          grad[2] += g * r2l * r2m_1 * r2n;
          nf += cone;
          r2n_1 = r2n * nf;
          r2n *= r_12;
        }
        mf += cone;
        r2m_1 = r2m * mf;
        r2m *= r_2I;
      }
      lf += cone;
      r2l_1 = r2l * lf;
      r2l *= r_1I;
    }

    const real_type r_2I_minus_L = r_2I - L;
    const real_type r_1I_minus_L = r_1I - L;
    const real_type both_minus_L = r_2I_minus_L * r_1I_minus_L;
    for (int i = 0; i < C; i++)
    {
      grad[0] = both_minus_L * grad[0];
      grad[1] = both_minus_L * grad[1] + r_2I_minus_L * val;
      grad[2] = both_minus_L * grad[2] + r_1I_minus_L * val;
      val *= both_minus_L;
    }
    return val;
  }

  /** Evaluate value, gradient \f$ (\partial_{r_{12}}, \partial_{r_{1I}}, \partial_{r_{2I}}) u \f$,
   * and symmetric 3x3 Hessian with respect to \f$ (r_{12}, r_{1I}, r_{2I}) \f$.
   * Used by JeeIOrbitalSoA::evaluateHessian().
   */
  inline real_type evaluate(real_type r_12,
                            real_type r_1I,
                            real_type r_2I,
                            TinyVector<real_type, 3>& grad,
                            Tensor<real_type, 3>& hess) const
  {
    constexpr real_type czero(0);
    constexpr real_type cone(1);
    constexpr real_type ctwo(2);

    const real_type L = L_;
    if (r_1I >= L || r_2I >= L)
    {
      grad = czero;
      hess = czero;
      return czero;
    }
    real_type val = czero;
    grad          = czero;
    hess          = czero;
    real_type r2l(cone), r2l_1(czero), r2l_2(czero), lf(czero);
    for (int l = 0; l <= N_eI; l++)
    {
      real_type r2m(cone), r2m_1(czero), r2m_2(czero), mf(czero);
      for (int m = 0; m <= N_eI; m++)
      {
        real_type r2n(cone), r2n_1(czero), r2n_2(czero), nf(czero);
        for (int n = 0; n <= N_ee; n++)
        {
          const real_type g    = gamma(l, m, n);
          const real_type g00x = g * r2l * r2m;
          const real_type g10x = g * r2l_1 * r2m;
          const real_type g01x = g * r2l * r2m_1;
          const real_type gxx0 = g * r2n;

          val += g00x * r2n;
          grad[0] += g00x * r2n_1;
          grad[1] += g10x * r2n;
          grad[2] += g01x * r2n;
          hess(0, 0) += g00x * r2n_2;
          hess(0, 1) += g10x * r2n_1;
          hess(0, 2) += g01x * r2n_1;
          hess(1, 1) += gxx0 * r2l_2 * r2m;
          hess(1, 2) += gxx0 * r2l_1 * r2m_1;
          hess(2, 2) += gxx0 * r2l * r2m_2;
          nf += cone;
          r2n_2 = r2n_1 * nf;
          r2n_1 = r2n * nf;
          r2n *= r_12;
        }
        mf += cone;
        r2m_2 = r2m_1 * mf;
        r2m_1 = r2m * mf;
        r2m *= r_2I;
      }
      lf += cone;
      r2l_2 = r2l_1 * lf;
      r2l_1 = r2l * lf;
      r2l *= r_1I;
    }

    const real_type r_2I_minus_L = r_2I - L;
    const real_type r_1I_minus_L = r_1I - L;
    const real_type both_minus_L = r_2I_minus_L * r_1I_minus_L;
    for (int i = 0; i < C; i++)
    {
      hess(0, 0) = both_minus_L * hess(0, 0);
      hess(0, 1) = both_minus_L * hess(0, 1) + r_2I_minus_L * grad[0];
      hess(0, 2) = both_minus_L * hess(0, 2) + r_1I_minus_L * grad[0];
      hess(1, 1) = both_minus_L * hess(1, 1) + ctwo * r_2I_minus_L * grad[1];
      hess(1, 2) = both_minus_L * hess(1, 2) + r_1I_minus_L * grad[1] + r_2I_minus_L * grad[2] + val;
      hess(2, 2) = both_minus_L * hess(2, 2) + ctwo * r_1I_minus_L * grad[2];
      grad[0]    = both_minus_L * grad[0];
      grad[1]    = both_minus_L * grad[1] + r_2I_minus_L * val;
      grad[2]    = both_minus_L * grad[2] + r_1I_minus_L * val;
      val *= both_minus_L;
    }
    hess(1, 0) = hess(0, 1);
    hess(2, 0) = hess(0, 2);
    hess(2, 1) = hess(1, 2);
    return val;
  }

  /** SIMD-vectorized evaluation of value, scaled gradients, and Hessian entries for @p Nptcl
   * pre-screened triplets (\f$ r_{1I} < L, r_{2I} < L \f$) into the 9-channel SoA buffer @p mVGL.
   *
   * Output channel layout (indexed by @c VGLChannel):
   * - @c VAL: \f$ u \f$
   * - @c GRAD0 = \f$ (\partial_{r_{12}} u) / r_{12} \f$,
   *   @c GRAD1 = \f$ (\partial_{r_{1I}} u) / r_{1I} \f$,
   *   @c GRAD2 = \f$ (\partial_{r_{2I}} u) / r_{2I} \f$
   * - @c HESS00, @c HESS11, @c HESS22: unscaled second derivatives
   * - @c HESS01 = \f$ (\partial_{r_{12}}\partial_{r_{1I}} u) / (r_{12} r_{1I}) \f$,
   *   @c HESS02 = \f$ (\partial_{r_{12}}\partial_{r_{2I}} u) / (r_{12} r_{2I}) \f$
   */
  inline void evaluateVGL(int Nptcl,
                          const real_type* restrict r_12_array,
                          const real_type* restrict r_1I_array,
                          const real_type* restrict r_2I_array,
                          VectorSoaContainer<real_type, NUM_VGL_CHANNELS>& mVGL) const
  {
    constexpr real_type czero(0);
    constexpr real_type cone(1);
    constexpr real_type ctwo(2);

    real_type* restrict val_array    = mVGL.data(VAL);
    real_type* restrict grad0_array  = mVGL.data(GRAD0);
    real_type* restrict grad1_array  = mVGL.data(GRAD1);
    real_type* restrict grad2_array  = mVGL.data(GRAD2);
    real_type* restrict hess00_array = mVGL.data(HESS00);
    real_type* restrict hess11_array = mVGL.data(HESS11);
    real_type* restrict hess22_array = mVGL.data(HESS22);
    real_type* restrict hess01_array = mVGL.data(HESS01);
    real_type* restrict hess02_array = mVGL.data(HESS02);

    const real_type L = L_;
#pragma omp simd aligned(r_12_array, r_1I_array, r_2I_array, val_array, grad0_array, grad1_array, grad2_array, \
                             hess00_array, hess11_array, hess22_array, hess01_array,                           \
                             hess02_array : QMC_SIMD_ALIGNMENT)
    for (int ptcl = 0; ptcl < Nptcl; ptcl++)
    {
      const real_type r_12 = r_12_array[ptcl];
      const real_type r_1I = r_1I_array[ptcl];
      const real_type r_2I = r_2I_array[ptcl];

      real_type val(czero);
      real_type grad0(czero);
      real_type grad1(czero);
      real_type grad2(czero);
      real_type hess00(czero);
      real_type hess11(czero);
      real_type hess22(czero);
      real_type hess01(czero);
      real_type hess02(czero);

      real_type r2l(cone), r2l_1(czero), r2l_2(czero), lf(czero);
      for (int l = 0; l <= N_eI; l++)
      {
        real_type r2m(cone), r2m_1(czero), r2m_2(czero), mf(czero);
        for (int m = 0; m <= N_eI; m++)
        {
          real_type r2n(cone), r2n_1(czero), r2n_2(czero), nf(czero);
          for (int n = 0; n <= N_ee; n++)
          {
            const real_type g    = gamma(l, m, n);
            const real_type g00x = g * r2l * r2m;
            const real_type g10x = g * r2l_1 * r2m;
            const real_type g01x = g * r2l * r2m_1;
            const real_type gxx0 = g * r2n;

            val += g00x * r2n;
            grad0 += g00x * r2n_1;
            grad1 += g10x * r2n;
            grad2 += g01x * r2n;
            hess00 += g00x * r2n_2;
            hess01 += g10x * r2n_1;
            hess02 += g01x * r2n_1;
            hess11 += gxx0 * r2l_2 * r2m;
            hess22 += gxx0 * r2l * r2m_2;
            nf += cone;
            r2n_2 = r2n_1 * nf;
            r2n_1 = r2n * nf;
            r2n *= r_12;
          }
          mf += cone;
          r2m_2 = r2m_1 * mf;
          r2m_1 = r2m * mf;
          r2m *= r_2I;
        }
        lf += cone;
        r2l_2 = r2l_1 * lf;
        r2l_1 = r2l * lf;
        r2l *= r_1I;
      }

      const real_type r_2I_minus_L = r_2I - L;
      const real_type r_1I_minus_L = r_1I - L;
      const real_type both_minus_L = r_2I_minus_L * r_1I_minus_L;
      for (int i = 0; i < C; i++)
      {
        hess00 = both_minus_L * hess00;
        hess01 = both_minus_L * hess01 + r_2I_minus_L * grad0;
        hess02 = both_minus_L * hess02 + r_1I_minus_L * grad0;
        hess11 = both_minus_L * hess11 + ctwo * r_2I_minus_L * grad1;
        hess22 = both_minus_L * hess22 + ctwo * r_1I_minus_L * grad2;
        grad0  = both_minus_L * grad0;
        grad1  = both_minus_L * grad1 + r_2I_minus_L * val;
        grad2  = both_minus_L * grad2 + r_1I_minus_L * val;
        val *= both_minus_L;
      }

      const real_type r_12_inv = cone / r_12;
      const real_type r_1I_inv = cone / r_1I;
      const real_type r_2I_inv = cone / r_2I;

      val_array[ptcl]    = val;
      grad0_array[ptcl]  = grad0 * r_12_inv;
      grad1_array[ptcl]  = grad1 * r_1I_inv;
      grad2_array[ptcl]  = grad2 * r_2I_inv;
      hess00_array[ptcl] = hess00;
      hess11_array[ptcl] = hess11;
      hess22_array[ptcl] = hess22;
      hess01_array[ptcl] = hess01 * r_12_inv * r_1I_inv;
      hess02_array[ptcl] = hess02 * r_12_inv * r_2I_inv;
    }
  }

  /** Evaluate value, gradient, Hessian, and third derivatives \f$ d3[a](b, c) = \partial_a \partial_b \partial_c u \f$.
   * Used by the 5-argument JeeIOrbitalSoA::evalGradSource() for ionic force derivatives.
   */
  inline real_type evaluate(const real_type r_12,
                            const real_type r_1I,
                            const real_type r_2I,
                            TinyVector<real_type, 3>& grad,
                            Tensor<real_type, 3>& hess,
                            TinyVector<Tensor<real_type, 3>, 3>& d3) const
  {
    grad              = 0.0;
    hess              = 0.0;
    d3                = grad;
    const real_type L = L_;
    if (r_1I >= L || r_2I >= L)
      return 0.0;
    real_type val = 0.0;
    real_type r2l(1.0), r2l_1(0.0), r2l_2(0.0), r2l_3(0.0), lf(0.0);
    for (int l = 0; l <= N_eI; l++)
    {
      real_type r2m(1.0), r2m_1(0.0), r2m_2(0.0), r2m_3(0.0), mf(0.0);
      for (int m = 0; m <= N_eI; m++)
      {
        real_type r2n(1.0), r2n_1(0.0), r2n_2(0.0), r2n_3(0.0), nf(0.0);
        for (int n = 0; n <= N_ee; n++)
        {
          real_type g = gamma(l, m, n);
          val += g * r2l * r2m * r2n;
          grad[0] += nf * g * r2l * r2m * r2n_1;
          grad[1] += lf * g * r2l_1 * r2m * r2n;
          grad[2] += mf * g * r2l * r2m_1 * r2n;
          hess(0, 0) += nf * (nf - 1.0) * g * r2l * r2m * r2n_2;
          hess(0, 1) += nf * lf * g * r2l_1 * r2m * r2n_1;
          hess(0, 2) += nf * mf * g * r2l * r2m_1 * r2n_1;
          hess(1, 1) += lf * (lf - 1.0) * g * r2l_2 * r2m * r2n;
          hess(1, 2) += lf * mf * g * r2l_1 * r2m_1 * r2n;
          hess(2, 2) += mf * (mf - 1.0) * g * r2l * r2m_2 * r2n;
          d3[0](0, 0) += nf * (nf - 1.0) * (nf - 2.0) * g * r2l * r2m * r2n_3;
          d3[0](0, 1) += nf * (nf - 1.0) * lf * g * r2l_1 * r2m * r2n_2;
          d3[0](0, 2) += nf * (nf - 1.0) * mf * g * r2l * r2m_1 * r2n_2;
          d3[0](1, 1) += nf * lf * (lf - 1.0) * g * r2l_2 * r2m * r2n_1;
          d3[0](1, 2) += nf * lf * mf * g * r2l_1 * r2m_1 * r2n_1;
          d3[0](2, 2) += nf * mf * (mf - 1.0) * g * r2l * r2m_2 * r2n_1;
          d3[1](1, 1) += lf * (lf - 1.0) * (lf - 2.0) * g * r2l_3 * r2m * r2n;
          d3[1](1, 2) += lf * (lf - 1.0) * mf * g * r2l_2 * r2m_1 * r2n;
          d3[1](2, 2) += lf * mf * (mf - 1.0) * g * r2l_1 * r2m_2 * r2n;
          d3[2](2, 2) += mf * (mf - 1.0) * (mf - 2.0) * g * r2l * r2m_3 * r2n;
          r2n_3 = r2n_2;
          r2n_2 = r2n_1;
          r2n_1 = r2n;
          r2n *= r_12;
          nf += 1.0;
        }
        r2m_3 = r2m_2;
        r2m_2 = r2m_1;
        r2m_1 = r2m;
        r2m *= r_2I;
        mf += 1.0;
      }
      r2l_3 = r2l_2;
      r2l_2 = r2l_1;
      r2l_1 = r2l;
      r2l *= r_1I;
      lf += 1.0;
    }
    for (int i = 0; i < C; i++)
    {
      d3[0](0, 0) = (r_1I - L) * (r_2I - L) * d3[0](0, 0);
      d3[0](0, 1) = (r_1I - L) * (r_2I - L) * d3[0](0, 1) + (r_2I - L) * hess(0, 0);
      d3[0](0, 2) = (r_1I - L) * (r_2I - L) * d3[0](0, 2) + (r_1I - L) * hess(0, 0);
      d3[0](1, 1) = (r_1I - L) * (r_2I - L) * d3[0](1, 1) + 2.0 * (r_2I - L) * hess(0, 1);
      d3[0](1, 2) = (r_1I - L) * (r_2I - L) * d3[0](1, 2) + (r_1I - L) * hess(0, 1) + (r_2I - L) * hess(0, 2) + grad[0];
      d3[0](2, 2) = (r_1I - L) * (r_2I - L) * d3[0](2, 2) + 2.0 * (r_1I - L) * hess(0, 2);
      d3[1](1, 1) = (r_1I - L) * (r_2I - L) * d3[1](1, 1) + 3.0 * (r_2I - L) * hess(1, 1);
      d3[1](1, 2) = (r_1I - L) * (r_2I - L) * d3[1](1, 2) + 2.0 * (r_2I - L) * hess(1, 2) + 2.0 * grad[1] +
          (r_1I - L) * hess(1, 1);
      d3[1](2, 2) = (r_1I - L) * (r_2I - L) * d3[1](2, 2) + 2.0 * (r_1I - L) * hess(1, 2) + 2.0 * grad[2] +
          (r_2I - L) * hess(2, 2);
      d3[2](2, 2) = (r_1I - L) * (r_2I - L) * d3[2](2, 2) + 3.0 * (r_1I - L) * hess(2, 2);
      hess(0, 0)  = (r_1I - L) * (r_2I - L) * hess(0, 0);
      hess(0, 1)  = (r_1I - L) * (r_2I - L) * hess(0, 1) + (r_2I - L) * grad[0];
      hess(0, 2)  = (r_1I - L) * (r_2I - L) * hess(0, 2) + (r_1I - L) * grad[0];
      hess(1, 1)  = (r_1I - L) * (r_2I - L) * hess(1, 1) + 2.0 * (r_2I - L) * grad[1];
      hess(1, 2)  = (r_1I - L) * (r_2I - L) * hess(1, 2) + (r_1I - L) * grad[1] + (r_2I - L) * grad[2] + val;
      hess(2, 2)  = (r_1I - L) * (r_2I - L) * hess(2, 2) + 2.0 * (r_1I - L) * grad[2];
      grad[0]     = (r_1I - L) * (r_2I - L) * grad[0];
      grad[1]     = (r_1I - L) * (r_2I - L) * grad[1] + (r_2I - L) * val;
      grad[2]     = (r_1I - L) * (r_2I - L) * grad[2] + (r_1I - L) * val;
      val *= (r_1I - L) * (r_2I - L);
    }
    hess(1, 0)  = hess(0, 1);
    hess(2, 0)  = hess(0, 2);
    hess(2, 1)  = hess(1, 2);
    d3[0](1, 0) = d3[0](0, 1);
    d3[0](2, 0) = d3[0](0, 2);
    d3[0](2, 1) = d3[0](1, 2);
    d3[1](0, 0) = d3[0](1, 1);
    d3[1](0, 1) = d3[0](0, 1);
    d3[1](0, 2) = d3[0](1, 2);
    d3[1](1, 0) = d3[0](0, 1);
    d3[1](2, 0) = d3[0](1, 2);
    d3[1](2, 1) = d3[1](1, 2);
    d3[2](0, 0) = d3[0](0, 2);
    d3[2](0, 1) = d3[0](1, 2);
    d3[2](0, 2) = d3[0](2, 2);
    d3[2](1, 0) = d3[0](1, 2);
    d3[2](1, 1) = d3[1](1, 2);
    d3[2](1, 2) = d3[1](2, 2);
    d3[2](2, 0) = d3[0](2, 2);
    d3[2](2, 1) = d3[1](2, 2);
    return val;
  }

  /// Size of the raw derivative accumulator buffer (number of packed symmetric monomials \f$ N_\gamma \f$).
  int getDerivBufferSize() const { return NumGamma; }

  /// Required workspace length (in @c real_type elements) for accumulateDerivValFixedR1().
  int getFixedR1WorkspaceSize() const { return N_eI + 1; }

  /// Number of independent optimizable parameters \f$ N_p = N_\gamma - N_c \f$.
  int getNumParameters() const { return static_cast<int>(Parameters.size()); }

  /** Project accumulated raw basis derivatives onto independent parameters via @c ConstraintMatrix.
   * @tparam T scalar type (real or complex)
   * @param deriv_in input array of length getDerivBufferSize()
   * @param params_out output array of length getNumParameters() (overwritten)
   */
  template<typename T>
  void projectDerivatives(const T* deriv_in, T* params_out) const
  {
    int var = 0;
    for (int i = 0; i < NumGamma; i++)
      if (IndepVar[i])
        params_out[var++] = deriv_in[i];
    int constraint = 0;
    for (int i = 0; i < NumGamma; i++)
    {
      if (!IndepVar[i])
      {
        int indep_var = 0;
        for (int j = 0; j < NumGamma; j++)
          if (IndepVar[j])
            params_out[indep_var++] -= ConstraintMatrix(constraint, j) * deriv_in[i];
          else if (i != j)
            assert(std::abs(ConstraintMatrix(constraint, j)) < 1.0e-10);
        constraint++;
      }
    }
  }

  /** Accumulate \f$ \text{weight} \cdot \partial u / \partial \gamma \f$ for a single pre-screened triplet.
   * Caller guarantees \f$ r_{1I} < L \f$ and \f$ r_{2I} < L \f$.
   */
  template<typename T>
  inline void accumulateDerivVal(const real_type r_12,
                                 const real_type r_1I,
                                 const real_type r_2I,
                                 const T weight,
                                 T* restrict deriv_acc) const
  {
    constexpr real_type cone(1);
    const real_type both_minus_L = (r_2I - L_) * (r_1I - L_);
    const T pref                 = weight * (scale * both_minus_L * both_minus_L * both_minus_L);

    int num = 0;
    real_type r1_m(cone), r2_m(cone);
    for (int m = 0; m <= N_eI; m++)
    {
      real_type r1_l(r1_m), r2_l(r2_m);
      for (int l = m; l <= N_eI; l++)
      {
        const T lm_factor = pref * (l == m ? r1_m * r2_m : (r1_l * r2_m + r1_m * r2_l));
        real_type r2n(cone);
        for (int n = 0; n <= N_ee; n++, num++)
        {
          deriv_acc[num] += lm_factor * r2n;
          r2n *= r_12;
        }
        r1_l *= r_1I;
        r2_l *= r_2I;
      }
      r1_m *= r_1I;
      r2_m *= r_2I;
    }
  }

  /** Batched accumulation of \f$ \text{weight} \cdot \partial u / \partial \gamma \f$ over @p Nptcl
   * pre-screened triplets with a common @p weight.
   * Caller guarantees \f$ r_{1I} < L \f$ and \f$ r_{2I} < L \f$ for all entries.
   */
  inline void accumulateDerivValV(int Nptcl,
                                  const real_type* restrict r_12_array,
                                  const real_type* restrict r_1I_array,
                                  const real_type* restrict r_2I_array,
                                  const real_type weight,
                                  real_type* restrict deriv_acc) const
  {
    constexpr real_type cone(1);
    const real_type L      = L_;
    const real_type wscale = weight * scale;

    for (int ptcl = 0; ptcl < Nptcl; ++ptcl)
    {
      const real_type r_12         = r_12_array[ptcl];
      const real_type r_1I         = r_1I_array[ptcl];
      const real_type r_2I         = r_2I_array[ptcl];
      const real_type both_minus_L = (r_2I - L) * (r_1I - L);
      const real_type pref         = wscale * both_minus_L * both_minus_L * both_minus_L;

      int num = 0;
      real_type r1_m(cone), r2_m(cone);
      for (int m = 0; m <= N_eI; m++)
      {
        real_type r1_l(r1_m), r2_l(r2_m);
        for (int l = m; l <= N_eI; l++)
        {
          const real_type lm_factor = pref * (l == m ? r1_m * r2_m : (r1_l * r2_m + r1_m * r2_l));
          real_type r2n(cone);
          for (int n = 0; n <= N_ee; n++, num++)
          {
            deriv_acc[num] += lm_factor * r2n;
            r2n *= r_12;
          }
          r1_l *= r_1I;
          r2_l *= r_2I;
        }
        r1_m *= r_1I;
        r2_m *= r_2I;
      }
    }
  }

  /** Batched accumulation of \f$ \text{weights}[q] \cdot \partial u(r_{12,q}, r_{1I}, r_{2I,q}) / \partial \gamma \f$
   * over @p Nptcl pre-screened entries sharing a fixed @p r_1I (e.g. non-local PP quadrature knots).
   * Hoists \f$ (r_{1I} - L)^3 \f$ and powers \f$ r_{1I}^l \f$ outside the batch loop using caller-provided
   * @p r1_pow workspace of length at least getFixedR1WorkspaceSize().
   */
  template<typename T>
  inline void accumulateDerivValFixedR1(int Nptcl,
                                        const real_type* restrict r_12_array,
                                        const real_type r_1I,
                                        const real_type* restrict r_2I_array,
                                        const T* restrict weights,
                                        T* restrict deriv_acc,
                                        real_type* restrict r1_pow) const
  {
    constexpr real_type cone(1);
    const real_type L          = L_;
    const real_type r1_minus_L = r_1I - L;
    const real_type pref1      = scale * r1_minus_L * r1_minus_L * r1_minus_L;

    r1_pow[0] = cone;
    for (int l = 1; l <= N_eI; ++l)
      r1_pow[l] = r1_pow[l - 1] * r_1I;

    for (int q = 0; q < Nptcl; ++q)
    {
      const real_type r_12       = r_12_array[q];
      const real_type r_2I       = r_2I_array[q];
      const real_type r2_minus_L = r_2I - L;
      const T pref               = weights[q] * (pref1 * r2_minus_L * r2_minus_L * r2_minus_L);

      int num = 0;
      real_type r2_m(cone);
      for (int m = 0; m <= N_eI; m++)
      {
        const real_type r1_m = r1_pow[m];
        real_type r2_l(r2_m);
        for (int l = m; l <= N_eI; l++)
        {
          const T lm_factor = pref * (l == m ? r1_m * r2_m : (r1_pow[l] * r2_m + r1_m * r2_l));
          real_type r2n(cone);
          for (int n = 0; n <= N_ee; n++, num++)
          {
            deriv_acc[num] += lm_factor * r2n;
            r2n *= r_12;
          }
          r2_l *= r_2I;
        }
        r2_m *= r_2I;
      }
    }
  }

  /** Accumulate \f$ \partial \ln J_3 / \partial \gamma \f$ and contracted kinetic derivative
   * \f$ \partial (T \Psi / \Psi) / \partial \gamma \f$ for a single pre-screened triplet
   * (\f$ r_{1I} < L, r_{2I} < L \f$).
   *
   * Precomputed triplet-level contraction coefficients @p c_g0, @p c_g1, @p c_g2, @p c_h01, @p c_h02
   * fold \f$ -\tfrac{1}{2} \nabla^2 - \mathbf{G} \cdot \nabla \f$ into a single scalar per monomial,
   * avoiding \f$ O(N_V N_e) \f$ intermediate gradient/Laplacian storage.
   */
  inline void accumulateDerivValAndKinetic(const real_type r_12,
                                           const real_type r_1I,
                                           const real_type r_2I,
                                           const real_type c_g0,
                                           const real_type c_g1,
                                           const real_type c_g2,
                                           const real_type c_h01,
                                           const real_type c_h02,
                                           real_type* restrict dlogpsi_acc,
                                           real_type* restrict dhpsioverpsi_acc) const
  {
    constexpr real_type czero(0);
    constexpr real_type cone(1);
    constexpr real_type chalf(0.5);
    constexpr real_type ctwo(2);

    const real_type r_2I_minus_L = r_2I - L_;
    const real_type r_1I_minus_L = r_1I - L_;
    const real_type both_minus_L = r_2I_minus_L * r_1I_minus_L;

    real_type r2l(cone), r2l_1(czero), r2l_2(czero), lf(czero);
    for (int l = 0; l <= N_eI; l++)
    {
      real_type r2m(cone), r2m_1(czero), r2m_2(czero), mf(czero);
      for (int m = 0; m <= N_eI; m++)
      {
        int num = index(l, m, 0);
        real_type r2n(cone), r2n_1(czero), r2n_2(czero), nf(czero);
        for (int n = 0; n <= N_ee; n++, num++)
        {
          real_type dval = r2l * r2m * r2n;
          real_type dg0  = r2l * r2m * r2n_1;
          real_type dg1  = r2l_1 * r2m * r2n;
          real_type dg2  = r2l * r2m_1 * r2n;
          real_type dh00 = r2l * r2m * r2n_2;
          real_type dh01 = r2l_1 * r2m * r2n_1;
          real_type dh02 = r2l * r2m_1 * r2n_1;
          real_type dh11 = r2l_2 * r2m * r2n;
          real_type dh22 = r2l * r2m_2 * r2n;

          for (int i = 0; i < C; i++)
          {
            dh00 = both_minus_L * dh00;
            dh01 = both_minus_L * dh01 + r_2I_minus_L * dg0;
            dh02 = both_minus_L * dh02 + r_1I_minus_L * dg0;
            dh11 = both_minus_L * dh11 + ctwo * r_2I_minus_L * dg1;
            dh22 = both_minus_L * dh22 + ctwo * r_1I_minus_L * dg2;
            dg0  = both_minus_L * dg0;
            dg1  = both_minus_L * dg1 + r_2I_minus_L * dval;
            dg2  = both_minus_L * dg2 + r_1I_minus_L * dval;
            dval *= both_minus_L;
          }

          dlogpsi_acc[num] -= scale * dval;
          dhpsioverpsi_acc[num] += scale *
              (dg0 * c_g0 + dg1 * c_g1 + dg2 * c_g2 + dh00 + chalf * (dh11 + dh22) + dh01 * c_h01 + dh02 * c_h02);

          nf += cone;
          r2n_2 = r2n_1 * nf;
          r2n_1 = r2n * nf;
          r2n *= r_12;
        }
        mf += cone;
        r2m_2 = r2m_1 * mf;
        r2m_1 = r2m * mf;
        r2m *= r_2I;
      }
      lf += cone;
      r2l_2 = r2l_1 * lf;
      r2l_1 = r2l * lf;
      r2l *= r_1I;
    }
  }

  /// Parse polynomial orders (@c esize, @c isize), @c rcut, and @c <coefficients> from XML.
  bool put(xmlNodePtr cur)
  {
    ReportEngine PRE("PolynomialFunctor3D", "put(xmlNodePtr)");
    cutoff_radius = 0.0;
    OhmmsAttributeSet rAttrib;
    rAttrib.add(N_ee, "esize");
    rAttrib.add(N_eI, "isize");
    rAttrib.add(cutoff_radius, "rcut");
    rAttrib.put(cur);
    if (N_eI == 0)
      PRE.error("You must specify a positive number for \"isize\"", true);
    if (N_ee == 0)
      PRE.error("You must specify a positive number for \"esize\"", true);
    app_summary() << "     Ion: " << iSpecies << "   electron-electron: " << eSpecies1 << " - " << eSpecies2
                  << std::endl;
    app_summary() << "      Number of parameters for e-e: " << N_ee << ", for e-I: " << N_eI << std::endl;
    app_summary() << "      Cutoff radius: " << cutoff_radius << std::endl;
    app_summary() << std::endl;
    resize(N_eI, N_ee);

    xmlNodePtr xmlCoefs = cur->xmlChildrenNode;
    while (xmlCoefs != NULL)
    {
      std::string cname((const char*)xmlCoefs->name);
      if (cname == "coefficients")
      {
        std::string type("0"), id("0"), opt("yes");
        OhmmsAttributeSet cAttrib;
        cAttrib.add(id, "id");
        cAttrib.add(type, "type");
        cAttrib.add(opt, "optimize");
        cAttrib.put(xmlCoefs);
        notOpt = (opt == "no");
        if (type != "Array")
        {
          PRE.error("Unknown correlation type " + type + " in PolynomialFunctor3D." + "Resetting to \"Array\"");
          xmlNewProp(xmlCoefs, (const xmlChar*)"type", (const xmlChar*)"Array");
        }
        std::vector<real_type> params;
        putContent(params, xmlCoefs);
        if (params.size() == Parameters.size())
          Parameters = params;
        else
        {
          app_log() << "Expected " << Parameters.size() << " parameters,"
                    << " but found " << params.size() << " in PolynomialFunctor3D.\n";
          if (params.size() != 0)
            abort();
        }
        for (int i = 0; i < Parameters.size(); i++)
        {
          std::stringstream sstr;
          sstr << id << "_" << i;
          if (!notOpt)
            myVars.insert(sstr.str(), Parameters[i], optimize::LOGLINEAR_P, true);
        }
        if (!notOpt)
        {
          int left_pad_spaces = 6;
          myVars.print(app_log(), left_pad_spaces, true);
          app_log() << std::endl;
        }
      }
      xmlCoefs = xmlCoefs->next;
    }
    reset_gamma();
    return true;
  }

  /// Update @c Parameters from @p active and rebuild @c gamma via reset_gamma().
  void resetParametersExclusive(const OptVariables& active) override
  {
    if (notOpt)
      return;

    for (int i = 0; i < Parameters.size(); ++i)
    {
      int loc = myVars.where(i);
      if (loc >= 0)
        Parameters[i] = std::real(myVars[i] = active[loc]);
    }

    reset_gamma();
  }

  /// Register this functor's optimizable variables into @p active.
  void checkInVariablesExclusive(OptVariables& active) override
  {
    if (notOpt)
      return;

    myVars.setIndexDefault();
    active.insertFrom(myVars);
  }

  /// Map this functor's variables to their indices in @p active.
  void checkOutVariables(const OptVariables& active)
  {
    if (notOpt)
      return;
    myVars.getIndex(active);
  }
};
} // namespace qmcplusplus
#endif

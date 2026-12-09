//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Ken Esler, kpesler@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//                    Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#ifndef QMCPLUSPLUS_POLYNOMIAL3D_FUNCTOR_H
#define QMCPLUSPLUS_POLYNOMIAL3D_FUNCTOR_H

#include "OptimizableFunctorBase.h"
#include "Utilities/ProgressReportEngine.h"
#include "OhmmsData/AttributeSet.h"
#include "Numerics/LinearFit.h"
#include "Numerics/DeterminantOperators.h"
#include <cstdio>
#include <algorithm>

namespace qmcplusplus
{
struct PolynomialFunctor3D : public OptimizableFunctorBase
{
  using value_type = real_type;
  int N_eI, N_ee;
  Array<real_type, 3> gamma;
  // Permutation vector, used when we need to pivot
  // columns
  std::vector<int> GammaPerm;

  Array<int, 3> index;
  std::vector<bool> IndepVar;
  std::vector<real_type> GammaVec, dval_Vec;
  std::vector<TinyVector<real_type, 3>> dgrad_Vec;
  std::vector<Tensor<real_type, 3>> dhess_Vec;
  int NumConstraints, NumGamma;
  Matrix<real_type> ConstraintMatrix;
  std::vector<real_type> Parameters, d_valsFD;
  std::vector<TinyVector<real_type, 3>> d_gradsFD;
  std::vector<Tensor<real_type, 3>> d_hessFD;
  std::vector<std::string> ParameterNames;
  std::string iSpecies, eSpecies1, eSpecies2;
  int ResetCount;
  // Order of continuity
  static constexpr int C = 3;
  real_type scale;
  bool notOpt;

  ///constructor
  PolynomialFunctor3D(const std::string& my_name, real_type ee_cusp = 0.0, real_type eI_cusp = 0.0)
      : OptimizableFunctorBase(my_name), N_eI(0), N_ee(0), ResetCount(0), scale(1.0), notOpt(false)
  {
    if (std::abs(ee_cusp) > 0.0 || std::abs(eI_cusp) > 0.0)
    {
      app_error() << "PolynomialFunctor3D does not support nonzero cusp.\n";
      abort();
    }
    cutoff_radius = 0.0;
  }

  OptimizableFunctorBase* makeClone() const override { return new PolynomialFunctor3D(*this); }

  void resize(int neI, int nee)
  {
    N_eI           = neI;
    N_ee           = nee;
    const double L = 0.5 * cutoff_radius;
    gamma.resize(N_eI + 1, N_eI + 1, N_ee + 1);
    index.resize(N_eI + 1, N_eI + 1, N_ee + 1);
    NumGamma       = ((N_eI + 1) * (N_eI + 2) / 2 * (N_ee + 1));
    NumConstraints = (2 * N_eI + 1) + (N_eI + N_ee + 1);
    int numParams  = NumGamma - NumConstraints;
    Parameters.resize(numParams);
    d_valsFD.resize(numParams);
    d_gradsFD.resize(numParams);
    d_hessFD.resize(numParams);
    GammaVec.resize(NumGamma);
    dval_Vec.resize(NumGamma);
    dgrad_Vec.resize(NumGamma);
    dhess_Vec.resize(NumGamma);
    ConstraintMatrix.resize(NumConstraints, NumGamma);
    // Assign indices
    int num = 0;
    for (int m = 0; m <= N_eI; m++)
      for (int l = m; l <= N_eI; l++)
        for (int n = 0; n <= N_ee; n++)
          index(l, m, n) = index(m, l, n) = num++;
    assert(num == NumGamma);
    //       std::cerr << "NumGamma = " << NumGamma << std::endl;
    // Fill up contraint matrix
    // For 3 constraints and 2 parameters, we would have
    // |A00 A01 A02 A03 A04|  |g0|   |0 |
    // |A11 A11 A12 A13 A14|  |g1|   |0 |
    // |A22 A21 A22 A23 A24|  |g2| = |0 |
    // | 0   0   0   1   0 |  |g3|   |p0|
    // | 0   0   0   0   1 |  |g4|   |p1|
    ConstraintMatrix = 0.0;
    // std::cerr << "ConstraintMatrix.size = " << ConstraintMatrix.size(0)
    // 	   << " by " << ConstraintMatrix.size(1) << std::endl;
    // std::cerr << "index.size() = (" << index.size(0) << ", "
    // 	   << index.size(1) << ", " << index.size(2) << ").\n";
    int k;
    // e-e no-cusp constraint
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
    // e-I no-cusp constraint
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
    //    {
    //       fprintf (stderr, "Constraint matrix:\n");
    //       for (int i=0; i<NumConstraints; i++) {
    // 	for (int j=0; j<NumGamma; j++)
    // 	  fprintf (stderr, "%5.2f ", ConstraintMatrix(i,j));
    // 	fprintf(stderr, "\n");
    //       }
    //     }
    // Now, row-reduce constraint matrix
    GammaPerm.resize(NumGamma);
    IndepVar.resize(NumGamma, false);
    // Set identity permutation
    for (int i = 0; i < NumGamma; i++)
      GammaPerm[i] = i;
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
      // Now, eliminate column entries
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
    //       fprintf (stderr, "Reduced Constraint matrix:\n");
    //       for (int i=0; i<NumConstraints; i++) {
    // 	for (int j=0; j<NumGamma; j++)
    // 	  fprintf (stderr, "%5.2f ", ConstraintMatrix(i,j));
    // 	fprintf(stderr, "\n");
    //       }
    //       fprintf (stderr, "Independent vars = \n");
    //       for (int i=0; i<NumGamma; i++)
    // 	if (IndepVar[i])
    // 	  fprintf (stderr, "%d ", i);
    //       fprintf (stderr, "\n");
    // fprintf (stderr, "Inverse matrix:\n");
    // // Now, invert constraint matrix
    // Invert(ConstraintMatrix.data(), NumGamma, NumGamma);
    // for (int i=0; i<NumGamma; i++) {
    // 	for (int j=0; j<NumGamma; j++)
    // 	  fprintf (stderr, "%5.2f ", ConstraintMatrix(i,j));
    // 	fprintf(stderr, "\n");
    // }
  }

  void reset() override
  {
    resize(N_eI, N_ee);
    reset_gamma();
  }

  void reset_gamma()
  {
    // fprintf (stderr, "Parameters:\n");
    // for (int i=0; i<Parameters.size(); i++)
    // 	fprintf (stderr, " %16.10e\n", Parameters[i]);
    const double L = 0.5 * cutoff_radius;
    std::fill(GammaVec.begin(), GammaVec.end(), 0.0);
    // First, set all independent variables
    int var = 0;
    for (int i = 0; i < NumGamma; i++)
      if (IndepVar[i])
        GammaVec[i] = scale * Parameters[var++];
    assert(var == Parameters.size());
    // Now, set dependent variables
    var = 0;
    //      std::cerr << "NumConstraints = " << NumConstraints << std::endl;
    for (int i = 0; i < NumGamma; i++)
      if (!IndepVar[i])
      {
        // fprintf (stderr, "constraintMatrix(%d,%d) = %1.10f\n",
        // 	   var, i, ConstraintMatrix(var,i));
        assert(std::abs(ConstraintMatrix(var, i) - 1.0) < 1.0e-6);
        for (int j = 0; j < NumGamma; j++)
          if (i != j)
            GammaVec[i] -= ConstraintMatrix(var, j) * GammaVec[j];
        var++;
      }
    int num = 0;
    for (int m = 0; m <= N_eI; m++)
      for (int l = m; l <= N_eI; l++)
        for (int n = 0; n <= N_ee; n++)
          //	    gamma(m,l,n) = gamma(l,m,n) = unpermuted[num++];
          gamma(m, l, n) = gamma(l, m, n) = GammaVec[num++];
    // Now check that constraints have been satisfied
    // e-e constraints
    for (int k = 0; k <= 2 * N_eI; k++)
    {
      real_type sum = 0.0;
      for (int m = 0; m <= k; m++)
      {
        int l = k - m;
        if (l <= N_eI && m <= N_eI)
        {
          int i = index(l, m, 1);
          if (l > m)
            sum += 2.0 * GammaVec[i];
          else if (l == m)
            sum += GammaVec[i];
        }
      }
      if (std::abs(sum) > 1.0e-9)
        std::cerr << "error in k = " << k << "  sum = " << sum << std::endl;
    }
    for (int k = 0; k <= 2 * N_eI; k++)
    {
      real_type sum = 0.0;
      for (int l = 0; l <= k; l++)
      {
        int m = k - l;
        if (m <= N_eI && l <= N_eI)
        {
          // fprintf (stderr, "k = %d gamma(%d, %d, 1) = %1.8f\n", k, l, m,
          // 	     gamma(l,m,1));
          sum += gamma(l, m, 1);
        }
      }
      if (std::abs(sum) > 1.0e-6)
      {
        app_error() << "e-e constraint not satisfied in PolynomialFunctor3D:  k=" << k << "  sum=" << sum << std::endl;
        abort();
      }
    }
    // e-I constraints
    for (int k = 0; k <= N_eI + N_ee; k++)
    {
      real_type sum = 0.0;
      for (int m = 0; m <= k; m++)
      {
        int n = k - m;
        if (m <= N_eI && n <= N_ee)
        {
          sum += (real_type)C * gamma(0, m, n) - L * gamma(1, m, n);
          // fprintf (stderr,
          // 	     "k = %d gamma(0,%d,%d) = %1.8f  gamma(1,%d,%d)=%1.8f\n",
          // 	     k, m, n, gamma(0,m,n), m, n, gamma(1,m,n));
        }
      }
      if (std::abs(sum) > 1.0e-6)
      {
        app_error() << "e-I constraint not satisfied in PolynomialFunctor3D:  k=" << k << "  sum=" << sum << std::endl;
        abort();
      }
    }
  }

  inline real_type evaluate(real_type r_12, real_type r_1I, real_type r_2I) const
  {
    constexpr real_type czero(0);
    constexpr real_type chalf(0.5);

    const real_type L = chalf * cutoff_radius;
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

  // assume r_1I < L && r_2I < L, compression and screening is handled outside
  inline real_type evaluateV(int Nptcl,
                             const real_type* restrict r_12_array,
                             const real_type* restrict r_1I_array,
                             const real_type* restrict r_2I_array) const
  {
    constexpr real_type czero(0);
    constexpr real_type chalf(0.5);

    const real_type L = chalf * cutoff_radius;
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

  inline real_type evaluate(real_type r_12,
                            real_type r_1I,
                            real_type r_2I,
                            TinyVector<real_type, 3>& grad,
                            Tensor<real_type, 3>& hess) const
  {
    constexpr real_type czero(0);
    constexpr real_type cone(1);
    constexpr real_type chalf(0.5);
    constexpr real_type ctwo(2);

    const real_type L = chalf * cutoff_radius;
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

  // assume r_1I < L && r_2I < L, compression and screening is handled outside
  inline void evaluateVGL(int Nptcl,
                          const real_type* restrict r_12_array,
                          const real_type* restrict r_1I_array,
                          const real_type* restrict r_2I_array,
                          real_type* restrict val_array,
                          real_type* restrict grad0_array,
                          real_type* restrict grad1_array,
                          real_type* restrict grad2_array,
                          real_type* restrict hess00_array,
                          real_type* restrict hess11_array,
                          real_type* restrict hess22_array,
                          real_type* restrict hess01_array,
                          real_type* restrict hess02_array) const
  {
    constexpr real_type czero(0);
    constexpr real_type cone(1);
    constexpr real_type chalf(0.5);
    constexpr real_type ctwo(2);

    const real_type L = chalf * cutoff_radius;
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
    const real_type L = 0.5 * cutoff_radius;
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


  inline real_type evaluate(const real_type r, const real_type rinv) { return 0.0; }

  int getNumGamma() const { return NumGamma; }

  /// Project accumulated raw gamma-space derivatives to independent optimizable parameters via ConstraintMatrix
  template<typename T>
  void projectGammaToParams(const T* gamma_in, T* params_out) const
  {
    int var = 0;
    for (int i = 0; i < NumGamma; i++)
      if (IndepVar[i])
        params_out[var++] = gamma_in[i];
    int constraint = 0;
    for (int i = 0; i < NumGamma; i++)
    {
      if (!IndepVar[i])
      {
        int indep_var = 0;
        for (int j = 0; j < NumGamma; j++)
          if (IndepVar[j])
            params_out[indep_var++] -= ConstraintMatrix(constraint, j) * gamma_in[i];
          else if (i != j)
            assert(std::abs(ConstraintMatrix(constraint, j)) < 1.0e-10);
        constraint++;
      }
    }
  }

  /// Accumulate weight * du/dgamma directly in raw gamma space (without applying ConstraintMatrix)
  template<typename T>
  inline bool accumulateGammaVal(const real_type r_12,
                                 const real_type r_1I,
                                 const real_type r_2I,
                                 const T weight,
                                 T* restrict gamma_acc) const
  {
    const real_type L = 0.5 * cutoff_radius;
    if (r_1I >= L || r_2I >= L)
      return false;

    constexpr real_type cone(1);
    const real_type both_minus_L = (r_2I - L) * (r_1I - L);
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
          gamma_acc[num] += lm_factor * r2n;
          r2n *= r_12;
        }
        r1_l *= r_1I;
        r2_l *= r_2I;
      }
      r1_m *= r_1I;
      r2_m *= r_2I;
    }
    return true;
  }

  /// Accumulate dlogpsi and contracted kinetic derivative dhpsioverpsi directly in raw gamma space
  inline bool accumulateGammaValAndKinetic(const real_type r_12,
                                           const real_type r_1I,
                                           const real_type r_2I,
                                           const real_type c_g0,
                                           const real_type c_g1,
                                           const real_type c_g2,
                                           const real_type c_h01,
                                           const real_type c_h02,
                                           real_type* restrict dlogpsi_gamma,
                                           real_type* restrict dhpsioverpsi_gamma) const
  {
    const real_type L = 0.5 * cutoff_radius;
    if (r_1I >= L || r_2I >= L)
      return false;

    constexpr real_type czero(0);
    constexpr real_type cone(1);
    constexpr real_type chalf(0.5);
    constexpr real_type ctwo(2);

    const real_type r_2I_minus_L = r_2I - L;
    const real_type r_1I_minus_L = r_1I - L;
    const real_type both_minus_L = r_2I_minus_L * r_1I_minus_L;

    real_type r2l(cone), r2l_1(czero), r2l_2(czero), lf(czero);
    for (int l = 0; l <= N_eI; l++)
    {
      real_type r2m(cone), r2m_1(czero), r2m_2(czero), mf(czero);
      for (int m = 0; m <= N_eI; m++)
      {
        int num;
        if (m > l)
          num = ((2 * N_eI - l + 3) * l / 2 + m - l) * (N_ee + 1);
        else
          num = ((2 * N_eI - m + 3) * m / 2 + l - m) * (N_ee + 1);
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

          dlogpsi_gamma[num] -= scale * dval;
          dhpsioverpsi_gamma[num] += scale *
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
    return true;
  }

  ///calculate derivatives with respect to polynomial parameters
  inline bool evaluateDerivatives(const real_type r_12,
                                  const real_type r_1I,
                                  const real_type r_2I,
                                  std::vector<real_type>& d_vals)
  {
    const real_type L = 0.5 * cutoff_radius;
    if (r_1I >= L || r_2I >= L)
      return false;

    constexpr real_type cone(1);

    const real_type r_2I_minus_L = r_2I - L;
    const real_type r_1I_minus_L = r_1I - L;
    const real_type both_minus_L = r_2I_minus_L * r_1I_minus_L;
    const real_type pref         = scale * both_minus_L * both_minus_L * both_minus_L;

    int num = 0;
    real_type r1_m(cone), r2_m(cone);
    for (int m = 0; m <= N_eI; m++)
    {
      real_type r1_l(r1_m), r2_l(r2_m);
      for (int l = m; l <= N_eI; l++)
      {
        const real_type lm_factor = pref * (l == m ? r1_m * r2_m : (r1_l * r2_m + r1_m * r2_l));
        real_type r2n(lm_factor);
        for (int n = 0; n <= N_ee; n++, num++)
        {
          dval_Vec[num] = r2n;
          r2n *= r_12;
        }
        r1_l *= r_1I;
        r2_l *= r_2I;
      }
      r1_m *= r_1I;
      r2_m *= r_2I;
    }

    projectGammaToParams(dval_Vec.data(), d_vals.data());
    return true;
  }

  inline bool evaluateDerivatives(const real_type r_12,
                                  const real_type r_1I,
                                  const real_type r_2I,
                                  std::vector<real_type>& d_vals,
                                  std::vector<TinyVector<real_type, 3>>& d_grads,
                                  std::vector<Tensor<real_type, 3>>& d_hess)
  {
    const real_type L = 0.5 * cutoff_radius;
    if (r_1I >= L || r_2I >= L)
      return false;

    constexpr real_type czero(0);
    constexpr real_type cone(1);
    constexpr real_type ctwo(2);

    real_type dval_dgamma;
    TinyVector<real_type, 3> dgrad_dgamma;
    Tensor<real_type, 3> dhess_dgamma;

    for (int i = 0; i < dval_Vec.size(); i++)
    {
      dval_Vec[i]  = czero;
      dgrad_Vec[i] = czero;
      dhess_Vec[i] = czero;
    }

    const real_type r_2I_minus_L = r_2I - L;
    const real_type r_1I_minus_L = r_1I - L;
    const real_type both_minus_L = r_2I_minus_L * r_1I_minus_L;

    real_type r2l(cone), r2l_1(czero), r2l_2(czero), lf(czero);
    for (int l = 0; l <= N_eI; l++)
    {
      real_type r2m(cone), r2m_1(czero), r2m_2(czero), mf(czero);
      for (int m = 0; m <= N_eI; m++)
      {
        int num;
        if (m > l)
          num = ((2 * N_eI - l + 3) * l / 2 + m - l) * (N_ee + 1);
        else
          num = ((2 * N_eI - m + 3) * m / 2 + l - m) * (N_ee + 1);
        real_type r2n(cone), r2n_1(czero), r2n_2(czero), nf(czero);
        for (int n = 0; n <= N_ee; n++, num++)
        {
          dval_dgamma        = r2l * r2m * r2n;
          dgrad_dgamma[0]    = r2l * r2m * r2n_1;
          dgrad_dgamma[1]    = r2l_1 * r2m * r2n;
          dgrad_dgamma[2]    = r2l * r2m_1 * r2n;
          dhess_dgamma(0, 0) = r2l * r2m * r2n_2;
          dhess_dgamma(0, 1) = r2l_1 * r2m * r2n_1;
          dhess_dgamma(0, 2) = r2l * r2m_1 * r2n_1;
          dhess_dgamma(1, 1) = r2l_2 * r2m * r2n;
          dhess_dgamma(1, 2) = r2l_1 * r2m_1 * r2n;
          dhess_dgamma(2, 2) = r2l * r2m_2 * r2n;

          for (int i = 0; i < C; i++)
          {
            dhess_dgamma(0, 0) = both_minus_L * dhess_dgamma(0, 0);
            dhess_dgamma(0, 1) = both_minus_L * dhess_dgamma(0, 1) + r_2I_minus_L * dgrad_dgamma[0];
            dhess_dgamma(0, 2) = both_minus_L * dhess_dgamma(0, 2) + r_1I_minus_L * dgrad_dgamma[0];
            dhess_dgamma(1, 1) = both_minus_L * dhess_dgamma(1, 1) + ctwo * r_2I_minus_L * dgrad_dgamma[1];
            dhess_dgamma(1, 2) = both_minus_L * dhess_dgamma(1, 2) + r_1I_minus_L * dgrad_dgamma[1] +
                r_2I_minus_L * dgrad_dgamma[2] + dval_dgamma;
            dhess_dgamma(2, 2) = both_minus_L * dhess_dgamma(2, 2) + ctwo * r_1I_minus_L * dgrad_dgamma[2];
            dgrad_dgamma[0]    = both_minus_L * dgrad_dgamma[0];
            dgrad_dgamma[1]    = both_minus_L * dgrad_dgamma[1] + r_2I_minus_L * dval_dgamma;
            dgrad_dgamma[2]    = both_minus_L * dgrad_dgamma[2] + r_1I_minus_L * dval_dgamma;
            dval_dgamma *= both_minus_L;
          }

          // Now, pack into vectors
          dval_Vec[num] += scale * dval_dgamma;
          for (int i = 0; i < 3; i++)
          {
            dgrad_Vec[num][i] += scale * dgrad_dgamma[i];
            dhess_Vec[num](i, i) += scale * dhess_dgamma(i, i);
            for (int j = i + 1; j < 3; j++)
            {
              dhess_Vec[num](i, j) += scale * dhess_dgamma(i, j);
              dhess_Vec[num](j, i) = dhess_Vec[num](i, j);
            }
          }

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
    // for (int i=0; i<dval_Vec.size(); i++)
    // 	fprintf (stderr, "dval_Vec[%d] = %12.6e\n", i, dval_Vec[i]);
    ///////////////////////////////////////////
    // Now, compensate for constraint matrix //
    ///////////////////////////////////////////
    std::fill(d_vals.begin(), d_vals.end(), 0.0);
    int var = 0;
    for (int i = 0; i < NumGamma; i++)
      if (IndepVar[i])
      {
        d_vals[var]  = dval_Vec[i];
        d_grads[var] = dgrad_Vec[i];
        d_hess[var]  = dhess_Vec[i];
        var++;
      }
    int constraint = 0;
    for (int i = 0; i < NumGamma; i++)
    {
      if (!IndepVar[i])
      {
        int indep_var = 0;
        for (int j = 0; j < NumGamma; j++)
          if (IndepVar[j])
          {
            d_vals[indep_var] -= ConstraintMatrix(constraint, j) * dval_Vec[i];
            d_grads[indep_var] -= ConstraintMatrix(constraint, j) * dgrad_Vec[i];
            d_hess[indep_var] -= ConstraintMatrix(constraint, j) * dhess_Vec[i];
            indep_var++;
          }
          else if (i != j)
            assert(std::abs(ConstraintMatrix(constraint, j)) < 1.0e-10);
        constraint++;
      }
    }
    return true;
  }

  inline real_type f(real_type r) override { return 0.0; }
  inline real_type df(real_type r) override { return 0.0; }

  bool put(xmlNodePtr cur) override
  {
    ReportEngine PRE("PolynomialFunctor3D", "put(xmlNodePtr)");
    // //CuspValue = -1.0e10;
    // NumParams_eI = NumParams_ee = 0;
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
    // Now read coefficents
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
            abort(); //you think you know what they should be but don't.
        }
        // Setup parameter names
        for (int i = 0; i < Parameters.size(); i++)
        {
          std::stringstream sstr;
          sstr << id << "_" << i;
          ;
          if (!notOpt)
            myVars.insert(sstr.str(), Parameters[i], optimize::LOGLINEAR_P, true);
        }
        // for (int i=0; i< N_ee; i++)
        //   for (int j=0; j < N_eI; j++)
        //     for (int k=0; k<=j; k++) {
        // 	std::stringstream sstr;
        // 	sstr << id << "_" << i << "_" << j << "_" << k;
        // 	myVars.insert(sstr.str(),Parameters[index],true);
        // 	ParamArray(i,j,k) = ParamArray(i,k,j) = Parameters[index];
        // 	index++;
        //     }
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

  void resetParametersExclusive(const OptVariables& active) override
  {
    if (notOpt)
      return;

    for (int i = 0; i < Parameters.size(); ++i)
    {
      int loc = myVars.where(i);
      if (loc >= 0)
      {
        Parameters[i] = std::real(myVars[i] = active[loc]);
      }
    }

    if (ResetCount++ == 100)
      ResetCount = 0;

    reset_gamma();
  }

  void checkInVariablesExclusive(OptVariables& active) override
  {
    if (notOpt)
      return;

    myVars.setIndexDefault();
    active.insertFrom(myVars);
  }

  void checkOutVariables(const OptVariables& active) override
  {
    if (notOpt)
      return;
    myVars.getIndex(active);
  }

  void print(std::ostream& os)
  {
    /* no longer correct. Ye Luo
    int n=100;
    real_type d=cutoff_radius/100.,r=0;
    real_type u,du,d2du;
    for(int i=0; i<n; ++i)
    {
      u=evaluate(r,du,d2du);
      os << std::setw(22) << r << std::setw(22) << u << std::setw(22) << du
         << std::setw(22) << d2du << std::endl;
      r+=d;
    }
    */
  }

  inline int getNumParameters() { return Parameters.size(); }
};
} // namespace qmcplusplus
#endif

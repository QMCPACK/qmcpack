//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2019 QMCPACK developers.
//
// File developed by: Peter Doak, doakpw@ornl.gov, Oak Ridge National Lab
//                    ChangMo Yang, nichthierwohne@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Miguel Morales, moralessilva2@llnl.gov, Lawrence Livermore National Laboratory
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//
// File created by: ChangMo Yang, nichthierwohne@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


/**@file
 */
#ifndef QMCPLUSPLUS_MULTIDIRACDETERMINANTCALCULATOR_H
#define QMCPLUSPLUS_MULTIDIRACDETERMINANTCALCULATOR_H

#include "OhmmsPETE/OhmmsMatrix.h"
#include "Numerics/DeterminantOperators.h"

namespace qmcplusplus
{
/** Function class calculates multi determinant ratio from matrix elements
 *  needs to be the size of your result matrix or larger
 *  includes manual expansions for smaller evaluations
 */
template<typename T>
struct SmallMatrixDetCalculator
{
  std::vector<T> M;
  std::vector<T> Work;
  std::vector<int> Pivot;

  void resize(int n)
  {
    M.resize(n * n);
    Work.resize(n * n);
    Pivot.resize(n);
  }

  static T evaluate(T a11, T a12, T a21, T a22) { return a11 * a22 - a21 * a12; }

  static T evaluate(T a11, T a12, T a13, T a21, T a22, T a23, T a31, T a32, T a33)
  { return (a11 * (a22 * a33 - a32 * a23) - a21 * (a12 * a33 - a32 * a13) + a31 * (a12 * a23 - a22 * a13)); }

  static T evaluate(T a11,
                    T a12,
                    T a13,
                    T a14,
                    T a21,
                    T a22,
                    T a23,
                    T a24,
                    T a31,
                    T a32,
                    T a33,
                    T a34,
                    T a41,
                    T a42,
                    T a43,
                    T a44)
  {
    return (a11 * (a22 * (a33 * a44 - a43 * a34) - a32 * (a23 * a44 - a43 * a24) + a42 * (a23 * a34 - a33 * a24)) -
            a21 * (a12 * (a33 * a44 - a43 * a34) - a32 * (a13 * a44 - a43 * a14) + a42 * (a13 * a34 - a33 * a14)) +
            a31 * (a12 * (a23 * a44 - a43 * a24) - a22 * (a13 * a44 - a43 * a14) + a42 * (a13 * a24 - a23 * a14)) -
            a41 * (a12 * (a23 * a34 - a33 * a24) - a22 * (a13 * a34 - a33 * a14) + a32 * (a13 * a24 - a23 * a14)));
  }

  static T evaluate(T a11,
                    T a12,
                    T a13,
                    T a14,
                    T a15,
                    T a21,
                    T a22,
                    T a23,
                    T a24,
                    T a25,
                    T a31,
                    T a32,
                    T a33,
                    T a34,
                    T a35,
                    T a41,
                    T a42,
                    T a43,
                    T a44,
                    T a45,
                    T a51,
                    T a52,
                    T a53,
                    T a54,
                    T a55)
  {
    return (
        a11 *
            (a22 * (a33 * (a44 * a55 - a54 * a45) - a43 * (a34 * a55 - a54 * a35) + a53 * (a34 * a45 - a44 * a35)) -
             a32 * (a23 * (a44 * a55 - a54 * a45) - a43 * (a24 * a55 - a54 * a25) + a53 * (a24 * a45 - a44 * a25)) +
             a42 * (a23 * (a34 * a55 - a54 * a35) - a33 * (a24 * a55 - a54 * a25) + a53 * (a24 * a35 - a34 * a25)) -
             a52 * (a23 * (a34 * a45 - a44 * a35) - a33 * (a24 * a45 - a44 * a25) + a43 * (a24 * a35 - a34 * a25))) -
        a21 *
            (a12 * (a33 * (a44 * a55 - a54 * a45) - a43 * (a34 * a55 - a54 * a35) + a53 * (a34 * a45 - a44 * a35)) -
             a32 * (a13 * (a44 * a55 - a54 * a45) - a43 * (a14 * a55 - a54 * a15) + a53 * (a14 * a45 - a44 * a15)) +
             a42 * (a13 * (a34 * a55 - a54 * a35) - a33 * (a14 * a55 - a54 * a15) + a53 * (a14 * a35 - a34 * a15)) -
             a52 * (a13 * (a34 * a45 - a44 * a35) - a33 * (a14 * a45 - a44 * a15) + a43 * (a14 * a35 - a34 * a15))) +
        a31 *
            (a12 * (a23 * (a44 * a55 - a54 * a45) - a43 * (a24 * a55 - a54 * a25) + a53 * (a24 * a45 - a44 * a25)) -
             a22 * (a13 * (a44 * a55 - a54 * a45) - a43 * (a14 * a55 - a54 * a15) + a53 * (a14 * a45 - a44 * a15)) +
             a42 * (a13 * (a24 * a55 - a54 * a25) - a23 * (a14 * a55 - a54 * a15) + a53 * (a14 * a25 - a24 * a15)) -
             a52 * (a13 * (a24 * a45 - a44 * a25) - a23 * (a14 * a45 - a44 * a15) + a43 * (a14 * a25 - a24 * a15))) -
        a41 *
            (a12 * (a23 * (a34 * a55 - a54 * a35) - a33 * (a24 * a55 - a54 * a25) + a53 * (a24 * a35 - a34 * a25)) -
             a22 * (a13 * (a34 * a55 - a54 * a35) - a33 * (a14 * a55 - a54 * a15) + a53 * (a14 * a35 - a34 * a15)) +
             a32 * (a13 * (a24 * a55 - a54 * a25) - a23 * (a14 * a55 - a54 * a15) + a53 * (a14 * a25 - a24 * a15)) -
             a52 * (a13 * (a24 * a35 - a34 * a25) - a23 * (a14 * a35 - a34 * a15) + a33 * (a14 * a25 - a24 * a15))) +
        a51 *
            (a12 * (a23 * (a34 * a45 - a44 * a35) - a33 * (a24 * a45 - a44 * a25) + a43 * (a24 * a35 - a34 * a25)) -
             a22 * (a13 * (a34 * a45 - a44 * a35) - a33 * (a14 * a45 - a44 * a15) + a43 * (a14 * a35 - a34 * a15)) +
             a32 * (a13 * (a24 * a45 - a44 * a25) - a23 * (a14 * a45 - a44 * a15) + a43 * (a14 * a25 - a24 * a15)) -
             a42 * (a13 * (a24 * a35 - a34 * a25) - a23 * (a14 * a35 - a34 * a15) + a33 * (a14 * a25 - a24 * a15))));
  }

  /** default implementation of MultiDiracDeterminant::CustomizedMatrixDet
   *  If you don't have a perfect square below 25 of dots this is what you hit
   *  dots must be a 2n by 2n Matrix
   *  iter must be size n^2
   *  this object must have been resized to n
   */
  template<typename DT>
  using OffloadMatrix = Matrix<DT, OffloadPinnedAllocator<DT>>;
  template<typename MAT, typename ITER>
  inline T evaluate(const MAT& dots, ITER it, int n)
  {
    typename std::vector<T>::iterator d = M.begin();
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++)
      {
        //performance through proper iterator indistiquishable from data pointer
        *(d++) = static_cast<T>(dots(*(it + i), *(it + n + j)));
      }
    return Determinant(M.data(), n, n, Pivot.data());
  }

  /** Compute det(S) and its cofactor matrix cof[r * n + c] = (-1)^(r+c) det(S_{\r, \c})
   *  for the n x n submatrix S(r, c) = dots(it[r], it[n + c]).
   */
  template<typename MAT, typename ITER>
  inline T evaluateWithCofactors(const MAT& dots, ITER it, int n, T* cof)
  {
    if (n == 1)
    {
      cof[0] = T(1);
      return static_cast<T>(dots(*it, *(it + 1)));
    }
    if (n == 2)
    {
      const int i0 = *it, i1 = *(it + 1);
      const int a0 = *(it + 2), a1 = *(it + 3);
      const T s00 = static_cast<T>(dots(i0, a0));
      const T s01 = static_cast<T>(dots(i0, a1));
      const T s10 = static_cast<T>(dots(i1, a0));
      const T s11 = static_cast<T>(dots(i1, a1));
      cof[0]      = s11;
      cof[1]      = -s10;
      cof[2]      = -s01;
      cof[3]      = s00;
      return s00 * s11 - s10 * s01;
    }
    if (n == 3)
    {
      const int i0 = *it, i1 = *(it + 1), i2 = *(it + 2);
      const int a0 = *(it + 3), a1 = *(it + 4), a2 = *(it + 5);
      const T s00 = static_cast<T>(dots(i0, a0)), s01 = static_cast<T>(dots(i0, a1)), s02 = static_cast<T>(dots(i0, a2));
      const T s10 = static_cast<T>(dots(i1, a0)), s11 = static_cast<T>(dots(i1, a1)), s12 = static_cast<T>(dots(i1, a2));
      const T s20 = static_cast<T>(dots(i2, a0)), s21 = static_cast<T>(dots(i2, a1)), s22 = static_cast<T>(dots(i2, a2));
      cof[0]      = s11 * s22 - s21 * s12;
      cof[1]      = -(s10 * s22 - s20 * s12);
      cof[2]      = s10 * s21 - s20 * s11;
      cof[3]      = -(s01 * s22 - s21 * s02);
      cof[4]      = s00 * s22 - s20 * s02;
      cof[5]      = -(s00 * s21 - s20 * s01);
      cof[6]      = s01 * s12 - s11 * s02;
      cof[7]      = -(s00 * s12 - s10 * s02);
      cof[8]      = s00 * s11 - s10 * s01;
      return s00 * cof[0] + s01 * cof[1] + s02 * cof[2];
    }

    if (static_cast<int>(M.size()) < n * n)
      resize(n);

    // Fill S in row-major order into Work (keep a clean copy in case of singular fallback)
    for (int r = 0; r < n; ++r)
    {
      const int row_idx = *(it + r);
      for (int c = 0; c < n; ++c)
      {
        const T val        = static_cast<T>(dots(row_idx, *(it + n + c)));
        Work[r * n + c]    = val;
        M[r * n + c]       = val;
      }
    }

    if (n == 4)
    {
      auto minor3 = [&](int skip_r, int skip_c) {
        T m[9];
        int idx = 0;
        for (int r = 0; r < 4; ++r)
        {
          if (r == skip_r)
            continue;
          for (int c = 0; c < 4; ++c)
          {
            if (c == skip_c)
              continue;
            m[idx++] = Work[r * 4 + c];
          }
        }
        return evaluate(m[0], m[1], m[2], m[3], m[4], m[5], m[6], m[7], m[8]);
      };
      for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c)
        {
          const T m3       = minor3(r, c);
          cof[r * 4 + c]   = ((r + c) & 1) ? -m3 : m3;
        }
      return Work[0] * cof[0] + Work[1] * cof[1] + Work[2] * cof[2] + Work[3] * cof[3];
    }

    // General n >= 5: promote float/complex<float> to double/complex<double> for stable O(n^3) LU + inverse
    using FullT     = std::conditional_t<std::is_same_v<T, float>, double,
                                     std::conditional_t<std::is_same_v<T, std::complex<float>>, std::complex<double>, T>>;
    using FullRealT = decltype(std::abs(FullT()));
    std::vector<FullT> M_full(n * n), S_full(n * n);
    for (int i = 0; i < n * n; ++i)
      M_full[i] = S_full[i] = static_cast<FullT>(Work[i]);

    LUFactorization(n, n, M_full.data(), n, Pivot.data());
    FullT det(1);
    FullRealT max_diag = FullRealT(0);
    FullRealT min_diag = std::numeric_limits<FullRealT>::max();
    for (int i = 0, ip = 1; i < n; ++i, ++ip)
    {
      const FullT diag  = M_full[i * n + i];
      const FullRealT a = std::abs(diag);
      max_diag          = std::max(max_diag, a);
      min_diag          = std::min(min_diag, a);
      det *= (Pivot[i] == ip) ? diag : -diag;
    }

    const FullRealT sing_tol = FullRealT(1e-10);
    if (max_diag > FullRealT(0) && min_diag > sing_tol * max_diag)
    {
      // Invert LU in-place; M_full will hold S^{-1} in row-major order
      std::vector<FullT> inv_work(n * n);
      int status = 0;
      LAPACK::getri(n, M_full.data(), n, Pivot.data(), inv_work.data(), static_cast<int>(inv_work.size()), status);
      if (status == 0)
      {
        for (int r = 0; r < n; ++r)
          for (int c = 0; c < n; ++c)
            cof[r * n + c] = static_cast<T>(det * M_full[c * n + r]);
        return static_cast<T>(det);
      }
    }

    // Singular or near-singular fallback: compute each (n-1)x(n-1) minor directly in full precision
    std::vector<FullT> sub((n - 1) * (n - 1));
    std::vector<int> sub_piv(n - 1);
    for (int r = 0; r < n; ++r)
      for (int c = 0; c < n; ++c)
      {
        int idx = 0;
        for (int rr = 0; rr < n; ++rr)
        {
          if (rr == r)
            continue;
          for (int cc = 0; cc < n; ++cc)
          {
            if (cc == c)
              continue;
            sub[idx++] = S_full[rr * n + cc];
          }
        }
        const FullT m  = Determinant(sub.data(), n - 1, n - 1, sub_piv.data());
        cof[r * n + c] = static_cast<T>(((r + c) & 1) ? -m : m);
      }
    FullT det_exact(0);
    for (int c = 0; c < n; ++c)
      det_exact += S_full[c] * static_cast<FullT>(cof[c]);
    return static_cast<T>(det_exact);
  }
};

template<unsigned NEXCITED>
class CustomizedMatrixDet;

inline size_t flat_idx(const int i, const int a, const int n) { return a + i * n; }

template<>
class CustomizedMatrixDet<1>
{
public:
  template<typename VALUE>
  static VALUE evaluate(const VALUE* table_matrix, const int* it, const size_t nb_cols)
  {
    const int i = *it;
    const int a = *(it + 1);
    const int n = nb_cols;
    return table_matrix[flat_idx(i, a, nb_cols)];
  }
};

template<>
class CustomizedMatrixDet<2>
{
public:
  template<typename VALUE>
  static VALUE evaluate(const VALUE* table_matrix, const int* it, const size_t nb_cols)
  {
    const int i = *it;
    const int j = *(it + 1);
    const int a = *(it + 2);
    const int b = *(it + 3);
    const int n = nb_cols;
    return SmallMatrixDetCalculator<VALUE>::evaluate(table_matrix[flat_idx(i, a, nb_cols)],
                                                     table_matrix[flat_idx(i, b, nb_cols)],
                                                     table_matrix[flat_idx(j, a, nb_cols)],
                                                     table_matrix[flat_idx(j, b, nb_cols)]);
  }
};

template<>
class CustomizedMatrixDet<3>
{
public:
  template<typename VALUE>
  static VALUE evaluate(const VALUE* table_matrix, const int* it, const size_t nb_cols)
  {
    const int i1 = *it;
    const int i2 = *(it + 1);
    const int i3 = *(it + 2);
    const int a1 = *(it + 3);
    const int a2 = *(it + 4);
    const int a3 = *(it + 5);
    return SmallMatrixDetCalculator<VALUE>::evaluate(table_matrix[flat_idx(i1, a1, nb_cols)],
                                                     table_matrix[flat_idx(i1, a2, nb_cols)],
                                                     table_matrix[flat_idx(i1, a3, nb_cols)],
                                                     table_matrix[flat_idx(i2, a1, nb_cols)],
                                                     table_matrix[flat_idx(i2, a2, nb_cols)],
                                                     table_matrix[flat_idx(i2, a3, nb_cols)],
                                                     table_matrix[flat_idx(i3, a1, nb_cols)],
                                                     table_matrix[flat_idx(i3, a2, nb_cols)],
                                                     table_matrix[flat_idx(i3, a3, nb_cols)]);
  }
};

template<>
class CustomizedMatrixDet<4>
{
public:
  template<typename VALUE>
  static VALUE evaluate(const VALUE* table_matrix, const int* it, const size_t nb_cols)
  {
    const int i1 = *it;
    const int i2 = *(it + 1);
    const int i3 = *(it + 2);
    const int i4 = *(it + 3);
    const int a1 = *(it + 4);
    const int a2 = *(it + 5);
    const int a3 = *(it + 6);
    const int a4 = *(it + 7);
    return SmallMatrixDetCalculator<VALUE>::evaluate(table_matrix[flat_idx(i1, a1, nb_cols)],
                                                     table_matrix[flat_idx(i1, a2, nb_cols)],
                                                     table_matrix[flat_idx(i1, a3, nb_cols)],
                                                     table_matrix[flat_idx(i1, a4, nb_cols)],
                                                     table_matrix[flat_idx(i2, a1, nb_cols)],
                                                     table_matrix[flat_idx(i2, a2, nb_cols)],
                                                     table_matrix[flat_idx(i2, a3, nb_cols)],
                                                     table_matrix[flat_idx(i2, a4, nb_cols)],
                                                     table_matrix[flat_idx(i3, a1, nb_cols)],
                                                     table_matrix[flat_idx(i3, a2, nb_cols)],
                                                     table_matrix[flat_idx(i3, a3, nb_cols)],
                                                     table_matrix[flat_idx(i3, a4, nb_cols)],
                                                     table_matrix[flat_idx(i4, a1, nb_cols)],
                                                     table_matrix[flat_idx(i4, a2, nb_cols)],
                                                     table_matrix[flat_idx(i4, a3, nb_cols)],
                                                     table_matrix[flat_idx(i4, a4, nb_cols)]);
  }
};

template<>
class CustomizedMatrixDet<5>
{
public:
  template<typename VALUE>
  static VALUE evaluate(const VALUE* table_matrix, const int* it, const size_t nb_cols)
  {
    const int i1 = *it;
    const int i2 = *(it + 1);
    const int i3 = *(it + 2);
    const int i4 = *(it + 3);
    const int i5 = *(it + 4);
    const int a1 = *(it + 5);
    const int a2 = *(it + 6);
    const int a3 = *(it + 7);
    const int a4 = *(it + 8);
    const int a5 = *(it + 9);
    return SmallMatrixDetCalculator<
        VALUE>::evaluate(table_matrix[flat_idx(i1, a1, nb_cols)], table_matrix[flat_idx(i1, a2, nb_cols)],
                         table_matrix[flat_idx(i1, a3, nb_cols)], table_matrix[flat_idx(i1, a4, nb_cols)],
                         table_matrix[flat_idx(i1, a5, nb_cols)], table_matrix[flat_idx(i2, a1, nb_cols)],
                         table_matrix[flat_idx(i2, a2, nb_cols)], table_matrix[flat_idx(i2, a3, nb_cols)],
                         table_matrix[flat_idx(i2, a4, nb_cols)], table_matrix[flat_idx(i2, a5, nb_cols)],
                         table_matrix[flat_idx(i3, a1, nb_cols)], table_matrix[flat_idx(i3, a2, nb_cols)],
                         table_matrix[flat_idx(i3, a3, nb_cols)], table_matrix[flat_idx(i3, a4, nb_cols)],
                         table_matrix[flat_idx(i3, a5, nb_cols)], table_matrix[flat_idx(i4, a1, nb_cols)],
                         table_matrix[flat_idx(i4, a2, nb_cols)], table_matrix[flat_idx(i4, a3, nb_cols)],
                         table_matrix[flat_idx(i4, a4, nb_cols)], table_matrix[flat_idx(i4, a5, nb_cols)],
                         table_matrix[flat_idx(i5, a1, nb_cols)], table_matrix[flat_idx(i5, a2, nb_cols)],
                         table_matrix[flat_idx(i5, a3, nb_cols)], table_matrix[flat_idx(i5, a4, nb_cols)],
                         table_matrix[flat_idx(i5, a5, nb_cols)]);
  }
};

template<typename VALUE>
inline VALUE calcSmallDeterminant(size_t n, const VALUE* table_matrix, const int* it, const size_t nb_cols)
{
  switch (n)
  {
  case 1:
    return CustomizedMatrixDet<1>::evaluate(table_matrix, it, nb_cols);
  case 2:
    return CustomizedMatrixDet<2>::evaluate(table_matrix, it, nb_cols);
  case 3:
    return CustomizedMatrixDet<3>::evaluate(table_matrix, it, nb_cols);
  case 4:
    return CustomizedMatrixDet<4>::evaluate(table_matrix, it, nb_cols);
  case 5:
    return CustomizedMatrixDet<5>::evaluate(table_matrix, it, nb_cols);
  default:
    throw std::runtime_error("calculateSmallDeterminant only handles the number of excitations <= 5.");
  }
}


} // namespace qmcplusplus
#endif

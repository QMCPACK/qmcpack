//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2019 QMCPACK developers.
//
// File developed by: Peter Doak, doakpw@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Peter Doak, doakpw@ornl.gov, Oak Ridge National Laboratory
//////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_test_macros.hpp>
#include "Utilities/for_testing/Catch2Approx.h"

#include "OhmmsPETE/OhmmsMatrix.h"
#include "QMCWaveFunctions/Fermion/MultiDiracDeterminant.h"

//#include <stdio.h>
#include <string>

using std::string;


namespace qmcplusplus
{
template<class T>
class TestSmallMatrixDetCalculator
{
  template<typename DT>
  using OffloadMatrix = Matrix<DT, OffloadPinnedAllocator<DT>>;

  SmallMatrixDetCalculator<double> MDDC;
  OffloadMatrix<double> dots;
  std::vector<int> it_things;

public:
  void build_interal_data(int dim_size)
  {
    MDDC.resize(dim_size);
    dots.resize(dim_size, dim_size);
    it_things.resize(2 * dim_size);

    double n = 0.0;
    int i    = 0;
    //Just making some non trivial data
    for (auto& m : dots)
    {
      if (++i % 2 != 0)
        m = -n / (T)dim_size;
      else
        m = n / (T)dim_size;
      if (n > (T)dim_size - 0.5)
        n = 0.0;
      else
        n += 1.0;
    }

    for (size_t i = 0; i < dim_size; i++)
      it_things[i] = it_things[i + dim_size] = i;
  }

  T generic_evaluate(int dim_size)
  {
    build_interal_data(dim_size);
    return MDDC.evaluate(dots, it_things.data(), dim_size);
  }

  template<unsigned EXT_LEVEL>
  T customized_evaluate()
  {
    build_interal_data(EXT_LEVEL);
    return calcSmallDeterminant(EXT_LEVEL, dots.data(), it_things.data(), dots.cols());
  }
};

/** Simple synthetic test case will trip on changes in this method.
 */
TEST_CASE("SmallMatrixDetCalculator::evaluate-Small", "[wavefunction][fermion][multidet]")
{
  TestSmallMatrixDetCalculator<double> double_test;
  CHECK(double_test.generic_evaluate(1) == Approx(0.0));
  CHECK(double_test.generic_evaluate(2) == Approx(0.5));
  CHECK(double_test.generic_evaluate(3) == Approx(-0.7407407407));
  CHECK(double_test.generic_evaluate(4) == Approx(-0.87890625));
  CHECK(double_test.generic_evaluate(5) == Approx(-0.96768));

  CHECK(double_test.customized_evaluate<1>() == Approx(0.0));
  CHECK(double_test.customized_evaluate<2>() == Approx(0.5));
  CHECK(double_test.customized_evaluate<3>() == Approx(-0.7407407407));
  CHECK(double_test.customized_evaluate<4>() == Approx(-0.87890625));
  CHECK(double_test.customized_evaluate<5>() == Approx(-0.96768));

  CHECK(double_test.generic_evaluate(1 << 3) == Approx(-1.1086723208));
  CHECK(double_test.generic_evaluate(1 << 7) == Approx(-1.3432116824));
  CHECK(double_test.generic_evaluate(1 << 12) == Approx(-1.3586431786));
}

TEST_CASE("SmallMatrixDetCalculator::evaluateWithCofactors", "[wavefunction][fermion][multidet]")
{
  using OffloadMatrix = Matrix<double, OffloadPinnedAllocator<double>>;

  for (int n : {1, 2, 3, 4, 5, 6, 8})
  {
    SmallMatrixDetCalculator<double> calc;
    calc.resize(n);
    OffloadMatrix dots(n, n);
    std::vector<int> idx(2 * n);
    for (int i = 0; i < n; ++i)
    {
      idx[i]     = i;
      idx[n + i] = i;
      for (int j = 0; j < n; ++j)
        dots(i, j) = (i == j ? 2.5 : 0.0) + 0.3 * std::sin(1.7 * (i + 1) + 2.3 * (j + 1));
    }

    std::vector<double> cof(n * n);
    const double det_cof  = calc.evaluateWithCofactors(dots, idx.data(), n, cof.data());
    const double det_eval = calc.evaluate(dots, idx.data(), n);
    CHECK(det_cof == Approx(det_eval).epsilon(1e-10));

    // Verify S * cof^T == det(S) * I
    for (int r = 0; r < n; ++r)
      for (int c = 0; c < n; ++c)
      {
        double sum = 0.0;
        for (int k = 0; k < n; ++k)
          sum += dots(r, k) * cof[c * n + k];
        const double expected = (r == c) ? det_cof : 0.0;
        CHECK(sum == Approx(expected).epsilon(1e-10).margin(1e-10));
      }
  }

  // Also test singular matrix (rank n-1) for n = 5 and n = 6: det == 0, cofactors non-zero and exact
  for (int n : {5, 6})
  {
    SmallMatrixDetCalculator<double> calc;
    calc.resize(n);
    OffloadMatrix dots(n, n);
    std::vector<int> idx(2 * n);
    for (int i = 0; i < n; ++i)
    {
      idx[i]     = i;
      idx[n + i] = i;
      for (int j = 0; j < n; ++j)
        dots(i, j) = (i == j ? 2.0 : 0.0) + 0.25 * std::cos(1.3 * (i + 1) - 1.9 * (j + 1));
    }
    // Make last row equal to first row => singular (rank n-1)
    for (int j = 0; j < n; ++j)
      dots(n - 1, j) = dots(0, j);

    std::vector<double> cof(n * n);
    const double det_cof = calc.evaluateWithCofactors(dots, idx.data(), n, cof.data());
    CHECK(det_cof == Approx(0.0).margin(1e-10));

    // Verify Matrix Determinant Lemma for a rank-1 perturbation: det(S + u v^T) == v^T cof^T u == sum_{r,c} cof(r,c) u_r v_c
    std::vector<double> u(n), v(n);
    OffloadMatrix dots_pert(n, n);
    for (int i = 0; i < n; ++i)
    {
      u[i] = 0.4 * (i + 1);
      v[i] = -0.3 * (i + 2);
    }
    double predicted_det = det_cof;
    for (int r = 0; r < n; ++r)
      for (int c = 0; c < n; ++c)
      {
        dots_pert(r, c) = dots(r, c) + u[r] * v[c];
        predicted_det += cof[r * n + c] * u[r] * v[c];
      }
    const double actual_det = calc.evaluate(dots_pert, idx.data(), n);
    CHECK(std::abs(actual_det) > 1e-2);
    CHECK(predicted_det == Approx(actual_det).epsilon(1e-10));
  }
}

} // namespace qmcplusplus

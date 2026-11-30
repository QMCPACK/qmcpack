//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2026 QMCPACK developers.
//////////////////////////////////////////////////////////////////////////////////////

#include <catch2/catch_template_test_macros.hpp>
#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <vector>
#include "einspline/bspline_create.h"
#include "spline2/MultiBspline.hpp"
#include "spline2/MultiBsplineStager.hpp"
#if defined(HAVE_MPI)
#include "Message/Communicate.h"
#include "spline2/MultiBsplineMPIShared.hpp"
#endif

namespace qmcplusplus
{
namespace
{
struct UniqueUBspline3d
{
  UBspline_3d_d* ptr = nullptr;

  UniqueUBspline3d(Ugrid grid[3], BCtype_d bc[3], double* data)
      : ptr(create_UBspline_3d_d(grid[0], grid[1], grid[2], bc[0], bc[1], bc[2], data))
  {}

  ~UniqueUBspline3d()
  {
    if (ptr)
      destroy_Bspline(ptr);
  }

  UniqueUBspline3d(const UniqueUBspline3d&)            = delete;
  UniqueUBspline3d& operator=(const UniqueUBspline3d&) = delete;
};

void makePeriodicGrid(Ugrid grid[3], BCtype_d bc[3], int nx, int ny, int nz)
{
  const int dims[3] = {nx, ny, nz};
  for (int d = 0; d < 3; ++d)
  {
    grid[d].start = 0.0;
    grid[d].end   = 1.0;
    grid[d].num   = dims[d];
    bc[d].lCode   = PERIODIC;
    bc[d].rCode   = PERIODIC;
    bc[d].lVal    = 0.0;
    bc[d].rVal    = 0.0;
  }
}

std::vector<double> makeSplineData(int nx, int ny, int nz, int seed)
{
  std::vector<double> data(static_cast<size_t>(nx) * ny * nz);
  for (int ix = 0; ix < nx; ++ix)
    for (int iy = 0; iy < ny; ++iy)
      for (int iz = 0; iz < nz; ++iz)
      {
        const double x = static_cast<double>(ix) / nx;
        const double y = static_cast<double>(iy) / ny;
        const double z = static_cast<double>(iz) / nz;
        data[(static_cast<size_t>(ix) * ny + iy) * nz + iz] =
            std::sin(2.0 * M_PI * (x + 0.03 * seed)) + 0.5 * std::cos(2.0 * M_PI * (y + 0.07 * seed)) +
            0.25 * std::sin(2.0 * M_PI * (z + 0.11 * seed));
      }
  return data;
}

template<typename T>
void checkBlocksIdentical(const typename bspline_traits<T, 3>::SplineType& actual,
                          const typename bspline_traits<T, 3>::SplineType& expected)
{
  REQUIRE(actual.coefs_size == expected.coefs_size);
  auto* const end     = actual.coefs + actual.coefs_size;
  const auto mismatch = std::mismatch(actual.coefs, end, expected.coefs);
  if (mismatch.first != end)
  {
    const auto index = mismatch.first - actual.coefs;
    const auto point = index / actual.z_stride;
    const auto slot  = index % actual.z_stride;
    CAPTURE(point, slot);
    CHECK(*mismatch.first == *mismatch.second);
  }
}
} // namespace

TEMPLATE_TEST_CASE("MultiBsplineStager stages full and partial batches identically to setOneSpline",
                   "[spline2][stager]",
                   float,
                   double)
{
  constexpr int nx = 5, ny = 6, nz = 7;
  constexpr int num_splines = 64;
  Ugrid grid[3]{};
  BCtype_d bc[3]{};
  makePeriodicGrid(grid, bc, nx, ny, nz);

  MultiBspline<TestType> actual(grid, bc, num_splines);
  MultiBspline<TestType> expected(grid, bc, num_splines);
  constexpr TestType untouched = -123;
  std::fill_n(actual.getBlock(0).coefs, actual.getBlock(0).coefs_size, untouched);
  std::fill_n(expected.getBlock(0).coefs, expected.getBlock(0).coefs_size, untouched);

  constexpr int start_slot = 3;
  constexpr int count      = 17; // 2 full batches of 8 + 1 partial tail
  MultiBsplineStager<TestType> stager(actual, count);
  for (int k = 0; k < count; ++k)
  {
    auto data = makeSplineData(nx, ny, nz, k + 1);
    UniqueUBspline3d single(grid, bc, data.data());
    stager.setOneSpline(*single.ptr, start_slot + k);
    expected.setOneSpline(*single.ptr, start_slot + k);
  }
  stager.flush();

  CHECK(stager.getNumStagedSplines() == count);
  checkBlocksIdentical<TestType>(actual.getBlock(0), expected.getBlock(0));
}

TEMPLATE_TEST_CASE("MultiBsplineStager flushes automatically on destruction", "[spline2][stager]", float, double)
{
  constexpr int nx = 4, ny = 5, nz = 6;
  constexpr int num_splines = 64;
  Ugrid grid[3]{};
  BCtype_d bc[3]{};
  makePeriodicGrid(grid, bc, nx, ny, nz);

  MultiBspline<TestType> actual(grid, bc, num_splines);
  MultiBspline<TestType> expected(grid, bc, num_splines);
  constexpr TestType untouched = -77;
  std::fill_n(actual.getBlock(0).coefs, actual.getBlock(0).coefs_size, untouched);
  std::fill_n(expected.getBlock(0).coefs, expected.getBlock(0).coefs_size, untouched);

  {
    MultiBsplineStager<TestType> stager(actual);
    for (int k = 0; k < 11; ++k)
    {
      auto data = makeSplineData(nx, ny, nz, k + 10);
      UniqueUBspline3d single(grid, bc, data.data());
      stager.setOneSpline(*single.ptr, k);
      expected.setOneSpline(*single.ptr, k);
    }
    // Intentionally omit explicit flush(); destructor must flush remaining 3 splines.
  }

  checkBlocksIdentical<TestType>(actual.getBlock(0), expected.getBlock(0));
}

TEMPLATE_TEST_CASE("MultiBsplineStager falls back to direct copy when staging is ineligible",
                   "[spline2][stager]",
                   float,
                   double)
{
  constexpr int nx = 5, ny = 6, nz = 7;
  Ugrid grid[3]{};
  BCtype_d bc[3]{};
  makePeriodicGrid(grid, bc, nx, ny, nz);

  SECTION("short expected range")
  {
    MultiBspline<TestType> actual(grid, bc, 64);
    MultiBspline<TestType> expected(grid, bc, 64);
    constexpr TestType untouched = -55;
    std::fill_n(actual.getBlock(0).coefs, actual.getBlock(0).coefs_size, untouched);
    std::fill_n(expected.getBlock(0).coefs, expected.getBlock(0).coefs_size, untouched);

    MultiBsplineStager<TestType> stager(actual, 7);
    for (int k = 0; k < 7; ++k)
    {
      auto data = makeSplineData(nx, ny, nz, k);
      UniqueUBspline3d single(grid, bc, data.data());
      stager.setOneSpline(*single.ptr, k);
      expected.setOneSpline(*single.ptr, k);
    }
    stager.flush();
    CHECK(stager.getNumStagedSplines() == 0);
    checkBlocksIdentical<TestType>(actual.getBlock(0), expected.getBlock(0));
  }

  SECTION("small z_stride")
  {
    MultiBspline<TestType> actual(grid, bc, 16);
    MultiBspline<TestType> expected(grid, bc, 16);
    constexpr TestType untouched = -55;
    std::fill_n(actual.getBlock(0).coefs, actual.getBlock(0).coefs_size, untouched);
    std::fill_n(expected.getBlock(0).coefs, expected.getBlock(0).coefs_size, untouched);

    MultiBsplineStager<TestType> stager(actual, 16);
    for (int k = 0; k < 16; ++k)
    {
      auto data = makeSplineData(nx, ny, nz, k);
      UniqueUBspline3d single(grid, bc, data.data());
      stager.setOneSpline(*single.ptr, k);
      expected.setOneSpline(*single.ptr, k);
    }
    stager.flush();
    CHECK(stager.getNumStagedSplines() == 0);
    checkBlocksIdentical<TestType>(actual.getBlock(0), expected.getBlock(0));
  }

  SECTION("staging byte budget exceeded")
  {
    MultiBspline<TestType> actual(grid, bc, 64);
    MultiBspline<TestType> expected(grid, bc, 64);
    constexpr TestType untouched = -55;
    std::fill_n(actual.getBlock(0).coefs, actual.getBlock(0).coefs_size, untouched);
    std::fill_n(expected.getBlock(0).coefs, expected.getBlock(0).coefs_size, untouched);

    MultiBsplineStager<TestType> stager(actual, 10, MultiBsplineStager<TestType>::default_batch_size, 1024);
    for (int k = 0; k < 10; ++k)
    {
      auto data = makeSplineData(nx, ny, nz, k);
      UniqueUBspline3d single(grid, bc, data.data());
      stager.setOneSpline(*single.ptr, k);
      expected.setOneSpline(*single.ptr, k);
    }
    stager.flush();
    CHECK(stager.getNumStagedSplines() == 0);
    checkBlocksIdentical<TestType>(actual.getBlock(0), expected.getBlock(0));
  }
}

TEMPLATE_TEST_CASE("MultiBsplineStager handles non-contiguous and out-of-order spline indices",
                   "[spline2][stager]",
                   float,
                   double)
{
  constexpr int nx = 4, ny = 5, nz = 6;
  constexpr int num_splines = 64;
  Ugrid grid[3]{};
  BCtype_d bc[3]{};
  makePeriodicGrid(grid, bc, nx, ny, nz);

  MultiBspline<TestType> actual(grid, bc, num_splines);
  MultiBspline<TestType> expected(grid, bc, num_splines);
  constexpr TestType untouched = -99;
  std::fill_n(actual.getBlock(0).coefs, actual.getBlock(0).coefs_size, untouched);
  std::fill_n(expected.getBlock(0).coefs, expected.getBlock(0).coefs_size, untouched);

  const std::vector<int> slots{0, 1, 2, 10, 11, 5, 6, 7, 8, 9};
  MultiBsplineStager<TestType> stager(actual, slots.size());
  for (size_t idx = 0; idx < slots.size(); ++idx)
  {
    auto data = makeSplineData(nx, ny, nz, static_cast<int>(idx) + 1);
    UniqueUBspline3d single(grid, bc, data.data());
    stager.setOneSpline(*single.ptr, slots[idx]);
    expected.setOneSpline(*single.ptr, slots[idx]);
  }
  stager.flush();

  CHECK(stager.getNumStagedSplines() == slots.size());
  checkBlocksIdentical<TestType>(actual.getBlock(0), expected.getBlock(0));
}

TEMPLATE_TEST_CASE("MultiBsplineStager throws on out-of-bounds spline index", "[spline2][stager]", float, double)
{
  constexpr int nx = 4, ny = 4, nz = 4;
  constexpr int num_splines = 64;
  Ugrid grid[3]{};
  BCtype_d bc[3]{};
  makePeriodicGrid(grid, bc, nx, ny, nz);

  MultiBspline<TestType> actual(grid, bc, num_splines);
  auto data = makeSplineData(nx, ny, nz, 1);
  UniqueUBspline3d single(grid, bc, data.data());

  MultiBsplineStager<TestType> stager(actual, num_splines);
  CHECK_THROWS_AS(stager.setOneSpline(*single.ptr, -1), std::runtime_error);
  CHECK_THROWS_AS(stager.setOneSpline(*single.ptr, num_splines), std::runtime_error);
}

#if defined(HAVE_MPI)
TEMPLATE_TEST_CASE("MultiBsplineStager stages into multi-block MPI-shared splines",
                   "[spline2][stager]",
                   float,
                   double)
{
  auto& world = *OHMMS::Controller;
  if (world.size() < 2)
    return;

  constexpr int nx = 4, ny = 5, nz = 6;
  constexpr int num_blocks        = 2;
  constexpr int splines_per_block = 64;
  Ugrid grid[3]{};
  BCtype_d bc[3]{};
  makePeriodicGrid(grid, bc, nx, ny, nz);

  MultiBsplineMPIShared<TestType> actual(grid, bc, num_blocks * splines_per_block,
                                         std::make_unique<Communicate>(world.split(1)), num_blocks);
  const auto& offsets = actual.getBlockOffsets();
  REQUIRE(offsets.size() == num_blocks + 1);

  if (world.rank() == 0)
  {
    constexpr TestType untouched = -42;
    for (int b = 0; b < num_blocks; ++b)
      std::fill_n(actual.getBlock(b).coefs, actual.getBlock(b).coefs_size, untouched);

    MultiBspline<TestType> expected_b0(grid, bc, offsets[1] - offsets[0]);
    MultiBspline<TestType> expected_b1(grid, bc, offsets[2] - offsets[1]);
    std::fill_n(expected_b0.getBlock(0).coefs, expected_b0.getBlock(0).coefs_size, untouched);
    std::fill_n(expected_b1.getBlock(0).coefs, expected_b1.getBlock(0).coefs_size, untouched);

    constexpr int per_block_count = 10;
    MultiBsplineStager<TestType> stager(actual, per_block_count * num_blocks);
    for (int k = 0; k < per_block_count; ++k)
    {
      auto data0 = makeSplineData(nx, ny, nz, k + 1);
      UniqueUBspline3d single0(grid, bc, data0.data());
      stager.setOneSpline(*single0.ptr, static_cast<int>(offsets[0]) + k);
      expected_b0.setOneSpline(*single0.ptr, k);
    }
    for (int k = 0; k < per_block_count; ++k)
    {
      auto data1 = makeSplineData(nx, ny, nz, k + 100);
      UniqueUBspline3d single1(grid, bc, data1.data());
      stager.setOneSpline(*single1.ptr, static_cast<int>(offsets[1]) + k);
      expected_b1.setOneSpline(*single1.ptr, k);
    }
    stager.flush();

    CHECK(stager.getNumStagedSplines() == per_block_count * num_blocks);
    checkBlocksIdentical<TestType>(actual.getBlock(0), expected_b0.getBlock(0));
    checkBlocksIdentical<TestType>(actual.getBlock(1), expected_b1.getBlock(0));
  }
  world.barrier();
}
#endif

} // namespace qmcplusplus

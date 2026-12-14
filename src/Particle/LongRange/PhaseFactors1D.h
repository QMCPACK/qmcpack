//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2026 QMCPACK developers.
//
// File developed by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//////////////////////////////////////////////////////////////////////////////////////

#ifndef QMCPLUSPLUS_PHASEFACTORS1D_H
#define QMCPLUSPLUS_PHASEFACTORS1D_H

#include <algorithm>
#include <array>
#include <cassert>
#include "Configuration.h"
#include "CPU/math.hpp"
#include "CPU/e2iphi.h"
#include "OhmmsSoA/VectorSoaContainer.h"
#include "Particle/Lattice/CrystalLattice.h"

namespace qmcplusplus
{
/** @ingroup longrange
 *  @brief 1D-factorized plane-wave phase tables for one or a block of particle positions.
 *
 *  For a reciprocal lattice vector \f${\bf k} = \sum_d (n_d + t_d) {\bf b}_d\f$ with integer Miller
 *  indices \f$n_d \in [-m_{\max,d}, m_{\max,d}]\f$, optional twist \f${\bf t}\f$, and a particle \f$p\f$
 *  at Cartesian position \f${\bf r}_p\f$ with fractional coordinates \f${\bf u}_p = \text{LRBox.toUnit}({\bf r}_p)\f$
 *  and fundamental angles \f$\phi_{p,d} = 2\pi u_{p,d}\f$:
 *  \f[
 *    e^{i {\bf k}\cdot{\bf r}_p} = \prod_{d=0}^{\text{DIM}-1} e^{i (n_d + t_d) \phi_{p,d}}
 *  \f]
 *  Each 1D table is stored in a VectorSoaContainer with particle index \f$p\f$ innermost:
 *  @code
 *    c.data(d)[(n + mmax[d]) * MAX_BATCH + p] = cos((n + t_d) * phi_{p,d})
 *    s.data(d)[(n + mmax[d]) * MAX_BATCH + p] = sin((n + t_d) * phi_{p,d})
 *  @endcode
 *  This reduces trig evaluations from \f$O(N_p N_k)\f$ to \f$O(D N_p)\f$, keeps temporary memory
 *  at \f$O(D m_{\max} \cdot \text{MAX\_BATCH})\f$, and enables gather-free contiguous SIMD over
 *  \f$p\f$ in both table construction and \f$k\f$-vector evaluation.
 *
 *  Table construction uses FullPrecReal internally to prevent phase-wrapping loss on unwrapped
 *  coordinates and recurrence drift over \f$n = 1 \dots m_{\max}\f$ in mixed-precision builds.
 *
 *  @tparam DIM        Spatial dimension (typically QMCTraits::DIM).
 *  @tparam MAX_BATCH  Compile-time maximum particle block size; must be 1 or a multiple of
 *                     QMC_SIMD_ALIGNMENT / sizeof(REAL) so every row is SIMD-aligned.
 *  @tparam REAL       Stored floating-point precision (default QMCTraits::RealType).
 */
template<unsigned DIM, size_t MAX_BATCH = 1, typename REAL = QMCTraits::RealType>
class PhaseFactors1D
{
  static_assert(MAX_BATCH == 1 || (MAX_BATCH * sizeof(REAL)) % QMC_SIMD_ALIGNMENT == 0,
                "MAX_BATCH must be 1 or a multiple of QMC_SIMD_ALIGNMENT / sizeof(REAL)");

  using FullPrecReal = QMCTraits::FullPrecRealType;

public:
  /** Construct and allocate 1D tables for the given per-dimension Miller bounds and optional twist.
   *  @param mmax_in   Container providing mmax_in[d] for d = 0..DIM-1 (e.g. KContainer::getMMax()).
   *  @param twist_in  Optional twist vector in reduced reciprocal coordinates (default zero).
   */
  template<typename MVec, typename TwistVec = std::array<FullPrecReal, DIM>>
  explicit PhaseFactors1D(const MVec& mmax_in, const TwistVec& twist_in = {})
      : mmax(makeArray<int>(mmax_in)), twist_(makeArray<FullPrecReal>(twist_in))
  {
    const int max_m  = *std::max_element(mmax.begin(), mmax.end());
    const size_t len = static_cast<size_t>(2 * max_m + 1) * MAX_BATCH;
    c.resize(len);
    s.resize(len);
  }

  /// Return the compile-time maximum particle block size.
  static constexpr size_t getMaxBatchSize() { return MAX_BATCH; }

  /** Populate 1D phase tables for a single particle position (requires MAX_BATCH == 1).
   *  @param lrbox  Long-range simulation box whose reciprocal lattice defines k_cart.
   *  @param pos    Cartesian position of the particle.
   */
  template<typename PosType>
  void compute(const Lattice& lrbox, const PosType& pos)
  {
    static_assert(MAX_BATCH == 1, "Single-particle compute requires MAX_BATCH == 1");
    const auto u = lrbox.toUnit(pos);
    for (unsigned d = 0; d < DIM; ++d)
    {
      const int md           = mmax[d];
      REAL* cd               = c.data(d);
      REAL* sd               = s.data(d);
      const FullPrecReal phi = TWOPI * static_cast<FullPrecReal>(u[d]);
      FullPrecReal ct, st;
      qmcplusplus::sincos(twist_[d] * phi, &st, &ct);
      cd[md] = static_cast<REAL>(ct);
      sd[md] = static_cast<REAL>(st);
      if (md == 0)
        continue;

      FullPrecReal s1, c1;
      qmcplusplus::sincos(phi, &s1, &c1);

      FullPrecReal cn = 1.0;
      FullPrecReal sn = 0.0;
      for (int n = 1; n <= md; ++n)
      {
        const FullPrecReal cn_next = cn * c1 - sn * s1;
        const FullPrecReal sn_next = cn * s1 + sn * c1;
        cn                         = cn_next;
        sn                         = sn_next;
        cd[md + n]                 = static_cast<REAL>(cn * ct - sn * st);
        sd[md + n]                 = static_cast<REAL>(cn * st + sn * ct);
        cd[md - n]                 = static_cast<REAL>(cn * ct + sn * st);
        sd[md - n]                 = static_cast<REAL>(cn * st - sn * ct);
      }
    }
  }

  /** Populate 1D phase tables for a contiguous block of nb <= MAX_BATCH particles from an SoA buffer.
   *  @param lrbox    Long-range simulation box whose reciprocal lattice defines k_cart.
   *  @param pos_soa  Particle positions in SoA layout (e.g. ParticleSet::getCoordinates().getAllParticlePos()).
   *  @param offset   Starting particle index in pos_soa.
   *  @param nb       Number of particles in this block (nb <= MAX_BATCH).
   */
  void compute(const Lattice& lrbox, const VectorSoaContainer<REAL, DIM>& pos_soa, size_t offset, size_t nb)
  {
    assert(nb <= MAX_BATCH);
    alignas(QMC_SIMD_ALIGNMENT) FullPrecReal phi[MAX_BATCH];
    alignas(QMC_SIMD_ALIGNMENT) FullPrecReal c1[MAX_BATCH];
    alignas(QMC_SIMD_ALIGNMENT) FullPrecReal s1[MAX_BATCH];
    alignas(QMC_SIMD_ALIGNMENT) FullPrecReal cn[MAX_BATCH];
    alignas(QMC_SIMD_ALIGNMENT) FullPrecReal sn[MAX_BATCH];
    alignas(QMC_SIMD_ALIGNMENT) FullPrecReal ct[MAX_BATCH];
    alignas(QMC_SIMD_ALIGNMENT) FullPrecReal st[MAX_BATCH];

    for (unsigned d = 0; d < DIM; ++d)
    {
      const int md = mmax[d];
      REAL* cd     = c.data(d);
      REAL* sd     = s.data(d);
      REAL* c_zero = cd + static_cast<size_t>(md) * MAX_BATCH;
      REAL* s_zero = sd + static_cast<size_t>(md) * MAX_BATCH;

      for (size_t p = 0; p < nb; ++p)
        phi[p] = 0.0;
      for (unsigned a = 0; a < DIM; ++a)
      {
        const REAL* restrict pos_a = pos_soa.data(a) + offset;
        const FullPrecReal ga      = TWOPI * lrbox.G(a, d);
#pragma omp simd
        for (size_t p = 0; p < nb; ++p)
          phi[p] += static_cast<FullPrecReal>(pos_a[p]) * ga;
      }

      const FullPrecReal td = twist_[d];
      for (size_t p = 0; p < nb; ++p)
        cn[p] = td * phi[p];
      eval_e2iphi(static_cast<int>(nb), cn, ct, st);
      for (size_t p = 0; p < nb; ++p)
      {
        c_zero[p] = static_cast<REAL>(ct[p]);
        s_zero[p] = static_cast<REAL>(st[p]);
      }
      if (md == 0)
        continue;

      eval_e2iphi(static_cast<int>(nb), phi, c1, s1);

      for (size_t p = 0; p < nb; ++p)
      {
        cn[p] = 1.0;
        sn[p] = 0.0;
      }

      for (int n = 1; n <= md; ++n)
      {
        REAL* restrict c_pos = cd + static_cast<size_t>(md + n) * MAX_BATCH;
        REAL* restrict s_pos = sd + static_cast<size_t>(md + n) * MAX_BATCH;
        REAL* restrict c_neg = cd + static_cast<size_t>(md - n) * MAX_BATCH;
        REAL* restrict s_neg = sd + static_cast<size_t>(md - n) * MAX_BATCH;
#pragma omp simd
        for (size_t p = 0; p < nb; ++p)
        {
          const FullPrecReal cn_next = cn[p] * c1[p] - sn[p] * s1[p];
          const FullPrecReal sn_next = cn[p] * s1[p] + sn[p] * c1[p];
          cn[p]                      = cn_next;
          sn[p]                      = sn_next;
          c_pos[p]                   = static_cast<REAL>(cn_next * ct[p] - sn_next * st[p]);
          s_pos[p]                   = static_cast<REAL>(cn_next * st[p] + sn_next * ct[p]);
          c_neg[p]                   = static_cast<REAL>(cn_next * ct[p] + sn_next * st[p]);
          s_neg[p]                   = static_cast<REAL>(cn_next * st[p] - sn_next * ct[p]);
        }
      }
    }
  }

  /** Reconstruct exp(i k.r) = cr + i*ci for a single particle (requires MAX_BATCH == 1).
   *  @param kvec  Integer Miller indices (n_0, ..., n_{DIM-1}) with |n_d| <= mmax[d].
   *  @param cr    Output real part cos(k.r).
   *  @param ci    Output imaginary part sin(k.r).
   */
  inline void eval(const TinyVector<int, DIM>& kvec, REAL& cr, REAL& ci) const
  {
    static_assert(MAX_BATCH == 1, "Single-particle eval requires MAX_BATCH == 1");
    cr = REAL(1);
    ci = REAL(0);
    for (unsigned d = 0; d < DIM; ++d)
    {
      const int idx = kvec[d] + mmax[d];
      const REAL cd = c.data(d)[idx];
      const REAL sd = s.data(d)[idx];
      const REAL nc = cr * cd - ci * sd;
      ci            = cr * sd + ci * cd;
      cr            = nc;
    }
  }

  /** Reconstruct exp(i k.r_p) = cr_out[p] + i*ci_out[p] for p = 0..nb-1, SIMD-vectorized over p.
   *  @param kvec    Integer Miller indices (n_0, ..., n_{DIM-1}) with |n_d| <= mmax[d].
   *  @param nb      Number of particles in the current block (nb <= MAX_BATCH).
   *  @param cr_out  Output array of cos(k.r_p) (length >= nb).
   *  @param ci_out  Output array of sin(k.r_p) (length >= nb).
   */
  inline void evalBatch(const TinyVector<int, DIM>& kvec,
                        size_t nb,
                        REAL* restrict cr_out,
                        REAL* restrict ci_out) const
  {
    std::array<const REAL*, DIM> cp;
    std::array<const REAL*, DIM> sp;
    for (unsigned d = 0; d < DIM; ++d)
    {
      const size_t offset = static_cast<size_t>(kvec[d] + mmax[d]) * MAX_BATCH;
      cp[d]               = c.data(d) + offset;
      sp[d]               = s.data(d) + offset;
    }
#pragma omp simd
    for (size_t p = 0; p < nb; ++p)
    {
      REAL cr = REAL(1);
      REAL ci = REAL(0);
      for (unsigned d = 0; d < DIM; ++d)
      {
        const REAL cd = cp[d][p];
        const REAL sd = sp[d][p];
        const REAL nc = cr * cd - ci * sd;
        ci            = cr * sd + ci * cd;
        cr            = nc;
      }
      cr_out[p] = cr;
      ci_out[p] = ci;
    }
  }

  /** Sum exp(i k.r_p) over p = 0..nb-1 for a block of particles, SIMD-vectorized over p.
   *  @param kvec   Integer Miller indices (n_0, ..., n_{DIM-1}) with |n_d| <= mmax[d].
   *  @param nb     Number of particles in the current block (nb <= MAX_BATCH).
   *  @param sum_r  Output sum of cos(k.r_p) over p = 0..nb-1.
   *  @param sum_i  Output sum of sin(k.r_p) over p = 0..nb-1.
   */
  inline void evalSum(const TinyVector<int, DIM>& kvec, size_t nb, REAL& sum_r, REAL& sum_i) const
  {
    std::array<const REAL*, DIM> cp;
    std::array<const REAL*, DIM> sp;
    for (unsigned d = 0; d < DIM; ++d)
    {
      const size_t offset = static_cast<size_t>(kvec[d] + mmax[d]) * MAX_BATCH;
      cp[d]               = c.data(d) + offset;
      sp[d]               = s.data(d) + offset;
    }
    REAL sr = 0;
    REAL si = 0;
#pragma omp simd reduction(+ : sr, si)
    for (size_t p = 0; p < nb; ++p)
    {
      REAL cr = REAL(1);
      REAL ci = REAL(0);
      for (unsigned d = 0; d < DIM; ++d)
      {
        const REAL cd = cp[d][p];
        const REAL sd = sp[d][p];
        const REAL nc = cr * cd - ci * sd;
        ci            = cr * sd + ci * cd;
        cr            = nc;
      }
      sr += cr;
      si += ci;
    }
    sum_r = sr;
    sum_i = si;
  }

private:
  template<typename T, typename Vec>
  static std::array<T, DIM> makeArray(const Vec& v)
  {
    std::array<T, DIM> arr{};
    for (unsigned d = 0; d < DIM; ++d)
      arr[d] = static_cast<T>(v[d]);
    return arr;
  }

  /// Maximum integer Miller index |n_d| along each dimension.
  const std::array<int, DIM> mmax;
  /// Twist vector in reduced reciprocal coordinates.
  const std::array<FullPrecReal, DIM> twist_;
  /// Cosine tables: c.data(d)[(n + mmax[d]) * MAX_BATCH + p] = cos(n * phi_{p,d}).
  VectorSoaContainer<REAL, DIM> c;
  /// Sine tables: s.data(d)[(n + mmax[d]) * MAX_BATCH + p] = sin(n * phi_{p,d}).
  VectorSoaContainer<REAL, DIM> s;
};
} // namespace qmcplusplus

#endif

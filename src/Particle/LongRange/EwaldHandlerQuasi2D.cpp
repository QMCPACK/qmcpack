//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2022 QMCPACK developers.
//
// File developed by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//                    Yubo "Paul" Yang, yubo.paul.yang@gmail.com, CCQ @ Flatiron
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////

#include "Particle/LongRange/EwaldHandlerQuasi2D.h"

namespace qmcplusplus
{

EwaldHandlerQuasi2D::EwaldHandlerQuasi2D(ParticleSet& ref, mRealType kc_in)
  : LRHandlerBase(kc_in)
{
  if (ref.getLattice().SuperCellEnum != SUPERCELL_SLAB)
    throw std::runtime_error("Quasi2D Ewald requires ppn boundary.");
  LR_rc = ref.getLattice().LR_rc; // CoulombPBC needs get_rc() to createSpline4RbyVs
  LR_kc = ref.getLattice().LR_kc; // get_kc() is used in QMCFiniteSize
  alpha = std::sqrt(LR_kc/2.0/LR_rc);
  area = ref.getLattice().Volume/ref.getLattice().R(2,2);
  // report
  app_log() << "    alpha = " << alpha << " area = " << area << std::endl;
  fillFk(ref.getSimulationCell().getKLists());
}

void EwaldHandlerQuasi2D::fillFk(const KContainer& KList)
{
  const mRealType knorm = M_PI / area;
  mRealType kmag, uk;
  const auto& kpts_cart = KList.getKptsCart();
  Fk.resize(kpts_cart.size());
  MaxKshell = KList.getKShell().size() - 1;
  Fk_symm.resize(MaxKshell);

  kmags.resize(MaxKshell);
  for (int ks = 0, ki = 0; ks < Fk_symm.size(); ks++)
  {
    kmag = std::sqrt(KList.getKSQ()[ki]);
    kmags[ks] = kmag; // store k magnitutes
    uk = knorm/kmag;
    Fk_symm[ks] = uk;
    while (ki < KList.getKShell()[ks + 1] && ki < Fk.size())
      Fk[ki++] = uk;
  }
}

EwaldHandlerQuasi2D::mRealType EwaldHandlerQuasi2D::evaluate_slab_r0(const std::vector<int>& kshell) const
{
  mRealType vk = -slab_vsr_k0(0.0) / area;
  for (int ks = 0; ks < MaxKshell; ++ks)
  {
    const mRealType u = static_cast<mRealType>(kshell[ks + 1] - kshell[ks]);
    vk += u * Fk_symm[ks] * slabFunc(0.0, kmags[ks]);
  }
  return vk;
}

EwaldHandlerQuasi2D::mRealType EwaldHandlerQuasi2D::evaluate_slab(
    const Lattice& lrbox,
    const KContainer& klists,
    const VectorSoaContainer<pRealType, OHMMS_DIM>& dr,
    size_t n_pairs,
    const pRealType* restrict charges,
    PhaseFactors1D<OHMMS_DIM, 64, pRealType>& phase1d) const
{
  for (int d = 0; d < OHMMS_DIM; ++d)
    assert(klists.getTwist()[d] == 0 && "evaluate_slab requires zero twist for minimum-image displacements");

  const auto& kshell          = klists.getKShell();
  const auto& kpts            = klists.getKpts();
  constexpr size_t block_size = 64;
  alignas(QMC_SIMD_ALIGNMENT) pRealType cr[block_size];
  alignas(QMC_SIMD_ALIGNMENT) pRealType ci[block_size];
  alignas(QMC_SIMD_ALIGNMENT) mRealType vk[block_size];
  alignas(QMC_SIMD_ALIGNMENT) mRealType u_shell[block_size];
  const pRealType* restrict z_ptr = dr.data(OHMMS_DIM - 1);
  mRealType total                 = 0.0;

  for (size_t jb = 0; jb < n_pairs; jb += block_size)
  {
    const size_t nb = std::min(block_size, n_pairs - jb);
    phase1d.compute(lrbox, dr, jb, nb);
    for (size_t p = 0; p < nb; ++p)
      vk[p] = -slab_vsr_k0(std::abs(z_ptr[jb + p])) / area;
    for (int ks = 0, ki = 0; ks < MaxKshell; ++ks)
    {
      for (size_t p = 0; p < nb; ++p)
        u_shell[p] = 0.0;
      for (; ki < kshell[ks + 1]; ++ki)
      {
        phase1d.evalBatch(kpts[ki], nb, cr, ci);
#pragma omp simd
        for (size_t p = 0; p < nb; ++p)
          u_shell[p] += cr[p];
      }
      const mRealType fk = Fk_symm[ks];
      const mRealType km = kmags[ks];
      for (size_t p = 0; p < nb; ++p)
        vk[p] += u_shell[p] * fk * slabFunc(std::abs(z_ptr[jb + p]), km);
    }
    for (size_t p = 0; p < nb; ++p)
      total += charges[jb + p] * vk[p];
  }
  return total;
}

EwaldHandlerQuasi2D::mRealType EwaldHandlerQuasi2D::slabFunc(mRealType z, mRealType k) const
{
  mRealType term1, term2;
  term1 = std::exp(slabLogf( z, k));
  term2 = std::exp(slabLogf(-z, k));
  return term1+term2;
}

EwaldHandlerQuasi2D::mRealType EwaldHandlerQuasi2D::slabLogf(mRealType z, mRealType k) const
{
  mRealType z1 = alpha*z;
  mRealType k1 = k/(2*alpha);
  mRealType log_term = k*z + std::log(erfc(z1+k1));
  return log_term;
}

EwaldHandlerQuasi2D::mRealType EwaldHandlerQuasi2D::slab_vsr_k0(mRealType z) const
{
  mRealType z1 = alpha*z;
  mRealType term1 = std::exp(-z1*z1) * 2*std::sqrt(M_PI)/alpha;
  mRealType term2 = 2*M_PI*z*erfc(z1);
  return term1-term2;
}

} // qmcplusplus

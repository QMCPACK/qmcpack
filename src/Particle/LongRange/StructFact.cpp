//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Bryan Clark, bclark@Princeton.edu, Princeton University
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#include "StructFact.h"
#include "ParticleSet.h"
#include "LRCoulombSingleton.h"

namespace qmcplusplus
{
//Constructor - pass arguments to k_lists_' constructor
StructFact::StructFact(const KContainer& k_lists)
    : SuperCellEnum(SUPERCELL_BULK),
      k_lists_(k_lists),
      phase1d_(k_lists_.getMMax(), k_lists_.getTwist()),
      update_all_timer_(createGlobalTimer("StructFact::update_all_part", timer_level_fine))
{
  if (LRCoulombSingleton::isQuasi2D())
  {
    app_log() << "  Setting StructFact::SuperCellEnum=SUPERCELL_SLAB " << std::endl;
    SuperCellEnum = SUPERCELL_SLAB;
  }
}

//Destructor
StructFact::~StructFact() = default;

void StructFact::updateAllPart(const ParticleSet& P)
{
  ScopedTimer local(update_all_timer_);
  computeRhok(P);
}

void StructFact::mw_updateAllPart(const RefVectorWithLeader<StructFact>& sk_list,
                                  const RefVectorWithLeader<ParticleSet>& p_list)
{
  ScopedTimer local(sk_list.getLeader().update_all_timer_);
  for (int iw = 0; iw < sk_list.size(); ++iw)
    sk_list[iw].computeRhok(p_list[iw]);
}


/** evaluate rhok per species using particle-blocked 1D-factorized phase tables
 */
void StructFact::computeRhok(const ParticleSet& P)
{
  const size_t num_species = P.groups();
  const size_t nk          = k_lists_.getNumK();
  rhok_r.resize(num_species, nk);
  rhok_i.resize(num_species, nk);
  rhok_r = 0.0;
  rhok_i = 0.0;
  const auto& kpts          = k_lists_.getKpts();
  const auto& lrbox         = P.getLRBox();
  const auto& pos_soa       = P.getCoordinates().getAllParticlePos();
  const auto& group_offsets = P.get_group_offsets();
  constexpr size_t block_size = decltype(phase1d_)::getMaxBatchSize();
  for (size_t is = 0; is < num_species; ++is)
  {
    auto* restrict rhok_r_ptr = rhok_r[is];
    auto* restrict rhok_i_ptr = rhok_i[is];
    const size_t ip_begin     = group_offsets[is];
    const size_t ip_end       = group_offsets[is + 1];
    for (size_t ip = ip_begin; ip < ip_end; ip += block_size)
    {
      const size_t nb = std::min(block_size, ip_end - ip);
      phase1d_.compute(lrbox, pos_soa, ip, nb);
      for (size_t ki = 0; ki < nk; ++ki)
      {
        RealType sr, si;
        phase1d_.evalSum(kpts[ki], nb, sr, si);
        rhok_r_ptr[ki] += sr;
        rhok_i_ptr[ki] += si;
      }
    }
  }
}

} // namespace qmcplusplus

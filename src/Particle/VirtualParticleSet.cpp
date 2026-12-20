//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2021 QMCPACK developers.
//
// File developed by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


/** @file VirtualParticleSet.cpp
 * A proxy class to the quantum ParticleSet
 */

#include "VirtualParticleSet.h"
#include <numeric>
#include "Configuration.h"
#include "Particle/DistanceTable.h"
#include "Particle/createDistanceTable.h"
#include "QMCHamiltonians/NLPPJob.h"
#include "ResourceCollection.h"

namespace qmcplusplus
{

struct VPMultiWalkerMem : public Resource
{
  /// multi walker reference particle
  Vector<int, OffloadPinnedAllocator<int>> mw_refPctls;

  VPMultiWalkerMem() : Resource("VPMultiWalkerMem") {}

  VPMultiWalkerMem(const VPMultiWalkerMem&) : VPMultiWalkerMem() {}

  std::unique_ptr<Resource> makeClone() const override { return std::make_unique<VPMultiWalkerMem>(*this); }
};

VirtualParticleSet::VirtualParticleSet(const ParticleSet& p, size_t dt_count_limit, bool host_distance_tables)
    : ParticleSet(p.getSimulationCell())
{
  setName("virtual");

  setSpinor(p.isSpinor());

  //create distancetables
  assert(dt_count_limit <= p.getNumDistTables());
  if (dt_count_limit == 0)
    dt_count_limit = p.getNumDistTables();

  std::ostream null_out(nullptr);
  for (int i = 0; i < dt_count_limit; ++i)
  {
    size_t tid = DistTables.size();
    auto& dt   = p.getDistTable(i);
    DistTables.push_back(createDistanceTableAB(dt.get_origin(), myName, null_out));
    if (dt.getModes() & DTModes::NEED_VP_FULL_TABLE_ON_HOST)
      DistTables[tid]->setModes(DTModes::NEED_VP_FULL_TABLE_ON_HOST);
    app_debug() << "  ... VirtualParticleSet::VirtualParticleSet Create Table #" << tid << " "
                << DistTables[tid]->getName() << std::endl;
  }
}

void VirtualParticleSet::resize(const size_t nptcl)
{
  TotalNum = nptcl;
  R.resize(nptcl);
  if (isSpinor())
    spins.resize(nptcl);
  coordinates_->resize(nptcl);
}

VirtualParticleSet::~VirtualParticleSet() = default;

Vector<int, OffloadPinnedAllocator<int>>& VirtualParticleSet::getMultiWalkerRefPctls()
{
  return mw_mem_handle_.getResource().mw_refPctls;
}

const Vector<int, OffloadPinnedAllocator<int>>& VirtualParticleSet::getMultiWalkerRefPctls() const
{
  return mw_mem_handle_.getResource().mw_refPctls;
}

void VirtualParticleSet::createResource(ResourceCollection& collection) const
{
  collection.addResource(std::make_unique<VPMultiWalkerMem>());
  ParticleSet::createResource(collection);
}

void VirtualParticleSet::acquireResource(ResourceCollection& collection,
                                         const RefVectorWithLeader<VirtualParticleSet>& vp_list)
{
  auto& vp_leader          = vp_list.getLeader();
  vp_leader.mw_mem_handle_ = collection.lendResource<VPMultiWalkerMem>();

  auto p_list = RefVectorWithLeaderParticleSet(vp_list);
  ParticleSet::acquireResource(collection, p_list);
}

void VirtualParticleSet::releaseResource(ResourceCollection& collection,
                                         const RefVectorWithLeader<VirtualParticleSet>& vp_list)
{
  collection.takebackResource(vp_list.getLeader().mw_mem_handle_);
  auto p_list = RefVectorWithLeaderParticleSet(vp_list);
  ParticleSet::releaseResource(collection, p_list);
}


const RefVectorWithLeader<const DistanceTableAB> VirtualParticleSet::extractDTRefList(
    const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
    int id)
{
  RefVectorWithLeader<const DistanceTableAB> dt_list(vp_list.getLeader().getDistTableAB(id));
  dt_list.reserve(vp_list.size());
  for (const VirtualParticleSet& vp : vp_list)
  {
    const auto& d_table = vp.getDistTableAB(id);
    dt_list.push_back(d_table);
  }
  return dt_list;
}

RefVectorWithLeader<const DynamicCoordinates> VirtualParticleSet::extractCoordsRefList(
    const RefVectorWithLeader<const VirtualParticleSet>& vp_list)
{
  RefVectorWithLeader<const DynamicCoordinates> coords_list(vp_list.getLeader().getCoordinates());
  coords_list.reserve(vp_list.size());
  for (const VirtualParticleSet& vp : vp_list)
    coords_list.push_back(vp.getCoordinates());
  return coords_list;
}

void VirtualParticleSet::mw_updateDistTables(const RefVectorWithLeader<VirtualParticleSet>& vp_list)
{
  auto& vp_leader = vp_list.getLeader();
  for (VirtualParticleSet& vp : vp_list)
    vp.coordinates_->setAllParticlePos(vp.R);

  auto& dts = vp_leader.DistTables;
  for (size_t i = 0; i < dts.size(); ++i)
    if (dts[i]->getModes() & DTModes::NEED_VP_FULL_TABLE_ON_HOST)
      for (VirtualParticleSet& vp : vp_list)
        vp.DistTables[i]->evaluate(vp);
}


const std::vector<QMCTraits::PosType> VirtualParticleSet::extractVPCoords(
    const RefVectorWithLeader<const VirtualParticleSet>& vp_list)
{
  std::vector<QMCTraits::PosType> coords_list;
  for (const VirtualParticleSet& vp : vp_list)
    for (int iat = 0; iat < vp.getTotalNum(); iat++)
      coords_list.push_back(vp.R[iat]);

  return coords_list;
}


/// move virtual particles to new postions and update distance tables
void VirtualParticleSet::makeMoves(const ParticleSet& refp,
                                   int jel,
                                   const std::vector<PosType>& deltaV,
                                   bool sphere,
                                   int iat)
{
  if (sphere && iat < 0)
    throw std::runtime_error(
        "VirtualParticleSet::makeMoves is invoked incorrectly, the flag sphere=true requires iat specified!");
  onSphere      = sphere;
  refPS         = refp;
  refPtcl       = jel;
  refSourcePtcl = iat;

  resize(deltaV.size());
  for (size_t ivp = 0; ivp < R.size(); ivp++)
    R[ivp] = refp.R[jel] + deltaV[ivp];
  if (refp.isSpinor())
    for (size_t ivp = 0; ivp < R.size(); ivp++)
      spins[ivp] = refp.spins[jel]; //no spin deltas in this API
  update();
}

/// move virtual particles to new postions and update distance tables
void VirtualParticleSet::makeMovesWithSpin(const ParticleSet& refp,
                                           int jel,
                                           const std::vector<PosType>& deltaV,
                                           const std::vector<RealType>& deltaS,
                                           bool sphere,
                                           int iat)
{
  assert(refp.isSpinor());
  if (sphere && iat < 0)
    throw std::runtime_error(
        "VirtualParticleSet::makeMovesWithSpin is invoked incorrectly, the flag sphere=true requires iat specified!");
  onSphere      = sphere;
  refPS         = refp;
  refPtcl       = jel;
  refSourcePtcl = iat;

  resize(deltaV.size());
  assert(deltaV.size() == deltaS.size());
  for (size_t ivp = 0; ivp < R.size(); ivp++)
  {
    R[ivp]     = refp.R[jel] + deltaV[ivp];
    spins[ivp] = refp.spins[jel] + deltaS[ivp];
  }
  update();
}

void VirtualParticleSet::mw_makeMoves(const RefVectorWithLeader<VirtualParticleSet>& vp_list,
                                      const RefVectorWithLeader<ParticleSet>& refp_list,
                                      const RefVector<const std::vector<PosType>>& deltaV_list,
                                      const RefVector<const NLPPJob<RealType>>& joblist,
                                      bool sphere)
{
  auto& vp_leader    = vp_list.getLeader();
  vp_leader.onSphere = sphere;
  vp_leader.refPS    = refp_list.getLeader();

  const size_t nVPs =
      std::accumulate(deltaV_list.begin(), deltaV_list.end(), 0,
                      [](size_t sum, const std::vector<PosType>& deltaV) { return sum + deltaV.size(); });
  auto& mw_refPctls = vp_leader.getMultiWalkerRefPctls();
  mw_refPctls.resize(nVPs);

  size_t ivp = 0;
  for (int iw = 0; iw < vp_list.size(); iw++)
  {
    VirtualParticleSet& vp(vp_list[iw]);
    const std::vector<PosType>& deltaV(deltaV_list[iw]);
    const NLPPJob<RealType>& job(joblist[iw]);

    vp.onSphere      = sphere;
    vp.refPS         = refp_list[iw];
    vp.refPtcl       = job.electron_id;
    vp.refSourcePtcl = job.ion_id;

    vp.resize(deltaV.size());
    for (size_t k = 0; k < vp.R.size(); k++, ivp++)
    {
      vp.R[k] = refp_list[iw].R[vp.refPtcl] + deltaV[k];
      if (vp_leader.isSpinor())
        vp.spins[k] = refp_list[iw].spins[vp.refPtcl]; //no spin deltas in this API
      mw_refPctls[ivp] = vp.refPtcl;
    }
  }
  assert(ivp == nVPs);

  mw_refPctls.updateTo();
  mw_updateDistTables(vp_list);
}

void VirtualParticleSet::mw_makeMovesWithSpin(const RefVectorWithLeader<VirtualParticleSet>& vp_list,
                                              const RefVectorWithLeader<ParticleSet>& refp_list,
                                              const RefVector<const std::vector<PosType>>& deltaV_list,
                                              const RefVector<const std::vector<RealType>>& deltaS_list,
                                              const RefVector<const NLPPJob<RealType>>& joblist,
                                              bool sphere)
{
  auto& vp_leader = vp_list.getLeader();
  if (!vp_leader.isSpinor())
    throw std::runtime_error(
        "VirtualParticleSet::mw_makeMovesWithSpin should not be called if particle sets aren't spionor types");
  vp_leader.onSphere = sphere;
  vp_leader.refPS    = refp_list.getLeader();

  const size_t nVPs =
      std::accumulate(deltaV_list.begin(), deltaV_list.end(), 0,
                      [](size_t sum, const std::vector<PosType>& deltaV) { return sum + deltaV.size(); });
  auto& mw_refPctls = vp_leader.getMultiWalkerRefPctls();
  mw_refPctls.resize(nVPs);

  size_t ivp = 0;
  for (int iw = 0; iw < vp_list.size(); iw++)
  {
    VirtualParticleSet& vp(vp_list[iw]);
    const std::vector<PosType>& deltaV(deltaV_list[iw]);
    const std::vector<RealType>& deltaS(deltaS_list[iw]);
    const NLPPJob<RealType>& job(joblist[iw]);

    vp.onSphere      = sphere;
    vp.refPS         = refp_list[iw];
    vp.refPtcl       = job.electron_id;
    vp.refSourcePtcl = job.ion_id;

    vp.resize(deltaV.size());
    assert(deltaV.size() == deltaS.size());
    for (size_t k = 0; k < vp.R.size(); k++, ivp++)
    {
      vp.R[k]          = refp_list[iw].R[vp.refPtcl] + deltaV[k];
      vp.spins[k]      = refp_list[iw].spins[vp.refPtcl] + deltaS[k];
      mw_refPctls[ivp] = vp.refPtcl;
    }
  }
  assert(ivp == nVPs);

  mw_refPctls.updateTo();
  mw_updateDistTables(vp_list);
}

} // namespace qmcplusplus

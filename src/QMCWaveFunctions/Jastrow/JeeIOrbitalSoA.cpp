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

#include "JeeIOrbitalSoA.h"
#include "Particle/VirtualParticleSet.h"
#include "type_traits/ConvertToReal.h"
#include <algorithm>
#include <iomanip>
#include <limits>
#include <sstream>

namespace qmcplusplus
{

template<class FT>
JeeIOrbitalSoA<FT>::JeeIOrbitalSoA(const std::string& obj_name, const ParticleSet& ions, ParticleSet& elecs)
    : WaveFunctionComponent(obj_name),
      ee_Table_ID_(elecs.addTable(elecs, DTModes::NEED_TEMP_DATA_ON_HOST | DTModes::NEED_VP_FULL_TABLE_ON_HOST)),
      ei_Table_ID_(elecs.addTable(ions, DTModes::NEED_FULL_TABLE_ANYTIME | DTModes::NEED_VP_FULL_TABLE_ON_HOST)),
      Ions(ions)
{
  if (my_name_.empty())
    throw std::runtime_error("JeeIOrbitalSoA object name cannot be empty!");
  init(elecs);
}

template<class FT>
std::unique_ptr<WaveFunctionComponent> JeeIOrbitalSoA<FT>::makeClone(ParticleSet& elecs) const
{
  auto eeIcopy = std::make_unique<JeeIOrbitalSoA<FT>>(my_name_, Ions, elecs);
  std::map<const FT*, FT*> fcmap;
  for (int iG = 0; iG < iGroups; iG++)
    for (int eG1 = 0; eG1 < eGroups; eG1++)
      for (int eG2 = 0; eG2 < eGroups; eG2++)
      {
        if (F(iG, eG1, eG2) == nullptr)
          continue;
        auto fit = fcmap.find(F(iG, eG1, eG2));
        if (fit == fcmap.end())
        {
          auto fc                = std::make_unique<FT>(*F(iG, eG1, eG2));
          fcmap[F(iG, eG1, eG2)] = fc.get();
          eeIcopy->addFunc(iG, eG1, eG2, std::move(fc));
        }
      }
  eeIcopy->myVars.clear();
  eeIcopy->myVars.insertFrom(myVars);
  eeIcopy->buildUniqueFunctorLookup();
  return eeIcopy;
}

template<class FT>
void JeeIOrbitalSoA<FT>::init(ParticleSet& p)
{
  Nelec        = p.getTotalNum();
  Nelec_padded = getAlignedSize<valT>(Nelec);
  Nion         = Ions.getTotalNum();
  iGroups      = Ions.getSpeciesSet().getTotalNum();
  eGroups      = p.groups();

  Uat.resize(Nelec);
  dUat.resize(Nelec);
  d2Uat.resize(Nelec);

  oldUk.resize(Nelec);
  olddUk.resize(Nelec);
  oldd2Uk.resize(Nelec);
  newUk.resize(Nelec);
  newdUk.resize(Nelec);
  newd2Uk.resize(Nelec);

  F.resize(iGroups, eGroups, eGroups);
  F = nullptr;
  elecs_inside.resize(eGroups, Nion);
  elecs_inside_dist.resize(eGroups, Nion);
  elecs_inside_displ.resize(eGroups, Nion);
  ions_nearby_old.resize(Nion);
  ions_nearby_new.resize(Nion);
  ions_nearby_vp.resize(Nion);
  Ion_cutoff.resize(Nion, 0.0);

  //initialize buffers
  Nbuffer = Nelec;
  mVGL.resize(Nbuffer);
  Distjk_Compressed.resize(Nbuffer);
  DistjI_Compressed.resize(Nbuffer);
  DistkI_Compressed.resize(Nbuffer);
  Disp_jk_Compressed.resize(Nbuffer);
  Disp_jI_Compressed.resize(Nbuffer);
  Disp_kI_Compressed.resize(Nbuffer);
  DistIndice_k.resize(Nbuffer);
}

template<class FT>
void JeeIOrbitalSoA<FT>::addFunc(int iSpecies, int eSpecies1, int eSpecies2, std::unique_ptr<FT> j)
{
  if (eSpecies1 == eSpecies2)
  {
    //if only up-up is specified, assume spin-unpolarized correlations
    if (eSpecies1 == 0)
      for (int eG1 = 0; eG1 < eGroups; eG1++)
        for (int eG2 = 0; eG2 < eGroups; eG2++)
        {
          if (F(iSpecies, eG1, eG2) == 0)
            F(iSpecies, eG1, eG2) = j.get();
        }
  }
  else
  {
    F(iSpecies, eSpecies1, eSpecies2) = j.get();
    F(iSpecies, eSpecies2, eSpecies1) = j.get();
  }
  if (j)
  {
    RealType rcut = j->getElectronIonCutoff();
    for (int i = 0; i < Nion; i++)
      if (Ions.GroupID[i] == iSpecies)
        Ion_cutoff[i] = rcut;
  }
  else
  {
    APP_ABORT("JeeIOrbitalSoA::addFunc  Jastrow function pointer is NULL");
  }
  std::stringstream aname;
  aname << iSpecies << "_" << eSpecies1 << "_" << eSpecies2;
  J3Unique.emplace(aname.str(), std::move(j));
}

template<class FT>
void JeeIOrbitalSoA<FT>::check_complete()
{
  //check that correlation pointers are either all 0 or all assigned
  bool complete = true;
  for (int i = 0; i < iGroups; ++i)
  {
    int nfilled = 0;
    bool partial;
    for (int e1 = 0; e1 < eGroups; ++e1)
      for (int e2 = 0; e2 < eGroups; ++e2)
        if (F(i, e1, e2) != 0)
          nfilled++;
    partial = nfilled > 0 && nfilled < eGroups * eGroups;
    if (partial)
      app_log() << "J3 eeI is missing correlation for ion " << i << std::endl;
    complete = complete && !partial;
  }
  if (!complete)
  {
    APP_ABORT("JeeIOrbitalSoA::check_complete  J3 eeI is missing correlation components\n  see preceding messages "
              "for details");
  }
  //first set radii
  for (int i = 0; i < Nion; ++i)
  {
    FT* f = F(Ions.GroupID[i], 0, 0);
    if (f != 0)
      Ion_cutoff[i] = f->getElectronIonCutoff();
  }
  //then check radii
  bool all_radii_match = true;
  for (int i = 0; i < iGroups; ++i)
  {
    if (F(i, 0, 0) != 0)
    {
      bool radii_match = true;
      RealType rcut    = F(i, 0, 0)->getElectronIonCutoff();
      for (int e1 = 0; e1 < eGroups; ++e1)
        for (int e2 = 0; e2 < eGroups; ++e2)
          radii_match = radii_match && F(i, e1, e2)->getElectronIonCutoff() == rcut;
      if (!radii_match)
        app_log() << "eeI functors for ion species " << i << " have different radii" << std::endl;
      all_radii_match = all_radii_match && radii_match;
    }
  }
  if (!all_radii_match)
  {
    APP_ABORT("JeeIOrbitalSoA::check_radii  J3 eeI are inconsistent for some ion species\n  see preceding messages "
              "for details");
  }
}

template<class FT>
void JeeIOrbitalSoA<FT>::checkOutVariables(const OptVariables& active)
{
  myVars.clear();

  for (auto& ftPair : J3Unique)
  {
    ftPair.second->checkOutVariables(active);
    myVars.insertFrom(ftPair.second->getOptVariables());
  }

  myVars.getIndex(active);
  buildUniqueFunctorLookup();
}

template<class FT>
void JeeIOrbitalSoA<FT>::buildUniqueFunctorLookup()
{
  UniqueFunctors.clear();
  std::map<FT*, int> func_to_idx;
  for (auto& ftPair : J3Unique)
  {
    func_to_idx[ftPair.second.get()] = static_cast<int>(UniqueFunctors.size());
    UniqueFunctors.push_back(ftPair.second.get());
  }

  FuncIndex.resize(iGroups, eGroups, eGroups);
  FuncIndex = -1;
  if (myVars.size())
  {
    for (int ig = 0; ig < iGroups; ig++)
      for (int jg = 0; jg < eGroups; jg++)
        for (int kg = 0; kg < eGroups; kg++)
        {
          FT* func_ijk = F(ig, jg, kg);
          if (func_ijk == nullptr || !func_ijk->hasOptVariables())
            continue;
          FuncIndex(ig, jg, kg) = func_to_idx[func_ijk];
        }
  }
}

template<class FT>
void JeeIOrbitalSoA<FT>::build_compact_list(const ParticleSet& P)
{
  const auto& eI_dists  = P.getDistTableAB(ei_Table_ID_).getDistances();
  const auto& eI_displs = P.getDistTableAB(ei_Table_ID_).getDisplacements();

  for (int iat = 0; iat < Nion; ++iat)
    for (int jg = 0; jg < eGroups; ++jg)
    {
      elecs_inside(jg, iat).clear();
      elecs_inside_dist(jg, iat).clear();
      elecs_inside_displ(jg, iat).clear();
    }

  for (int jg = 0; jg < eGroups; ++jg)
    for (int jel = P.first(jg); jel < P.last(jg); jel++)
      for (int iat = 0; iat < Nion; ++iat)
        if (eI_dists[jel][iat] < Ion_cutoff[iat])
        {
          elecs_inside(jg, iat).push_back(jel);
          elecs_inside_dist(jg, iat).push_back(eI_dists[jel][iat]);
          elecs_inside_displ(jg, iat).push_back(eI_displs[jel][iat]);
        }
}

template<class FT>
void JeeIOrbitalSoA<FT>::evaluateHessian(ParticleSet& P, HessVector& grad_grad_psi)
{
  constexpr valT czero(0);
  constexpr valT cone(1);

  const auto& eI_table = P.getDistTableAB(ei_Table_ID_);
  const auto& ee_table = P.getDistTableAA(ee_Table_ID_);
  DistanceTable::DistRow ee_dist(Nelec);
  DistanceTable::DisplRow ee_displ(Nelec);

  TinyVector<valT, 3> u3grad;
  Tensor<valT, 3> u3hess;
  Tensor<valT, OHMMS_DIM> ident;
  grad_grad_psi = czero;
  ident.diagonal(cone);
  log_value_ = czero;

  build_compact_list(P);

  for (int jg = 0; jg < eGroups; ++jg)
    for (int jel = P.first(jg); jel < P.last(jg); ++jel)
    {
      if (jel == 0)
        continue;
      const auto& eI_dist  = eI_table.getDistRow(jel);
      const auto& eI_displ = eI_table.getDisplRow(jel);
      bool row_ready       = false;
      for (int iat = 0; iat < Nion; ++iat)
      {
        const valT r_Ij = eI_dist[iat];
        if (r_Ij >= Ion_cutoff[iat])
          continue;
        if (!row_ready)
        {
          ee_table.evalRow(P, jel, ee_dist, ee_displ, 0, jel);
          row_ready = true;
        }
        const int ig        = Ions.GroupID[iat];
        const posT disp_Ij  = eI_displ[iat];
        const valT r_Ij_inv = cone / r_Ij;

        for (int kg = 0; kg < eGroups; ++kg)
          for (int kind = 0; kind < elecs_inside(kg, iat).size(); kind++)
          {
            const int kel = elecs_inside(kg, iat)[kind];
            if (kel < jel)
            {
              const valT r_Ik     = elecs_inside_dist(kg, iat)[kind];
              const posT disp_Ik  = elecs_inside_displ(kg, iat)[kind];
              const valT r_Ik_inv = cone / r_Ik;

              const valT r_jk     = ee_dist[kel];
              const posT disp_jk  = ee_displ[kel];
              const valT r_jk_inv = cone / r_jk;

              const FT& feeI(*F(ig, jg, kg));
              log_value_ -= feeI.evaluate(r_jk, r_Ij, r_Ik, u3grad, u3hess);
              u3grad[0] *= r_jk_inv;
              u3grad[1] *= r_Ij_inv;
              u3grad[2] *= r_Ik_inv;

              auto hess_jk = r_jk_inv * r_jk_inv * outerProduct(disp_jk, disp_jk) * (u3hess(0, 0) - u3grad[0]) +
                  ident * u3grad[0];
              auto hess_Ij = r_Ij_inv * r_Ij_inv * outerProduct(disp_Ij, disp_Ij) * (u3hess(1, 1) - u3grad[1]) +
                  ident * u3grad[1];
              auto hess_Ik = r_Ik_inv * r_Ik_inv * outerProduct(disp_Ik, disp_Ik) * (u3hess(2, 2) - u3grad[2]) +
                  ident * u3grad[2];

              grad_grad_psi[jel] -= hess_jk + hess_Ij +
                  r_jk_inv * r_Ij_inv * u3hess(0, 1) *
                      (outerProduct(disp_jk, disp_Ij) + outerProduct(disp_Ij, disp_jk));
              grad_grad_psi[kel] -= hess_jk + hess_Ik -
                  r_jk_inv * r_Ik_inv * u3hess(0, 2) *
                      (outerProduct(disp_jk, disp_Ik) + outerProduct(disp_Ik, disp_jk));
            }
          }
      }
    }
}

template<class FT>
typename JeeIOrbitalSoA<FT>::PsiValue JeeIOrbitalSoA<FT>::ratio(ParticleSet& P, int iat)
{
  UpdateMode = ORB_PBYP_RATIO;

  const auto& eI_table = P.getDistTableAB(ei_Table_ID_);
  const auto& ee_table = P.getDistTableAA(ee_Table_ID_);
  cur_Uat = computeU(P, iat, P.GroupID[iat], eI_table.getTempDists(), ee_table.getTempDists(), ions_nearby_new);
  DiffVal = Uat[iat] - cur_Uat;
  return std::exp(static_cast<PsiValue>(DiffVal));
}

template<class FT>
void JeeIOrbitalSoA<FT>::evaluateRatios(const VirtualParticleSet& VP, std::vector<ValueType>& ratios)
{
  assert(VP.getTotalNum() == ratios.size());
  for (int k = 0; k < ratios.size(); ++k)
    ratios[k] = std::exp(Uat[VP.refPtcl] -
                         computeU(VP.getRefPS(), VP.refPtcl, VP.getRefPS().GroupID[VP.refPtcl],
                                  VP.getDistTableAB(ei_Table_ID_).getDistRow(k),
                                  VP.getDistTableAB(ee_Table_ID_).getDistRow(k), ions_nearby_vp));
}

template<class FT>
void JeeIOrbitalSoA<FT>::evaluateRatiosAlltoOne(ParticleSet& P, std::vector<ValueType>& ratios)
{
  const auto& eI_table = P.getDistTableAB(ei_Table_ID_);
  const auto& eI_dists = eI_table.getDistances();
  const auto& ee_table = P.getDistTableAA(ee_Table_ID_);

  for (int jg = 0; jg < eGroups; ++jg)
  {
    const valT sumU = computeU(P, -1, jg, eI_table.getTempDists(), ee_table.getTempDists(), ions_nearby_new);

    for (int j = P.first(jg); j < P.last(jg); ++j)
    {
      // remove self-interaction
      valT Uself(0);
      for (int iat = 0; iat < Nion; ++iat)
      {
        const valT& r_Ij = eI_table.getTempDists()[iat];
        const valT& r_Ik = eI_dists[j][iat];
        if (r_Ij < Ion_cutoff[iat] && r_Ik < Ion_cutoff[iat])
        {
          const int ig = Ions.GroupID[iat];
          Uself += F(ig, jg, jg)->evaluate(ee_table.getTempDists()[j], r_Ij, r_Ik);
        }
      }
      ratios[j] = std::exp(Uat[j] + Uself - sumU);
    }
  }
}

template<class FT>
typename JeeIOrbitalSoA<FT>::PsiValue JeeIOrbitalSoA<FT>::ratioGrad(ParticleSet& P, int iat, GradType& grad_iat)
{
  UpdateMode = ORB_PBYP_PARTIAL;

  const auto& eI_table = P.getDistTableAB(ei_Table_ID_);
  const auto& ee_table = P.getDistTableAA(ee_Table_ID_);
  computeU3(P, iat, eI_table.getTempDists(), eI_table.getTempDispls(), ee_table.getTempDists(),
            ee_table.getTempDispls(), cur_Uat, cur_dUat, cur_d2Uat, newUk, newdUk, newd2Uk, ions_nearby_new);
  DiffVal = Uat[iat] - cur_Uat;
  grad_iat += cur_dUat;
  return std::exp(static_cast<PsiValue>(DiffVal));
}

template<class FT>
void JeeIOrbitalSoA<FT>::acceptMove(ParticleSet& P, int iat, bool safe_to_delay)
{
  const auto& eI_table = P.getDistTableAB(ei_Table_ID_);
  const auto& ee_table = P.getDistTableAA(ee_Table_ID_);
  // get the old value, grad, lapl
  computeU3(P, iat, eI_table.getDistRow(iat), eI_table.getDisplRow(iat), ee_table.getOldDists(), ee_table.getOldDispls(),
            Uat[iat], dUat_temp, d2Uat[iat], oldUk, olddUk, oldd2Uk, ions_nearby_old);
  if (UpdateMode == ORB_PBYP_RATIO)
  { //ratio-only during the move; need to compute derivatives
    computeU3(P, iat, eI_table.getTempDists(), eI_table.getTempDispls(), ee_table.getTempDists(),
              ee_table.getTempDispls(), cur_Uat, cur_dUat, cur_d2Uat, newUk, newdUk, newd2Uk, ions_nearby_new);
  }

#pragma omp simd
  for (int jel = 0; jel < Nelec; jel++)
  {
    Uat[jel] += newUk[jel] - oldUk[jel];
    d2Uat[jel] += newd2Uk[jel] - oldd2Uk[jel];
  }
  for (int idim = 0; idim < OHMMS_DIM; ++idim)
  {
    valT* restrict save_g      = dUat.data(idim);
    const valT* restrict new_g = newdUk.data(idim);
    const valT* restrict old_g = olddUk.data(idim);
#pragma omp simd aligned(save_g, new_g, old_g : QMC_SIMD_ALIGNMENT)
    for (int jel = 0; jel < Nelec; jel++)
      save_g[jel] += new_g[jel] - old_g[jel];
  }

  log_value_ += Uat[iat] - cur_Uat;
  Uat[iat]   = cur_Uat;
  dUat(iat)  = cur_dUat;
  d2Uat[iat] = cur_d2Uat;

  const int ig = P.GroupID[iat];
  // update compact list elecs_inside
  // if the old position exists in elecs_inside
  for (int iind = 0; iind < ions_nearby_old.size(); iind++)
  {
    int jat         = ions_nearby_old[iind];
    auto iter       = std::find(elecs_inside(ig, jat).begin(), elecs_inside(ig, jat).end(), iat);
    auto iter_dist  = elecs_inside_dist(ig, jat).begin() + std::distance(elecs_inside(ig, jat).begin(), iter);
    auto iter_displ = elecs_inside_displ(ig, jat).begin() + std::distance(elecs_inside(ig, jat).begin(), iter);
    // If not found, segfault can happen later. Stop here.
    if (iter == elecs_inside(ig, jat).end())
    {
      std::ostringstream msg;
      msg << "Report bug! Updating electron iat = " << iat << " near ion " << jat
          << " distance = " << std::setprecision(std::numeric_limits<float>::digits10 + 1)
          << eI_table.getDistRow(iat)[jat] << ". Failed to find it in elecs_inside!" << std::endl;
      throw std::runtime_error(msg.str());
    }
#ifndef NDEBUG
    else if (std::abs(eI_table.getDistRow(iat)[jat] - *iter_dist) >= 10 * std::numeric_limits<float>::epsilon())
    {
      std::ostringstream msg;
      msg << "Report bug! Inconsistent electron iat = " << iat << " near ion " << jat << " dist "
          << std::setprecision(std::numeric_limits<float>::digits10 + 1) << eI_table.getDistRow(iat)[jat]
          << " stored value = " << *iter_dist
          << ". eI distance stored value elecs_inside_dist does not match distance table!" << std::endl;
      throw std::runtime_error(msg.str());
    }
#endif

    if (eI_table.getTempDists()[jat] < Ion_cutoff[jat]) // the new position is still inside
    {
      *iter_dist                                                      = eI_table.getTempDists()[jat];
      *iter_displ                                                     = eI_table.getTempDispls()[jat];
      *std::find(ions_nearby_new.begin(), ions_nearby_new.end(), jat) = -1;
    }
    else
    {
      *iter = elecs_inside(ig, jat).back();
      elecs_inside(ig, jat).pop_back();
      *iter_dist = elecs_inside_dist(ig, jat).back();
      elecs_inside_dist(ig, jat).pop_back();
      *iter_displ = elecs_inside_displ(ig, jat).back();
      elecs_inside_displ(ig, jat).pop_back();
    }
  }

  // if the old position doesn't exist in elecs_inside but the new position do
  for (int iind = 0; iind < ions_nearby_new.size(); iind++)
  {
    int jat = ions_nearby_new[iind];
    if (jat >= 0)
    {
      elecs_inside(ig, jat).push_back(iat);
      elecs_inside_dist(ig, jat).push_back(eI_table.getTempDists()[jat]);
      elecs_inside_displ(ig, jat).push_back(eI_table.getTempDispls()[jat]);
    }
  }
}

template<class FT>
void JeeIOrbitalSoA<FT>::recompute(const ParticleSet& P)
{
  const auto& eI_table = P.getDistTableAB(ei_Table_ID_);
  const auto& ee_table = P.getDistTableAA(ee_Table_ID_);
  DistanceTable::DistRow ee_dist(Nelec);
  DistanceTable::DisplRow ee_displ(Nelec);

  build_compact_list(P);

  for (int jel = 0; jel < Nelec; ++jel)
  {
    ee_table.evalRow(P, jel, ee_dist, ee_displ, 0, jel);
    computeU3(P, jel, eI_table.getDistRow(jel), eI_table.getDisplRow(jel), ee_dist, ee_displ, Uat[jel], dUat_temp,
              d2Uat[jel], newUk, newdUk, newd2Uk, ions_nearby_new, true);
    dUat(jel) = dUat_temp;
// add the contribution from the upper triangle
#pragma omp simd
    for (int kel = 0; kel < jel; kel++)
    {
      Uat[kel] += newUk[kel];
      d2Uat[kel] += newd2Uk[kel];
    }
    for (int idim = 0; idim < OHMMS_DIM; ++idim)
    {
      valT* restrict save_g      = dUat.data(idim);
      const valT* restrict new_g = newdUk.data(idim);
#pragma omp simd aligned(save_g, new_g : QMC_SIMD_ALIGNMENT)
      for (int kel = 0; kel < jel; kel++)
        save_g[kel] += new_g[kel];
    }
  }
}

template<class FT>
void JeeIOrbitalSoA<FT>::mw_recompute(const RefVectorWithLeader<WaveFunctionComponent>& wfc_list,
                                      const RefVectorWithLeader<ParticleSet>& p_list,
                                      const std::vector<bool>& recompute) const
{
  for (int iw = 0; iw < wfc_list.size(); iw++)
    if (auto& jeei = wfc_list.getCastedElement<JeeIOrbitalSoA>(iw); recompute[iw])
      jeei.recompute(p_list[iw]);
    else
      // distance values may change due to recomputing and thus bring internal data up-to-date
      jeei.build_compact_list(p_list[iw]);
}

template<class FT>
typename JeeIOrbitalSoA<FT>::valT JeeIOrbitalSoA<FT>::computeU(const ParticleSet& P,
                                                               int jel,
                                                               int jg,
                                                               const DistRow& distjI,
                                                               const DistRow& distjk,
                                                               std::vector<int>& ions_nearby)
{
  ions_nearby.clear();
  for (int iat = 0; iat < Nion; ++iat)
    if (distjI[iat] < Ion_cutoff[iat])
      ions_nearby.push_back(iat);

  valT Uj = valT(0);
  for (int kg = 0; kg < eGroups; ++kg)
  {
    int kel_counter = 0;
    for (int iind = 0; iind < ions_nearby.size(); ++iind)
    {
      const int iat   = ions_nearby[iind];
      const int ig    = Ions.GroupID[iat];
      const valT r_jI = distjI[iat];
      for (int kind = 0; kind < elecs_inside(kg, iat).size(); kind++)
      {
        const int kel = elecs_inside(kg, iat)[kind];
        if (kel != jel)
        {
          DistkI_Compressed[kel_counter] = elecs_inside_dist(kg, iat)[kind];
          Distjk_Compressed[kel_counter] = distjk[kel];
          DistjI_Compressed[kel_counter] = r_jI;
          kel_counter++;
          if (kel_counter == Nbuffer)
          {
            const FT& feeI(*F(ig, jg, kg));
            Uj += feeI.evaluateV(kel_counter, Distjk_Compressed.data(), DistjI_Compressed.data(),
                                 DistkI_Compressed.data());
            kel_counter = 0;
          }
        }
      }
      if ((iind + 1 == ions_nearby.size() || ig != Ions.GroupID[ions_nearby[iind + 1]]) && kel_counter > 0)
      {
        const FT& feeI(*F(ig, jg, kg));
        Uj +=
            feeI.evaluateV(kel_counter, Distjk_Compressed.data(), DistjI_Compressed.data(), DistkI_Compressed.data());
        kel_counter = 0;
      }
    }
  }
  return Uj;
}

template<class FT>
void JeeIOrbitalSoA<FT>::computeU3_engine(const ParticleSet& P,
                                          const FT& feeI,
                                          int kel_counter,
                                          valT& Uj,
                                          posT& dUj,
                                          valT& d2Uj,
                                          Vector<valT>& Uk,
                                          gContainer_type& dUk,
                                          Vector<valT>& d2Uk)
{
  constexpr valT czero(0);
  constexpr valT cone(1);
  constexpr valT ctwo(2);
  constexpr valT lapfac = OHMMS_DIM - cone;

  feeI.evaluateVGL(kel_counter, Distjk_Compressed.data(), DistjI_Compressed.data(), DistkI_Compressed.data(), mVGL);

  valT* restrict val     = mVGL.data(FT::VAL);
  valT* restrict gradF0  = mVGL.data(FT::GRAD0);
  valT* restrict gradF1  = mVGL.data(FT::GRAD1);
  valT* restrict gradF2  = mVGL.data(FT::GRAD2);
  valT* restrict hessF00 = mVGL.data(FT::HESS00);
  valT* restrict hessF11 = mVGL.data(FT::HESS11);
  valT* restrict hessF22 = mVGL.data(FT::HESS22);
  valT* restrict hessF01 = mVGL.data(FT::HESS01);
  valT* restrict hessF02 = mVGL.data(FT::HESS02);

  // compute the contribution to jel, kel
  Uj               = simd::accumulate_n(val, kel_counter, Uj);
  valT gradF0_sum  = simd::accumulate_n(gradF0, kel_counter, czero);
  valT gradF1_sum  = simd::accumulate_n(gradF1, kel_counter, czero);
  valT hessF00_sum = simd::accumulate_n(hessF00, kel_counter, czero);
  valT hessF11_sum = simd::accumulate_n(hessF11, kel_counter, czero);
  d2Uj -= hessF00_sum + hessF11_sum + lapfac * (gradF0_sum + gradF1_sum);
  std::fill_n(hessF11, kel_counter, czero);
  for (int idim = 0; idim < OHMMS_DIM; ++idim)
  {
    valT* restrict jk = Disp_jk_Compressed.data(idim);
    valT* restrict jI = Disp_jI_Compressed.data(idim);
    valT* restrict kI = Disp_kI_Compressed.data(idim);
    valT dUj_x(0);
#pragma omp simd aligned(gradF0, gradF1, gradF2, hessF11, jk, jI, kI : QMC_SIMD_ALIGNMENT) reduction(+ : dUj_x)
    for (int kel_index = 0; kel_index < kel_counter; kel_index++)
    {
      // recycle hessF11
      hessF11[kel_index] += kI[kel_index] * jk[kel_index];
      dUj_x += gradF1[kel_index] * jI[kel_index];
      // destroy jk, kI
      const valT temp = jk[kel_index] * gradF0[kel_index];
      dUj_x += temp;
      jk[kel_index] *= jI[kel_index];
      kI[kel_index] = kI[kel_index] * gradF2[kel_index] - temp;
    }
    dUj[idim] += dUj_x;

    valT* restrict jk0 = Disp_jk_Compressed.data(0);
    if (idim > 0)
    {
#pragma omp simd aligned(jk, jk0 : QMC_SIMD_ALIGNMENT)
      for (int kel_index = 0; kel_index < kel_counter; kel_index++)
        jk0[kel_index] += jk[kel_index];
    }

    valT* restrict dUk_x = dUk.data(idim);
    for (int kel_index = 0; kel_index < kel_counter; kel_index++)
      dUk_x[DistIndice_k[kel_index]] += kI[kel_index];
  }
  valT sum(0);
  valT* restrict jk0 = Disp_jk_Compressed.data(0);
#pragma omp simd aligned(jk0, hessF01 : QMC_SIMD_ALIGNMENT) reduction(+ : sum)
  for (int kel_index = 0; kel_index < kel_counter; kel_index++)
    sum += hessF01[kel_index] * jk0[kel_index];
  d2Uj -= ctwo * sum;

#pragma omp simd aligned(hessF00, hessF22, gradF0, gradF2, hessF02, hessF11 : QMC_SIMD_ALIGNMENT)
  for (int kel_index = 0; kel_index < kel_counter; kel_index++)
    hessF00[kel_index] = hessF00[kel_index] + hessF22[kel_index] + lapfac * (gradF0[kel_index] + gradF2[kel_index]) -
        ctwo * hessF02[kel_index] * hessF11[kel_index];

  for (int kel_index = 0; kel_index < kel_counter; kel_index++)
  {
    const int kel = DistIndice_k[kel_index];
    Uk[kel] += val[kel_index];
    d2Uk[kel] -= hessF00[kel_index];
  }
}

template<class FT>
void JeeIOrbitalSoA<FT>::computeU3(const ParticleSet& P,
                                   int jel,
                                   const DistRow& distjI,
                                   const DisplRow& displjI,
                                   const DistRow& distjk,
                                   const DisplRow& displjk,
                                   valT& Uj,
                                   posT& dUj,
                                   valT& d2Uj,
                                   Vector<valT>& Uk,
                                   gContainer_type& dUk,
                                   Vector<valT>& d2Uk,
                                   std::vector<int>& ions_nearby,
                                   bool triangle)
{
  constexpr valT czero(0);

  Uj   = czero;
  dUj  = posT();
  d2Uj = czero;

  const int jg = P.GroupID[jel];

  const int kelmax = triangle ? jel : Nelec;
  std::fill_n(Uk.data(), kelmax, czero);
  std::fill_n(d2Uk.data(), kelmax, czero);
  for (int idim = 0; idim < OHMMS_DIM; ++idim)
    std::fill_n(dUk.data(idim), kelmax, czero);

  ions_nearby.clear();
  for (int iat = 0; iat < Nion; ++iat)
    if (distjI[iat] < Ion_cutoff[iat])
      ions_nearby.push_back(iat);

  for (int kg = 0; kg < eGroups; ++kg)
  {
    int kel_counter = 0;
    for (int iind = 0; iind < ions_nearby.size(); ++iind)
    {
      const int iat      = ions_nearby[iind];
      const int ig       = Ions.GroupID[iat];
      const valT r_jI    = distjI[iat];
      const posT disp_Ij = displjI[iat];
      for (int kind = 0; kind < elecs_inside(kg, iat).size(); kind++)
      {
        const int kel = elecs_inside(kg, iat)[kind];
        if (kel < kelmax && kel != jel)
        {
          DistkI_Compressed[kel_counter]  = elecs_inside_dist(kg, iat)[kind];
          DistjI_Compressed[kel_counter]  = r_jI;
          Distjk_Compressed[kel_counter]  = distjk[kel];
          Disp_kI_Compressed(kel_counter) = elecs_inside_displ(kg, iat)[kind];
          Disp_jI_Compressed(kel_counter) = disp_Ij;
          Disp_jk_Compressed(kel_counter) = displjk[kel];
          DistIndice_k[kel_counter]       = kel;
          kel_counter++;
          if (kel_counter == Nbuffer)
          {
            const FT& feeI(*F(ig, jg, kg));
            computeU3_engine(P, feeI, kel_counter, Uj, dUj, d2Uj, Uk, dUk, d2Uk);
            kel_counter = 0;
          }
        }
      }
      if ((iind + 1 == ions_nearby.size() || ig != Ions.GroupID[ions_nearby[iind + 1]]) && kel_counter > 0)
      {
        const FT& feeI(*F(ig, jg, kg));
        computeU3_engine(P, feeI, kel_counter, Uj, dUj, d2Uj, Uk, dUk, d2Uk);
        kel_counter = 0;
      }
    }
  }
}

template<class FT>
void JeeIOrbitalSoA<FT>::registerData(ParticleSet& P, WFBufferType& buf)
{
  if (Bytes_in_WFBuffer == 0)
  {
    Bytes_in_WFBuffer = buf.current();
    buf.add(Uat.begin(), Uat.end());
    buf.add(dUat.data(), dUat.end());
    buf.add(d2Uat.begin(), d2Uat.end());
    Bytes_in_WFBuffer = buf.current() - Bytes_in_WFBuffer;
    // free local space
    Uat.free();
    dUat.free();
    d2Uat.free();
  }
  else
  {
    buf.forward(Bytes_in_WFBuffer);
  }
}

template<class FT>
void JeeIOrbitalSoA<FT>::evaluateDerivatives(ParticleSet& P,
                                             const LogGL& log_gl,
                                             const OptVariables& optvars,
                                             Vector<ValueType>& dlogpsi,
                                             Vector<ValueType>& dhpsioverpsi)
{
  bool recalculate(false);
  for (int k = 0; k < myVars.size(); ++k)
  {
    int kk = myVars.where(k);
    if (kk < 0)
      continue;
    recalculate = true;
  }

  if (recalculate)
  {
    constexpr valT czero(0);
    constexpr valT cone(1);
    constexpr valT chalf(0.5);
    constexpr valT cminus(-1);
    constexpr valT lapfac = OHMMS_DIM - cone;

    const auto& eI_table = P.getDistTableAB(ei_Table_ID_);
    const auto& ee_table = P.getDistTableAA(ee_Table_ID_);
    DistanceTable::DistRow ee_dist(Nelec);
    DistanceTable::DisplRow ee_displ(Nelec);

    build_compact_list(P);

    const size_t nfuncs = UniqueFunctors.size();
    std::vector<std::vector<RealType>> dlogpsi_acc(nfuncs);
    std::vector<std::vector<RealType>> dhpsioverpsi_acc(nfuncs);
    for (size_t f = 0; f < nfuncs; ++f)
    {
      dlogpsi_acc[f].assign(UniqueFunctors[f]->getDerivBufferSize(), czero);
      dhpsioverpsi_acc[f].assign(UniqueFunctors[f]->getDerivBufferSize(), czero);
    }

    for (int jg = 0; jg < eGroups; ++jg)
      for (int jel = P.first(jg); jel < P.last(jg); ++jel)
      {
        if (jel == 0)
          continue;
        const auto& eI_dist  = eI_table.getDistRow(jel);
        const auto& eI_displ = eI_table.getDisplRow(jel);
        posT G_jel;
        convertToReal(log_gl.G[jel], G_jel);
        bool row_ready = false;
        for (int iat = 0; iat < Nion; ++iat)
        {
          const valT r_Ij = eI_dist[iat];
          if (r_Ij >= Ion_cutoff[iat])
            continue;
          if (!row_ready)
          {
            ee_table.evalRow(P, jel, ee_dist, ee_displ, 0, jel);
            row_ready = true;
          }
          const int ig        = Ions.GroupID[iat];
          const posT disp_Ij  = cminus * eI_displ[iat];
          const valT r_Ij_inv = cone / r_Ij;
          const valT c_g1     = (chalf * lapfac + dot(G_jel, disp_Ij)) * r_Ij_inv;

          for (int kg = 0; kg < eGroups; ++kg)
          {
            const int fidx = FuncIndex(ig, jg, kg);
            if (fidx < 0)
              continue;
            FT& func = *UniqueFunctors[fidx];
            for (int kind = 0; kind < elecs_inside(kg, iat).size(); kind++)
            {
              const int kel = elecs_inside(kg, iat)[kind];
              if (kel < jel)
              {
                const valT r_Ik     = elecs_inside_dist(kg, iat)[kind];
                const posT disp_Ik  = cminus * elecs_inside_displ(kg, iat)[kind];
                const valT r_Ik_inv = cone / r_Ik;

                const valT r_jk     = ee_dist[kel];
                const posT disp_jk  = ee_displ[kel];
                const valT r_jk_inv = cone / r_jk;

                posT G_kel;
                convertToReal(log_gl.G[kel], G_kel);
                const valT c_g0  = (lapfac + dot(G_kel - G_jel, disp_jk)) * r_jk_inv;
                const valT c_g2  = (chalf * lapfac + dot(G_kel, disp_Ik)) * r_Ik_inv;
                const valT c_h01 = -dot(disp_jk, disp_Ij) * r_jk_inv * r_Ij_inv;
                const valT c_h02 = dot(disp_jk, disp_Ik) * r_jk_inv * r_Ik_inv;

                func.accumulateDerivValAndKinetic(r_jk, r_Ij, r_Ik, c_g0, c_g1, c_g2, c_h01, c_h02,
                                                  dlogpsi_acc[fidx].data(), dhpsioverpsi_acc[fidx].data());
              }
            }
          }
        }
      }

    std::vector<RealType> params_dlog, params_dh;
    for (size_t f = 0; f < nfuncs; ++f)
    {
      FT& func = *UniqueFunctors[f];
      if (!func.hasOptVariables())
        continue;
      const int nparams = func.getNumParameters();
      params_dlog.resize(nparams);
      params_dh.resize(nparams);
      func.projectDerivatives(dlogpsi_acc[f].data(), params_dlog.data());
      func.projectDerivatives(dhpsioverpsi_acc[f].data(), params_dh.data());
      const auto& fvars = func.getOptVariables();
      for (int ip = 0; ip < nparams; ++ip)
      {
        const int kk = fvars.where(ip);
        if (kk < 0)
          continue;
        dlogpsi[kk]      = static_cast<ValueType>(params_dlog[ip]);
        dhpsioverpsi[kk] = static_cast<ValueType>(params_dh[ip]);
      }
    }
  }
}

template<class FT>
void JeeIOrbitalSoA<FT>::evaluateDerivativesWF(ParticleSet& P, const OptVariables& optvars, Vector<ValueType>& dlogpsi)
{
  bool recalculate(false);
  for (int k = 0; k < myVars.size(); ++k)
  {
    int kk = myVars.where(k);
    if (kk < 0)
      continue;
    recalculate = true;
  }

  if (recalculate)
  {
    constexpr valT czero(0);
    constexpr valT cminus(-1);

    const auto& eI_table = P.getDistTableAB(ei_Table_ID_);
    const auto& ee_table = P.getDistTableAA(ee_Table_ID_);
    DistanceTable::DistRow ee_dist(Nelec);
    DistanceTable::DisplRow ee_displ(Nelec);

    build_compact_list(P);

    const size_t nfuncs = UniqueFunctors.size();
    std::vector<std::vector<RealType>> dlogpsi_acc(nfuncs);
    for (size_t f = 0; f < nfuncs; ++f)
      dlogpsi_acc[f].assign(UniqueFunctors[f]->getDerivBufferSize(), czero);

    for (int jg = 0; jg < eGroups; ++jg)
      for (int jel = P.first(jg); jel < P.last(jg); ++jel)
      {
        if (jel == 0)
          continue;
        const auto& eI_dist = eI_table.getDistRow(jel);
        bool row_ready      = false;
        for (int iat = 0; iat < Nion; ++iat)
        {
          const valT r_Ij = eI_dist[iat];
          if (r_Ij >= Ion_cutoff[iat])
            continue;
          if (!row_ready)
          {
            ee_table.evalRow(P, jel, ee_dist, ee_displ, 0, jel);
            row_ready = true;
          }
          const int ig = Ions.GroupID[iat];

          for (int kg = 0; kg < eGroups; ++kg)
          {
            const int fidx = FuncIndex(ig, jg, kg);
            if (fidx < 0)
              continue;
            FT& func        = *UniqueFunctors[fidx];
            int kel_counter = 0;

            for (int kind = 0; kind < elecs_inside(kg, iat).size(); kind++)
            {
              const int kel = elecs_inside(kg, iat)[kind];
              if (kel < jel)
              {
                DistkI_Compressed[kel_counter] = elecs_inside_dist(kg, iat)[kind];
                Distjk_Compressed[kel_counter] = ee_dist[kel];
                DistjI_Compressed[kel_counter] = r_Ij;
                kel_counter++;
                if (kel_counter == Nbuffer)
                {
                  func.accumulateDerivValV(kel_counter, Distjk_Compressed.data(), DistjI_Compressed.data(),
                                           DistkI_Compressed.data(), cminus, dlogpsi_acc[fidx].data());
                  kel_counter = 0;
                }
              }
            }
            if (kel_counter > 0)
              func.accumulateDerivValV(kel_counter, Distjk_Compressed.data(), DistjI_Compressed.data(),
                                       DistkI_Compressed.data(), cminus, dlogpsi_acc[fidx].data());
          }
        }
      }

    std::vector<RealType> params_dlog;
    for (size_t f = 0; f < nfuncs; ++f)
    {
      FT& func = *UniqueFunctors[f];
      if (!func.hasOptVariables())
        continue;
      const int nparams = func.getNumParameters();
      params_dlog.resize(nparams);
      func.projectDerivatives(dlogpsi_acc[f].data(), params_dlog.data());
      const auto& fvars = func.getOptVariables();
      for (int ip = 0; ip < nparams; ++ip)
      {
        const int kk = fvars.where(ip);
        if (kk < 0)
          continue;
        dlogpsi[kk] = static_cast<ValueType>(params_dlog[ip]);
      }
    }
  }
}

template<class FT>
void JeeIOrbitalSoA<FT>::evaluateWeightedDerivRatios(const VirtualParticleSet& VP,
                                                     const OptVariables& optvars,
                                                     const std::vector<ValueType>& weights,
                                                     const std::vector<ValueType>& comp_ratios,
                                                     Vector<ValueType>& dhpsioverpsi)
{
  const int nVP = VP.getTotalNum();
  assert(weights.size() == nVP);
  assert(comp_ratios.size() == nVP);

  bool recalculate(false);
  for (int k = 0; k < myVars.size(); ++k)
  {
    int kk = myVars.where(k);
    if (kk < 0)
      continue;
    recalculate = true;
  }

  if (recalculate)
  {
    const auto& refPS    = VP.getRefPS();
    const auto& ei_dists = refPS.getDistTableAB(ei_Table_ID_).getDistances();

    const auto& vpe_dists = VP.getDistTableAB(ee_Table_ID_).getDistances();
    const auto& vpi_dists = VP.getDistTableAB(ei_Table_ID_).getDistances();

    const size_t nfuncs = UniqueFunctors.size();
    std::vector<std::vector<ValueType>> deriv_acc(nfuncs);
    int max_work_size = 0;
    for (size_t f = 0; f < nfuncs; ++f)
    {
      deriv_acc[f].assign(UniqueFunctors[f]->getDerivBufferSize(), ValueType(0));
      max_work_size = std::max(max_work_size, UniqueFunctors[f]->getFixedR1WorkspaceSize());
    }
    std::vector<valT> fixed_r1_work(max_work_size);

    std::vector<ValueType> w_eff(nVP);
    ValueType w_sum(0);
    for (int ivp = 0; ivp < nVP; ++ivp)
    {
      w_eff[ivp] = weights[ivp] * comp_ratios[ivp];
      w_sum += w_eff[ivp];
    }

    const int kel = VP.refPtcl;
    const int kg  = refPS.getGroupID(kel);
    DistanceTable::DistRow ref_ee_dists(Nelec);
    DistanceTable::DisplRow ref_ee_displs(Nelec);
    bool ref_row_ready = false;

    std::vector<int> active_vp;
    std::vector<valT> batch_r2I;
    std::vector<valT> batch_r12;
    std::vector<ValueType> batch_w;
    active_vp.reserve(nVP);
    batch_r2I.reserve(nVP + 1);
    batch_r12.reserve(nVP + 1);
    batch_w.reserve(nVP + 1);

    for (int iat = 0; iat < Nion; ++iat)
    {
      const valT rcut       = Ion_cutoff[iat];
      const valT r_Ik_ref   = ei_dists[kel][iat];
      const bool ref_inside = (r_Ik_ref < rcut);

      active_vp.clear();
      batch_r2I.clear();
      batch_w.clear();
      for (int ivp = 0; ivp < nVP; ++ivp)
        if (vpi_dists[ivp][iat] < rcut)
        {
          active_vp.push_back(ivp);
          batch_r2I.push_back(vpi_dists[ivp][iat]);
          batch_w.push_back(-w_eff[ivp]);
        }
      if (ref_inside)
      {
        batch_r2I.push_back(r_Ik_ref);
        batch_w.push_back(w_sum);
      }

      const int n_batch = static_cast<int>(batch_w.size());
      if (n_batch == 0)
        continue;

      if (ref_inside && !ref_row_ready)
      {
        refPS.getDistTableAA(ee_Table_ID_).evalRow(refPS, kel, ref_ee_dists, ref_ee_displs, 0, Nelec);
        ref_row_ready = true;
      }

      batch_r12.resize(n_batch);
      const int n_active = static_cast<int>(active_vp.size());
      const int ig       = Ions.getGroupID(iat);
      for (int jg = 0; jg < eGroups; ++jg)
      {
        const int fidx = FuncIndex(ig, jg, kg);
        if (fidx < 0 || elecs_inside(jg, iat).empty())
          continue;
        FT& func = *UniqueFunctors[fidx];
        for (int jind = 0; jind < elecs_inside(jg, iat).size(); jind++)
        {
          const int jel = elecs_inside(jg, iat)[jind];
          if (jel == kel)
            continue;
          const valT r_Ij = elecs_inside_dist(jg, iat)[jind];

          for (int q = 0; q < n_active; ++q)
            batch_r12[q] = vpe_dists[active_vp[q]][jel];
          if (ref_inside)
            batch_r12[n_active] = ref_ee_dists[jel];

          func.accumulateDerivValFixedR1(n_batch, batch_r12.data(), r_Ij, batch_r2I.data(), batch_w.data(),
                                         deriv_acc[fidx].data(), fixed_r1_work.data());
        }
      }
    }

    std::vector<ValueType> params_vp;
    for (size_t f = 0; f < nfuncs; ++f)
    {
      FT& func = *UniqueFunctors[f];
      if (!func.hasOptVariables())
        continue;
      const int nparams = func.getNumParameters();
      params_vp.resize(nparams);
      func.projectDerivatives(deriv_acc[f].data(), params_vp.data());
      const auto& fvars = func.getOptVariables();
      for (int ip = 0; ip < nparams; ++ip)
      {
        const int kk = fvars.where(ip);
        if (kk < 0)
          continue;
        dhpsioverpsi[kk] += params_vp[ip];
      }
    }
  }
}

template<class FT>
typename JeeIOrbitalSoA<FT>::GradType JeeIOrbitalSoA<FT>::evalGradSource(ParticleSet& P, ParticleSet& source, int isrc)
{
  constexpr valT cone(1);
  constexpr valT cminus(-1);

  const auto& ee_table = P.getDistTableAA(ee_Table_ID_);
  DistanceTable::DistRow ee_dist(Nelec);
  DistanceTable::DisplRow ee_displ(Nelec);

  TinyVector<RealType, 3> u3grad;
  const int iat = isrc;

  posT ion_deriv(0);
  const int ig = Ions.GroupID[iat];
  for (int jg = 0; jg < eGroups; ++jg)
    for (int jind = 0; jind < elecs_inside(jg, iat).size(); jind++)
    {
      const int jel       = elecs_inside(jg, iat)[jind];
      const valT r_Ij     = elecs_inside_dist(jg, iat)[jind];
      const posT disp_Ij  = cminus * elecs_inside_displ(jg, iat)[jind];
      const valT r_Ij_inv = cone / r_Ij;
      ee_table.evalRow(P, jel, ee_dist, ee_displ, 0, jel);

      for (int kg = 0; kg < eGroups; ++kg)
        for (int kind = 0; kind < elecs_inside(kg, iat).size(); kind++)
        {
          const FT& feeI(*F(ig, jg, kg));
          const int kel = elecs_inside(kg, iat)[kind];
          if (kel < jel)
          {
            const valT r_Ik     = elecs_inside_dist(kg, iat)[kind];
            const posT disp_Ik  = cminus * elecs_inside_displ(kg, iat)[kind];
            const valT r_Ik_inv = cone / r_Ik;

            const valT r_jk = ee_dist[kel];
            feeI.evaluateGrad(r_jk, r_Ij, r_Ik, u3grad);
            ion_deriv += u3grad[1] * disp_Ij * r_Ij_inv + u3grad[2] * disp_Ik * r_Ik_inv;
          }
        }
    }
  return ion_deriv;
}

template<class FT>
typename JeeIOrbitalSoA<FT>::GradType JeeIOrbitalSoA<FT>::evalGradSource(
    ParticleSet& P,
    ParticleSet& source,
    int isrc,
    TinyVector<ParticleSet::ParticleGradient, OHMMS_DIM>& grad_grad,
    TinyVector<ParticleSet::ParticleLaplacian, OHMMS_DIM>& lapl_grad)
{
  constexpr valT cone(1);
  constexpr valT cminus(-1);
  constexpr valT ctwo(2);
  constexpr valT lapfac = OHMMS_DIM - cone;

  const auto& ee_table = P.getDistTableAA(ee_Table_ID_);
  DistanceTable::DistRow ee_dist(Nelec);
  DistanceTable::DisplRow ee_displ(Nelec);

  TinyVector<RealType, 3> grad;
  Tensor<RealType, 3> hess;
  TinyVector<Tensor<RealType, 3>, 3> d3;

  TinyVector<RealType, 3> e1(1, 0, 0);
  TinyVector<RealType, 3> e2(0, 1, 0);
  TinyVector<RealType, 3> e3(0, 0, 1);

  TinyVector<TinyVector<RealType, 3>, 3> identmat(e1, e2, e3);

  const int iat = isrc;

  posT ion_deriv(0);
  const int ig = Ions.GroupID[iat];
  for (int jg = 0; jg < eGroups; ++jg)
    for (int jind = 0; jind < elecs_inside(jg, iat).size(); jind++)
    {
      const int jel           = elecs_inside(jg, iat)[jind];
      const valT r_Ij         = elecs_inside_dist(jg, iat)[jind];
      const posT disp_Ij      = cminus * elecs_inside_displ(jg, iat)[jind];
      const valT r_Ij_inv     = cone / r_Ij;
      const posT disp_Ij_unit = disp_Ij * r_Ij_inv;
      ee_table.evalRow(P, jel, ee_dist, ee_displ, 0, jel);

      for (int kg = 0; kg < eGroups; ++kg)
        for (int kind = 0; kind < elecs_inside(kg, iat).size(); kind++)
        {
          const FT& feeI(*F(ig, jg, kg));
          const int kel = elecs_inside(kg, iat)[kind];
          if (kel < jel)
          {
            const valT r_Ik         = elecs_inside_dist(kg, iat)[kind];
            const posT disp_Ik      = cminus * elecs_inside_displ(kg, iat)[kind];
            const valT r_Ik_inv     = cone / r_Ik;
            const posT disp_Ik_unit = disp_Ik * r_Ik_inv;

            const valT r_jk         = ee_dist[kel];
            const posT disp_jk      = ee_displ[kel];
            const valT r_jk_inv     = cone / r_jk;
            const posT disp_jk_unit = disp_jk * r_jk_inv;

            const valT dot_ujk_uIj = dot(disp_jk_unit, disp_Ij_unit);
            const valT dot_ujk_uIk = dot(disp_jk_unit, disp_Ik_unit);
            grad                   = 0.0;
            hess                   = 0.0;
            d3                     = 0.0;
            feeI.evaluate(r_jk, r_Ij, r_Ik, grad, hess, d3);
            ion_deriv += grad[1] * disp_Ij * r_Ij_inv + grad[2] * disp_Ik * r_Ik_inv;

            for (int idim = 0; idim < OHMMS_DIM; idim++)
            {
              const posT igrad_r_Ij_unit =
                  -(identmat[idim] * r_Ij_inv - disp_Ij * disp_Ij[idim] * r_Ij_inv * r_Ij_inv * r_Ij_inv);
              const posT igrad_r_Ik_unit =
                  -(identmat[idim] * r_Ik_inv - disp_Ik * disp_Ik[idim] * r_Ik_inv * r_Ik_inv * r_Ik_inv);
              const posT igrad_g0 = -(hess(0, 1) * disp_Ij_unit[idim] + hess(0, 2) * disp_Ik_unit[idim]);
              const posT igrad_g1 = -(hess(1, 1) * disp_Ij_unit[idim] + hess(1, 2) * disp_Ik_unit[idim]);
              const posT igrad_g2 = -(hess(1, 2) * disp_Ij_unit[idim] + hess(2, 2) * disp_Ik_unit[idim]);

              const posT igrad_h00 =
                  -(d3[0](0, 1) * disp_Ij[idim] * r_Ij_inv + d3[0](0, 2) * disp_Ik[idim] * r_Ik_inv);
              const posT igrad_h11 =
                  -(d3[1](1, 1) * disp_Ij[idim] * r_Ij_inv + d3[1](1, 2) * disp_Ik[idim] * r_Ik_inv);
              const posT igrad_h22 =
                  -(d3[1](2, 2) * disp_Ij[idim] * r_Ij_inv + d3[2](2, 2) * disp_Ik[idim] * r_Ik_inv);
              const posT igrad_h01 =
                  -(d3[0](1, 1) * disp_Ij[idim] * r_Ij_inv + d3[0](1, 2) * disp_Ik[idim] * r_Ik_inv);
              const posT igrad_h02 =
                  -(d3[0](1, 2) * disp_Ij[idim] * r_Ij_inv + d3[0](2, 2) * disp_Ik[idim] * r_Ik_inv);
              const posT igrad_dot_ujk_uIj = -(disp_jk_unit[idim] - dot_ujk_uIj * disp_Ij_unit) * r_Ij_inv;
              const posT igrad_dot_ujk_uIk = -(disp_jk_unit[idim] - dot_ujk_uIk * disp_Ik_unit) * r_Ik_inv;

              grad_grad[idim][jel] -= igrad_g1 * disp_Ij_unit + grad[1] * igrad_r_Ij_unit - igrad_g0 * disp_jk_unit;
              grad_grad[idim][kel] -= igrad_g2 * disp_Ik_unit + grad[2] * igrad_r_Ik_unit + igrad_g0 * disp_jk_unit;

              lapl_grad[idim][jel] -= igrad_h00[idim] + lapfac * igrad_g0[idim] * r_jk_inv -
                  ctwo * (igrad_h01[idim] * dot_ujk_uIj + hess(0, 1) * igrad_dot_ujk_uIj[idim]) + igrad_h11[idim] +
                  lapfac * (igrad_g1[idim] * r_Ij_inv - grad[1] * r_Ij_inv * r_Ij_inv * (-disp_Ij_unit[idim]));
              lapl_grad[idim][kel] -= igrad_h00[idim] + lapfac * igrad_g0[idim] * r_jk_inv +
                  ctwo * (igrad_h02[idim] * dot_ujk_uIk + hess(0, 2) * igrad_dot_ujk_uIk[idim]) + igrad_h22[idim] +
                  lapfac * (igrad_g2[idim] * r_Ik_inv - grad[2] * r_Ik_inv * r_Ik_inv * (-disp_Ik_unit[idim]));
            }
          }
        }
    }
  return ion_deriv;
}

template<class FT>
void JeeIOrbitalSoA<FT>::evaluateStrainDerivRatios(const VirtualParticleSet& VP,
                                                   const int mu,
                                                   const int nu,
                                                   std::vector<ValueType>& ratios,
                                                   std::vector<ValueType>& dratios)
{
  constexpr valT czero(0);
  constexpr valT cone(1);

  const auto& refPS = VP.getRefPS();
  const int refPtcl = VP.refPtcl;
  const int kg      = refPS.getGroupID(refPtcl);

  const auto& ee_ref_table = refPS.getDistTableAA(ee_Table_ID_);
  const auto& ei_ref_table = refPS.getDistTableAB(ei_Table_ID_);

  const auto& ee_vp_table = VP.getDistTableAB(ee_Table_ID_);
  const auto& ei_vp_table = VP.getDistTableAB(ei_Table_ID_);

  const int nVP = VP.getTotalNum();
  ratios.resize(nVP);
  dratios.resize(nVP);

  TinyVector<valT, 3> grad;

  // -------------------------------
  // Reference contribution S_ref and dS_ref
  // -------------------------------
  valT S_ref(czero);
  valT dS_ref(czero);

  const auto& ei_ref_dist  = ei_ref_table.getDistRow(refPtcl);
  const auto& ei_ref_displ = ei_ref_table.getDisplRow(refPtcl);

  ions_nearby_vp.clear();
  for (int iat = 0; iat < Nion; ++iat)
    if (ei_ref_dist[iat] < Ion_cutoff[iat])
      ions_nearby_vp.push_back(iat);

  if (!ions_nearby_vp.empty())
  {
    // distances and displacements (r_j - r_ref) from the reference electron to all electrons
    DistanceTable::DistRow ref_ee_dists(Nelec);
    DistanceTable::DisplRow ref_ee_displs(Nelec);
    ee_ref_table.evalRow(refPS, refPtcl, ref_ee_dists, ref_ee_displs, 0, Nelec);

    for (int iat : ions_nearby_vp)
    {
      const int ig        = Ions.GroupID[iat];
      const valT r_kI     = ei_ref_dist[iat];
      const posT disp_kI  = ei_ref_displ[iat];
      const valT dc       = disp_kI[mu] * disp_kI[nu] / r_kI;

      for (int jg = 0; jg < eGroups; ++jg)
      {
        const FT* fptr = F(ig, jg, kg);
        if (fptr == nullptr)
          continue;
        const FT& func = *fptr;
        for (int jind = 0; jind < elecs_inside(jg, iat).size(); ++jind)
        {
          const int jel = elecs_inside(jg, iat)[jind];
          if (jel == refPtcl)
            continue;

          const valT r_jI    = elecs_inside_dist(jg, iat)[jind];
          const posT disp_jI = elecs_inside_displ(jg, iat)[jind];
          const valT r_jk    = ref_ee_dists[jel];
          const posT disp_jk = ref_ee_displs[jel];

          const valT uval = func.evaluateGrad(r_jk, r_jI, r_kI, grad);
          S_ref -= uval;
          dS_ref -= grad[0] * disp_jk[mu] * disp_jk[nu] / r_jk + grad[1] * disp_jI[mu] * disp_jI[nu] / r_jI +
              grad[2] * dc;
        }
      }
    }
  }

  // -------------------------------
  // Virtual-point contributions
  // -------------------------------
  for (int ivp = 0; ivp < nVP; ++ivp)
  {
    valT S_q(czero);
    valT dS_q(czero);

    const auto& ei_vp_dist  = ei_vp_table.getDistRow(ivp);
    const auto& ei_vp_displ = ei_vp_table.getDisplRow(ivp);
    const auto& ee_vp_dist  = ee_vp_table.getDistRow(ivp);
    const auto& ee_vp_displ = ee_vp_table.getDisplRow(ivp);

    ions_nearby_vp.clear();
    for (int iat = 0; iat < Nion; ++iat)
      if (ei_vp_dist[iat] < Ion_cutoff[iat])
        ions_nearby_vp.push_back(iat);

    for (int iat : ions_nearby_vp)
    {
      const int ig       = Ions.GroupID[iat];
      const valT r_kI    = ei_vp_dist[iat];
      const posT disp_kI = ei_vp_displ[iat];
      const valT dc      = disp_kI[mu] * disp_kI[nu] / r_kI;

      for (int jg = 0; jg < eGroups; ++jg)
      {
        const FT* fptr = F(ig, jg, kg);
        if (fptr == nullptr)
          continue;
        const FT& func = *fptr;
        for (int jind = 0; jind < elecs_inside(jg, iat).size(); ++jind)
        {
          const int jel = elecs_inside(jg, iat)[jind];
          if (jel == refPtcl)
            continue;

          const valT r_jI    = elecs_inside_dist(jg, iat)[jind];
          const posT disp_jI = elecs_inside_displ(jg, iat)[jind];
          const valT r_jk    = ee_vp_dist[jel];
          const posT disp_jk = ee_vp_displ[jel];

          const valT uval = func.evaluateGrad(r_jk, r_jI, r_kI, grad);
          S_q -= uval;
          dS_q -= grad[0] * disp_jk[mu] * disp_jk[nu] / r_jk + grad[1] * disp_jI[mu] * disp_jI[nu] / r_jI +
              grad[2] * dc;
        }
      }
    }

    const valT ratio_val = std::exp(S_q - S_ref);
    ratios[ivp]          = ValueType(ratio_val);
    dratios[ivp]         = ValueType(ratio_val * (dS_q - dS_ref));
  }
}

template<class FT>
typename JeeIOrbitalSoA<FT>::ValueType JeeIOrbitalSoA<FT>::evalStrainGrad(const ParticleSet& P,
                                                                          const int mu,
                                                                          const int nu,
                                                                          ParticleSet::ParticleGradient& G,
                                                                          ParticleSet::ParticleLaplacian& L)
{
  constexpr valT czero(0);
  constexpr valT cone(1);
  constexpr valT cminus(-1);
  constexpr valT ctwo(2);
  constexpr valT lapfac = OHMMS_DIM - cone;

  const auto& eI_table = P.getDistTableAB(ei_Table_ID_);
  const auto& ee_table = P.getDistTableAA(ee_Table_ID_);
  DistanceTable::DistRow ee_dist_jel(Nelec);
  DistanceTable::DisplRow ee_displ_jel(Nelec);

  build_compact_list(P);

  TinyVector<valT, 3> grad;
  Tensor<valT, 3> hess;
  TinyVector<Tensor<valT, 3>, 3> d3;

  valT strain_grad = czero;

  for (int jg = 0; jg < eGroups; ++jg)
  {
    for (int jel = P.first(jg); jel < P.last(jg); ++jel)
    {
      if (jel == 0)
        continue;
      const auto& eI_dist  = eI_table.getDistRow(jel);
      const auto& eI_displ = eI_table.getDisplRow(jel);
      bool row_ready       = false;

      for (int iat = 0; iat < Nion; ++iat)
      {
        const valT r_jI = eI_dist[iat];
        if (r_jI >= Ion_cutoff[iat])
          continue;
        if (!row_ready)
        {
          // distances and displacements (r_k - r_j) from electron j to the electrons k < j
          ee_table.evalRow(P, jel, ee_dist_jel, ee_displ_jel, 0, jel);
          row_ready = true;
        }

        const int ig        = Ions.GroupID[iat];
        const posT disp_jI  = cminus * eI_displ[iat];
        const valT r_jI_inv = cone / r_jI;
        const posT u_jI     = disp_jI * r_jI_inv;
        const valT db       = disp_jI[mu] * disp_jI[nu] * r_jI_inv;
        posT duhat_jI       = -(db * r_jI_inv) * u_jI;
        duhat_jI[nu] += u_jI[mu];

        for (int kg = 0; kg < eGroups; ++kg)
        {
          const FT* fptr = F(ig, jg, kg);
          if (fptr == nullptr)
            continue;
          const FT& func = *fptr;

          for (int kind = 0; kind < elecs_inside(kg, iat).size(); ++kind)
          {
            const int kel = elecs_inside(kg, iat)[kind];
            if (kel >= jel)
              continue;

            const valT r_kI     = elecs_inside_dist(kg, iat)[kind];
            const posT disp_kI  = cminus * elecs_inside_displ(kg, iat)[kind];
            const valT r_kI_inv = cone / r_kI;
            const posT u_kI     = disp_kI * r_kI_inv;

            const valT r_jk     = ee_dist_jel[kel];
            const posT disp_jk  = ee_displ_jel[kel];
            const valT r_jk_inv = cone / r_jk;
            const posT u_jk     = disp_jk * r_jk_inv;

            const valT dot_ujk_uIj = dot(u_jk, u_jI);
            const valT dot_ujk_uIk = dot(u_jk, u_kI);

            func.evaluate(r_jk, r_jI, r_kI, grad, hess, d3);

            // Scalar strain derivative pieces: da, db, dc
            const valT da = disp_jk[mu] * disp_jk[nu] * r_jk_inv;
            const valT dc = disp_kI[mu] * disp_kI[nu] * r_kI_inv;

            // component contributes as S = -U
            strain_grad -= grad[0] * da + grad[1] * db + grad[2] * dc;

            // Strain derivatives of first radial derivatives
            const valT dUa = hess(0, 0) * da + hess(0, 1) * db + hess(0, 2) * dc;
            const valT dUb = hess(0, 1) * da + hess(1, 1) * db + hess(1, 2) * dc;
            const valT dUc = hess(0, 2) * da + hess(1, 2) * db + hess(2, 2) * dc;

            // Strain derivatives of unit vectors: d(u_lambda) = delta_{lambda,nu} u_mu - u_lambda * (d r / r)
            posT duhat_jk = -(da * r_jk_inv) * u_jk;
            duhat_jk[nu] += u_jk[mu];
            posT duhat_kI = -(dc * r_kI_inv) * u_kI;
            duhat_kI[nu] += u_kI[mu];

            // grad_j(U) = -U_a u_jk + U_b u_jI and grad_k(U) = +U_a u_jk + U_c u_kI; component log is -U
            G[jel] -= -dUa * u_jk - grad[0] * duhat_jk + dUb * u_jI + grad[1] * duhat_jI;
            G[kel] -= dUa * u_jk + grad[0] * duhat_jk + dUc * u_kI + grad[2] * duhat_kI;

            // Second derivative strain pieces
            const valT dUaa = d3[0](0, 0) * da + d3[0](0, 1) * db + d3[0](0, 2) * dc;
            const valT dUbb = d3[0](1, 1) * da + d3[1](1, 1) * db + d3[1](1, 2) * dc;
            const valT dUcc = d3[0](2, 2) * da + d3[1](2, 2) * db + d3[2](2, 2) * dc;
            const valT dUab = d3[0](0, 1) * da + d3[0](1, 1) * db + d3[0](1, 2) * dc;
            const valT dUac = d3[0](0, 2) * da + d3[0](1, 2) * db + d3[0](2, 2) * dc;

            // Derivatives of U_a/a, U_b/b, U_c/c
            const valT dUa_over_a = (dUa - grad[0] * da * r_jk_inv) * r_jk_inv;
            const valT dUb_over_b = (dUb - grad[1] * db * r_jI_inv) * r_jI_inv;
            const valT dUc_over_c = (dUc - grad[2] * dc * r_kI_inv) * r_kI_inv;

            // d(u_jk . u_jI) and d(u_jk . u_kI)
            const valT dalpha = dot(duhat_jk, u_jI) + dot(u_jk, duhat_jI);
            const valT dbeta  = dot(duhat_jk, u_kI) + dot(u_jk, duhat_kI);

            // Electron j and k Laplacian strain derivatives; component log is -U
            const valT dUaa_term = dUaa + lapfac * dUa_over_a;
            L[jel] -= dUaa_term - ctwo * (dUab * dot_ujk_uIj + hess(0, 1) * dalpha) + dUbb + lapfac * dUb_over_b;
            L[kel] -= dUaa_term + ctwo * (dUac * dot_ujk_uIk + hess(0, 2) * dbeta) + dUcc + lapfac * dUc_over_c;
          }
        }
      }
    }
  }

  return ValueType(strain_grad);
}

template class JeeIOrbitalSoA<PolynomialFunctor3D>;

} // namespace qmcplusplus

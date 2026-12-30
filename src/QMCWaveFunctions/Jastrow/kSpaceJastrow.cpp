//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2026 QMCPACK developers.
//
// File developed by: Ken Esler, kpesler@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Raymond Clay III, j.k.rofling@gmail.com, Lawrence Livermore National Laboratory
//                    Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Ken Esler, kpesler@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#include "kSpaceJastrow.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <type_traits>
#include "CPU/e2iphi.h"
#include "CPU/math.hpp"
#include "Particle/VirtualParticleSet.h"
#include "type_traits/ConvertToReal.h"

namespace qmcplusplus
{
namespace
{
#if OHMMS_DIM == 3
inline bool includeHalfSpace(int i, int j, int k)
{
  if (i > 0)
    return true;
  else if (i == 0)
  {
    if (j > 0)
      return true;
    else if ((j == 0) && (k > 0))
      return true;
  }
  return false;
}
#elif OHMMS_DIM == 2
inline bool includeHalfSpace(int i, int j)
{
  if (i > 0)
    return true;
  else if (i == 0)
  {
    if (j > 0)
      return true;
  }
  return false;
}
#endif
} // namespace

template<typename T>
kSpaceJastrow::OptCoefs<T>::OptCoefs(const std::string& id, const GVecSet& G_set)
    : OptimizableObject(id),
      symm_groups_(G_set.symm_groups),
      symm_coefs_(G_set.symm_groups.size()),
      unpacked_coefs_(G_set.Gvecs.size())
{
  for (size_t i = 0; i < symm_coefs_.size(); ++i)
  {
    if constexpr (std::is_same_v<T, ComplexType>)
    {
      std::stringstream name_real, name_imag;
      name_real << id << "_" << 2 * i;
      name_imag << id << "_" << 2 * i + 1;
      myVars.insert(name_real.str(), symm_coefs_[i].real(), true, optimize::LOGLINEAR_P);
      myVars.insert(name_imag.str(), symm_coefs_[i].imag(), true, optimize::LOGLINEAR_P);
    }
    else
    {
      std::stringstream name;
      name << id << "_" << i;
      myVars.insert(name.str(), symm_coefs_[i], true, optimize::LOGLINEAR_P);
    }
  }
}

template<typename T>
kSpaceJastrow::OptCoefs<T>::OptCoefs(const OptCoefs& old, const GVecSet& G_set)
    : OptimizableObject(old.getName()),
      symm_groups_(G_set.symm_groups),
      symm_coefs_(old.symm_coefs_),
      unpacked_coefs_(old.unpacked_coefs_)
{
  myVars = old.myVars;
}

template<typename T>
void kSpaceJastrow::OptCoefs<T>::unpack()
{
  for (size_t g = 0; g < symm_groups_.size(); ++g)
    for (int i = symm_groups_[g].first; i <= symm_groups_[g].second; ++i)
      unpacked_coefs_[i] = symm_coefs_[g];
}

template<typename T>
void kSpaceJastrow::OptCoefs<T>::setCoefficients(const std::vector<RealType>& coefs, const char* label)
{
  constexpr size_t stride = std::is_same_v<T, ComplexType> ? 2 : 1;
  const size_t expected   = stride * symm_coefs_.size();
  int kk                  = 0;
  if (coefs.size() != expected)
  {
    app_warning() << "Warning!  Wrong number of coefficients specified in "
                  << "kSpaceJastrow's " << label << " coefficients.\n"
                  << coefs.size() << " were specified.  Should have been " << expected << std::endl;
    for (size_t i = 0; i < symm_coefs_.size(); ++i)
    {
      symm_coefs_[i] = T();
      for (size_t s = 0; s < stride; ++s)
        myVars[kk++] = 0.0;
    }
  }
  else
  {
    for (size_t i = 0; i < symm_coefs_.size(); ++i)
    {
      if constexpr (std::is_same_v<T, ComplexType>)
      {
        symm_coefs_[i] = ComplexType(coefs[2 * i + 0], coefs[2 * i + 1]);
        myVars[kk++]   = coefs[2 * i + 0];
        myVars[kk++]   = coefs[2 * i + 1];
      }
      else
      {
        symm_coefs_[i] = coefs[i];
        myVars[kk++]   = coefs[i];
      }
    }
  }
  unpack();
}

template<typename T>
void kSpaceJastrow::OptCoefs<T>::resetParametersExclusive(const OptVariables& active)
{
  for (size_t i = 0; i < symm_coefs_.size(); ++i)
  {
    if constexpr (std::is_same_v<T, ComplexType>)
    {
      const int idx_r = static_cast<int>(2 * i);
      const int loc_r = myVars.where(idx_r);
      if (loc_r >= 0)
      {
        myVars[idx_r]  = active[loc_r];
        symm_coefs_[i] = ComplexType(std::real(myVars[idx_r]), symm_coefs_[i].imag());
      }
      const int idx_i = idx_r + 1;
      const int loc_i = myVars.where(idx_i);
      if (loc_i >= 0)
      {
        myVars[idx_i]  = active[loc_i];
        symm_coefs_[i] = ComplexType(symm_coefs_[i].real(), std::real(myVars[idx_i]));
      }
    }
    else
    {
      const int idx = static_cast<int>(i);
      const int loc = myVars.where(idx);
      if (loc >= 0)
      {
        myVars[idx]    = active[loc];
        symm_coefs_[i] = std::real(myVars[idx]);
      }
    }
  }
  unpack();
}

template<typename T>
bool kSpaceJastrow::OptCoefs<T>::hasActiveVars() const
{
  for (int k = 0; k < myVars.size(); ++k)
    if (myVars.where(k) >= 0)
      return true;
  return false;
}

kSpaceJastrow::FullPrecPos kSpaceJastrow::computeGvecFullPrec(const ParticleSet& ions, const GIndex& idx)
{
  const auto& Gv = ions.getLattice().Gv;
  FullPrecPos vec_G(0.0);
  for (int d = 0; d < OHMMS_DIM; ++d)
    for (int idim = 0; idim < OHMMS_DIM; ++idim)
      vec_G[idim] += static_cast<FullPrecRealType>(idx[d]) * static_cast<FullPrecRealType>(Gv[d][idim]);
  vec_G *= static_cast<FullPrecRealType>(2.0 * M_PI);
  return vec_G;
}

void kSpaceJastrow::structureFactor(const ParticleSet& ions,
                                    int num_ion_species,
                                    const FullPrecPos& vec_G,
                                    std::vector<FullPrecComplex>& rho_G)
{
  for (int i = 0; i < num_ion_species; i++)
    rho_G[i] = FullPrecComplex();
  for (int iat = 0; iat < ions.getTotalNum(); iat++)
  {
    FullPrecPos r;
    for (int idim = 0; idim < OHMMS_DIM; ++idim)
      r[idim] = static_cast<FullPrecRealType>(ions.R[iat][idim]);
    const FullPrecRealType phase = dot(r, vec_G);
    const int id                 = ions.GroupID[iat];
    rho_G[id] += FullPrecComplex(std::cos(phase), std::sin(phase));
  }
}

kSpaceJastrow::GVecSet kSpaceJastrow::buildGvecSet(const ParticleSet& ions,
                                                   RealType kc,
                                                   SymmetryType symm,
                                                   bool use_struct_fact)
{
  GVecSet result;
  if (kc <= RealType(0))
    return result;

  int num_ion_species = 0;
  for (int iat = 0; iat < ions.getTotalNum(); iat++)
    num_ion_species = std::max(num_ion_species, ions.GroupID[iat] + 1);

  const FullPrecRealType kc_dp  = static_cast<FullPrecRealType>(kc);
  const FullPrecRealType kc2_dp = kc_dp * kc_dp;
  int max_index[OHMMS_DIM];
  for (int i = 0; i < OHMMS_DIM; i++)
  {
    FullPrecPos a_dp;
    for (int idim = 0; idim < OHMMS_DIM; ++idim)
      a_dp[idim] = static_cast<FullPrecRealType>(ions.getLattice().a(i)[idim]);
    max_index[i] = 2 + static_cast<int>(std::floor(std::sqrt(dot(a_dp, a_dp)) * kc_dp / (2.0 * M_PI)));
  }

  std::vector<FullPrecComplex> rho_G(num_ion_species);
#if OHMMS_DIM == 3
  for (int i = 0; i <= max_index[0]; i++)
    for (int j = -max_index[1]; j <= max_index[1]; j++)
      for (int k = -max_index[2]; k <= max_index[2]; k++)
      {
        // Omit half the G-vectors because of time-reversal symmetry
        if (includeHalfSpace(i, j, k))
        {
          const GIndex idx(i, j, k);
          const FullPrecPos vec_G_dp = computeGvecFullPrec(ions, idx);
          if (dot(vec_G_dp, vec_G_dp) <= kc2_dp)
          {
            bool include_Gvec = !use_struct_fact;
            if (use_struct_fact)
            {
              structureFactor(ions, num_ion_species, vec_G_dp, rho_G);
              for (int sp = 0; sp < num_ion_species; sp++)
                include_Gvec = include_Gvec || (std::norm(rho_G[sp]) > 1.0e-12);
            }
            if (include_Gvec)
            {
              result.Gvecs.push_back(PosType(vec_G_dp));
              result.Gvec_indices.push_back(idx);
              result.max_idx[0] = std::max(result.max_idx[0], std::abs(i));
              result.max_idx[1] = std::max(result.max_idx[1], std::abs(j));
              result.max_idx[2] = std::max(result.max_idx[2], std::abs(k));
            }
          }
        }
      }
#elif OHMMS_DIM == 2
  for (int i = 0; i <= max_index[0]; i++)
    for (int j = -max_index[1]; j <= max_index[1]; j++)
    {
      // Omit half the G-vectors because of time-reversal symmetry
      if (includeHalfSpace(i, j))
      {
        const GIndex idx(i, j);
        const FullPrecPos vec_G_dp = computeGvecFullPrec(ions, idx);
        if (dot(vec_G_dp, vec_G_dp) <= kc2_dp)
        {
          bool include_Gvec = !use_struct_fact;
          if (use_struct_fact)
          {
            structureFactor(ions, num_ion_species, vec_G_dp, rho_G);
            for (int sp = 0; sp < num_ion_species; sp++)
              include_Gvec = include_Gvec || (std::norm(rho_G[sp]) > 1.0e-12);
          }
          if (include_Gvec)
          {
            result.Gvecs.push_back(PosType(vec_G_dp));
            result.Gvec_indices.push_back(idx);
            result.max_idx[0] = std::max(result.max_idx[0], std::abs(i));
            result.max_idx[1] = std::max(result.max_idx[1], std::abs(j));
          }
        }
      }
    }
#endif

  const size_t n_G = result.Gvecs.size();
  if (n_G == 0)
    return result;

  if (symm == CRYSTAL)
  {
    // Precompute |G|^2 and ionic structure-factor signatures in double precision once in O(N_G * N_I)
    struct GEntry
    {
      PosType vec_G;
      GIndex idx;
      FullPrecRealType G2;
      std::vector<FullPrecRealType> SG;
    };
    const size_t num_pairs =
        (num_ion_species > 1) ? static_cast<size_t>(num_ion_species * (num_ion_species - 1) / 2) : 0;
    std::vector<GEntry> entries(n_G);
    for (size_t m = 0; m < n_G; ++m)
    {
      const FullPrecPos vec_G_dp = computeGvecFullPrec(ions, result.Gvec_indices[m]);
      entries[m].vec_G           = result.Gvecs[m];
      entries[m].idx             = result.Gvec_indices[m];
      entries[m].G2              = dot(vec_G_dp, vec_G_dp);
      if (num_pairs > 0)
      {
        entries[m].SG.reserve(num_pairs);
        structureFactor(ions, num_ion_species, vec_G_dp, rho_G);
        for (int i = 0; i < num_ion_species; ++i)
          for (int j = i + 1; j < num_ion_species; ++j)
            entries[m].SG.push_back(std::real(rho_G[i] * std::conj(rho_G[j])));
      }
    }
    const auto entryLess = [](const GEntry& a, const GEntry& b) {
      if (std::abs(a.G2 - b.G2) > 1.0e-8)
        return a.G2 < b.G2;
      for (size_t p = 0; p < a.SG.size(); ++p)
        if (std::abs(a.SG[p] - b.SG[p]) > 1.0e-8)
          return a.SG[p] < b.SG[p];
      return false;
    };
    std::sort(entries.begin(), entries.end(), entryLess);
    for (size_t m = 0; m < n_G; ++m)
    {
      result.Gvecs[m]        = entries[m].vec_G;
      result.Gvec_indices[m] = entries[m].idx;
    }
    std::pair<int, int> group{0, 0};
    for (int i = 1; i < static_cast<int>(n_G); i++)
      if (!entryLess(entries[i], entries[i - 1]) && !entryLess(entries[i - 1], entries[i]))
        group.second = i;
      else
      {
        result.symm_groups.push_back(group);
        group = {i, i};
      }
    result.symm_groups.push_back(group);
  }
  else if (symm == ISOTROPIC)
  {
    struct GEntry
    {
      PosType vec_G;
      GIndex idx;
      FullPrecRealType G2;
    };
    std::vector<GEntry> entries(n_G);
    for (size_t m = 0; m < n_G; ++m)
    {
      const FullPrecPos vec_G_dp = computeGvecFullPrec(ions, result.Gvec_indices[m]);
      entries[m]                 = {result.Gvecs[m], result.Gvec_indices[m], dot(vec_G_dp, vec_G_dp)};
    }
    std::sort(entries.begin(), entries.end(), [](const GEntry& a, const GEntry& b) { return a.G2 < b.G2; });
    for (size_t m = 0; m < n_G; ++m)
    {
      result.Gvecs[m]        = entries[m].vec_G;
      result.Gvec_indices[m] = entries[m].idx;
    }
    FullPrecRealType cur_mag2 = entries[0].G2;
    std::pair<int, int> group{0, 0};
    for (size_t i = 1; i < n_G; i++)
    {
      const FullPrecRealType mag2 = entries[i].G2;
      if (std::abs(mag2 - cur_mag2) < 1.0e-10)
        group.second = static_cast<int>(i);
      else
      {
        result.symm_groups.push_back(group);
        group    = {static_cast<int>(i), static_cast<int>(i)};
        cur_mag2 = mag2;
      }
    }
    result.symm_groups.push_back(group);
  }
  else if (symm == NOSYMM)
  {
    result.symm_groups.resize(n_G);
    for (size_t i = 0; i < n_G; i++)
      result.symm_groups[i] = {static_cast<int>(i), static_cast<int>(i)};
  }

  app_log() << "Using a total of " << n_G << " G-vectors in " << result.symm_groups.size() << " symmetry groups.\n";
  app_log() << "kSpace coefficient groups:\n";
  for (size_t i = 0; i < result.symm_groups.size(); i++)
  {
    app_log() << "  Group " << i << ":\n";
    for (int j = result.symm_groups[i].first; j <= result.symm_groups[i].second; j++)
      app_log() << "    " << result.Gvecs[j] << "    " << std::sqrt(dot(result.Gvecs[j], result.Gvecs[j]))
                << std::endl;
  }
  return result;
}

std::vector<int> kSpaceJastrow::buildVarMap(const GVecSet& G_set, int stride)
{
  std::vector<int> var_map(G_set.Gvecs.size());
  int var_idx = 0;
  for (const auto& [first_idx, last_idx] : G_set.symm_groups)
  {
    for (int i = first_idx; i <= last_idx; ++i)
      var_map[i] = var_idx;
    var_idx += stride;
  }
  return var_map;
}

void kSpaceJastrow::resizePhaseTables()
{
  for (int d = 0; d < OHMMS_DIM; ++d)
  {
    const int max_m = std::max(one_body_G_.max_idx[d], two_body_G_.max_idx[d]);
    phase_1d_[d].resize(max_m + 1);
    e2iphi_1d_[d].resize(2 * max_m + 1);
  }
}

void kSpaceJastrow::evalPhases(const PosType& r, const GVecSet& G_set, std::vector<ComplexType>& e2iGr)
{
  const size_t n_G = G_set.Gvec_indices.size();
  if (n_G == 0)
    return;

  const auto& Gv = ions_.getLattice().Gv;
  ComplexType* z_center[OHMMS_DIM];
  for (int d = 0; d < OHMMS_DIM; ++d)
  {
    const int max_m      = G_set.max_idx[d];
    const RealType theta = static_cast<RealType>(2.0 * M_PI) * dot(Gv[d], r);
    RealType* phi        = phase_1d_[d].data();
    for (int n = 0; n <= max_m; ++n)
      phi[n] = static_cast<RealType>(n) * theta;
    ComplexType* z0 = e2iphi_1d_[d].data() + max_m;
    eval_e2iphi(max_m + 1, phi, z0);
    for (int n = 1; n <= max_m; ++n)
      z0[-n] = qmcplusplus::conj(z0[n]);
    z_center[d] = z0;
  }

#if OHMMS_DIM == 3
  const ComplexType* z0 = z_center[0];
  const ComplexType* z1 = z_center[1];
  const ComplexType* z2 = z_center[2];
  for (size_t i = 0; i < n_G; ++i)
  {
    const auto& idx = G_set.Gvec_indices[i];
    e2iGr[i]        = z0[idx[0]] * z1[idx[1]] * z2[idx[2]];
  }
#elif OHMMS_DIM == 2
  const ComplexType* z0 = z_center[0];
  const ComplexType* z1 = z_center[1];
  for (size_t i = 0; i < n_G; ++i)
  {
    const auto& idx = G_set.Gvec_indices[i];
    e2iGr[i]        = z0[idx[0]] * z1[idx[1]];
  }
#endif
}

kSpaceJastrow::kSpaceJastrow(const ParticleSet& ions,
                             ParticleSet& elecs,
                             SymmetryType one_body_symm,
                             RealType one_body_cutoff,
                             std::string one_body_id,
                             SymmetryType two_body_symm,
                             RealType two_body_cutoff,
                             std::string two_body_id)
    : WaveFunctionComponent(elecs.getName()),
      ions_(ions),
      prefactor_(static_cast<RealType>(1.0 / elecs.getLattice().Volume)),
      one_body_G_(buildGvecSet(ions, one_body_cutoff, one_body_symm, true)),
      two_body_G_(buildGvecSet(ions, two_body_cutoff, two_body_symm, false)),
      one_body_var_map_(buildVarMap(one_body_G_, 2)),
      two_body_var_map_(buildVarMap(two_body_G_, 1)),
      one_body_opt_(one_body_id.empty() ? "cG1" : one_body_id, one_body_G_),
      two_body_opt_(two_body_id.empty() ? "cG2" : two_body_id, two_body_G_),
      two_body_rhoG_(two_body_G_.Gvecs.size()),
      one_body_uat_(elecs.getTotalNum(), RealType(0)),
      one_body_e2iGr_(one_body_G_.Gvecs.size()),
      one_body_e2iGr_old_(one_body_G_.Gvecs.size()),
      two_body_e2iGr_new_(two_body_G_.Gvecs.size()),
      two_body_e2iGr_old_(two_body_G_.Gvecs.size())
{
  resizePhaseTables();
}

kSpaceJastrow::kSpaceJastrow(const kSpaceJastrow& old)
    : WaveFunctionComponent(old.my_name_),
      ions_(old.ions_),
      prefactor_(old.prefactor_),
      one_body_G_(old.one_body_G_),
      two_body_G_(old.two_body_G_),
      one_body_var_map_(old.one_body_var_map_),
      two_body_var_map_(old.two_body_var_map_),
      one_body_opt_(old.one_body_opt_, one_body_G_),
      two_body_opt_(old.two_body_opt_, two_body_G_),
      two_body_rhoG_(old.two_body_rhoG_),
      one_body_uat_(old.one_body_uat_),
      one_body_e2iGr_(old.one_body_e2iGr_.size()),
      one_body_e2iGr_old_(old.one_body_e2iGr_old_.size()),
      two_body_e2iGr_new_(old.two_body_e2iGr_new_.size()),
      two_body_e2iGr_old_(old.two_body_e2iGr_old_.size())
{
  resizePhaseTables();
}

void kSpaceJastrow::setCoefficients(std::vector<RealType>& one_body_coefs, std::vector<RealType>& two_body_coefs)
{
  one_body_opt_.setCoefficients(one_body_coefs, "one-body");
  two_body_opt_.setCoefficients(two_body_coefs, "two-body");
}

void kSpaceJastrow::extractOptimizableObjectRefs(UniqueOptObjRefs& opt_obj_refs)
{
  if (!one_body_G_.Gvecs.empty())
    opt_obj_refs.push_back(one_body_opt_);
  if (!two_body_G_.Gvecs.empty())
    opt_obj_refs.push_back(two_body_opt_);
}

void kSpaceJastrow::checkOutVariables(const OptVariables& active)
{
  one_body_opt_.checkOutVariables(active);
  two_body_opt_.checkOutVariables(active);
}

///////////////////////////////////////////////////////////////
//                  Evaluation functions                     //
///////////////////////////////////////////////////////////////

kSpaceJastrow::LogValue kSpaceJastrow::evaluateLog(const ParticleSet& P, LogGL& log_gl)
{
  const int n_elec   = P.getTotalNum();
  const size_t n_two = two_body_G_.Gvecs.size();
  for (size_t i = 0; i < n_two; i++)
    two_body_rhoG_[i] = ComplexType();
  for (int iat = 0; iat < n_elec; iat++)
  {
    evalPhases(P.R[iat], two_body_G_, two_body_e2iGr_new_);
    for (size_t iG = 0; iG < n_two; iG++)
      two_body_rhoG_[iG] += two_body_e2iGr_new_[iG];
  }
  return evaluateGL(P, log_gl, false);
}

kSpaceJastrow::LogValue kSpaceJastrow::evaluateGL(const ParticleSet& P, LogGL& log_gl, bool fromscratch)
{
  if (fromscratch)
    return evaluateLog(P, log_gl);

  auto& G = log_gl.G;
  auto& L = log_gl.L;

  RealType j1(0), j2(0);
  const int n_elec           = P.getTotalNum();
  const size_t n_one         = one_body_G_.Gvecs.size();
  const size_t n_two         = two_body_G_.Gvecs.size();
  const auto& one_body_coefs = one_body_opt_.coefs();
  const auto& two_body_coefs = two_body_opt_.coefs();
  const ComplexType eye(0, 1);

  for (size_t i = 0; i < n_two; i++)
    j2 += two_body_coefs[i] * norm(two_body_rhoG_[i]);
  j2 *= prefactor_;

  for (int iat = 0; iat < n_elec; iat++)
  {
    RealType j1_iat(0);
    GradType g_iat(0);
    RealType l_iat(0);
    evalPhases(P.R[iat], one_body_G_, one_body_e2iGr_);
    for (size_t i = 0; i < n_one; i++)
    {
      const ComplexType z = one_body_coefs[i] * qmcplusplus::conj(one_body_e2iGr_[i]);
      j1_iat += real(z);
      g_iat += -real(z * eye) * one_body_G_.Gvecs[i];
      l_iat += -dot(one_body_G_.Gvecs[i], one_body_G_.Gvecs[i]) * real(z);
    }
    j1_iat *= prefactor_;
    one_body_uat_[iat] = j1_iat;
    j1 += j1_iat;

    evalPhases(P.R[iat], two_body_G_, two_body_e2iGr_new_);
    for (size_t i = 0; i < n_two; i++)
    {
      const PosType& vec_G = two_body_G_.Gvecs[i];
      const ComplexType z  = two_body_e2iGr_new_[i];
      const RealType c2    = RealType(2) * two_body_coefs[i];
      g_iat += -c2 * vec_G * imag(qmcplusplus::conj(two_body_rhoG_[i]) * z);
      l_iat += c2 * dot(vec_G, vec_G) * (-real(z * qmcplusplus::conj(two_body_rhoG_[i])) + RealType(1));
    }
    G[iat] += prefactor_ * g_iat;
    L[iat] += prefactor_ * l_iat;
  }
  log_value_ = j1 + j2;
  return log_value_;
}


kSpaceJastrow::GradType kSpaceJastrow::evalGrad(ParticleSet& P, int iat)
{
  kSpaceJastrow::GradType grad(0);
  const ComplexType eye(0, 1);
  const PosType& r(P.R[iat]);
  const size_t n_one         = one_body_G_.Gvecs.size();
  const auto& one_body_coefs = one_body_opt_.coefs();
  evalPhases(r, one_body_G_, one_body_e2iGr_);
  for (size_t i = 0; i < n_one; i++)
  {
    const ComplexType z = one_body_coefs[i] * qmcplusplus::conj(one_body_e2iGr_[i]);
    grad += -real(z * eye) * one_body_G_.Gvecs[i];
  }
  // Do two-body part using the maintained two_body_rhoG_
  const size_t n_two         = two_body_G_.Gvecs.size();
  const auto& two_body_coefs = two_body_opt_.coefs();
  evalPhases(r, two_body_G_, two_body_e2iGr_new_);
  for (size_t i = 0; i < n_two; i++)
  {
    const PosType& vec_G = two_body_G_.Gvecs[i];
    const ComplexType z  = two_body_e2iGr_new_[i];
    grad += -RealType(2) * vec_G * two_body_coefs[i] * imag(qmcplusplus::conj(two_body_rhoG_[i]) * z);
  }
  return prefactor_ * grad;
}

kSpaceJastrow::PsiValue kSpaceJastrow::ratioGrad(ParticleSet& P, int iat, GradType& grad_iat)
{
  const ComplexType eye(0, 1);
  RealType j1_new(0), dj2(0);
  GradType grad(0);
  const RealType j1_old = one_body_uat_[iat];
  const PosType &r_new(P.getActivePos()), &r_old(P.R[iat]);
  // Compute one-body contribution
  const size_t n_one         = one_body_G_.Gvecs.size();
  const auto& one_body_coefs = one_body_opt_.coefs();
  evalPhases(r_new, one_body_G_, one_body_e2iGr_);
  for (size_t i = 0; i < n_one; i++)
  {
    const ComplexType z = one_body_coefs[i] * qmcplusplus::conj(one_body_e2iGr_[i]);
    j1_new += real(z);
    grad += -real(z * eye) * one_body_G_.Gvecs[i];
  }
  // Do two-body part in a single fused pass using delta |rho_G|^2 = |de|^2 + 2 Re(conj(rho_G) * de)
  const size_t n_two         = two_body_G_.Gvecs.size();
  const auto& two_body_coefs = two_body_opt_.coefs();
  evalPhases(r_old, two_body_G_, two_body_e2iGr_old_);
  evalPhases(r_new, two_body_G_, two_body_e2iGr_new_);
  for (size_t i = 0; i < n_two; i++)
  {
    const ComplexType rho_old = two_body_rhoG_[i];
    const ComplexType de      = two_body_e2iGr_new_[i] - two_body_e2iGr_old_[i];
    const ComplexType rho_new = rho_old + de;
    const RealType c          = two_body_coefs[i];
    dj2 += c * (std::norm(de) + RealType(2) * std::real(qmcplusplus::conj(rho_old) * de));
    grad += -RealType(2) * c * two_body_G_.Gvecs[i] * imag(qmcplusplus::conj(rho_new) * two_body_e2iGr_new_[i]);
  }
  j1_new *= prefactor_;
  dj2 *= prefactor_;
  grad_iat += prefactor_ * grad;
  pending_j1_new_    = j1_new;
  pending_log_ratio_ = (j1_new - j1_old) + dj2;
  return std::exp(static_cast<PsiValue>(pending_log_ratio_));
}

kSpaceJastrow::PsiValue kSpaceJastrow::ratio(ParticleSet& P, int iat)
{
  RealType j1_new(0), dj2(0);
  const RealType j1_old = one_body_uat_[iat];
  const PosType &r_new(P.getActivePos()), &r_old(P.R[iat]);
  // Compute one-body contribution
  const size_t n_one         = one_body_G_.Gvecs.size();
  const auto& one_body_coefs = one_body_opt_.coefs();
  evalPhases(r_new, one_body_G_, one_body_e2iGr_);
  for (size_t i = 0; i < n_one; i++)
    j1_new += real(one_body_coefs[i] * qmcplusplus::conj(one_body_e2iGr_[i]));
  // Do two-body part using delta |rho_G|^2 = |de|^2 + 2 Re(conj(rho_G) * de)
  const size_t n_two         = two_body_G_.Gvecs.size();
  const auto& two_body_coefs = two_body_opt_.coefs();
  evalPhases(r_old, two_body_G_, two_body_e2iGr_old_);
  evalPhases(r_new, two_body_G_, two_body_e2iGr_new_);
  for (size_t i = 0; i < n_two; i++)
  {
    const ComplexType de = two_body_e2iGr_new_[i] - two_body_e2iGr_old_[i];
    dj2 += two_body_coefs[i] * (std::norm(de) + RealType(2) * std::real(qmcplusplus::conj(two_body_rhoG_[i]) * de));
  }
  j1_new *= prefactor_;
  dj2 *= prefactor_;
  pending_j1_new_    = j1_new;
  pending_log_ratio_ = (j1_new - j1_old) + dj2;
  return std::exp(static_cast<PsiValue>(pending_log_ratio_));
}

void kSpaceJastrow::evaluateRatios(const VirtualParticleSet& VP, std::vector<kSpaceJastrow::ValueType>& ratios)
{
  const int ref_ptcl         = VP.refPtcl;
  const RealType j1_old      = one_body_uat_[ref_ptcl];
  const size_t n_one         = one_body_G_.Gvecs.size();
  const size_t n_two         = two_body_G_.Gvecs.size();
  const auto& one_body_coefs = one_body_opt_.coefs();
  const auto& two_body_coefs = two_body_opt_.coefs();

  // Compute old two-body phases once for the reference electron
  evalPhases(VP.getRefPS().R[ref_ptcl], two_body_G_, two_body_e2iGr_old_);

  for (size_t k = 0; k < ratios.size(); ++k)
  {
    const PosType& r_new = VP.R[k];
    RealType j1_new(0);
    evalPhases(r_new, one_body_G_, one_body_e2iGr_);
    for (size_t i = 0; i < n_one; ++i)
      j1_new += real(one_body_coefs[i] * qmcplusplus::conj(one_body_e2iGr_[i]));

    RealType dj2(0);
    evalPhases(r_new, two_body_G_, two_body_e2iGr_new_);
    for (size_t i = 0; i < n_two; ++i)
    {
      const ComplexType de = two_body_e2iGr_new_[i] - two_body_e2iGr_old_[i];
      dj2 += two_body_coefs[i] * (std::norm(de) + RealType(2) * std::real(qmcplusplus::conj(two_body_rhoG_[i]) * de));
    }
    ratios[k] = std::exp((prefactor_ * (j1_new + dj2)) - j1_old);
  }
}

void kSpaceJastrow::evaluateWeightedDerivRatios(const VirtualParticleSet& VP,
                                                const OptVariables& /*optvars*/,
                                                const std::vector<ValueType>& weights,
                                                const std::vector<ValueType>& comp_ratios,
                                                Vector<ValueType>& dhpsioverpsi)
{
  // Active variable indices are pre-resolved by checkOutVariables(optvars), matching
  // evaluateDerivatives/evaluateDerivativesWF. Precondition: two_body_rhoG_ is synchronized
  // with VP.getRefPS() (e.g., via evaluateLog, acceptMove, or copyFromBuffer), matching evaluateRatios.
  const size_t nt = VP.getTotalNum();
  assert(weights.size() == nt);
  assert(comp_ratios.size() == nt);
  if (nt == 0)
    return;

  const bool do_one = one_body_opt_.hasActiveVars();
  const bool do_two = two_body_opt_.hasActiveVars();
  if (!do_one && !do_two)
    return;

  const int ref_ptcl   = VP.refPtcl;
  const PosType& r_old = VP.getRefPS().R[ref_ptcl];

  if (do_one)
  {
    const ComplexType eye(0, 1);
    const size_t n_one = one_body_G_.Gvecs.size();
    evalPhases(r_old, one_body_G_, one_body_e2iGr_old_);
    for (size_t q = 0; q < nt; ++q)
    {
      const ValueType wq = weights[q] * comp_ratios[q];
      evalPhases(VP.R[q], one_body_G_, one_body_e2iGr_);
      for (size_t i = 0; i < n_one; ++i)
      {
        const int v    = one_body_var_map_[i];
        const int kk_r = one_body_opt_.varIndex(v);
        const int kk_i = one_body_opt_.varIndex(v + 1);
        if (kk_r >= 0 || kk_i >= 0)
        {
          const ComplexType dz = qmcplusplus::conj(one_body_e2iGr_[i] - one_body_e2iGr_old_[i]);
          if (kk_r >= 0)
            dhpsioverpsi[kk_r] += wq * ValueType(prefactor_ * real(dz));
          if (kk_i >= 0)
            dhpsioverpsi[kk_i] += wq * ValueType(prefactor_ * real(eye * dz));
        }
      }
    }
  }

  if (do_two)
  {
    const size_t n_two = two_body_G_.Gvecs.size();
    evalPhases(r_old, two_body_G_, two_body_e2iGr_old_);
    for (size_t q = 0; q < nt; ++q)
    {
      const ValueType wq = weights[q] * comp_ratios[q];
      evalPhases(VP.R[q], two_body_G_, two_body_e2iGr_new_);
      for (size_t i = 0; i < n_two; ++i)
      {
        const int kk = two_body_opt_.varIndex(two_body_var_map_[i]);
        if (kk >= 0)
        {
          const ComplexType de = two_body_e2iGr_new_[i] - two_body_e2iGr_old_[i];
          const RealType dj2   = std::norm(de) + RealType(2) * std::real(qmcplusplus::conj(two_body_rhoG_[i]) * de);
          dhpsioverpsi[kk] += wq * ValueType(prefactor_ * dj2);
        }
      }
    }
  }
}

void kSpaceJastrow::evaluateRatiosAlltoOne(ParticleSet& P, std::vector<kSpaceJastrow::ValueType>& ratios)
{
  RealType j1_new(0);
  const PosType& r_new(P.getActivePos());
  // Compute one-body contribution
  const size_t n_one         = one_body_G_.Gvecs.size();
  const auto& one_body_coefs = one_body_opt_.coefs();
  evalPhases(r_new, one_body_G_, one_body_e2iGr_);
  for (size_t i = 0; i < n_one; i++)
    j1_new += real(one_body_coefs[i] * qmcplusplus::conj(one_body_e2iGr_[i]));
  j1_new *= prefactor_;
  // Do two-body part
  const size_t n_two         = two_body_G_.Gvecs.size();
  const auto& two_body_coefs = two_body_opt_.coefs();
  evalPhases(r_new, two_body_G_, two_body_e2iGr_new_);
  const int n_elec = P.getTotalNum();
  for (int n = 0; n < n_elec; n++)
  {
    RealType dj2(0);
    const RealType j1_old = one_body_uat_[n];
    const PosType& r_old(P.R[n]);
    evalPhases(r_old, two_body_G_, two_body_e2iGr_old_);
    for (size_t i = 0; i < n_two; i++)
    {
      const ComplexType de = two_body_e2iGr_new_[i] - two_body_e2iGr_old_[i];
      dj2 += two_body_coefs[i] * (std::norm(de) + RealType(2) * std::real(qmcplusplus::conj(two_body_rhoG_[i]) * de));
    }
    ratios[n] = std::exp((j1_new - j1_old) + prefactor_ * dj2);
  }
}


void kSpaceJastrow::restore(int iat)
{
  pending_log_ratio_ = 0;
  pending_j1_new_    = 0;
}

void kSpaceJastrow::acceptMove(ParticleSet& P, int iat, bool safe_to_delay)
{
  for (size_t i = 0; i < two_body_e2iGr_new_.size(); i++)
    two_body_rhoG_[i] += two_body_e2iGr_new_[i] - two_body_e2iGr_old_[i];
  one_body_uat_[iat] = pending_j1_new_;
  log_value_ += pending_log_ratio_;
}

void kSpaceJastrow::registerData(ParticleSet& P, WFBufferType& buf)
{
  if (Bytes_in_WFBuffer == 0)
  {
    Bytes_in_WFBuffer = buf.current();
    buf.add(two_body_rhoG_.data(), two_body_rhoG_.data() + two_body_rhoG_.size());
    buf.add(one_body_uat_.data(), one_body_uat_.data() + one_body_uat_.size());
    Bytes_in_WFBuffer = buf.current() - Bytes_in_WFBuffer;
  }
  else
  {
    buf.forward(Bytes_in_WFBuffer);
  }
}

kSpaceJastrow::LogValue kSpaceJastrow::updateBuffer(ParticleSet& P, LogGL& log_gl, WFBufferType& buf, bool fromscratch)
{
  log_value_ = evaluateGL(P, log_gl, fromscratch);
  buf.put(two_body_rhoG_.data(), two_body_rhoG_.data() + two_body_rhoG_.size());
  buf.put(one_body_uat_.data(), one_body_uat_.data() + one_body_uat_.size());
  return log_value_;
}

void kSpaceJastrow::copyFromBuffer(ParticleSet& P, WFBufferType& buf)
{
  buf.get(two_body_rhoG_.data(), two_body_rhoG_.data() + two_body_rhoG_.size());
  buf.get(one_body_uat_.data(), one_body_uat_.data() + one_body_uat_.size());
}

std::unique_ptr<WaveFunctionComponent> kSpaceJastrow::makeClone(ParticleSet& tqp) const
{
  return std::unique_ptr<WaveFunctionComponent>(new kSpaceJastrow(*this));
}

void kSpaceJastrow::evaluateDerivativesWF(ParticleSet& P, const OptVariables& active, Vector<ValueType>& dlogpsi)
{
  const int n_elec = P.getTotalNum();

  if (one_body_opt_.hasActiveVars())
  {
    const ComplexType eye(0, 1);
    const size_t n_one = one_body_G_.Gvecs.size();
    for (int iat = 0; iat < n_elec; iat++)
    {
      evalPhases(P.R[iat], one_body_G_, one_body_e2iGr_);
      for (size_t i = 0; i < n_one; i++)
      {
        const int v    = one_body_var_map_[i];
        const int kk_r = one_body_opt_.varIndex(v);
        const int kk_i = one_body_opt_.varIndex(v + 1);
        if (kk_r >= 0 || kk_i >= 0)
        {
          const ComplexType z = qmcplusplus::conj(one_body_e2iGr_[i]);
          if (kk_r >= 0)
            dlogpsi[kk_r] += ValueType(prefactor_ * real(z));
          if (kk_i >= 0)
            dlogpsi[kk_i] += ValueType(prefactor_ * real(eye * z));
        }
      }
    }
  }

  if (two_body_opt_.hasActiveVars())
  {
    const size_t n_two = two_body_G_.Gvecs.size();
    for (size_t i = 0; i < n_two; i++)
      two_body_rhoG_[i] = ComplexType();
    for (int iat = 0; iat < n_elec; iat++)
    {
      evalPhases(P.R[iat], two_body_G_, two_body_e2iGr_new_);
      for (size_t iG = 0; iG < n_two; iG++)
        two_body_rhoG_[iG] += two_body_e2iGr_new_[iG];
    }
    for (size_t i = 0; i < n_two; i++)
    {
      const int kk = two_body_opt_.varIndex(two_body_var_map_[i]);
      if (kk >= 0)
        dlogpsi[kk] += ValueType(prefactor_ * norm(two_body_rhoG_[i]));
    }
  }
}

void kSpaceJastrow::evaluateDerivatives(ParticleSet& P,
                                        const LogGL& log_gl,
                                        const OptVariables& active,
                                        Vector<ValueType>& dlogpsi,
                                        Vector<ValueType>& dhpsioverpsi)
{
  const int n_elec = P.getTotalNum();
  RealType tmp_dot;

  if (one_body_opt_.hasActiveVars())
  {
    const ComplexType eye(0, 1);
    const size_t n_one = one_body_G_.Gvecs.size();
    for (int iat = 0; iat < n_elec; iat++)
    {
      evalPhases(P.R[iat], one_body_G_, one_body_e2iGr_);
      for (size_t i = 0; i < n_one; i++)
      {
        const int v    = one_body_var_map_[i];
        const int kk_r = one_body_opt_.varIndex(v);
        const int kk_i = one_body_opt_.varIndex(v + 1);
        if (kk_r >= 0 || kk_i >= 0)
        {
          const ComplexType z = qmcplusplus::conj(one_body_e2iGr_[i]);
          convertToReal(dot(log_gl.G[iat], one_body_G_.Gvecs[i]), tmp_dot);
          const RealType g2_half = RealType(0.5) * prefactor_ * dot(one_body_G_.Gvecs[i], one_body_G_.Gvecs[i]);
          if (kk_r >= 0)
          {
            // Real part of coeff
            dlogpsi[kk_r] += ValueType(prefactor_ * real(z));
            dhpsioverpsi[kk_r] += ValueType(g2_half * real(z) + prefactor_ * real(z * eye) * tmp_dot);
          }
          if (kk_i >= 0)
          {
            // Imaginary part of coeff
            dlogpsi[kk_i] += ValueType(prefactor_ * real(eye * z));
            dhpsioverpsi[kk_i] += ValueType(g2_half * real(eye * z) - prefactor_ * real(z) * tmp_dot);
          }
        }
      }
    }
  }

  if (two_body_opt_.hasActiveVars())
  {
    const size_t n_two = two_body_G_.Gvecs.size();
    for (size_t i = 0; i < n_two; i++)
      two_body_rhoG_[i] = ComplexType();
    for (int iat = 0; iat < n_elec; iat++)
    {
      evalPhases(P.R[iat], two_body_G_, two_body_e2iGr_new_);
      for (size_t iG = 0; iG < n_two; iG++)
        two_body_rhoG_[iG] += two_body_e2iGr_new_[iG];
    }
    for (size_t i = 0; i < n_two; i++)
    {
      const int kk = two_body_opt_.varIndex(two_body_var_map_[i]);
      if (kk >= 0)
      {
        const RealType rho_norm = norm(two_body_rhoG_[i]);
        dlogpsi[kk] += ValueType(prefactor_ * rho_norm);
        // Hoist the two-body Laplacian sum: sum_i (-Re(e^{i G.r_i} conj(rho_G)) + 1) = N - |rho_G|^2
        dhpsioverpsi[kk] -=
            ValueType(prefactor_ * dot(two_body_G_.Gvecs[i], two_body_G_.Gvecs[i]) * (RealType(n_elec) - rho_norm));
      }
    }
    for (int iat = 0; iat < n_elec; iat++)
    {
      evalPhases(P.R[iat], two_body_G_, two_body_e2iGr_new_);
      for (size_t i = 0; i < n_two; i++)
      {
        const int kk = two_body_opt_.varIndex(two_body_var_map_[i]);
        if (kk >= 0)
        {
          convertToReal(dot(log_gl.G[iat], two_body_G_.Gvecs[i]), tmp_dot);
          dhpsioverpsi[kk] += ValueType(prefactor_ * RealType(2) * tmp_dot *
                                        imag(qmcplusplus::conj(two_body_rhoG_[i]) * two_body_e2iGr_new_[i]));
        }
      }
    }
  }
}

void kSpaceJastrow::printOneBody(std::ostream& os)
{
  const auto& coefs = one_body_opt_.coefs();
  for (size_t i = 0; i < coefs.size(); i++)
  {
    const PosType Gvec      = one_body_G_.Gvecs[i];
    const ComplexType coeff = coefs[i];
    os << std::fixed << std::setprecision(6) << std::setw(12) << Gvec[0] << std::setw(12) << Gvec[1] << std::setw(12)
       << Gvec[2] << std::setw(24) << coeff.real() << std::setw(24) << coeff.imag() << std::endl;
  }
}

void kSpaceJastrow::printTwoBody(std::ostream& os)
{
  const auto& coefs = two_body_opt_.coefs();
  for (size_t i = 0; i < coefs.size(); i++)
  {
    const PosType Gvec      = two_body_G_.Gvecs[i];
    const ComplexType coeff = coefs[i];
    os << std::fixed << std::setprecision(6) << std::setw(12) << Gvec[0] << std::setw(12) << Gvec[1] << std::setw(12)
       << Gvec[2] << std::setw(24) << coeff.real() << std::setw(24) << coeff.imag() << std::endl;
  }
}

} // namespace qmcplusplus

//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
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
#include "CPU/e2iphi.h"
#include "CPU/math.hpp"
#include "Particle/VirtualParticleSet.h"
#include "type_traits/ConvertToReal.h"

namespace qmcplusplus
{
kSpaceJastrow::FullPrecPos kSpaceJastrow::computeGvecFullPrec(const GIndex& idx) const
{
  const auto& Gv = ions_.getLattice().Gv;
  FullPrecPos vec_G(0.0);
  for (int d = 0; d < OHMMS_DIM; ++d)
    for (int idim = 0; idim < OHMMS_DIM; ++idim)
      vec_G[idim] += static_cast<FullPrecRealType>(idx[d]) * static_cast<FullPrecRealType>(Gv[d][idim]);
  vec_G *= static_cast<FullPrecRealType>(2.0 * M_PI);
  return vec_G;
}

void kSpaceJastrow::structureFactor(const FullPrecPos& vec_G, std::vector<FullPrecComplex>& rho_G) const
{
  for (int i = 0; i < num_ion_species_; i++)
    rho_G[i] = FullPrecComplex();
  for (int iat = 0; iat < ions_.getTotalNum(); iat++)
  {
    FullPrecPos r;
    for (int idim = 0; idim < OHMMS_DIM; ++idim)
      r[idim] = static_cast<FullPrecRealType>(ions_.R[iat][idim]);
    const FullPrecRealType phase = dot(r, vec_G);
    const int id                 = ions_.GroupID[iat];
    rho_G[id] += FullPrecComplex(std::cos(phase), std::sin(phase));
  }
}

namespace
{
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
} // namespace

void kSpaceJastrow::setupGvecs(RealType kc,
                               std::vector<PosType>& Gvecs,
                               std::vector<GIndex>& Gvec_indices,
                               GIndex& max_idx,
                               bool use_struct_fact)
{
  Gvecs.clear();
  Gvec_indices.clear();
  max_idx = GIndex(0);
  const FullPrecRealType kc_dp  = static_cast<FullPrecRealType>(kc);
  const FullPrecRealType kc2_dp = kc_dp * kc_dp;
  int max_index[OHMMS_DIM];
  for (int i = 0; i < OHMMS_DIM; i++)
  {
    FullPrecPos a_dp;
    for (int idim = 0; idim < OHMMS_DIM; ++idim)
      a_dp[idim] = static_cast<FullPrecRealType>(ions_.getLattice().a(i)[idim]);
    max_index[i] = 2 + static_cast<int>(std::floor(std::sqrt(dot(a_dp, a_dp)) * kc_dp / (2.0 * M_PI)));
  }
  std::vector<FullPrecComplex> rho_G(num_ion_species_);
#if OHMMS_DIM == 3
  for (int i = 0; i <= max_index[0]; i++)
    for (int j = -max_index[1]; j <= max_index[1]; j++)
      for (int k = -max_index[2]; k <= max_index[2]; k++)
      {
        // Omit half the G-vectors because of time-reversal symmetry
        if (includeHalfSpace(i, j, k))
        {
          const GIndex idx(i, j, k);
          const FullPrecPos vec_G_dp = computeGvecFullPrec(idx);
          if (dot(vec_G_dp, vec_G_dp) <= kc2_dp)
          {
            bool include_Gvec = !use_struct_fact;
            if (use_struct_fact)
            {
              structureFactor(vec_G_dp, rho_G);
              for (int sp = 0; sp < num_ion_species_; sp++)
                include_Gvec = include_Gvec || (std::norm(rho_G[sp]) > 1.0e-12);
            }
            if (include_Gvec)
            {
              Gvecs.push_back(PosType(vec_G_dp));
              Gvec_indices.push_back(idx);
              max_idx[0] = std::max(max_idx[0], std::abs(i));
              max_idx[1] = std::max(max_idx[1], std::abs(j));
              max_idx[2] = std::max(max_idx[2], std::abs(k));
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
        const FullPrecPos vec_G_dp = computeGvecFullPrec(idx);
        if (dot(vec_G_dp, vec_G_dp) <= kc2_dp)
        {
          bool include_Gvec = !use_struct_fact;
          if (use_struct_fact)
          {
            structureFactor(vec_G_dp, rho_G);
            for (int sp = 0; sp < num_ion_species_; sp++)
              include_Gvec = include_Gvec || (std::norm(rho_G[sp]) > 1.0e-12);
          }
          if (include_Gvec)
          {
            Gvecs.push_back(PosType(vec_G_dp));
            Gvec_indices.push_back(idx);
            max_idx[0] = std::max(max_idx[0], std::abs(i));
            max_idx[1] = std::max(max_idx[1], std::abs(j));
          }
        }
      }
    }
#endif
}

void kSpaceJastrow::resizePhaseTables()
{
  for (int d = 0; d < OHMMS_DIM; ++d)
  {
    const int max_m = std::max(one_body_max_idx_[d], two_body_max_idx_[d]);
    phase_1d_[d].resize(max_m + 1);
    e2iphi_1d_[d].resize(2 * max_m + 1);
  }
}

void kSpaceJastrow::evalPhases(const PosType& r,
                               const std::vector<GIndex>& Gvec_indices,
                               const GIndex& max_idx,
                               std::vector<ComplexType>& e2iGr)
{
  const size_t n_G = Gvec_indices.size();
  if (n_G == 0)
    return;

  const auto& Gv = ions_.getLattice().Gv;
  ComplexType* z_center[OHMMS_DIM];
  for (int d = 0; d < OHMMS_DIM; ++d)
  {
    const int max_m      = max_idx[d];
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
    const auto& idx = Gvec_indices[i];
    e2iGr[i]        = z0[idx[0]] * z1[idx[1]] * z2[idx[2]];
  }
#elif OHMMS_DIM == 2
  const ComplexType* z0 = z_center[0];
  const ComplexType* z1 = z_center[1];
  for (size_t i = 0; i < n_G; ++i)
  {
    const auto& idx = Gvec_indices[i];
    e2iGr[i]        = z0[idx[0]] * z1[idx[1]];
  }
#endif
}

template<typename T>
void kSpaceJastrow::sortGvecs(std::vector<PosType>& Gvecs,
                              std::vector<GIndex>& Gvec_indices,
                              std::vector<kSpaceCoef<T>>& coefs,
                              SymmetryType symm)
{
  if (Gvecs.empty())
    return;
  if (symm == CRYSTAL)
  {
    // Precompute |G|^2 and ionic structure-factor signatures in double precision once in O(N_G * N_I)
    // instead of recomputing structureFactor inside std::sort.
    struct GEntry
    {
      PosType vec_G;
      GIndex idx;
      FullPrecRealType G2;
      std::vector<FullPrecRealType> SG;
    };
    const size_t n_G = Gvecs.size();
    const size_t num_pairs =
        (num_ion_species_ > 1) ? static_cast<size_t>(num_ion_species_ * (num_ion_species_ - 1) / 2) : 0;
    std::vector<GEntry> entries(n_G);
    std::vector<FullPrecComplex> rho_G(num_ion_species_);
    for (size_t m = 0; m < n_G; ++m)
    {
      const FullPrecPos vec_G_dp = computeGvecFullPrec(Gvec_indices[m]);
      entries[m].vec_G           = Gvecs[m];
      entries[m].idx             = Gvec_indices[m];
      entries[m].G2              = dot(vec_G_dp, vec_G_dp);
      if (num_pairs > 0)
      {
        entries[m].SG.reserve(num_pairs);
        structureFactor(vec_G_dp, rho_G);
        for (int i = 0; i < num_ion_species_; ++i)
          for (int j = i + 1; j < num_ion_species_; ++j)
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
      Gvecs[m]        = entries[m].vec_G;
      Gvec_indices[m] = entries[m].idx;
    }
    // Group adjacent equivalent G-vectors using the precomputed double-precision signatures
    kSpaceCoef<T> coef;
    coef.c_G         = T();
    coef.first_index = coef.last_index = 0;
    for (int i = 1; i < static_cast<int>(n_G); i++)
      if (!entryLess(entries[i], entries[i - 1]) && !entryLess(entries[i - 1], entries[i]))
        coef.last_index = i;
      else
      {
        coefs.push_back(coef);
        coef.first_index = coef.last_index = i;
      }
    coefs.push_back(coef);
  }
  else if (symm == ISOTROPIC)
  {
    struct GEntry
    {
      PosType vec_G;
      GIndex idx;
      FullPrecRealType G2;
    };
    const size_t n_G = Gvecs.size();
    std::vector<GEntry> entries(n_G);
    for (size_t m = 0; m < n_G; ++m)
    {
      const FullPrecPos vec_G_dp = computeGvecFullPrec(Gvec_indices[m]);
      entries[m]                 = {Gvecs[m], Gvec_indices[m], dot(vec_G_dp, vec_G_dp)};
    }
    std::sort(entries.begin(), entries.end(), [](const GEntry& a, const GEntry& b) { return a.G2 < b.G2; });
    for (size_t m = 0; m < n_G; ++m)
    {
      Gvecs[m]        = entries[m].vec_G;
      Gvec_indices[m] = entries[m].idx;
    }
    FullPrecRealType cur_mag2 = entries[0].G2;
    kSpaceCoef<T> coef;
    coef.c_G         = T();
    coef.first_index = coef.last_index = 0;
    for (size_t i = 1; i < n_G; i++)
    {
      const FullPrecRealType mag2 = entries[i].G2;
      if (std::abs(mag2 - cur_mag2) < 1.0e-10)
        coef.last_index = static_cast<int>(i);
      else
      {
        coefs.push_back(coef);
        coef.first_index = coef.last_index = static_cast<int>(i);
        cur_mag2                           = mag2;
      }
    }
    coefs.push_back(coef);
  }
  else if (symm == NOSYMM)
  {
    coefs.resize(Gvecs.size());
    for (size_t i = 0; i < Gvecs.size(); i++)
    {
      coefs[i].c_G         = T();
      coefs[i].first_index = coefs[i].last_index = static_cast<int>(i);
    }
  }
  app_log() << "Using a total of " << Gvecs.size() << " G-vectors in " << coefs.size() << " symmetry groups.\n";
  app_log() << "kSpace coefficient groups:\n";
  for (size_t i = 0; i < coefs.size(); i++)
  {
    app_log() << "  Group " << i << ":\n";
    for (int j = coefs[i].first_index; j <= coefs[i].last_index; j++)
      app_log() << "    " << Gvecs[j] << "    " << std::sqrt(dot(Gvecs[j], Gvecs[j])) << std::endl;
  }
}

kSpaceJastrow::kSpaceJastrow(const ParticleSet& ions,
                             ParticleSet& elecs,
                             SymmetryType one_body_symm,
                             RealType one_body_cutoff,
                             std::string one_body_id,
                             bool one_body_spin,
                             SymmetryType two_body_symm,
                             RealType two_body_cutoff,
                             std::string two_body_id,
                             bool two_body_spin)
    : WaveFunctionComponent(elecs.getName()),
      OptimizableObject("kspace_" + elecs.getName()),
      num_elecs_(elecs.getTotalNum()),
      num_ion_species_(0),
      one_body_max_idx_(0),
      two_body_max_idx_(0),
      ions_(ions),
      one_body_id_(std::move(one_body_id)),
      two_body_id_(std::move(two_body_id)),
      prefactor_(static_cast<RealType>(1.0 / elecs.getLattice().Volume))
{
  for (int iat = 0; iat < ions.getTotalNum(); iat++)
    num_ion_species_ = std::max(num_ion_species_, ions.GroupID[iat] + 1);
  if (one_body_cutoff > 0.0)
  {
    setupGvecs(one_body_cutoff, one_body_Gvecs_, one_body_Gvec_indices_, one_body_max_idx_, true);
    sortGvecs(one_body_Gvecs_, one_body_Gvec_indices_, one_body_symm_coefs_, one_body_symm);
    for (size_t i = 0; i < one_body_symm_coefs_.size(); i++)
    {
      std::stringstream name_real, name_imag;
      name_real << one_body_id_ << "_" << 2 * i;
      name_imag << one_body_id_ << "_" << 2 * i + 1;
      myVars.insert(name_real.str(), one_body_symm_coefs_[i].c_G.real(), true, optimize::LOGLINEAR_P);
      myVars.insert(name_imag.str(), one_body_symm_coefs_[i].c_G.imag(), true, optimize::LOGLINEAR_P);
    }
  }
  if (two_body_cutoff > 0.0)
  {
    setupGvecs(two_body_cutoff, two_body_Gvecs_, two_body_Gvec_indices_, two_body_max_idx_, false);
    sortGvecs(two_body_Gvecs_, two_body_Gvec_indices_, two_body_symm_coefs_, two_body_symm);
    for (size_t i = 0; i < two_body_symm_coefs_.size(); i++)
    {
      std::stringstream name;
      name << two_body_id_ << "_" << i;
      myVars.insert(name.str(), two_body_symm_coefs_[i].c_G, true, optimize::LOGLINEAR_P);
    }
  }
  if (one_body_spin)
    app_log() << "One-body k-space Jastrow is spin-dependent.\n";
  if (two_body_spin)
    app_log() << "Two-body k-space Jastrow is spin-dependent.\n";

  // Resize all buffers
  const size_t n_one = one_body_Gvecs_.size();
  one_body_coefs_.resize(n_one);
  one_body_e2iGr_.resize(n_one);
  one_body_uat_.resize(num_elecs_, RealType(0));
  const size_t n_two = two_body_Gvecs_.size();
  two_body_coefs_.resize(n_two);
  two_body_rhoG_.resize(n_two);
  two_body_e2iGr_new_.resize(n_two);
  two_body_e2iGr_old_.resize(n_two);
  resizePhaseTables();
}

void kSpaceJastrow::setCoefficients(std::vector<RealType>& one_body_coefs, std::vector<RealType>& two_body_coefs)
{
  int kk(0);
  if (one_body_coefs.size() != 2 * one_body_symm_coefs_.size())
  {
    app_warning() << "Warning!  Wrong number of coefficients specified in "
                  << "kSpaceJastrow's one-body coefficients.\n"
                  << one_body_coefs.size() << " were specified.  Should have been " << 2 * one_body_symm_coefs_.size()
                  << std::endl;
    for (size_t i = 0; i < one_body_symm_coefs_.size(); i++)
    {
      one_body_symm_coefs_[i].c_G = ComplexType();
      myVars[kk++]                = 0.0;
      myVars[kk++]                = 0.0;
      one_body_symm_coefs_[i].set(one_body_coefs_);
    }
  }
  else
  {
    for (size_t i = 0; i < one_body_symm_coefs_.size(); i++)
    {
      one_body_symm_coefs_[i].c_G = ComplexType(one_body_coefs[2 * i + 0], one_body_coefs[2 * i + 1]);
      myVars[kk++]                = one_body_coefs[2 * i + 0];
      myVars[kk++]                = one_body_coefs[2 * i + 1];
      one_body_symm_coefs_[i].set(one_body_coefs_);
    }
  }
  if (two_body_coefs.size() != two_body_symm_coefs_.size())
  {
    app_warning() << "Warning!  Wrong number of coefficients specified in "
                  << "kSpaceJastrow's two-body coefficients.\n"
                  << two_body_coefs.size() << " were specified.  Should have been " << two_body_symm_coefs_.size()
                  << std::endl;
    for (size_t i = 0; i < two_body_symm_coefs_.size(); i++)
    {
      two_body_symm_coefs_[i].c_G = 0.0;
      myVars[kk++]                = 0.0;
      two_body_symm_coefs_[i].set(two_body_coefs_);
    }
  }
  else
  {
    for (size_t i = 0; i < two_body_symm_coefs_.size(); i++)
    {
      two_body_symm_coefs_[i].c_G = two_body_coefs[i];
      myVars[kk++]                = two_body_coefs[i];
      two_body_symm_coefs_[i].set(two_body_coefs_);
    }
  }
}

///////////////////////////////////////////////////////////////
//                  Evaluation functions                     //
///////////////////////////////////////////////////////////////

kSpaceJastrow::LogValue kSpaceJastrow::evaluateLog(const ParticleSet& P,
                                                   ParticleSet::ParticleGradient& G,
                                                   ParticleSet::ParticleLaplacian& L)
{
  const int n_elec   = P.getTotalNum();
  const size_t n_two = two_body_Gvecs_.size();
  for (size_t i = 0; i < n_two; i++)
    two_body_rhoG_[i] = ComplexType();
  for (int iat = 0; iat < n_elec; iat++)
  {
    evalPhases(P.R[iat], two_body_Gvec_indices_, two_body_max_idx_, two_body_e2iGr_new_);
    for (size_t iG = 0; iG < n_two; iG++)
      two_body_rhoG_[iG] += two_body_e2iGr_new_[iG];
  }
  return evaluateGL(P, G, L, false);
}

kSpaceJastrow::LogValue kSpaceJastrow::evaluateGL(const ParticleSet& P,
                                                  ParticleSet::ParticleGradient& G,
                                                  ParticleSet::ParticleLaplacian& L,
                                                  bool fromscratch)
{
  if (fromscratch)
    return evaluateLog(P, G, L);

  RealType j1(0.0), j2(0.0);
  const int n_elec   = P.getTotalNum();
  const size_t n_one = one_body_Gvecs_.size();
  const size_t n_two = two_body_Gvecs_.size();
  const ComplexType eye(0.0, 1.0);

  for (size_t i = 0; i < n_two; i++)
    j2 += two_body_coefs_[i] * norm(two_body_rhoG_[i]);
  j2 *= prefactor_;

  for (int iat = 0; iat < n_elec; iat++)
  {
    RealType j1_iat(0);
    GradType g_iat(0);
    RealType l_iat(0);
    evalPhases(P.R[iat], one_body_Gvec_indices_, one_body_max_idx_, one_body_e2iGr_);
    for (size_t i = 0; i < n_one; i++)
    {
      const ComplexType z = one_body_coefs_[i] * qmcplusplus::conj(one_body_e2iGr_[i]);
      j1_iat += real(z);
      g_iat += -real(z * eye) * one_body_Gvecs_[i];
      l_iat += -dot(one_body_Gvecs_[i], one_body_Gvecs_[i]) * real(z);
    }
    j1_iat *= prefactor_;
    one_body_uat_[iat] = j1_iat;
    j1 += j1_iat;

    evalPhases(P.R[iat], two_body_Gvec_indices_, two_body_max_idx_, two_body_e2iGr_new_);
    for (size_t i = 0; i < n_two; i++)
    {
      const PosType& vec_G = two_body_Gvecs_[i];
      const ComplexType z  = two_body_e2iGr_new_[i];
      const RealType c2    = RealType(2) * two_body_coefs_[i];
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
  const size_t n_one = one_body_Gvecs_.size();
  evalPhases(r, one_body_Gvec_indices_, one_body_max_idx_, one_body_e2iGr_);
  for (size_t i = 0; i < n_one; i++)
  {
    const ComplexType z = one_body_coefs_[i] * qmcplusplus::conj(one_body_e2iGr_[i]);
    grad += -real(z * eye) * one_body_Gvecs_[i];
  }
  // Do two-body part using the maintained two_body_rhoG_
  const size_t n_two = two_body_Gvecs_.size();
  evalPhases(r, two_body_Gvec_indices_, two_body_max_idx_, two_body_e2iGr_new_);
  for (size_t i = 0; i < n_two; i++)
  {
    const PosType& vec_G = two_body_Gvecs_[i];
    const ComplexType z  = two_body_e2iGr_new_[i];
    grad += -RealType(2) * vec_G * two_body_coefs_[i] * imag(qmcplusplus::conj(two_body_rhoG_[i]) * z);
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
  const size_t n_one = one_body_Gvecs_.size();
  evalPhases(r_new, one_body_Gvec_indices_, one_body_max_idx_, one_body_e2iGr_);
  for (size_t i = 0; i < n_one; i++)
  {
    const ComplexType z = one_body_coefs_[i] * qmcplusplus::conj(one_body_e2iGr_[i]);
    j1_new += real(z);
    grad += -real(z * eye) * one_body_Gvecs_[i];
  }
  // Do two-body part in a single fused pass using delta |rho_G|^2 = |de|^2 + 2 Re(conj(rho_G) * de)
  const size_t n_two = two_body_Gvecs_.size();
  evalPhases(r_old, two_body_Gvec_indices_, two_body_max_idx_, two_body_e2iGr_old_);
  evalPhases(r_new, two_body_Gvec_indices_, two_body_max_idx_, two_body_e2iGr_new_);
  for (size_t i = 0; i < n_two; i++)
  {
    const ComplexType rho_old = two_body_rhoG_[i];
    const ComplexType de      = two_body_e2iGr_new_[i] - two_body_e2iGr_old_[i];
    const ComplexType rho_new = rho_old + de;
    const RealType c          = two_body_coefs_[i];
    dj2 += c * (std::norm(de) + RealType(2) * std::real(qmcplusplus::conj(rho_old) * de));
    grad += -RealType(2) * c * two_body_Gvecs_[i] * imag(qmcplusplus::conj(rho_new) * two_body_e2iGr_new_[i]);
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
  const size_t n_one = one_body_Gvecs_.size();
  evalPhases(r_new, one_body_Gvec_indices_, one_body_max_idx_, one_body_e2iGr_);
  for (size_t i = 0; i < n_one; i++)
    j1_new += real(one_body_coefs_[i] * qmcplusplus::conj(one_body_e2iGr_[i]));
  // Do two-body part using delta |rho_G|^2 = |de|^2 + 2 Re(conj(rho_G) * de)
  const size_t n_two = two_body_Gvecs_.size();
  evalPhases(r_old, two_body_Gvec_indices_, two_body_max_idx_, two_body_e2iGr_old_);
  evalPhases(r_new, two_body_Gvec_indices_, two_body_max_idx_, two_body_e2iGr_new_);
  for (size_t i = 0; i < n_two; i++)
  {
    const ComplexType de = two_body_e2iGr_new_[i] - two_body_e2iGr_old_[i];
    dj2 += two_body_coefs_[i] * (std::norm(de) + RealType(2) * std::real(qmcplusplus::conj(two_body_rhoG_[i]) * de));
  }
  j1_new *= prefactor_;
  dj2 *= prefactor_;
  pending_j1_new_    = j1_new;
  pending_log_ratio_ = (j1_new - j1_old) + dj2;
  return std::exp(static_cast<PsiValue>(pending_log_ratio_));
}

void kSpaceJastrow::evaluateRatios(const VirtualParticleSet& VP, std::vector<kSpaceJastrow::ValueType>& ratios)
{
  const int ref_ptcl    = VP.refPtcl;
  const RealType j1_old = one_body_uat_[ref_ptcl];
  const size_t n_one    = one_body_Gvecs_.size();
  const size_t n_two    = two_body_Gvecs_.size();

  // Compute old two-body phases once for the reference electron
  evalPhases(VP.getRefPS().R[ref_ptcl], two_body_Gvec_indices_, two_body_max_idx_, two_body_e2iGr_old_);

  for (size_t k = 0; k < ratios.size(); ++k)
  {
    const PosType& r_new = VP.R[k];
    RealType j1_new(0);
    evalPhases(r_new, one_body_Gvec_indices_, one_body_max_idx_, one_body_e2iGr_);
    for (size_t i = 0; i < n_one; ++i)
      j1_new += real(one_body_coefs_[i] * qmcplusplus::conj(one_body_e2iGr_[i]));

    RealType dj2(0);
    evalPhases(r_new, two_body_Gvec_indices_, two_body_max_idx_, two_body_e2iGr_new_);
    for (size_t i = 0; i < n_two; ++i)
    {
      const ComplexType de = two_body_e2iGr_new_[i] - two_body_e2iGr_old_[i];
      dj2 += two_body_coefs_[i] * (std::norm(de) + RealType(2) * std::real(qmcplusplus::conj(two_body_rhoG_[i]) * de));
    }
    ratios[k] = std::exp((prefactor_ * (j1_new + dj2)) - j1_old);
  }
}

void kSpaceJastrow::evaluateRatiosAlltoOne(ParticleSet& P, std::vector<kSpaceJastrow::ValueType>& ratios)
{
  RealType j1_new(0);
  const PosType& r_new(P.getActivePos());
  // Compute one-body contribution
  const size_t n_one = one_body_Gvecs_.size();
  evalPhases(r_new, one_body_Gvec_indices_, one_body_max_idx_, one_body_e2iGr_);
  for (size_t i = 0; i < n_one; i++)
    j1_new += real(one_body_coefs_[i] * qmcplusplus::conj(one_body_e2iGr_[i]));
  j1_new *= prefactor_;
  // Do two-body part
  const size_t n_two = two_body_Gvecs_.size();
  evalPhases(r_new, two_body_Gvec_indices_, two_body_max_idx_, two_body_e2iGr_new_);
  const int n_elec = P.getTotalNum();
  for (int n = 0; n < n_elec; n++)
  {
    RealType dj2(0);
    const RealType j1_old = one_body_uat_[n];
    const PosType& r_old(P.R[n]);
    evalPhases(r_old, two_body_Gvec_indices_, two_body_max_idx_, two_body_e2iGr_old_);
    for (size_t i = 0; i < n_two; i++)
    {
      const ComplexType de = two_body_e2iGr_new_[i] - two_body_e2iGr_old_[i];
      dj2 += two_body_coefs_[i] * (std::norm(de) + RealType(2) * std::real(qmcplusplus::conj(two_body_rhoG_[i]) * de));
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

kSpaceJastrow::LogValue kSpaceJastrow::updateBuffer(ParticleSet& P, WFBufferType& buf, bool fromscratch)
{
  log_value_ = evaluateGL(P, P.G, P.L, fromscratch);
  buf.put(two_body_rhoG_.data(), two_body_rhoG_.data() + two_body_rhoG_.size());
  buf.put(one_body_uat_.data(), one_body_uat_.data() + one_body_uat_.size());
  return log_value_;
}

void kSpaceJastrow::copyFromBuffer(ParticleSet& P, WFBufferType& buf)
{
  buf.get(two_body_rhoG_.data(), two_body_rhoG_.data() + two_body_rhoG_.size());
  buf.get(one_body_uat_.data(), one_body_uat_.data() + one_body_uat_.size());
}

void kSpaceJastrow::checkInVariablesExclusive(OptVariables& active)
{
  active.insertFrom(myVars);
  const size_t n_one = one_body_Gvecs_.size();
  int obi            = 0;
  if (n_one)
  {
    one_body_var_map_.resize(n_one);
    for (size_t i = 0; i < n_one; i++)
    {
      // Two coeffs for each group: real and imaginary parts
      one_body_var_map_[i] = obi;
      if (static_cast<int>(i) == one_body_symm_coefs_[obi / 2].last_index)
        obi += 2;
    }
  }
  const size_t n_two = two_body_Gvecs_.size();
  two_body_var_map_.resize(n_two);
  int tbi = 0;
  for (size_t i = 0; i < n_two; i++)
  {
    // One real coeff for each group
    two_body_var_map_[i] = obi + tbi;
    if (static_cast<int>(i) == two_body_symm_coefs_[tbi].last_index)
      tbi += 1;
  }
}

void kSpaceJastrow::checkOutVariables(const OptVariables& active) { myVars.getIndex(active); }

void kSpaceJastrow::resetParametersExclusive(const OptVariables& active)
{
  int ii = 0;

  // Update the one-body coefficients
  for (size_t i = 0; i < one_body_symm_coefs_.size(); i++)
  {
    const int loc_r = myVars.where(ii);
    if (loc_r >= 0)
    {
      myVars[ii]                  = active[loc_r];
      one_body_symm_coefs_[i].c_G = ComplexType(std::real(myVars[ii]), one_body_symm_coefs_[i].c_G.imag());
      ii++;
    }
    const int loc_i = myVars.where(ii);
    if (loc_i >= 0)
    {
      myVars[ii]                  = active[loc_i];
      one_body_symm_coefs_[i].c_G = ComplexType(one_body_symm_coefs_[i].c_G.real(), std::real(myVars[ii]));
      ii++;
    }
  }

  // Update the two-body coefficients
  for (size_t i = 0; i < two_body_symm_coefs_.size(); i++)
  {
    const int loc = myVars.where(ii);
    if (loc >= 0)
    {
      myVars[ii]                  = active[loc];
      two_body_symm_coefs_[i].c_G = std::real(myVars[ii]);
    }
    ii++;
  }

  for (size_t i = 0; i < one_body_symm_coefs_.size(); i++)
    one_body_symm_coefs_[i].set(one_body_coefs_);
  for (size_t i = 0; i < two_body_symm_coefs_.size(); i++)
    two_body_symm_coefs_[i].set(two_body_coefs_);
}

bool kSpaceJastrow::put(xmlNodePtr cur) { return true; }

std::unique_ptr<WaveFunctionComponent> kSpaceJastrow::makeClone(ParticleSet& tqp) const
{
  auto kj = std::make_unique<kSpaceJastrow>(ions_);
  kj->copyFrom(*this);
  return kj;
}

kSpaceJastrow::kSpaceJastrow(const ParticleSet& ions)
    : WaveFunctionComponent(ions.getName()),
      OptimizableObject("kspace_" + ions.getName()),
      one_body_max_idx_(0),
      two_body_max_idx_(0),
      ions_(ions)
{}

void kSpaceJastrow::copyFrom(const kSpaceJastrow& old)
{
  num_elecs_             = old.num_elecs_;
  num_ion_species_       = old.num_ion_species_;
  one_body_Gvecs_        = old.one_body_Gvecs_;
  two_body_Gvecs_        = old.two_body_Gvecs_;
  one_body_Gvec_indices_ = old.one_body_Gvec_indices_;
  two_body_Gvec_indices_ = old.two_body_Gvec_indices_;
  one_body_max_idx_      = old.one_body_max_idx_;
  two_body_max_idx_      = old.two_body_max_idx_;
  one_body_symm_coefs_   = old.one_body_symm_coefs_;
  two_body_symm_coefs_   = old.two_body_symm_coefs_;
  one_body_coefs_        = old.one_body_coefs_;
  two_body_coefs_        = old.two_body_coefs_;
  two_body_rhoG_         = old.two_body_rhoG_;
  one_body_uat_          = old.one_body_uat_;
  one_body_e2iGr_        = old.one_body_e2iGr_;
  two_body_e2iGr_new_    = old.two_body_e2iGr_new_;
  two_body_e2iGr_old_    = old.two_body_e2iGr_old_;
  resizePhaseTables();
  one_body_id_      = old.one_body_id_;
  two_body_id_      = old.two_body_id_;
  myVars            = old.myVars;
  two_body_var_map_ = old.two_body_var_map_;
  one_body_var_map_ = old.one_body_var_map_;
  prefactor_        = old.prefactor_;
}

void kSpaceJastrow::evaluateDerivativesWF(ParticleSet& P, const OptVariables& active, Vector<ValueType>& dlogpsi)
{
  bool recalculate(false);
  for (int k = 0; k < myVars.size(); ++k)
  {
    const int kk = myVars.where(k);
    if (kk < 0)
      continue;
    recalculate = true;
  }
  if (recalculate)
  {
    const int n_elec   = P.getTotalNum();
    const ComplexType eye(0.0, 1.0);
    const size_t n_one = one_body_Gvecs_.size();
    if (n_one)
    {
      for (int iat = 0; iat < n_elec; iat++)
      {
        evalPhases(P.R[iat], one_body_Gvec_indices_, one_body_max_idx_, one_body_e2iGr_);
        for (size_t i = 0; i < n_one; i++)
        {
          const ComplexType z = qmcplusplus::conj(one_body_e2iGr_[i]);
          const int kk        = myVars.where(one_body_var_map_[i]);
          if (kk >= 0)
          {
            dlogpsi[kk] += ValueType(prefactor_ * real(z));
            dlogpsi[kk + 1] += ValueType(prefactor_ * real(eye * z));
          }
        }
      }
    }
    // Do two-body part
    const size_t n_two = two_body_Gvecs_.size();
    for (size_t i = 0; i < n_two; i++)
      two_body_rhoG_[i] = ComplexType();
    for (int iat = 0; iat < n_elec; iat++)
    {
      evalPhases(P.R[iat], two_body_Gvec_indices_, two_body_max_idx_, two_body_e2iGr_new_);
      for (size_t iG = 0; iG < n_two; iG++)
        two_body_rhoG_[iG] += two_body_e2iGr_new_[iG];
    }
    for (size_t i = 0; i < n_two; i++)
    {
      const int kk = myVars.where(two_body_var_map_[i]);
      if (kk >= 0)
        dlogpsi[kk] += ValueType(prefactor_ * norm(two_body_rhoG_[i]));
    }
  }
}

void kSpaceJastrow::evaluateDerivatives(ParticleSet& P,
                                        const OptVariables& active,
                                        Vector<ValueType>& dlogpsi,
                                        Vector<ValueType>& dhpsioverpsi)
{
  bool recalculate(false);
  for (int k = 0; k < myVars.size(); ++k)
  {
    const int kk = myVars.where(k);
    if (kk < 0)
      continue;
    recalculate = true;
  }
  if (recalculate)
  {
    const int n_elec   = P.getTotalNum();
    const ComplexType eye(0.0, 1.0);
    RealType tmp_dot;
    const size_t n_one = one_body_Gvecs_.size();
    if (n_one)
    {
      for (int iat = 0; iat < n_elec; iat++)
      {
        evalPhases(P.R[iat], one_body_Gvec_indices_, one_body_max_idx_, one_body_e2iGr_);
        for (size_t i = 0; i < n_one; i++)
        {
          const ComplexType z = qmcplusplus::conj(one_body_e2iGr_[i]);
          const int kk        = myVars.where(one_body_var_map_[i]);
          if (kk >= 0)
          {
            // Real part of coeff
            dlogpsi[kk] += ValueType(prefactor_ * real(z));
            convertToReal(dot(P.G[iat], one_body_Gvecs_[i]), tmp_dot);
            dhpsioverpsi[kk] +=
                ValueType(RealType(0.5) * prefactor_ * dot(one_body_Gvecs_[i], one_body_Gvecs_[i]) * real(z) +
                          prefactor_ * real(z * eye) * tmp_dot);
            // Imaginary part of coeff
            dlogpsi[kk + 1] += ValueType(prefactor_ * real(eye * z));
            dhpsioverpsi[kk + 1] +=
                ValueType(RealType(0.5) * prefactor_ * dot(one_body_Gvecs_[i], one_body_Gvecs_[i]) * real(eye * z) -
                          prefactor_ * real(z) * tmp_dot);
          }
        }
      }
    }
    // Do two-body part
    const size_t n_two = two_body_Gvecs_.size();
    for (size_t i = 0; i < n_two; i++)
      two_body_rhoG_[i] = ComplexType();
    for (int iat = 0; iat < n_elec; iat++)
    {
      evalPhases(P.R[iat], two_body_Gvec_indices_, two_body_max_idx_, two_body_e2iGr_new_);
      for (size_t iG = 0; iG < n_two; iG++)
        two_body_rhoG_[iG] += two_body_e2iGr_new_[iG];
    }
    for (size_t i = 0; i < n_two; i++)
    {
      const int kk = myVars.where(two_body_var_map_[i]);
      if (kk >= 0)
      {
        const RealType rho_norm = norm(two_body_rhoG_[i]);
        dlogpsi[kk] += ValueType(prefactor_ * rho_norm);
        // Hoist the two-body Laplacian sum: sum_i (-Re(e^{i G.r_i} conj(rho_G)) + 1) = N - |rho_G|^2
        dhpsioverpsi[kk] -=
            ValueType(prefactor_ * dot(two_body_Gvecs_[i], two_body_Gvecs_[i]) * (RealType(n_elec) - rho_norm));
      }
    }
    for (int iat = 0; iat < n_elec; iat++)
    {
      evalPhases(P.R[iat], two_body_Gvec_indices_, two_body_max_idx_, two_body_e2iGr_new_);
      for (size_t i = 0; i < n_two; i++)
      {
        const int kk = myVars.where(two_body_var_map_[i]);
        if (kk >= 0)
        {
          convertToReal(dot(P.G[iat], two_body_Gvecs_[i]), tmp_dot);
          dhpsioverpsi[kk] += ValueType(prefactor_ * RealType(2) * tmp_dot *
                                        imag(qmcplusplus::conj(two_body_rhoG_[i]) * two_body_e2iGr_new_[i]));
        }
      }
    }
  }
}

void kSpaceJastrow::printOneBody(std::ostream& os)
{
  for (size_t i = 0; i < one_body_coefs_.size(); i++)
  {
    const PosType Gvec      = one_body_Gvecs_[i];
    const ComplexType coeff = one_body_coefs_[i];
    os << std::fixed << std::setprecision(6) << std::setw(12) << Gvec[0] << std::setw(12) << Gvec[1] << std::setw(12)
       << Gvec[2] << std::setw(24) << coeff.real() << std::setw(24) << coeff.imag() << std::endl;
  }
}

void kSpaceJastrow::printTwoBody(std::ostream& os)
{
  for (size_t i = 0; i < two_body_coefs_.size(); i++)
  {
    const PosType Gvec      = two_body_Gvecs_[i];
    const ComplexType coeff = two_body_coefs_[i];
    os << std::fixed << std::setprecision(6) << std::setw(12) << Gvec[0] << std::setw(12) << Gvec[1] << std::setw(12)
       << Gvec[2] << std::setw(24) << coeff.real() << std::setw(24) << coeff.imag() << std::endl;
  }
}

} // namespace qmcplusplus

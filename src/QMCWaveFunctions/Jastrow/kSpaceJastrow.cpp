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
#include <sstream>
#include <algorithm>
#include "Particle/VirtualParticleSet.h"
#include "LongRange/StructFact.h"
#include "CPU/math.hpp"
#include "CPU/e2iphi.h"
#include "type_traits/ConvertToReal.h"

namespace qmcplusplus
{
void kSpaceJastrow::StructureFactor(PosType G, std::vector<ComplexType>& rho_G)
{
  for (int i = 0; i < NumIonSpecies; i++)
    rho_G[i] = ComplexType();
  for (int iat = 0; iat < Ions.getTotalNum(); iat++)
  {
    PosType r(Ions.R[iat]);
    RealType phase = dot(r, G);
    int id         = Ions.GroupID[iat];
    rho_G[id] += ComplexType(std::cos(phase), std::sin(phase));
  }
}

inline bool Include(int i, int j, int k)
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

inline bool Include(int i, int j)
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

void kSpaceJastrow::setupGvecs(RealType kc,
                               std::vector<PosType>& gvecs,
                               std::vector<GIndexType>& gvec_indices,
                               GIndexType& max_idx,
                               bool useStructFact)
{
  gvecs.clear();
  gvec_indices.clear();
  max_idx = GIndexType(0);
  int maxIndex[OHMMS_DIM];
  for (int i = 0; i < OHMMS_DIM; i++)
    maxIndex[i] =
        2 + (int)std::floor(std::sqrt(dot(Ions.getLattice().a(i), Ions.getLattice().a(i))) * kc / (2.0 * M_PI));
  std::vector<ComplexType> rho_G(NumIonSpecies);
#if OHMMS_DIM == 3
  for (int i = 0; i <= maxIndex[0]; i++)
    for (int j = -maxIndex[1]; j <= maxIndex[1]; j++)
      for (int k = -maxIndex[2]; k <= maxIndex[2]; k++)
      {
        // Omit half the G-vectors because of time-reversal symmetry
        if (Include(i, j, k))
        {
          PosType G = 2.0 * M_PI *
              ((RealType)i * Ions.getLattice().Gv[0] + (RealType)j * Ions.getLattice().Gv[1] +
               (RealType)k * Ions.getLattice().Gv[2]);
          if (dot(G, G) <= (kc * kc))
          {
            bool include_gvec = !useStructFact;
            if (useStructFact)
            {
              StructureFactor(G, rho_G);
              for (int sp = 0; sp < NumIonSpecies; sp++)
                include_gvec = include_gvec || (norm(rho_G[sp]) > 1.0e-12);
            }
            if (include_gvec)
            {
              gvecs.push_back(G);
              gvec_indices.push_back(GIndexType(i, j, k));
              max_idx[0] = std::max(max_idx[0], std::abs(i));
              max_idx[1] = std::max(max_idx[1], std::abs(j));
              max_idx[2] = std::max(max_idx[2], std::abs(k));
            }
          }
        }
      }
#elif OHMMS_DIM == 2
  for (int i = 0; i <= maxIndex[0]; i++)
    for (int j = -maxIndex[1]; j <= maxIndex[1]; j++)
    {
      // Omit half the G-vectors because of time-reversal symmetry
      if (Include(i, j))
      {
        PosType G = 2.0 * M_PI * ((RealType)i * Ions.getLattice().Gv[0] + (RealType)j * Ions.getLattice().Gv[1]);
        if (dot(G, G) <= (kc * kc))
        {
          bool include_gvec = !useStructFact;
          if (useStructFact)
          {
            StructureFactor(G, rho_G);
            for (int sp = 0; sp < NumIonSpecies; sp++)
              include_gvec = include_gvec || (norm(rho_G[sp]) > 1.0e-12);
          }
          if (include_gvec)
          {
            gvecs.push_back(G);
            gvec_indices.push_back(GIndexType(i, j));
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
    const int M = std::max(one_body_max_idx_[d], two_body_max_idx_[d]);
    phase_1d_[d].resize(M + 1);
    e2iphi_1d_[d].resize(2 * M + 1);
  }
}

void kSpaceJastrow::evalPhases(const PosType& r,
                               const std::vector<GIndexType>& gvec_indices,
                               const GIndexType& max_idx,
                               std::vector<ComplexType>& e2iGr)
{
  const size_t nG = gvec_indices.size();
  if (nG == 0)
    return;

  const auto& Gv = Ions.getLattice().Gv;
  ComplexType* z_center[OHMMS_DIM];
  for (int d = 0; d < OHMMS_DIM; ++d)
  {
    const int M          = max_idx[d];
    const RealType theta = static_cast<RealType>(2.0 * M_PI) * dot(Gv[d], r);
    RealType* phi        = phase_1d_[d].data();
    for (int n = 0; n <= M; ++n)
      phi[n] = static_cast<RealType>(n) * theta;
    ComplexType* z0 = e2iphi_1d_[d].data() + M;
    eval_e2iphi(M + 1, phi, z0);
    for (int n = 1; n <= M; ++n)
      z0[-n] = qmcplusplus::conj(z0[n]);
    z_center[d] = z0;
  }

#if OHMMS_DIM == 3
  const ComplexType* z0 = z_center[0];
  const ComplexType* z1 = z_center[1];
  const ComplexType* z2 = z_center[2];
  for (size_t i = 0; i < nG; ++i)
  {
    const auto& idx = gvec_indices[i];
    e2iGr[i]        = z0[idx[0]] * z1[idx[1]] * z2[idx[2]];
  }
#elif OHMMS_DIM == 2
  const ComplexType* z0 = z_center[0];
  const ComplexType* z1 = z_center[1];
  for (size_t i = 0; i < nG; ++i)
  {
    const auto& idx = gvec_indices[i];
    e2iGr[i]        = z0[idx[0]] * z1[idx[1]];
  }
#endif
}

struct magLess
{
  inline bool operator()(kSpaceJastrow::PosType a, kSpaceJastrow::PosType b) { return dot(a, a) < dot(b, b); }
};

bool kSpaceJastrow::operator()(PosType G1, PosType G2)
{
  if (std::abs(dot(G1, G1) - dot(G2, G2)) > 1.0e-8)
    return dot(G1, G1) < dot(G2, G2);
  // if (Equivalent(G1,G2)) return false;
  std::vector<ComplexType> rho_G1(NumIonSpecies), rho_G2(NumIonSpecies);
  StructureFactor(G1, rho_G1);
  StructureFactor(G2, rho_G2);
  for (int i = 0; i < NumIonSpecies; i++)
    for (int j = i + 1; j < NumIonSpecies; j++)
    {
      ComplexType zG1 = rho_G1[i] * qmcplusplus::conj(rho_G1[j]);
      ComplexType zG2 = rho_G2[i] * qmcplusplus::conj(rho_G2[j]);
      RealType SG1    = std::real(zG1);
      RealType SG2    = std::real(zG2);
      if (std::abs(SG1 - SG2) > 1.0e-8)
        return SG1 < SG2;
    }
  return false;
}

bool kSpaceJastrow::Equivalent(PosType G1, PosType G2)
{
  return (!(*this)(G1, G2) && !(*this)(G2, G1));
  if (std::abs(dot(G1, G1) - dot(G2, G2)) > 1.0e-8)
    return false;
  std::vector<ComplexType> rho_G1(NumIonSpecies), rho_G2(NumIonSpecies);
  StructureFactor(G1, rho_G1);
  StructureFactor(G2, rho_G2);
  for (int j = 0; j < NumIonSpecies; j++)
    for (int i = j; i < NumIonSpecies; i++)
    {
      ComplexType zG1 = rho_G1[i] * qmcplusplus::conj(rho_G1[j]);
      ComplexType zG2 = rho_G2[i] * qmcplusplus::conj(rho_G2[j]);
      RealType SG1    = std::real(zG1);
      RealType SG2    = std::real(zG2);
      if (std::abs(SG1 - SG2) > 1.0e-8)
        return false;
    }
  return true;
}

template<typename T>
void kSpaceJastrow::sortGvecs(std::vector<PosType>& gvecs,
                              std::vector<GIndexType>& gvec_indices,
                              std::vector<kSpaceCoef<T>>& coefs,
                              SymmetryType symm)
{
  if (!gvecs.size())
    return;
  if (symm == CRYSTAL)
  {
    // Precompute |G|^2 and ionic structure-factor signatures once in O(N_G * N_I)
    // instead of recomputing StructureFactor inside std::sort.
    struct GEntry
    {
      PosType G;
      GIndexType idx;
      RealType G2;
      std::vector<RealType> SG;
    };
    const size_t nG        = gvecs.size();
    const size_t num_pairs = (NumIonSpecies > 1) ? static_cast<size_t>(NumIonSpecies * (NumIonSpecies - 1) / 2) : 0;
    std::vector<GEntry> entries(nG);
    std::vector<ComplexType> rho_G(NumIonSpecies);
    for (size_t m = 0; m < nG; ++m)
    {
      entries[m].G   = gvecs[m];
      entries[m].idx = gvec_indices[m];
      entries[m].G2  = dot(gvecs[m], gvecs[m]);
      if (num_pairs > 0)
      {
        entries[m].SG.reserve(num_pairs);
        StructureFactor(gvecs[m], rho_G);
        for (int i = 0; i < NumIonSpecies; ++i)
          for (int j = i + 1; j < NumIonSpecies; ++j)
            entries[m].SG.push_back(std::real(rho_G[i] * qmcplusplus::conj(rho_G[j])));
      }
    }
    const auto entry_less = [](const GEntry& a, const GEntry& b) {
      if (std::abs(a.G2 - b.G2) > 1.0e-8)
        return a.G2 < b.G2;
      for (size_t p = 0; p < a.SG.size(); ++p)
        if (std::abs(a.SG[p] - b.SG[p]) > 1.0e-8)
          return a.SG[p] < b.SG[p];
      return false;
    };
    std::sort(entries.begin(), entries.end(), entry_less);
    for (size_t m = 0; m < nG; ++m)
    {
      gvecs[m]        = entries[m].G;
      gvec_indices[m] = entries[m].idx;
    }
    // Group adjacent equivalent G-vectors using the precomputed signatures
    kSpaceCoef<T> coef;
    coef.cG         = T();
    coef.firstIndex = coef.lastIndex = 0;
    for (int i = 1; i < static_cast<int>(nG); i++)
      if (!entry_less(entries[i], entries[i - 1]) && !entry_less(entries[i - 1], entries[i]))
        coef.lastIndex = i;
      else
      {
        coefs.push_back(coef);
        coef.firstIndex = coef.lastIndex = i;
      }
    coefs.push_back(coef);
  }
  else if (symm == ISOTROPIC)
  {
    std::vector<std::pair<PosType, GIndexType>> paired(gvecs.size());
    for (size_t i = 0; i < gvecs.size(); ++i)
      paired[i] = {gvecs[i], gvec_indices[i]};
    magLess comparator;
    std::sort(paired.begin(), paired.end(),
              [&comparator](const auto& a, const auto& b) { return comparator(a.first, b.first); });
    for (size_t i = 0; i < gvecs.size(); ++i)
    {
      gvecs[i]        = paired[i].first;
      gvec_indices[i] = paired[i].second;
    }
    RealType curMag2 = dot(gvecs[0], gvecs[0]);
    kSpaceCoef<T> coef;
    coef.cG         = T();
    coef.firstIndex = coef.lastIndex = 0;
    for (int i = 1; i < gvecs.size(); i++)
    {
      RealType mag2 = dot(gvecs[i], gvecs[i]);
      if (std::abs(mag2 - curMag2) < 1.0e-10)
        coef.lastIndex = i;
      else
      {
        coefs.push_back(coef);
        coef.firstIndex = coef.lastIndex = i;
        curMag2                          = mag2;
      }
    }
    coefs.push_back(coef);
  }
  else if (symm == NOSYMM)
  {
    coefs.resize(gvecs.size());
    for (int i = 0; i < gvecs.size(); i++)
    {
      coefs[i].cG         = T();
      coefs[i].firstIndex = coefs[i].lastIndex = i;
    }
  }
  app_log() << "Using a total of " << gvecs.size() << " G-vectors in " << coefs.size() << " symmetry groups.\n";
  app_log() << "kSpace coefficient groups:\n";
  for (int i = 0; i < coefs.size(); i++)
  {
    app_log() << "  Group " << i << ":\n";
    for (int j = coefs[i].firstIndex; j <= coefs[i].lastIndex; j++)
      app_log() << "    " << gvecs[j] << "    " << std::sqrt(dot(gvecs[j], gvecs[j])) << std::endl;
  }
}

kSpaceJastrow::kSpaceJastrow(const ParticleSet& ions,
                             ParticleSet& elecs,
                             SymmetryType oneBodySymm,
                             RealType oneBodyCutoff,
                             std::string onebodyid,
                             bool oneBodySpin,
                             SymmetryType twoBodySymm,
                             RealType twoBodyCutoff,
                             std::string twobodyid,
                             bool twoBodySpin)
    : WaveFunctionComponent(elecs.getName()),
      OptimizableObject("kspace_" + elecs.getName()),
      Ions(ions),
      OneBodyID(onebodyid),
      TwoBodyID(twobodyid)
{
  Prefactor     = 1.0 / elecs.getLattice().Volume;
  NumIonSpecies = 0;
  num_elecs     = elecs.getTotalNum();
  for (int iat = 0; iat < ions.getTotalNum(); iat++)
    NumIonSpecies = std::max(NumIonSpecies, ions.GroupID[iat] + 1);
  one_body_max_idx_ = GIndexType(0);
  two_body_max_idx_ = GIndexType(0);
  if (oneBodyCutoff > 0.0)
  {
    setupGvecs(oneBodyCutoff, OneBodyGvecs, OneBodyGvecIndices, one_body_max_idx_, true);
    sortGvecs(OneBodyGvecs, OneBodyGvecIndices, OneBodySymmCoefs, oneBodySymm);
    for (int i = 0; i < OneBodySymmCoefs.size(); i++)
    {
      std::stringstream name_real, name_imag;
      name_real << OneBodyID << "_" << 2 * i;
      name_imag << OneBodyID << "_" << 2 * i + 1;
      myVars.insert(name_real.str(), OneBodySymmCoefs[i].cG.real(), true, optimize::LOGLINEAR_P);
      myVars.insert(name_imag.str(), OneBodySymmCoefs[i].cG.imag(), true, optimize::LOGLINEAR_P);
      //VarMap[name_real.str()] = &(OneBodySymmCoefs[i].cG.real());
      //VarMap[name_imag.str()] = &(OneBodySymmCoefs[i].cG.imag());
    }
  }
  if (twoBodyCutoff > 0.0)
  {
    setupGvecs(twoBodyCutoff, TwoBodyGvecs, TwoBodyGvecIndices, two_body_max_idx_, false);
    sortGvecs(TwoBodyGvecs, TwoBodyGvecIndices, TwoBodySymmCoefs, twoBodySymm);
    for (int i = 0; i < TwoBodySymmCoefs.size(); i++)
    {
      std::stringstream name;
      name << TwoBodyID << "_" << i;
      myVars.insert(name.str(), TwoBodySymmCoefs[i].cG, true, optimize::LOGLINEAR_P);
      //VarMap[name.str()] = &(TwoBodySymmCoefs[i].cG);
    }
  }
  if (oneBodySpin)
    app_log() << "One-body k-space Jastrow is spin-dependent.\n";
  if (twoBodySpin)
    app_log() << "Two-body k-space Jastrow is spin-dependent.\n";
  // Now resize all buffers
  int nOne = OneBodyGvecs.size();
  OneBodyCoefs.resize(nOne);
  OneBody_e2iGr.resize(nOne);
  OneBody_Uat.resize(num_elecs, RealType(0));
  int nTwo = TwoBodyGvecs.size();
  TwoBodyCoefs.resize(nTwo);
  TwoBody_rhoG.resize(nTwo);
  TwoBody_e2iGr_new.resize(nTwo);
  TwoBody_e2iGr_old.resize(nTwo);
  resizePhaseTables();
}

void kSpaceJastrow::setCoefficients(std::vector<RealType>& oneBodyCoefs, std::vector<RealType>& twoBodyCoefs)
{
  int kk(0);
  //     for (int i=0; i<oneBodyCoefs.size(); i++)
  //       std::cerr << "oneBodyCoefs[" << i << "] = " << oneBodyCoefs[i] << std::endl;
  if (oneBodyCoefs.size() != 2 * OneBodySymmCoefs.size())
  {
    app_warning() << "Warning!  Wrong number of coefficients specified in "
                  << "kSpaceJastrow's one-body coefficients.\n"
                  << oneBodyCoefs.size() << " were specified.  Should have been " << 2 * OneBodySymmCoefs.size()
                  << std::endl;
    for (int i = 0; i < OneBodySymmCoefs.size(); i++)
    {
      OneBodySymmCoefs[i].cG = ComplexType();
      myVars[kk++]           = 0.0;
      myVars[kk++]           = 0.0;
      OneBodySymmCoefs[i].set(OneBodyCoefs);
    }
  }
  else
  {
    for (int i = 0; i < OneBodySymmCoefs.size(); i++)
    {
      OneBodySymmCoefs[i].cG = ComplexType(oneBodyCoefs[2 * i + 0], oneBodyCoefs[2 * i + 1]);
      myVars[kk++]           = oneBodyCoefs[2 * i + 0];
      myVars[kk++]           = oneBodyCoefs[2 * i + 1];
      OneBodySymmCoefs[i].set(OneBodyCoefs);
    }
  }
  if (twoBodyCoefs.size() != TwoBodySymmCoefs.size())
  {
    app_warning() << "Warning!  Wrong number of coefficients specified in "
                  << "kSpaceJastrow's two-body coefficients.\n"
                  << twoBodyCoefs.size() << " were specified.  Should have been " << TwoBodySymmCoefs.size()
                  << std::endl;
    for (int i = 0; i < TwoBodySymmCoefs.size(); i++)
    {
      TwoBodySymmCoefs[i].cG = 0.0;
      myVars[kk++]           = 0.0;
      TwoBodySymmCoefs[i].set(TwoBodyCoefs);
    }
  }
  else
  {
    for (int i = 0; i < TwoBodySymmCoefs.size(); i++)
    {
      TwoBodySymmCoefs[i].cG = twoBodyCoefs[i];
      myVars[kk++]           = twoBodyCoefs[i];
      TwoBodySymmCoefs[i].set(TwoBodyCoefs);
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
  const int N    = P.getTotalNum();
  const int nTwo = TwoBodyGvecs.size();
  for (int i = 0; i < nTwo; i++)
    TwoBody_rhoG[i] = ComplexType();
  for (int iat = 0; iat < N; iat++)
  {
    evalPhases(P.R[iat], TwoBodyGvecIndices, two_body_max_idx_, TwoBody_e2iGr_new);
    for (int iG = 0; iG < nTwo; iG++)
      TwoBody_rhoG[iG] += TwoBody_e2iGr_new[iG];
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

  RealType J1(0.0), J2(0.0);
  const int N    = P.getTotalNum();
  const int nOne = OneBodyGvecs.size();
  const int nTwo = TwoBodyGvecs.size();
  const ComplexType eye(0.0, 1.0);

  for (int i = 0; i < nTwo; i++)
    J2 += Prefactor * TwoBodyCoefs[i] * norm(TwoBody_rhoG[i]);

  for (int iat = 0; iat < N; iat++)
  {
    RealType J1_iat(0.0);
    evalPhases(P.R[iat], OneBodyGvecIndices, one_body_max_idx_, OneBody_e2iGr);
    for (int i = 0; i < nOne; i++)
    {
      ComplexType z = OneBodyCoefs[i] * qmcplusplus::conj(OneBody_e2iGr[i]);
      J1_iat += Prefactor * real(z);
      G[iat] += -Prefactor * real(z * eye) * OneBodyGvecs[i];
      L[iat] += -Prefactor * dot(OneBodyGvecs[i], OneBodyGvecs[i]) * real(z);
    }
    OneBody_Uat[iat] = J1_iat;
    J1 += J1_iat;

    evalPhases(P.R[iat], TwoBodyGvecIndices, two_body_max_idx_, TwoBody_e2iGr_new);
    for (int i = 0; i < nTwo; i++)
    {
      PosType Gvec(TwoBodyGvecs[i]);
      ComplexType z = TwoBody_e2iGr_new[i];
      G[iat] += -Prefactor * 2.0 * Gvec * TwoBodyCoefs[i] * imag(qmcplusplus::conj(TwoBody_rhoG[i]) * z);
      L[iat] +=
          Prefactor * 2.0 * TwoBodyCoefs[i] * dot(Gvec, Gvec) * (-real(z * qmcplusplus::conj(TwoBody_rhoG[i])) + 1.0);
    }
  }
  log_value_ = J1 + J2;
  return log_value_;
}


kSpaceJastrow::GradType kSpaceJastrow::evalGrad(ParticleSet& P, int iat)
{
  kSpaceJastrow::GradType G;
  ComplexType eye(0.0, 1.0);
  const PosType& r(P.R[iat]);
  int nOne = OneBodyGvecs.size();
  evalPhases(r, OneBodyGvecIndices, one_body_max_idx_, OneBody_e2iGr);
  for (int i = 0; i < nOne; i++)
  {
    ComplexType z = OneBodyCoefs[i] * qmcplusplus::conj(OneBody_e2iGr[i]);
    G += -Prefactor * real(z * eye) * OneBodyGvecs[i];
  }
  // Do two-body part using the maintained TwoBody_rhoG
  int nTwo = TwoBodyGvecs.size();
  evalPhases(r, TwoBodyGvecIndices, two_body_max_idx_, TwoBody_e2iGr_new);
  for (int i = 0; i < nTwo; i++)
  {
    PosType Gvec(TwoBodyGvecs[i]);
    ComplexType z = TwoBody_e2iGr_new[i];
    G += -Prefactor * 2.0 * Gvec * TwoBodyCoefs[i] * imag(qmcplusplus::conj(TwoBody_rhoG[i]) * z);
  }
  return G;
}

kSpaceJastrow::PsiValue kSpaceJastrow::ratioGrad(ParticleSet& P, int iat, GradType& grad_iat)
{
  ComplexType eye(0.0, 1.0);
  RealType J1new(0.0), dJ2(0.0);
  const RealType J1old = OneBody_Uat[iat];
  const PosType &rnew(P.getActivePos()), &rold(P.R[iat]);
  // Compute one-body contribution
  int nOne = OneBodyGvecs.size();
  evalPhases(rnew, OneBodyGvecIndices, one_body_max_idx_, OneBody_e2iGr);
  for (int i = 0; i < nOne; i++)
  {
    ComplexType z = OneBodyCoefs[i] * qmcplusplus::conj(OneBody_e2iGr[i]);
    J1new += Prefactor * real(z);
    grad_iat += -Prefactor * real(z * eye) * OneBodyGvecs[i];
  }
  // Now, do two-body part in a single fused pass using delta |rho_G|^2 = |de|^2 + 2 Re(conj(rho_G) * de)
  int nTwo = TwoBodyGvecs.size();
  evalPhases(rold, TwoBodyGvecIndices, two_body_max_idx_, TwoBody_e2iGr_old);
  evalPhases(rnew, TwoBodyGvecIndices, two_body_max_idx_, TwoBody_e2iGr_new);
  for (int i = 0; i < nTwo; i++)
  {
    const ComplexType rho_old = TwoBody_rhoG[i];
    const ComplexType de      = TwoBody_e2iGr_new[i] - TwoBody_e2iGr_old[i];
    const ComplexType rho_new = rho_old + de;
    const RealType pc         = Prefactor * TwoBodyCoefs[i];
    dJ2 += pc * (std::norm(de) + RealType(2.0) * std::real(qmcplusplus::conj(rho_old) * de));
    grad_iat += -RealType(2.0) * pc * TwoBodyGvecs[i] * imag(qmcplusplus::conj(rho_new) * TwoBody_e2iGr_new[i]);
  }
  pending_J1_new_    = J1new;
  pending_log_ratio_ = (J1new - J1old) + dJ2;
  return std::exp(static_cast<PsiValue>(pending_log_ratio_));
}

/* evaluate the ratio with P.R[iat]
 *
 */
kSpaceJastrow::PsiValue kSpaceJastrow::ratio(ParticleSet& P, int iat)
{
  RealType J1new(0.0), dJ2(0.0);
  const RealType J1old = OneBody_Uat[iat];
  const PosType &rnew(P.getActivePos()), &rold(P.R[iat]);
  // Compute one-body contribution
  int nOne = OneBodyGvecs.size();
  evalPhases(rnew, OneBodyGvecIndices, one_body_max_idx_, OneBody_e2iGr);
  for (int i = 0; i < nOne; i++)
    J1new += Prefactor * real(OneBodyCoefs[i] * qmcplusplus::conj(OneBody_e2iGr[i]));
  // Now, do two-body part using delta |rho_G|^2 = |de|^2 + 2 Re(conj(rho_G) * de)
  int nTwo = TwoBodyGvecs.size();
  evalPhases(rold, TwoBodyGvecIndices, two_body_max_idx_, TwoBody_e2iGr_old);
  evalPhases(rnew, TwoBodyGvecIndices, two_body_max_idx_, TwoBody_e2iGr_new);
  for (int i = 0; i < nTwo; i++)
  {
    const ComplexType de = TwoBody_e2iGr_new[i] - TwoBody_e2iGr_old[i];
    dJ2 += Prefactor * TwoBodyCoefs[i] *
        (std::norm(de) + RealType(2.0) * std::real(qmcplusplus::conj(TwoBody_rhoG[i]) * de));
  }
  pending_J1_new_    = J1new;
  pending_log_ratio_ = (J1new - J1old) + dJ2;
  return std::exp(static_cast<PsiValue>(pending_log_ratio_));
}

void kSpaceJastrow::evaluateRatios(const VirtualParticleSet& VP, std::vector<kSpaceJastrow::ValueType>& ratios)
{
  const int ref_ptcl   = VP.refPtcl;
  const RealType J1old = OneBody_Uat[ref_ptcl];
  const int nOne       = OneBodyGvecs.size();
  const int nTwo       = TwoBodyGvecs.size();

  // Compute old two-body phases once for the reference electron
  evalPhases(VP.getRefPS().R[ref_ptcl], TwoBodyGvecIndices, two_body_max_idx_, TwoBody_e2iGr_old);

  for (size_t k = 0; k < ratios.size(); ++k)
  {
    const PosType& rnew = VP.R[k];
    RealType J1new(0.0);
    evalPhases(rnew, OneBodyGvecIndices, one_body_max_idx_, OneBody_e2iGr);
    for (int i = 0; i < nOne; ++i)
      J1new += Prefactor * real(OneBodyCoefs[i] * qmcplusplus::conj(OneBody_e2iGr[i]));

    RealType dJ2(0.0);
    evalPhases(rnew, TwoBodyGvecIndices, two_body_max_idx_, TwoBody_e2iGr_new);
    for (int i = 0; i < nTwo; ++i)
    {
      const ComplexType de = TwoBody_e2iGr_new[i] - TwoBody_e2iGr_old[i];
      dJ2 += Prefactor * TwoBodyCoefs[i] *
          (std::norm(de) + RealType(2.0) * std::real(qmcplusplus::conj(TwoBody_rhoG[i]) * de));
    }
    ratios[k] = std::exp((J1new - J1old) + dJ2);
  }
}

/** evaluate the ratio
*/
void kSpaceJastrow::evaluateRatiosAlltoOne(ParticleSet& P, std::vector<kSpaceJastrow::ValueType>& ratios)
{
  RealType J1new(0.0);
  const PosType& rnew(P.getActivePos());
  // Compute one-body contribution
  int nOne = OneBodyGvecs.size();
  evalPhases(rnew, OneBodyGvecIndices, one_body_max_idx_, OneBody_e2iGr);
  for (int i = 0; i < nOne; i++)
    J1new += Prefactor * real(OneBodyCoefs[i] * qmcplusplus::conj(OneBody_e2iGr[i]));
  // Now, do two-body part
  int nTwo = TwoBodyGvecs.size();
  evalPhases(rnew, TwoBodyGvecIndices, two_body_max_idx_, TwoBody_e2iGr_new);
  int N = P.getTotalNum();
  for (int n = 0; n < N; n++)
  {
    RealType dJ2(0.0);
    const RealType J1old = OneBody_Uat[n];
    const PosType& rold(P.R[n]);
    evalPhases(rold, TwoBodyGvecIndices, two_body_max_idx_, TwoBody_e2iGr_old);
    for (int i = 0; i < nTwo; i++)
    {
      const ComplexType de = TwoBody_e2iGr_new[i] - TwoBody_e2iGr_old[i];
      dJ2 += Prefactor * TwoBodyCoefs[i] *
          (std::norm(de) + RealType(2.0) * std::real(qmcplusplus::conj(TwoBody_rhoG[i]) * de));
    }
    ratios[n] = std::exp((J1new - J1old) + dJ2);
  }
}


void kSpaceJastrow::restore(int iat)
{
  pending_log_ratio_ = 0;
  pending_J1_new_    = 0;
}

void kSpaceJastrow::acceptMove(ParticleSet& P, int iat, bool safe_to_delay)
{
  for (int i = 0; i < TwoBody_e2iGr_new.size(); i++)
    TwoBody_rhoG[i] += TwoBody_e2iGr_new[i] - TwoBody_e2iGr_old[i];
  OneBody_Uat[iat] = pending_J1_new_;
  log_value_ += pending_log_ratio_;
}

void kSpaceJastrow::registerData(ParticleSet& P, WFBufferType& buf)
{
  if (Bytes_in_WFBuffer == 0)
  {
    Bytes_in_WFBuffer = buf.current();
    buf.add(TwoBody_rhoG.data(), TwoBody_rhoG.data() + TwoBody_rhoG.size());
    buf.add(OneBody_Uat.data(), OneBody_Uat.data() + OneBody_Uat.size());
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
  buf.put(TwoBody_rhoG.data(), TwoBody_rhoG.data() + TwoBody_rhoG.size());
  buf.put(OneBody_Uat.data(), OneBody_Uat.data() + OneBody_Uat.size());
  return log_value_;
}

void kSpaceJastrow::copyFromBuffer(ParticleSet& P, WFBufferType& buf)
{
  buf.get(TwoBody_rhoG.data(), TwoBody_rhoG.data() + TwoBody_rhoG.size());
  buf.get(OneBody_Uat.data(), OneBody_Uat.data() + OneBody_Uat.size());
}

void kSpaceJastrow::checkInVariablesExclusive(OptVariables& active)
{
  active.insertFrom(myVars);
  int nOne = OneBodyGvecs.size();
  int obi  = 0;
  if (nOne)
  {
    OneBodyVarMap.resize(nOne);
    for (int i = 0; i < nOne; i++)
    {
      //two coeffs for each of these points, imaginary coefficients.
      OneBodyVarMap[i] = obi;
      if (i == OneBodySymmCoefs[obi / 2].lastIndex)
        obi += 2;
    }
  }
  int nTwo = TwoBodyGvecs.size();
  TwoBodyVarMap.resize(nTwo);
  int tbi = 0;
  for (int i = 0; i < nTwo; i++)
  {
    //one coeff for each of these points, real coefficients.
    TwoBodyVarMap[i] = obi + tbi;
    if (i == TwoBodySymmCoefs[tbi].lastIndex)
      tbi += 1;
  }
}

void kSpaceJastrow::checkOutVariables(const OptVariables& active) { myVars.getIndex(active); }

void kSpaceJastrow::resetParametersExclusive(const OptVariables& active)
{
  int ii = 0;

  //Update the one body coefficients.
  for (int i = 0; i < OneBodySymmCoefs.size(); i++)
  {
    //Reset and update the real part of one body term.

    int loc_r = myVars.where(ii);
    if (loc_r >= 0)
    {
      myVars[ii] = active[loc_r]; //update the optimization parameter
      //lvalue error with LLVM
      OneBodySymmCoefs[i].cG = ComplexType(std::real(myVars[ii]), OneBodySymmCoefs[i].cG.imag());
      //OneBodySymmCoefs[i].cG.real()=myVars[ii];  //update the coefficient from local opt parametr
      ii++;
    }
    //The imaginary part...
    int loc_i = myVars.where(ii);
    if (loc_i >= 0)
    {
      myVars[ii] = active[loc_i];
      //lvalue error with LLVM
      OneBodySymmCoefs[i].cG = ComplexType(OneBodySymmCoefs[i].cG.real(), std::real(myVars[ii]));
      //OneBodySymmCoefs[i].cG.imag()=myVars[ii];
      ii++;
    }
  }

  //Update the two-body coefficients
  for (int i = 0; i < TwoBodySymmCoefs.size(); i++)
  {
    int loc = myVars.where(ii);
    if (loc >= 0)
    {
      myVars[ii]             = active[loc];
      TwoBodySymmCoefs[i].cG = std::real(myVars[ii]);
    }
    ii++;
  }


  for (int i = 0; i < OneBodySymmCoefs.size(); i++)
    OneBodySymmCoefs[i].set(OneBodyCoefs);
  for (int i = 0; i < TwoBodySymmCoefs.size(); i++)
    TwoBodySymmCoefs[i].set(TwoBodyCoefs);
}

bool kSpaceJastrow::put(xmlNodePtr cur) { return true; }

std::unique_ptr<WaveFunctionComponent> kSpaceJastrow::makeClone(ParticleSet& tqp) const
{
  auto kj = std::make_unique<kSpaceJastrow>(Ions);
  kj->copyFrom(*this);
  // kSpaceJastrow *kj = new kSpaceJastrow(*this);
  // kj->VarMap.clear();
  // for (int i=0; i<OneBodySymmCoefs.size(); i++) {
  //   std::stringstream name_real, name_imag;
  //   name_real << OneBodyID << "_" << 2*i;
  //   name_imag << OneBodyID << "_" << 2*i+1;
  //   kj->VarMap[name_real.str()] = &(kj->OneBodySymmCoefs[i].cG.real());
  //   kj->VarMap[name_imag.str()] = &(kj->OneBodySymmCoefs[i].cG.imag());
  // }
  // for (int i=0; i<TwoBodySymmCoefs.size(); i++) {
  //   std::stringstream name;
  //   name << TwoBodyID << "_" << i;
  //   kj->VarMap[name.str()] = &(kj->TwoBodySymmCoefs[i].cG);
  // }
  return kj;
}

/** constructor to initialize Ions
 */
kSpaceJastrow::kSpaceJastrow(const ParticleSet& ions)
    : WaveFunctionComponent(ions.getName()), OptimizableObject("kspace_" + ions.getName()), Ions(ions)
{}

void kSpaceJastrow::copyFrom(const kSpaceJastrow& old)
{
  CellVolume        = old.CellVolume;
  NormConstant      = old.NormConstant;
  num_elecs         = old.num_elecs;
  NumSpins          = old.NumSpins;
  NumIons           = old.NumIons;
  NumIonSpecies     = old.NumIonSpecies;
  OneBodyGvecs       = old.OneBodyGvecs;
  TwoBodyGvecs       = old.TwoBodyGvecs;
  OneBodyGvecIndices = old.OneBodyGvecIndices;
  TwoBodyGvecIndices = old.TwoBodyGvecIndices;
  one_body_max_idx_  = old.one_body_max_idx_;
  two_body_max_idx_  = old.two_body_max_idx_;
  OneBodySymmCoefs   = old.OneBodySymmCoefs;
  TwoBodySymmCoefs   = old.TwoBodySymmCoefs;
  OneBodyCoefs       = old.OneBodyCoefs;
  TwoBodyCoefs       = old.TwoBodyCoefs;
  OneBodySymmType    = old.OneBodySymmType;
  TwoBodySymmType    = old.TwoBodySymmType;
  TwoBody_rhoG       = old.TwoBody_rhoG;
  OneBody_Uat        = old.OneBody_Uat;
  OneBody_e2iGr      = old.OneBody_e2iGr;
  TwoBody_e2iGr_new  = old.TwoBody_e2iGr_new;
  TwoBody_e2iGr_old  = old.TwoBody_e2iGr_old;
  resizePhaseTables();
  OneBodyID         = old.OneBodyID;
  TwoBodyID         = old.TwoBodyID;
  //copy the variable map
  myVars        = old.myVars;
  TwoBodyVarMap = old.TwoBodyVarMap;
  OneBodyVarMap = old.OneBodyVarMap;
  Prefactor     = old.Prefactor;
  //for (int i=0; i<OneBodySymmCoefs.size(); i++) {
  //  std::stringstream name_real, name_imag;
  //  name_real << OneBodyID << "_" << 2*i;
  //  name_imag << OneBodyID << "_" << 2*i+1;
  //  VarMap[name_real.str()] = &(OneBodySymmCoefs[i].cG.real());
  //  VarMap[name_imag.str()] = &(OneBodySymmCoefs[i].cG.imag());
  //}
  //for (int i=0; i<TwoBodySymmCoefs.size(); i++) {
  //  std::stringstream name;
  //  name << TwoBodyID << "_" << i;
  //  VarMap[name.str()] = &(TwoBodySymmCoefs[i].cG);
  //}
}

void kSpaceJastrow::evaluateDerivativesWF(ParticleSet& P, const OptVariables& active, Vector<ValueType>& dlogpsi)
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
    int N = P.getTotalNum();
    ComplexType eye(0.0, 1.0);
    int nOne = OneBodyGvecs.size();
    if (nOne)
    {
      for (int iat = 0; iat < N; iat++)
      {
        evalPhases(P.R[iat], OneBodyGvecIndices, one_body_max_idx_, OneBody_e2iGr);
        for (int i = 0; i < nOne; i++)
        {
          ComplexType z = qmcplusplus::conj(OneBody_e2iGr[i]);
          int kk        = myVars.where(OneBodyVarMap[i]);
          if (kk >= 0)
          {
            dlogpsi[kk] += ValueType(Prefactor * real(z));
            dlogpsi[kk + 1] += ValueType(Prefactor * real(eye * z));
          }
        }
      }
    }
    // Do two-body part
    int nTwo = TwoBodyGvecs.size();
    for (int i = 0; i < nTwo; i++)
      TwoBody_rhoG[i] = ComplexType();
    for (int iat = 0; iat < N; iat++)
    {
      evalPhases(P.R[iat], TwoBodyGvecIndices, two_body_max_idx_, TwoBody_e2iGr_new);
      for (int iG = 0; iG < nTwo; iG++)
        TwoBody_rhoG[iG] += TwoBody_e2iGr_new[iG];
    }
    for (int i = 0; i < nTwo; i++)
    {
      int kk = myVars.where(TwoBodyVarMap[i]);
      if (kk >= 0)
      {
        dlogpsi[kk] += ValueType(Prefactor * norm(TwoBody_rhoG[i]));
      }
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
    int kk = myVars.where(k);
    if (kk < 0)
      continue;
    recalculate = true;
  }
  if (recalculate)
  {
    int N = P.getTotalNum();
    ComplexType eye(0.0, 1.0);
    RealType tmp_dot;
    int nOne = OneBodyGvecs.size();
    if (nOne)
    {
      for (int iat = 0; iat < N; iat++)
      {
        evalPhases(P.R[iat], OneBodyGvecIndices, one_body_max_idx_, OneBody_e2iGr);
        for (int i = 0; i < nOne; i++)
        {
          ComplexType z = qmcplusplus::conj(OneBody_e2iGr[i]);
          int kk        = myVars.where(OneBodyVarMap[i]);
          if (kk >= 0)
          {
            //real part of coeff
            dlogpsi[kk] += ValueType(Prefactor * real(z));
            convertToReal(dot(P.G[iat], OneBodyGvecs[i]), tmp_dot);
            dhpsioverpsi[kk] += ValueType(0.5 * Prefactor * dot(OneBodyGvecs[i], OneBodyGvecs[i]) * real(z) +
                                          Prefactor * real(z * eye) * tmp_dot);
            //imaginary part of coeff,
            dlogpsi[kk + 1] += ValueType(Prefactor * real(eye * z));
            dhpsioverpsi[kk + 1] += ValueType(0.5 * Prefactor * dot(OneBodyGvecs[i], OneBodyGvecs[i]) * real(eye * z) -
                                              Prefactor * real(z) * tmp_dot);
          }
        }
      }
    }
    // Do two-body part
    int nTwo = TwoBodyGvecs.size();
    for (int i = 0; i < nTwo; i++)
      TwoBody_rhoG[i] = ComplexType();
    for (int iat = 0; iat < N; iat++)
    {
      evalPhases(P.R[iat], TwoBodyGvecIndices, two_body_max_idx_, TwoBody_e2iGr_new);
      for (int iG = 0; iG < nTwo; iG++)
        TwoBody_rhoG[iG] += TwoBody_e2iGr_new[iG];
    }
    for (int i = 0; i < nTwo; i++)
    {
      int kk = myVars.where(TwoBodyVarMap[i]);
      if (kk >= 0)
      {
        const RealType rho_norm = norm(TwoBody_rhoG[i]);
        dlogpsi[kk] += ValueType(Prefactor * rho_norm);
        // Hoist the two-body Laplacian sum: sum_i (-Re(e^{i G.r_i} conj(rho_G)) + 1) = N - |rho_G|^2
        dhpsioverpsi[kk] -= ValueType(Prefactor * dot(TwoBodyGvecs[i], TwoBodyGvecs[i]) * (RealType(N) - rho_norm));
      }
    }
    for (int iat = 0; iat < N; iat++)
    {
      evalPhases(P.R[iat], TwoBodyGvecIndices, two_body_max_idx_, TwoBody_e2iGr_new);
      for (int i = 0; i < nTwo; i++)
      {
        int kk = myVars.where(TwoBodyVarMap[i]);
        if (kk >= 0)
        {
          convertToReal(dot(P.G[iat], TwoBodyGvecs[i]), tmp_dot);
          dhpsioverpsi[kk] +=
              ValueType(Prefactor * 2.0 * tmp_dot * imag(qmcplusplus::conj(TwoBody_rhoG[i]) * TwoBody_e2iGr_new[i]));
        }
      }
    }
  }
}

void kSpaceJastrow::printOneBody(std::ostream& os)
{
  for (int i = 0; i < OneBodyCoefs.size(); i++)
  {
    PosType gvec      = OneBodyGvecs[i];
    ComplexType coeff = OneBodyCoefs[i];
    os << std::fixed << std::setprecision(6) << std::setw(12) << gvec[0] << std::setw(12) << gvec[1] << std::setw(12)
       << gvec[2] << std::setw(24) << coeff.real() << std::setw(24) << coeff.imag() << std::endl;
  }
}

void kSpaceJastrow::printTwoBody(std::ostream& os)
{
  for (int i = 0; i < TwoBodyCoefs.size(); i++)
  {
    PosType gvec      = TwoBodyGvecs[i];
    ComplexType coeff = TwoBodyCoefs[i];
    os << std::fixed << std::setprecision(6) << std::setw(12) << gvec[0] << std::setw(12) << gvec[1] << std::setw(12)
       << gvec[2] << std::setw(24) << coeff.real() << std::setw(24) << coeff.imag() << std::endl;
  }
}

} // namespace qmcplusplus

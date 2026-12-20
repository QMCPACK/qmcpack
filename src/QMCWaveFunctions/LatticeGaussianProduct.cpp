//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Ken Esler, kpesler@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Ken Esler, kpesler@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#include "LatticeGaussianProduct.h"

namespace qmcplusplus
{
using ValueType = LatticeGaussianProduct::ValueType;
using GradType  = LatticeGaussianProduct::GradType;
using PsiValue  = LatticeGaussianProduct::PsiValue;

LatticeGaussianProduct::LatticeGaussianProduct(ParticleSet& centers, ParticleSet& ptcls) : CenterRef(centers)
{
  NumTargetPtcls = ptcls.getTotalNum();
  NumCenters     = centers.getTotalNum();
  myTableID      = ptcls.addTable(CenterRef);
  U.resize(NumTargetPtcls);
  dU.resize(NumTargetPtcls);
  d2U.resize(NumTargetPtcls);
  FirstAddressOfdU = &(dU[0][0]);
  LastAddressOfdU  = FirstAddressOfdU + dU.size() * OHMMS_DIM;
}

LatticeGaussianProduct::~LatticeGaussianProduct() = default;

/**
     *@param P input configuration containing N particles
     *@param G a vector containing N gradients
     *@param L a vector containing N laplacians
     *@return The wavefunction value  \f$exp(-J({\bf R}))\f$
     *
     *Upon exit, the gradient \f$G[i]={\bf \nabla}_i J({\bf R})\f$
     *and the laplacian \f$L[i]=\nabla^2_i J({\bf R})\f$ are accumulated.
     *While evaluating the value of the Jastrow for a set of
     *particles add the gradient and laplacian contribution of the
     *Jastrow to G(radient) and L(aplacian) for local energy calculations
     *such that \f[ G[i]+={\bf \nabla}_i J({\bf R}) \f]
     *and \f[ L[i]+=\nabla^2_i J({\bf R}). \f]
     */
LatticeGaussianProduct::LogValue LatticeGaussianProduct::evaluateLog(const ParticleSet& P, LogGL& log_gl)
{
  auto& G = log_gl.G;
  auto& L = log_gl.L;
  const auto& d_table = P.getDistTableAB(myTableID);
  int icent           = 0;
  log_value_          = 0.0;
  RealType dist       = 0.0;
  PosType disp        = 0.0;
  for (int iat = 0; iat < NumTargetPtcls; iat++)
  {
    U[iat]     = 0.0;
    dU[iat]    = 0.0;
    d2U[iat]   = 0.0;
    RealType a = ParticleAlpha[iat];
    if (a > 0.0)
    {
      dist = d_table.getDistRow(iat)[icent];
      disp = -1.0 * d_table.getDisplRow(iat)[icent];
      log_value_ -= a * dist * dist;
      U[iat] += a * dist * dist;
      dU[iat] -= 2.0 * a * disp;
      d2U[iat] -= 6.0 * a;
      G[iat] -= 2.0 * a * disp;
      L[iat] -= 6.0 * a;
      icent++;
    }
  }
  return log_value_;
}

/** evaluate the ratio \f$exp(U(iat)-U_0(iat))\f$
 * @param P active particle set
 * @param iat particle that has been moved.
 */
PsiValue LatticeGaussianProduct::ratio(ParticleSet& P, int iat)
{
  const auto& d_table = P.getDistTableAB(myTableID);
  int icent           = ParticleCenter[iat];
  if (icent == -1)
    return 1.0;
  RealType a       = ParticleAlpha[iat];
  RealType newdist = d_table.getTempDists()[icent];
  PosType newdisp  = -1.0 * d_table.getTempDispls()[icent];
  curVal           = a * newdist * newdist;
  curGrad          = -2.0 * a * newdisp;
  curLap           = -6.0 * a;
  return std::exp(static_cast<PsiValue>(U[iat] - curVal));
}


GradType LatticeGaussianProduct::evalGrad(ParticleSet&, int iat)
{
  if (ParticleCenter[iat] == -1)
    return GradType();
  return dU[iat];
}


PsiValue LatticeGaussianProduct::ratioGrad(ParticleSet& P, int iat, GradType& grad_iat)
{
  const auto& d_table = P.getDistTableAB(myTableID);
  int icent           = ParticleCenter[iat];
  if (icent == -1)
    return 1.0;
  RealType a       = ParticleAlpha[iat];
  RealType newdist = d_table.getTempDists()[icent];
  PosType newdisp  = -1.0 * d_table.getTempDispls()[icent];
  curVal           = a * newdist * newdist;
  curGrad          = -2.0 * a * newdisp;
  curLap           = -6.0 * a;
  grad_iat += curGrad;
  return std::exp(static_cast<PsiValue>(U[iat] - curVal));
}

void LatticeGaussianProduct::restore(int iat) {}

void LatticeGaussianProduct::acceptMove(ParticleSet& P, int iat, bool safe_to_delay)
{
  if (ParticleCenter[iat] == -1)
    return;
  U[iat]   = curVal;
  dU[iat]  = curGrad;
  d2U[iat] = curLap;
}

void LatticeGaussianProduct::evaluateLogAndStore(const ParticleSet& P,
                                                 ParticleSet::ParticleGradient& dG,
                                                 ParticleSet::ParticleLaplacian& dL)
{
  const auto& d_table = P.getDistTableAB(myTableID);
  RealType dist       = 0.0;
  PosType disp        = 0.0;
  int icent           = 0;
  log_value_          = 0.0;
  U                   = 0.0;
  dU                  = 0.0;
  d2U                 = 0.0;
  for (int iat = 0; iat < NumTargetPtcls; iat++)
  {
    RealType a = ParticleAlpha[iat];
    if (a > 0.0)
    {
      dist = d_table.getDistRow(iat)[icent];
      disp = -1.0 * d_table.getDisplRow(iat)[icent];
      log_value_ -= a * dist * dist;
      U[iat] += a * dist * dist;
      dU[iat] -= 2.0 * a * disp;
      d2U[iat] -= 6.0 * a;
      dG[iat] -= 2.0 * a * disp;
      dL[iat] -= 6.0 * a;
      icent++;
    }
  }
}

/** equivalent to evalaute with additional data management */
void LatticeGaussianProduct::registerData(ParticleSet& P, WFBufferType& buf)
{
  LogGL temp_log_gl;
  temp_log_gl.resizeAndReset(P.getTotalNum());
  evaluateLogAndStore(P, temp_log_gl.G, temp_log_gl.L);
  // Add U, d2U and dU. Keep the order!!!
  buf.add(U.begin(), U.end());
  buf.add(d2U.begin(), d2U.end());
  buf.add(FirstAddressOfdU, LastAddressOfdU);
}

LatticeGaussianProduct::LogValue LatticeGaussianProduct::updateBuffer(ParticleSet& P,
                                                                       LogGL& log_gl,
                                                                       WFBufferType& buf,
                                                                       bool fromscratch)
{
  evaluateLogAndStore(P, log_gl.G, log_gl.L);
  buf.put(U.first_address(), U.last_address());
  buf.put(d2U.first_address(), d2U.last_address());
  buf.put(FirstAddressOfdU, LastAddressOfdU);
  return log_value_;
}

/** copy the current data from a buffer
 *@param P the ParticleSet to operate on
 *@param buf PooledData which stores the data for each walker
 *
 *copyFromBuffer uses the data stored by registerData
 */
void LatticeGaussianProduct::copyFromBuffer(ParticleSet& P, WFBufferType& buf)
{
  buf.get(U.first_address(), U.last_address());
  buf.get(d2U.first_address(), d2U.last_address());
  buf.get(FirstAddressOfdU, LastAddressOfdU);
}

std::unique_ptr<WaveFunctionComponent> LatticeGaussianProduct::makeClone(ParticleSet& tqp) const
{
  auto j1copy            = std::make_unique<LatticeGaussianProduct>(CenterRef, tqp);
  j1copy->ParticleAlpha  = ParticleAlpha;
  j1copy->ParticleCenter = ParticleCenter;
  return j1copy;
}

}; // namespace qmcplusplus

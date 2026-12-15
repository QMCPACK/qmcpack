//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//                    Mark Dewing, markdewing@gmail.com, University of Illinois at Urbana-Champaign
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


/** @file PWRealOrbitalSet.cpp
 * @brief declaration of the member functions of PWRealOrbitalSet
 *
 * Not the most optimized method to use wavefunctions in a plane-wave basis.
 */
#include "Message/Communicate.h"
#include "PWRealOrbitalSet.h"
#include "Numerics/MatrixOperators.h"

namespace qmcplusplus
{
PWRealOrbitalSet::~PWRealOrbitalSet()
{
  if (OwnBasisSet && myBasisSet)
    delete myBasisSet;
}

std::unique_ptr<SPOSet> PWRealOrbitalSet::makeClone() const
{
  auto myclone        = std::make_unique<PWRealOrbitalSet>(*this);
  myclone->myBasisSet = new PWBasis(*myBasisSet);
  return myclone;
}

void PWRealOrbitalSet::resize(PWBasisPtr bset, bool cleanup)
{
  myBasisSet   = bset;
  OwnBasisSet  = cleanup;
  BasisSetSize = myBasisSet->NumPlaneWaves;
  CC.resize(OrbitalSetSize, BasisSetSize);
  Temp.resize(OrbitalSetSize, PW_MAXINDEX);
  TempHess.resize(OrbitalSetSize, OHMMS_DIM * OHMMS_DIM);
  tempPsi.resize(OrbitalSetSize);
  useImaginaryPart.assign(OrbitalSetSize, false);
  app_log() << "  PWRealOrbitalSet::resize OrbitalSetSize =" << OrbitalSetSize << " BasisSetSize = " << BasisSetSize
            << std::endl;
}

void PWRealOrbitalSet::addVector(const std::vector<RealType>& coefs, int jorb, bool use_imaginary_part)
{
  int ng = myBasisSet->inputmap.size();
  if (ng != coefs.size())
  {
    app_error() << "  Input G map does not match the basis size of wave functions " << std::endl;
    OHMMS::Controller->abort();
  }
  //drop G points for the given TwistAngle
  const std::vector<int>& inputmap(myBasisSet->inputmap);
  useImaginaryPart[jorb] = use_imaginary_part;
  for (int ig = 0; ig < ng; ig++)
  {
    if (inputmap[ig] > -1)
      CC[jorb][inputmap[ig]] = coefs[ig];
  }
}

void PWRealOrbitalSet::addVector(const std::vector<ComplexType>& coefs, int jorb, bool use_imaginary_part)
{
  int ng = myBasisSet->inputmap.size();
  if (ng != coefs.size())
  {
    app_error() << "  Input G map does not match the basis size of wave functions " << std::endl;
    OHMMS::Controller->abort();
  }
  //drop G points for the given TwistAngle
  const std::vector<int>& inputmap(myBasisSet->inputmap);
  useImaginaryPart[jorb] = use_imaginary_part;
  for (int ig = 0; ig < ng; ig++)
  {
    if (inputmap[ig] > -1)
      CC[jorb][inputmap[ig]] = coefs[ig];
  }
}

void PWRealOrbitalSet::evaluateValue(const ParticleSet& P, int iat, ValueVector& psi)
{
  myBasisSet->evaluate(P.activeR(iat));
  MatrixOperators::product(CC, myBasisSet->Zv, tempPsi);
  for (int j = 0; j < OrbitalSetSize; j++)
    psi[j] = project(tempPsi[j], j);
}

void PWRealOrbitalSet::evaluateVGL(const ParticleSet& P,
                                   int iat,
                                   ValueVector& psi,
                                   GradVector& dpsi,
                                   ValueVector& d2psi)
{
  myBasisSet->evaluateAll(P, iat);
  MatrixOperators::product(CC, myBasisSet->Z, Temp);
  const ComplexType* restrict tptr = Temp.data();
  for (int j = 0; j < OrbitalSetSize; j++, tptr += PW_MAXINDEX)
  {
    psi[j]   = project(tptr[PW_VALUE], j);
    d2psi[j] = project(tptr[PW_LAP], j);
#if OHMMS_DIM == 3
    dpsi[j] = GradType(project(tptr[PW_GRADX], j), project(tptr[PW_GRADY], j), project(tptr[PW_GRADZ], j));
#elif OHMMS_DIM == 2
    dpsi[j] = GradType(project(tptr[PW_GRADX], j), project(tptr[PW_GRADY], j));
#elif OHMMS_DIM == 1
    dpsi[j] = GradType(project(tptr[PW_GRADX], j));
#else
#error "Only physical dimensions 1/2/3 are supported."
#endif
  }
}

void PWRealOrbitalSet::evaluateVGH(const ParticleSet& P,
                                   int iat,
                                   ValueVector& psi,
                                   GradVector& dpsi,
                                   HessVector& grad_grad_psi)
{
  myBasisSet->evaluateAll(P, iat);
  myBasisSet->evaluateHessian();
  MatrixOperators::product(CC, myBasisSet->Z, Temp);
  MatrixOperators::product(CC, myBasisSet->Zh, TempHess);
  const ComplexType* restrict value_ptr   = Temp.data();
  const ComplexType* restrict hessian_ptr = TempHess.data();
  for (int orbital_index = 0; orbital_index < OrbitalSetSize;
       ++orbital_index, value_ptr += PW_MAXINDEX, hessian_ptr += OHMMS_DIM * OHMMS_DIM)
  {
    psi[orbital_index] = project(value_ptr[PW_VALUE], orbital_index);
    dpsi[orbital_index] =
        GradType(project(value_ptr[PW_GRADX], orbital_index), project(value_ptr[PW_GRADY], orbital_index),
                 project(value_ptr[PW_GRADZ], orbital_index));
    for (int row = 0; row < OHMMS_DIM; ++row)
      for (int column = 0; column < OHMMS_DIM; ++column)
        grad_grad_psi[orbital_index](row, column) = project(hessian_ptr[row * OHMMS_DIM + column], orbital_index);
  }
}

void PWRealOrbitalSet::evaluate_notranspose(const ParticleSet& P,
                                            int first,
                                            int last,
                                            ValueMatrix& logdet,
                                            GradMatrix& dlogdet,
                                            ValueMatrix& d2logdet)
{
  for (int iat = first, i = 0; iat < last; iat++, i++)
  {
    myBasisSet->evaluateAll(P, iat);
    MatrixOperators::product(CC, myBasisSet->Z, Temp);
    const ComplexType* restrict tptr = Temp.data();
    for (int j = 0; j < OrbitalSetSize; j++, tptr += PW_MAXINDEX)
    {
      logdet(i, j)   = project(tptr[PW_VALUE], j);
      d2logdet(i, j) = project(tptr[PW_LAP], j);
#if OHMMS_DIM == 3
      dlogdet(i, j) = GradType(project(tptr[PW_GRADX], j), project(tptr[PW_GRADY], j), project(tptr[PW_GRADZ], j));
#elif OHMMS_DIM == 2
      dlogdet(i, j) = GradType(project(tptr[PW_GRADX], j), project(tptr[PW_GRADY], j));
#elif OHMMS_DIM == 1
      dlogdet(i, j) = GradType(project(tptr[PW_GRADX], j));
#else
#error "Only physical dimensions 1/2/3 are supported."
#endif
    }
  }
}

void PWRealOrbitalSet::evaluate_notranspose(const ParticleSet& P,
                                            int first,
                                            int last,
                                            ValueMatrix& logdet,
                                            GradMatrix& dlogdet,
                                            HessMatrix& grad_grad_logdet)
{
  for (int iat = first, i = 0; iat < last; ++iat, ++i)
  {
    myBasisSet->evaluateAll(P, iat);
    myBasisSet->evaluateHessian();
    MatrixOperators::product(CC, myBasisSet->Z, Temp);
    MatrixOperators::product(CC, myBasisSet->Zh, TempHess);
    const ComplexType* restrict value_ptr   = Temp.data();
    const ComplexType* restrict hessian_ptr = TempHess.data();
    for (int orbital_index = 0; orbital_index < OrbitalSetSize;
         ++orbital_index, value_ptr += PW_MAXINDEX, hessian_ptr += OHMMS_DIM * OHMMS_DIM)
    {
      logdet(i, orbital_index) = project(value_ptr[PW_VALUE], orbital_index);
      dlogdet(i, orbital_index) =
          GradType(project(value_ptr[PW_GRADX], orbital_index), project(value_ptr[PW_GRADY], orbital_index),
                   project(value_ptr[PW_GRADZ], orbital_index));
      for (int row = 0; row < OHMMS_DIM; ++row)
        for (int column = 0; column < OHMMS_DIM; ++column)
          grad_grad_logdet(i, orbital_index)(row, column) =
              project(hessian_ptr[row * OHMMS_DIM + column], orbital_index);
    }
  }
}
} // namespace qmcplusplus

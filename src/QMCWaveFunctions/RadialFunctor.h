//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Luke Shulenburger, lshulen@sandia.gov, Sandia National Laboratories
//                    Miguel Morales, moralessilva2@llnl.gov, Lawrence Livermore National Laboratory
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


/** @file RadialFunctor.h
 * @brief Define a base class for one-dimensional functions with optimizable variables
 */
#ifndef QMCPLUSPLUS_RADIALFUNCTOR_H
#define QMCPLUSPLUS_RADIALFUNCTOR_H

#include "OptimizableObject.h"
#include "OhmmsData/OhmmsElementBase.h"
#include "OhmmsPETE/TinyVector.h"
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace qmcplusplus
{
/** Base class for any functor with optimizable parameters
 *
 * Derived classes from RadialFunctor are called "functor"s and
 * can be used as a template signature for  Jastrow functions.
 * - OneBodyJastroOrbital<FUNC>
 * - TwoBodyJastroOrbital<FUNC>
 * Functor in qmcpack denotes any function which returns a value at a point, e.g.,
 * GTO, STO, one-dimensional splines etc. RadialFunctor is introduced for
 * optimizations. The virtual functions are intended for non-critical operations that
 * are executed infrequently during optimizations.
 *
 * This class handles myVars of OptVariables (VariableSet.h). A derived class
 * can insert any number of variables it handles during optimizations, by calling
 * myVars.insert(name,value);
 * Unlike VarList which uses map, VariableSet is serialized in that the internal order is according
 * to insert calls.
 */
template<typename T>
struct RadialFunctor : public OptimizableObject
{
  ///typedef for real values
  using real_type = T;
  ///expose OptimizableObject::myVars for direct access by a few consumers. Should clean up the consumers.
  using OptimizableObject::myVars;
  ///maximum cutoff
  real_type cutoff_radius = 0.0;
  ///default constructor
  inline RadialFunctor(const std::string& name = "") : OptimizableObject(name) {}
  ///virtual destrutor
  virtual ~RadialFunctor() = default;

  /** check in variational parameters to the global list of parameters used by the optimizer.
   * @param active a super set of optimizable variables
   */
  using OptimizableObject::checkInVariablesExclusive;

  /** check out variational optimizable variables
   * @param active a super set of optimizable variables
   */
  virtual void checkOutVariables(const OptVariables& active) = 0;

  /** reset the parameters during optimizations
   */
  using OptimizableObject::resetParametersExclusive;

  /** create a clone of this object
   */
  virtual RadialFunctor* makeClone() const = 0;

  /** reset function
   */
  virtual void reset() = 0;

  /** evaluate the value at r
   * @param r distance
   *
   * virtual function necessary for a transformation to a numerical functor
   */
  virtual real_type f(real_type r) = 0;

  /** evaluate the first derivative
   * @param r distance
   *
   * virtual function necessary for a transformation to a numerical functor
   */
  virtual real_type df(real_type r) = 0;

  /** evaluate the value at r
   * @param r distance
   */
  virtual real_type evaluate(real_type r) const { throw std::runtime_error("RadialFunctor::evaluate(r) not implemented"); }

  /** evaluate value, first and second derivatives at r
   */
  virtual real_type evaluate(real_type r, real_type& dudr, real_type& d2udr2) const
  { throw std::runtime_error("RadialFunctor::evaluate(r, dudr, d2udr2) not implemented"); }

  /** evaluate value, first, second and third derivatives at r
   */
  virtual real_type evaluate(real_type r, real_type& dudr, real_type& d2udr2, real_type& d3udr3) const
  { throw std::runtime_error("RadialFunctor::evaluate(r, dudr, d2udr2, d3udr3) not implemented"); }

  /** evaluate sum of the pair potentials for [iStart, iEnd)
   */
  virtual real_type evaluateV(const int iat,
                              const int iStart,
                              const int iEnd,
                              const real_type* restrict _distArray,
                              real_type* restrict distArrayCompressed) const
  { throw std::runtime_error("RadialFunctor::evaluateV not implemented"); }

  /** evaluate value, gradient, and laplacian for [iStart, iEnd)
   */
  virtual void evaluateVGL(const int iat,
                           const int iStart,
                           const int iEnd,
                           const real_type* _distArray,
                           real_type* restrict _valArray,
                           real_type* restrict _gradArray,
                           real_type* restrict _laplArray,
                           real_type* restrict distArrayCompressed,
                           int* restrict distIndices) const
  { throw std::runtime_error("RadialFunctor::evaluateVGL not implemented"); }

  /** process xmlnode and registers variables to optimize
   * @param cur xmlNode for a functor
   */
  virtual bool put(xmlNodePtr cur) = 0;

  /** empty virtual function to help builder classes
   */
  virtual void setCusp(real_type cusp) {}

  /** empty virtual function to help builder classes
   */
  virtual void setPeriodic(bool periodic) {}

  virtual inline bool evaluateDerivatives(real_type r, std::vector<qmcplusplus::TinyVector<real_type, 3>>& derivs)
  { return false; }

  virtual inline bool evaluateDerivatives(real_type r, std::vector<real_type>& derivs) { return false; }
};

/** evaluates a functor (value and derivative) and dumps the quantities to output
 * @param func the functor for which the value and derivative is evaluated
 * @param os the output stream to write the quantities to
 * @param extent the functor is evaluated from [0, extent) unless extent < 0, in which case the functor is evaluated from [0, cutoff_radius)
 */
template<typename T>
void print(RadialFunctor<T>& func, std::ostream& os, double extent = -1.0)
{
  using real_type = typename RadialFunctor<T>::real_type;
  int n           = 1000;
  real_type d     = extent == -1.0 ? func.cutoff_radius / n : extent / n;
  real_type r     = 0;
  real_type u, du;
  for (int i = 0; i < n; ++i)
  {
    u  = func.f(r);
    du = func.df(r);
    os << std::setw(22) << r << std::setw(22) << u << std::setw(22) << du << std::endl;
    r += d;
  }
}

/// return the id of the first coefficients. If not found, return an emtpy string
std::string extractCoefficientsID(xmlNodePtr cur);

} // namespace qmcplusplus

#endif

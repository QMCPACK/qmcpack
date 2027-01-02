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
#include "OMPTarget/OffloadAlignedAllocators.hpp"
#include <iostream>
#include <vector>

namespace qmcplusplus
{
/** Base class for any functor with optimizable parameters
 *
 * Derived classes from RadialFunctor are called "functor"s and
 * can be used polymorphically by Jastrow functions:
 * - J1OrbitalSoA<T>
 * - J1Spin<T>
 * - TwoBodyJastrow<T>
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
  virtual real_type evaluate(real_type r) const;

  /** evaluate value, first and second derivatives at r
   */
  virtual real_type evaluate(real_type r, real_type& dudr, real_type& d2udr2) const;

  /** evaluate value, first, second and third derivatives at r
   */
  virtual real_type evaluate(real_type r, real_type& dudr, real_type& d2udr2, real_type& d3udr3) const;

  /** evaluate sum of the pair potentials for [iStart, iEnd)
   */
  virtual real_type evaluateV(const int iat,
                              const int iStart,
                              const int iEnd,
                              const real_type* restrict _distArray,
                              real_type* restrict distArrayCompressed) const;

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
                           int* restrict distIndices) const;

  virtual void mw_evaluateV(const int num_groups,
                            const RadialFunctor<T>* const functors[],
                            const int n_src,
                            const int* grp_ids,
                            const int num_pairs,
                            const int* ref_at,
                            const T* mw_dist,
                            const int dist_stride,
                            T* mw_vals,
                            Vector<char, OffloadPinnedAllocator<char>>& transfer_buffer) const;

  virtual void mw_evaluateVGL(const int iat,
                              const int num_groups,
                              const RadialFunctor<T>* const functors[],
                              const int n_src,
                              const int* grp_ids,
                              const int nw,
                              T* mw_vgl,
                              const int dist_n_padded,
                              const T* mw_dist,
                              const int n_padded,
                              T* mw_cur_allu,
                              Vector<char, OffloadPinnedAllocator<char>>& transfer_buffer) const;

  virtual void mw_updateVGL(const int iat,
                            const std::vector<bool>& isAccepted,
                            const int num_groups,
                            const RadialFunctor<T>* const functors[],
                            const int n_src,
                            const int* grp_ids,
                            const int nw,
                            T* mw_vgl,
                            const int dist_n_padded,
                            const T* mw_dist,
                            const int n_padded,
                            T* mw_allUat,
                            T* mw_cur_allu,
                            Vector<char, OffloadPinnedAllocator<char>>& transfer_buffer) const;

  /** process xmlnode and registers variables to optimize
   * @param cur xmlNode for a functor
   */
  virtual bool put(xmlNodePtr cur) = 0;

  /** empty virtual function to help builder classes
   */
  virtual void setCusp(real_type cusp);

  /** empty virtual function to help builder classes
   */
  virtual void setPeriodic(bool periodic);

  virtual bool evaluateDerivatives(real_type r, std::vector<qmcplusplus::TinyVector<real_type, 3>>& derivs);

  virtual bool evaluateDerivatives(real_type r, std::vector<real_type>& derivs);
};

/** evaluates a functor (value and derivative) and dumps the quantities to output
 * @param func the functor for which the value and derivative is evaluated
 * @param os the output stream to write the quantities to
 * @param extent the functor is evaluated from [0, extent) unless extent < 0, in which case the functor is evaluated from [0, cutoff_radius)
 */
template<typename T>
void print(RadialFunctor<T>& func, std::ostream& os, double extent = -1.0);

/// Invoke fn(dist_ptr) with a ValT pointer, converting into scratch only when ValT differs from DistRow::value_type.
template<typename ValT, typename DistRow, typename Fn>
void callWithDist(const DistRow& dist, Vector<ValT, aligned_allocator<ValT>>& scratch, Fn&& fn)
{
  if constexpr (std::is_same_v<ValT, typename DistRow::value_type>)
    fn(dist.data());
  else
  {
    if (scratch.size() < dist.size())
      scratch.resize(dist.size());
    for (size_t i = 0; i < dist.size(); ++i)
      scratch[i] = static_cast<ValT>(dist[i]);
    fn(scratch.data());
  }
}

extern template struct RadialFunctor<float>;
extern template struct RadialFunctor<double>;
extern template void print<float>(RadialFunctor<float>& func, std::ostream& os, double extent);
extern template void print<double>(RadialFunctor<double>& func, std::ostream& os, double extent);

} // namespace qmcplusplus

#endif

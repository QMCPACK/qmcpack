//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2022 QMCPACK developers.
//
// File developed by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//////////////////////////////////////////////////////////////////////////////////////


/** @file FakeFunctor.h
 * @brief FakeFunctor for testing purpose
 */
#ifndef QMCPLUSPLUS_FAKEFUNCTOR_H
#define QMCPLUSPLUS_FAKEFUNCTOR_H

#include "RadialFunctor.h"
#include <cmath>
#include "OhmmsPETE/TinyVector.h"
#include "OMPTarget/OffloadAlignedAllocators.hpp"

namespace qmcplusplus
{
template<class T>
struct FakeFunctor : public RadialFunctor<T>
{
  using Base      = RadialFunctor<T>;
  using real_type = typename Base::real_type;
  using Base::cutoff_radius;
  using Base::myVars;

  ///default constructor
  FakeFunctor(const std::string& my_name) : RadialFunctor<T>(my_name) {}

  constexpr static bool isOMPoffload() { return false; }

  void setCusp(real_type cusp) override {}

  RadialFunctor<T>* makeClone() const override { return new FakeFunctor(*this); }

  void reset() override {}

  inline real_type evaluate(real_type r) const override { return 0.0; }


  inline real_type evaluate(real_type r, real_type& dudr, real_type& d2udr2) const override
  {
    dudr   = 0.0;
    d2udr2 = 0.0;
    return 0.0;
  }

  inline real_type evaluate(real_type r, real_type& dudr, real_type& d2udr2, real_type& d3udr3) const override
  {
    dudr   = 0.0;
    d2udr2 = 0.0;
    d3udr3 = 0.0;
    return 0.0;
  }


  inline real_type evaluateV(const int iat,
                             const int iStart,
                             const int iEnd,
                             const real_type* restrict _distArray,
                             real_type* restrict distArrayCompressed) const override
  { return 0.0; }

  static void mw_evaluateV(const int num_groups,
                           const FakeFunctor* const functors[],
                           const int n_src,
                           const int* grp_ids,
                           const int num_pairs,
                           const int* ref_at,
                           const T* mw_dist,
                           const int dist_stride,
                           T* mw_vals,
                           Vector<char, OffloadPinnedAllocator<char>>& transfer_buffer)
  {}

  inline void evaluateVGL(const int iat,
                          const int iStart,
                          const int iEnd,
                          const real_type* distArray,
                          real_type* restrict valArray,
                          real_type* restrict gradArray,
                          real_type* restrict laplArray,
                          real_type* restrict distArrayCompressed,
                          int* restrict distIndices) const override
  {}

  static void mw_evaluateVGL(const int iat,
                             const int num_groups,
                             const FakeFunctor* const functors[],
                             const int n_src,
                             const int* grp_ids,
                             const int nw,
                             T* mw_vgl, // [nw][DIM+2]
                             const int n_padded,
                             const T* mw_dist, // [nw][DIM+1][n_padded]
                             T* mw_cur_allu,   // [nw][3][n_padded]
                             Vector<char, OffloadPinnedAllocator<char>>& transfer_buffer)
  {}

  inline real_type f(real_type r) override { return evaluate(r); }

  inline real_type df(real_type r) override { return 0.0; }

  static void mw_updateVGL(const int iat,
                           const std::vector<bool>& isAccepted,
                           const int num_groups,
                           const FakeFunctor* const functors[],
                           const int n_src,
                           const int* grp_ids,
                           const int nw,
                           T* mw_vgl, // [nw][DIM+2]
                           const int n_padded,
                           const T* mw_dist, // [2][nw][DIM+1][n_padded]
                           T* mw_allUat,     // [nw][DIM+2][n_padded]
                           T* mw_cur_allu,   // [nw][3][n_padded]
                           Vector<char, OffloadPinnedAllocator<char>>& transfer_buffer)
  {}

  inline bool evaluateDerivatives(real_type r, std::vector<TinyVector<real_type, 3>>& derivs) override
  {
    derivs = derivs_;
    return true;
  }


  /// compute derivatives with respect to variational parameters
  inline bool evaluateDerivatives(real_type r, std::vector<real_type>& derivs) override { return true; }

  bool put(xmlNodePtr cur) override { return true; }


  void checkInVariablesExclusive(OptVariables& active) override {}

  void checkOutVariables(const OptVariables& active) override {}

  void resetParametersExclusive(const OptVariables& active) override {}


  std::vector<TinyVector<real_type, 3>> derivs_;
};


} // namespace qmcplusplus
#endif

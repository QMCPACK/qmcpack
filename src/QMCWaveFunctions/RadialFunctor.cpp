//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Luke Shulenburger, lshulen@sandia.gov, Sandia National Laboratories
//
// File created by: Luke Shulenburger, lshulen@sandia.gov, Sandia National Laboratories
//////////////////////////////////////////////////////////////////////////////////////

#include "RadialFunctor.h"
#include <iomanip>
#include <stdexcept>

namespace qmcplusplus
{
template<typename T>
typename RadialFunctor<T>::real_type RadialFunctor<T>::evaluate(real_type r) const
{ throw std::runtime_error("RadialFunctor::evaluate(r) not implemented"); }

template<typename T>
typename RadialFunctor<T>::real_type RadialFunctor<T>::evaluate(real_type r, real_type& dudr, real_type& d2udr2) const
{ throw std::runtime_error("RadialFunctor::evaluate(r, dudr, d2udr2) not implemented"); }

template<typename T>
typename RadialFunctor<T>::real_type RadialFunctor<T>::evaluate(real_type r,
                                                                real_type& dudr,
                                                                real_type& d2udr2,
                                                                real_type& d3udr3) const
{ throw std::runtime_error("RadialFunctor::evaluate(r, dudr, d2udr2, d3udr3) not implemented"); }

template<typename T>
typename RadialFunctor<T>::real_type RadialFunctor<T>::evaluateV(const int iat,
                                                                 const int iStart,
                                                                 const int iEnd,
                                                                 const real_type* restrict _distArray,
                                                                 real_type* restrict distArrayCompressed) const
{ throw std::runtime_error("RadialFunctor::evaluateV not implemented"); }

template<typename T>
void RadialFunctor<T>::evaluateVGL(const int iat,
                                   const int iStart,
                                   const int iEnd,
                                   const real_type* _distArray,
                                   real_type* restrict _valArray,
                                   real_type* restrict _gradArray,
                                   real_type* restrict _laplArray,
                                   real_type* restrict distArrayCompressed,
                                   int* restrict distIndices) const
{ throw std::runtime_error("RadialFunctor::evaluateVGL not implemented"); }

template<typename T>
void RadialFunctor<T>::mw_evaluateV(const int num_groups,
                                    const RadialFunctor<T>* const functors[],
                                    const int n_src,
                                    const int* grp_ids,
                                    const int num_pairs,
                                    const int* ref_at,
                                    const T* mw_dist,
                                    const int dist_stride,
                                    T* mw_vals,
                                    Vector<char, OffloadPinnedAllocator<char>>& transfer_buffer) const
{ throw std::runtime_error("RadialFunctor::mw_evaluateV not implemented"); }

template<typename T>
void RadialFunctor<T>::mw_evaluateVGL(const int iat,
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
                                      Vector<char, OffloadPinnedAllocator<char>>& transfer_buffer) const
{ throw std::runtime_error("RadialFunctor::mw_evaluateVGL not implemented"); }

template<typename T>
void RadialFunctor<T>::mw_updateVGL(const int iat,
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
                                    Vector<char, OffloadPinnedAllocator<char>>& transfer_buffer) const
{ throw std::runtime_error("RadialFunctor::mw_updateVGL not implemented"); }

template<typename T>
void RadialFunctor<T>::setCusp(real_type cusp)
{}

template<typename T>
void RadialFunctor<T>::setPeriodic(bool periodic)
{}

template<typename T>
bool RadialFunctor<T>::evaluateDerivatives(real_type r, std::vector<qmcplusplus::TinyVector<real_type, 3>>& derivs)
{ return false; }

template<typename T>
bool RadialFunctor<T>::evaluateDerivatives(real_type r, std::vector<real_type>& derivs)
{ return false; }

template<typename T>
void print(RadialFunctor<T>& func, std::ostream& os, double extent)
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

template struct RadialFunctor<float>;
template struct RadialFunctor<double>;
template void print<float>(RadialFunctor<float>& func, std::ostream& os, double extent);
template void print<double>(RadialFunctor<double>& func, std::ostream& os, double extent);

} // namespace qmcplusplus

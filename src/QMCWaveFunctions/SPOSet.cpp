//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Ken Esler, kpesler@gmail.com, University of Illinois at Urbana-Champaign
//                    Miguel Morales, moralessilva2@llnl.gov, Lawrence Livermore National Laboratory
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jaron T. Krogel, krogeljt@ornl.gov, Oak Ridge National Laboratory
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#include "SPOSet.h"
#include "Message/Communicate.h"
#include "Numerics/MatrixOperators.h"
#include "OhmmsData/AttributeSet.h"
#include "CPU/SIMD/inner_product.hpp"
#include "Utilities/ProgressReportEngine.h"
#include "hdf/hdf_archive.h"
#include <limits>

namespace qmcplusplus
{
namespace
{
template<typename T_OUT, typename T_IN>
inline T_OUT castValue(const T_IN& val)
{
  return static_cast<T_OUT>(val);
}

template<typename T_OUT, typename T_IN, unsigned D>
inline TinyVector<T_OUT, D> castGrad(const TinyVector<T_IN, D>& g)
{
  TinyVector<T_OUT, D> out;
  for (unsigned d = 0; d < D; ++d)
    out[d] = static_cast<T_OUT>(g[d]);
  return out;
}

template<typename T_OUT, typename T_IN>
void castVector(const Vector<T_IN>& src, Vector<T_OUT>& dst)
{
  assert(src.size() == dst.size());
  for (size_t i = 0; i < src.size(); ++i)
    dst[i] = castValue<T_OUT>(src[i]);
}

template<typename T_OUT, typename T_IN, unsigned D>
void castGradVector(const Vector<TinyVector<T_IN, D>>& src, Vector<TinyVector<T_OUT, D>>& dst)
{
  assert(src.size() == dst.size());
  for (size_t i = 0; i < src.size(); ++i)
    dst[i] = castGrad<T_OUT>(src[i]);
}

template<typename T_OUT, typename T_IN>
void castMatrix(const Matrix<T_IN>& src, Matrix<T_OUT>& dst)
{
  assert(src.rows() == dst.rows() && src.cols() == dst.cols());
  for (size_t i = 0; i < src.size(); ++i)
    dst.data()[i] = castValue<T_OUT>(src.data()[i]);
}

template<typename T_OUT, typename T_IN, unsigned D>
void castGradMatrix(const Matrix<TinyVector<T_IN, D>>& src, Matrix<TinyVector<T_OUT, D>>& dst)
{
  assert(src.rows() == dst.rows() && src.cols() == dst.cols());
  for (size_t i = 0; i < src.size(); ++i)
    dst.data()[i] = castGrad<T_OUT>(src.data()[i]);
}

template<typename T, typename VT>
void evaluateDetRatiosImpl(SPOSetT<T>& spo,
                           const VirtualParticleSet& VP,
                           typename SPOSetT<T>::template ValueVectorT<VT>& psi,
                           const typename SPOSetT<T>::template ValueVectorT<VT>& psiinv,
                           std::vector<typename SPOSetT<T>::ValueType>& ratios)
{
  assert(psi.size() == psiinv.size());
  for (int iat = 0; iat < VP.getTotalNum(); ++iat)
  {
    spo.evaluateValue(VP, iat, psi);
    ratios[iat] = castValue<typename SPOSetT<T>::ValueType>(simd::dot(psi.data(), psiinv.data(), psi.size()));
  }
}

template<typename T, typename VT>
void mw_evaluateDetRatiosImpl(const SPOSetT<T>& leader,
                              const RefVectorWithLeader<SPOSetT<T>>& spo_list,
                              const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
                              const RefVector<typename SPOSetT<T>::template ValueVectorT<VT>>& psi_list,
                              const std::vector<const VT*>& invRow_ptr_list,
                              std::vector<std::vector<typename SPOSetT<T>::ValueType>>& ratios_list)
{
  assert(&leader == &spo_list.getLeader());
  for (int iw = 0; iw < spo_list.size(); iw++)
  {
    Vector<VT> invRow(const_cast<VT*>(invRow_ptr_list[iw]), psi_list[iw].get().size());
    spo_list[iw].evaluateDetRatios(vp_list[iw], psi_list[iw], invRow, ratios_list[iw]);
  }
}

template<typename T, typename VT>
void mw_evaluateDetSpinorRatiosImpl(
    const SPOSetT<T>& leader,
    const RefVectorWithLeader<SPOSetT<T>>& spo_list,
    const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
    const RefVector<typename SPOSetT<T>::template ValueVectorT<VT>>& psi_list,
    const RefVector<std::pair<typename SPOSetT<T>::ValueVector, typename SPOSetT<T>::ValueVector>>&
        spinor_multiplier_list,
    const std::vector<const VT*>& invRow_ptr_list,
    std::vector<std::vector<typename SPOSetT<T>::ValueType>>& ratios_list)
{
  assert(&leader == &spo_list.getLeader());
  for (int iw = 0; iw < spo_list.size(); iw++)
  {
    Vector<VT> invRow(const_cast<VT*>(invRow_ptr_list[iw]), psi_list[iw].get().size());
    spo_list[iw].evaluateDetSpinorRatios(vp_list[iw], psi_list[iw], spinor_multiplier_list[iw], invRow,
                                         ratios_list[iw]);
  }
}

template<typename T, typename VT>
void mw_evaluateVGLandDetRatioGradsImpl(const SPOSetT<T>& leader,
                                        const RefVectorWithLeader<SPOSetT<T>>& spo_list,
                                        const RefVectorWithLeader<ParticleSet>& P_list,
                                        int iat,
                                        const std::vector<const VT*>& invRow_ptr_list,
                                        typename SPOSetT<T>::template OffloadMWVGLArrayT<VT>& phi_vgl_v,
                                        std::vector<VT>& ratios,
                                        std::vector<typename SPOSetT<T>::template GradTypeT<VT>>& grads)
{
  assert(&leader == &spo_list.getLeader());
  assert(phi_vgl_v.size(0) == SPOSetT<T>::DIM_VGL);
  assert(phi_vgl_v.size(1) == spo_list.size());
  const size_t nw             = spo_list.size();
  const size_t norb_requested = phi_vgl_v.size(2);
  typename SPOSetT<T>::template GradVectorT<VT> dphi_v(norb_requested);
  for (int iw = 0; iw < nw; iw++)
  {
    typename SPOSetT<T>::template ValueVectorT<VT> phi_v(phi_vgl_v.data_at(0, iw, 0), norb_requested);
    typename SPOSetT<T>::template ValueVectorT<VT> d2phi_v(phi_vgl_v.data_at(4, iw, 0), norb_requested);
    spo_list[iw].evaluateVGL(P_list[iw], iat, phi_v, dphi_v, d2phi_v);

    ratios[iw] = simd::dot(invRow_ptr_list[iw], phi_v.data(), norb_requested);
    grads[iw]  = simd::dot(invRow_ptr_list[iw], dphi_v.data(), norb_requested) / ratios[iw];

    // transpose the array of gradients to SoA in phi_vgl_v
    for (size_t idim = 0; idim < SPOSetT<T>::DIM; idim++)
    {
      VT* phi_g = phi_vgl_v.data_at(idim + 1, iw, 0);
      for (size_t iorb = 0; iorb < norb_requested; iorb++)
        phi_g[iorb] = dphi_v[iorb][idim];
    }
  }
  phi_vgl_v.updateTo();
}
} // namespace

template<typename T>
SPOSetT<T>::SPOSetT(const std::string& my_name, size_t size) : my_name_(my_name), OrbitalSetSize(size)
{}

template<typename T>
void SPOSetT<T>::extractOptimizableObjectRefs(UniqueOptObjRefs&)
{
  if (isOptimizable())
    throw std::logic_error("Bug!! " + getClassName() +
                           "::extractOptimizableObjectRefs "
                           "must be overloaded when the SPOSet is optimizable.");
}

template<typename T>
void SPOSetT<T>::checkOutVariables(const OptVariables& active)
{
  if (isOptimizable())
    throw std::logic_error("Bug!! " + getClassName() +
                           "::checkOutVariables "
                           "must be overloaded when the SPOSet is optimizable.");
}

template<typename T>
void SPOSetT<T>::evaluateValue(const ParticleSet& P, int iat, ValueVectorT<ValueAlias<float, ValueType>>& psi)
{
  ValueVectorT<DPValue> psi_dp(psi.size());
  evaluateValue(P, iat, psi_dp);
  castVector(psi_dp, psi);
}

template<typename T>
void SPOSetT<T>::evaluateValue(const ParticleSet& P, int iat, ValueVectorT<ValueAlias<double, ValueType>>& psi)
{
  throw std::runtime_error("Need specialization of " + getClassName() + "::evaluateValue for double precision.");
}

template<typename T>
void SPOSetT<T>::evaluateVGL(const ParticleSet& P,
                             int iat,
                             ValueVectorT<ValueAlias<float, ValueType>>& psi,
                             GradVectorT<ValueAlias<float, ValueType>>& dpsi,
                             ValueVectorT<ValueAlias<float, ValueType>>& d2psi)
{
  ValueVectorT<DPValue> psi_dp(psi.size());
  GradVectorT<DPValue> dpsi_dp(dpsi.size());
  ValueVectorT<DPValue> d2psi_dp(d2psi.size());
  evaluateVGL(P, iat, psi_dp, dpsi_dp, d2psi_dp);
  castVector(psi_dp, psi);
  castGradVector(dpsi_dp, dpsi);
  castVector(d2psi_dp, d2psi);
}

template<typename T>
void SPOSetT<T>::evaluateVGL(const ParticleSet& P,
                             int iat,
                             ValueVectorT<ValueAlias<double, ValueType>>& psi,
                             GradVectorT<ValueAlias<double, ValueType>>& dpsi,
                             ValueVectorT<ValueAlias<double, ValueType>>& d2psi)
{
  throw std::runtime_error("Need specialization of " + getClassName() + "::evaluateVGL for double precision.");
}

template<typename T>
void SPOSetT<T>::evaluateDetRatios(const VirtualParticleSet& VP,
                                   ValueVectorT<SPValue>& psi,
                                   const ValueVectorT<SPValue>& psiinv,
                                   std::vector<ValueType>& ratios)
{
  evaluateDetRatiosImpl<T, SPValue>(*this, VP, psi, psiinv, ratios);
}

template<typename T>
void SPOSetT<T>::evaluateDetRatios(const VirtualParticleSet& VP,
                                   ValueVectorT<DPValue>& psi,
                                   const ValueVectorT<DPValue>& psiinv,
                                   std::vector<ValueType>& ratios)
{
  evaluateDetRatiosImpl<T, DPValue>(*this, VP, psi, psiinv, ratios);
}

template<typename T>
void SPOSetT<T>::evaluateDetSpinorRatios(const VirtualParticleSet& VP,
                                         ValueVectorT<SPValue>& psi,
                                         const std::pair<ValueVector, ValueVector>& spinor_multiplier,
                                         const ValueVectorT<SPValue>& invrow,
                                         std::vector<ValueType>& ratios)
{
  ValueVectorT<DPValue> psi_dp(psi.size());
  ValueVectorT<DPValue> invrow_dp(invrow.size());
  castVector(invrow, invrow_dp);
  evaluateDetSpinorRatios(VP, psi_dp, spinor_multiplier, invrow_dp, ratios);
  castVector(psi_dp, psi);
}

template<typename T>
void SPOSetT<T>::evaluateDetSpinorRatios(const VirtualParticleSet& VP,
                                         ValueVectorT<DPValue>& psi,
                                         const std::pair<ValueVector, ValueVector>& spinor_multiplier,
                                         const ValueVectorT<DPValue>& invrow,
                                         std::vector<ValueType>& ratios)
{
  throw std::runtime_error("Need specialization of " + getClassName() +
                           "::evaluateDetSpinorRatios for double precision.");
}

template<typename T>
void SPOSetT<T>::mw_evaluateDetRatios(const RefVectorWithLeader<SPOSetT>& spo_list,
                                      const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
                                      const RefVector<ValueVectorT<SPValue>>& psi_list,
                                      const std::vector<const SPValue*>& invRow_ptr_list,
                                      std::vector<std::vector<ValueType>>& ratios_list) const
{
  mw_evaluateDetRatiosImpl(*this, spo_list, vp_list, psi_list, invRow_ptr_list, ratios_list);
}

template<typename T>
void SPOSetT<T>::mw_evaluateDetRatios(const RefVectorWithLeader<SPOSetT>& spo_list,
                                      const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
                                      const RefVector<ValueVectorT<DPValue>>& psi_list,
                                      const std::vector<const DPValue*>& invRow_ptr_list,
                                      std::vector<std::vector<ValueType>>& ratios_list) const
{
  mw_evaluateDetRatiosImpl(*this, spo_list, vp_list, psi_list, invRow_ptr_list, ratios_list);
}

template<typename T>
void SPOSetT<T>::mw_evaluateDetSpinorRatios(const RefVectorWithLeader<SPOSetT>& spo_list,
                                            const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
                                            const RefVector<ValueVectorT<SPValue>>& psi_list,
                                            const RefVector<std::pair<ValueVector, ValueVector>>& spinor_multiplier_list,
                                            const std::vector<const SPValue*>& invRow_ptr_list,
                                            std::vector<std::vector<ValueType>>& ratios_list) const
{
  mw_evaluateDetSpinorRatiosImpl(*this, spo_list, vp_list, psi_list, spinor_multiplier_list, invRow_ptr_list,
                                 ratios_list);
}

template<typename T>
void SPOSetT<T>::mw_evaluateDetSpinorRatios(const RefVectorWithLeader<SPOSetT>& spo_list,
                                            const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
                                            const RefVector<ValueVectorT<DPValue>>& psi_list,
                                            const RefVector<std::pair<ValueVector, ValueVector>>& spinor_multiplier_list,
                                            const std::vector<const DPValue*>& invRow_ptr_list,
                                            std::vector<std::vector<ValueType>>& ratios_list) const
{
  mw_evaluateDetSpinorRatiosImpl(*this, spo_list, vp_list, psi_list, spinor_multiplier_list, invRow_ptr_list,
                                 ratios_list);
}

template<typename T>
void SPOSetT<T>::evaluateVGL_spin(const ParticleSet& P,
                                  int iat,
                                  ValueVectorT<SPValue>& psi,
                                  GradVectorT<SPValue>& dpsi,
                                  ValueVectorT<SPValue>& d2psi,
                                  ValueVectorT<SPValue>& dspin)
{
  ValueVectorT<DPValue> psi_dp(psi.size());
  GradVectorT<DPValue> dpsi_dp(dpsi.size());
  ValueVectorT<DPValue> d2psi_dp(d2psi.size());
  ValueVectorT<DPValue> dspin_dp(dspin.size());
  evaluateVGL_spin(P, iat, psi_dp, dpsi_dp, d2psi_dp, dspin_dp);
  castVector(psi_dp, psi);
  castGradVector(dpsi_dp, dpsi);
  castVector(d2psi_dp, d2psi);
  castVector(dspin_dp, dspin);
}

template<typename T>
void SPOSetT<T>::evaluateVGL_spin(const ParticleSet& P,
                                  int iat,
                                  ValueVectorT<DPValue>& psi,
                                  GradVectorT<DPValue>& dpsi,
                                  ValueVectorT<DPValue>& d2psi,
                                  ValueVectorT<DPValue>& dspin)
{
  throw std::runtime_error("Need specialization of " + getClassName() + "::evaluateVGL_spin for double precision.");
}

template<typename T>
void SPOSetT<T>::mw_evaluateVGL(const RefVectorWithLeader<SPOSetT>& spo_list,
                                const RefVectorWithLeader<ParticleSet>& P_list,
                                int iat,
                                const RefVector<ValueVectorT<SPValue>>& psi_v_list,
                                const RefVector<GradVectorT<SPValue>>& dpsi_v_list,
                                const RefVector<ValueVectorT<SPValue>>& d2psi_v_list) const
{
  assert(this == &spo_list.getLeader());
  for (int iw = 0; iw < spo_list.size(); iw++)
    spo_list[iw].evaluateVGL(P_list[iw], iat, psi_v_list[iw], dpsi_v_list[iw], d2psi_v_list[iw]);
}

template<typename T>
void SPOSetT<T>::mw_evaluateVGL(const RefVectorWithLeader<SPOSetT>& spo_list,
                                const RefVectorWithLeader<ParticleSet>& P_list,
                                int iat,
                                const RefVector<ValueVectorT<DPValue>>& psi_v_list,
                                const RefVector<GradVectorT<DPValue>>& dpsi_v_list,
                                const RefVector<ValueVectorT<DPValue>>& d2psi_v_list) const
{
  assert(this == &spo_list.getLeader());
  for (int iw = 0; iw < spo_list.size(); iw++)
    spo_list[iw].evaluateVGL(P_list[iw], iat, psi_v_list[iw], dpsi_v_list[iw], d2psi_v_list[iw]);
}

template<typename T>
void SPOSetT<T>::mw_evaluateValue(const RefVectorWithLeader<SPOSetT>& spo_list,
                                  const RefVectorWithLeader<ParticleSet>& P_list,
                                  int iat,
                                  const RefVector<ValueVectorT<SPValue>>& psi_v_list) const
{
  assert(this == &spo_list.getLeader());
  for (int iw = 0; iw < spo_list.size(); iw++)
    spo_list[iw].evaluateValue(P_list[iw], iat, psi_v_list[iw]);
}

template<typename T>
void SPOSetT<T>::mw_evaluateValue(const RefVectorWithLeader<SPOSetT>& spo_list,
                                  const RefVectorWithLeader<ParticleSet>& P_list,
                                  int iat,
                                  const RefVector<ValueVectorT<DPValue>>& psi_v_list) const
{
  assert(this == &spo_list.getLeader());
  for (int iw = 0; iw < spo_list.size(); iw++)
    spo_list[iw].evaluateValue(P_list[iw], iat, psi_v_list[iw]);
}

template<typename T>
void SPOSetT<T>::mw_evaluateVGLWithSpin(const RefVectorWithLeader<SPOSetT>& spo_list,
                                        const RefVectorWithLeader<ParticleSet>& P_list,
                                        int iat,
                                        const RefVector<ValueVectorT<SPValue>>& psi_v_list,
                                        const RefVector<GradVectorT<SPValue>>& dpsi_v_list,
                                        const RefVector<ValueVectorT<SPValue>>& d2psi_v_list,
                                        OffloadMatrix<SPComplex>& mw_dspin) const
{
  throw std::runtime_error(getClassName() + "::mw_evaluateVGLWithSpin() for float precision is not supported. \n");
}

template<typename T>
void SPOSetT<T>::mw_evaluateVGLWithSpin(const RefVectorWithLeader<SPOSetT>& spo_list,
                                        const RefVectorWithLeader<ParticleSet>& P_list,
                                        int iat,
                                        const RefVector<ValueVectorT<DPValue>>& psi_v_list,
                                        const RefVector<GradVectorT<DPValue>>& dpsi_v_list,
                                        const RefVector<ValueVectorT<DPValue>>& d2psi_v_list,
                                        OffloadMatrix<DPComplex>& mw_dspin) const
{
  throw std::runtime_error(getClassName() + "::mw_evaluateVGLWithSpin() for double precision is not supported. \n");
}

template<typename T>
void SPOSetT<T>::mw_evaluateVGLandDetRatioGrads(const RefVectorWithLeader<SPOSetT>& spo_list,
                                                const RefVectorWithLeader<ParticleSet>& P_list,
                                                int iat,
                                                const std::vector<const SPValue*>& invRow_ptr_list,
                                                OffloadMWVGLArrayT<SPValue>& phi_vgl_v,
                                                std::vector<SPValue>& ratios,
                                                std::vector<GradTypeT<SPValue>>& grads) const
{
  mw_evaluateVGLandDetRatioGradsImpl(*this, spo_list, P_list, iat, invRow_ptr_list, phi_vgl_v, ratios, grads);
}

template<typename T>
void SPOSetT<T>::mw_evaluateVGLandDetRatioGrads(const RefVectorWithLeader<SPOSetT>& spo_list,
                                                const RefVectorWithLeader<ParticleSet>& P_list,
                                                int iat,
                                                const std::vector<const DPValue*>& invRow_ptr_list,
                                                OffloadMWVGLArrayT<DPValue>& phi_vgl_v,
                                                std::vector<DPValue>& ratios,
                                                std::vector<GradTypeT<DPValue>>& grads) const
{
  mw_evaluateVGLandDetRatioGradsImpl(*this, spo_list, P_list, iat, invRow_ptr_list, phi_vgl_v, ratios, grads);
}

template<typename T>
void SPOSetT<T>::mw_evaluateVGLandDetRatioGradsWithSpin(const RefVectorWithLeader<SPOSetT>& spo_list,
                                                        const RefVectorWithLeader<ParticleSet>& P_list,
                                                        int iat,
                                                        const std::vector<const SPValue*>& invRow_ptr_list,
                                                        OffloadMWVGLArrayT<SPValue>& phi_vgl_v,
                                                        std::vector<SPValue>& ratios,
                                                        std::vector<GradTypeT<SPValue>>& grads,
                                                        std::vector<SPValue>& spingrads) const
{
  throw std::runtime_error("Need specialization of " + getClassName() +
                           "::mw_evaluateVGLandDetRatioGradsWithSpin() for float precision. \n");
}

template<typename T>
void SPOSetT<T>::mw_evaluateVGLandDetRatioGradsWithSpin(const RefVectorWithLeader<SPOSetT>& spo_list,
                                                        const RefVectorWithLeader<ParticleSet>& P_list,
                                                        int iat,
                                                        const std::vector<const DPValue*>& invRow_ptr_list,
                                                        OffloadMWVGLArrayT<DPValue>& phi_vgl_v,
                                                        std::vector<DPValue>& ratios,
                                                        std::vector<GradTypeT<DPValue>>& grads,
                                                        std::vector<DPValue>& spingrads) const
{
  throw std::runtime_error("Need specialization of " + getClassName() +
                           "::mw_evaluateVGLandDetRatioGradsWithSpin() for double precision. \n");
}

template<typename T>
void SPOSetT<T>::evaluateThirdDeriv(const ParticleSet& P, int first, int last, GGGMatrix& grad_grad_grad_logdet)
{ throw std::runtime_error("Need specialization of SPOSet::evaluateThirdDeriv(). \n"); }

template<typename T>
void SPOSetT<T>::evaluate_notranspose_spin(const ParticleSet& P,
                                           int first,
                                           int last,
                                           ValueMatrixT<SPValue>& logdet,
                                           GradMatrixT<SPValue>& dlogdet,
                                           ValueMatrixT<SPValue>& d2logdet,
                                           ValueMatrixT<SPValue>& dspinlogdet)
{
  ValueMatrixT<DPValue> logdet_dp(logdet.rows(), logdet.cols());
  GradMatrixT<DPValue> dlogdet_dp(dlogdet.rows(), dlogdet.cols());
  ValueMatrixT<DPValue> d2logdet_dp(d2logdet.rows(), d2logdet.cols());
  ValueMatrixT<DPValue> dspinlogdet_dp(dspinlogdet.rows(), dspinlogdet.cols());
  evaluate_notranspose_spin(P, first, last, logdet_dp, dlogdet_dp, d2logdet_dp, dspinlogdet_dp);
  castMatrix(logdet_dp, logdet);
  castGradMatrix(dlogdet_dp, dlogdet);
  castMatrix(d2logdet_dp, d2logdet);
  castMatrix(dspinlogdet_dp, dspinlogdet);
}

template<typename T>
void SPOSetT<T>::evaluate_notranspose_spin(const ParticleSet& P,
                                           int first,
                                           int last,
                                           ValueMatrixT<DPValue>& logdet,
                                           GradMatrixT<DPValue>& dlogdet,
                                           ValueMatrixT<DPValue>& d2logdet,
                                           ValueMatrixT<DPValue>& dspinlogdet)
{
  throw std::runtime_error("Need specialization of " + getClassName() +
                           "::evaluate_notranspose_spin for double precision.\n");
}

template<typename T>
void SPOSetT<T>::mw_evaluate_notranspose(const RefVectorWithLeader<SPOSetT>& spo_list,
                                         const RefVectorWithLeader<ParticleSet>& P_list,
                                         int first,
                                         int last,
                                         const RefVector<ValueMatrixT<SPValue>>& logdet_list,
                                         const RefVector<GradMatrixT<SPValue>>& dlogdet_list,
                                         const RefVector<ValueMatrixT<SPValue>>& d2logdet_list) const
{
  assert(this == &spo_list.getLeader());
  for (int iw = 0; iw < spo_list.size(); iw++)
    spo_list[iw].evaluate_notranspose(P_list[iw], first, last, logdet_list[iw], dlogdet_list[iw], d2logdet_list[iw]);
}

template<typename T>
void SPOSetT<T>::mw_evaluate_notranspose(const RefVectorWithLeader<SPOSetT>& spo_list,
                                         const RefVectorWithLeader<ParticleSet>& P_list,
                                         int first,
                                         int last,
                                         const RefVector<ValueMatrixT<DPValue>>& logdet_list,
                                         const RefVector<GradMatrixT<DPValue>>& dlogdet_list,
                                         const RefVector<ValueMatrixT<DPValue>>& d2logdet_list) const
{
  assert(this == &spo_list.getLeader());
  for (int iw = 0; iw < spo_list.size(); iw++)
    spo_list[iw].evaluate_notranspose(P_list[iw], first, last, logdet_list[iw], dlogdet_list[iw], d2logdet_list[iw]);
}

template<typename T>
void SPOSetT<T>::evaluate_notranspose(const ParticleSet& P,
                                      int first,
                                      int last,
                                      ValueMatrixT<ValueAlias<float, ValueType>>& logdet,
                                      GradMatrixT<ValueAlias<float, ValueType>>& dlogdet,
                                      ValueMatrixT<ValueAlias<float, ValueType>>& d2logdet)
{
  ValueMatrixT<DPValue> logdet_dp(logdet.rows(), logdet.cols());
  GradMatrixT<DPValue> dlogdet_dp(dlogdet.rows(), dlogdet.cols());
  ValueMatrixT<DPValue> d2logdet_dp(d2logdet.rows(), d2logdet.cols());
  evaluate_notranspose(P, first, last, logdet_dp, dlogdet_dp, d2logdet_dp);
  castMatrix(logdet_dp, logdet);
  castGradMatrix(dlogdet_dp, dlogdet);
  castMatrix(d2logdet_dp, d2logdet);
}

template<typename T>
void SPOSetT<T>::evaluate_notranspose(const ParticleSet& P,
                                      int first,
                                      int last,
                                      ValueMatrixT<ValueAlias<double, ValueType>>& logdet,
                                      GradMatrixT<ValueAlias<double, ValueType>>& dlogdet,
                                      ValueMatrixT<ValueAlias<double, ValueType>>& d2logdet)
{
  throw std::runtime_error("Need specialization of " + getClassName() + "::evaluate_notranspose for double precision.\n");
}

template<typename T>
void SPOSetT<T>::evaluate_notranspose(const ParticleSet& P,
                                      int first,
                                      int last,
                                      ValueMatrixT<SPValue>& logdet,
                                      GradMatrixT<SPValue>& dlogdet,
                                      HessMatrix& grad_grad_logdet)
{
  ValueMatrixT<DPValue> logdet_dp(logdet.rows(), logdet.cols());
  GradMatrixT<DPValue> dlogdet_dp(dlogdet.rows(), dlogdet.cols());
  evaluate_notranspose(P, first, last, logdet_dp, dlogdet_dp, grad_grad_logdet);
  castMatrix(logdet_dp, logdet);
  castGradMatrix(dlogdet_dp, dlogdet);
}

template<typename T>
void SPOSetT<T>::evaluate_notranspose(const ParticleSet& P,
                                      int first,
                                      int last,
                                      ValueMatrixT<DPValue>& logdet,
                                      GradMatrixT<DPValue>& dlogdet,
                                      HessMatrix& grad_grad_logdet)
{ throw std::runtime_error("Need specialization of SPOSet::evaluate_notranspose() for grad_grad_logdet. \n"); }

template<typename T>
void SPOSetT<T>::evaluate_notranspose(const ParticleSet& P,
                                      int first,
                                      int last,
                                      ValueMatrix& logdet,
                                      GradMatrix& dlogdet,
                                      HessMatrix& grad_grad_logdet,
                                      GGGMatrix& grad_grad_grad_logdet)
{ throw std::runtime_error("Need specialization of SPOSet::evaluate_notranspose() for grad_grad_grad_logdet. \n"); }


template<typename T>
std::unique_ptr<SPOSetT<T>> SPOSetT<T>::makeClone() const
{ throw std::runtime_error("Missing  SPOSetT<T>::makeClone for " + getClassName()); }

template<typename T>
void SPOSetT<T>::basic_report(const std::string& pad) const
{
  app_log() << pad << "size = " << size() << std::endl;
  app_log() << pad << "state info:" << std::endl;
  //states.report(pad+"  ");
  app_log().flush();
}

template<typename T>
void SPOSetT<T>::evaluateVGH(const ParticleSet& P,
                             int iat,
                             ValueVector& psi,
                             GradVector& dpsi,
                             HessVector& grad_grad_psi)
{
  throw std::runtime_error("Need specialization of " + getClassName() +
                           "::evaluate(P,iat,psi,dpsi,dhpsi) (vector quantities)\n");
}

template<typename T>
void SPOSetT<T>::evaluateVGHGH(const ParticleSet& P,
                               int iat,
                               ValueVector& psi,
                               GradVector& dpsi,
                               HessVector& grad_grad_psi,
                               GGGVector& grad_grad_grad_psi)
{
  throw std::runtime_error("Need specialization of " + getClassName() +
                           "::evaluate(P,iat,psi,dpsi,dhpsi,dghpsi) (vector quantities)\n");
}

template<typename T>
void SPOSetT<T>::applyRotation(const ValueMatrix& rot_mat, bool use_stored_copy)
{
  if (isRotationSupported())
    throw std::logic_error("Bug!! " + getClassName() +
                           "::applyRotation "
                           "must be overloaded when the SPOSet supports rotation.");
  else
    throw std::logic_error("Bug!! " + getClassName() +
                           "::applyRotation "
                           "gets called while the SPOSet doesn't support rotation.");
}

template<typename T>
void SPOSetT<T>::evaluateDerivatives(ParticleSet& P,
                                     const ParticleSet::ParticleGradient& G,
                                     const ParticleSet::ParticleLaplacian& L,
                                     const OptVariables& optvars,
                                     Vector<ValueType>& dlogpsi,
                                     Vector<ValueType>& dhpsioverpsi,
                                     const int& FirstIndex,
                                     const int& LastIndex)
{
  if (isOptimizable())
    throw std::logic_error("Bug!! " + getClassName() +
                           "::evaluateDerivatives "
                           "must be overloaded when the SPOSet is optimizable.");
}

template<typename T>
void SPOSetT<T>::evaluateDerivativesWF(ParticleSet& P,
                                       const OptVariables& optvars,
                                       Vector<ValueType>& dlogpsi,
                                       int FirstIndex,
                                       int LastIndex)
{
  if (isOptimizable())
    throw std::logic_error("Bug!! " + getClassName() +
                           "::evaluateDerivativesWF "
                           "must be overloaded when the SPOSet is optimizable.");
}

template<typename T>
void SPOSetT<T>::evaluateWeightedDerivRatios(const VirtualParticleSet& VP,
                                             const OptVariables& optvars,
                                             const std::vector<ValueType>& weights,
                                             const std::vector<ValueType>& comp_ratios,
                                             Vector<ValueType>& dhpsioverpsi,
                                             int FirstIndex,
                                             int LastIndex)
{
  if (isOptimizable())
    throw std::logic_error("Bug!! " + getClassName() +
                           "::evaluateWeightedDerivRatios "
                           "must be overloaded when the SPOSet is optimizable.");
}

template<typename T>
void SPOSetT<T>::evaluateWeightedSpinorDerivRatios(const VirtualParticleSet& VP,
                                                   const std::pair<ValueVector, ValueVector>& spinor_multiplier,
                                                   const OptVariables& optvars,
                                                   ValueVectorT<SPValue>& psi,
                                                   const ValueVectorT<SPValue>& psiinv,
                                                   const std::vector<ValueType>& weights,
                                                   const std::vector<ValueType>& comp_ratios,
                                                   Vector<ValueType>& dhpsioverpsi,
                                                   int FirstIndex,
                                                   int LastIndex)
{
  ValueVectorT<DPValue> psi_dp(psi.size());
  ValueVectorT<DPValue> psiinv_dp(psiinv.size());
  castVector(psiinv, psiinv_dp);
  evaluateWeightedSpinorDerivRatios(VP, spinor_multiplier, optvars, psi_dp, psiinv_dp, weights, comp_ratios,
                                    dhpsioverpsi, FirstIndex, LastIndex);
  castVector(psi_dp, psi);
}

template<typename T>
void SPOSetT<T>::evaluateWeightedSpinorDerivRatios(const VirtualParticleSet& VP,
                                                   const std::pair<ValueVector, ValueVector>& spinor_multiplier,
                                                   const OptVariables& optvars,
                                                   ValueVectorT<DPValue>& psi,
                                                   const ValueVectorT<DPValue>& psiinv,
                                                   const std::vector<ValueType>& weights,
                                                   const std::vector<ValueType>& comp_ratios,
                                                   Vector<ValueType>& dhpsioverpsi,
                                                   int FirstIndex,
                                                   int LastIndex)
{
  if (isOptimizable())
    throw std::logic_error("Bug!! " + getClassName() +
                           "::evaluateWeightedSpinorDerivRatios "
                           "must be overloaded when the SPOSet is optimizable.");
}


/** Evaluate the derivative of the optimized orbitals with respect to the parameters
   *  this is used only for MSD, to be refined for better serving both single and multi SD
   */
template<typename T>
void SPOSetT<T>::evaluateDerivatives(ParticleSet& P,
                                     const ParticleSet::ParticleGradient& G,
                                     const ParticleSet::ParticleLaplacian& L,
                                     const OptVariables& optvars,
                                     Vector<ValueType>& dlogpsi,
                                     Vector<ValueType>& dhpsioverpsi,
                                     const ValueType& psiCurrent,
                                     const std::vector<ValueType>& Coeff,
                                     const std::vector<size_t>& C2node_up,
                                     const std::vector<size_t>& C2node_dn,
                                     const ValueVector& detValues_up,
                                     const ValueVector& detValues_dn,
                                     const GradMatrix& grads_up,
                                     const GradMatrix& grads_dn,
                                     const ValueMatrix& lapls_up,
                                     const ValueMatrix& lapls_dn,
                                     const ValueMatrix& M_up,
                                     const ValueMatrix& M_dn,
                                     const ValueMatrix& Minv_up,
                                     const ValueMatrix& Minv_dn,
                                     const GradMatrix& B_grad,
                                     const ValueMatrix& B_lapl,
                                     const std::vector<int>& detData_up,
                                     const size_t N1,
                                     const size_t N2,
                                     const size_t NP1,
                                     const size_t NP2,
                                     const std::vector<std::vector<int>>& lookup_tbl)
{
  if (isOptimizable())
    throw std::logic_error("Bug!! " + getClassName() +
                           "::evaluateDerivatives "
                           "must be overloaded when the SPOSet is optimizable.");
}

/** Evaluate the derivative of the optimized orbitals with respect to the parameters
   *  this is used only for MSD, to be refined for better serving both single and multi SD
   */
template<typename T>
void SPOSetT<T>::evaluateDerivativesWF(ParticleSet& P,
                                       const OptVariables& optvars,
                                       Vector<ValueType>& dlogpsi,
                                       const FullPrecValue& psiCurrent,
                                       const std::vector<ValueType>& Coeff,
                                       const std::vector<size_t>& C2node_up,
                                       const std::vector<size_t>& C2node_dn,
                                       const ValueVector& detValues_up,
                                       const ValueVector& detValues_dn,
                                       const ValueMatrix& M_up,
                                       const ValueMatrix& M_dn,
                                       const ValueMatrix& Minv_up,
                                       const ValueMatrix& Minv_dn,
                                       const std::vector<int>& detData_up,
                                       const std::vector<std::vector<int>>& lookup_tbl)
{
  if (isOptimizable())
    throw std::logic_error("Bug!! " + getClassName() +
                           "::evaluateDerivativesWF "
                           "must be overloaded when the SPOSet is optimizable.");
}


template<typename T>
void SPOSetT<T>::evaluateGradSource(const ParticleSet& P,
                                    int first,
                                    int last,
                                    const ParticleSet& source,
                                    int iat_src,
                                    GradMatrix& gradphi)
{
  if (hasIonDerivs())
    throw std::logic_error("Bug!! " + getClassName() +
                           "::evaluateGradSource "
                           "must be overloaded when the SPOSet has ion derivatives.");
}

template<typename T>
void SPOSetT<T>::evaluateGradSource(const ParticleSet& P,
                                    int first,
                                    int last,
                                    const ParticleSet& source,
                                    int iat_src,
                                    GradMatrix& grad_phi,
                                    HessMatrix& grad_grad_phi,
                                    GradMatrix& grad_lapl_phi)
{
  if (hasIonDerivs())
    throw std::logic_error("Bug!! " + getClassName() +
                           "::evaluateGradSource "
                           "must be overloaded when the SPOSet has ion derivatives.");
}

template<typename T>
void SPOSetT<T>::evaluateGradSourceRow(const ParticleSet& P,
                                       int iel,
                                       const ParticleSet& source,
                                       int iat_src,
                                       GradVector& gradphi)
{
  if (hasIonDerivs())
    throw std::logic_error("Bug!! " + getClassName() +
                           "::evaluateGradSourceRow "
                           "must be overloaded when the SPOSet has ion derivatives.");
}

template<typename T>
void SPOSetT<T>::evaluateGradStrain(const ParticleSet& P,
                                    int first,
                                    int last,
                                    const int mu,
                                    const int nu,
                                    ValueMatrix& dstrain_phi)
{
  for (int i = 0; i < last - first; ++i)
    for (int jorb = 0; jorb < dstrain_phi.cols(); ++jorb)
      dstrain_phi(i, jorb) = ValueType(0.0);
}

template<typename T>
void SPOSetT<T>::evaluateGradStrain(const ParticleSet& P,
                                    int first,
                                    int last,
                                    const int mu,
                                    const int nu,
                                    ValueMatrix& dstrain_phi,
                                    GradMatrix& dstrain_gradphi,
                                    ValueMatrix& dstrain_laplphi)
{
  for (int iat = first, i = 0; iat < last; ++iat, ++i)
  {
    ValueVector psi_row(dstrain_phi.cols());
    GradVector grad_row(dstrain_gradphi.cols());
    HessVector hess_row(dstrain_laplphi.cols());

    evaluateVGH(P, iat, psi_row, grad_row, hess_row);

    for (int jorb = 0; jorb < dstrain_phi.cols(); ++jorb)
    {
      dstrain_phi(i, jorb) = ValueType(0.0);

      dstrain_gradphi(i, jorb)     = GradType();
      dstrain_gradphi(i, jorb)[mu] = -grad_row[jorb][nu];

      dstrain_laplphi(i, jorb) = ValueType(-2.0) * hess_row[jorb](mu, nu);
    }
  }
}

template<typename T>
void SPOSetT<T>::evaluateGradStrainAll(const ParticleSet& P,
                                       int first,
                                       int last,
                                       StrainValueMatrices& dstrain_phi,
                                       StrainGradMatrices& dstrain_gradphi,
                                       StrainValueMatrices& dstrain_laplphi)
{
  const int norbs = dstrain_phi[0].cols();
  ValueVector psi_row(norbs);
  GradVector grad_row(norbs);
  HessVector hess_row(norbs);
  for (int iat = first, i = 0; iat < last; ++iat, ++i)
  {
    evaluateVGH(P, iat, psi_row, grad_row, hess_row);
    for (int mu = 0; mu < OHMMS_DIM; ++mu)
      for (int nu = 0; nu < OHMMS_DIM; ++nu)
      {
        const int c = mu * OHMMS_DIM + nu;
        for (int jorb = 0; jorb < norbs; ++jorb)
        {
          dstrain_phi[c](i, jorb) = ValueType(0.0);

          dstrain_gradphi[c](i, jorb)     = GradType();
          dstrain_gradphi[c](i, jorb)[mu] = -grad_row[jorb][nu];

          dstrain_laplphi[c](i, jorb) = ValueType(-2.0) * hess_row[jorb](mu, nu);
        }
      }
  }
}


template<typename T>
void SPOSetT<T>::evaluate_spin(const ParticleSet& P, int iat, ValueVectorT<SPValue>& psi, ValueVectorT<SPValue>& dpsi)
{
  ValueVectorT<DPValue> psi_dp(psi.size());
  ValueVectorT<DPValue> dpsi_dp(dpsi.size());
  evaluate_spin(P, iat, psi_dp, dpsi_dp);
  castVector(psi_dp, psi);
  castVector(dpsi_dp, dpsi);
}

template<typename T>
void SPOSetT<T>::evaluate_spin(const ParticleSet& P, int iat, ValueVectorT<DPValue>& psi, ValueVectorT<DPValue>& dpsi)
{
  throw std::runtime_error("Need specialization of " + getClassName() + "::evaluate_spin for double precision.\n");
}

#if !defined(MIXED_PRECISION)
template class SPOSetT<double>;
template class SPOSetT<std::complex<double>>;
#endif
template class SPOSetT<float>;
template class SPOSetT<std::complex<float>>;


} // namespace qmcplusplus

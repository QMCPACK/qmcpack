//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2019 QMCPACK developers.
//
// File developed by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
//////////////////////////////////////////////////////////////////////////////////////


/** @file HybridRepReal.h
 *
 * hold HybridRepReal
 */
#ifndef QMCPLUSPLUS_HYBRIDREP_REAL_H
#define QMCPLUSPLUS_HYBRIDREP_REAL_H

#include "QMCWaveFunctions/BsplineFactory/HybridRepCenterOrbitals.h"
#include "CPU/SIMD/inner_product.hpp"
#include "BsplineSet.h"

namespace qmcplusplus
{
/** hybrid representation orbitals combining B-spline orbitals on a grid and atomic centered orbitals.
 * @tparam SPLINEBASE B-spline orbital class.
 *
 * Only works with SPLINEBASE class containing real splines
 */
template<typename SPLINEBASE>
class HybridRepReal : public SPLINEBASE, private HybridRepCenterOrbitals<typename SPLINEBASE::DataType>
{
public:
  using SplineBase       = SPLINEBASE;
  using HYBRIDBASE       = HybridRepCenterOrbitals<typename SPLINEBASE::DataType>;
  using ST               = typename SPLINEBASE::DataType;
  using DataType         = typename SPLINEBASE::DataType;
  using PointType        = typename SPLINEBASE::PointType;
  using SingleSplineType = typename SPLINEBASE::SingleSplineType;
  using RealType         = typename SPLINEBASE::RealType;
  // types for evaluation results
  using typename SPLINEBASE::DPValue;
  using typename SPLINEBASE::GGGVector;
  using typename SPLINEBASE::GradMatrix;
  using typename SPLINEBASE::GradType;
  using typename SPLINEBASE::GradVector;
  using typename SPLINEBASE::HessVector;
  using typename SPLINEBASE::OffloadMWVGLArray;
  using typename SPLINEBASE::SPValue;
  using typename SPLINEBASE::ValueMatrix;
  using typename SPLINEBASE::ValueType;
  using typename SPLINEBASE::ValueVector;
  template<typename DT>
  using ValueVectorT = typename SPLINEBASE::template ValueVectorT<DT>;
  template<typename DT>
  using ValueMatrixT = typename SPLINEBASE::template ValueMatrixT<DT>;
  template<typename DT>
  using GradVectorT = typename SPLINEBASE::template GradVectorT<DT>;
  template<typename DT>
  using GradMatrixT = typename SPLINEBASE::template GradMatrixT<DT>;
  template<typename DT>
  using GradTypeT = typename SPLINEBASE::template GradTypeT<DT>;
  template<typename DT>
  using OffloadMWVGLArrayT = typename SPLINEBASE::template OffloadMWVGLArrayT<DT>;

private:
  using typename HYBRIDBASE::Region;

  template<typename VT>
  struct AOScratch
  {
    ValueVectorT<VT> psi_AO, d2psi_AO;
    GradVectorT<VT> dpsi_AO;
  };
  AOScratch<SPValue> ao_scratch_sp_;
  AOScratch<DPValue> ao_scratch_dp_;

  template<typename VT>
  AOScratch<VT>& getAOScratch()
  {
    if constexpr (std::is_same_v<VT, SPValue>)
      return ao_scratch_sp_;
    else
      return ao_scratch_dp_;
  }

  Matrix<ST, aligned_allocator<ST>> multi_myV;
  typename HYBRIDBASE::LocationSmoothingInfo info;

  using SPLINEBASE::HalfG;
  using SPLINEBASE::myG;
  using SPLINEBASE::myH;
  using SPLINEBASE::myL;
  using SPLINEBASE::myV;
  using SPLINEBASE::prim_lattice_;

public:
  HybridRepReal(const std::string& my_name,
                size_t size,
                const Lattice& prim_lattice,
                std::unique_ptr<MultiBsplineBase<ST>>&& multi_spline)
      : SPLINEBASE(my_name, size, prim_lattice, std::move(multi_spline))
  {}

  HYBRIDBASE& getHybridRepCenterOrbitals() { return *this; }

  bool isRotationSupported() const override { return SPLINEBASE::isRotationSupported(); }
  void storeParamsBeforeRotation() override
  {
    SPLINEBASE::storeParamsBeforeRotation();
    HYBRIDBASE::storeParamsBeforeRotation();
  }
  void applyRotation(const ValueMatrix& rot_mat, bool use_stored_copy) override
  {
    SPLINEBASE::applyRotation(rot_mat, use_stored_copy);
    HYBRIDBASE::applyRotation(rot_mat, use_stored_copy);
  }

  std::string getClassName() const final { return "Hybrid" + SPLINEBASE::getClassName(); }
  std::string getKeyword() const final { return "Hybrid" + SPLINEBASE::getKeyword(); }
  bool isOMPoffload() const final { return false; }

  std::unique_ptr<SPOSet> makeClone() const override { return std::make_unique<HybridRepReal>(*this); }

private:
  template<typename VT>
  void evaluateValueImpl(const ParticleSet& P, const int iat, ValueVectorT<VT>& psi)
  {
    HYBRIDBASE::evaluate_v(P, iat, myV, info);
    if (info.region == Region::INTER)
      SPLINEBASE::evaluateValue(P, iat, psi);
    else if (info.region == Region::INSIDE)
    {
      int bc_sign = HYBRIDBASE::get_bc_sign(P.activeR(iat), info.r_image, prim_lattice_, HalfG);
      SPLINEBASE::template assign_v<VT>(bc_sign, myV, psi, 0, myV.size());
    }
    else
    {
      auto& psi_AO = getAOScratch<VT>().psi_AO;
      psi_AO.resize(psi.size());
      int bc_sign = HYBRIDBASE::get_bc_sign(P.activeR(iat), info.r_image, prim_lattice_, HalfG);
      SPLINEBASE::template assign_v<VT>(bc_sign, myV, psi_AO, 0, myV.size());
      SPLINEBASE::evaluateValue(P, iat, psi);
      HYBRIDBASE::interpolate_buffer_v(psi, psi_AO, info.f);
    }
  }

  template<typename VT>
  void evaluateDetRatiosImpl(const VirtualParticleSet& VP,
                             ValueVectorT<VT>& psi,
                             const ValueVectorT<VT>& psiinv,
                             std::vector<ValueType>& ratios)
  {
    if (VP.isOnSphere() && HYBRIDBASE::is_VP_batching_safe(VP))
    {
      // resize scratch space
      auto& psi_AO = getAOScratch<VT>().psi_AO;
      psi_AO.resize(psi.size());
      if (multi_myV.rows() < VP.getTotalNum())
        multi_myV.resize(VP.getTotalNum(), myV.size());
      std::vector<int> bc_signs(VP.getTotalNum());
      HYBRIDBASE::evaluateValuesR2R(VP, prim_lattice_, HalfG, multi_myV, bc_signs, info);
      for (int iat = 0; iat < VP.getTotalNum(); ++iat)
      {
        if (info.region == Region::INTER)
          SPLINEBASE::evaluateValue(VP, iat, psi);
        else if (info.region == Region::INSIDE)
        {
          Vector<ST, aligned_allocator<ST>> myV_one(multi_myV[iat], myV.size());
          SPLINEBASE::template assign_v<VT>(bc_signs[iat], myV_one, psi, 0, myV.size());
        }
        else
        {
          Vector<ST, aligned_allocator<ST>> myV_one(multi_myV[iat], myV.size());
          SPLINEBASE::template assign_v<VT>(bc_signs[iat], myV_one, psi_AO, 0, myV.size());
          SPLINEBASE::evaluateValue(VP, iat, psi);
          HYBRIDBASE::interpolate_buffer_v(psi, psi_AO, info.f);
        }
        ratios[iat] = static_cast<ValueType>(simd::dot(psi.data(), psiinv.data(), psi.size()));
      }
    }
    else
      for (int iat = 0; iat < VP.getTotalNum(); ++iat)
      {
        evaluateValueImpl<VT>(VP, iat, psi);
        ratios[iat] = static_cast<ValueType>(simd::dot(psi.data(), psiinv.data(), psi.size()));
      }
  }

  template<typename VT>
  void evaluateVGLImpl(const ParticleSet& P,
                       const int iat,
                       ValueVectorT<VT>& psi,
                       GradVectorT<VT>& dpsi,
                       ValueVectorT<VT>& d2psi)
  {
    HYBRIDBASE::evaluate_vgl(P, iat, myV, myG, myL, info);
    if (info.region == Region::INTER)
      SPLINEBASE::evaluateVGL(P, iat, psi, dpsi, d2psi);
    else if (info.region == Region::INSIDE)
      SPLINEBASE::template assign_vgl_from_l<VT>(HYBRIDBASE::get_bc_sign(P.activeR(iat), info.r_image, prim_lattice_, HalfG),
                                                 psi, dpsi, d2psi);
    else
    {
      auto& scratch = getAOScratch<VT>();
      scratch.psi_AO.resize(psi.size());
      scratch.dpsi_AO.resize(psi.size());
      scratch.d2psi_AO.resize(psi.size());
      int bc_sign = HYBRIDBASE::get_bc_sign(P.activeR(iat), info.r_image, prim_lattice_, HalfG);
      SPLINEBASE::template assign_vgl_from_l<VT>(bc_sign, scratch.psi_AO, scratch.dpsi_AO, scratch.d2psi_AO);
      SPLINEBASE::evaluateVGL(P, iat, psi, dpsi, d2psi);
      HYBRIDBASE::interpolate_buffer_vgl(psi, dpsi, d2psi, scratch.psi_AO, scratch.dpsi_AO, scratch.d2psi_AO, info);
    }
  }

public:
  void evaluateValue(const ParticleSet& P, const int iat, ValueVectorT<SPValue>& psi) override
  { evaluateValueImpl<SPValue>(P, iat, psi); }
  void evaluateValue(const ParticleSet& P, const int iat, ValueVectorT<DPValue>& psi) override
  { evaluateValueImpl<DPValue>(P, iat, psi); }

  void evaluateDetRatios(const VirtualParticleSet& VP,
                         ValueVectorT<SPValue>& psi,
                         const ValueVectorT<SPValue>& psiinv,
                         std::vector<ValueType>& ratios) override
  { evaluateDetRatiosImpl<SPValue>(VP, psi, psiinv, ratios); }
  void evaluateDetRatios(const VirtualParticleSet& VP,
                         ValueVectorT<DPValue>& psi,
                         const ValueVectorT<DPValue>& psiinv,
                         std::vector<ValueType>& ratios) override
  { evaluateDetRatiosImpl<DPValue>(VP, psi, psiinv, ratios); }

  void mw_evaluateDetRatios(const RefVectorWithLeader<SPOSet>& spo_list,
                            const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
                            const RefVector<ValueVectorT<SPValue>>& psi_list,
                            const std::vector<const SPValue*>& invRow_ptr_list,
                            std::vector<std::vector<ValueType>>& ratios_list) const final
  { BsplineSet::mw_evaluateDetRatios(spo_list, vp_list, psi_list, invRow_ptr_list, ratios_list); }
  void mw_evaluateDetRatios(const RefVectorWithLeader<SPOSet>& spo_list,
                            const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
                            const RefVector<ValueVectorT<DPValue>>& psi_list,
                            const std::vector<const DPValue*>& invRow_ptr_list,
                            std::vector<std::vector<ValueType>>& ratios_list) const final
  { BsplineSet::mw_evaluateDetRatios(spo_list, vp_list, psi_list, invRow_ptr_list, ratios_list); }

  void evaluateVGL(const ParticleSet& P,
                   const int iat,
                   ValueVectorT<SPValue>& psi,
                   GradVectorT<SPValue>& dpsi,
                   ValueVectorT<SPValue>& d2psi) override
  { evaluateVGLImpl<SPValue>(P, iat, psi, dpsi, d2psi); }
  void evaluateVGL(const ParticleSet& P,
                   const int iat,
                   ValueVectorT<DPValue>& psi,
                   GradVectorT<DPValue>& dpsi,
                   ValueVectorT<DPValue>& d2psi) override
  { evaluateVGLImpl<DPValue>(P, iat, psi, dpsi, d2psi); }

  void mw_evaluateVGL(const RefVectorWithLeader<SPOSet>& sa_list,
                      const RefVectorWithLeader<ParticleSet>& P_list,
                      int iat,
                      const RefVector<ValueVectorT<SPValue>>& psi_v_list,
                      const RefVector<GradVectorT<SPValue>>& dpsi_v_list,
                      const RefVector<ValueVectorT<SPValue>>& d2psi_v_list) const final
  { BsplineSet::mw_evaluateVGL(sa_list, P_list, iat, psi_v_list, dpsi_v_list, d2psi_v_list); }
  void mw_evaluateVGL(const RefVectorWithLeader<SPOSet>& sa_list,
                      const RefVectorWithLeader<ParticleSet>& P_list,
                      int iat,
                      const RefVector<ValueVectorT<DPValue>>& psi_v_list,
                      const RefVector<GradVectorT<DPValue>>& dpsi_v_list,
                      const RefVector<ValueVectorT<DPValue>>& d2psi_v_list) const final
  { BsplineSet::mw_evaluateVGL(sa_list, P_list, iat, psi_v_list, dpsi_v_list, d2psi_v_list); }

  void mw_evaluateVGLandDetRatioGrads(const RefVectorWithLeader<SPOSet>& spo_list,
                                      const RefVectorWithLeader<ParticleSet>& P_list,
                                      int iat,
                                      const std::vector<const SPValue*>& invRow_ptr_list,
                                      OffloadMWVGLArrayT<SPValue>& phi_vgl_v,
                                      std::vector<SPValue>& ratios,
                                      std::vector<GradTypeT<SPValue>>& grads) const final
  { BsplineSet::mw_evaluateVGLandDetRatioGrads(spo_list, P_list, iat, invRow_ptr_list, phi_vgl_v, ratios, grads); }
  void mw_evaluateVGLandDetRatioGrads(const RefVectorWithLeader<SPOSet>& spo_list,
                                      const RefVectorWithLeader<ParticleSet>& P_list,
                                      int iat,
                                      const std::vector<const DPValue*>& invRow_ptr_list,
                                      OffloadMWVGLArrayT<DPValue>& phi_vgl_v,
                                      std::vector<DPValue>& ratios,
                                      std::vector<GradTypeT<DPValue>>& grads) const final
  { BsplineSet::mw_evaluateVGLandDetRatioGrads(spo_list, P_list, iat, invRow_ptr_list, phi_vgl_v, ratios, grads); }

  void evaluateVGH(const ParticleSet& P,
                   const int iat,
                   ValueVector& psi,
                   GradVector& dpsi,
                   HessVector& grad_grad_psi) override
  {
    APP_ABORT("HybridRepReal::evaluateVGH not implemented!");
    HYBRIDBASE::evaluate_vgh(P, iat, myV, myG, myH, info);
    if (info.region == Region::INTER)
      SPLINEBASE::assign_vgh(HYBRIDBASE::get_bc_sign(P.activeR(iat), info.r_image, prim_lattice_, HalfG), psi, dpsi,
                             grad_grad_psi, 0, myV.size());
    else
      SPLINEBASE::evaluateVGH(P, iat, psi, dpsi, grad_grad_psi);
  }

  void evaluateVGHGH(const ParticleSet& P,
                     const int iat,
                     ValueVector& psi,
                     GradVector& dpsi,
                     HessVector& grad_grad_psi,
                     GGGVector& grad_grad_grad_psi) override
  { APP_ABORT("HybridRepCplx::evaluateVGHGH not implemented!"); }

  void evaluate_notranspose(const ParticleSet& P,
                            int first,
                            int last,
                            ValueMatrixT<SPValue>& logdet,
                            GradMatrixT<SPValue>& dlogdet,
                            ValueMatrixT<SPValue>& d2logdet) final
  {
    // bypass SPLINEBASE::evaluate_notranspose
    BsplineSet::evaluate_notranspose(P, first, last, logdet, dlogdet, d2logdet);
  }
  void evaluate_notranspose(const ParticleSet& P,
                            int first,
                            int last,
                            ValueMatrixT<DPValue>& logdet,
                            GradMatrixT<DPValue>& dlogdet,
                            ValueMatrixT<DPValue>& d2logdet) final
  {
    // bypass SPLINEBASE::evaluate_notranspose
    BsplineSet::evaluate_notranspose(P, first, last, logdet, dlogdet, d2logdet);
  }

  friend class HybridRepSetReader<ST>;
  friend class SplineSetReader<ST>;
  friend class BsplineReader;
};

} // namespace qmcplusplus
#endif

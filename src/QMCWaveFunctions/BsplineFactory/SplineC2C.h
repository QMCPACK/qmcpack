//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2020 QMCPACK developers.
//
// File developed by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//////////////////////////////////////////////////////////////////////////////////////


/** @file SplineC2C.h
 *
 * class to handle complex splines to complex orbitals with splines of arbitrary precision
 * splines storage and computation is offloaded to accelerators using OpenMP target
 */
#ifndef QMCPLUSPLUS_SPLINE_C2C_OMPTARGET_H
#define QMCPLUSPLUS_SPLINE_C2C_OMPTARGET_H

#include <memory>
#include "QMCWaveFunctions/BsplineFactory/BsplineSet.h"
#include "OhmmsSoA/VectorSoaContainer.h"
#include "spline2/MultiBsplineOffloadMapper.hpp"
#include "OMPTarget/OffloadAlignedAllocators.hpp"
#include "Utilities/TimerManager.h"
#include <ResourceHandle.h>
#include "SplineOMPTargetMultiWalkerMem.h"
#include <cstdint>

namespace qmcplusplus
{
template<typename T>
class MultiBsplineOffloadMapperBase;

/** class to match std::complex<ST> spline with BsplineSet::ValueType (complex) SPOs with OpenMP offload
 * @tparam ST precision of spline
 *
 * Requires temporage storage and multiplication of phase vectors
 * The internal storage of complex spline coefficients uses double sized real arrays of ST type, aligned and padded.
 * All the output orbitals are complex.
 */
template<typename ST>
class SplineC2C : public BsplineSet
{
public:
  using SplineType       = typename bspline_traits<ST, 3>::SplineType;
  using BCType           = typename bspline_traits<ST, 3>::BCType;
  using DataType         = ST;
  using PointType        = TinyVector<ST, 3>;
  using SingleSplineType = UBspline_3d_d;
  // types for evaluation results
  using ComplexT = typename BsplineSet::ValueType;
  using BsplineSet::GGGVector;
  using BsplineSet::GradVector;
  using BsplineSet::HessVector;
  using BsplineSet::ValueVector;

  using vContainer_type  = Vector<ST, aligned_allocator<ST>>;
  using gContainer_type  = VectorSoaContainer<ST, 3>;
  using hContainer_type  = VectorSoaContainer<ST, 6>;
  using ghContainer_type = VectorSoaContainer<ST, 10>;

  template<typename DT>
  using OffloadVector = Vector<DT, OffloadAllocator<DT>>;
  template<typename DT>
  using OffloadPosVector = VectorSoaContainer<DT, 3, OffloadAllocator<DT>>;

private:
  /// timer for offload portion
  NewTimer& offload_timer_;
  ///Copy of original splines for orbital rotation. Only need these on host
  std::shared_ptr<std::vector<ST>> coef_copy_;

  std::shared_ptr<OffloadVector<ST>> mKK_offload;
  std::shared_ptr<OffloadPosVector<ST>> myKcart_offload;
  const std::shared_ptr<OffloadVector<ST>> GGt_offload;
  const std::shared_ptr<OffloadVector<ST>> prim_lattice_G_offload;

  ResourceHandle<SplineOMPTargetMultiWalkerMem<ST, ComplexT>> mw_mem_handle_;

  ///team private ratios for reduction, numVP x numTeams
  Matrix<ComplexT, OffloadPinnedAllocator<ComplexT>> ratios_private;
  ///offload scratch space, dynamically resized to the maximal need
  Vector<ST, OffloadPinnedAllocator<ST>> offload_scratch;
  ///result scratch space, dynamically resized to the maximal need
  Vector<ComplexT, OffloadPinnedAllocator<ComplexT>> results_scratch;
  ///psiinv and position scratch space, used to avoid allocation on the fly and faster transfer
  Vector<ComplexT, OffloadPinnedAllocator<ComplexT>> psiinv_pos_copy;
  ///position scratch space, used to avoid allocation on the fly and faster transfer
  Vector<ST, OffloadPinnedAllocator<ST>> multi_pos_copy;

  template<typename VT>
  void evaluateVGLMultiPos(const Vector<ST, OffloadPinnedAllocator<ST>>& multi_pos_copy,
                           Vector<ST, OffloadPinnedAllocator<ST>>& offload_scratch,
                           Vector<ComplexT, OffloadPinnedAllocator<ComplexT>>& results_scratch,
                           const RefVector<ValueVectorT<VT>>& psi_v_list,
                           const RefVector<GradVectorT<VT>>& dpsi_v_list,
                           const RefVector<ValueVectorT<VT>>& d2psi_v_list) const;

  template<typename VT>
  void evaluateValueImpl(const ParticleSet& P, const int iat, ValueVectorT<VT>& psi);

  template<typename VT>
  void evaluateDetRatiosImpl(const VirtualParticleSet& VP,
                             ValueVectorT<VT>& psi,
                             const ValueVectorT<VT>& psiinv,
                             std::vector<ValueType>& ratios);

  template<typename VT>
  void mw_evaluateDetRatiosImpl(const RefVectorWithLeader<SPOSet>& spo_list,
                                const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
                                const RefVector<ValueVectorT<VT>>& psi_list,
                                const std::vector<const VT*>& invRow_ptr_list,
                                std::vector<std::vector<ValueType>>& ratios_list) const;

  template<typename VT>
  void evaluateVGLImpl(const ParticleSet& P,
                       const int iat,
                       ValueVectorT<VT>& psi,
                       GradVectorT<VT>& dpsi,
                       ValueVectorT<VT>& d2psi);

  template<typename VT>
  void mw_evaluateVGLImpl(const RefVectorWithLeader<SPOSet>& sa_list,
                          const RefVectorWithLeader<ParticleSet>& P_list,
                          int iat,
                          const RefVector<ValueVectorT<VT>>& psi_v_list,
                          const RefVector<GradVectorT<VT>>& dpsi_v_list,
                          const RefVector<ValueVectorT<VT>>& d2psi_v_list) const;

  template<typename VT>
  void mw_evaluateVGLandDetRatioGradsImpl(const RefVectorWithLeader<SPOSet>& spo_list,
                                          const RefVectorWithLeader<ParticleSet>& P_list,
                                          int iat,
                                          const std::vector<const VT*>& invRow_ptr_list,
                                          OffloadMWVGLArrayT<VT>& phi_vgl_v,
                                          std::vector<VT>& ratios,
                                          std::vector<GradTypeT<VT>>& grads) const;

  template<typename VT>
  void evaluate_notranspose_impl(const ParticleSet& P,
                                 int first,
                                 int last,
                                 ValueMatrixT<VT>& logdet,
                                 GradMatrixT<VT>& dlogdet,
                                 ValueMatrixT<VT>& d2logdet);

protected:
  ///multi bspline set
  const std::shared_ptr<MultiBsplineBase<ST>> SplineInst;
  /// multi bspline set offload mapper
  const std::shared_ptr<MultiBsplineOffloadMapperBase<ST>> offload_mapper_;
  /// intermediate result vectors
  vContainer_type myV;
  vContainer_type myL;
  gContainer_type myG;
  hContainer_type myH;
  ghContainer_type mygH;

public:
  SplineC2C(const std::string& my_name,
            size_t size,
            const Lattice& prim_lattice,
            std::unique_ptr<MultiBsplineBase<ST>>&& multi_spline,
            std::unique_ptr<MultiBsplineOffloadMapperBase<ST>> mapper = nullptr);

  SplineC2C(const SplineC2C& in);

  virtual std::string getClassName() const override { return "SplineC2C"; }
  virtual std::string getKeyword() const override { return "SplineC2C"; }
  virtual bool isOMPoffload() const override { return bool(offload_mapper_); }

  void createResource(ResourceCollection& collection) const override
  { auto resource_index = collection.addResource(std::make_unique<SplineOMPTargetMultiWalkerMem<ST, ComplexT>>()); }

  void acquireResource(ResourceCollection& collection, const RefVectorWithLeader<SPOSet>& spo_list) const override;

  void releaseResource(ResourceCollection& collection, const RefVectorWithLeader<SPOSet>& spo_list) const override;

  std::unique_ptr<SPOSet> makeClone() const override { return std::make_unique<SplineC2C>(*this); }

  bool isRotationSupported() const override { return true; }

  ///store copy of spline coefficients for obrital rotation
  void storeParamsBeforeRotation() override;

  void applyRotation(const ValueMatrix& rot_mat, bool use_stored_copy) override;

  void resizeStorage(size_t n) override;

  /// this routine can not be called from threaded region
  void finalizeConstruction() override;

  /** remap kPoints to pack the double copy */
  void resize_kpoints() override;

  template<typename VT>
  void assign_v(const PointType& r, const vContainer_type& myV, ValueVectorT<VT>& psi, int first, int last) const;

  virtual void evaluateValue(const ParticleSet& P, const int iat, ValueVectorT<SPValue>& psi) override;
  virtual void evaluateValue(const ParticleSet& P, const int iat, ValueVectorT<DPValue>& psi) override;

  virtual void evaluateDetRatios(const VirtualParticleSet& VP,
                                 ValueVectorT<SPValue>& psi,
                                 const ValueVectorT<SPValue>& psiinv,
                                 std::vector<ValueType>& ratios) override;
  virtual void evaluateDetRatios(const VirtualParticleSet& VP,
                                 ValueVectorT<DPValue>& psi,
                                 const ValueVectorT<DPValue>& psiinv,
                                 std::vector<ValueType>& ratios) override;

  virtual void mw_evaluateDetRatios(const RefVectorWithLeader<SPOSet>& spo_list,
                                    const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
                                    const RefVector<ValueVectorT<SPValue>>& psi_list,
                                    const std::vector<const SPValue*>& invRow_ptr_list,
                                    std::vector<std::vector<ValueType>>& ratios_list) const override;
  virtual void mw_evaluateDetRatios(const RefVectorWithLeader<SPOSet>& spo_list,
                                    const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
                                    const RefVector<ValueVectorT<DPValue>>& psi_list,
                                    const std::vector<const DPValue*>& invRow_ptr_list,
                                    std::vector<std::vector<ValueType>>& ratios_list) const override;

  /** assign_vgl
   */
  template<typename VT>
  void assign_vgl(const PointType& r,
                  ValueVectorT<VT>& psi,
                  GradVectorT<VT>& dpsi,
                  ValueVectorT<VT>& d2psi,
                  int first,
                  int last) const;

  /** assign_vgl_from_l can be used when myL is precomputed and myV,myG,myL in cartesian
   */
  template<typename VT>
  void assign_vgl_from_l(const PointType& r, ValueVectorT<VT>& psi, GradVectorT<VT>& dpsi, ValueVectorT<VT>& d2psi);

  virtual void evaluateVGL(const ParticleSet& P,
                           const int iat,
                           ValueVectorT<SPValue>& psi,
                           GradVectorT<SPValue>& dpsi,
                           ValueVectorT<SPValue>& d2psi) override;
  virtual void evaluateVGL(const ParticleSet& P,
                           const int iat,
                           ValueVectorT<DPValue>& psi,
                           GradVectorT<DPValue>& dpsi,
                           ValueVectorT<DPValue>& d2psi) override;

  virtual void mw_evaluateVGL(const RefVectorWithLeader<SPOSet>& sa_list,
                              const RefVectorWithLeader<ParticleSet>& P_list,
                              int iat,
                              const RefVector<ValueVectorT<SPValue>>& psi_v_list,
                              const RefVector<GradVectorT<SPValue>>& dpsi_v_list,
                              const RefVector<ValueVectorT<SPValue>>& d2psi_v_list) const override;
  virtual void mw_evaluateVGL(const RefVectorWithLeader<SPOSet>& sa_list,
                              const RefVectorWithLeader<ParticleSet>& P_list,
                              int iat,
                              const RefVector<ValueVectorT<DPValue>>& psi_v_list,
                              const RefVector<GradVectorT<DPValue>>& dpsi_v_list,
                              const RefVector<ValueVectorT<DPValue>>& d2psi_v_list) const override;

  virtual void mw_evaluateVGLandDetRatioGrads(const RefVectorWithLeader<SPOSet>& spo_list,
                                              const RefVectorWithLeader<ParticleSet>& P_list,
                                              int iat,
                                              const std::vector<const SPValue*>& invRow_ptr_list,
                                              OffloadMWVGLArrayT<SPValue>& phi_vgl_v,
                                              std::vector<SPValue>& ratios,
                                              std::vector<GradTypeT<SPValue>>& grads) const override;
  virtual void mw_evaluateVGLandDetRatioGrads(const RefVectorWithLeader<SPOSet>& spo_list,
                                              const RefVectorWithLeader<ParticleSet>& P_list,
                                              int iat,
                                              const std::vector<const DPValue*>& invRow_ptr_list,
                                              OffloadMWVGLArrayT<DPValue>& phi_vgl_v,
                                              std::vector<DPValue>& ratios,
                                              std::vector<GradTypeT<DPValue>>& grads) const override;

  void assign_vgh(const PointType& r,
                  ValueVector& psi,
                  GradVector& dpsi,
                  HessVector& grad_grad_psi,
                  int first,
                  int last) const;

  virtual void evaluateVGH(const ParticleSet& P,
                           const int iat,
                           ValueVector& psi,
                           GradVector& dpsi,
                           HessVector& grad_grad_psi) override;

  void assign_vghgh(const PointType& r,
                    ValueVector& psi,
                    GradVector& dpsi,
                    HessVector& grad_grad_psi,
                    GGGVector& grad_grad_grad_psi,
                    int first = 0,
                    int last  = -1) const;

  virtual void evaluateVGHGH(const ParticleSet& P,
                             const int iat,
                             ValueVector& psi,
                             GradVector& dpsi,
                             HessVector& grad_grad_psi,
                             GGGVector& grad_grad_grad_psi) override;

  virtual void evaluate_notranspose(const ParticleSet& P,
                                    int first,
                                    int last,
                                    ValueMatrixT<SPValue>& logdet,
                                    GradMatrixT<SPValue>& dlogdet,
                                    ValueMatrixT<SPValue>& d2logdet) override;
  virtual void evaluate_notranspose(const ParticleSet& P,
                                    int first,
                                    int last,
                                    ValueMatrixT<DPValue>& logdet,
                                    GradMatrixT<DPValue>& dlogdet,
                                    ValueMatrixT<DPValue>& d2logdet) override;

  friend class SplineSetReader<ST>;
  friend class BsplineReader;
};

extern template class SplineC2C<float>;
extern template class SplineC2C<double>;

} // namespace qmcplusplus
#endif

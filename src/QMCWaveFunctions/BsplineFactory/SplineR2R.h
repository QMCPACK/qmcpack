//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2019 QMCPACK developers.
//
// File developed by: Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//                    Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#ifndef QMCPLUSPLUS_SPLINE_R2R_H
#define QMCPLUSPLUS_SPLINE_R2R_H

#include <memory>
#include "BsplineFactory/BsplineSet.h"
#include "OhmmsSoA/VectorSoaContainer.h"
#include "spline2/MultiBsplineBase.hpp"
#include "Utilities/FairDivide.h"
#include <ResourceHandle.h>
#include "SplineOMPTargetMultiWalkerMem.h"

namespace qmcplusplus
{
template<typename T>
class MultiBsplineOffloadMapperBase;

/** class to match ST real spline with BsplineSet::ValueType (real) SPOs
 * @tparam ST precision of spline
 *
 * Requires temporage storage and multiplication of the sign of the real part of the phase
 * Internal storage ST type arrays are aligned and padded.
 */
template<typename ST>
class SplineR2R : public BsplineSet
{
public:
  using SplineType       = typename bspline_traits<ST, 3>::SplineType;
  using BCType           = typename bspline_traits<ST, 3>::BCType;
  using DataType         = ST;
  using PointType        = TinyVector<ST, 3>;
  using SingleSplineType = UBspline_3d_d;
  // types for evaluation results
  using TT = typename BsplineSet::ValueType;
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
  /// if true, gamma point calculation
  bool IsGamma;
  ///\f$GGt=G^t G \f$, transformation for tensor in LatticeUnit to CartesianUnit, e.g. Hessian
  const Tensor<ST, 3> GGt;
  /// const offload copy of GGt
  const std::shared_ptr<OffloadVector<ST>> GGt_offload;
  /// const offload copy of Gprim_lattice_G
  const std::shared_ptr<OffloadVector<ST>> prim_lattice_G_offload;
  /// crowd resource
  ResourceHandle<SplineOMPTargetMultiWalkerMem<ST, TT>> mw_mem_handle_;

  ///Copy of original splines for orbital rotation
  std::shared_ptr<std::vector<ST>> coef_copy_;

protected:
  /// multi bspline set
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
  SplineR2R(const std::string& my_name,
            size_t size,
            const Lattice& prim_lattice,
            std::unique_ptr<MultiBsplineBase<ST>>&& multi_spline,
            std::unique_ptr<MultiBsplineOffloadMapperBase<ST>> mapper = nullptr);
  SplineR2R(const SplineR2R& in);
  virtual std::string getClassName() const override { return "SplineR2R"; }
  virtual std::string getKeyword() const override { return "SplineR2R"; }
  bool isRotationSupported() const override { return true; }
  virtual bool isOMPoffload() const override { return bool(offload_mapper_); }

  void createResource(ResourceCollection& collection) const override
  { auto resource_index = collection.addResource(std::make_unique<SplineOMPTargetMultiWalkerMem<ST, TT>>()); }

  void acquireResource(ResourceCollection& collection, const RefVectorWithLeader<SPOSet>& spo_list) const override
  {
    assert(this == &spo_list.getLeader());
    auto& phi_leader          = spo_list.getCastedLeader<SplineR2R>();
    phi_leader.mw_mem_handle_ = collection.lendResource<SplineOMPTargetMultiWalkerMem<ST, TT>>();
  }

  void releaseResource(ResourceCollection& collection, const RefVectorWithLeader<SPOSet>& spo_list) const override
  {
    assert(this == &spo_list.getLeader());
    auto& phi_leader = spo_list.getCastedLeader<SplineR2R>();
    collection.takebackResource(phi_leader.mw_mem_handle_);
  }

  std::unique_ptr<SPOSet> makeClone() const override { return std::make_unique<SplineR2R>(*this); }

  /// Store an original copy of the spline coefficients for orbital rotation
  void storeParamsBeforeRotation() override;

  /*
     Implements orbital rotations via [1,2].
     Should be called by RotatedSPOs::apply_rotation()

     This implementation requires that NSPOs > Nelec. In other words,
     if you want to run a orbopt wfn, you must include some virtual orbitals!

     Some results (using older Berkeley branch) were published in [3].

     [1] Filippi & Fahy, JCP 112, (2000)
     [2] Toulouse & Umrigar, JCP 126, (2007)
     [3] Townsend et al., PRB 102, (2020)
  */
  void applyRotation(const ValueMatrix& rot_mat, bool use_stored_copy) override;

  inline void resizeStorage(size_t n) override
  {
    init_base(n);
    const size_t npad = getAlignedSize<ST>(n);
    myV.resize(npad);
    myG.resize(npad);
    myL.resize(npad);
    myH.resize(npad);
    mygH.resize(npad);

    IsGamma = ((HalfG[0] == 0) && (HalfG[1] == 0) && (HalfG[2] == 0));
  }

  /// this routine can not be called from threaded region
  void finalizeConstruction() override;

  /** convert position in prim_lattice_ unit and return sign */
  inline int convertPos(const PointType& r, PointType& ru) const
  {
    ru          = prim_lattice_.toUnit(r);
    int bc_sign = 0;
    for (int i = 0; i < D; i++)
      if (-std::numeric_limits<ST>::epsilon() < ru[i] && ru[i] < 0)
        ru[i] = ST(0.0);
      else
      {
        ST img = std::floor(ru[i]);
        ru[i] -= img;
        bc_sign += HalfG[i] * (int)img;
      }
    return bc_sign;
  }

  template<typename VT>
  void assign_v(int bc_sign, const vContainer_type& myV, ValueVectorT<VT>& psi, int first, int last) const;

  void evaluateValue(const ParticleSet& P, const int iat, ValueVectorT<SPValue>& psi) override;
  void evaluateValue(const ParticleSet& P, const int iat, ValueVectorT<DPValue>& psi) override;

  void evaluateDetRatios(const VirtualParticleSet& VP,
                         ValueVectorT<SPValue>& psi,
                         const ValueVectorT<SPValue>& psiinv,
                         std::vector<ValueType>& ratios) override;
  void evaluateDetRatios(const VirtualParticleSet& VP,
                         ValueVectorT<DPValue>& psi,
                         const ValueVectorT<DPValue>& psiinv,
                         std::vector<ValueType>& ratios) override;

  void mw_evaluateDetRatios(const RefVectorWithLeader<SPOSet>& spo_list,
                            const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
                            const RefVector<ValueVectorT<SPValue>>& psi_list,
                            const std::vector<const SPValue*>& invRow_ptr_list,
                            std::vector<std::vector<ValueType>>& ratios_list) const override;
  void mw_evaluateDetRatios(const RefVectorWithLeader<SPOSet>& spo_list,
                            const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
                            const RefVector<ValueVectorT<DPValue>>& psi_list,
                            const std::vector<const DPValue*>& invRow_ptr_list,
                            std::vector<std::vector<ValueType>>& ratios_list) const override;

  template<typename VT>
  void assign_vgl(int bc_sign, ValueVectorT<VT>& psi, GradVectorT<VT>& dpsi, ValueVectorT<VT>& d2psi, int first, int last)
      const;

  /** assign_vgl_from_l can be used when myL is precomputed and myV,myG,myL in cartesian
   */
  template<typename VT>
  void assign_vgl_from_l(int bc_sign, ValueVectorT<VT>& psi, GradVectorT<VT>& dpsi, ValueVectorT<VT>& d2psi);

  void evaluateVGL(const ParticleSet& P,
                   const int iat,
                   ValueVectorT<SPValue>& psi,
                   GradVectorT<SPValue>& dpsi,
                   ValueVectorT<SPValue>& d2psi) override;
  void evaluateVGL(const ParticleSet& P,
                   const int iat,
                   ValueVectorT<DPValue>& psi,
                   GradVectorT<DPValue>& dpsi,
                   ValueVectorT<DPValue>& d2psi) override;

  void mw_evaluateVGLandDetRatioGrads(const RefVectorWithLeader<SPOSet>& spo_list,
                                      const RefVectorWithLeader<ParticleSet>& P_list,
                                      int iat,
                                      const std::vector<const SPValue*>& invRow_ptr_list,
                                      OffloadMWVGLArrayT<SPValue>& phi_vgl_v,
                                      std::vector<SPValue>& ratios,
                                      std::vector<GradTypeT<SPValue>>& grads) const override;
  void mw_evaluateVGLandDetRatioGrads(const RefVectorWithLeader<SPOSet>& spo_list,
                                      const RefVectorWithLeader<ParticleSet>& P_list,
                                      int iat,
                                      const std::vector<const DPValue*>& invRow_ptr_list,
                                      OffloadMWVGLArrayT<DPValue>& phi_vgl_v,
                                      std::vector<DPValue>& ratios,
                                      std::vector<GradTypeT<DPValue>>& grads) const override;

private:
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
  void mw_evaluateVGLandDetRatioGradsImpl(const RefVectorWithLeader<SPOSet>& spo_list,
                                          const RefVectorWithLeader<ParticleSet>& P_list,
                                          int iat,
                                          const std::vector<const VT*>& invRow_ptr_list,
                                          OffloadMWVGLArrayT<VT>& phi_vgl_v,
                                          std::vector<VT>& ratios,
                                          std::vector<GradTypeT<VT>>& grads) const;

public:

  void assign_vgh(int bc_sign, ValueVector& psi, GradVector& dpsi, HessVector& grad_grad_psi, int first, int last)
      const;

  void evaluateVGH(const ParticleSet& P,
                   const int iat,
                   ValueVector& psi,
                   GradVector& dpsi,
                   HessVector& grad_grad_psi) override;

  void assign_vghgh(int bc_sign,
                    ValueVector& psi,
                    GradVector& dpsi,
                    HessVector& grad_grad_psi,
                    GGGVector& grad_grad_grad_psi,
                    int first = 0,
                    int last  = -1) const;

  void evaluateVGHGH(const ParticleSet& P,
                     const int iat,
                     ValueVector& psi,
                     GradVector& dpsi,
                     HessVector& grad_grad_psi,
                     GGGVector& grad_grad_grad_psi) override;

  friend class SplineSetReader<ST>;
  friend class BsplineReader;
};

extern template class SplineR2R<float>;
extern template class SplineR2R<double>;

} // namespace qmcplusplus
#endif

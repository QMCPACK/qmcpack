//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Ken Esler, kpesler@gmail.com, University of Illinois at Urbana-Champaign
//                    Miguel Morales, moralessilva2@llnl.gov, Lawrence Livermore National Laboratory
//                    Raymond Clay III, j.k.rofling@gmail.com, Lawrence Livermore National Laboratory
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jaron T. Krogel, krogeljt@ornl.gov, Oak Ridge National Laboratory
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Ying Wai Li, yingwaili@ornl.gov, Oak Ridge National Laboratory
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#ifndef QMCPLUSPLUS_SINGLEPARTICLEORBITALSETBASE_H
#define QMCPLUSPLUS_SINGLEPARTICLEORBITALSETBASE_H

#include <array>
#include "OhmmsPETE/OhmmsArray.h"
#include "Particle/ParticleSet.h"
#include "Particle/VirtualParticleSet.h"
#include "QMCWaveFunctions/OrbitalSetTraits.h"
#include "OptimizableObject.h"
#include "OMPTarget/OffloadAlignedAllocators.hpp"

namespace qmcplusplus
{
class ResourceCollection;

/** base class for Single-particle orbital sets
 *
 * SPOSet stands for S(ingle)P(article)O(rbital)Set which contains
 * a number of single-particle orbitals with capabilities of evaluating \f$ \psi_j({\bf r}_i)\f$
 */
template<typename T>
class SPOSetT
{
public:
  enum
  {
    DIM     = OHMMS_DIM,
    DIM_VGL = OHMMS_DIM + 2 // Value(1) + Gradients(OHMMS_DIM) + Laplacian(1)
  };
  using ValueType         = T;
  using PosType           = QMCTraits::QTBase::PosType;
  using IndexType         = QMCTraits::IndexType;
  using RealType          = typename OrbitalSetTraits<ValueType>::RealType;
  using ComplexType       = std::complex<RealType>;
  using GradType          = typename OrbitalSetTraits<ValueType>::GradType;
  using FullPrecValue     = ValueAlias<OHMMS_PRECISION_FULL, ValueType>;
  using SPValue           = ValueAlias<float, ValueType>;
  using DPValue           = ValueAlias<double, ValueType>;
  using SPComplex         = std::complex<float>;
  using DPComplex         = std::complex<double>;
  using ValueVector       = typename OrbitalSetTraits<ValueType>::ValueVector;
  using ValueMatrix       = typename OrbitalSetTraits<ValueType>::ValueMatrix;
  using GradVector        = typename OrbitalSetTraits<ValueType>::GradVector;
  using GradMatrix        = typename OrbitalSetTraits<ValueType>::GradMatrix;
  using HessVector        = typename OrbitalSetTraits<ValueType>::HessVector;
  using HessMatrix        = typename OrbitalSetTraits<ValueType>::HessMatrix;
  using GGGVector         = typename OrbitalSetTraits<ValueType>::GradHessVector;
  using GGGMatrix         = typename OrbitalSetTraits<ValueType>::GradHessMatrix;
  using SPOMap            = std::map<std::string, const std::unique_ptr<const SPOSetT>>;
  using OffloadMWVGLArray = Array<ValueType, 3, OffloadPinnedAllocator<ValueType>>; // [VGL, walker, Orbs]
  using OffloadMWVArray   = Array<ValueType, 2, OffloadPinnedAllocator<ValueType>>; // [walker, Orbs]
  template<typename DT>
  using OffloadMWVGLArrayT = Array<DT, 3, OffloadPinnedAllocator<DT>>; // [VGL, walker, Orbs]
  template<typename DT>
  using OffloadMWVArrayT   = Array<DT, 2, OffloadPinnedAllocator<DT>>; // [walker, Orbs]
  template<typename DT>
  using OffloadMatrix      = Matrix<DT, OffloadPinnedAllocator<DT>>;
  template<typename DT>
  using GradTypeT          = typename OrbitalSetTraits<DT>::GradType;
  template<typename DT>
  using ValueVectorT       = typename OrbitalSetTraits<DT>::ValueVector;
  template<typename DT>
  using ValueMatrixT       = typename OrbitalSetTraits<DT>::ValueMatrix;
  template<typename DT>
  using GradVectorT        = typename OrbitalSetTraits<DT>::GradVector;
  template<typename DT>
  using GradMatrixT        = typename OrbitalSetTraits<DT>::GradMatrix;
  template<typename DT>
  using HessVectorT        = typename OrbitalSetTraits<DT>::HessVector;
  template<typename DT>
  using HessMatrixT        = typename OrbitalSetTraits<DT>::HessMatrix;
  template<typename DT>
  using GGGVectorT         = typename OrbitalSetTraits<DT>::GradHessVector;
  template<typename DT>
  using GGGMatrixT         = typename OrbitalSetTraits<DT>::GradHessMatrix;

  /** constructor */
  SPOSetT(const std::string& my_name, size_t size);

  /** destructor
   *
   * Derived class destructor needs to pay extra attention to freeing memory shared among clones of SPOSet.
   */
  virtual ~SPOSetT() = default;

  /** return the size of the orbital set
   * Ye: this needs to be replaced by getOrbitalSetSize();
   */
  inline int size() const { return OrbitalSetSize; }

  /** print basic SPOSet information
   */
  void basic_report(const std::string& pad = "") const;

  /** print SPOSet information
   */
  virtual void report(const std::string& pad = "") const { basic_report(pad); }


  /** return the size of the orbitals
   */
  inline int getOrbitalSetSize() const { return OrbitalSetSize; }

  /// Query if this SPOSet is optimizable
  virtual bool isOptimizable() const { return false; }

  /** extract underlying OptimizableObject references
   * @param opt_obj_refs aggregated list of optimizable object references
   */
  virtual void extractOptimizableObjectRefs(UniqueOptObjRefs& opt_obj_refs);

  /** check out variational optimizable variables
   * @param active a super set of optimizable variables
   */
  virtual void checkOutVariables(const OptVariables& active);

  /// Query if this SPOSet uses OpenMP offload
  virtual bool isOMPoffload() const { return false; }

  /** Query if this SPOSet has an explicit ion dependence. returns true if it does.
  */
  virtual bool hasIonDerivs() const { return false; }

  /// check a few key parameters before putting the SPO into a determinant
  virtual void checkObject() const {}

  /// return true if this SPOSet can be wrappered by RotatedSPO
  virtual bool isRotationSupported() const { return false; }
  /// store parameters before getting destroyed by rotation.
  virtual void storeParamsBeforeRotation() {}
  /// apply rotation to all the orbitals
  virtual void applyRotation(const ValueMatrix& rot_mat, bool use_stored_copy = false);

  /// Parameter derivatives of the wavefunction and the Laplacian of the wavefunction
  virtual void evaluateDerivatives(ParticleSet& P,
                                   const ParticleSet::ParticleGradient& G,
                                   const ParticleSet::ParticleLaplacian& L,
                                   const OptVariables& optvars,
                                   Vector<ValueType>& dlogpsi,
                                   Vector<ValueType>& dhpsioverpsi,
                                   const int& FirstIndex,
                                   const int& LastIndex);

  /// Parameter derivatives of the wavefunction
  virtual void evaluateDerivativesWF(ParticleSet& P,
                                     const OptVariables& optvars,
                                     Vector<ValueType>& dlogpsi,
                                     int FirstIndex,
                                     int LastIndex);

  /** Evaluate the derivative of the optimized orbitals with respect to the parameters
   *  this is used only for MSD, to be refined for better serving both single and multi SD
   */
  virtual void evaluateDerivatives(ParticleSet& P,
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
                                   const std::vector<std::vector<int>>& lookup_tbl);

  /** Evaluate the derivative of the optimized orbitals with respect to the parameters
   *  this is used only for MSD, to be refined for better serving both single and multi SD
   */
  virtual void evaluateDerivativesWF(ParticleSet& P,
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
                                     const std::vector<std::vector<int>>& lookup_tbl);

  /** evaluate the values of this single-particle orbital set
   * @param P current ParticleSet
   * @param iat active particle
   * @param psi values of the SPO
   */
  virtual void evaluateValue(const ParticleSet& P, int iat, ValueVectorT<ValueAlias<float, ValueType>>& psi);
  virtual void evaluateValue(const ParticleSet& P, int iat, ValueVectorT<ValueAlias<double, ValueType>>& psi);

  /** evaluate determinant ratios for virtual moves, e.g., sphere move for nonlocalPP
   * @param VP virtual particle set
   * @param psi values of the SPO, used as a scratch space if needed
   * @param psiinv the row of inverse slater matrix corresponding to the particle moved virtually
   * @param ratios return determinant ratios
   */
  virtual void evaluateDetRatios(const VirtualParticleSet& VP,
                                 ValueVectorT<SPValue>& psi,
                                 const ValueVectorT<SPValue>& psiinv,
                                 std::vector<ValueType>& ratios);
  virtual void evaluateDetRatios(const VirtualParticleSet& VP,
                                 ValueVectorT<DPValue>& psi,
                                 const ValueVectorT<DPValue>& psiinv,
                                 std::vector<ValueType>& ratios);

  /** evaluate determinant ratios for virtual moves, specifically for Spinor SPOSets
   * @param VP virtual particle set
   * @param psi values of the SPO, used as a scratch space if needed
   * @param spinor_multiplier factor to apply to the up and down components independently
   * @param invrow the row of inverse slater matrix corresponding to the particle moved virtually
   * @param ratios return determinant ratios
   */
  virtual void evaluateDetSpinorRatios(const VirtualParticleSet& VP,
                                       ValueVectorT<SPValue>& psi,
                                       const std::pair<ValueVector, ValueVector>& spinor_multiplier,
                                       const ValueVectorT<SPValue>& invrow,
                                       std::vector<ValueType>& ratios);
  virtual void evaluateDetSpinorRatios(const VirtualParticleSet& VP,
                                       ValueVectorT<DPValue>& psi,
                                       const std::pair<ValueVector, ValueVector>& spinor_multiplier,
                                       const ValueVectorT<DPValue>& invrow,
                                       std::vector<ValueType>& ratios);


  /// Accumulate weighted parameter derivatives of the determinant for virtual moves
  virtual void evaluateWeightedDerivRatios(const VirtualParticleSet& VP,
                                           const OptVariables& optvars,
                                           const std::vector<ValueType>& weights,
                                           const std::vector<ValueType>& comp_ratios,
                                           Vector<ValueType>& dhpsioverpsi,
                                           int FirstIndex,
                                           int LastIndex);

  /** accumulate knot-weighted parameter derivatives for virtual moves, specifically for Spinor SPOSets
   * @param VP virtual particle set
   * @param spinor_multiplier factor to apply to the up and down components independently
   * @param optvars active optimizable variables
   * @param psi values of the SPO, used as a scratch space if needed
   * @param psiinv the row of inverse slater matrix corresponding to the particle moved virtually
   * @param weights per-knot effective weights excluding this determinant
   * @param comp_ratios precomputed spinor ratios for this determinant
   * @param dhpsioverpsi accumulator for weighted parameter derivatives
   */
  virtual void evaluateWeightedSpinorDerivRatios(const VirtualParticleSet& VP,
                                                 const std::pair<ValueVector, ValueVector>& spinor_multiplier,
                                                 const OptVariables& optvars,
                                                 ValueVectorT<SPValue>& psi,
                                                 const ValueVectorT<SPValue>& psiinv,
                                                 const std::vector<ValueType>& weights,
                                                 const std::vector<ValueType>& comp_ratios,
                                                 Vector<ValueType>& dhpsioverpsi,
                                                 int FirstIndex,
                                                 int LastIndex);
  virtual void evaluateWeightedSpinorDerivRatios(const VirtualParticleSet& VP,
                                                 const std::pair<ValueVector, ValueVector>& spinor_multiplier,
                                                 const OptVariables& optvars,
                                                 ValueVectorT<DPValue>& psi,
                                                 const ValueVectorT<DPValue>& psiinv,
                                                 const std::vector<ValueType>& weights,
                                                 const std::vector<ValueType>& comp_ratios,
                                                 Vector<ValueType>& dhpsioverpsi,
                                                 int FirstIndex,
                                                 int LastIndex);


  /** evaluate determinant ratios for virtual moves, e.g., sphere move for nonlocalPP, of multiple walkers
   * @param spo_list the list of SPOSet pointers in a walker batch
   * @param vp_list a list of virtual particle sets in a walker batch
   * @param psi_list a list of values of the SPO, used as a scratch space if needed
   * @param invRow_ptr_list a list of pointers to the rows of inverse slater matrix corresponding to the particles moved virtually
   * @param ratios_list a list of returning determinant ratios
   */
  virtual void mw_evaluateDetRatios(const RefVectorWithLeader<SPOSetT>& spo_list,
                                    const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
                                    const RefVector<ValueVectorT<SPValue>>& psi_list,
                                    const std::vector<const SPValue*>& invRow_ptr_list,
                                    std::vector<std::vector<ValueType>>& ratios_list) const;
  virtual void mw_evaluateDetRatios(const RefVectorWithLeader<SPOSetT>& spo_list,
                                    const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
                                    const RefVector<ValueVectorT<DPValue>>& psi_list,
                                    const std::vector<const DPValue*>& invRow_ptr_list,
                                    std::vector<std::vector<ValueType>>& ratios_list) const;

  virtual void mw_evaluateDetSpinorRatios(const RefVectorWithLeader<SPOSetT>& spo_list,
                                          const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
                                          const RefVector<ValueVectorT<SPValue>>& psi_list,
                                          const RefVector<std::pair<ValueVector, ValueVector>>& spinor_multiplier_list,
                                          const std::vector<const SPValue*>& invRow_ptr_list,
                                          std::vector<std::vector<ValueType>>& ratios_list) const;
  virtual void mw_evaluateDetSpinorRatios(const RefVectorWithLeader<SPOSetT>& spo_list,
                                          const RefVectorWithLeader<const VirtualParticleSet>& vp_list,
                                          const RefVector<ValueVectorT<DPValue>>& psi_list,
                                          const RefVector<std::pair<ValueVector, ValueVector>>& spinor_multiplier_list,
                                          const std::vector<const DPValue*>& invRow_ptr_list,
                                          std::vector<std::vector<ValueType>>& ratios_list) const;

  /** evaluate the values, gradients and laplacians of this single-particle orbital set
   * @param P current ParticleSet
   * @param iat active particle
   * @param psi values of the SPO
   * @param dpsi gradients of the SPO
   * @param d2psi laplacians of the SPO
   */
  virtual void evaluateVGL(const ParticleSet& P,
                           int iat,
                           ValueVectorT<ValueAlias<float, ValueType>>& psi,
                           GradVectorT<ValueAlias<float, ValueType>>& dpsi,
                           ValueVectorT<ValueAlias<float, ValueType>>& d2psi);

  virtual void evaluateVGL(const ParticleSet& P,
                           int iat,
                           ValueVectorT<ValueAlias<double, ValueType>>& psi,
                           GradVectorT<ValueAlias<double, ValueType>>& dpsi,
                           ValueVectorT<ValueAlias<double, ValueType>>& d2psi);

  /** evaluate the values, gradients and laplacians and spin gradient of this single-particle orbital set
   * @param P current ParticleSet
   * @param iat active particle
   * @param psi values of the SPO
   * @param dpsi gradients of the SPO
   * @param d2psi laplacians of the SPO
   * @param dspin spin gradients of the SPO
   */
  virtual void evaluateVGL_spin(const ParticleSet& P,
                                int iat,
                                ValueVectorT<SPValue>& psi,
                                GradVectorT<SPValue>& dpsi,
                                ValueVectorT<SPValue>& d2psi,
                                ValueVectorT<SPValue>& dspin);
  virtual void evaluateVGL_spin(const ParticleSet& P,
                                int iat,
                                ValueVectorT<DPValue>& psi,
                                GradVectorT<DPValue>& dpsi,
                                ValueVectorT<DPValue>& d2psi,
                                ValueVectorT<DPValue>& dspin);

  /** evaluate the values this single-particle orbital sets of multiple walkers
   * @param spo_list the list of SPOSet pointers in a walker batch
   * @param P_list the list of ParticleSet pointers in a walker batch
   * @param iat active particle
   * @param psi_v_list the list of value vector pointers in a walker batch
   */
  virtual void mw_evaluateValue(const RefVectorWithLeader<SPOSetT>& spo_list,
                                const RefVectorWithLeader<ParticleSet>& P_list,
                                int iat,
                                const RefVector<ValueVectorT<SPValue>>& psi_v_list) const;
  virtual void mw_evaluateValue(const RefVectorWithLeader<SPOSetT>& spo_list,
                                const RefVectorWithLeader<ParticleSet>& P_list,
                                int iat,
                                const RefVector<ValueVectorT<DPValue>>& psi_v_list) const;

  /** evaluate the values, gradients and laplacians of this single-particle orbital sets of multiple walkers
   * @param spo_list the list of SPOSet pointers in a walker batch
   * @param P_list the list of ParticleSet pointers in a walker batch
   * @param iat active particle
   * @param psi_v_list the list of value vector pointers in a walker batch
   * @param dpsi_v_list the list of gradient vector pointers in a walker batch
   * @param d2psi_v_list the list of laplacian vector pointers in a walker batch
   */
  virtual void mw_evaluateVGL(const RefVectorWithLeader<SPOSetT>& spo_list,
                              const RefVectorWithLeader<ParticleSet>& P_list,
                              int iat,
                              const RefVector<ValueVectorT<SPValue>>& psi_v_list,
                              const RefVector<GradVectorT<SPValue>>& dpsi_v_list,
                              const RefVector<ValueVectorT<SPValue>>& d2psi_v_list) const;
  virtual void mw_evaluateVGL(const RefVectorWithLeader<SPOSetT>& spo_list,
                              const RefVectorWithLeader<ParticleSet>& P_list,
                              int iat,
                              const RefVector<ValueVectorT<DPValue>>& psi_v_list,
                              const RefVector<GradVectorT<DPValue>>& dpsi_v_list,
                              const RefVector<ValueVectorT<DPValue>>& d2psi_v_list) const;

  /** evaluate the values, gradients and laplacians and spin gradient of this single-particle orbital sets of multiple walkers
   * @param spo_list the list of SPOSet pointers in a walker batch
   * @param P_list the list of ParticleSet pointers in a walker batch
   * @param iat active particle
   * @param psi_v_list the list of value vector pointers in a walker batch
   * @param dpsi_v_list the list of gradient vector pointers in a walker batch
   * @param d2psi_v_list the list of laplacian vector pointers in a walker batch
   * @param mw_dspin is a dual matrix of spin gradients [nw][norb]
   * Note that the device side of mw_dspin is up to date
   */
  virtual void mw_evaluateVGLWithSpin(const RefVectorWithLeader<SPOSetT>& spo_list,
                                      const RefVectorWithLeader<ParticleSet>& P_list,
                                      int iat,
                                      const RefVector<ValueVectorT<SPValue>>& psi_v_list,
                                      const RefVector<GradVectorT<SPValue>>& dpsi_v_list,
                                      const RefVector<ValueVectorT<SPValue>>& d2psi_v_list,
                                      OffloadMatrix<SPComplex>& mw_dspin) const;
  virtual void mw_evaluateVGLWithSpin(const RefVectorWithLeader<SPOSetT>& spo_list,
                                      const RefVectorWithLeader<ParticleSet>& P_list,
                                      int iat,
                                      const RefVector<ValueVectorT<DPValue>>& psi_v_list,
                                      const RefVector<GradVectorT<DPValue>>& dpsi_v_list,
                                      const RefVector<ValueVectorT<DPValue>>& d2psi_v_list,
                                      OffloadMatrix<DPComplex>& mw_dspin) const;

  /** evaluate the values, gradients and laplacians of this single-particle orbital sets and determinant ratio
   *  and grads of multiple walkers. Device data of phi_vgl_v must be up-to-date upon return
   * @param spo_list the list of SPOSet pointers in a walker batch
   * @param P_list the list of ParticleSet pointers in a walker batch
   * @param iat active particle
   * @param phi_vgl_v orbital values, gradients and laplacians of all the walkers
   * @param psi_ratio_grads_v determinant ratio and grads of all the walkers
   */
  virtual void mw_evaluateVGLandDetRatioGrads(const RefVectorWithLeader<SPOSetT>& spo_list,
                                              const RefVectorWithLeader<ParticleSet>& P_list,
                                              int iat,
                                              const std::vector<const SPValue*>& invRow_ptr_list,
                                              OffloadMWVGLArrayT<SPValue>& phi_vgl_v,
                                              std::vector<SPValue>& ratios,
                                              std::vector<GradTypeT<SPValue>>& grads) const;
  virtual void mw_evaluateVGLandDetRatioGrads(const RefVectorWithLeader<SPOSetT>& spo_list,
                                              const RefVectorWithLeader<ParticleSet>& P_list,
                                              int iat,
                                              const std::vector<const DPValue*>& invRow_ptr_list,
                                              OffloadMWVGLArrayT<DPValue>& phi_vgl_v,
                                              std::vector<DPValue>& ratios,
                                              std::vector<GradTypeT<DPValue>>& grads) const;

  /** evaluate the values, gradients and laplacians of this single-particle orbital sets and determinant ratio
   *  and grads of multiple walkers. Device data of phi_vgl_v must be up-to-date upon return.
   *  Includes spin gradients
   * @param spo_list the list of SPOSet pointers in a walker batch
   * @param P_list the list of ParticleSet pointers in a walker batch
   * @param iat active particle
   * @param phi_vgl_v orbital values, gradients and laplacians of all the walkers
   * @param ratios, ratios of all walkers
   * @param grads, spatial gradients of all walkers
   * @param spingrads, spin gradients of all walkers
   */
  virtual void mw_evaluateVGLandDetRatioGradsWithSpin(const RefVectorWithLeader<SPOSetT>& spo_list,
                                                      const RefVectorWithLeader<ParticleSet>& P_list,
                                                      int iat,
                                                      const std::vector<const SPValue*>& invRow_ptr_list,
                                                      OffloadMWVGLArrayT<SPValue>& phi_vgl_v,
                                                      std::vector<SPValue>& ratios,
                                                      std::vector<GradTypeT<SPValue>>& grads,
                                                      std::vector<SPValue>& spingrads) const;
  virtual void mw_evaluateVGLandDetRatioGradsWithSpin(const RefVectorWithLeader<SPOSetT>& spo_list,
                                                      const RefVectorWithLeader<ParticleSet>& P_list,
                                                      int iat,
                                                      const std::vector<const DPValue*>& invRow_ptr_list,
                                                      OffloadMWVGLArrayT<DPValue>& phi_vgl_v,
                                                      std::vector<DPValue>& ratios,
                                                      std::vector<GradTypeT<DPValue>>& grads,
                                                      std::vector<DPValue>& spingrads) const;

  /** evaluate the values, gradients and hessians of this single-particle orbital set
   * @param P current ParticleSet
   * @param iat active particle
   * @param psi values of the SPO
   * @param dpsi gradients of the SPO
   * @param grad_grad_psi hessians of the SPO
   */
  virtual void evaluateVGH(const ParticleSet& P,
                           int iat,
                           ValueVector& psi,
                           GradVector& dpsi,
                           HessVector& grad_grad_psi);

  /** evaluate the values, gradients, hessians, and grad hessians of this single-particle orbital set
   * @param P current ParticleSet
   * @param iat active particle
   * @param psi values of the SPO
   * @param dpsi gradients of the SPO
   * @param grad_grad_psi hessians of the SPO
   * @param grad_grad_grad_psi grad hessians of the SPO
   */
  virtual void evaluateVGHGH(const ParticleSet& P,
                             int iat,
                             ValueVector& psi,
                             GradVector& dpsi,
                             HessVector& grad_grad_psi,
                             GGGVector& grad_grad_grad_psi);

  /** evaluate the values of this single-particle orbital set
   * @param P current ParticleSet
   * @param iat active particle
   * @param psi values of the SPO
   */
  virtual void evaluate_spin(const ParticleSet& P, int iat, ValueVectorT<SPValue>& psi, ValueVectorT<SPValue>& dpsi);
  virtual void evaluate_spin(const ParticleSet& P, int iat, ValueVectorT<DPValue>& psi, ValueVectorT<DPValue>& dpsi);

  /** evaluate the third derivatives of this single-particle orbital set
   * @param P current ParticleSet
   * @param first first particle
   * @param last last particle
   * @param grad_grad_grad_logdet third derivatives of the SPO
   */
  virtual void evaluateThirdDeriv(const ParticleSet& P, int first, int last, GGGMatrix& grad_grad_grad_logdet);

  /** evaluate the values, gradients and laplacians of this single-particle orbital for [first,last) particles
   * @param[in] P current ParticleSet
   * @param[in] first starting index of the particles
   * @param[in] last ending index of the particles
   * @param[out] logdet determinant matrix to be inverted
   * @param[out] dlogdet gradients
   * @param[out] d2logdet laplacians
   *
   */
  virtual void evaluate_notranspose(const ParticleSet& P,
                                    int first,
                                    int last,
                                    ValueMatrixT<ValueAlias<float, ValueType>>& logdet,
                                    GradMatrixT<ValueAlias<float, ValueType>>& dlogdet,
                                    ValueMatrixT<ValueAlias<float, ValueType>>& d2logdet);

  virtual void evaluate_notranspose(const ParticleSet& P,
                                    int first,
                                    int last,
                                    ValueMatrixT<ValueAlias<double, ValueType>>& logdet,
                                    GradMatrixT<ValueAlias<double, ValueType>>& dlogdet,
                                    ValueMatrixT<ValueAlias<double, ValueType>>& d2logdet);

  /** evaluate the values, gradients and laplacians of this single-particle orbital for [first,last) particles, including the spin gradient
   * @param P current ParticleSet
   * @param first starting index of the particles
   * @param last ending index of the particles
   * @param logdet determinant matrix to be inverted
   * @param dlogdet gradients
   * @param d2logdet laplacians
   * @param dspinlogdet, spin gradients
   *
   * default implementation will abort for all SPOSets except SpinorSet
   *
   */
  virtual void evaluate_notranspose_spin(const ParticleSet& P,
                                         int first,
                                         int last,
                                         ValueMatrixT<SPValue>& logdet,
                                         GradMatrixT<SPValue>& dlogdet,
                                         ValueMatrixT<SPValue>& d2logdet,
                                         ValueMatrixT<SPValue>& dspinlogdet);
  virtual void evaluate_notranspose_spin(const ParticleSet& P,
                                         int first,
                                         int last,
                                         ValueMatrixT<DPValue>& logdet,
                                         GradMatrixT<DPValue>& dlogdet,
                                         ValueMatrixT<DPValue>& d2logdet,
                                         ValueMatrixT<DPValue>& dspinlogdet);

  virtual void mw_evaluate_notranspose(const RefVectorWithLeader<SPOSetT>& spo_list,
                                       const RefVectorWithLeader<ParticleSet>& P_list,
                                       int first,
                                       int last,
                                       const RefVector<ValueMatrixT<SPValue>>& logdet_list,
                                       const RefVector<GradMatrixT<SPValue>>& dlogdet_list,
                                       const RefVector<ValueMatrixT<SPValue>>& d2logdet_list) const;
  virtual void mw_evaluate_notranspose(const RefVectorWithLeader<SPOSetT>& spo_list,
                                       const RefVectorWithLeader<ParticleSet>& P_list,
                                       int first,
                                       int last,
                                       const RefVector<ValueMatrixT<DPValue>>& logdet_list,
                                       const RefVector<GradMatrixT<DPValue>>& dlogdet_list,
                                       const RefVector<ValueMatrixT<DPValue>>& d2logdet_list) const;

  /** evaluate the values, gradients and hessians of this single-particle orbital for [first,last) particles
   * @param P current ParticleSet
   * @param first starting index of the particles
   * @param last ending index of the particles
   * @param logdet determinant matrix to be inverted
   * @param dlogdet gradients
   * @param grad_grad_logdet hessians
   *
   */
  virtual void evaluate_notranspose(const ParticleSet& P,
                                    int first,
                                    int last,
                                    ValueMatrixT<SPValue>& logdet,
                                    GradMatrixT<SPValue>& dlogdet,
                                    HessMatrix& grad_grad_logdet);
  virtual void evaluate_notranspose(const ParticleSet& P,
                                    int first,
                                    int last,
                                    ValueMatrixT<DPValue>& logdet,
                                    GradMatrixT<DPValue>& dlogdet,
                                    HessMatrix& grad_grad_logdet);

  /** evaluate the values, gradients, hessians and third derivatives of this single-particle orbital for [first,last) particles
   * @param P current ParticleSet
   * @param first starting index of the particles
   * @param last ending index of the particles
   * @param logdet determinant matrix to be inverted
   * @param dlogdet gradients
   * @param grad_grad_logdet hessians
   * @param grad_grad_grad_logdet third derivatives
   *
   */
  virtual void evaluate_notranspose(const ParticleSet& P,
                                    int first,
                                    int last,
                                    ValueMatrix& logdet,
                                    GradMatrix& dlogdet,
                                    HessMatrix& grad_grad_logdet,
                                    GGGMatrix& grad_grad_grad_logdet);

  /** evaluate the gradients of this single-particle orbital
   *  for [first,last) target particles with respect to the given source particle
   * @param P current ParticleSet
   * @param first starting index of the particles
   * @param last ending index of the particles
   * @param iat_src source particle index
   * @param gradphi gradients
   *
   */
  virtual void evaluateGradSource(const ParticleSet& P,
                                  int first,
                                  int last,
                                  const ParticleSet& source,
                                  int iat_src,
                                  GradMatrix& gradphi);

  /** evaluate the gradients of values, gradients, laplacians of this single-particle orbital
   *  for [first,last) target particles with respect to the given source particle
   * @param P current ParticleSet
   * @param first starting index of the particles
   * @param last ending index of the particles
   * @param iat_src source particle index
   * @param gradphi gradients of values
   * @param grad_grad_phi gradients of gradients
   * @param grad_lapl_phi gradients of laplacians
   *
   */
  virtual void evaluateGradSource(const ParticleSet& P,
                                  int first,
                                  int last,
                                  const ParticleSet& source,
                                  int iat_src,
                                  GradMatrix& grad_phi,
                                  HessMatrix& grad_grad_phi,
                                  GradMatrix& grad_lapl_phi);

  /** @brief Returns a row of d/dR_iat phi_j(r) evaluated at position r.  
   *
   *  @param[in] P particle set.
   *  @param[in] iel The electron at which to evaluate phi(r_iel)
   *  @param[in] source ion particle set.
   *  @param[in] iat_src ion ID w.r.t. which to take derivative.
   *  @param[in,out] gradphi Vector of d/dR_iat phi_j(r).
   *  @return Void
   */
  virtual void evaluateGradSourceRow(const ParticleSet& P,
                                     int iel,
                                     const ParticleSet& source,
                                     int iat_src,
                                     GradVector& gradphi);


  /** evaluate the strain derivatives of the values of this single-particle orbital set
   * for [first,last) particles
   *
   * Under the convention that the strained orbital satisfies
   * \f$ \phi_{\epsilon}(\mathbf{r}') = \phi(\mathbf{r}) \f$,
   * the explicit strain derivative of the orbital value vanishes,
   * \f[
   *   \frac{\partial \phi}{\partial \epsilon_{\mu\nu}} = 0.
   * \f]
   *
   * @param P current ParticleSet
   * @param first starting index of the particles
   * @param last ending index of the particles
   * @param mu first strain index
   * @param nu second strain index
   * @param dstrain_phi strain derivative of orbital values
   *
   * Note: a term -delta_{mu nu}/2 phi would appear if the orbital normalization were preserved under strain.
   * QMCPACK does not enforce orbital normalization, so it is deliberately omitted.
   */
  virtual void evaluateGradStrain(const ParticleSet& P,
                                  int first,
                                  int last,
                                  const int mu,
                                  const int nu,
                                  ValueMatrix& dstrain_phi);

  /** evaluate the strain derivatives of the values, gradients, and laplacians
   * of this single-particle orbital set for [first,last) particles
   *
   * Under the convention that the strained orbital satisfies
   * \f$ \phi_{\epsilon}(\mathbf{r}') = \phi(\mathbf{r}) \f$,
   * the explicit orbital value strain derivative vanishes,
   * while the differential operators transform under strain.  The default
   * implementation corresponds to
   * \f[
   *   \frac{\partial \phi}{\partial \epsilon_{\mu\nu}} = 0,
   * \f]
   * \f[
   *   \frac{\partial}{\partial \epsilon_{\mu\nu}}
   *   \left(\partial_{\lambda}\phi\right)
   *   =
   *   -\delta_{\lambda\mu}\,\partial_{\nu}\phi,
   * \f]
   * and
   * \f[
   *   \frac{\partial}{\partial \epsilon_{\mu\nu}}
   *   \left(\nabla^2\phi\right)
   *   =
   *   -2\,\partial_{\mu}\partial_{\nu}\phi.
   * \f]
   *
   * @param P current ParticleSet
   * @param first starting index of the particles
   * @param last ending index of the particles
   * @param mu first strain index
   * @param nu second strain index
   * @param dstrain_phi strain derivative of orbital values
   * @param dstrain_gradphi strain derivative of orbital gradients
   * @param dstrain_laplphi strain derivative of orbital laplacians
   */
  virtual void evaluateGradStrain(const ParticleSet& P,
                                  int first,
                                  int last,
                                  const int mu,
                                  const int nu,
                                  ValueMatrix& dstrain_phi,
                                  GradMatrix& dstrain_gradphi,
                                  ValueMatrix& dstrain_laplphi);

  /// per-component matrices for evaluateGradStrainAll, indexed [mu * OHMMS_DIM + nu]
  using StrainValueMatrices = std::array<ValueMatrix, OHMMS_DIM * OHMMS_DIM>;
  using StrainGradMatrices  = std::array<GradMatrix, OHMMS_DIM * OHMMS_DIM>;

  /** all (mu,nu) components of evaluateGradStrain(P, first, last, mu, nu, dphi, dgradphi, dlaplphi) at once.
   *  Every output matrix must already be sized [last-first][number of orbitals].  The default evaluates the
   *  orbitals once per particle (evaluateVGH) and fills each component exactly as the single-component default
   *  does.  An SPOSet that overrides that single-component version must override this one consistently.
   */
  virtual void evaluateGradStrainAll(const ParticleSet& P,
                                     int first,
                                     int last,
                                     StrainValueMatrices& dstrain_phi,
                                     StrainGradMatrices& dstrain_gradphi,
                                     StrainValueMatrices& dstrain_laplphi);

  /** access the k point related to the given orbital */
  virtual PosType get_k(int orb) { return PosType(); }

  /** initialize a shared resource and hand it to collection
   */
  virtual void createResource(ResourceCollection& collection) const {}

  /** acquire a shared resource from collection
   */
  virtual void acquireResource(ResourceCollection& collection, const RefVectorWithLeader<SPOSetT>& spo_list) const {}

  /** return a shared resource to collection
   */
  virtual void releaseResource(ResourceCollection& collection, const RefVectorWithLeader<SPOSetT>& spo_list) const {}

  /** make a clone of itself
   * every derived class must implement this to have threading working correctly.
   */
  [[noreturn]] virtual std::unique_ptr<SPOSetT> makeClone() const;

  /** Used only by cusp correction in AOS LCAO.
   * Ye: the SoA LCAO moves all this responsibility to the builder.
   * This interface should be removed with AoS.
   */
  virtual bool transformSPOSet() { return true; }

  /** finalize the construction of SPOSet
   *
   * for example, classes serving accelerators may need to transfer data from host to device
   * after the host side objects are built.
   */
  virtual void finalizeConstruction() {}

  /// return object name
  const std::string& getName() const { return my_name_; }

  /// return class name
  virtual std::string getClassName() const = 0;

protected:
  /// name of the object, unique identifier
  const std::string my_name_;
  ///number of Single-particle orbitals.
  const IndexType OrbitalSetSize;
};

using SPOSet    = SPOSetT<QMCTraits::QTBase::ValueType>;
using SPOSetPtr = SPOSet*;

} // namespace qmcplusplus
#endif

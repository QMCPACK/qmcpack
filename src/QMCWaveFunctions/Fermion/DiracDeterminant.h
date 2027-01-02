//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2020 QMCPACK developers.
//
// File developed by: Bryan Clark, bclark@Princeton.edu, Princeton University
//                    Ken Esler, kpesler@gmail.com, University of Illinois at Urbana-Champaign
//                    Miguel Morales, moralessilva2@llnl.gov, Lawrence Livermore National Laboratory
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Raymond Clay III, j.k.rofling@gmail.com, Lawrence Livermore National Laboratory
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


/**@file DiracDeterminant.h
 * @brief Declaration of DiracDeterminant with a S(ingle)P(article)O(rbital)Set
 */
#ifndef QMCPLUSPLUS_DIRACDETERMINANT_H
#define QMCPLUSPLUS_DIRACDETERMINANT_H

#include "QMCWaveFunctions/Fermion/DiracDeterminantBase.h"
#include <PlatformSelector.hpp>
#include "DiracMatrix.h"
#include "Fermion/DelayedUpdate.h"
#if defined(ENABLE_CUDA) || defined(ENABLE_SYCL)
#include "InverterAccel.hpp"
#include "Fermion/DelayedUpdateAccel.h"
#endif

namespace qmcplusplus
{
template<PlatformKind P, typename T, typename FP_T>
struct AccelEngine;

template<typename T, typename FP_T>
struct AccelEngine<PlatformKind::CPU, T, FP_T>
{
  static constexpr bool inverter_supported = false;
  DelayedUpdate<T> update_eng_;
};

#if defined(ENABLE_CUDA) || defined(ENABLE_SYCL)
template<PlatformKind P, typename T, typename FP_T>
struct AccelEngine
{
  static constexpr bool inverter_supported = true;
  DelayedUpdateAccel<P, T> update_eng_;
  typename InverterAccel<P, FP_T>::Inverter inverter_;
};
#endif

/** implements delayed update on CPU using BLAS
 * @tparam VT base precision value type of the delayed update engine
 * @tparam FPVT high precision value type for matrix inversion, FPVT >= VT
 */
template<PlatformKind PL = PlatformKind::CPU,
         typename VT     = QMCTraits::ValueType,
         typename FPVT   = QMCTraits::QTFull::ValueType>
class DiracDeterminant : public DiracDeterminantBase
{
protected:
  const int ndelay_;

  ///reset the size: with the number of particles and number of orbtials
  void resize(int nel, int morb);

public:
  using DetValue       = VT;
  using DetGrad        = TinyVector<VT, DIM>;
  using DetValueVector = Vector<VT>;
  using DetValueMatrix = Matrix<VT>;
  using DetGradVector  = Vector<DetGrad>;
  using DetGradMatrix  = Matrix<DetGrad>;

  using ValueVector = SPOSet::ValueVector;
  using ValueMatrix = SPOSet::ValueMatrix;
  using GradVector  = SPOSet::GradVector;
  using GradMatrix  = SPOSet::GradMatrix;
  using HessMatrix  = SPOSet::HessMatrix;
  using HessVector  = SPOSet::HessVector;

  using mValueType = QMCTraits::QTFull::ValueType;
  using mGradType  = TinyVector<mValueType, DIM>;

  /** constructor
   *@param spos the single-particle orbital set
   *@param first index of the first particle
   *@param last index of last particle
   *@param ndelay delayed update rank
   */
  DiracDeterminant(SPOSet& phi,
                   int first,
                   int last,
                   int ndelay                          = 1,
                   DetMatInvertor matrix_inverter_kind = DetMatInvertor::ACCEL);

  ~DiracDeterminant() override;

  // copy constructor and assign operator disabled
  DiracDeterminant(const DiracDeterminant& s)            = delete;
  DiracDeterminant& operator=(const DiracDeterminant& s) = delete;

  std::string getClassName() const override { return "DiracDeterminant"; }

  void evaluateDerivatives(ParticleSet& P,
                           const LogGL& log_gl,
                           const OptVariables& active,
                           Vector<ValueType>& dlogpsi,
                           Vector<ValueType>& dhpsioverpsi) override;

  void evaluateDerivativesWF(ParticleSet& P, const OptVariables& optvars, Vector<ValueType>& dlogpsi) override;

  void registerData(ParticleSet& P, WFBufferType& buf) override;

  void updateAfterSweep(const ParticleSet& P, ParticleSet::ParticleGradient& G, ParticleSet::ParticleLaplacian& L);

  LogValue updateBuffer(ParticleSet& P, LogGL& log_gl, WFBufferType& buf, bool fromscratch = false) override;

  void copyFromBuffer(ParticleSet& P, WFBufferType& buf) override;

  /** Finds the SPOSet associated with this determinant, and registers it with WFN wrapper
   */
  void registerTWFFastDerivWrapper(const ParticleSet& P, TWFFastDerivWrapper& twf) const final;

  /** return the ratio only for the  iat-th partcle move
   * @param P current configuration
   * @param iat the particle thas is being moved
   */
  PsiValue ratio(ParticleSet& P, int iat) override;

  //Ye: TODO, good performance needs batched SPO evaluation.
  //void mw_calcRatio(const std::vector<WaveFunctionComponent*>& wfc_list,
  //                  const std::vector<ParticleSet*>& p_list,
  //                  int iat,
  //                  std::vector<PsiValue>& ratios) override;

  /** compute multiple ratios for a particle move
   */
  void evaluateRatios(const VirtualParticleSet& VP, std::vector<ValueType>& ratios) override;

  void evaluateSpinorRatios(const VirtualParticleSet& VP,
                            const std::pair<ValueVector, ValueVector>& spinor_multipler,
                            std::vector<ValueType>& ratios) override;

  void evaluateWeightedDerivRatios(const VirtualParticleSet& VP,
                                   const OptVariables& optvars,
                                   const std::vector<ValueType>& weights,
                                   const std::vector<ValueType>& comp_ratios,
                                   Vector<ValueType>& dhpsioverpsi) override;

  void evaluateWeightedSpinorDerivRatios(const VirtualParticleSet& VP,
                                         const std::pair<ValueVector, ValueVector>& spinor_multipler,
                                         const OptVariables& optvars,
                                         const std::vector<ValueType>& weights,
                                         const std::vector<ValueType>& comp_ratios,
                                         Vector<ValueType>& dhpsioverpsi) override;

  PsiValue ratioGrad(ParticleSet& P, int iat, GradType& grad_iat) override;

  PsiValue ratioGradWithSpin(ParticleSet& P, int iat, GradType& grad_iat, ComplexType& spingrad) final;

  void mw_ratioGrad(const RefVectorWithLeader<WaveFunctionComponent>& wfc_list,
                    const RefVectorWithLeader<ParticleSet>& p_list,
                    int iat,
                    std::vector<PsiValue>& ratios,
                    std::vector<GradType>& grad_new) const override;

  void mw_ratioGradWithSpin(const RefVectorWithLeader<WaveFunctionComponent>& wfc_list,
                            const RefVectorWithLeader<ParticleSet>& p_list,
                            int iat,
                            std::vector<PsiValue>& ratios,
                            std::vector<GradType>& grad_new,
                            std::vector<ComplexType>& spingrad_new) const override
  { mw_ratioGradWithSpin_serialized(wfc_list, p_list, iat, ratios, grad_new, spingrad_new); }

  GradType evalGrad(ParticleSet& P, int iat) override;

  GradType evalGradWithSpin(ParticleSet& P, int iat, ComplexType& spingrad) final;

  void mw_evalGradWithSpin(const RefVectorWithLeader<WaveFunctionComponent>& wfc_list,
                           const RefVectorWithLeader<ParticleSet>& p_list,
                           int iat,
                           std::vector<GradType>& grad_now,
                           std::vector<ComplexType>& spingrad_now) const override
  { mw_evalGradWithSpin_serialized(wfc_list, p_list, iat, grad_now, spingrad_now); }

  GradType evalGradSource(ParticleSet& P, ParticleSet& source, int iat) override;

  GradType evalGradSource(ParticleSet& P,
                          ParticleSet& source,
                          int iat,
                          TinyVector<ParticleSet::ParticleGradient, OHMMS_DIM>& grad_grad,
                          TinyVector<ParticleSet::ParticleLaplacian, OHMMS_DIM>& lapl_grad) override;

  /** move was accepted, update the real container
   */
  void acceptMove(ParticleSet& P, int iat, bool safe_to_delay = false) override;

  void mw_accept_rejectMove(const RefVectorWithLeader<WaveFunctionComponent>& wfc_list,
                            const RefVectorWithLeader<ParticleSet>& p_list,
                            int iat,
                            const std::vector<bool>& isAccepted,
                            bool safe_to_delay = false) const override
  {
    for (int iw = 0; iw < wfc_list.size(); iw++)
      if (isAccepted[iw])
        wfc_list[iw].acceptMove(p_list[iw], iat, safe_to_delay);
      else
        wfc_list[iw].restore(iat);
  }

  void completeUpdates() override;

  void mw_completeUpdates(const RefVectorWithLeader<WaveFunctionComponent>& wfc_list) const override
  {
    for (int iw = 0; iw < wfc_list.size(); iw++)
      wfc_list[iw].completeUpdates();
  }

  /** move was rejected. copy the real container to the temporary to move on
   */
  void restore(int iat) override;

  ///evaluate log of a determinant for a particle set
  LogValue evaluateLog(const ParticleSet& P, LogGL& log_gl) override;

  //Ye: TODO, good performance needs batched SPO evaluation.
  //void mw_evaluateLog(const std::vector<WaveFunctionComponent*>& wfc_list,
  //                    const std::vector<ParticleSet*>& p_list,
  //                    const std::vector<ParticleSet::ParticleGradient*>& G_list,
  //                    const std::vector<ParticleSet::ParticleLaplacian*>& L_list) override;

  void recompute(const ParticleSet& P) override;

  LogValue evaluateGL(const ParticleSet& P, LogGL& log_gl, bool fromscratch) override;

  void evaluateHessian(ParticleSet& P, HessVector& grad_grad_psi) override;

  /** cloning function
   * @param tqp target particleset
   * @param spo spo set
   *
   * This interface is exposed only to SlaterDet and its derived classes
   * can overwrite to clone itself correctly.
   */
  std::unique_ptr<DiracDeterminantBase> makeCopy(SPOSet& phi) const override;

  void evaluateRatiosAlltoOne(ParticleSet& P, std::vector<ValueType>& ratios) override;

  /// return for testing
#ifndef NDEBUG
  ValueMatrix& getPsiMinv() override
#else
  ValueMatrix& getPsiMinv()
#endif
  {
    if constexpr (std::is_same_v<VT, ValueType>)
      return psiM;
    else
    {
      psiMinv_dp_.resize(psiM.rows(), psiM.cols());
      for (size_t i = 0; i < psiM.size(); ++i)
        psiMinv_dp_.data()[i] = static_cast<ValueType>(psiM.data()[i]);
      return psiMinv_dp_;
    }
  }

  /// psiM(j,i) \f$= \psi_j({\bf r}_i)\f$
  DetValueMatrix psiM_temp;

  /// inverse transpose of psiM(j,i) \f$= \psi_j({\bf r}_i)\f$
  DetValueMatrix psiM;

  /// temporary container for testing
  DetValueMatrix psiMinv;

  /// dpsiM(i,j) \f$= \nabla_i \psi_j({\bf r}_i)\f$
  DetGradMatrix dpsiM;

  /// d2psiM(i,j) \f$= \nabla_i^2 \psi_j({\bf r}_i)\f$
  DetValueMatrix d2psiM;

  /// Used for force computations
  GradMatrix grad_source_psiM, grad_lapl_source_psiM;
  HessMatrix grad_grad_source_psiM;

  GradMatrix phi_alpha_Minv, grad_phi_Minv;
  ValueMatrix lapl_phi_Minv;
  HessMatrix grad_phi_alpha_Minv;

  /// value of single-particle orbital for particle-by-particle update
  DetValueVector psiV;
  DetValueVector dspin_psiV;
  DetGradVector dpsiV;
  DetValueVector d2psiV;

  /// the row of up-to-date inverse matrix
  DetValueVector invRow;

  /** row id correspond to the up-to-date invRow. [0 norb), invRow is ready; -1, invRow is not valid.
   *  This id is set after calling getInvRow indicating invRow has been prepared for the invRow_id row
   *  ratioGrad checks if invRow_id is consistent. If not, invRow needs to be recomputed.
   *  acceptMove and completeUpdates mark invRow invalid by setting invRow_id to -1
   */
  int invRow_id;

  PsiValue curRatio;
  VT* FirstAddressOfdV;
  VT* LastAddressOfdV;

private:
  /// host-precision cache for getPsiMinv() when VT != ValueType
  ValueMatrix psiMinv_dp_;

  /// accelerator (delayed update + solver) engine
  AccelEngine<PL, VT, FPVT> accel_engine_;

  /// slow but doesn't consume device memory
  DiracMatrix<QMCTraits::QTFull::ValueType> host_inverter_;

  /// selected scheme for inversion
  const DetMatInvertor matrix_inverter_kind_;

  /// invert psiM or its copies
  void invertPsiM(const DetValueMatrix& logdetT, DetValueMatrix& invMat);

  /// Resize all temporary arrays required for force computation.
  void resizeScratchObjectsForIonDerivs();

  /// internal function computing ratio and gradients after computing the SPOs, used by ratioGrad.
  PsiValue ratioGrad_compute(int iat, GradType& grad_iat);
};

extern template class DiracDeterminant<>;
#if !defined(MIXED_PRECISION)
extern template class DiracDeterminant<PlatformKind::CPU,
                                       ValueAlias<float, QMCTraits::ValueType>,
                                       QMCTraits::QTFull::ValueType>;
#endif
#if defined(ENABLE_CUDA)
extern template class DiracDeterminant<PlatformKind::CUDA, QMCTraits::ValueType, QMCTraits::QTFull::ValueType>;
#if !defined(MIXED_PRECISION)
extern template class DiracDeterminant<PlatformKind::CUDA,
                                       ValueAlias<float, QMCTraits::ValueType>,
                                       QMCTraits::QTFull::ValueType>;
#endif
#endif
#if defined(ENABLE_SYCL)
extern template class DiracDeterminant<PlatformKind::SYCL, QMCTraits::ValueType, QMCTraits::QTFull::ValueType>;
#if !defined(MIXED_PRECISION)
extern template class DiracDeterminant<PlatformKind::SYCL,
                                       ValueAlias<float, QMCTraits::ValueType>,
                                       QMCTraits::QTFull::ValueType>;
#endif
#endif

} // namespace qmcplusplus
#endif

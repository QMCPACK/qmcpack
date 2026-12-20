//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2026 QMCPACK developers.
//
// File developed by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//////////////////////////////////////////////////////////////////////////////////////

#ifndef QMCPLUSPLUS_MULTIDIRACDETERMINANT_ADJOINT_H
#define QMCPLUSPLUS_MULTIDIRACDETERMINANT_ADJOINT_H

#include <memory>
#include <utility>
#include <vector>

#include "Configuration.h"
#include "Particle/ParticleSet.h"
#include "QMCWaveFunctions/SPOSet.h"
#include "QMCWaveFunctions/TWFFastDerivWrapper.h"
#include "QMCWaveFunctions/Fermion/ci_configuration2.h"
#include "QMCWaveFunctions/Fermion/DiracMatrix.h"
#include "QMCWaveFunctions/Fermion/ExcitationTree.h"
#include "Utilities/TimerManager.h"

namespace qmcplusplus
{
class VirtualParticleSet;

/** CPU-only MultiDiracDeterminant combining the Filippi-Assaraf-Moroni (2016)
 *  adjoint / cofactor linear-functional formulation with an immutable BFS
 *  shared-prefix minor DAG (ExcitationTree) over the packed table matrix
 *  T = M_0^{-1} M_virt (Clark et al. 2011).
 *
 *  @par Lifecycle and precision
 *  - Proposed moves (evalGrad*, evalRatio*, evalRatiosVP*, evalSpinorRatiosVP*)
 *    evaluate O(N_orb) linear functionals with zero side effects on psiMinv,
 *    table_matrix_, or ratios_to_ref_, so restore() is a no-op and exact ratios
 *    are returned even at reference-determinant nodes (r0 = 0).
 *  - Accepted moves (acceptMove) perform rank-1 updates of psiMinv and
 *    table_matrix_ (falling back to full-precision DiracMatrix<PsiValue>
 *    inversion + table rebuild when |r0| <= node_tol_).
 *  - All internal linear algebra runs in base precision ValueType; full
 *    reference inversions use full precision PsiValue.
 *  - Full-walker gradients/Laplacians (evalGradLaplAllFromAdjoint) are batched
 *    across all electrons via two BLAS-3 gemm calls; orbital-rotation
 *    derivatives (evaluateGradsLaplsAllDets) use block-batched directional DAG
 *    tangents (ExcitationTree::evaluateForwardRank1Batch); CI/CSF kinetic+drift
 *    and weighted NLPP derivatives each use a single forward tangent pass.
 */
class MultiDiracDeterminantAdjoint : public QMCTraits
{
public:
  using LogValue     = std::complex<QTFull::RealType>;
  using PsiValue     = QTFull::ValueType;
  using WFBufferType = ParticleSet::Walker_t::WFBuffer_t;

  using ValueVector = SPOSet::ValueVector;
  using ValueMatrix = SPOSet::ValueMatrix;
  using GradVector  = SPOSet::GradVector;
  using GradMatrix  = SPOSet::GradMatrix;

  enum
  {
    ORB_PBYP_RATIO,
    ORB_PBYP_PARTIAL,
    ORB_WALKER
  };

  MultiDiracDeterminantAdjoint(std::unique_ptr<SPOSet>&& spos, bool spinor, int first, int nel);
  MultiDiracDeterminantAdjoint(const MultiDiracDeterminantAdjoint& s);
  MultiDiracDeterminantAdjoint& operator=(const MultiDiracDeterminantAdjoint&) = delete;
  ~MultiDiracDeterminantAdjoint()                                              = default;

  /** Build sorted excitation topology (detData, unique_virt_cols_, excitation_tree_). */
  void createDetData(const int ref_det_id,
                     const std::vector<ci_configuration2>& configlist_unsorted,
                     const std::vector<size_t>& C2nodes_unsorted,
                     std::vector<size_t>& C2nodes_sorted);

  /** Full-walker evaluation: evaluate SPOs (if fromScratch), invert ref det, build full table & ratios. */
  void evaluateForWalkerMove(const ParticleSet& P, bool fromScratch = true);
  void evaluateForWalkerMoveWithSpin(const ParticleSet& P, bool fromScratch = true);

  /** Build the adjoint matrix G(I, J) and scalar R = sum_k eff_C[k] * ratios_to_ref_[k].
   *  When recompute_ratios is true, also updates ratios_to_ref_ in the same pass.
   */
  void buildAdjoint(const ValueVector& eff_C, bool recompute_ratios = false);

  /** Gradient (and optional spin gradient) at current position using the adjoint linear functional. */
  GradType evalGradFromAdjoint(int iat);
  GradType evalGradWithSpinFromAdjoint(int iat, ComplexType& spingrad);

  /** Gradients and Laplacians for all particles in this spin group using the adjoint linear functional. */
  void evalGradLaplAllFromAdjoint(ParticleSet::ParticleGradient& G, ParticleSet::ParticleLaplacian& L);

  /** Single-particle move ratio (and optional new gradient / spin gradient) with zero side effects. */
  PsiValue evalRatioFromAdjoint(const ParticleSet& P, int iat);
  PsiValue evalRatioGradFromAdjoint(const ParticleSet& P, int iat, GradType& grad_new);
  PsiValue evalRatioGradWithSpinFromAdjoint(const ParticleSet& P,
                                            int iat,
                                            GradType& grad_new,
                                            ComplexType& spingrad_new);

  /** Non-local pseudopotential virtual-particle ratios with zero side effects. */
  void evalRatiosVPFromAdjoint(const VirtualParticleSet& VP, std::vector<ValueType>& ratios);
  void evalSpinorRatiosVPFromAdjoint(const VirtualParticleSet& VP,
                                     const std::pair<ValueVector, ValueVector>& spinor_multiplier,
                                     std::vector<ValueType>& ratios);

  /** Commit accepted move for particle iat: update psiM (and derivs if needed),
   *  rank-1 update psiMinv and table_matrix_ (with near-node fallback to full inversion).
   */
  void acceptMove(const ParticleSet& P, int iat);

  /** No-op: proposed moves have zero side effects. */
  void restore(int /*iat*/) {}

  /** Buffer management for walker serialization. */
  void registerData(ParticleSet& P, WFBufferType& buf);
  void updateBuffer(ParticleSet& P, WFBufferType& buf, bool fromscratch);
  void copyFromBuffer(ParticleSet& P, WFBufferType& buf);

  /** On-demand per-unique-determinant gradients and Laplacians (D_k derivatives / D_0)
   *  computed via cofactors for orbital-rotation derivative evaluation.
   */
  void evaluateGradsLaplsAllDets(Matrix<GradType>& grads_out, Matrix<ValueType>& lapls_out);

  /** Adjoint one-body kinetic+drift operator evaluation for all unique determinants:
   *  k_dets[k] = sum_e [ -0.5 * (lapl_e D_k / D_0) - A[FirstIndex+e] . (grad_e D_k / D_0) ]
   *  computed in O(N_e^2 * N_virt + N_edges) without an O(N_e * N_det) loop.
   */
  void evaluateKineticDriftAllDets(const ParticleSet::ParticleGradient& A, ValueVector& k_dets);

  /** Weighted sum of determinant ratios sum_q weights[q] * D_k(r_e -> r_q) / D_0(r_e) in one DAG pass. */
  void evaluateWeightedDetRatiosForVP(const VirtualParticleSet& VP,
                                      const std::vector<ValueType>& weights,
                                      ValueVector& det_ratios_weighted);

  /** Optimization / orbital rotation support. */
  void extractOptimizableObjectRefs(UniqueOptObjRefs& opt_obj_refs) { Phi->extractOptimizableObjectRefs(opt_obj_refs); }
  void checkOutVariables(const OptVariables& active) { Phi->checkOutVariables(active); }
  void buildOptVariables(const std::vector<size_t>& C2node);

  void evaluateDerivatives(ParticleSet& P,
                           const ParticleSet::ParticleGradient& G,
                           const ParticleSet::ParticleLaplacian& L,
                           const OptVariables& optvars,
                           Vector<ValueType>& dlogpsi,
                           Vector<ValueType>& dhpsioverpsi,
                           const MultiDiracDeterminantAdjoint& pseudo_dn,
                           const ValueType& psiCurrent,
                           const std::vector<ValueType>& Coeff,
                           const std::vector<size_t>& C2node_up,
                           const std::vector<size_t>& C2node_dn,
                           const Matrix<GradType>& grads_up,
                           const Matrix<GradType>& grads_dn,
                           const Matrix<ValueType>& lapls_up,
                           const Matrix<ValueType>& lapls_dn);

  void evaluateDerivativesWF(ParticleSet& P,
                             const OptVariables& optvars,
                             Vector<ValueType>& dlogpsi,
                             const MultiDiracDeterminantAdjoint& pseudo_dn,
                             const ValueType& psiCurrent,
                             const std::vector<ValueType>& Coeff,
                             const std::vector<size_t>& C2node_up,
                             const std::vector<size_t>& C2node_dn);

  // Accessors
  int getNumDets() const { return static_cast<int>(ciConfigList->size()); }
  int getNumPtcls() const { return NumPtcls; }
  int getNumOrbitals() const { return NumOrbitals; }
  int getFirstIndex() const { return FirstIndex; }
  int getLastIndex() const { return LastIndex; }
  bool isSpinor() const { return is_spinor_; }
  bool isOptimizable() const { return Phi->isOptimizable(); }
  LogValue getLogValueRefDet() const { return log_value_ref_det_; }
  PsiValue getRAdjoint() const { return static_cast<PsiValue>(R_adjoint_); }
  const ValueVector& getRatiosToRefDet() const { return ratios_to_ref_; }
  const SPOSet& getPhi() const { return *Phi; }
  const std::vector<int>& getDetData() const { return *detData; }
  int getMaxExcLevel() const { return max_exc_level_; }
  int getNdetPerExcLevel(const size_t k) const { return (*ndets_per_excitation_level_)[k]; }
  void registerTWFFastDerivWrapper(const ParticleSet& P, TWFFastDerivWrapper& twf) const;

private:
  void resize();
  void invertRefDetFromPsiM();
  void buildFullTableMatrix();
  void computeLinearFunctional(int e);

  static constexpr RealType node_tol_ = RealType(1e-6);

  std::unique_ptr<SPOSet> Phi;
  const int NumOrbitals;
  const int FirstIndex;
  const int NumPtcls;
  const int LastIndex;
  const bool is_spinor_;

  // Shared read-only CI topology (shallow-copied in makeClone)
  std::shared_ptr<std::vector<ci_configuration2>> ciConfigList;
  std::shared_ptr<std::vector<size_t>> refdet_occup;
  std::shared_ptr<std::vector<int>> detData;
  std::shared_ptr<std::vector<int>> unique_virt_cols_;
  std::shared_ptr<std::vector<int>> ndets_per_excitation_level_;
  std::shared_ptr<ExcitationTree<RealType>> excitation_tree_;
  int max_exc_level_ = 0;
  std::vector<std::vector<int>> lookup_tbl_;

  // Per-walker SPO values & derivatives
  ValueMatrix psiM;
  GradMatrix dpsiM;
  ValueMatrix d2psiM;
  ValueMatrix dspin_psiM;

  // Scratch vectors for proposed single-particle move
  ValueVector psiV;
  GradVector dpsiV;
  ValueVector d2psiV;
  ValueVector dspin_psiV;

  // Transposed inverse (M_0^{-1})^T [row=electron, col=occ orbital],
  // packed virtual table/adjoint matrices [row=occ orbital, col=packed virt orbital],
  // ratios, and adjoint linear-functional state (in base precision ValueType)
  ValueMatrix psiMinv;
  ValueMatrix ref_mat_;
  ValueMatrix psiM_virt_;
  ValueMatrix table_matrix_;
  ValueMatrix G_adjoint_;
  ValueMatrix G_all_;
  ValueMatrix H_all_;
  ValueVector ratios_to_ref_;
  ValueVector g_virt_;
  ValueVector w_virt_;
  ValueVector h_occ_;
  ValueVector u_vec_;
  ValueVector vp_inv_row_;
  ValueVector weighted_psiV_;
  ValueVector psiV_occ_;
  ValueVector workV1_;
  ValueVector workV2_;
  ValueVector c_e_buf_;
  ValueMatrix B_occ_;
  ValueMatrix B_virt_;
  ValueMatrix dT_;
  std::vector<ValueType> tree_val_;
  std::vector<ValueType> tree_adj_;
  DiracMatrix<PsiValue> det_inverter_;

  LogValue log_value_ref_det_{0, 0};
  ValueType R_adjoint_{0};
  int UpdateMode         = ORB_WALKER;
  int WorkingIndex       = 0;
  bool derivs_dirty_     = false;
  int cached_u_electron_ = -1;

  // Timers
  NewTimer& inverse_timer_;
  NewTimer& buildTable_timer_;
  NewTimer& buildAdjoint_timer_;
  NewTimer& evalWalker_timer_;
};

} // namespace qmcplusplus

#endif

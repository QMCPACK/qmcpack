//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2026 QMCPACK developers.
//
// File developed by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Ken Esler, kpesler@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


/** @file
 * @brief Declaration of reciprocal-space one-body and two-body Jastrow factor (kSpaceJastrow).
 */
#ifndef QMCPLUSPLUS_LR_KSPACEJASTROW_H
#define QMCPLUSPLUS_LR_KSPACEJASTROW_H

#include <array>
#include <complex>
#include <iosfwd>
#include <memory>
#include <string>
#include <utility>
#include <vector>
#include "QMCWaveFunctions/WaveFunctionComponent.h"

namespace qmcplusplus
{
/** @ingroup WaveFunctionComponent
 * @brief Reciprocal-space (k-space) one-body and two-body Jastrow factor.
 *
 * Evaluates a long-range Jastrow factor in reciprocal space:
 * \f[
 *   \ln \Psi_k =
 *     \frac{1}{\Omega} \sum_{\mathbf{G} \in \mathcal{G}_1} \operatorname{Re}\!\left(c_{\mathbf{G}}^{(1)} \rho_{\mathbf{G}}^*\right)
 *   + \frac{1}{\Omega} \sum_{\mathbf{G} \in \mathcal{G}_2} c_{\mathbf{G}}^{(2)} |\rho_{\mathbf{G}}|^2,
 *   \qquad
 *   \rho_{\mathbf{G}} = \sum_{j=1}^{N_e} e^{i \mathbf{G} \cdot \mathbf{r}_j},
 * \f]
 * where \f$\mathcal{G}_1\f$ and \f$\mathcal{G}_2\f$ are time-reversal half-spaces of reciprocal
 * lattice vectors within the one-body and two-body cutoffs, respectively.
 *
 * Design notes:
 * - Self-contained: does not use electron-ion/electron-electron distance tables or ParticleSet::StructFact.
 * - Uses 1D separable phase factorization via stored integer Miller indices, requiring
 *   \f$O(N_G^{1/3})\f$ @c sincos evaluations and 2 complex multiplies per G-vector.
 * - Maintains \f$O(N_e + N_{G2})\f$ persistent state (@c one_body_uat_ and @c two_body_rhoG_),
 *   serialized in @c WFBufferType for \f$O(N_e + N_{G2})\f$ buffer restoration and single-pass
 *   @c evaluateGL / @c updateBuffer.
 * - Exposes one-body and two-body parameter sets as independent @c OptimizableObject instances
 *   so they can be optimized separately (e.g. via @c variational_subset).
 */
class kSpaceJastrow : public WaveFunctionComponent
{
public:
  /// Symmetry grouping mode for reciprocal lattice vectors
  enum SymmetryType
  {
    CRYSTAL,   ///< Group G-vectors equivalent by crystal ionic structure factor
    ISOTROPIC, ///< Group G-vectors with equal |G|^2
    NOSYMM     ///< Independent coefficient per G-vector
  };

private:
  using ComplexType     = std::complex<RealType>;
  using FullPrecPos     = TinyVector<FullPrecRealType, OHMMS_DIM>;
  using FullPrecComplex = std::complex<FullPrecRealType>;
  using GIndex          = TinyVector<int, OHMMS_DIM>;

  /// Immutable reciprocal-space G-vector set and symmetry group ranges built at construction
  struct GVecSet
  {
    /// Cartesian G-vectors
    std::vector<PosType> Gvecs;
    /// Integer Miller indices matching @c Gvecs
    std::vector<GIndex> Gvec_indices;
    /// Maximum |Miller index| per axis
    GIndex max_idx{0};
    /// Contiguous inclusive [first_index, last_index] ranges for each symmetry group
    std::vector<std::pair<int, int>> symm_groups;
  };

  /// Independent optimizable coefficient set for either one-body (ComplexType) or two-body (RealType) terms
  template<typename T>
  class OptCoefs : public OptimizableObject
  {
  public:
    OptCoefs(const std::string& id, const GVecSet& G_set);
    OptCoefs(const OptCoefs& old, const GVecSet& G_set);

    void checkInVariablesExclusive(OptVariables& active) final
    {
      myVars.setIndexDefault();
      active.insertFrom(myVars);
    }
    void checkOutVariables(const OptVariables& active) { myVars.getIndex(active); }
    void resetParametersExclusive(const OptVariables& active) final;

    void setCoefficients(const std::vector<RealType>& coefs, const char* label);
    bool hasActiveVars() const;
    int varIndex(int local_idx) const { return myVars.where(local_idx); }
    const std::vector<T>& coefs() const { return unpacked_coefs_; }

  private:
    void unpack();

    const std::vector<std::pair<int, int>>& symm_groups_;
    std::vector<T> symm_coefs_;
    std::vector<T> unpacked_coefs_;
  };

  /// Reference to the source ion ParticleSet (provides reciprocal lattice vectors Gv)
  const ParticleSet& ions_;
  /// Volume normalization prefactor \f$1/\Omega\f$
  const RealType prefactor_;
  /// Immutable one-body and two-body G-vector sets
  const GVecSet one_body_G_;
  const GVecSet two_body_G_;
  /// Maps each G-vector index to its local optimizable variable index in @c one_body_opt_ / @c two_body_opt_
  const std::vector<int> one_body_var_map_;
  const std::vector<int> two_body_var_map_;

  /// Independent optimizable coefficient objects for one-body and two-body terms
  OptCoefs<ComplexType> one_body_opt_;
  OptCoefs<RealType> two_body_opt_;

  /// Electronic two-body structure factor \f$\rho_{\mathbf{G}} = \sum_j e^{i\mathbf{G}\cdot\mathbf{r}_j}\f$
  std::vector<ComplexType> two_body_rhoG_;
  /// Per-electron cached one-body contribution \f$U_i^{(1)}\f$
  std::vector<RealType> one_body_uat_;

  /// 1D separable phase scratch tables for \f$O(N_G^{1/3})\f$ @c sincos evaluation
  std::array<std::vector<RealType>, OHMMS_DIM> phase_1d_;
  std::array<std::vector<ComplexType>, OHMMS_DIM> e2iphi_1d_;
  /// Scratch phase vectors for single-electron evaluations
  std::vector<ComplexType> one_body_e2iGr_;
  std::vector<ComplexType> one_body_e2iGr_old_;
  std::vector<ComplexType> two_body_e2iGr_new_;
  std::vector<ComplexType> two_body_e2iGr_old_;

  /// Proposed log-amplitude change cached by ratio/ratioGrad; applied by acceptMove, discarded by restore
  RealType pending_log_ratio_ = 0;
  /// Proposed one-body value for the active electron cached by ratio/ratioGrad
  RealType pending_j1_new_ = 0;

  /// Build and symmetry-sort a half-space G-vector set in double precision
  static GVecSet buildGvecSet(const ParticleSet& ions, RealType kcut, SymmetryType symm, bool use_struct_fact);

  /// Build the G-vector-to-variable index map from symmetry groups
  static std::vector<int> buildVarMap(const GVecSet& G_set, int stride);

  /// Compute the Cartesian G-vector in full (double) precision from integer Miller indices
  static FullPrecPos computeGvecFullPrec(const ParticleSet& ions, const GIndex& idx);

  /// Compute the per-species ionic structure factor at wavevector @p vec_G in full (double) precision
  static void structureFactor(const ParticleSet& ions,
                              int num_ion_species,
                              const FullPrecPos& vec_G,
                              std::vector<FullPrecComplex>& rho_G);

  /// Resize the 1D separable phase scratch tables to cover both one-body and two-body index bounds
  void resizePhaseTables();

  /// Compute \f$e^{i\mathbf{G}_m \cdot \mathbf{r}}\f$ for all G-vectors using 1D separable phase tables
  void evalPhases(const PosType& r, const GVecSet& G_set, std::vector<ComplexType>& e2iGr);

  /// Private copy constructor used by makeClone
  kSpaceJastrow(const kSpaceJastrow& old);

public:
  kSpaceJastrow(const ParticleSet& ions,
                ParticleSet& elecs,
                SymmetryType one_body_symm,
                RealType one_body_cutoff,
                std::string one_body_id,
                SymmetryType two_body_symm,
                RealType two_body_cutoff,
                std::string two_body_id);

  /// Set symmetry-grouped one-body (real/imag pairs) and two-body (real) coefficients
  void setCoefficients(std::vector<RealType>& one_body_coefs, std::vector<RealType>& two_body_coefs);

  std::string getClassName() const override { return "kSpaceJastrow"; }
  bool isOptimizable() const override { return true; }
  void checkOutVariables(const OptVariables& active) override;
  void extractOptimizableObjectRefs(UniqueOptObjRefs& opt_obj_refs) override;

  LogValue evaluateLog(const ParticleSet& P, LogGL& log_gl) override;

  LogValue evaluateGL(const ParticleSet& P, LogGL& log_gl, bool fromscratch = false) override;

  PsiValue ratio(ParticleSet& P, int iat) override;
  GradType evalGrad(ParticleSet& P, int iat) override;
  PsiValue ratioGrad(ParticleSet& P, int iat, GradType& grad_iat) override;

  void restore(int iat) override;
  void acceptMove(ParticleSet& P, int iat, bool safe_to_delay = false) override;

  /// Register persistent state (@c two_body_rhoG_ and @c one_body_uat_) in the walker buffer
  void registerData(ParticleSet& P, WFBufferType& buf) override;
  /// Evaluate G/L and write persistent state to the walker buffer
  LogValue updateBuffer(ParticleSet& P, LogGL& log_gl, WFBufferType& buf, bool fromscratch = false) override;
  /// Restore persistent state from the walker buffer in \f$O(N_e + N_{G2})\f$
  void copyFromBuffer(ParticleSet& P, WFBufferType& buf) override;

  /// Print unpacked one-body G-vectors and coefficients
  void printOneBody(std::ostream& os);
  /// Print unpacked two-body G-vectors and coefficients
  void printTwoBody(std::ostream& os);

  std::unique_ptr<WaveFunctionComponent> makeClone(ParticleSet& tqp) const override;

  void evaluateDerivatives(ParticleSet& P,
                           const LogGL& log_gl,
                           const OptVariables& active,
                           Vector<ValueType>& dlogpsi,
                           Vector<ValueType>& dhpsioverpsi) override;

  void evaluateDerivativesWF(ParticleSet& P, const OptVariables& active, Vector<ValueType>& dlogpsi) override;

  void evaluateRatios(const VirtualParticleSet& VP, std::vector<ValueType>& ratios) override;
  void evaluateWeightedDerivRatios(const VirtualParticleSet& VP,
                                   const OptVariables& optvars,
                                   const std::vector<ValueType>& weights,
                                   const std::vector<ValueType>& comp_ratios,
                                   Vector<ValueType>& dhpsioverpsi) override;
  void evaluateRatiosAlltoOne(ParticleSet& P, std::vector<ValueType>& ratios) override;
};
} // namespace qmcplusplus
#endif

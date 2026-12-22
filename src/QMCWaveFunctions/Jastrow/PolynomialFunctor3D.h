//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Jeongnim Kim, jeongnim.kim@intel.com, University of Illinois at Urbana-Champaign
//                    Ken Esler, kpesler@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//                    Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@intel.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#ifndef QMCPLUSPLUS_POLYNOMIAL3D_FUNCTOR_H
#define QMCPLUSPLUS_POLYNOMIAL3D_FUNCTOR_H

#include "OptimizableObject.h"
#include "OhmmsData/OhmmsElementBase.h"
#include "OhmmsPETE/OhmmsArray.h"
#include "OhmmsPETE/OhmmsMatrix.h"
#include "OhmmsPETE/Tensor.h"
#include "OhmmsPETE/TinyVector.h"
#include "OhmmsSoA/VectorSoaContainer.h"
#include <complex>
#include <string>
#include <vector>

namespace qmcplusplus
{
/** Three-body electron-electron-ion polynomial Jastrow functor used by JeeIOrbitalSoA.
 *
 * Represents the symmetric three-body correlation function
 * \f[
 *   u(r_{12}, r_{1I}, r_{2I}) =
 *     (r_{1I} - L)^C (r_{2I} - L)^C
 *     \sum_{l=0}^{N_{eI}} \sum_{m=0}^{N_{eI}} \sum_{n=0}^{N_{ee}}
 *       \gamma_{lmn} \, r_{1I}^l \, r_{2I}^m \, r_{12}^n,
 * \f]
 * for \f$ r_{1I} < L \f$ and \f$ r_{2I} < L \f$ (and \f$ 0 \f$ otherwise), where
 * \f$ L = \tfrac{1}{2} r_{\text{cut}} \f$ and \f$ C = 3 \f$ ensures \f$ C^2 \f$
 * continuity at the cutoff sphere \f$ r_{iI} = L \f$.
 *
 * Symmetry and no-cusp constraints:
 * - Electron exchange symmetry requires \f$ \gamma_{lmn} = \gamma_{mln} \f$, yielding
 *   \f$ N_\gamma = \tfrac{1}{2}(N_{eI}+1)(N_{eI}+2)(N_{ee}+1) \f$ unique coefficients
 *   stored in @c GammaVec and unpacked into the symmetric 3D tensor @c gamma(l,m,n).
 * - Zero e-e cusp (\f$ \partial_{r_{12}} u|_{r_{12}=0} = 0 \f$, \f$ 2 N_{eI} + 1 \f$ equations)
 *   and zero e-I cusp (\f$ \partial_{r_{1I}} u|_{r_{1I}=0} = 0 \f$, \f$ N_{eI} + N_{ee} + 1 \f$
 *   equations) impose \f$ N_c \f$ linear constraints assembled in @c ConstraintMatrix and
 *   Gauss-Jordan row-reduced in resize().
 * - The remaining \f$ N_p = N_\gamma - N_c \f$ independent variational parameters are stored in
 *   @c Parameters (flagged by @c IndepVar); dependent entries of @c GammaVec are reconstructed
 *   linearly from @c Parameters in reset_gamma().
 * - Because the mapping from @c Parameters to @c GammaVec is linear and constant, parameter
 *   derivatives can be accumulated in raw basis space via accumulateDerivVal() /
 *   accumulateDerivValV() / accumulateDerivValFixedR1() / accumulateDerivValAndKinetic()
 *   and projected once via projectDerivatives().
 */
class PolynomialFunctor3D : public OptimizableObject
{
public:
  using real_type  = OptVariables::real_type;
  using value_type = real_type;

  /// Order of continuity at the cutoff radius \f$ L = r_{\text{cut}} / 2 \f$
  static constexpr int C = 3;

  /// Channel indices in the 9-component SoA output buffer filled by evaluateVGL().
  enum VGLChannel : int
  {
    VAL    = 0,
    GRAD0  = 1,
    GRAD1  = 2,
    GRAD2  = 3,
    HESS00 = 4,
    HESS11 = 5,
    HESS22 = 6,
    HESS01 = 7,
    HESS02 = 8,
    NUM_VGL_CHANNELS
  };

private:
  /// Polynomial degree in electron-ion distances \f$ r_{1I}, r_{2I} \f$
  int N_eI;
  /// Polynomial degree in electron-electron distance \f$ r_{12} \f$
  int N_ee;
  /// Total cutoff parameter \f$ r_{\text{cut}} = 2 L \f$ parsed from XML
  real_type cutoff_radius;
  /// Electron-ion cutoff radius \f$ L = \tfrac{1}{2} r_{\text{cut}} \f$
  real_type L_;
  /// Symmetric 3D coefficient tensor \f$ \gamma(l, m, n) = \gamma(m, l, n) \f$
  Array<real_type, 3> gamma;
  /// Maps \f$ (l, m, n) \f$ to the packed symmetric index in \f$ [0, \text{NumGamma}) \f$
  Array<int, 3> index;
  /// True for packed \f$ \gamma \f$ indices chosen as independent variational parameters
  std::vector<bool> IndepVar;
  /// Packed symmetric coefficients \f$ \gamma \f$ of length @c NumGamma
  std::vector<real_type> GammaVec;
  /// Number of linear cusp constraints \f$ N_c \f$
  int NumConstraints;
  /// Number of unique symmetric coefficients \f$ N_\gamma \f$
  int NumGamma;
  /// Row-reduced constraint matrix of shape \f$ (N_c \times N_\gamma) \f$
  Matrix<real_type> ConstraintMatrix;
  /// Independent optimizable parameters of length \f$ N_p = N_\gamma - N_c \f$
  std::vector<real_type> Parameters;
  /// Species labels for logging
  std::string iSpecies, eSpecies1, eSpecies2;
  /// Overall scaling factor applied to @c Parameters when forming @c GammaVec
  real_type scale;
  /// If true, parameters are excluded from optimization (@c optimize="no")
  bool notOpt;

  /** Resize coefficient/constraint storage and row-reduce the no-cusp constraint matrix.
   * @param neI polynomial order in \f$ r_{1I}, r_{2I} \f$
   * @param nee polynomial order in \f$ r_{12} \f$
   */
  void resize(int neI, int nee);

  /// Reconstruct dependent entries of @c GammaVec from @c Parameters and unpack into @c gamma(l,m,n).
  void reset_gamma();

public:
  /** Construct an uninitialized three-body polynomial functor.
   * @param my_name functor name
   * @param ee_cusp must be 0 (nonzero e-e cusp is not supported)
   * @param eI_cusp must be 0 (nonzero e-I cusp is not supported)
   * @param i_species ion species label for logging
   * @param e_species1 first electron species label for logging
   * @param e_species2 second electron species label for logging
   */
  PolynomialFunctor3D(const std::string& my_name,
                      real_type ee_cusp      = 0.0,
                      real_type eI_cusp      = 0.0,
                      std::string i_species  = "",
                      std::string e_species1 = "",
                      std::string e_species2 = "");

  /// Total cutoff parameter \f$ r_{\text{cut}} = 2 L \f$ (XML @c rcut attribute).
  real_type getCutoffRadius() const { return cutoff_radius; }

  /// Electron-ion cutoff radius \f$ L = \tfrac{1}{2} r_{\text{cut}} \f$.
  real_type getElectronIonCutoff() const { return L_; }

  /// Update total cutoff parameter \f$ r_{\text{cut}} \f$ and rebuild constraints and @c gamma.
  void setCutoffRadius(real_type rcut)
  {
    cutoff_radius = rcut;
    L_            = real_type(0.5) * rcut;
    reset();
  }

  /// Rebuild constraint matrix and recompute @c gamma.
  void reset()
  {
    resize(N_eI, N_ee);
    reset_gamma();
  }

  /// Read-only access to this functor's optimizable variable set.
  const OptVariables& getOptVariables() const { return myVars; }

  /// True if this functor has at least one active optimizable variable.
  bool hasOptVariables() const { return !myVars.Index.empty(); }

  /** Evaluate scalar value \f$ u(r_{12}, r_{1I}, r_{2I}) \f$ using Horner's scheme.
   * Returns 0 if \f$ r_{1I} \ge L \f$ or \f$ r_{2I} \ge L \f$.
   */
  real_type evaluate(real_type r_12, real_type r_1I, real_type r_2I) const;

  /** SIMD-vectorized sum of \f$ u(r_{12}, r_{1I}, r_{2I}) \f$ over @p Nptcl pre-screened triplets.
   * Caller guarantees \f$ r_{1I} < L \f$ and \f$ r_{2I} < L \f$ for all entries.
   */
  real_type evaluateV(int Nptcl,
                      const real_type* restrict r_12_array,
                      const real_type* restrict r_1I_array,
                      const real_type* restrict r_2I_array) const;

  /** Evaluate value and gradient \f$ (\partial_{r_{12}}, \partial_{r_{1I}}, \partial_{r_{2I}}) u \f$
   * without computing second derivatives. Used by the 3-argument JeeIOrbitalSoA::evalGradSource().
   */
  real_type evaluateGrad(real_type r_12, real_type r_1I, real_type r_2I, TinyVector<real_type, 3>& grad) const;

  /** Evaluate value, gradient \f$ (\partial_{r_{12}}, \partial_{r_{1I}}, \partial_{r_{2I}}) u \f$,
   * and symmetric 3x3 Hessian with respect to \f$ (r_{12}, r_{1I}, r_{2I}) \f$.
   * Used by JeeIOrbitalSoA::evaluateHessian().
   */
  real_type evaluate(real_type r_12,
                     real_type r_1I,
                     real_type r_2I,
                     TinyVector<real_type, 3>& grad,
                     Tensor<real_type, 3>& hess) const;

  /** SIMD-vectorized evaluation of value, scaled gradients, and Hessian entries for @p Nptcl
   * pre-screened triplets (\f$ r_{1I} < L, r_{2I} < L \f$) into the 9-channel SoA buffer @p mVGL.
   *
   * Output channel layout (indexed by @c VGLChannel):
   * - @c VAL: \f$ u \f$
   * - @c GRAD0 = \f$ (\partial_{r_{12}} u) / r_{12} \f$,
   *   @c GRAD1 = \f$ (\partial_{r_{1I}} u) / r_{1I} \f$,
   *   @c GRAD2 = \f$ (\partial_{r_{2I}} u) / r_{2I} \f$
   * - @c HESS00, @c HESS11, @c HESS22: unscaled second derivatives
   * - @c HESS01 = \f$ (\partial_{r_{12}}\partial_{r_{1I}} u) / (r_{12} r_{1I}) \f$,
   *   @c HESS02 = \f$ (\partial_{r_{12}}\partial_{r_{2I}} u) / (r_{12} r_{2I}) \f$
   */
  void evaluateVGL(int Nptcl,
                   const real_type* restrict r_12_array,
                   const real_type* restrict r_1I_array,
                   const real_type* restrict r_2I_array,
                   VectorSoaContainer<real_type, NUM_VGL_CHANNELS>& mVGL) const;

  /** Evaluate value, gradient, Hessian, and third derivatives \f$ d3[a](b, c) = \partial_a \partial_b \partial_c u \f$.
   * Used by the 5-argument JeeIOrbitalSoA::evalGradSource() for ionic force derivatives.
   */
  real_type evaluate(const real_type r_12,
                     const real_type r_1I,
                     const real_type r_2I,
                     TinyVector<real_type, 3>& grad,
                     Tensor<real_type, 3>& hess,
                     TinyVector<Tensor<real_type, 3>, 3>& d3) const;

  /// Size of the raw derivative accumulator buffer (number of packed symmetric monomials \f$ N_\gamma \f$).
  int getDerivBufferSize() const { return NumGamma; }

  /// Required workspace length (in @c real_type elements) for accumulateDerivValFixedR1().
  int getFixedR1WorkspaceSize() const { return N_eI + 1; }

  /// Number of independent optimizable parameters \f$ N_p = N_\gamma - N_c \f$.
  int getNumParameters() const { return static_cast<int>(Parameters.size()); }

  /** Project accumulated raw basis derivatives onto independent parameters via @c ConstraintMatrix.
   * @tparam T scalar type (real or complex)
   * @param deriv_in input array of length getDerivBufferSize()
   * @param params_out output array of length getNumParameters() (overwritten)
   */
  template<typename T>
  void projectDerivatives(const T* deriv_in, T* params_out) const;

  /** Accumulate \f$ \text{weight} \cdot \partial u / \partial \gamma \f$ for a single pre-screened triplet.
   * Caller guarantees \f$ r_{1I} < L \f$ and \f$ r_{2I} < L \f$.
   */
  template<typename T>
  void accumulateDerivVal(const real_type r_12,
                          const real_type r_1I,
                          const real_type r_2I,
                          const T weight,
                          T* restrict deriv_acc) const;

  /** Batched accumulation of \f$ \text{weight} \cdot \partial u / \partial \gamma \f$ over @p Nptcl
   * pre-screened triplets with a common @p weight.
   * Caller guarantees \f$ r_{1I} < L \f$ and \f$ r_{2I} < L \f$ for all entries.
   */
  void accumulateDerivValV(int Nptcl,
                           const real_type* restrict r_12_array,
                           const real_type* restrict r_1I_array,
                           const real_type* restrict r_2I_array,
                           const real_type weight,
                           real_type* restrict deriv_acc) const;

  /** Batched accumulation of \f$ \text{weights}[q] \cdot \partial u(r_{12,q}, r_{1I}, r_{2I,q}) / \partial \gamma \f$
   * over @p Nptcl pre-screened entries sharing a fixed @p r_1I (e.g. non-local PP quadrature knots).
   * Hoists \f$ (r_{1I} - L)^3 \f$ and powers \f$ r_{1I}^l \f$ outside the batch loop using caller-provided
   * @p r1_pow workspace of length at least getFixedR1WorkspaceSize().
   */
  template<typename T>
  void accumulateDerivValFixedR1(int Nptcl,
                                 const real_type* restrict r_12_array,
                                 const real_type r_1I,
                                 const real_type* restrict r_2I_array,
                                 const T* restrict weights,
                                 T* restrict deriv_acc,
                                 real_type* restrict r1_pow) const;

  /** Accumulate \f$ \partial \ln J_3 / \partial \gamma \f$ and contracted kinetic derivative
   * \f$ \partial (T \Psi / \Psi) / \partial \gamma \f$ for a single pre-screened triplet
   * (\f$ r_{1I} < L, r_{2I} < L \f$).
   *
   * Precomputed triplet-level contraction coefficients @p c_g0, @p c_g1, @p c_g2, @p c_h01, @p c_h02
   * fold \f$ -\tfrac{1}{2} \nabla^2 - \mathbf{G} \cdot \nabla \f$ into a single scalar per monomial,
   * avoiding \f$ O(N_V N_e) \f$ intermediate gradient/Laplacian storage.
   */
  void accumulateDerivValAndKinetic(const real_type r_12,
                                    const real_type r_1I,
                                    const real_type r_2I,
                                    const real_type c_g0,
                                    const real_type c_g1,
                                    const real_type c_g2,
                                    const real_type c_h01,
                                    const real_type c_h02,
                                    real_type* restrict dlogpsi_acc,
                                    real_type* restrict dhpsioverpsi_acc) const;

  /// Parse polynomial orders (@c esize, @c isize), @c rcut, and @c <coefficients> from XML.
  bool put(xmlNodePtr cur);

  /// Update @c Parameters from @p active and rebuild @c gamma via reset_gamma().
  void resetParametersExclusive(const OptVariables& active) override;

  /// Register this functor's optimizable variables into @p active.
  void checkInVariablesExclusive(OptVariables& active) override
  {
    if (notOpt)
      return;

    myVars.setIndexDefault();
    active.insertFrom(myVars);
  }

  /// Map this functor's variables to their indices in @p active.
  void checkOutVariables(const OptVariables& active)
  {
    if (notOpt)
      return;
    myVars.getIndex(active);
  }
};

extern template void PolynomialFunctor3D::projectDerivatives<PolynomialFunctor3D::real_type>(const real_type*,
                                                                                             real_type*) const;
extern template void PolynomialFunctor3D::projectDerivatives<std::complex<PolynomialFunctor3D::real_type>>(
    const std::complex<real_type>*,
    std::complex<real_type>*) const;

extern template void PolynomialFunctor3D::accumulateDerivVal<PolynomialFunctor3D::real_type>(
    real_type,
    real_type,
    real_type,
    real_type,
    real_type* restrict) const;
extern template void PolynomialFunctor3D::accumulateDerivVal<std::complex<PolynomialFunctor3D::real_type>>(
    real_type,
    real_type,
    real_type,
    std::complex<real_type>,
    std::complex<real_type>* restrict) const;

extern template void PolynomialFunctor3D::accumulateDerivValFixedR1<PolynomialFunctor3D::real_type>(
    int,
    const real_type* restrict,
    real_type,
    const real_type* restrict,
    const real_type* restrict,
    real_type* restrict,
    real_type* restrict) const;
extern template void PolynomialFunctor3D::accumulateDerivValFixedR1<std::complex<PolynomialFunctor3D::real_type>>(
    int,
    const real_type* restrict,
    real_type,
    const real_type* restrict,
    const std::complex<real_type>* restrict,
    std::complex<real_type>* restrict,
    real_type* restrict) const;

} // namespace qmcplusplus
#endif

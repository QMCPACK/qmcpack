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

#include <catch2/catch_test_macros.hpp>
#include "Utilities/for_testing/Catch2Approx.h"

#include "OhmmsData/Libxml2Doc.h"
#include "Particle/ParticleSet.h"
#include "Particle/ParticleSetPool.h"
#include "QMCWaveFunctions/Fermion/BackflowBuilder.h"
#include "QMCWaveFunctions/Fermion/BackflowTransformation.h"
#include "QMCWaveFunctions/Jastrow/BsplineFunctor.h"

#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

namespace qmcplusplus
{
namespace
{
using Real     = BackflowTransformation::RealType;
using Pos      = BackflowTransformation::PosType;
using Grad     = BackflowTransformation::GradType;
using Hess     = BackflowTransformation::HessType;

struct BackflowBsplineFixture
{
  ParticleSetPool ptcl;
  ParticleSet* ions = nullptr;
  ParticleSet* elec = nullptr;

  explicit BackflowBsplineFixture(Communicate& comm) : ptcl(comm)
  {
    // Large periodic box (L = 10.0) so we can have pairs both inside and outside rcut = 2.5
    const Real L = 10.0;
    Lattice lattice;
    lattice.R         = {L, 0.0, 0.0, 0.0, L, 0.0, 0.0, 0.0, L};
    lattice.BoxBConds = {1, 1, 1};
    lattice.reset();
    ptcl.createSimulationCellByLattice(lattice);

    auto ions_uptr = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
    ions           = ions_uptr.get();
    ions->setName("ion0");
    ions->create({2});
    ions->R[0] = {0.2, 0.3, 0.4};
    ions->R[1] = {2.1, 2.8, 2.4};
    SpeciesSet& ispecies = ions->getSpeciesSet();
    ispecies.addSpecies("H");
    ions->update();
    ptcl.addParticleSet(std::move(ions_uptr));

    auto elec_uptr = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
    elec           = elec_uptr.get();
    elec->setName("e");
    elec->create({2, 2});
    // Electrons 0, 1 (up) and 2 (down) are clustered near ions (within rcut = 2.5);
    // electron 3 (down) is outside rcut = 2.5 of all ions and all other electrons.
    elec->R[0] = {0.6, 0.8, 1.0};
    elec->R[1] = {1.3, 1.1, 0.7};
    elec->R[2] = {1.1, 1.5, 1.3};
    elec->R[3] = {5.5, 5.4, 5.6};
    SpeciesSet& tspecies     = elec->getSpeciesSet();
    int upIdx                = tspecies.addSpecies("u");
    int dnIdx                = tspecies.addSpecies("d");
    int massIdx              = tspecies.addAttribute("mass");
    tspecies(massIdx, upIdx) = 1.0;
    tspecies(massIdx, dnIdx) = 1.0;
    elec->update();
    ptcl.addParticleSet(std::move(elec_uptr));
  }

  std::unique_ptr<BackflowTransformation> buildBackflow(const std::string& xml) const
  {
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(xml));
    BackflowBuilder bf_builder(*elec, ptcl.getPool());
    auto bf = bf_builder.buildBackflowTransformation(doc.getRoot());
    REQUIRE(bf != nullptr);
    return bf;
  }

  static constexpr Real L = 10.0;

  static Pos minImage(Pos dr)
  {
    for (int d = 0; d < OHMMS_DIM; ++d)
      dr[d] -= L * std::round(dr[d] / L);
    return dr;
  }

  static BsplineFunctor<Real> makeBsplineFunctor(const std::vector<Real>& coeffs, Real rcut, Real cusp = 0.0)
  {
    BsplineFunctor<Real> fn("ref_bspline", cusp);
    fn.cutoff_radius = rcut;
    fn.Parameters    = coeffs;
    fn.resize(coeffs.size());
    fn.reset();
    return fn;
  }

  static void checkPos(const Pos& a, const Pos& b, double eps = 1e-5)
  {
    for (int d = 0; d < OHMMS_DIM; ++d)
      CHECK(a[d] == Approx(b[d]).epsilon(eps).margin(1e-6));
  }

  static void checkHess(const Hess& a, const Hess& b, double eps = 1e-5)
  {
    for (int d1 = 0; d1 < OHMMS_DIM; ++d1)
      for (int d2 = 0; d2 < OHMMS_DIM; ++d2)
        CHECK(a(d1, d2) == Approx(b(d1, d2)).epsilon(eps).margin(1e-6));
  }
};

} // namespace

TEST_CASE("BackflowTransformation cubic Bspline e-I", "[wavefunction]")
{
  Communicate& comm(*OHMMS::Controller);
  BackflowBsplineFixture fx(comm);
  auto& elec = *fx.elec;
  auto& ions = *fx.ions;

  const std::vector<Real> coeffs = {Real(-0.08), Real(-0.05), Real(-0.02), Real(-0.005)};
  const Real rcut                = 2.5;
  const std::string xml          = R"(
    <backflow optimize="yes">
      <transformation name="eHB" type="e-I" function="Bspline" source="ion0">
        <correlation elementType="H" cusp="0.0" size="4" rcut="2.5">
          <coefficients id="eHB" type="Array" optimize="yes"> -0.08 -0.05 -0.02 -0.005 </coefficients>
        </correlation>
      </transformation>
    </backflow>
  )";

  auto bf = fx.buildBackflow(xml);
  CHECK(bf->isOptimizable());

  auto ref_fn = BackflowBsplineFixture::makeBsplineFunctor(coeffs, rcut);

  elec.update();
  bf->evaluate(elec);

  const int nat  = elec.getTotalNum();
  const int nion = ions.getTotalNum();

  // Verify QP.R, Amat, and Bmat_full against independent BsplineFunctor evaluation
  for (int i = 0; i < nat; ++i)
  {
    Pos expected_qp = elec.R[i];
    Hess expected_A = 0.0;
    for (int d = 0; d < OHMMS_DIM; ++d)
      expected_A(d, d) = Real(1.0);
    Grad expected_B(0.0);

    for (int I = 0; I < nion; ++I)
    {
      // Minimum-image displacement r_i - R_I
      const Pos dr = BackflowBsplineFixture::minImage(elec.R[i] - ions.R[I]);
      const Real r = std::sqrt(dot(dr, dr));
      Real du = 0.0, d2u = 0.0;
      const Real u = ref_fn.evaluate(r, du, d2u);
      expected_qp += u * dr;
      const Real du_r = du / r;
      Hess h          = du_r * outerProduct(dr, dr);
      for (int d = 0; d < OHMMS_DIM; ++d)
        h(d, d) += u;
      expected_A += h;
      expected_B += (d2u + Real(OHMMS_DIM + 1) * du_r) * dr;
    }

    BackflowBsplineFixture::checkPos(bf->QP.R[i], expected_qp);
    BackflowBsplineFixture::checkHess(bf->Amat(i, i), expected_A);
    BackflowBsplineFixture::checkPos(bf->Bmat_full(i, i), expected_B);

    // e-I transformation has no off-diagonal coupling between distinct electrons
    const Hess zero_H(0.0);
    const Grad zero_G(0.0);
    for (int j = 0; j < nat; ++j)
      if (j != i)
      {
        BackflowBsplineFixture::checkHess(bf->Amat(i, j), zero_H);
        BackflowBsplineFixture::checkPos(bf->Bmat_full(i, j), zero_G);
      }
  }

  // Verify evaluateDerivatives (Cmat, Xmat, Ymat) against BsplineFunctor::evaluateDerivatives
  OptVariables active;
  bf->checkInVariables(active);
  active.resetIndex();
  bf->checkOutVariables(active);
  REQUIRE(active.size() == coeffs.size());

  bf->evaluateDerivatives(elec);
  for (int i = 0; i < nat; ++i)
  {
    std::vector<Pos> exp_C(coeffs.size(), Pos(0.0));
    std::vector<Hess> exp_X(coeffs.size(), Hess(0.0));
    std::vector<Grad> exp_Y(coeffs.size(), Grad(0.0));

    for (int I = 0; I < nion; ++I)
    {
      const Pos dr = BackflowBsplineFixture::minImage(elec.R[i] - ions.R[I]);
      const Real r = std::sqrt(dot(dr, dr));
      std::vector<TinyVector<Real, 3>> derivs(coeffs.size());
      ref_fn.evaluateDerivatives(r, derivs);
      const Hess op = outerProduct(dr, dr);
      for (size_t p = 0; p < coeffs.size(); ++p)
      {
        exp_C[p] += derivs[p][0] * dr;
        exp_X[p] += (derivs[p][1] / r) * op;
        for (int d = 0; d < OHMMS_DIM; ++d)
          exp_X[p](d, d) += derivs[p][0];
        exp_Y[p] += (derivs[p][2] + Real(OHMMS_DIM + 1) * derivs[p][1] / r) * dr;
      }
    }

    for (size_t p = 0; p < coeffs.size(); ++p)
    {
      BackflowBsplineFixture::checkPos(bf->Cmat(p, i), exp_C[p]);
      BackflowBsplineFixture::checkHess(bf->Xmat(p, i, i), exp_X[p]);
      BackflowBsplineFixture::checkPos(bf->Ymat(p, i), exp_Y[p]);
    }
  }
  // Electron 3 is outside rcut of all ions, so its e-I parameter derivatives must be zero
  for (size_t p = 0; p < coeffs.size(); ++p)
  {
    BackflowBsplineFixture::checkPos(bf->Cmat(p, 3), Pos(0.0));
    BackflowBsplineFixture::checkHess(bf->Xmat(p, 3, 3), Hess(0.0));
    BackflowBsplineFixture::checkPos(bf->Ymat(p, 3), Grad(0.0));
  }

  // Moving electron 0 in e-I only changes quasiparticle 0
  const Pos disp(0.12, -0.08, 0.05);
  elec.makeMove(0, disp);
  bf->evaluatePbyPWithGrad(elec, 0);
  REQUIRE(bf->indexQP.size() == 1);
  CHECK(bf->indexQP[0] == 0);
  bf->restore(0);
  elec.rejectMove(0);
}

TEST_CASE("BackflowTransformation cubic Bspline e-e", "[wavefunction]")
{
  Communicate& comm(*OHMMS::Controller);
  BackflowBsplineFixture fx(comm);
  auto& elec = *fx.elec;

  const std::vector<Real> uu_coeffs = {Real(0.06), Real(0.04), Real(0.02), Real(0.005)};
  const std::vector<Real> ud_coeffs = {Real(0.12), Real(0.07), Real(0.03), Real(0.01)};
  const Real rcut                   = 2.5;
  const std::string xml             = R"(
    <backflow optimize="yes">
      <transformation name="eeB" type="e-e" function="Bspline">
        <correlation speciesA="u" speciesB="u" cusp="0.0" size="4" rcut="2.5">
          <coefficients id="uuB" type="Array" optimize="yes"> 0.06 0.04 0.02 0.005 </coefficients>
        </correlation>
        <correlation speciesA="u" speciesB="d" cusp="0.0" size="4" rcut="2.5">
          <coefficients id="udB" type="Array" optimize="yes"> 0.12 0.07 0.03 0.01 </coefficients>
        </correlation>
      </transformation>
    </backflow>
  )";

  auto bf    = fx.buildBackflow(xml);
  auto fn_uu = BackflowBsplineFixture::makeBsplineFunctor(uu_coeffs, rcut);
  auto fn_ud = BackflowBsplineFixture::makeBsplineFunctor(ud_coeffs, rcut);

  elec.update();
  bf->evaluate(elec);

  const int nat = elec.getTotalNum();
  auto same_spin = [&](int i, int j) { return elec.GroupID[i] == elec.GroupID[j]; };

  // Verify QP.R, Amat, Bmat_full against independent BsplineFunctor evaluation
  std::vector<Pos> exp_qp(nat);
  Matrix<Hess> exp_A(nat, nat);
  Matrix<Grad> exp_B(nat, nat);
  exp_A = 0.0;
  exp_B = 0.0;
  for (int i = 0; i < nat; ++i)
  {
    exp_qp[i] = elec.R[i];
    for (int d = 0; d < OHMMS_DIM; ++d)
      exp_A(i, i)(d, d) = Real(1.0);
  }

  for (int i = 0; i < nat; ++i)
  {
    for (int j = 0; j < i; ++j)
    {
      const Pos dr = BackflowBsplineFixture::minImage(elec.R[i] - elec.R[j]);
      const Real r = std::sqrt(dot(dr, dr));
      Real du = 0.0, d2u = 0.0;
      const Real u = (same_spin(i, j) ? fn_uu : fn_ud).evaluate(r, du, d2u);
      const Pos shift = u * dr;
      exp_qp[i] += shift;
      exp_qp[j] -= shift;

      const Real du_r = du / r;
      Hess h          = du_r * outerProduct(dr, dr);
      for (int d = 0; d < OHMMS_DIM; ++d)
        h(d, d) += u;
      exp_A(i, i) += h;
      exp_A(j, j) += h;
      exp_A(i, j) -= h;
      exp_A(j, i) -= h;

      const Grad b = (d2u + Real(OHMMS_DIM + 1) * du_r) * dr;
      exp_B(i, i) += b;
      exp_B(j, j) -= b;
      exp_B(i, j) -= b;
      exp_B(j, i) += b;
    }
  }

  for (int i = 0; i < nat; ++i)
  {
    BackflowBsplineFixture::checkPos(bf->QP.R[i], exp_qp[i]);
    // Translational invariance of e-e backflow: sum_k A(k, i) == I and sum_k B(i, k) == 0
    Hess sum_A(0.0);
    Grad sum_B(0.0);
    for (int j = 0; j < nat; ++j)
    {
      BackflowBsplineFixture::checkHess(bf->Amat(i, j), exp_A(i, j));
      BackflowBsplineFixture::checkPos(bf->Bmat_full(i, j), exp_B(i, j));
      sum_A += bf->Amat(j, i);
      sum_B += bf->Bmat_full(i, j);
    }
    Hess id_H(0.0);
    for (int d = 0; d < OHMMS_DIM; ++d)
      id_H(d, d) = Real(1.0);
    BackflowBsplineFixture::checkHess(sum_A, id_H);
    BackflowBsplineFixture::checkPos(sum_B, Grad(0.0));
  }

  // Verify evaluateDerivatives (Cmat, Xmat, Ymat) against BsplineFunctor::evaluateDerivatives
  OptVariables active;
  bf->checkInVariables(active);
  active.resetIndex();
  bf->checkOutVariables(active);
  const size_t n_uu = uu_coeffs.size();
  const size_t n_ud = ud_coeffs.size();
  const size_t npar = n_uu + n_ud;
  REQUIRE(active.size() == npar);

  bf->evaluateDerivatives(elec);

  std::vector<std::vector<Pos>> exp_C(npar, std::vector<Pos>(nat, Pos(0.0)));
  std::vector<Matrix<Hess>> exp_X(npar, Matrix<Hess>(nat, nat));
  std::vector<std::vector<Grad>> exp_Y(npar, std::vector<Grad>(nat, Grad(0.0)));
  for (size_t p = 0; p < npar; ++p)
    exp_X[p] = Hess(0.0);

  for (int i = 0; i < nat; ++i)
  {
    for (int j = 0; j < i; ++j)
    {
      const Pos dr     = BackflowBsplineFixture::minImage(elec.R[i] - elec.R[j]);
      const Real r     = std::sqrt(dot(dr, dr));
      const bool ss    = same_spin(i, j);
      auto& fn         = ss ? fn_uu : fn_ud;
      const size_t off = ss ? 0 : n_uu;
      const size_t np  = ss ? n_uu : n_ud;

      std::vector<TinyVector<Real, 3>> derivs(np, TinyVector<Real, 3>(0.0));
      fn.evaluateDerivatives(r, derivs);
      const Hess op = outerProduct(dr, dr);

      for (size_t q = 0; q < np; ++q)
      {
        const size_t p  = off + q;
        const Pos c_val = derivs[q][0] * dr;
        exp_C[p][i] += c_val;
        exp_C[p][j] -= c_val;

        Hess x_val = (derivs[q][1] / r) * op;
        for (int d = 0; d < OHMMS_DIM; ++d)
          x_val(d, d) += derivs[q][0];
        exp_X[p](i, i) += x_val;
        exp_X[p](j, j) += x_val;
        exp_X[p](i, j) -= x_val;
        exp_X[p](j, i) -= x_val;

        const Grad y_val = Real(2.0) * (derivs[q][2] + Real(OHMMS_DIM + 1) * derivs[q][1] / r) * dr;
        exp_Y[p][i] += y_val;
        exp_Y[p][j] -= y_val;
      }
    }
  }

  for (size_t p = 0; p < npar; ++p)
  {
    for (int i = 0; i < nat; ++i)
    {
      BackflowBsplineFixture::checkPos(bf->Cmat(p, i), exp_C[p][i]);
      BackflowBsplineFixture::checkPos(bf->Ymat(p, i), exp_Y[p][i]);
      for (int j = 0; j < nat; ++j)
        BackflowBsplineFixture::checkHess(bf->Xmat(p, i, j), exp_X[p](i, j));
    }
    // Electron 3 is outside rcut of all other electrons, so its e-e parameter derivatives must be zero
    BackflowBsplineFixture::checkPos(bf->Cmat(p, 3), Pos(0.0));
    BackflowBsplineFixture::checkPos(bf->Ymat(p, 3), Grad(0.0));
    for (int j = 0; j < nat; ++j)
    {
      BackflowBsplineFixture::checkHess(bf->Xmat(p, 3, j), Hess(0.0));
      BackflowBsplineFixture::checkHess(bf->Xmat(p, j, 3), Hess(0.0));
    }
  }

  // Test pbyp move of electron 0: electrons 0, 1, 2 are within rcut, electron 3 is far (> rcut)
  const Pos disp(0.1, -0.07, 0.08);
  ParticleSet elec_ref(elec);
  auto bf_ref = bf->makeClone(elec_ref);
  elec_ref.R[0] += disp;
  elec_ref.update();
  bf_ref->evaluate(elec_ref);

  // evaluatePbyP + restore
  elec.makeMove(0, disp);
  bf->evaluatePbyP(elec, 0);
  CHECK(std::find(bf->indexQP.begin(), bf->indexQP.end(), 0) != bf->indexQP.end());
  CHECK(std::find(bf->indexQP.begin(), bf->indexQP.end(), 1) != bf->indexQP.end());
  CHECK(std::find(bf->indexQP.begin(), bf->indexQP.end(), 2) != bf->indexQP.end());
  CHECK(std::find(bf->indexQP.begin(), bf->indexQP.end(), 3) == bf->indexQP.end());
  for (int i = 0; i < nat; ++i)
    BackflowBsplineFixture::checkPos(bf->newQP[i], bf_ref->QP.R[i]);
  bf->restore(0);
  elec.rejectMove(0);
  for (int i = 0; i < nat; ++i)
    BackflowBsplineFixture::checkPos(bf->QP.R[i], exp_qp[i]);

  // evaluatePbyPWithGrad + acceptMove
  elec.makeMove(0, disp);
  bf->evaluatePbyPWithGrad(elec, 0);
  for (int i = 0; i < nat; ++i)
  {
    BackflowBsplineFixture::checkPos(bf->newQP[i], bf_ref->QP.R[i]);
    for (int j = 0; j < nat; ++j)
      BackflowBsplineFixture::checkHess(bf->Amat_temp(i, j), bf_ref->Amat(i, j));
  }
  bf->acceptMove(elec, 0);
  elec.acceptMove(0);
  for (int i = 0; i < nat; ++i)
  {
    BackflowBsplineFixture::checkPos(bf->QP.R[i], bf_ref->QP.R[i]);
    for (int j = 0; j < nat; ++j)
      BackflowBsplineFixture::checkHess(bf->Amat(i, j), bf_ref->Amat(i, j));
  }
}

TEST_CASE("BackflowTransformation combined e-I and e-e buffer, clone, and resetParameters", "[wavefunction]")
{
  Communicate& comm(*OHMMS::Controller);
  BackflowBsplineFixture fx(comm);
  auto& elec = *fx.elec;

  const std::string xml = R"(
    <backflow optimize="yes">
      <transformation name="eHB" type="e-I" function="Bspline" source="ion0">
        <correlation elementType="H" cusp="0.0" size="4" rcut="2.5">
          <coefficients id="eHB" type="Array" optimize="yes"> -0.08 -0.05 -0.02 -0.005 </coefficients>
        </correlation>
      </transformation>
      <transformation name="eeB" type="e-e" function="Bspline">
        <correlation speciesA="u" speciesB="u" cusp="0.0" size="4" rcut="2.5">
          <coefficients id="uuB" type="Array" optimize="yes"> 0.06 0.04 0.02 0.005 </coefficients>
        </correlation>
        <correlation speciesA="u" speciesB="d" cusp="0.0" size="4" rcut="2.5">
          <coefficients id="udB" type="Array" optimize="yes"> 0.12 0.07 0.03 0.01 </coefficients>
        </correlation>
      </transformation>
    </backflow>
  )";

  auto bf       = fx.buildBackflow(xml);
  const int nat = elec.getTotalNum();

  elec.update();
  BackflowTransformation::WFBufferType buf;
  bf->registerData(elec, buf);
  buf.allocate();
  buf.rewind();
  bf->updateBuffer(elec, buf, true);

  std::vector<Pos> saved_qp(nat);
  Matrix<Hess> saved_A = bf->Amat;
  Matrix<Grad> saved_B = bf->Bmat_full;
  for (int i = 0; i < nat; ++i)
    saved_qp[i] = bf->QP.R[i];

  // Clone matches original
  ParticleSet elec_clone(elec);
  auto bf_clone = bf->makeClone(elec_clone);
  elec_clone.update();
  bf_clone->evaluate(elec_clone);
  for (int i = 0; i < nat; ++i)
  {
    BackflowBsplineFixture::checkPos(bf_clone->QP.R[i], saved_qp[i]);
    for (int j = 0; j < nat; ++j)
    {
      BackflowBsplineFixture::checkHess(bf_clone->Amat(i, j), saved_A(i, j));
      BackflowBsplineFixture::checkPos(bf_clone->Bmat_full(i, j), saved_B(i, j));
    }
  }

  // Perturb positions, evaluate, then restore via copyFromBuffer
  const Pos saved_r0 = elec.R[0];
  elec.R[0] += Pos(0.2, -0.15, 0.1);
  elec.update();
  bf->evaluate(elec);
  REQUIRE(std::sqrt(dot(bf->QP.R[0] - saved_qp[0], bf->QP.R[0] - saved_qp[0])) > Real(1e-2));

  elec.R[0] = saved_r0;
  elec.update();
  buf.rewind();
  bf->copyFromBuffer(elec, buf);
  for (int i = 0; i < nat; ++i)
  {
    BackflowBsplineFixture::checkPos(bf->QP.R[i], saved_qp[i]);
    for (int j = 0; j < nat; ++j)
    {
      BackflowBsplineFixture::checkHess(bf->Amat(i, j), saved_A(i, j));
      BackflowBsplineFixture::checkPos(bf->Bmat_full(i, j), saved_B(i, j));
    }
  }

  // Changing variational parameters changes QP.R; restoring them recovers saved_qp
  OptVariables active;
  bf->checkInVariables(active);
  active.resetIndex();
  bf->checkOutVariables(active);
  REQUIRE(active.size() == 12);

  OptVariables modified(active);
  modified[1] = active[1] + 0.05;
  bf->resetParameters(modified);
  bf->evaluate(elec);
  CHECK(std::sqrt(dot(bf->QP.R[0] - saved_qp[0], bf->QP.R[0] - saved_qp[0])) > Real(1e-3));

  bf->resetParameters(active);
  bf->evaluate(elec);
  for (int i = 0; i < nat; ++i)
    BackflowBsplineFixture::checkPos(bf->QP.R[i], saved_qp[i]);
}

} // namespace qmcplusplus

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
#include <catch2/matchers/catch_matchers_exception.hpp>
#include "Utilities/for_testing/Catch2Approx.h"

#include "OhmmsData/Libxml2Doc.h"
#include "Particle/ParticleSet.h"
#include "Particle/ParticleSetPool.h"
#include "QMCWaveFunctions/ElectronGas/FreeOrbital.h"
#include "QMCWaveFunctions/Fermion/BackflowBuilder.h"
#include "QMCWaveFunctions/Fermion/BackflowTransformation.h"
#include "QMCWaveFunctions/Fermion/DiracDeterminant.h"
#include "QMCWaveFunctions/Fermion/DiracDeterminantWithBackflow.h"

#include <cmath>
#include <memory>
#include <string>
#include <vector>

namespace qmcplusplus
{
namespace
{
using Real          = QMCTraits::RealType;
using Value         = QMCTraits::ValueType;
using FullPrecReal  = QMCTraits::QTFull::RealType;
using FullPrecValue = QMCTraits::QTFull::ValueType;
using Pos           = QMCTraits::PosType;
using Grad          = QMCTraits::GradType;
using LogValue      = WaveFunctionComponent::LogValue;
using PsiValue      = WaveFunctionComponent::PsiValue;

struct BackflowDetFixture
{
  ParticleSetPool ptcl;
  ParticleSet* ions = nullptr;
  ParticleSet* elec = nullptr;
  std::vector<Pos> kpts;

  explicit BackflowDetFixture(Communicate& comm) : ptcl(comm)
  {
    const Real L = 6.0;
    Lattice lattice;
    lattice.R = {L, 0.0, 0.0, 0.0, L, 0.0, 0.0, 0.0, L};
    lattice.BoxBConds = {1, 1, 1};
    lattice.reset();
    ptcl.createSimulationCellByLattice(lattice);

    auto ions_uptr = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
    ions           = ions_uptr.get();
    ions->setName("ion0");
    ions->create({2});
    ions->R[0] = {0.2, 0.3, 0.4};
    ions->R[1] = {1.6, 1.8, 1.5};
    SpeciesSet& ispecies = ions->getSpeciesSet();
    ispecies.addSpecies("H");
    ions->update();
    ptcl.addParticleSet(std::move(ions_uptr));

    auto elec_uptr = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
    elec           = elec_uptr.get();
    elec->setName("e");
    elec->create({3, 3});
    // Electrons 0, 1 (u) and 3, 4 (d) are within rcut = 2.5 of ions;
    // electrons 2 (u) and 5 (d) are outside rcut = 2.5 of all ions.
    // e-e pairs span both inside (touching all spline knots) and outside rcut = 2.5.
    elec->R[0] = {0.5, 0.8, 1.1};
    elec->R[1] = {1.1, 1.2, 0.9};
    elec->R[2] = {4.2, 4.6, 4.1};
    elec->R[3] = {0.9, 1.4, 1.5};
    elec->R[4] = {4.5, 0.9, 1.9};
    elec->R[5] = {2.9, 3.7, 4.9};
    SpeciesSet& tspecies = elec->getSpeciesSet();
    int upIdx            = tspecies.addSpecies("u");
    int dnIdx            = tspecies.addSpecies("d");
    int massIdx          = tspecies.addAttribute("mass");
    tspecies(massIdx, upIdx) = 1.0;
    tspecies(massIdx, dnIdx) = 1.0;
    elec->update();
    ptcl.addParticleSet(std::move(elec_uptr));

    const Real b = Real(2.0 * M_PI) / L;
#ifdef QMC_COMPLEX
    kpts = {Pos(0.0, 0.0, 0.0), Pos(b, b, 0.0), Pos(0.0, b, b)};
#else
    kpts = {Pos(0.0, 0.0, 0.0), Pos(b, Real(2.0) * b, Real(3.0) * b)};
#endif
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

  static std::string defaultBackflowXML()
  {
    return R"(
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
  }

  static std::string zeroBackflowXML()
  {
    return R"(
      <backflow optimize="no">
        <transformation name="eeB" type="e-e" function="Bspline">
          <correlation speciesA="u" speciesB="u" cusp="0.0" size="4" rcut="2.5">
            <coefficients id="uuB" type="Array" optimize="no"> 0.0 0.0 0.0 0.0 </coefficients>
          </correlation>
          <correlation speciesA="u" speciesB="d" cusp="0.0" size="4" rcut="2.5">
            <coefficients id="udB" type="Array" optimize="no"> 0.0 0.0 0.0 0.0 </coefficients>
          </correlation>
        </transformation>
      </backflow>
    )";
  }
};

} // namespace

TEST_CASE("DiracDeterminantWithBackflow zero backflow matches DiracDeterminant", "[wavefunction]")
{
  Communicate& comm(*OHMMS::Controller);
  BackflowDetFixture fx(comm);
  auto& elec = *fx.elec;

  auto bf = fx.buildBackflow(BackflowDetFixture::zeroBackflowXML());
  FreeOrbital spo_bf("free_bf", fx.kpts);
  FreeOrbital spo_ref("free_ref", fx.kpts);

  DiracDeterminantWithBackflow det_bf(spo_bf, *bf, 0, 3);
  DiracDeterminant<> det_ref(spo_ref, 0, 3);

  CHECK(det_bf.getClassName() == "DiracDeterminantWithBackflow");
  CHECK(det_bf.isFermionic());
  CHECK_THROWS_AS(det_bf.makeCopy(spo_bf), std::runtime_error);

  ParticleSet::ParticleGradient G_bf(elec.getTotalNum()), G_ref(elec.getTotalNum());
  ParticleSet::ParticleLaplacian L_bf(elec.getTotalNum()), L_ref(elec.getTotalNum());
  G_bf = 0.0;
  L_bf = 0.0;
  G_ref = 0.0;
  L_ref = 0.0;

  elec.update();
  bf->evaluate(elec);
  WaveFunctionComponent::LogGL _log_gl_0;
  _log_gl_0.G = G_bf;
  _log_gl_0.L = L_bf;
  const LogValue log_bf = det_bf.evaluateLog(elec, _log_gl_0);
  G_bf = _log_gl_0.G;
  L_bf = _log_gl_0.L;
  WaveFunctionComponent::LogGL _log_gl_1;
  _log_gl_1.G = G_ref;
  _log_gl_1.L = L_ref;
  const LogValue log_ref = det_ref.evaluateLog(elec, _log_gl_1);
  G_ref = _log_gl_1.G;
  L_ref = _log_gl_1.L;

  CHECK(log_bf == LogComplexApprox(log_ref));
  for (int i = 0; i < elec.getTotalNum(); ++i)
  {
    for (int d = 0; d < OHMMS_DIM; ++d)
      CHECK(G_bf[i][d] == ValueApprox(G_ref[i][d]));
    CHECK(L_bf[i] == ValueApprox(L_ref[i]));
  }

  for (int iat = 0; iat < 3; ++iat)
  {
    const Grad g_bf  = det_bf.evalGrad(elec, iat);
    const Grad g_ref = det_ref.evalGrad(elec, iat);
    for (int d = 0; d < OHMMS_DIM; ++d)
      CHECK(g_bf[d] == ValueApprox(g_ref[d]));
  }

  // Ratio and ratioGrad for an up-spin electron move
  const int iat = 1;
  const Pos disp(0.15, -0.1, 0.08);
  elec.makeMove(iat, disp);
  bf->evaluatePbyP(elec, iat);
  const PsiValue r_bf  = det_bf.ratio(elec, iat);
  const PsiValue r_ref = det_ref.ratio(elec, iat);
  CHECK(r_bf == ValueApprox(r_ref));
  det_bf.restore(iat);
  bf->restore(iat);
  det_ref.restore(iat);

  Grad grad_bf(0.0), grad_ref(0.0);
  bf->evaluatePbyPWithGrad(elec, iat);
  const PsiValue rg_bf  = det_bf.ratioGrad(elec, iat, grad_bf);
  const PsiValue rg_ref = det_ref.ratioGrad(elec, iat, grad_ref);
  CHECK(rg_bf == ValueApprox(rg_ref));
  for (int d = 0; d < OHMMS_DIM; ++d)
    CHECK(grad_bf[d] == ValueApprox(grad_ref[d]));
  det_bf.restore(iat);
  bf->restore(iat);
  det_ref.restore(iat);
  elec.rejectMove(iat);
}

TEST_CASE("DiracDeterminantWithBackflow evaluateLog", "[wavefunction]")
{
  Communicate& comm(*OHMMS::Controller);
  BackflowDetFixture fx(comm);
  auto& elec = *fx.elec;

  auto bf = fx.buildBackflow(BackflowDetFixture::defaultBackflowXML());
  FreeOrbital spo("free", fx.kpts);
  DiracDeterminantWithBackflow det(spo, *bf, 0, 3);

  const int nat = elec.getTotalNum();
  ParticleSet::ParticleGradient G(nat);
  ParticleSet::ParticleLaplacian L(nat);
  G = 0.0;
  L = 0.0;

  elec.update();
  bf->evaluate(elec);
  WaveFunctionComponent::LogGL _log_gl_2;
  _log_gl_2.G = G;
  _log_gl_2.L = L;
  const LogValue log_val = det.evaluateLog(elec, _log_gl_2);
  G = _log_gl_2.G;
  L = _log_gl_2.L;

  // Also check evalGrad matches G for all particles (including opposite-spin particles)
  for (int i = 0; i < nat; ++i)
  {
    const Grad g_eval = det.evalGrad(elec, i);
    for (int d = 0; d < OHMMS_DIM; ++d)
      CHECK(g_eval[d] == ValueApprox(G[i][d]));
  }

  // Precomputed double-precision reference values (verified against central finite differences)
#ifdef QMC_COMPLEX
  const LogValue ref_log(-0.516289226062808, 1.14123201906461);
  const std::vector<std::array<FullPrecValue, OHMMS_DIM>> ref_G = {
      {FullPrecValue(-1.01090900282252, 0.556266241873872), FullPrecValue(-0.104966028654989, 0.835500521501048),
       FullPrecValue(0.915979211714002, 0.292670222975005)},
      {FullPrecValue(1.27757477917211, 0.858060324948843), FullPrecValue(-1.37800774716948, 0.860322437515589),
       FullPrecValue(-2.65394381716454, 0.0360395157530995)},
      {FullPrecValue(-0.342613639309738, -0.28887893126413), FullPrecValue(1.44962101710219, 0.48143606287213),
       FullPrecValue(1.78969028166837, 0.767841585752038)},
      {FullPrecValue(0.0131328472323949, -0.0413634328729824), FullPrecValue(0.019717423863552, -0.0392169712285257),
       FullPrecValue(-0.0481528456826408, 0.0167854874436179)},
      {FullPrecValue(-0.0108967046279458, 0.00320274346232126),
       FullPrecValue(0.000664701307811838, -0.000620823750500371),
       FullPrecValue(0.00413138244537717, -0.00154829196192536)},
      {FullPrecValue(-0.00652830528288489, -0.00656541482119634),
       FullPrecValue(-0.0128887642342187, -0.00792621225636936),
       FullPrecValue(-0.00381608420777793, 0.00111261094904892)},
  };
  const std::vector<FullPrecValue> ref_L = {
      FullPrecValue(-2.94849109585313, 0.90561096062982),
      FullPrecValue(-12.110927366855, -2.55926558277259),
      FullPrecValue(-5.5484892212605, -1.26383329441429),
      FullPrecValue(-0.969991679369588, 0.247332982029194),
      FullPrecValue(-0.0490434010295093, 0.014989105388874),
      FullPrecValue(0.0021061716407935, 0.00115239307672471),
  };
#else
  const LogValue ref_log(0.310077287066612, 0.0);
  const std::vector<std::array<FullPrecValue, OHMMS_DIM>> ref_G = {
      {-1.12026324699434, -2.25197359657193, -3.49006455120267},
      {0.561667395404296, 1.04543387387397, 1.53301542991524},
      {0.626355765471285, 1.26079301005445, 1.90141020925259},
      {-0.106593789940276, -0.0925056160799553, 0.0284285863420693},
      {0.00342455377414502, 0.00102708207377485, 0.000617619072019631},
      {0.0030416154123869, -0.00199824828710718, -0.0132180666015691},
  };
  const std::vector<FullPrecValue> ref_L = {
      -25.3145347424114, -28.6674925668467, -11.4640427073798,
      -0.527477783184682, 0.012126290967827, -0.0017770443459807,
  };
#endif

#if defined(MIXED_PRECISION)
  const double ref_eps = 1e-4;
#else
  const double ref_eps = 1e-5;
#endif
  CHECK(log_val == LogComplexApprox(ref_log));
  for (int i = 0; i < nat; ++i)
  {
    for (int d = 0; d < OHMMS_DIM; ++d)
      CHECK(G[i][d] == ValueApprox(ref_G[i][d]).epsilon(ref_eps));
    CHECK(L[i] == ValueApprox(ref_L[i]).epsilon(ref_eps));
  }
}

TEST_CASE("DiracDeterminantWithBackflow pbyp ratio, ratioGrad, acceptMove, restore", "[wavefunction]")
{
  Communicate& comm(*OHMMS::Controller);
  BackflowDetFixture fx(comm);
  auto& elec = *fx.elec;

  auto bf = fx.buildBackflow(BackflowDetFixture::defaultBackflowXML());
  FreeOrbital spo("free", fx.kpts);
  DiracDeterminantWithBackflow det(spo, *bf, 0, 3);

  const int nat = elec.getTotalNum();
  ParticleSet::ParticleGradient G_init(nat), G_ref(nat);
  ParticleSet::ParticleLaplacian L_init(nat), L_ref(nat);
  G_init = 0.0;
  L_init = 0.0;

  elec.update();
  bf->evaluate(elec);
  WaveFunctionComponent::LogGL _log_gl_3;
  _log_gl_3.G = G_init;
  _log_gl_3.L = L_init;
  const LogValue log_init = det.evaluateLog(elec, _log_gl_3);
  G_init = _log_gl_3.G;
  L_init = _log_gl_3.L;

  // Reference ParticleSet for full recomputation at proposed positions
  ParticleSet elec_ref(elec);
  auto bf_ref = bf->makeClone(elec_ref);
  auto spo_ref = spo.makeClone();
  auto det_ref = det.makeCopyWithBF(*spo_ref, *bf_ref);

  SECTION("ratio + restore and ratio + acceptMove (same-spin and opposite-spin moves)")
  {
    // Test moving an up-spin particle (iat=1) and a down-spin particle (iat=4)
    for (int iat : {1, 4})
    {
      const Pos disp(0.12, -0.09, 0.07);
      const Pos orig_r = elec.R[iat];

      elec_ref.R[iat] = orig_r + disp;
      elec_ref.update();
      bf_ref->evaluate(elec_ref);
      G_ref = 0.0;
      L_ref = 0.0;
      WaveFunctionComponent::LogGL _log_gl_p0;
      _log_gl_p0.G = G_ref;
      _log_gl_p0.L = L_ref;
      const LogValue log_moved = det_ref->evaluateLog(elec_ref, _log_gl_p0);
      G_ref = _log_gl_p0.G;
      L_ref = _log_gl_p0.L;
      const PsiValue expected_ratio = LogToValue<PsiValue>::convert(log_moved - det.get_log_value());

      // Propose and reject
      elec.makeMove(iat, disp);
      bf->evaluatePbyP(elec, iat);
      const PsiValue r_rej = det.ratio(elec, iat);
      CHECK(r_rej == ValueApprox(expected_ratio));
      det.restore(iat);
      bf->restore(iat);
      elec.rejectMove(iat);
      CHECK(det.get_log_value() == LogComplexApprox(log_init));

      // Propose again and accept
      elec.makeMove(iat, disp);
      bf->evaluatePbyP(elec, iat);
      const PsiValue r_acc = det.ratio(elec, iat);
      CHECK(r_acc == ValueApprox(expected_ratio));
      det.acceptMove(elec, iat);
      bf->acceptMove(elec, iat);
      elec.acceptMove(iat);
      CHECK(det.get_log_value() == LogComplexApprox(log_moved));

      // Reset to initial state for next iteration
      elec.R[iat] = orig_r;
      elec.update();
      bf->evaluate(elec);
      G_init = 0.0;
      L_init = 0.0;
      WaveFunctionComponent::LogGL _log_gl_4;
      _log_gl_4.G = G_init;
      _log_gl_4.L = L_init;
      det.evaluateLog(elec, _log_gl_4);
      G_init = _log_gl_4.G;
      L_init = _log_gl_4.L;
      elec_ref.R[iat] = orig_r;
    }
  }

  SECTION("ratioGrad + restore and ratioGrad + acceptMove")
  {
    const int iat = 2;
    const Pos disp(-0.08, 0.11, -0.06);

    elec_ref.R[iat] = elec.R[iat] + disp;
    elec_ref.update();
    bf_ref->evaluate(elec_ref);
    G_ref = 0.0;
    L_ref = 0.0;
    WaveFunctionComponent::LogGL _log_gl_p1;
    _log_gl_p1.G = G_ref;
    _log_gl_p1.L = L_ref;
    const LogValue log_moved = det_ref->evaluateLog(elec_ref, _log_gl_p1);
    G_ref = _log_gl_p1.G;
    L_ref = _log_gl_p1.L;
    const PsiValue expected_ratio = LogToValue<PsiValue>::convert(log_moved - log_init);

    // Propose and reject
    elec.makeMove(iat, disp);
    bf->evaluatePbyPWithGrad(elec, iat);
    Grad grad_rej(0.0);
    const PsiValue r_rej = det.ratioGrad(elec, iat, grad_rej);
    CHECK(r_rej == ValueApprox(expected_ratio));
    for (int d = 0; d < OHMMS_DIM; ++d)
      CHECK(grad_rej[d] == ValueApprox(G_ref[iat][d]));
    det.restore(iat);
    bf->restore(iat);
    elec.rejectMove(iat);

    // Propose and accept
    elec.makeMove(iat, disp);
    bf->evaluatePbyPWithGrad(elec, iat);
    Grad grad_acc(0.0);
    const PsiValue r_acc = det.ratioGrad(elec, iat, grad_acc);
    CHECK(r_acc == ValueApprox(expected_ratio));
    for (int d = 0; d < OHMMS_DIM; ++d)
      CHECK(grad_acc[d] == ValueApprox(G_ref[iat][d]));
    det.acceptMove(elec, iat);
    bf->acceptMove(elec, iat);
    elec.acceptMove(iat);

    CHECK(det.get_log_value() == LogComplexApprox(log_moved));
    const Grad g_after = det.evalGrad(elec, iat);
    for (int d = 0; d < OHMMS_DIM; ++d)
      CHECK(g_after[d] == ValueApprox(G_ref[iat][d]));
  }
}

TEST_CASE("DiracDeterminantWithBackflow buffer operations and makeCopyWithBF", "[wavefunction]")
{
  Communicate& comm(*OHMMS::Controller);
  BackflowDetFixture fx(comm);
  auto& elec = *fx.elec;

  auto bf = fx.buildBackflow(BackflowDetFixture::defaultBackflowXML());
  FreeOrbital spo("free", fx.kpts);
  DiracDeterminantWithBackflow det(spo, *bf, 0, 3);

  const int nat = elec.getTotalNum();
  elec.G.resize(nat);
  elec.L.resize(nat);
  elec.G = 0.0;
  elec.L = 0.0;

  elec.update();
  WaveFunctionComponent::WFBufferType buf;
  bf->registerData(elec, buf);
  det.registerData(elec, buf);
  buf.allocate();
  buf.rewind();

  elec.G = 0.0;
  elec.L = 0.0;
  bf->updateBuffer(elec, buf, true);
  const LogValue log_buf = det.updateBuffer(elec, buf, true);

  ParticleSet::ParticleGradient G_saved = elec.G;
  ParticleSet::ParticleLaplacian L_saved = elec.L;
  const Grad grad0_saved = det.evalGrad(elec, 0);

  // Clone and verify identical evaluation
  ParticleSet elec_clone(elec);
  auto bf_clone  = bf->makeClone(elec_clone);
  auto spo_clone = spo.makeClone();
  auto det_clone = det.makeCopyWithBF(*spo_clone, *bf_clone);

  ParticleSet::ParticleGradient G_clone(nat);
  ParticleSet::ParticleLaplacian L_clone(nat);
  G_clone = 0.0;
  L_clone = 0.0;
  elec_clone.update();
  bf_clone->evaluate(elec_clone);
  WaveFunctionComponent::LogGL _log_gl_p2;
  _log_gl_p2.G = G_clone;
  _log_gl_p2.L = L_clone;
  const LogValue log_clone = det_clone->evaluateLog(elec_clone, _log_gl_p2);
  G_clone = _log_gl_p2.G;
  L_clone = _log_gl_p2.L;
  CHECK(log_clone == LogComplexApprox(log_buf));
  for (int i = 0; i < nat; ++i)
  {
    for (int d = 0; d < OHMMS_DIM; ++d)
      CHECK(G_clone[i][d] == ValueApprox(G_saved[i][d]));
    CHECK(L_clone[i] == ValueApprox(L_saved[i]));
  }

  // Perturb determinant state, then restore via copyFromBuffer
  const Pos saved_r0 = elec.R[0];
  elec.R[0] += Pos(0.25, -0.15, 0.1);
  elec.update();
  bf->evaluate(elec);
  ParticleSet::ParticleGradient G_pert(nat);
  ParticleSet::ParticleLaplacian L_pert(nat);
  G_pert = 0.0;
  L_pert = 0.0;
  WaveFunctionComponent::LogGL _log_gl_5;
  _log_gl_5.G = G_pert;
  _log_gl_5.L = L_pert;
  det.evaluateLog(elec, _log_gl_5);
  G_pert = _log_gl_5.G;
  L_pert = _log_gl_5.L;
  REQUIRE(std::abs(det.get_log_value() - log_buf) > 1e-3);

  elec.R[0] = saved_r0;
  elec.update();
  buf.rewind();
  bf->copyFromBuffer(elec, buf);
  det.copyFromBuffer(elec, buf);

  CHECK(det.get_log_value() == LogComplexApprox(log_buf));
  const Grad grad0_restored = det.evalGrad(elec, 0);
  for (int d = 0; d < OHMMS_DIM; ++d)
    CHECK(grad0_restored[d] == ValueApprox(grad0_saved[d]));
}

TEST_CASE("DiracDeterminantWithBackflow evaluateDerivatives", "[wavefunction]")
{
  Communicate& comm(*OHMMS::Controller);
  BackflowDetFixture fx(comm);
  auto& elec = *fx.elec;

  auto bf = fx.buildBackflow(BackflowDetFixture::defaultBackflowXML());
  FreeOrbital spo("free", fx.kpts);
  DiracDeterminantWithBackflow det(spo, *bf, 0, 3);

  OptVariables active;
  bf->checkInVariables(active);
  active.resetIndex();
  bf->checkOutVariables(active);
  const int nvars = active.size();
  REQUIRE(nvars == 12);

  const int nat = elec.getTotalNum();
  elec.G.resize(nat);
  elec.L.resize(nat);
  elec.G = 0.0;
  elec.L = 0.0;

  elec.update();
  bf->evaluate(elec);
  WaveFunctionComponent::LogGL _log_gl_6;
  _log_gl_6.G = elec.G;
  _log_gl_6.L = elec.L;
  det.evaluateLog(elec, _log_gl_6);
  elec.G = _log_gl_6.G;
  elec.L = _log_gl_6.L;

  Vector<Value> dlogpsi(nvars), dhpsioverpsi(nvars);
  dlogpsi      = 0.0;
  dhpsioverpsi = 0.0;
  bf->evaluateDerivatives(elec);
  WaveFunctionComponent::LogGL _d_log_gl_0;
  _d_log_gl_0.G = elec.G;
  _d_log_gl_0.L = elec.L;
  det.evaluateDerivatives(elec, _d_log_gl_0, active, dlogpsi, dhpsioverpsi);

  // Precomputed double-precision reference values (verified against central finite differences)
#ifdef QMC_COMPLEX
  const std::vector<FullPrecValue> ref_dlogpsi = {
      FullPrecValue(0.000184314639213609, 0.000717571795814642),
      FullPrecValue(0.347606548681845, 0.0511884950145104),
      FullPrecValue(0.93910055016959, 0.171706513106133),
      FullPrecValue(0.135810675759168, -0.211216040589669),
      FullPrecValue(0.0348684257818935, 0.00399913288529266),
      FullPrecValue(0.789545589479247, 0.090554639635147),
      FullPrecValue(0.782702138672116, 0.0897697499087548),
      FullPrecValue(0.0334997031048552, 0.00384215121073045),
      FullPrecValue(0.107115927125771, -0.00610730876645739),
      FullPrecValue(1.26722750022037, -0.316842852239294),
      FullPrecValue(0.849422167738542, -0.476153463348763),
      FullPrecValue(-0.387226441591983, -0.252967100073448),
  };
  const std::vector<FullPrecValue> ref_dhpsioverpsi = {
      FullPrecValue(-0.179450986110678, -0.167196830233498),
      FullPrecValue(-0.798898321750085, -2.16635942458401),
      FullPrecValue(1.54726623790402, -3.81179784048254),
      FullPrecValue(1.13767180632696, 2.32690030429512),
      FullPrecValue(-1.50522682397558, -0.130781764286312),
      FullPrecValue(12.4635367657761, -0.635626794731457),
      FullPrecValue(-5.26158668100893, -4.32087493051466),
      FullPrecValue(-4.98042471058446, -0.859846600588845),
      FullPrecValue(-0.218597658247122, -1.23993361522716),
      FullPrecValue(21.1147733515945, -14.250083846838),
      FullPrecValue(-13.6874559004736, 3.56867584076923),
      FullPrecValue(-0.524807646320612, 11.8128592724546),
  };
#else
  const std::vector<FullPrecValue> ref_dlogpsi = {
      -0.00345565883044072, -1.26885597324722, -2.17380600934035,  3.63750730725137,
      0.0260445033035409,   0.589740495946522, 0.584628872087481,  0.0250221542446319,
      -0.0241549111937002,  0.634718943255702, 1.38690812556598,   0.366631588125818,
  };
  const std::vector<FullPrecValue> ref_dhpsioverpsi = {
      1.00545383725683,  -28.9166202876372, -8.97153772291341, 91.9263248893624,
      -0.617033852073588, 29.0993852054139, 20.2913964997007,  -2.32641041015001,
      -5.91949751841758, 11.2522983106042,  26.5537731185491,  -7.19476762958962,
  };
#endif

#if defined(MIXED_PRECISION)
  const double ref_eps = 1e-4;
#else
  const double ref_eps = 1e-5;
#endif
  for (int k = 0; k < nvars; ++k)
  {
    CHECK(dlogpsi[k] == ValueApprox(ref_dlogpsi[k]).epsilon(ref_eps));
    CHECK(dhpsioverpsi[k] == ValueApprox(ref_dhpsioverpsi[k]).epsilon(ref_eps));
  }
}

} // namespace qmcplusplus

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
    ions->R[1] = {3.1, 2.9, 3.2};
    SpeciesSet& ispecies = ions->getSpeciesSet();
    ispecies.addSpecies("H");
    ions->update();
    ptcl.addParticleSet(std::move(ions_uptr));

    auto elec_uptr = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
    elec           = elec_uptr.get();
    elec->setName("e");
    elec->create({3, 3});
    elec->R[0] = {0.5, 0.8, 1.1};
    elec->R[1] = {2.1, 1.4, 0.7};
    elec->R[2] = {3.8, 4.2, 2.3};
    elec->R[3] = {1.2, 2.6, 3.5};
    elec->R[4] = {4.5, 0.9, 1.9};
    elec->R[5] = {2.9, 3.7, 4.8};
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
  const LogValue log_bf  = det_bf.evaluateLog(elec, G_bf, L_bf);
  const LogValue log_ref = det_ref.evaluateLog(elec, G_ref, L_ref);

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
  const LogValue log_val = det.evaluateLog(elec, G, L);

  // Also check evalGrad matches G for all particles (including opposite-spin particles)
  for (int i = 0; i < nat; ++i)
  {
    const Grad g_eval = det.evalGrad(elec, i);
    for (int d = 0; d < OHMMS_DIM; ++d)
      CHECK(g_eval[d] == ValueApprox(G[i][d]));
  }

  // Precomputed double-precision reference values (verified against central finite differences)
#ifdef QMC_COMPLEX
  const LogValue ref_log(0.954144301082886, -2.53889404485189);
  const std::vector<std::array<FullPrecValue, OHMMS_DIM>> ref_G = {
      {FullPrecValue(-0.276028774054304, 0.519598519293638), FullPrecValue(-0.0277057427085333, 1.03113983565413),
       FullPrecValue(0.257050309827519, 0.537502549431287)},
      {FullPrecValue(0.20032144632524, 0.490365752307803), FullPrecValue(0.499826832817122, 0.536244499801534),
       FullPrecValue(0.296078091824321, 0.047733338125966)},
      {FullPrecValue(0.0892817139175554, 0.04139430184235), FullPrecValue(-0.467456760888061, 0.530272810348645),
       FullPrecValue(-0.556287230981726, 0.486032516549449)},
      {FullPrecValue(0.0, 0.0), FullPrecValue(0.0, 0.0), FullPrecValue(0.0, 0.0)},
      {FullPrecValue(-0.0033697380643682, 0.00204245407691179),
       FullPrecValue(0.000194609742341168, -0.000672901240214942),
       FullPrecValue(0.00126901197789422, -0.00120482628927523)},
      {FullPrecValue(0.0, 0.0), FullPrecValue(0.0, 0.0), FullPrecValue(0.0, 0.0)},
  };
  const std::vector<FullPrecValue> ref_L = {
      FullPrecValue(-0.652463254192576, 0.228867962782565),
      FullPrecValue(-0.955135543542641, 0.272227865344761),
      FullPrecValue(-1.12219076162996, 0.0568697641923934),
      FullPrecValue(0.0, 0.0),
      FullPrecValue(-0.0151537490578045, 0.00993507781812836),
      FullPrecValue(0.0, 0.0),
  };
#else
  const LogValue ref_log(-2.08682434817055, 0.0);
  const std::vector<std::array<FullPrecValue, OHMMS_DIM>> ref_G = {
      {-0.958906498189594, -1.65269733979504, -2.34797353309201},
      {-10.0897903023252, -20.3254989006681, -30.561207499011},
      {10.9521203317607, 21.899723736978, 32.7208531989808},
      {0.0, 0.0, 0.0},
      {0.00255867428782068, 0.0007673900504907, 0.000461457504675579},
      {0.0, 0.0, 0.0},
  };
  const std::vector<FullPrecValue> ref_L = {
      -13.3419287077018, -1582.95767348275, -1565.13446164102, 0.0, 0.00906266899237375, 0.0,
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
  const LogValue log_init = det.evaluateLog(elec, G_init, L_init);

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
      const LogValue log_moved = det_ref->evaluateLog(elec_ref, G_ref, L_ref);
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
      det.evaluateLog(elec, G_init, L_init);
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
    const LogValue log_moved = det_ref->evaluateLog(elec_ref, G_ref, L_ref);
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
  const LogValue log_clone = det_clone->evaluateLog(elec_clone, G_clone, L_clone);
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
  det.evaluateLog(elec, G_pert, L_pert);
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
  det.evaluateLog(elec, elec.G, elec.L);

  Vector<Value> dlogpsi(nvars), dhpsioverpsi(nvars);
  dlogpsi      = 0.0;
  dhpsioverpsi = 0.0;
  bf->evaluateDerivatives(elec);
  det.evaluateDerivatives(elec, active, dlogpsi, dhpsioverpsi);

  // Precomputed double-precision reference values (verified against central finite differences)
#ifdef QMC_COMPLEX
  const std::vector<FullPrecValue> ref_dlogpsi = {
      FullPrecValue(7.4547448600111e-05, 0.000963796412686329),
      FullPrecValue(0.0213363476144446, 0.275849753100734),
      FullPrecValue(0.0495002940200989, 0.662274583373457),
      FullPrecValue(0.0169759484830976, 0.281200369744094),
      FullPrecValue(0.0, 0.0),
      FullPrecValue(0.0, 0.0),
      FullPrecValue(0.0220037297494538, -0.0032498543140633),
      FullPrecValue(0.530629995581057, -0.0783717215193159),
      FullPrecValue(0.0, 0.0),
      FullPrecValue(0.0, 0.0),
      FullPrecValue(0.0, 0.0),
      FullPrecValue(-0.0436093010091373, 0.028698682881894),
  };
  const std::vector<FullPrecValue> ref_dhpsioverpsi = {
      FullPrecValue(-0.0602481669427283, -0.292527541311577),
      FullPrecValue(-0.855754706450357, 1.97946306277712),
      FullPrecValue(2.27343637030698, 1.52550422359605),
      FullPrecValue(-0.438566257111685, -3.90378786426808),
      FullPrecValue(0.0, 0.0),
      FullPrecValue(0.0, 0.0),
      FullPrecValue(-2.15200990808252, 0.159374958251224),
      FullPrecValue(3.11977704712358, -1.34313094229557),
      FullPrecValue(0.0, 0.0),
      FullPrecValue(0.0, 0.0),
      FullPrecValue(0.0, 0.0),
      FullPrecValue(1.13440943474499, -1.00606496907013),
  };
#else
  const std::vector<FullPrecValue> ref_dlogpsi = {
      -0.00257648281277309, -0.737419374482614, -1.57678884997088, 1.51128302841915,
      0.0,                  0.0,                -0.293024990665209, -7.06643152194135,
      0.0,                  0.0,                0.0,               0.0262045979965385,
  };
  const std::vector<FullPrecValue> ref_dhpsioverpsi = {
      0.697034073988605, -6.87850420003899, -5.14052952323198, -11.8681411327243,
      0.0,               0.0,               19.5489084274363,  67.0377996347452,
      0.0,               0.0,               0.0,               -0.82181306180799,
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

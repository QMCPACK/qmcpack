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

#include "CPU/math.hpp"
#include "OhmmsData/Libxml2Doc.h"
#include "Particle/ParticleSet.h"
#include "Particle/ParticleSetPool.h"
#include "QMCWaveFunctions/ElectronGas/FreeOrbital.h"
#include "QMCWaveFunctions/Fermion/BackflowBuilder.h"
#include "QMCWaveFunctions/Fermion/BackflowTransformation.h"
#include "QMCWaveFunctions/Fermion/DiracDeterminant.h"
#include "QMCWaveFunctions/Fermion/DiracDeterminantWithBackflow.h"
#include "QMCWaveFunctions/Fermion/SlaterDet.h"
#include "QMCWaveFunctions/Fermion/SlaterDetWithBackflow.h"
#include "QMCWaveFunctions/TrialWaveFunction.h"
#include "QMCWaveFunctions/WaveFunctionFactory.h"
#include "Utilities/RuntimeOptions.h"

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

struct SlaterDetBackflowFixture
{
  ParticleSetPool ptcl;
  ParticleSet* ions = nullptr;
  ParticleSet* elec = nullptr;
  std::vector<Pos> kpts;

  explicit SlaterDetBackflowFixture(Communicate& comm) : ptcl(comm)
  {
    const Real L = 6.0;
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

  std::unique_ptr<SlaterDetWithBackflow> makeSlaterDetWithBackflow(const std::string& bf_xml) const
  {
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(bf_xml));
    BackflowBuilder bf_builder(*elec, ptcl.getPool());
    auto bf = bf_builder.buildBackflowTransformation(doc.getRoot());
    REQUIRE(bf != nullptr);

    std::vector<std::unique_ptr<SPOSet>> sposets;
    sposets.emplace_back(std::make_unique<FreeOrbital>("free_ud", kpts));

    std::vector<std::unique_ptr<DiracDeterminantWithBackflow>> dets;
    dets.emplace_back(std::make_unique<DiracDeterminantWithBackflow>(*sposets[0], *bf, 0, 3));
    dets.emplace_back(std::make_unique<DiracDeterminantWithBackflow>(*sposets[0], *bf, 3, 6));

    return std::make_unique<SlaterDetWithBackflow>(*elec, std::move(sposets), std::move(bf), std::move(dets));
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

TEST_CASE("SlaterDetWithBackflow zero backflow matches SlaterDet", "[wavefunction]")
{
  Communicate& comm(*OHMMS::Controller);
  SlaterDetBackflowFixture fx(comm);
  auto& elec = *fx.elec;

  auto sd_bf = fx.makeSlaterDetWithBackflow(SlaterDetBackflowFixture::zeroBackflowXML());

  std::vector<std::unique_ptr<SPOSet>> sposets_ref;
  sposets_ref.emplace_back(std::make_unique<FreeOrbital>("free_ref", fx.kpts));
  std::vector<std::unique_ptr<DiracDeterminantBase>> dets_ref;
  dets_ref.emplace_back(std::make_unique<DiracDeterminant<>>(*sposets_ref[0], 0, 3));
  dets_ref.emplace_back(std::make_unique<DiracDeterminant<>>(*sposets_ref[0], 3, 6));
  SlaterDet sd_ref(elec, std::move(sposets_ref), std::move(dets_ref));

  CHECK(sd_bf->getClassName() == "SlaterDetWithBackflow");
  CHECK(sd_bf->isFermionic());
  CHECK_FALSE(sd_bf->isOptimizable());
  CHECK(sd_bf->getPhi(0).getName() == "free_ud");

  const int nat = elec.getTotalNum();
  ParticleSet::ParticleGradient G_bf(nat), G_ref(nat);
  ParticleSet::ParticleLaplacian L_bf(nat), L_ref(nat);
  G_bf  = 0.0;
  L_bf  = 0.0;
  G_ref = 0.0;
  L_ref = 0.0;

  elec.update();
  WaveFunctionComponent::LogGL _log_gl_p0;
  _log_gl_p0.G = G_bf;
  _log_gl_p0.L = L_bf;
  const LogValue log_bf = sd_bf->evaluateLog(elec, _log_gl_p0);
  G_bf = _log_gl_p0.G;
  L_bf = _log_gl_p0.L;
  WaveFunctionComponent::LogGL _log_gl_0;
  _log_gl_0.G = G_ref;
  _log_gl_0.L = L_ref;
  const LogValue log_ref = sd_ref.evaluateLog(elec, _log_gl_0);
  G_ref = _log_gl_0.G;
  L_ref = _log_gl_0.L;

  CHECK(log_bf == LogComplexApprox(log_ref));
  for (int i = 0; i < nat; ++i)
  {
    for (int d = 0; d < OHMMS_DIM; ++d)
      CHECK(G_bf[i][d] == ValueApprox(G_ref[i][d]));
    CHECK(L_bf[i] == ValueApprox(L_ref[i]));
  }
}

TEST_CASE("SlaterDetWithBackflow evaluateLog", "[wavefunction]")
{
  Communicate& comm(*OHMMS::Controller);
  SlaterDetBackflowFixture fx(comm);
  auto& elec = *fx.elec;

  auto sd = fx.makeSlaterDetWithBackflow(SlaterDetBackflowFixture::defaultBackflowXML());
  CHECK(sd->isOptimizable());

  const int nat = elec.getTotalNum();
  ParticleSet::ParticleGradient G(nat);
  ParticleSet::ParticleLaplacian L(nat);
  G = 0.0;
  L = 0.0;

  elec.update();
  WaveFunctionComponent::LogGL _log_gl_p1;
  _log_gl_p1.G = G;
  _log_gl_p1.L = L;
  const LogValue log_val = sd->evaluateLog(elec, _log_gl_p1);
  G = _log_gl_p1.G;
  L = _log_gl_p1.L;

  for (int i = 0; i < nat; ++i)
  {
    const Grad g_eval = sd->evalGrad(elec, i);
    for (int d = 0; d < OHMMS_DIM; ++d)
      CHECK(g_eval[d] == ValueApprox(G[i][d]));
  }

  // Precomputed double-precision reference values (verified against central finite differences)
#ifdef QMC_COMPLEX
  const LogValue ref_log(-0.994944404274212, 1.49600862793931);
  const std::vector<std::array<FullPrecValue, OHMMS_DIM>> ref_G = {
      {FullPrecValue(-0.952882085825886, 0.524190818419384), FullPrecValue(-0.0912652971620282, 0.831241467898505),
       FullPrecValue(0.897441773199155, 0.311839761825048)},
      {FullPrecValue(1.24593726237517, 0.852227355539953), FullPrecValue(-1.4424620320345, 0.867014744434772),
       FullPrecValue(-2.6501330670031, 0.0345850550734167)},
      {FullPrecValue(-0.33844007260901, -0.288216765301121), FullPrecValue(1.46863760151697, 0.484403509182122),
       FullPrecValue(1.80272385116559, 0.769860626920575)},
      {FullPrecValue(-0.0542890763983388, 0.324426122283329), FullPrecValue(1.81294760157541, -0.394353711714556),
       FullPrecValue(1.77802288345906, -0.686649592830166)},
      {FullPrecValue(-0.259862003300926, 0.654882908639343), FullPrecValue(1.2424837992626, 2.92070714520091),
       FullPrecValue(1.49957633591255, 2.26973876463796)},
      {FullPrecValue(0.331666934557194, 0.0465424489177728), FullPrecValue(-3.02920691092506, -0.476855721709058),
       FullPrecValue(-3.35652002252186, -0.520638523064163)},
  };
  const std::vector<FullPrecValue> ref_L = {
      FullPrecValue(-3.42117717482357, 1.03217335703404),
      FullPrecValue(-12.7713814690605, -2.30611631346361),
      FullPrecValue(-5.54774475020714, -1.26351221547713),
      FullPrecValue(-7.42858997865411, 8.17172225305562),
      FullPrecValue(4.13795945532225, -11.1130391901439),
      FullPrecValue(-18.9634444152405, -12.7385413472749),
  };
#else
  const LogValue ref_log(0.599301484591014, 0.0);
  const std::vector<std::array<FullPrecValue, OHMMS_DIM>> ref_G = {
      {-1.07981107568026, -2.21082798923405, -3.51436350343529},
      {0.487813634649086, 1.00037783061494, 1.51675710415238},
      {0.62815323842671, 1.25961212530496, 1.8935988609991},
      {0.665163515172602, 1.30330269675209, 2.09677577463747},
      {-1.05899169356862, -2.12159301731311, -3.18293592294325},
      {0.373192800313587, 0.743079952175631, 1.11043925522179},
  };
  const std::vector<FullPrecValue> ref_L = {
      -25.8868333807607, -29.2928238541336, -11.4640118246369,
      -14.3300844941877, -19.6099468386017, -23.579941743204,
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

TEST_CASE("SlaterDetWithBackflow pbyp moves, buffer, and makeClone", "[wavefunction]")
{
  Communicate& comm(*OHMMS::Controller);
  SlaterDetBackflowFixture fx(comm);
  auto& elec = *fx.elec;

  auto sd = fx.makeSlaterDetWithBackflow(SlaterDetBackflowFixture::defaultBackflowXML());

  const int nat = elec.getTotalNum();
  elec.G.resize(nat);
  elec.L.resize(nat);
  elec.G = 0.0;
  elec.L = 0.0;

  elec.update();
  WaveFunctionComponent::WFBufferType buf;
  sd->registerData(elec, buf);
  buf.allocate();
  buf.rewind();

  elec.G = 0.0;
  elec.L = 0.0;
  const LogValue log_init = sd->updateBuffer(elec, buf, true);

  // Clone via makeClone and verify identical values
  ParticleSet elec_clone(elec);
  auto sd_clone = sd->makeClone(elec_clone);
  REQUIRE(sd_clone != nullptr);
  CHECK(sd_clone->getClassName() == "SlaterDetWithBackflow");
  CHECK(sd_clone->isOptimizable() == sd->isOptimizable());

  ParticleSet::ParticleGradient G_clone(nat);
  ParticleSet::ParticleLaplacian L_clone(nat);
  G_clone = 0.0;
  L_clone = 0.0;
  elec_clone.update();
  WaveFunctionComponent::LogGL _log_gl_p2;
  _log_gl_p2.G = G_clone;
  _log_gl_p2.L = L_clone;
  const LogValue log_clone = sd_clone->evaluateLog(elec_clone, _log_gl_p2);
  G_clone = _log_gl_p2.G;
  L_clone = _log_gl_p2.L;
  CHECK(log_clone == LogComplexApprox(log_init));
  for (int i = 0; i < nat; ++i)
  {
    for (int d = 0; d < OHMMS_DIM; ++d)
      CHECK(G_clone[i][d] == ValueApprox(elec.G[i][d]));
    CHECK(L_clone[i] == ValueApprox(elec.L[i]));
  }

  // Test sequential pbyp moves across both up-spin (0) and down-spin (4) particles
  const std::vector<std::pair<int, Pos>> moves = {
      {0, Pos(0.11, -0.07, 0.09)},
      {4, Pos(-0.08, 0.13, -0.05)},
  };

  LogValue current_log = log_init;
  for (const auto& [iat, disp] : moves)
  {
    elec_clone.R[iat] = elec.R[iat] + disp;
    elec_clone.update();
    G_clone = 0.0;
    L_clone = 0.0;
    WaveFunctionComponent::LogGL _log_gl_p3;
    _log_gl_p3.G = G_clone;
    _log_gl_p3.L = L_clone;
    const LogValue log_moved = sd_clone->evaluateLog(elec_clone, _log_gl_p3);
    G_clone = _log_gl_p3.G;
    L_clone = _log_gl_p3.L;
    const PsiValue expected_ratio = LogToValue<PsiValue>::convert(log_moved - current_log);

    // ratio + restore
    elec.makeMove(iat, disp);
    const PsiValue r_only = sd->ratio(elec, iat);
    CHECK(r_only == ValueApprox(expected_ratio));
    sd->restore(iat);
    elec.rejectMove(iat);

    // ratioGrad + acceptMove
    elec.makeMove(iat, disp);
    Grad grad_new(0.0);
    const PsiValue r_grad = sd->ratioGrad(elec, iat, grad_new);
    CHECK(r_grad == ValueApprox(expected_ratio));
    for (int d = 0; d < OHMMS_DIM; ++d)
      CHECK(grad_new[d] == ValueApprox(G_clone[iat][d]));

    sd->acceptMove(elec, iat);
    elec.acceptMove(iat);
    current_log = log_moved;

    const Grad g_after = sd->evalGrad(elec, iat);
    for (int d = 0; d < OHMMS_DIM; ++d)
      CHECK(g_after[d] == ValueApprox(G_clone[iat][d]));
  }

  // Verify copyFromBuffer restores initial state
  const Grad grad0_after_moves = sd->evalGrad(elec, 0);
  buf.rewind();
  sd->copyFromBuffer(elec, buf);
  const Grad grad0_restored = sd->evalGrad(elec, 0);
  CHECK(grad0_restored[0] == ValueApprox(elec.G[0][0]));
  CHECK(grad0_restored[1] == ValueApprox(elec.G[0][1]));
  CHECK(grad0_restored[2] == ValueApprox(elec.G[0][2]));
  CHECK(std::abs(grad0_restored[0] - grad0_after_moves[0]) > 1e-4);
}

TEST_CASE("SlaterDetWithBackflow evaluateDerivatives", "[wavefunction]")
{
  Communicate& comm(*OHMMS::Controller);
  SlaterDetBackflowFixture fx(comm);
  auto& elec = *fx.elec;

  auto sd = fx.makeSlaterDetWithBackflow(SlaterDetBackflowFixture::defaultBackflowXML());

  OptVariables active;
  UniqueOptObjRefs opt_objs;
  sd->extractOptimizableObjectRefs(opt_objs);
  for (OptimizableObject& obj : opt_objs)
    obj.checkInVariablesExclusive(active);
  active.resetIndex();
  sd->checkOutVariables(active);

  const int nvars = active.size();
  REQUIRE(nvars == 12);

  const int nat = elec.getTotalNum();
  elec.G.resize(nat);
  elec.L.resize(nat);
  elec.G = 0.0;
  elec.L = 0.0;

  elec.update();
  WaveFunctionComponent::LogGL _log_gl_p4;
  _log_gl_p4.G = elec.G;
  _log_gl_p4.L = elec.L;
  sd->evaluateLog(elec, _log_gl_p4);
  elec.G = _log_gl_p4.G;
  elec.L = _log_gl_p4.L;

  Vector<Value> dlogpsi(nvars), dhpsioverpsi(nvars);
  dlogpsi      = 0.0;
  dhpsioverpsi = 0.0;
  WaveFunctionComponent::LogGL _d_log_gl_0;
  _d_log_gl_0.G = elec.G;
  _d_log_gl_0.L = elec.L;
  sd->evaluateDerivatives(elec, _d_log_gl_0, active, dlogpsi, dhpsioverpsi);

  // Precomputed double-precision reference values (verified against central finite differences)
#ifdef QMC_COMPLEX
  const std::vector<FullPrecValue> ref_dlogpsi = {
      FullPrecValue(-0.00604165567085187, -0.000226287887519105),
      FullPrecValue(0.0867688106134864, 0.0116453856526376),
      FullPrecValue(0.721219523756685, 0.0871480764041915),
      FullPrecValue(2.20214908472006, -0.688521391848601),
      FullPrecValue(0.0348684257818935, 0.00399913288529266),
      FullPrecValue(0.789545589479247, 0.090554639635147),
      FullPrecValue(0.782702138672116, 0.0897697499087548),
      FullPrecValue(0.0335025961471242, 0.00383563414393328),
      FullPrecValue(0.194761711717319, -0.0373216112471341),
      FullPrecValue(2.78927852538561, -0.778923222682827),
      FullPrecValue(2.37484789691264, -0.886091078955973),
      FullPrecValue(-0.388583064397214, -0.25873857810732),
  };
  const std::vector<FullPrecValue> ref_dhpsioverpsi = {
      FullPrecValue(0.0176844376287777, -0.219018769480527),
      FullPrecValue(-3.49329998535681, -6.74117105495787),
      FullPrecValue(0.0665068279481815, -6.39812541945681),
      FullPrecValue(10.1981409763915, -6.04099875546659),
      FullPrecValue(-1.5632678683297, -0.130781764286312),
      FullPrecValue(12.0579863605181, -0.635626794731457),
      FullPrecValue(-5.15986996054687, -4.32087493051466),
      FullPrecValue(-5.0068097589171, -0.711664312501997),
      FullPrecValue(2.1643243503137, 0.416995997655086),
      FullPrecValue(48.9235665718305, -29.0051955632064),
      FullPrecValue(-46.4452067802463, -14.6892373398541),
      FullPrecValue(-31.7001221332976, 25.6861182933467),
  };
#else
  const std::vector<FullPrecValue> ref_dlogpsi = {
      -0.0134764292187697, -1.68867729452278, -2.59250181899197, 5.84849252133816,
      0.0260445033035409,  0.589740495946522, 0.584628872087481, 0.0250433744763645,
      0.0597914869631032,  2.16645738862903,  2.97656609933813,  0.310672793859971,
  };
  const std::vector<FullPrecValue> ref_dhpsioverpsi = {
      1.31004909501596,  -29.8728426488744, -6.73110120388942, 92.1964113199986,
      -0.679154163584178, 28.4623904151803, 20.0865768921172,  -2.79000003873256,
      -8.43703804989754, 44.6780525243937,  2.60377326768027,  -10.0392343580276,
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

TEST_CASE("SlaterDetWithBackflow built via WaveFunctionFactory XML", "[wavefunction]")
{
  Communicate& comm(*OHMMS::Controller);
  SlaterDetBackflowFixture fx(comm);
  auto& elec = *fx.elec;

  const std::string wf_xml = R"(
    <wavefunction name="psi0" target="e">
      <sposet_collection type="free">
        <sposet name="spo-ud" size="3"/>
      </sposet_collection>
      <determinantset>
        <backflow optimize="yes">
          <transformation name="eeB" type="e-e" function="Bspline">
            <correlation speciesA="u" speciesB="u" cusp="0.0" size="4" rcut="2.5">
              <coefficients id="uuB" type="Array" optimize="yes"> 0.05 0.03 0.015 0.005 </coefficients>
            </correlation>
            <correlation speciesA="u" speciesB="d" cusp="0.0" size="4" rcut="2.5">
              <coefficients id="udB" type="Array" optimize="yes"> 0.10 0.06 0.025 0.008 </coefficients>
            </correlation>
          </transformation>
        </backflow>
        <slaterdeterminant>
          <determinant sposet="spo-ud"/>
          <determinant sposet="spo-ud"/>
        </slaterdeterminant>
      </determinantset>
    </wavefunction>
  )";

  Libxml2Document doc;
  REQUIRE(doc.parseFromString(wf_xml));
  RuntimeOptions runtime_options;
  WaveFunctionFactory wf_factory(elec, fx.ptcl.getPool(), comm);
  auto twf = wf_factory.buildTWF(doc.getRoot(), runtime_options);
  REQUIRE(twf != nullptr);

  elec.update();
  const LogValue log_psi = twf->evaluateLog(elec);
  CHECK(qmcplusplus::isfinite(std::real(log_psi)));

  const int iat = 1;
  const Pos disp(0.1, -0.05, 0.06);
  elec.makeMove(iat, disp);
  Grad g_new(0.0);
  const PsiValue r = twf->calcRatioGrad(elec, iat, g_new);
  CHECK(qmcplusplus::isfinite(std::abs(r)));
  twf->acceptMove(elec, iat);
  elec.acceptMove(iat);
}

} // namespace qmcplusplus

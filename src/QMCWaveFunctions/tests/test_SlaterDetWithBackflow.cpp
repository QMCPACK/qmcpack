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
  const LogValue log_bf  = sd_bf->evaluateLog(elec, G_bf, L_bf);
  const LogValue log_ref = sd_ref.evaluateLog(elec, G_ref, L_ref);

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
  const LogValue log_val = sd->evaluateLog(elec, G, L);

  for (int i = 0; i < nat; ++i)
  {
    const Grad g_eval = sd->evalGrad(elec, i);
    for (int d = 0; d < OHMMS_DIM; ++d)
      CHECK(g_eval[d] == ValueApprox(G[i][d]));
  }

  // Precomputed double-precision reference values (verified against central finite differences)
#ifdef QMC_COMPLEX
  const LogValue ref_log(1.97886966554015, -7.34012463498155);
  const std::vector<std::array<FullPrecValue, OHMMS_DIM>> ref_G = {
      {FullPrecValue(-0.282493702830952, 0.521702119915719), FullPrecValue(-0.0274170346179285, 1.03052453789182),
       FullPrecValue(0.259418483245031, 0.536322689540014)},
      {FullPrecValue(0.20032144632524, 0.490365752307803), FullPrecValue(0.499826832817122, 0.536244499801534),
       FullPrecValue(0.296078091824321, 0.047733338125966)},
      {FullPrecValue(0.0892817139175554, 0.04139430184235), FullPrecValue(-0.467456760888061, 0.530272810348645),
       FullPrecValue(-0.556287230981726, 0.486032516549449)},
      {FullPrecValue(-0.0643579629410013, 0.102837628812922), FullPrecValue(-0.148011843764258, 0.534771231135703),
       FullPrecValue(-0.0841217647290329, 0.432901828876413)},
      {FullPrecValue(-0.518733885937252, 0.488114756180695), FullPrecValue(0.090039519922105, 0.918563892073933),
       FullPrecValue(0.61056003012112, 0.430360723146426)},
      {FullPrecValue(0.584446782014675, 0.455441198179513), FullPrecValue(0.054028474460853, 0.642278107615133),
       FullPrecValue(-0.533505878831505, 0.189115795346464)},
  };
  const std::vector<FullPrecValue> ref_L = {
      FullPrecValue(-0.623702262286852, 0.218748649502614),
      FullPrecValue(-0.955135543542641, 0.272227865344761),
      FullPrecValue(-1.12219076162996, 0.0568697641923934),
      FullPrecValue(-0.669037232614267, -0.0636019830118639),
      FullPrecValue(-1.29099567935548, 0.0034879165779079),
      FullPrecValue(-1.31423544989287, -0.314449092585975),
  };
#else
  const LogValue ref_log(-2.57344441991096, 0.0);
  const std::vector<std::array<FullPrecValue, OHMMS_DIM>> ref_G = {
      {-0.957044330613047, -1.65213884398439, -2.34763769073519},
      {-10.0897903023252, -20.3254989006681, -30.561207499011},
      {10.9521203317607, 21.899723736978, 32.7208531989808},
      {-1.20201372321418, -2.3868934066925, -3.57642613969802},
      {-0.586067665939122, -1.1752405270312, -1.76333667815423},
      {1.76342863465385, 3.60295906860378, 5.42909889734547},
  };
  const std::vector<FullPrecValue> ref_L = {
      -13.3485670555062, -1582.95767348275, -1565.13446164102,
      -18.8091983544277, -44.1112285856462, -37.9366394196495,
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
  const LogValue log_clone = sd_clone->evaluateLog(elec_clone, G_clone, L_clone);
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
    const LogValue log_moved      = sd_clone->evaluateLog(elec_clone, G_clone, L_clone);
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
  sd->evaluateLog(elec, elec.G, elec.L);

  Vector<Value> dlogpsi(nvars), dhpsioverpsi(nvars);
  dlogpsi      = 0.0;
  dhpsioverpsi = 0.0;
  sd->evaluateDerivatives(elec, active, dlogpsi, dhpsioverpsi);

  // Precomputed double-precision reference values (verified against central finite differences)
#ifdef QMC_COMPLEX
  const std::vector<FullPrecValue> ref_dlogpsi = {
      FullPrecValue(7.4547448600111e-05, 0.000963796412686329),
      FullPrecValue(0.0213363476144446, 0.275849753100734),
      FullPrecValue(0.0397886082455855, 0.669850274129267),
      FullPrecValue(-0.320964390383667, 0.528999699642509),
      FullPrecValue(0.0, 0.0),
      FullPrecValue(0.0, 0.0),
      FullPrecValue(0.0220037297494538, -0.0032498543140633),
      FullPrecValue(0.53145919106634, -0.077937025665918),
      FullPrecValue(0.0, 0.0),
      FullPrecValue(0.0, 0.0),
      FullPrecValue(0.0, 0.0),
      FullPrecValue(0.039710530992556, -0.000541654008504797),
  };
  const std::vector<FullPrecValue> ref_dhpsioverpsi = {
      FullPrecValue(-0.0602310846784202, -0.292527541311577),
      FullPrecValue(-0.855188879315471, 1.97946306277712),
      FullPrecValue(2.70816833998061, 0.984233397724571),
      FullPrecValue(-3.74366708601434, -3.8456025914285),
      FullPrecValue(0.0, 0.0),
      FullPrecValue(0.0, 0.0),
      FullPrecValue(-2.15010092355332, 0.159374958251224),
      FullPrecValue(2.52017724823711, -1.59759554451589),
      FullPrecValue(0.0, 0.0),
      FullPrecValue(0.0, 0.0),
      FullPrecValue(0.0, 0.0),
      FullPrecValue(-2.63779395334493, 0.0490489252110993),
  };
#else
  const std::vector<FullPrecValue> ref_dlogpsi = {
      -0.00257648281277309, -0.737419374482614, -1.45852846187885, 6.51211181551086,
      0.0,                  0.0,                -0.293024990665209, -7.04091212838932,
      0.0,                  0.0,                0.0,               0.00713325586523876,
  };
  const std::vector<FullPrecValue> ref_dhpsioverpsi = {
      0.696957227492547, -6.87528539584736, -10.5889916875871, 21.2397624341874,
      0.0,               0.0,               19.5544191250779,  54.5208961843051,
      0.0,               0.0,               0.0,               2.40974134382184,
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
  CHECK(std::isfinite(std::real(log_psi)));

  const int iat = 1;
  const Pos disp(0.1, -0.05, 0.06);
  elec.makeMove(iat, disp);
  Grad g_new(0.0);
  const PsiValue r = twf->calcRatioGrad(elec, iat, g_new);
  CHECK(std::isfinite(std::abs(r)));
  twf->acceptMove(elec, iat);
  elec.acceptMove(iat);
}

} // namespace qmcplusplus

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
#include <catch2/matchers/catch_matchers_string.hpp>
#include "Utilities/for_testing/Catch2Approx.h"

#include <algorithm>
#include <bitset>
#include <cmath>
#include <iomanip>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

#include "CPU/math.hpp"
#include "EstimatorInputDelegates.h"
#include "Host/OutputManager.h"
#include "Message/Communicate.h"
#include "Message/UniformCommunicateError.h"
#include "MinimalHamiltonianPool.h"
#include "MinimalParticlePool.h"
#include "MinimalWaveFunctionPool.h"
#include "OhmmsData/Libxml2Doc.h"
#include "Particle/SampleStack.h"
#include "Particle/WalkerConfigurations.h"
#include "ProjectData.h"
#include "QMCDrivers/MCPopulation.h"
#include "QMCDrivers/QMCDriverInput.h"
#include "QMCDrivers/VMC/VMCInput.h"
#include "QMCDrivers/WFOpt/CostFunction.h"
#include "QMCDrivers/WFOpt/WFOpt.h"
#include "QMCWaveFunctions/Jastrow/RadialJastrowBuilder.h"
#include "Utilities/RandomGenerator.h"
#include "Utilities/StdRandom.h"

namespace qmcplusplus
{
namespace testing
{
class WFOptTest
{
public:
  static const std::string& getEigensolver(const WFOpt& driver) { return driver.eigensolver_; }
  static bool getAutoShiftI(const WFOpt& driver) { return driver.auto_shift_i_; }
  static bool getAutoMinWalkers(const WFOpt& driver) { return driver.auto_minwalkers_; }
  static QMCTraits::RealType getAdaptiveMinWalkers(const WFOpt& driver) { return driver.adaptive_minwalkers_; }
  static QMCTraits::RealType updateSubspaceShiftI(QMCTraits::RealType current_shift_i,
                                                  QMCTraits::RealType delta_e_min,
                                                  int num_active,
                                                  QMCTraits::FullPrecRealType median_active_neff)
  {
    return WFOpt::updateSubspaceShiftI(current_shift_i, delta_e_min, num_active, median_active_neff);
  }
  static QMCTraits::RealType updateSubspaceShiftS(QMCTraits::RealType current_shift_s,
                                                  QMCTraits::RealType delta_e_min,
                                                  QMCTraits::RealType shift_s_base,
                                                  bool step_valid)
  {
    return WFOpt::updateSubspaceShiftS(current_shift_s, delta_e_min, shift_s_base, step_valid);
  }
  static QMCTraits::RealType updateAdaptiveMinWalkers(QMCTraits::RealType current_minwalkers,
                                                      QMCTraits::FullPrecRealType effective_weight,
                                                      bool step_valid)
  {
    return WFOpt::updateAdaptiveMinWalkers(current_minwalkers, effective_weight, step_valid);
  }
  static QMCTraits::RealType getBestShiftI(const WFOpt& driver) { return driver.bestShift_i; }
  static QMCTraits::RealType getBestShiftS(const WFOpt& driver) { return driver.bestShift_s; }
  static std::bitset<2> getAcceptHistory(const WFOpt& driver) { return driver.accept_history; }
  static void setAcceptHistory(WFOpt& driver, std::bitset<2> history) { driver.accept_history = history; }
  static CostFunction& getCostFunction(WFOpt& driver) { return *driver.optTarget; }
};
} // namespace testing

namespace
{
struct WFOptTestFixture
{
  Communicate& comm;
  ProjectData project_data;
  ParticleSetPool particle_pool;
  WaveFunctionPool wavefunction_pool;
  HamiltonianPool hamiltonian_pool;
  WalkerConfigurations walker_confs;
  SampleStack samples;
  StdRandom<QMCTraits::FullPrecRealType> rng;
  RefVector<RandomBase<QMCTraits::FullPrecRealType>> rng_refs;
  Libxml2Document wf_doc;

  explicit WFOptTestFixture(Communicate& comm_in)
      : comm(comm_in),
        project_data("test_wfopt", ProjectData::DriverVersion::BATCH),
        particle_pool(MinimalParticlePool::make_diamondC_1x1x1(comm)),
        wavefunction_pool(
            MinimalWaveFunctionPool::make_diamondC_1x1x1(project_data.getRuntimeOptions(), comm, particle_pool)),
        hamiltonian_pool(MinimalHamiltonianPool::make_hamWithEE(comm, particle_pool, wavefunction_pool)),
        rng(static_cast<StdRandom<QMCTraits::FullPrecRealType>::uint_type>(7919 + 104729 * comm.rank())),
        rng_refs{rng}
  {
    auto& pset = *particle_pool.getParticleSet("e");
    auto& psi  = wavefunction_pool.getWaveFunction().value().get();
    Libxml2Document jastrow_doc;
    REQUIRE(jastrow_doc.parseFromString(R"(
      <jastrow name="J2" type="Two-Body" function="Bspline">
        <correlation rcut="1.5" size="4" speciesA="u" speciesB="d">
          <coefficients id="ud" type="Array">0.1 0.08 0.04 0.01</coefficients>
        </correlation>
      </jastrow>)"));
    RadialJastrowBuilder builder(comm, pset);
    psi.addComponent(builder.buildComponent(jastrow_doc.getRoot()));
    particle_pool.reset();
    REQUIRE(wf_doc.parseFromString(R"(<wavefunction name="psi0" target="e"/>)"));
  }

  std::unique_ptr<WFOpt> createDriver(xmlNodePtr node, const std::string& root_name)
  {
    QMCDriverInput qmcdriver_input;
    VMCInput vmcdriver_input;
    qmcdriver_input.readXML(node);
    vmcdriver_input.readXML(node);
    auto& primary_psi = wavefunction_pool.getWaveFunction().value().get();
    auto driver       = std::make_unique<WFOpt>(project_data, std::move(qmcdriver_input),
                                                      std::move(vmcdriver_input), walker_confs,
                                                      MCPopulation(comm.size(), comm.rank(),
                                                                   *particle_pool.getParticleSet("e"), primary_psi,
                                                                   hamiltonian_pool.getHamiltonian().value()),
                                                      primary_psi, rng_refs, samples, comm);
    driver->setWaveFunctionNode(wf_doc.getRoot());
    driver->setStatus(root_name, "", false);
    return driver;
  }
};

std::string makeWFOptXml(const std::string& eigensolver,
                         int blocks,
                         int steps,
                         QMCTraits::FullPrecRealType min_overlap_neff,
                         std::optional<QMCTraits::RealType> shift_s         = QMCTraits::RealType(1.0),
                         std::optional<QMCTraits::RealType> shift_i         = std::nullopt,
                         std::optional<QMCTraits::FullPrecRealType> svd_tol = std::nullopt,
                         std::optional<QMCTraits::RealType> minwalkers      = std::nullopt)
{
  std::ostringstream xml;
  xml << std::setprecision(10)
      << R"(<qmc method="linear_batch" move="pbyp" checkpoint="-1">)"
      << "<parameter name=\"crowds\"> 1 </parameter>"
      << "<parameter name=\"walkers_per_rank\"> 1 </parameter>"
      << "<parameter name=\"warmupsteps\"> 0 </parameter>"
      << "<parameter name=\"blocks\"> " << blocks << " </parameter>"
      << "<parameter name=\"steps\"> " << steps << " </parameter>"
      << "<parameter name=\"substeps\"> 1 </parameter>"
      << "<parameter name=\"timestep\"> 0.5 </parameter>"
      << "<parameter name=\"MinMethod\"> OneShiftOnly </parameter>"
      << (eigensolver.empty() ? "" : "<parameter name=\"eigensolver\"> " + eigensolver + " </parameter>");
  if (shift_i)
    xml << "<parameter name=\"shift_i\"> " << *shift_i << " </parameter>";
  if (svd_tol)
    xml << "<parameter name=\"svd_tol\"> " << *svd_tol << " </parameter>";
  if (shift_s)
    xml << "<parameter name=\"shift_s\"> " << *shift_s << " </parameter>";
  if (minwalkers)
    xml << "<parameter name=\"minwalkers\"> " << *minwalkers << " </parameter>";
  xml << "<parameter name=\"min_overlap_neff\"> " << min_overlap_neff << " </parameter>"
      << "</qmc>";
  return xml.str();
}

class InfoLogCapture
{
public:
  InfoLogCapture() : active_(infoLog.isActive()), prev_(active_ ? &infoLog.getStream() : nullptr)
  {
    if (active_)
      infoLog.setStream(&stream_);
  }

  ~InfoLogCapture()
  {
    if (active_)
      infoLog.setStream(prev_);
  }

  bool isActive() const { return active_; }
  std::string str() const { return stream_.str(); }

private:
  bool active_;
  std::ostream* prev_;
  std::ostringstream stream_;
};
} // namespace

TEST_CASE("WFOpt subspace min_overlap_neff fail-fast validation", "[drivers]")
{
  Communicate& comm = *OHMMS::Controller;
  Random.init(7919 + comm.rank());

  constexpr int blocks = 2;
  constexpr int steps  = 2;
  const unsigned long total_samples = static_cast<unsigned long>(blocks * steps * comm.size());

  SECTION("throws when min_overlap_neff equals or exceeds total samples for subspace")
  {
    for (const auto bad_neff : {static_cast<QMCTraits::FullPrecRealType>(total_samples),
                                static_cast<QMCTraits::FullPrecRealType>(total_samples) + 1.0})
    {
      CAPTURE(bad_neff, total_samples);
      WFOptTestFixture fixture(comm);
      Libxml2Document doc;
      REQUIRE(doc.parseFromString(makeWFOptXml("subspace", blocks, steps, bad_neff)));
      auto driver = fixture.createDriver(doc.getRoot(), "test_wfopt_fail_fast");
      CHECK_THROWS_MATCHES(driver->process(doc.getRoot()), UniformCommunicateError,
                           Catch::Matchers::MessageMatches(
                               Catch::Matchers::ContainsSubstring("min_overlap_neff") &&
                               Catch::Matchers::ContainsSubstring("must be less than total samples")));
    }
  }

  SECTION("accepts min_overlap_neff below total samples for subspace")
  {
    WFOptTestFixture fixture(comm);
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(
        makeWFOptXml("subspace", blocks, steps, static_cast<QMCTraits::FullPrecRealType>(total_samples) - 0.5)));
    auto driver = fixture.createDriver(doc.getRoot(), "test_wfopt_valid_neff");
    CHECK_NOTHROW(driver->process(doc.getRoot()));
  }

  SECTION("defaults eigensolver to inverse")
  {
    WFOptTestFixture fixture(comm);
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(
        makeWFOptXml("", blocks, steps, static_cast<QMCTraits::FullPrecRealType>(total_samples) - 0.5)));
    auto driver = fixture.createDriver(doc.getRoot(), "test_wfopt_default_solver");
    REQUIRE_NOTHROW(driver->process(doc.getRoot()));
    CHECK(testing::WFOptTest::getEigensolver(*driver) == "inverse");
  }

  SECTION("validates and applies shift_i for subspace")
  {
    const auto valid_neff = static_cast<QMCTraits::FullPrecRealType>(total_samples) - 0.5;
    {
      WFOptTestFixture fixture(comm);
      Libxml2Document doc;
      REQUIRE(doc.parseFromString(makeWFOptXml("subspace", blocks, steps, valid_neff)));
      auto driver = fixture.createDriver(doc.getRoot(), "test_wfopt_default_shift_i");
      REQUIRE_NOTHROW(driver->process(doc.getRoot()));
      CHECK(testing::WFOptTest::getAutoShiftI(*driver));
      CHECK(testing::WFOptTest::getBestShiftI(*driver) == Approx(0.01));
    }
    {
      WFOptTestFixture fixture(comm);
      Libxml2Document doc;
      REQUIRE(doc.parseFromString(makeWFOptXml("inverse", blocks, steps, valid_neff)));
      auto driver = fixture.createDriver(doc.getRoot(), "test_wfopt_inverse_default_shift_i");
      REQUIRE_NOTHROW(driver->process(doc.getRoot()));
      CHECK_FALSE(testing::WFOptTest::getAutoShiftI(*driver));
      CHECK(testing::WFOptTest::getBestShiftI(*driver) == Approx(0.01));
    }
    {
      WFOptTestFixture fixture(comm);
      Libxml2Document doc;
      REQUIRE(doc.parseFromString(makeWFOptXml("subspace", blocks, steps, valid_neff, 1.0, 0.0)));
      auto driver = fixture.createDriver(doc.getRoot(), "test_wfopt_zero_shift_i");
      REQUIRE_NOTHROW(driver->process(doc.getRoot()));
      CHECK_FALSE(testing::WFOptTest::getAutoShiftI(*driver));
      CHECK(testing::WFOptTest::getBestShiftI(*driver) == QMCTraits::RealType(0));
    }
    {
      WFOptTestFixture fixture(comm);
      Libxml2Document doc;
      REQUIRE(doc.parseFromString(makeWFOptXml("subspace", blocks, steps, valid_neff, 1.0, 5.0)));
      auto driver = fixture.createDriver(doc.getRoot(), "test_wfopt_explicit_shift_i");
      InfoLogCapture capture;
      REQUIRE_NOTHROW(driver->process(doc.getRoot()));
      CHECK_FALSE(testing::WFOptTest::getAutoShiftI(*driver));
      CHECK(testing::WFOptTest::getBestShiftI(*driver) == Approx(5.0));
      if (capture.isActive())
        CHECK(capture.str().find("'shift_i' is ignored") == std::string::npos);
    }
    for (const QMCTraits::RealType neg_shift : {QMCTraits::RealType(-0.1), QMCTraits::RealType(-1.0)})
    {
      CAPTURE(neg_shift);
      WFOptTestFixture fixture(comm);
      Libxml2Document doc;
      REQUIRE(doc.parseFromString(makeWFOptXml("subspace", blocks, steps, valid_neff, 1.0, neg_shift)));
      auto driver = fixture.createDriver(doc.getRoot(), "test_wfopt_negative_shift_i");
      CHECK_THROWS_AS(driver->process(doc.getRoot()), std::runtime_error);
    }
    CHECK(testing::WFOptTest::updateSubspaceShiftI(QMCTraits::RealType(0.01), QMCTraits::RealType(0.0), 100,
                                                   1000.0) == Approx(0.01));
    CHECK(testing::WFOptTest::updateSubspaceShiftI(QMCTraits::RealType(0.01), QMCTraits::RealType(-1.0), 100,
                                                   1000.0) == Approx(0.01));
    CHECK(testing::WFOptTest::updateSubspaceShiftI(QMCTraits::RealType(0.01), QMCTraits::RealType(1.5), 0,
                                                   1000.0) == Approx(0.01));
    CHECK(testing::WFOptTest::updateSubspaceShiftI(QMCTraits::RealType(0.01), QMCTraits::RealType(1.5), 100,
                                                   0.0) == Approx(0.01));
    // Scales as 0.1 * (p_active / median_active_neff) * delta_e_min and shrinks linearly with 1 / N_eff
    CHECK(testing::WFOptTest::updateSubspaceShiftI(QMCTraits::RealType(0.01), QMCTraits::RealType(1.5), 76,
                                                   6800.0) == Approx(0.1 * 76.0 / 6800.0 * 1.5));
    CHECK(testing::WFOptTest::updateSubspaceShiftI(QMCTraits::RealType(0.01), QMCTraits::RealType(1.5), 76,
                                                   680000.0) == Approx(0.1 * 76.0 / 680000.0 * 1.5));
    // Upper cap at 0.25 * delta_e_min when p_active / median_active_neff is large
    CHECK(testing::WFOptTest::updateSubspaceShiftI(QMCTraits::RealType(0.01), QMCTraits::RealType(2.0), 100,
                                                   10.0) == Approx(0.25 * 2.0));
  }

  SECTION("warns when svd_tol >= 1.0 for subspace")
  {
    const auto valid_neff = static_cast<QMCTraits::FullPrecRealType>(total_samples) - 0.5;
    WFOptTestFixture fixture(comm);
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(makeWFOptXml("subspace", blocks, steps, valid_neff, 1.0, std::nullopt, 1.0)));
    auto driver = fixture.createDriver(doc.getRoot(), "test_wfopt_large_svd_tol");
    InfoLogCapture capture;
    REQUIRE_NOTHROW(driver->process(doc.getRoot()));
    if (capture.isActive())
    {
      const std::string log = capture.str();
      CHECK(log.find("QMCPACK WARNING") != std::string::npos);
      CHECK(log.find("svd_tol = ") != std::string::npos);
      CHECK(log.find("truncate most or all overlap eigenmodes") != std::string::npos);
    }
  }

  SECTION("does not enforce total-sample bound for non-subspace eigensolvers")
  {
    WFOptTestFixture fixture(comm);
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(
        makeWFOptXml("inverse", blocks, steps, static_cast<QMCTraits::FullPrecRealType>(total_samples) + 10.0)));
    auto driver = fixture.createDriver(doc.getRoot(), "test_wfopt_inverse_neff");
    CHECK_NOTHROW(driver->process(doc.getRoot()));
  }
}

TEST_CASE("WFOpt subspace skips update when all parameters are frozen", "[drivers]")
{
  Communicate& comm = *OHMMS::Controller;
  Random.init(7919 + comm.rank());

  constexpr int blocks = 2;
  constexpr int steps  = 4;
  const unsigned long total_samples = static_cast<unsigned long>(blocks * steps * comm.size());
  constexpr QMCTraits::RealType initial_shift_s = 1.0;
  // Use 0b01 so accepted (0b11), rejected (0b10), and skipped (0b01) outcomes are all distinct.
  const std::bitset<2> initial_history(1);

  SECTION("all parameters frozen leaves parameters, shift_s, and accept_history unchanged")
  {
    // Overlap N_eff <= total_samples with strict inequality for non-constant sample contributions.
    const QMCTraits::FullPrecRealType min_overlap_neff = static_cast<QMCTraits::FullPrecRealType>(total_samples) - 0.01;
    WFOptTestFixture fixture(comm);
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(makeWFOptXml("subspace", blocks, steps, min_overlap_neff, initial_shift_s)));
    auto driver = fixture.createDriver(doc.getRoot(), "test_wfopt_all_frozen");
    REQUIRE_NOTHROW(driver->process(doc.getRoot()));

    auto& cost_fn       = testing::WFOptTest::getCostFunction(*driver);
    const int num_params = cost_fn.getNumParams();
    REQUIRE(num_params > 0);
    std::vector<QMCTraits::RealType> initial_params(num_params);
    for (int i = 0; i < num_params; ++i)
      initial_params[i] = std::real(cost_fn.Params(i));

    testing::WFOptTest::setAcceptHistory(*driver, initial_history);
    REQUIRE(testing::WFOptTest::getBestShiftS(*driver) == initial_shift_s);

    InfoLogCapture capture;
    driver->run();

    const auto& overlap_neff = cost_fn.getOverlapEffectiveSamples();
    REQUIRE(static_cast<int>(overlap_neff.size()) == num_params);
    for (int i = 0; i < num_params; ++i)
    {
      CAPTURE(i, overlap_neff[i], min_overlap_neff);
      REQUIRE(overlap_neff[i] <= min_overlap_neff);
      CHECK(std::real(cost_fn.Params(i)) == initial_params[i]);
    }
    CHECK(testing::WFOptTest::getBestShiftS(*driver) == initial_shift_s);
    CHECK(testing::WFOptTest::getAcceptHistory(*driver) == initial_history);
    if (capture.isActive())
    {
      const std::string log = capture.str();
      CHECK(log.find("Overlap N_eff summary: active = 0 / " + std::to_string(num_params)) != std::string::npos);
      CHECK(log.find("frozen = " + std::to_string(num_params)) != std::string::npos);
      CHECK(log.find("QMCPACK WARNING") != std::string::npos);
      CHECK(log.find("parameters were frozen because max(overlap N_eff)") != std::string::npos);
    }
  }

  SECTION("active parameters proceed with normal shift_s and accept_history update")
  {
    const QMCTraits::FullPrecRealType min_overlap_neff = 0.5;
    WFOptTestFixture fixture(comm);
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(makeWFOptXml("subspace", blocks, steps, min_overlap_neff, initial_shift_s)));
    auto driver = fixture.createDriver(doc.getRoot(), "test_wfopt_active_params");
    REQUIRE_NOTHROW(driver->process(doc.getRoot()));

    auto& cost_fn       = testing::WFOptTest::getCostFunction(*driver);
    const int num_params = cost_fn.getNumParams();
    REQUIRE(num_params > 0);

    testing::WFOptTest::setAcceptHistory(*driver, initial_history);
    InfoLogCapture capture;
    driver->run();

    const auto& overlap_neff = cost_fn.getOverlapEffectiveSamples();
    REQUIRE(static_cast<int>(overlap_neff.size()) == num_params);
    const auto max_neff = *std::max_element(overlap_neff.begin(), overlap_neff.end());
    REQUIRE(max_neff > min_overlap_neff);
    CHECK(testing::WFOptTest::getBestShiftS(*driver) != initial_shift_s);
    CHECK(testing::WFOptTest::getAcceptHistory(*driver) != initial_history);
    if (capture.isActive())
    {
      const std::string log = capture.str();
      CHECK(log.find("svd_tol = 1.0e-08, min_c0 = 1.0e-01, min_overlap_neff = 5.0e-01") != std::string::npos);
      CHECK(log.find("Overlap N_eff summary: active = ") != std::string::npos);
      CHECK(log.find("Subspace overlap modes: kept = ") != std::string::npos);
      CHECK(log.find("Selected subspace eigenmode: eigenvalue = ") != std::string::npos);
    }
  }

  SECTION("partially frozen parameters log counts and frozen parameter names")
  {
    // First run with a tiny cutoff to measure the deterministic overlap N_eff spread for this seed.
    std::vector<QMCTraits::FullPrecRealType> observed_neff;
    {
      Random.init(7919 + comm.rank());
      WFOptTestFixture fixture(comm);
      Libxml2Document doc;
      REQUIRE(doc.parseFromString(makeWFOptXml("subspace", blocks, steps, 0.5, initial_shift_s)));
      auto driver = fixture.createDriver(doc.getRoot(), "test_wfopt_partial_probe");
      REQUIRE_NOTHROW(driver->process(doc.getRoot()));
      driver->run();
      observed_neff = testing::WFOptTest::getCostFunction(*driver).getOverlapEffectiveSamples();
    }
    REQUIRE(observed_neff.size() >= 2);
    const auto [min_it, max_it] = std::minmax_element(observed_neff.begin(), observed_neff.end());
    REQUIRE(*min_it < *max_it);

    const QMCTraits::FullPrecRealType mid_neff = 0.5 * (*min_it + *max_it);
    int expected_frozen                        = 0;
    for (const auto val : observed_neff)
      if (val <= mid_neff)
        ++expected_frozen;
    const int num_params      = static_cast<int>(observed_neff.size());
    const int expected_active = num_params - expected_frozen;
    REQUIRE(expected_frozen > 0);
    REQUIRE(expected_active > 0);

    Random.init(7919 + comm.rank());
    WFOptTestFixture fixture(comm);
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(makeWFOptXml("subspace", blocks, steps, mid_neff, initial_shift_s)));
    auto driver = fixture.createDriver(doc.getRoot(), "test_wfopt_partial_frozen");
    REQUIRE_NOTHROW(driver->process(doc.getRoot()));

    InfoLogCapture capture;
    driver->run();

    const auto& opt_vars = testing::WFOptTest::getCostFunction(*driver).getOptVariables();
    if (capture.isActive())
    {
      const std::string log = capture.str();
      CHECK(log.find("Overlap N_eff summary: active = " + std::to_string(expected_active) + " / " +
                     std::to_string(num_params)) != std::string::npos);
      CHECK(log.find("frozen = " + std::to_string(expected_frozen)) != std::string::npos);
      CHECK(log.find("Frozen parameters (overlap N_eff <= ") != std::string::npos);
      const int min_idx = static_cast<int>(std::distance(observed_neff.begin(), min_it));
      CHECK(log.find(opt_vars.name(min_idx)) != std::string::npos);
    }
  }

  SECTION("subspace Jacobi-scaled shift_i damps parameter update")
  {
    const QMCTraits::FullPrecRealType min_overlap_neff = 0.5;
    auto run_subspace_step_norm = [&](QMCTraits::RealType shift_i) {
      Random.init(7919 + comm.rank());
      WFOptTestFixture fixture(comm);
      Libxml2Document doc;
      REQUIRE(doc.parseFromString(makeWFOptXml("subspace", blocks, steps, min_overlap_neff, initial_shift_s, shift_i)));
      auto driver = fixture.createDriver(doc.getRoot(), "test_wfopt_jacobi_shift_i");
      REQUIRE_NOTHROW(driver->process(doc.getRoot()));
      auto& cost_fn = testing::WFOptTest::getCostFunction(*driver);
      std::vector<double> initial_params(cost_fn.getNumParams());
      for (int i = 0; i < cost_fn.getNumParams(); ++i)
        initial_params[i] = static_cast<double>(std::real(cost_fn.Params(i)));
      driver->run();
      double step_norm2 = 0.0;
      for (int i = 0; i < cost_fn.getNumParams(); ++i)
      {
        const double dp = static_cast<double>(std::real(cost_fn.Params(i))) - initial_params[i];
        step_norm2 += dp * dp;
      }
      return std::sqrt(step_norm2);
    };

    const double norm_unshifted = run_subspace_step_norm(0.0);
    const double norm_damped    = run_subspace_step_norm(1000.0);
    REQUIRE(norm_unshifted > 0.0);
    CHECK(norm_damped < 0.5 * norm_unshifted);
  }

  SECTION("subspace computes adaptive shift_i when omitted and honors explicit shift_i")
  {
    const QMCTraits::FullPrecRealType min_overlap_neff = 0.5;
    {
      Random.init(7919 + comm.rank());
      WFOptTestFixture fixture(comm);
      Libxml2Document doc;
      REQUIRE(doc.parseFromString(makeWFOptXml("subspace", blocks, steps, min_overlap_neff, initial_shift_s)));
      auto driver = fixture.createDriver(doc.getRoot(), "test_wfopt_auto_shift_i");
      REQUIRE_NOTHROW(driver->process(doc.getRoot()));
      REQUIRE(testing::WFOptTest::getAutoShiftI(*driver));

      InfoLogCapture capture;
      driver->run();

      const auto shift_next = testing::WFOptTest::getBestShiftI(*driver);
      CHECK(shift_next > QMCTraits::RealType(0));
      if (capture.isActive())
      {
        const std::string log = capture.str();
        CHECK(log.find("Using adaptive subspace shift_i = ") != std::string::npos);
        CHECK(log.find("p_active / median_active_neff * delta_e_min") != std::string::npos);
      }
      // Verify the adapted shift_i is preserved across a subsequent process() call in a <loop>
      REQUIRE_NOTHROW(driver->process(doc.getRoot()));
      CHECK(testing::WFOptTest::getAutoShiftI(*driver));
      CHECK(testing::WFOptTest::getBestShiftI(*driver) == Approx(shift_next));
    }
    {
      Random.init(7919 + comm.rank());
      WFOptTestFixture fixture(comm);
      Libxml2Document doc;
      REQUIRE(doc.parseFromString(makeWFOptXml("subspace", blocks, steps, min_overlap_neff, initial_shift_s, 0.05)));
      auto driver = fixture.createDriver(doc.getRoot(), "test_wfopt_manual_shift_i");
      REQUIRE_NOTHROW(driver->process(doc.getRoot()));
      REQUIRE_FALSE(testing::WFOptTest::getAutoShiftI(*driver));

      InfoLogCapture capture;
      driver->run();

      CHECK(testing::WFOptTest::getBestShiftI(*driver) == Approx(0.05));
      if (capture.isActive())
      {
        const std::string log = capture.str();
        CHECK(log.find("Using adaptive subspace shift_i = ") == std::string::npos);
      }
    }
  }

  SECTION("subspace shift_s controller scales directly to delta_e_min")
  {
    using Real = QMCTraits::RealType;
    // Unit-level verification of updateSubspaceShiftS across gap scales and step outcomes
    // 1. Accepted step: decays by base=4 down to 0.01 * delta_e_min
    CHECK(testing::WFOptTest::updateSubspaceShiftS(Real(2.0), Real(2.0), Real(4.0), true) == Approx(0.5));
    CHECK(testing::WFOptTest::updateSubspaceShiftS(Real(0.04), Real(2.0), Real(4.0), true) == Approx(0.02));
    CHECK(testing::WFOptTest::updateSubspaceShiftS(Real(0.02), Real(2.0), Real(4.0), true) == Approx(0.02));
    // Small-gap system (delta_e_min = 0.01 Ha): floor scales down to 1e-4 Ha instead of stalling at 1e-2 Ha
    CHECK(testing::WFOptTest::updateSubspaceShiftS(Real(0.01), Real(0.01), Real(4.0), true) == Approx(0.0025));
    CHECK(testing::WFOptTest::updateSubspaceShiftS(Real(0.0002), Real(0.01), Real(4.0), true) == Approx(0.0001));
    // 2. Rejected step from small shift_s jumps directly to 0.25 * delta_e_min
    CHECK(testing::WFOptTest::updateSubspaceShiftS(Real(0.02), Real(2.0), Real(4.0), false) == Approx(0.5));
    // Rejected step already above recovery ratio scales by base
    CHECK(testing::WFOptTest::updateSubspaceShiftS(Real(1.0), Real(2.0), Real(4.0), false) == Approx(4.0));
    // 3. Fallback when delta_e_min <= 0 uses 1e-2 floor
    CHECK(testing::WFOptTest::updateSubspaceShiftS(Real(0.02), Real(0.0), Real(4.0), true) == Approx(0.01));

    // End-to-end verification: run measures delta_e_min from geev eigenpairs and logs subspace spectral gap
    const QMCTraits::FullPrecRealType min_overlap_neff = 0.5;
    Random.init(7919 + comm.rank());
    WFOptTestFixture fixture(comm);
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(makeWFOptXml("subspace", blocks, steps, min_overlap_neff, std::nullopt)));
    auto driver = fixture.createDriver(doc.getRoot(), "test_wfopt_shift_s_gap");
    REQUIRE_NOTHROW(driver->process(doc.getRoot()));
    CHECK(testing::WFOptTest::getBestShiftS(*driver) == Approx(1.0));

    InfoLogCapture capture;
    driver->run();

    CHECK(testing::WFOptTest::getBestShiftS(*driver) > Real(0));
    if (capture.isActive())
    {
      const std::string log = capture.str();
      CHECK(log.find("Subspace spectral gap: delta_e_min = ") != std::string::npos);
      CHECK(log.find("shift_s / delta_e_min = ") != std::string::npos);
    }
  }

  SECTION("OneShiftOnly adapts minwalkers when omitted and honors explicit minwalkers")
  {
    using Real = QMCTraits::RealType;
    // Unit-level verification of updateAdaptiveMinWalkers: clamp(0.7 * w_eff, 1e-3, 0.5) on accepted steps
    CHECK(testing::WFOptTest::updateAdaptiveMinWalkers(Real(1e-3), 0.2, true) == Approx(0.14));
    CHECK(testing::WFOptTest::updateAdaptiveMinWalkers(Real(1e-3), 0.95, true) == Approx(0.5));
    CHECK(testing::WFOptTest::updateAdaptiveMinWalkers(Real(0.2), 1e-4, true) == Approx(1e-3));
    // Rejected step or invalid weight preserves current threshold
    CHECK(testing::WFOptTest::updateAdaptiveMinWalkers(Real(0.25), 0.05, false) == Approx(0.25));
    CHECK(testing::WFOptTest::updateAdaptiveMinWalkers(Real(0.25), 0.0, true) == Approx(0.25));
    CHECK(testing::WFOptTest::updateAdaptiveMinWalkers(Real(0.25), qmcplusplus::numeric_limits<double>::quiet_NaN(),
                                                       true) == Approx(0.25));
    CHECK(testing::WFOptTest::updateAdaptiveMinWalkers(Real(0.25), qmcplusplus::numeric_limits<double>::infinity(),
                                                       true) == Approx(0.25));

    const QMCTraits::FullPrecRealType min_overlap_neff = 0.5;
    // Omitted minwalkers under both inverse and subspace starts at 1e-3, updates on accepted step, and persists across <loop>
    for (const std::string& solver : {std::string("inverse"), std::string("subspace")})
    {
      CAPTURE(solver);
      Random.init(7919 + comm.rank());
      WFOptTestFixture fixture(comm);
      Libxml2Document doc;
      REQUIRE(doc.parseFromString(makeWFOptXml(solver, blocks, steps, min_overlap_neff, initial_shift_s)));
      auto driver = fixture.createDriver(doc.getRoot(), "test_wfopt_auto_minwalkers_" + solver);
      REQUIRE_NOTHROW(driver->process(doc.getRoot()));
      REQUIRE(testing::WFOptTest::getAutoMinWalkers(*driver));
      CHECK(testing::WFOptTest::getAdaptiveMinWalkers(*driver) == Approx(1e-3));
      CHECK(testing::WFOptTest::getCostFunction(*driver).getMinNumWalkers() == Approx(1e-3));

      InfoLogCapture capture;
      driver->run();

      const Real next_mw = testing::WFOptTest::getAdaptiveMinWalkers(*driver);
      CHECK(next_mw >= Real(1e-3));
      CHECK(next_mw <= Real(0.5));
      CHECK(testing::WFOptTest::getCostFunction(*driver).getMinNumWalkers() == Approx(next_mw));
      if (capture.isActive())
        CHECK(capture.str().find("Adaptive minwalkers for next iteration = ") != std::string::npos);

      REQUIRE_NOTHROW(driver->process(doc.getRoot()));
      CHECK(testing::WFOptTest::getAutoMinWalkers(*driver));
      CHECK(testing::WFOptTest::getCostFunction(*driver).getMinNumWalkers() == Approx(next_mw));
    }
    // Explicit minwalkers disables adaptive minwalkers
    {
      Random.init(7919 + comm.rank());
      WFOptTestFixture fixture(comm);
      Libxml2Document doc;
      REQUIRE(doc.parseFromString(makeWFOptXml("subspace", blocks, steps, min_overlap_neff, initial_shift_s,
                                               std::nullopt, std::nullopt, Real(0.2))));
      auto driver = fixture.createDriver(doc.getRoot(), "test_wfopt_manual_minwalkers");
      REQUIRE_NOTHROW(driver->process(doc.getRoot()));
      REQUIRE_FALSE(testing::WFOptTest::getAutoMinWalkers(*driver));
      CHECK(testing::WFOptTest::getCostFunction(*driver).getMinNumWalkers() == Approx(0.2));

      InfoLogCapture capture;
      driver->run();

      CHECK(testing::WFOptTest::getCostFunction(*driver).getMinNumWalkers() == Approx(0.2));
      if (capture.isActive())
        CHECK(capture.str().find("Adaptive minwalkers for next iteration = ") == std::string::npos);
    }
  }
}
} // namespace qmcplusplus

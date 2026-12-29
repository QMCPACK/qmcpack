//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2026 QMCPACK developers.
//////////////////////////////////////////////////////////////////////////////////////

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "Utilities/for_testing/Catch2Approx.h"

#include "type_traits/template_types.hpp"
#include "type_traits/ConvertToReal.h"

#include "QMCHamiltonians/HamiltonianFactory.h"
#include "QMCWaveFunctions/TWFFastDerivWrapper.h"
#include "QMCWaveFunctions/Fermion/MultiSlaterDetTableMethod.h"
#include <MinimalWaveFunctionPool.h>
#include "LongRange/EwaldHandler3D.h"
#include "QMCHamiltonians/CoulombPBCAB.h"
#include "QMCHamiltonians/ACStress.h"

#include "Particle/ParticleSet.h"
#include "Particle/DistanceTable.h"

#include "OhmmsData/Libxml2Doc.h"
#include "Utilities/RuntimeOptions.h"
#include "Utilities/RandomGenerator.h"

#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>

namespace qmcplusplus
{

/** Build the strained carbon test particlesets used by the ZVZB stress tests. */
void create_C_pbc_strained_particlesets(ParticleSet& elec, ParticleSet& ions)
{
  ions.setName("ion0");
  ions.create({2});
  ions.R[0] = {0.0, 0.0, 0.0};
  ions.R[1] = {1.68320741, 1.68995374, 1.68320741};

  SpeciesSet& ion_species              = ions.getSpeciesSet();
  int pIdx                             = ion_species.addSpecies("C");
  int pChargeIdx                       = ion_species.addAttribute("charge");
  int atomic_number_idx                = ion_species.addAttribute("atomic_number");
  ion_species(pChargeIdx, pIdx)        = 4;
  ion_species(atomic_number_idx, pIdx) = 6;

  elec.setName("e");
  elec.create({4, 4});

  elec.R[0] = {2.72492921, 2.52144024, 0.44105349};
  elec.R[1] = {3.38401004, 5.58872726, 3.38995410};
  elec.R[2] = {2.75148528, 1.55528232, 2.12699312};
  elec.R[3] = {0.67498584, 1.54704628, 1.11808223};
  elec.R[4] = {6.50921692, 5.93675975, 5.93981184};
  elec.R[5] = {2.87389015, 3.48275016, 1.03841721};
  elec.R[6] = {2.23066251, 0.66463443, 1.75609752};
  elec.R[7] = {1.90372709, 2.81801419, 1.87069193};

  SpeciesSet& tspecies       = elec.getSpeciesSet();
  int upIdx                  = tspecies.addSpecies("u");
  int dnIdx                  = tspecies.addSpecies("d");
  int chargeIdx              = tspecies.addAttribute("charge");
  int massIdx                = tspecies.addAttribute("mass");
  tspecies(chargeIdx, upIdx) = -1;
  tspecies(massIdx, upIdx)   = 1.0;
  tspecies(chargeIdx, dnIdx) = -1;
  tspecies(massIdx, dnIdx)   = 1.0;

  ions.resetGroups();
  elec.resetGroups();
  ions.createSK();
  elec.createSK();
  elec.addTable(elec);
  elec.addTable(ions);
  elec.update();
}

/** Small ownership-safe bundle for particles, wavefunction, and Hamiltonian. */
struct StressTestSystem
{
  using PSetMap = HamiltonianFactory::PSetMap;

  PSetMap particle_set_map;

  ParticleSet* ions_ptr = nullptr;
  ParticleSet* elec_ptr = nullptr;

  std::unique_ptr<TrialWaveFunction> psi_ptr;
  std::unique_ptr<QMCHamiltonian> ham_ptr;

  ParticleSet& ions() { return *ions_ptr; }
  ParticleSet& elec() { return *elec_ptr; }
  TrialWaveFunction& psi() { return *psi_ptr; }
  QMCHamiltonian& ham() { return *ham_ptr; }
};

/** Collection of the matrices needed for fast-derivative stress checks. */
struct StressMatrixBundle
{
  using ValueMatrix = SPOSet::ValueMatrix;

  std::vector<ValueMatrix> M;
  std::vector<ValueMatrix> M_gs;
  std::vector<ValueMatrix> Minv;

  std::vector<ValueMatrix> X_kin;
  std::vector<ValueMatrix> X_nlpp;

  std::vector<ValueMatrix> B_kin;
  std::vector<ValueMatrix> B_kin_gs;

  std::vector<ValueMatrix> B_nlpp;
  std::vector<ValueMatrix> B_nlpp_gs;

  std::vector<ValueMatrix> dM;
  std::vector<ValueMatrix> dM_gs;

  std::vector<ValueMatrix> dB_kin;
  std::vector<ValueMatrix> dB_kin_gs;

  std::vector<ValueMatrix> dB_nlpp;
  std::vector<ValueMatrix> dB_nlpp_gs;
};

/** Scalar contractions used to validate the matrix kernels. */
struct StressContractions
{
  QMCTraits::ValueType tr_Minv_Bkin;
  QMCTraits::ValueType tr_Minv_dM;
  QMCTraits::ValueType dBkin_minus_XdM;
  QMCTraits::ValueType tr_Minv_Bnlpp;
  QMCTraits::ValueType dBnlpp_minus_XdM;
};

/** Allocate per-group rectangular matrices [nptcl x norb]. */
inline std::vector<SPOSet::ValueMatrix> make_group_value_matrices(const TWFFastDerivWrapper& twf, const ParticleSet& P)
{
  std::vector<SPOSet::ValueMatrix> mats(twf.numGroups());
  for (int gid = 0; gid < twf.numGroups(); ++gid)
  {
    const int sid    = twf.getTWFGroupIndex(gid);
    const int first  = P.first(gid);
    const int last   = P.last(gid);
    const int nptcls = last - first;
    const int norbs  = twf.numOrbitals(sid);
    mats[sid].resize(nptcls, norbs);
    mats[sid] = 0.0;
  }
  return mats;
}

/** Allocate per-group square matrices [nptcl x nptcl]. */
inline std::vector<SPOSet::ValueMatrix> make_group_square_matrices(const TWFFastDerivWrapper& twf, const ParticleSet& P)
{
  std::vector<SPOSet::ValueMatrix> mats(twf.numGroups());
  for (int gid = 0; gid < twf.numGroups(); ++gid)
  {
    const int sid    = twf.getTWFGroupIndex(gid);
    const int first  = P.first(gid);
    const int last   = P.last(gid);
    const int nptcls = last - first;
    mats[sid].resize(nptcls, nptcls);
    mats[sid] = 0.0;
  }
  return mats;
}

/** Build a wavefunction + Hamiltonian test system from XML inputs. */
inline StressTestSystem build_stress_test_system(std::unique_ptr<ParticleSet>&& ions_uptr,
                                                 std::unique_ptr<ParticleSet>&& elec_uptr,
                                                 const std::string& wfn_xml_file,
                                                 const std::string& hamiltonian_xml,
                                                 Communicate& comm)
{
  StressTestSystem sys;

  // Move ownership into the particle pool map first
  sys.particle_set_map.emplace("e", std::move(elec_uptr));
  sys.particle_set_map.emplace("ion0", std::move(ions_uptr));

  // Recover stable pointers after transfer of ownership
  sys.elec_ptr = sys.particle_set_map.find("e")->second.get();
  sys.ions_ptr = sys.particle_set_map.find("ion0")->second.get();

  WaveFunctionFactory wff(sys.elec(), sys.particle_set_map, comm);

  Libxml2Document wfdoc;
  bool wfokay = wfdoc.parse(wfn_xml_file);
  REQUIRE(wfokay);

  RuntimeOptions runtime_options;
  OhmmsXPathObject wfnode("//wavefunction[@name='psi0']", wfdoc.getXPathContext());
  sys.psi_ptr = wff.buildTWF(wfnode[0], runtime_options);

  HamiltonianFactory hf("h0", sys.elec(), sys.particle_set_map, sys.psi(), comm);

  Libxml2Document hdoc;
  REQUIRE(hdoc.parseFromString(hamiltonian_xml));
  xmlNodePtr hroot = hdoc.getRoot();
  hf.put(hroot);
  sys.ham_ptr = hf.releaseHamiltonian();

  return sys;
}

/** Extract M, dM, B, dB, and GS slices for a chosen strain component. */
inline StressMatrixBundle extract_stress_matrices(ParticleSet& elec,
                                                  TrialWaveFunction& psi,
                                                  QMCHamiltonian& ham,
                                                  TWFFastDerivWrapper& twf,
                                                  int mu,
                                                  int nu,
                                                  int kinetic_index,
                                                  int nlpp_index)
{
  using ValueMatrix = TWFFastDerivWrapper::ValueMatrix;
  using GradMatrix  = TWFFastDerivWrapper::GradMatrix;

  StressMatrixBundle out;

  out.M    = make_group_value_matrices(twf, elec);
  out.M_gs = make_group_square_matrices(twf, elec);
  out.Minv = make_group_square_matrices(twf, elec);

  out.X_kin  = make_group_square_matrices(twf, elec);
  out.X_nlpp = make_group_square_matrices(twf, elec);

  out.B_kin    = make_group_value_matrices(twf, elec);
  out.B_kin_gs = make_group_square_matrices(twf, elec);

  out.B_nlpp    = make_group_value_matrices(twf, elec);
  out.B_nlpp_gs = make_group_square_matrices(twf, elec);

  out.dM    = make_group_value_matrices(twf, elec);
  out.dM_gs = make_group_square_matrices(twf, elec);

  out.dB_kin    = make_group_value_matrices(twf, elec);
  out.dB_kin_gs = make_group_square_matrices(twf, elec);

  out.dB_nlpp    = make_group_value_matrices(twf, elec);
  out.dB_nlpp_gs = make_group_square_matrices(twf, elec);

  // M and inverse
  twf.getM(elec, out.M);
  twf.getGSMatrices(out.M, out.M_gs);
  twf.invertMatrices(out.M_gs, out.Minv);

  // B matrices
  ham.getComponent(kinetic_index)->evaluateOneBodyOpMatrix(elec, twf, out.B_kin);
  ham.getComponent(nlpp_index)->evaluateOneBodyOpMatrix(elec, twf, out.B_nlpp);

  twf.getGSMatrices(out.B_kin, out.B_kin_gs);
  twf.getGSMatrices(out.B_nlpp, out.B_nlpp_gs);

  // X matrices
  twf.buildX(out.Minv, out.B_kin_gs, out.X_kin);
  twf.buildX(out.Minv, out.B_nlpp_gs, out.X_nlpp);

  // dM
  std::vector<GradMatrix> dgrad_dummy(twf.numGroups());
  std::vector<ValueMatrix> dlapl_dummy = make_group_value_matrices(twf, elec);

  for (int gid = 0; gid < twf.numGroups(); ++gid)
  {
    const int sid    = twf.getTWFGroupIndex(gid);
    const int first  = elec.first(gid);
    const int last   = elec.last(gid);
    const int nptcls = last - first;
    const int norbs  = twf.numOrbitals(sid);

    dgrad_dummy[sid].resize(nptcls, norbs);
    dgrad_dummy[sid] = 0.0;
    dlapl_dummy[sid] = 0.0;
  }

  twf.getStrainGradM(elec, mu, nu, out.dM, dgrad_dummy, dlapl_dummy);
  twf.getGSMatrices(out.dM, out.dM_gs);

  // dB matrices
  ham.getComponent(kinetic_index)->evaluateOneBodyOpMatrixStrainDeriv(elec, twf, mu, nu, out.dB_kin);
  ham.getComponent(nlpp_index)->evaluateOneBodyOpMatrixStrainDeriv(elec, twf, mu, nu, out.dB_nlpp);

  twf.getGSMatrices(out.dB_kin, out.dB_kin_gs);
  twf.getGSMatrices(out.dB_nlpp, out.dB_nlpp_gs);

  return out;
}

/** Compute the scalar contractions used in the fast derivative estimator. */
inline StressContractions compute_stress_contractions(TWFFastDerivWrapper& twf, const StressMatrixBundle& mats)
{
  StressContractions out;
  out.tr_Minv_Bkin     = twf.trAB(mats.Minv, mats.B_kin_gs);
  out.tr_Minv_dM       = twf.trAB(mats.Minv, mats.dM_gs);
  out.dBkin_minus_XdM  = twf.computeGSDerivative(mats.Minv, mats.X_kin, mats.dM_gs, mats.dB_kin_gs);
  out.tr_Minv_Bnlpp    = twf.trAB(mats.Minv, mats.B_nlpp_gs);
  out.dBnlpp_minus_XdM = twf.computeGSDerivative(mats.Minv, mats.X_nlpp, mats.dM_gs, mats.dB_nlpp_gs);
  return out;
}
inline void print_group_value_matrices(const std::string& label, const std::vector<SPOSet::ValueMatrix>& mats)
{
  app_log() << label << "\n";
  for (size_t g = 0; g < mats.size(); ++g)
  {
    app_log() << "group " << g << ":\n";
    app_log() << mats[g] << "\n";
  }
  app_log() << std::endl;
}
inline void check_matrix_element(const std::vector<SPOSet::ValueMatrix>& mats,
                                 int group,
                                 int row,
                                 int col,
                                 const QMCTraits::ValueType& ref,
                                 double tol = 1e-7)
{
  REQUIRE(group < static_cast<int>(mats.size()));
  REQUIRE(row < mats[group].rows());
  REQUIRE(col < mats[group].cols());
#if defined(MIXED_PRECISION)
  // Mixed precision evaluates the orbital derivatives in single precision. The largest relative
  // deviation from the double precision reference observed was 1.7e-4 (Clang, 20 Ry orbitals);
  // the tolerance is 10x that.
  tol = std::max(tol, 2e-3);
#endif
#if defined(QMC_COMPLEX)
  CHECK(mats[group](row, col) == ComplexApprox(ref).epsilon(tol));
#else
  CHECK(mats[group](row, col) == Approx(ref).epsilon(tol));
#endif
}

/** Print contractions in a copy/paste-friendly form while gathering reference values. */
inline void print_stress_contractions(const std::string& label, int mu, int nu, const StressContractions& c)
{
  app_log() << label << "  mu=" << mu << "  nu=" << nu << "\n";
  app_log() << "  tr(Minv B_kin)         = " << c.tr_Minv_Bkin << "\n";
  app_log() << "  tr(Minv dM)            = " << c.tr_Minv_dM << "\n";
  app_log() << "  dBkin - XdM            = " << c.dBkin_minus_XdM << "\n";
  app_log() << "  tr(Minv B_nlpp)        = " << c.tr_Minv_Bnlpp << "\n";
  app_log() << "  dBnlpp - XdM           = " << c.dBnlpp_minus_XdM << "\n";
  app_log() << std::endl;
}

//Ray:  So there's a lot of data to check.  Every strain has a dB_kin and dB_nlpp matrix for
//each spin channel and for jastrows & no-jastrow systems.  I didn't feel like checking them all,
//so here's the testing philosophy, which appeals to conspiracy.
//
//1.) The Tr(Minv*dB - XdM) quantities should equal the finite difference strain derivatives of
//    whatever the matrix refers to.  I checked local kinetic and NLPP derivatives with nexus
//    and confirmed that all the diagonals matched.
//2.) I verified that all off-diagonal strain derivatives matched (actually, with the NLPP,
//    0.5*(dO/de_i_j+dO/de_j_i) matches to finite-difference precision.
//3.) I checked e_0_1, e_1_0 to provide a concrete finite difference check within this test.
//4.) On the basis of this, I assume that the current state of the code is correct,
//    and so the remainder of the checks are to catch changes from state of the current implementation.
//    I spot check the e_1_2 element and intermittent
//    entries from all the dB matrices at e_0_0, e_1_1, e_2_2, e_0_1, e_1_0, e_1_2.  If
//    there's a breaking change that is not caught by this unit test, then they deserve a medal for
//    breaking the code in such a heroically subtle way.
//5.) The orbitals were later regenerated at a 20 Ry plane-wave cutoff to reduce the size of the test
//    data (inputs in the dft-inputs directories of tests/solids/diamondC_1x1x1_pp_strained_cplx and
//    tests/solids/diamondC_1x1x1_pp_strained_gamma, the latter for the real build), and every reference
//    value below was regenerated.  The values marked as validated were re-checked against central finite
//    differences of Tr(Minv*B) on strained copies of the system, with and without Jastrow: all kinetic
//    components, and for the NLPP the diagonals and 0.5*(dO/de_i_j+dO/de_j_i), as in 2.).
//
#if defined(QMC_COMPLEX)
TEST_CASE("ZVZB stress matrix", "[hamiltonian]")
{
  Communicate& c(*OHMMS::Controller);

  // Force a fresh Ewald breakup for this test's lattice; crucial if not first test.
  LRCoulombSingleton::CoulombHandler      = nullptr;
  LRCoulombSingleton::CoulombDerivHandler = nullptr;
  LRCoulombSingleton::this_lr_type        = LRCoulombSingleton::EWALD;

  Lattice lattice;
  lattice.BoxBConds[0]  = 1;
  lattice.BoxBConds[1]  = 1;
  lattice.BoxBConds[2]  = 1;
  lattice.R             = {3.37653431, 3.37653431, -0.00674632, -0.00674632, 3.37653431,
                           3.37653431, 3.36304166, 0.00674632,  3.36304166};
  lattice.LR_dim_cutoff = 30;
  lattice.reset();

  const SimulationCell simulation_cell(lattice);

  const char* hamiltonian_xml = "<hamiltonian name=\"h0\" pbc=\"yes\" type=\"generic\" target=\"e\"> \
         <pairpot type=\"coulomb\" name=\"ElecElec\" source=\"e\" target=\"e\"/> \
         <pairpot type=\"coulomb\" name=\"IonIon\" source=\"ion0\" target=\"ion0\"/> \
         <pairpot name=\"PseudoPot\" type=\"pseudo\" source=\"ion0\" wavefunction=\"psi0\" format=\"xml\" algorithm=\"batched\"> \
           <pseudo elementType=\"C\" href=\"C.ccECP.xml\"/> \
         </pairpot> \
       </hamiltonian>";

  constexpr int KINETIC     = 0;
  constexpr int NONLOCALECP = 2;

  SECTION("no jastrow")
  {
    auto ions_ptr = std::make_unique<ParticleSet>(simulation_cell);
    auto elec_ptr = std::make_unique<ParticleSet>(simulation_cell);
    create_C_pbc_strained_particlesets(*elec_ptr, *ions_ptr);

    auto sys = build_stress_test_system(std::move(ions_ptr), std::move(elec_ptr), "qmc_strained.noj.wfj.xml",
                                        hamiltonian_xml, c);

    TWFFastDerivWrapper twf;
    sys.psi().initializeTWFFastDerivWrapper(sys.elec(), twf);

    SECTION("mu=0 nu=0")
    {
      const int mu = 0;
      const int nu = 0;

      auto mats         = extract_stress_matrices(sys.elec(), sys.psi(), sys.ham(), twf, mu, nu, KINETIC, NONLOCALECP);
      auto contractions = compute_stress_contractions(twf, mats);
      print_stress_contractions("no-jastrow", mu, nu, contractions);

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(10.6370242));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(6.2164761e-08));

      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);

      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(-11.0873464)); //validated against finite difference
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(-2.256354116e-08));

      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.00127209966));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(-3.2158987e-10));

      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(-0.01240134775)); //validated against finite difference
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(2.467821461e-11));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(-0.3253704634, 1.498339907));
      check_matrix_element(mats.dB_kin, 0, 0, 1, QMCTraits::ValueType(-0.2903069386, -0.5059861906));
      check_matrix_element(mats.dB_kin, 0, 3, 3, QMCTraits::ValueType(-2.120235326, 2.144902828));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(-0.05979656017, 0.2753654778));
      check_matrix_element(mats.dB_kin, 1, 1, 3, QMCTraits::ValueType(2.845802024, -2.878910841));
      check_matrix_element(mats.dB_kin, 1, 3, 1, QMCTraits::ValueType(0.7528864992, 1.312232828));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(-0.002533089403, 0.01166495171));
      check_matrix_element(mats.dB_nlpp, 0, 0, 1, QMCTraits::ValueType(0.003087944818, 0.005382090665));
      check_matrix_element(mats.dB_nlpp, 0, 2, 1, QMCTraits::ValueType(-0.008401571827, -0.01464340318));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(-0.0002690540207, 0.001239001695));
      check_matrix_element(mats.dB_nlpp, 1, 1, 1, QMCTraits::ValueType(0.00181306516, 0.003160056836));
      check_matrix_element(mats.dB_nlpp, 1, 2, 1, QMCTraits::ValueType(-0.002161973984, -0.003768182553));
    }

    SECTION("mu=0 nu=1")
    {
      const int mu = 0;
      const int nu = 1;

      auto mats         = extract_stress_matrices(sys.elec(), sys.psi(), sys.ham(), twf, mu, nu, KINETIC, NONLOCALECP);
      auto contractions = compute_stress_contractions(twf, mats);
      print_stress_contractions("no-jastrow", mu, nu, contractions);

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(10.6370242));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(6.2164761e-08));

      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);

      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(0.8122542785)); //validated against finite difference
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(-4.005312318e-07));

      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.00127209966));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(-3.2158987e-10));

      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(0.01979251557)); //validated against finite difference
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(3.98320356e-11));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(-0.1922223807, 0.8851897831));
      check_matrix_element(mats.dB_kin, 0, 0, 2, QMCTraits::ValueType(0.8267102599, -1.368295764));
      check_matrix_element(mats.dB_kin, 0, 3, 2, QMCTraits::ValueType(1.350477502, -2.235186677));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(-0.1264311631, 0.5822192107));
      check_matrix_element(mats.dB_kin, 1, 1, 2, QMCTraits::ValueType(-0.5503381346, 0.9108693988));
      check_matrix_element(mats.dB_kin, 1, 3, 3, QMCTraits::ValueType(1.521543408, -1.539245348));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(-0.003342346585, 0.0153916051));
      check_matrix_element(mats.dB_nlpp, 0, 0, 2, QMCTraits::ValueType(0.002524598816, -0.004178484413));
      check_matrix_element(mats.dB_nlpp, 0, 3, 0, QMCTraits::ValueType(-0.0008401675278, 0.00386899668));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(-0.001092100261, 0.005029154134));
      check_matrix_element(mats.dB_nlpp, 1, 1, 2, QMCTraits::ValueType(0.002517423231, -0.004166609411));
      check_matrix_element(mats.dB_nlpp, 1, 2, 0, QMCTraits::ValueType(0.003423326508, -0.01576452027));
    }

    SECTION("mu=1 nu=0")
    {
      const int mu = 1;
      const int nu = 0;

      auto mats         = extract_stress_matrices(sys.elec(), sys.psi(), sys.ham(), twf, mu, nu, KINETIC, NONLOCALECP);
      auto contractions = compute_stress_contractions(twf, mats);
      print_stress_contractions("no-jastrow", mu, nu, contractions);

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(10.6370242));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(6.2164761e-08));
      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(0.8122542785)); //validated against finite difference
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(-4.005312318e-07));
      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.00127209966));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(-3.2158987e-10));
      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(0.001060085833)); //validated against finite difference
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(9.245415278e-10));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(-0.1922223807, 0.8851897831));
      check_matrix_element(mats.dB_kin, 0, 0, 2, QMCTraits::ValueType(0.8267102599, -1.368295764));
      check_matrix_element(mats.dB_kin, 0, 3, 2, QMCTraits::ValueType(1.350477502, -2.235186677));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(-0.1264311631, 0.5822192107));
      check_matrix_element(mats.dB_kin, 1, 1, 2, QMCTraits::ValueType(-0.5503381346, 0.9108693988));
      check_matrix_element(mats.dB_kin, 1, 3, 3, QMCTraits::ValueType(1.521543408, -1.539245348));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(-0.003322967753, 0.01530236495));
      check_matrix_element(mats.dB_nlpp, 0, 0, 2, QMCTraits::ValueType(-0.002654104374, 0.004392832665));
      check_matrix_element(mats.dB_nlpp, 0, 3, 0, QMCTraits::ValueType(-0.0008315029984, 0.003829096042));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(-0.001062653205, 0.004893549471));
      check_matrix_element(mats.dB_nlpp, 1, 1, 2, QMCTraits::ValueType(-0.002661279113, 0.004404706265));
      check_matrix_element(mats.dB_nlpp, 1, 2, 0, QMCTraits::ValueType(0.003431991037, -0.01580442091));
    }

    SECTION("mu=1 nu=1")
    {
      const int mu = 1;
      const int nu = 1;

      auto mats         = extract_stress_matrices(sys.elec(), sys.psi(), sys.ham(), twf, mu, nu, KINETIC, NONLOCALECP);
      auto contractions = compute_stress_contractions(twf, mats);
      print_stress_contractions("no-jastrow", mu, nu, contractions);

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(10.6370242));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(6.2164761e-08));
      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(-5.70416105)); //validated against finite difference
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(-5.829139481e-07));
      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.00127209966));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(-3.2158987e-10));
      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(0.009640226517)); //validated against finite difference
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(3.454266456e-09));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(-0.3822897206, 1.760455647));
      check_matrix_element(mats.dB_kin, 0, 0, 2, QMCTraits::ValueType(-2.059601722, 3.408864901));
      check_matrix_element(mats.dB_kin, 0, 3, 1, QMCTraits::ValueType(-0.5109445072, -0.8905434119));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(-0.3361686654, 1.54806657));
      check_matrix_element(mats.dB_kin, 1, 1, 3, QMCTraits::ValueType(1.715845856, -1.735808389));
      check_matrix_element(mats.dB_kin, 1, 3, 2, QMCTraits::ValueType(-1.349090184, 2.232892265));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(-0.004381777369, 0.02017821467));
      check_matrix_element(mats.dB_nlpp, 0, 1, 1, QMCTraits::ValueType(-0.009983551122, -0.01740069205));
      check_matrix_element(mats.dB_nlpp, 0, 3, 0, QMCTraits::ValueType(-8.585885209e-05, 0.0003953825158));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(-0.004056810578, 0.01868173297));
      //check_matrix_element(mats.dB_nlpp, 1, 1, 2, QMCTraits::ValueType(-0.00004590211803,-0.0007665468298));
      check_matrix_element(mats.dB_nlpp, 1, 3, 1, QMCTraits::ValueType(-0.009366861639, -0.01632584174));
    }

    SECTION("mu=2 nu=2")
    {
      const int mu = 2;
      const int nu = 2;

      auto mats         = extract_stress_matrices(sys.elec(), sys.psi(), sys.ham(), twf, mu, nu, KINETIC, NONLOCALECP);
      auto contractions = compute_stress_contractions(twf, mats);
      print_stress_contractions("no-jastrow", mu, nu, contractions);

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(10.6370242));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(6.2164761e-08));
      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(-4.482540936)); //validated against finite difference
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(4.811479687e-07));
      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.00127209966));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(-3.2158987e-10));
      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(0.02954119566)); //validated against finite difference
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(3.291122834e-09));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(-0.05718341742, 0.2633300361));
      check_matrix_element(mats.dB_kin, 0, 0, 2, QMCTraits::ValueType(-1.016820901, 1.682950016));
      check_matrix_element(mats.dB_kin, 0, 3, 3, QMCTraits::ValueType(1.239074179, -1.253489677));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(-0.3429118922, 1.579120372));
      check_matrix_element(mats.dB_kin, 1, 1, 2, QMCTraits::ValueType(-1.2357556, 2.045310255));
      check_matrix_element(mats.dB_kin, 1, 3, 2, QMCTraits::ValueType(-0.8424280007, 1.394309354));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(-0.001173686849, 0.005404862737));
      check_matrix_element(mats.dB_nlpp, 0, 1, 1, QMCTraits::ValueType(6.587602906e-05, 0.00011481766));
      check_matrix_element(mats.dB_nlpp, 0, 3, 0, QMCTraits::ValueType(-0.001891977521, 0.008712612708));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(-0.003762688962, 0.01732729417));
      check_matrix_element(mats.dB_nlpp, 1, 1, 2, QMCTraits::ValueType(-4.116461958e-05, 6.813422791e-05));
      check_matrix_element(mats.dB_nlpp, 1, 3, 0, QMCTraits::ValueType(-0.0001741499168, 0.0008019654554));
    }

    SECTION("mu=1 nu=2")
    {
      const int mu = 1;
      const int nu = 2;

      auto mats         = extract_stress_matrices(sys.elec(), sys.psi(), sys.ham(), twf, mu, nu, KINETIC, NONLOCALECP);
      auto contractions = compute_stress_contractions(twf, mats);
      print_stress_contractions("no-jastrow", mu, nu, contractions);

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(10.6370242));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(6.2164761e-08));
      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(-0.1523472953));
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(-3.178325033e-07));
      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.00127209966));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(-3.2158987e-10));
      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(-0.0002482491287));
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(1.089355921e-09));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(-0.1323204907, 0.6093394076));
      check_matrix_element(mats.dB_kin, 0, 0, 2, QMCTraits::ValueType(0.4461794136, -0.7384758056));
      check_matrix_element(mats.dB_kin, 0, 3, 2, QMCTraits::ValueType(0.7988858625, -1.322242612));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(-0.1495345425, 0.6886113509));
      check_matrix_element(mats.dB_kin, 1, 1, 2, QMCTraits::ValueType(1.292043194, -2.138471959));
      check_matrix_element(mats.dB_kin, 1, 3, 3, QMCTraits::ValueType(-1.5548501, 1.572939625));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(0.002571589982, -0.0118422478));
      check_matrix_element(mats.dB_nlpp, 0, 1, 1, QMCTraits::ValueType(-0.0009252580328, -0.001612665729));
      check_matrix_element(mats.dB_nlpp, 0, 3, 0, QMCTraits::ValueType(-0.0004521275467, 0.002082060452));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(-0.003904169789, 0.01797881898));
      check_matrix_element(mats.dB_nlpp, 1, 1, 2, QMCTraits::ValueType(-0.0009593843474, 0.001587885683));
      check_matrix_element(mats.dB_nlpp, 1, 3, 1, QMCTraits::ValueType(-0.00159849652, -0.002786077438));
    }
  }

  SECTION("jastrow")
  {
    auto ions_ptr = std::make_unique<ParticleSet>(simulation_cell);
    auto elec_ptr = std::make_unique<ParticleSet>(simulation_cell);
    create_C_pbc_strained_particlesets(*elec_ptr, *ions_ptr);

    auto sys =
        build_stress_test_system(std::move(ions_ptr), std::move(elec_ptr), "qmc_strained.wfj.xml", hamiltonian_xml, c);

    TWFFastDerivWrapper twf;
    sys.psi().initializeTWFFastDerivWrapper(sys.elec(), twf);

    SECTION("mu=0 nu=0")
    {
      const int mu = 0;
      const int nu = 0;

      auto mats         = extract_stress_matrices(sys.elec(), sys.psi(), sys.ham(), twf, mu, nu, KINETIC, NONLOCALECP);
      auto contractions = compute_stress_contractions(twf, mats);
      print_stress_contractions("jastrow", mu, nu, contractions);

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(11.51336745));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(7.946542684e-08));

      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);

      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(-9.732354985)); //validated against finite difference
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(1.018561734e-07));

      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.00158968014));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(-3.683819458e-10));

      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(-0.01002455121)); //validated against finite difference
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(6.306204362e-11));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(-0.4771356928, 2.197223168));
      check_matrix_element(mats.dB_kin, 0, 0, 1, QMCTraits::ValueType(-0.3680339334, -0.6414593896));
      check_matrix_element(mats.dB_kin, 0, 3, 3, QMCTraits::ValueType(-2.397701585, 2.425597205));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(-0.0433609308, 0.1996789074));
      check_matrix_element(mats.dB_kin, 1, 1, 3, QMCTraits::ValueType(2.191343057, -2.216837743));
      check_matrix_element(mats.dB_kin, 1, 3, 2, QMCTraits::ValueType(-1.107937662, 1.833756639));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(-0.002684210934, 0.01236087084));
      check_matrix_element(mats.dB_nlpp, 0, 0, 1, QMCTraits::ValueType(0.003677181885, 0.006409093235));
      check_matrix_element(mats.dB_nlpp, 0, 3, 3, QMCTraits::ValueType(-0.001292402248, 0.001307438658));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(-0.0002639384373, 0.001215444261));
      check_matrix_element(mats.dB_nlpp, 1, 1, 1, QMCTraits::ValueType(0.002030528305, 0.003539081211));
      check_matrix_element(mats.dB_nlpp, 1, 2, 1, QMCTraits::ValueType(-0.001997579304, -0.003481653128));
    }

    SECTION("mu=0 nu=1")
    {
      const int mu = 0;
      const int nu = 1;

      auto mats         = extract_stress_matrices(sys.elec(), sys.psi(), sys.ham(), twf, mu, nu, KINETIC, NONLOCALECP);
      auto contractions = compute_stress_contractions(twf, mats);
      print_stress_contractions("jastrow", mu, nu, contractions);

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(11.51336745));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(7.946542684e-08));

      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);

      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(0.3255142074)); //validated against finite difference
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(-3.331953371e-07));

      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.00158968014));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(-3.683819458e-10));

      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(0.02202237357)); //validated against finite difference
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(9.904024309e-11));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(-0.4768127438, 2.195736733));
      check_matrix_element(mats.dB_kin, 0, 0, 2, QMCTraits::ValueType(0.2639155472, -0.4368092219));
      check_matrix_element(mats.dB_kin, 0, 3, 2, QMCTraits::ValueType(1.484616183, -2.457200906));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(-0.2767411137, 1.274401021));
      check_matrix_element(mats.dB_kin, 1, 1, 3, QMCTraits::ValueType(-1.151484862, 1.1648815));
      check_matrix_element(mats.dB_kin, 1, 3, 3, QMCTraits::ValueType(1.377377348, -1.393402031));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(-0.003505253538, 0.01614179654));
      check_matrix_element(mats.dB_nlpp, 0, 0, 2, QMCTraits::ValueType(0.003143849361, -0.00520341126));
      check_matrix_element(mats.dB_nlpp, 0, 3, 3, QMCTraits::ValueType(-0.0009429772827, 0.0009539481902));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(-0.001018018027, 0.004688003404));
      check_matrix_element(mats.dB_nlpp, 1, 1, 2, QMCTraits::ValueType(0.002601518264, -0.004305795898));
      check_matrix_element(mats.dB_nlpp, 1, 3, 3, QMCTraits::ValueType(-0.001286324958, 0.001301290485));
    }

    SECTION("mu=1 nu=0")
    {
      const int mu = 1;
      const int nu = 0;

      auto mats         = extract_stress_matrices(sys.elec(), sys.psi(), sys.ham(), twf, mu, nu, KINETIC, NONLOCALECP);
      auto contractions = compute_stress_contractions(twf, mats);
      print_stress_contractions("jastrow", mu, nu, contractions);

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(11.51336745));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(7.946542684e-08));
      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(0.3255142074)); //validated against finite difference
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(-3.331953369e-07));
      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.00158968014));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(-3.683819458e-10));
      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(0.0008059442377)); //validated against finite difference
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(8.36323303e-10));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(-0.4768127438, 2.195736733));
      check_matrix_element(mats.dB_kin, 0, 0, 2, QMCTraits::ValueType(0.2639155472, -0.4368092219));
      check_matrix_element(mats.dB_kin, 0, 3, 2, QMCTraits::ValueType(1.484616183, -2.457200906));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(-0.2767411137, 1.274401021));
      check_matrix_element(mats.dB_kin, 1, 1, 3, QMCTraits::ValueType(-1.151484862, 1.1648815));
      check_matrix_element(mats.dB_kin, 1, 3, 3, QMCTraits::ValueType(1.377377348, -1.393402031));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(-0.003498448648, 0.01611045964));
      check_matrix_element(mats.dB_nlpp, 0, 0, 2, QMCTraits::ValueType(-0.002655797314, 0.004395634814));
      check_matrix_element(mats.dB_nlpp, 0, 3, 0, QMCTraits::ValueType(-0.0006620541177, 0.003048778985));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(-0.00104773102, 0.004824832234));
      check_matrix_element(mats.dB_nlpp, 1, 1, 2, QMCTraits::ValueType(-0.002761062677, 0.004569858957));
      check_matrix_element(mats.dB_nlpp, 1, 2, 0, QMCTraits::ValueType(0.003039466293, -0.01399683291));
    }

    SECTION("mu=1 nu=1")
    {
      const int mu = 1;
      const int nu = 1;

      auto mats         = extract_stress_matrices(sys.elec(), sys.psi(), sys.ham(), twf, mu, nu, KINETIC, NONLOCALECP);
      auto contractions = compute_stress_contractions(twf, mats);
      print_stress_contractions("jastrow", mu, nu, contractions);

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(11.51336745));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(7.946542684e-08));
      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(-4.932260182)); //validated against finite difference
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(-4.284754076e-07));
      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.00158968014));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(-3.683819458e-10));
      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(0.006780869751)); //validated against finite difference
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(3.885715544e-09));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(-0.5099802944, 2.348474463));
      check_matrix_element(mats.dB_kin, 0, 0, 2, QMCTraits::ValueType(-2.354509458, 3.896969405));
      check_matrix_element(mats.dB_kin, 0, 3, 1, QMCTraits::ValueType(0.5349183717, 0.93232874));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(-0.2703220118, 1.244840793));
      check_matrix_element(mats.dB_kin, 1, 1, 2, QMCTraits::ValueType(-0.2507410391, 0.4150039382));
      check_matrix_element(mats.dB_kin, 1, 3, 2, QMCTraits::ValueType(-1.921918753, 3.180985628));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(-0.004638321037, 0.02135960589));
      check_matrix_element(mats.dB_nlpp, 0, 1, 1, QMCTraits::ValueType(-0.01166320808, -0.0203282268));
      check_matrix_element(mats.dB_nlpp, 0, 3, 0, QMCTraits::ValueType(-5.164860825e-05, 0.0002378433396));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(-0.003986832972, 0.01835948406));
      check_matrix_element(mats.dB_nlpp, 1, 1, 2, QMCTraits::ValueType(8.069115395e-05, -0.0001335527548));
      check_matrix_element(mats.dB_nlpp, 1, 3, 1, QMCTraits::ValueType(-0.008311288223, -0.01448604471));
    }

    SECTION("mu=2 nu=2")
    {
      const int mu = 2;
      const int nu = 2;

      auto mats         = extract_stress_matrices(sys.elec(), sys.psi(), sys.ham(), twf, mu, nu, KINETIC, NONLOCALECP);
      auto contractions = compute_stress_contractions(twf, mats);
      print_stress_contractions("jastrow", mu, nu, contractions);

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(11.51336745));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(7.946542684e-08));
      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(-3.521952053)); //validated against finite difference
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(4.562255593e-07));
      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.00158968014));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(-3.683819458e-10));
      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(0.03699894827)); //validated against finite difference
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(3.824236592e-09));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(0.1303478032, -0.6002567855));
      check_matrix_element(mats.dB_kin, 0, 0, 2, QMCTraits::ValueType(-0.7264137606, 1.202294603));
      check_matrix_element(mats.dB_kin, 0, 3, 3, QMCTraits::ValueType(0.6602476356, -0.667928941));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(-0.3698192785, 1.703029576));
      check_matrix_element(mats.dB_kin, 1, 1, 2, QMCTraits::ValueType(-1.571381877, 2.600808405));
      check_matrix_element(mats.dB_kin, 1, 3, 2, QMCTraits::ValueType(-0.5912858, 0.9786416522));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(-0.001313303362, 0.006047800926));
      check_matrix_element(mats.dB_nlpp, 0, 1, 1, QMCTraits::ValueType(2.771796528e-05, 4.831058768e-05));
      check_matrix_element(mats.dB_nlpp, 0, 3, 0, QMCTraits::ValueType(-0.001485814939, 0.00684222205));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(-0.00382991515, 0.0176368728));
      check_matrix_element(mats.dB_nlpp, 1, 1, 2, QMCTraits::ValueType(0.0009717665297, -0.001608376907));
      check_matrix_element(mats.dB_nlpp, 1, 3, 0, QMCTraits::ValueType(-0.0001782335642, 0.000820770788));
    }

    SECTION("mu=1 nu=2")
    {
      const int mu = 1;
      const int nu = 2;

      auto mats         = extract_stress_matrices(sys.elec(), sys.psi(), sys.ham(), twf, mu, nu, KINETIC, NONLOCALECP);
      auto contractions = compute_stress_contractions(twf, mats);
      print_stress_contractions("jastrow", mu, nu, contractions);

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(11.51336745));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(7.946542684e-08));
      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(0.5208038084));
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(-2.294208183e-07));
      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.00158968014));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(-3.683819458e-10));
      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(0.00310676143));
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(1.484922945e-09));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(0.1686852017, -0.7768007115));
      check_matrix_element(mats.dB_kin, 0, 0, 2, QMCTraits::ValueType(1.035037515, -1.713100044));
      check_matrix_element(mats.dB_kin, 0, 3, 2, QMCTraits::ValueType(0.5926912938, -0.9809682267));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(-0.3434605772, 1.58164657));
      check_matrix_element(mats.dB_kin, 1, 1, 2, QMCTraits::ValueType(1.290376652, -2.135713594));
      check_matrix_element(mats.dB_kin, 1, 3, 3, QMCTraits::ValueType(-1.628251579, 1.647195061));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(0.002707341792, -0.01246738891));
      check_matrix_element(mats.dB_nlpp, 0, 1, 1, QMCTraits::ValueType(-0.001087959812, -0.001896244541));
      check_matrix_element(mats.dB_nlpp, 0, 3, 0, QMCTraits::ValueType(-0.0003639920963, 0.001676194228));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(-0.003889902838, 0.01791311924));
      check_matrix_element(mats.dB_nlpp, 1, 1, 2, QMCTraits::ValueType(-0.0008704577617, 0.001440702499));
      check_matrix_element(mats.dB_nlpp, 1, 3, 1, QMCTraits::ValueType(-0.00141092958, -0.002459160239));
    }
  }

  // Don't leak this test's Ewald breakup into whatever test runs next.
  LRCoulombSingleton::CoulombHandler      = nullptr;
  LRCoulombSingleton::CoulombDerivHandler = nullptr;
}

/** Golden test for the full fast strain-derivative driver QMCHamiltonian::evaluateStrainDerivsFast.
 *
 *  The "ZVZB stress matrix" test above checks the individual dB / dM matrix kernels for one (mu,nu)
 *  at a time.  This test pins the end-to-end driver output (the d/de <H> operator derivative tensor
 *  and the d/de log(Psi) tensor, all 9 components) at fixed electron/ion positions, so that
 *  restructuring of the strain kernels can be checked against the pre-refactor values.
 *
 *  Set ZVZB_PRINT_GOLDEN=1 in the environment to print the tensors at full precision.
 */
#endif // QMC_COMPLEX

#if !defined(QMC_COMPLEX)
namespace
{
/** Reference values of the real build, which reads the orbitals of the Gamma point (tests/solids/diamondC_1x1x1_pp_strained_gamma).
 *  At Gamma every band is real up to a phase; a real build keeps the real part of the stored coefficients, which is
 *  the orbital times the cosine of that phase (a constant, so the determinant is unchanged).
 *  One entry per strain component (mu,nu); the matrix elements are those of kin_elements/nlpp_elements.
 *  The kinetic and nonlocal contractions were checked against central finite differences of Tr(Minv*B)
 *  on strained copies of the system (all components of the kinetic part, diagonals and 0.5*(d_mn+d_nm) of
 *  the nonlocal part), and the kinetic part against an independent plane-wave evaluation.
 */
struct RealStressReference
{
  int mu, nu;
  double tr_Minv_Bkin, dBkin_minus_XdM, tr_Minv_Bnlpp, dBnlpp_minus_XdM;
  double dB_kin[6];
  double dB_nlpp[6];
};
// {group, row, column}
constexpr int kin_elements[6][3]  = {{0, 0, 0}, {0, 0, 1}, {0, 3, 3}, {1, 0, 0}, {1, 1, 3}, {1, 3, 1}};
constexpr int nlpp_elements[6][3] = {{0, 0, 0}, {0, 0, 1}, {0, 2, 1}, {1, 0, 0}, {1, 1, 1}, {1, 2, 1}};
// clang-format off
const RealStressReference noj_references[6] = {
    {0, 0, 12.03809048, -6.546014098, 0.002801915002, -0.02145897214, {0.2619148735, 4.117458755, 1.659721795, 0.00284190543, -1.435735627, 1.217951685}, {0.008068074009, -7.542229714e-05, -0.0001742760626, 0.0009414128372, -5.170460989e-05, -5.819558845e-05}},
    {0, 1, 12.03809048, 1.025065918, 0.002801915002, 0.0225749783, {0.2322022473, -1.518296862, -1.365346751, 0.3272391271, -0.03441635501, 2.287204719}, {0.01061170583, 0.003042305794, -0.0009639867832, 0.003522622549, 0.003126529588, -0.0009064026333}},
    {1, 0, 12.03809048, 1.025065918, 0.002801915002, -0.02044146603, {0.2322022473, -1.518296862, -1.365346751, 0.3272391271, -0.03441635501, 2.287204719}, {0.01059891384, -0.00238330943, 0.001816393207, 0.003489791882, -0.002299084729, 0.001873977693}},
    {1, 1, 12.03809048, -0.7254092065, 0.002801915002, 0.01303380082, {0.522701206, 0.06974072985, 2.199631521, 0.5562515941, 0.7686657201, -0.05492938599}, {0.01390168672, -0.0001323896565, -3.402931537e-05, 0.01287876621, -3.308379756e-05, -0.0001765442053}},
    {2, 2, 12.03809048, -16.80475765, 0.002801915002, -0.05056037353, {0.07992224833, 3.538173117, 3.569484014, 0.5285182754, 3.812203857, -0.8807034693}, {0.003805395444, -3.921671789e-05, -3.872296058e-05, 0.01195497693, -0.0001622402412, -1.228856148e-05}},
    {1, 2, 12.03809048, -3.323736, 0.002801915002, -0.02106184215, {-0.08274853676, 0.9497148374, -1.022395369, 0.3834983032, -1.522867885, -2.345492964}, {-0.00726822866, 0.002208383671, -0.001689259428, 0.01243587398, 0.002140249858, -0.001687194567}}};
const RealStressReference j_references[6] = {
    {0, 0, 12.84149103, -7.213876629, 0.003322172254, -0.02080431476, {0.614402901, 4.934116294, 2.25978244, -0.03452614019, -1.643111833, 1.350816394}, {0.008739122145, -0.0006157117239, -0.001341127782, 0.0009367437815, -0.0002610487292, -0.0004685621253}},
    {0, 1, 12.84149103, -0.5656636527, 0.003322172254, 0.02180589411, {0.9082477984, 0.3652002599, -2.162432402, 0.6911165911, -0.2633694311, 2.07129011}, {0.01139846879, 0.002500993681, -0.0007507917791, 0.003403052292, 0.002803524844, -6.623689124e-05}},
    {1, 0, 12.84149103, -0.5656636527, 0.003322172254, -0.02055701107, {0.9082477984, 0.3652002599, -2.162432402, 0.6911165911, -0.2633694311, 2.07129011}, {0.01138885629, -0.003314448726, 0.001708376169, 0.003427108342, -0.001873230551, 0.002399950678}},
    {1, 1, 12.84149103, -1.394913956, 0.003322172254, 0.007302556462, {0.805640517, 1.275969694, 0.6279220781, 0.405770544, 0.43180309, 0.2902738172}, {0.01505260276, -0.001184656268, -0.0001541994142, 0.01285960117, -7.541332196e-05, -0.001754329212}},
    {2, 2, 12.84149103, -14.20308615, 0.003322172254, -0.05669144644, {-0.3858473411, 2.357490112, 3.937305888, 0.4660003387, 4.021394867, -0.08990162792}, {0.004360527675, -0.0004263606958, -0.00027237243, 0.01238118205, -0.001326518029, -4.825048243e-05}},
    {1, 2, 12.84149103, -2.728064405, 0.003322172254, -0.02664201116, {-0.8413264798, -0.6723497315, -1.267286179, 0.9354733778, -1.890105807, -2.455383624}, {-0.0076938211, 0.00308581826, -0.001247436108, 0.01251351095, 0.001841211633, -0.001146832839}}};
// clang-format on
} // namespace

TEST_CASE("ZVZB stress matrix real orbitals", "[hamiltonian]")
{
  Communicate& c(*OHMMS::Controller);

  // Force a fresh Ewald breakup for this test's lattice; crucial if not first test.
  LRCoulombSingleton::CoulombHandler      = nullptr;
  LRCoulombSingleton::CoulombDerivHandler = nullptr;
  LRCoulombSingleton::this_lr_type        = LRCoulombSingleton::EWALD;

  Lattice lattice;
  lattice.BoxBConds[0]  = 1;
  lattice.BoxBConds[1]  = 1;
  lattice.BoxBConds[2]  = 1;
  lattice.R             = {3.37653431, 3.37653431, -0.00674632, -0.00674632, 3.37653431,
                           3.37653431, 3.36304166, 0.00674632,  3.36304166};
  lattice.LR_dim_cutoff = 30;
  lattice.reset();

  const SimulationCell simulation_cell(lattice);

  const char* hamiltonian_xml = "<hamiltonian name=\"h0\" pbc=\"yes\" type=\"generic\" target=\"e\"> \
         <pairpot type=\"coulomb\" name=\"ElecElec\" source=\"e\" target=\"e\"/> \
         <pairpot type=\"coulomb\" name=\"IonIon\" source=\"ion0\" target=\"ion0\"/> \
         <pairpot name=\"PseudoPot\" type=\"pseudo\" source=\"ion0\" wavefunction=\"psi0\" format=\"xml\" algorithm=\"batched\"> \
           <pseudo elementType=\"C\" href=\"C.ccECP.xml\"/> \
         </pairpot> \
       </hamiltonian>";

  constexpr int KINETIC     = 0;
  constexpr int NONLOCALECP = 2;

#if defined(MIXED_PRECISION)
  // Largest deviation from double precision observed in mixed precision (Clang, 20 Ry orbitals): 1.0e-4 relative
  // for entries larger than 1e-2, and 8.4e-7 absolute for the smaller ones; the tolerances are 10x that or more.
  constexpr double ref_eps = 1e-3;
  constexpr double ref_mar = 1e-5;
#else
  constexpr double ref_eps = 1e-7;
  constexpr double ref_mar = 1e-12;
#endif

  auto run = [&](const char* label, const char* wfj_xml, const RealStressReference* refs, int nrefs) {
    auto ions_ptr = std::make_unique<ParticleSet>(simulation_cell);
    auto elec_ptr = std::make_unique<ParticleSet>(simulation_cell);
    create_C_pbc_strained_particlesets(*elec_ptr, *ions_ptr);
    auto sys = build_stress_test_system(std::move(ions_ptr), std::move(elec_ptr), wfj_xml, hamiltonian_xml, c);

    TWFFastDerivWrapper twf;
    sys.psi().initializeTWFFastDerivWrapper(sys.elec(), twf);

    for (int iref = 0; iref < nrefs; ++iref)
    {
      const RealStressReference& ref = refs[iref];
      CAPTURE(label, ref.mu, ref.nu);
      auto mats = extract_stress_matrices(sys.elec(), sys.psi(), sys.ham(), twf, ref.mu, ref.nu, KINETIC, NONLOCALECP);
      auto con  = compute_stress_contractions(twf, mats);

      if (std::getenv("ZVZB_PRINT_REAL_REFS"))
      {
        std::printf("REALREF %s %d %d %.10g %.10g %.10g %.10g", label, ref.mu, ref.nu,
                    double(std::real(con.tr_Minv_Bkin)), double(std::real(con.dBkin_minus_XdM)),
                    double(std::real(con.tr_Minv_Bnlpp)), double(std::real(con.dBnlpp_minus_XdM)));
        for (const auto& e : kin_elements)
          std::printf(" %.10g", double(std::real(mats.dB_kin[e[0]](e[1], e[2]))));
        for (const auto& e : nlpp_elements)
          std::printf(" %.10g", double(std::real(mats.dB_nlpp[e[0]](e[1], e[2]))));
        std::printf("\n");
      }

      // the orbital values do not change under strain
      CHECK(std::abs(std::real(con.tr_Minv_dM)) < 1e-12);
      CHECK(std::real(con.tr_Minv_Bkin) == Approx(ref.tr_Minv_Bkin).epsilon(ref_eps).margin(ref_mar));
      CHECK(std::real(con.dBkin_minus_XdM) == Approx(ref.dBkin_minus_XdM).epsilon(ref_eps).margin(ref_mar));
      CHECK(std::real(con.tr_Minv_Bnlpp) == Approx(ref.tr_Minv_Bnlpp).epsilon(ref_eps).margin(ref_mar));
      CHECK(std::real(con.dBnlpp_minus_XdM) == Approx(ref.dBnlpp_minus_XdM).epsilon(ref_eps).margin(ref_mar));
      for (int ie = 0; ie < 6; ++ie)
      {
        CAPTURE(ie);
        const auto& ek = kin_elements[ie];
        const auto& en = nlpp_elements[ie];
        CHECK(mats.dB_kin[ek[0]](ek[1], ek[2]) == Approx(ref.dB_kin[ie]).epsilon(ref_eps).margin(ref_mar));
        CHECK(mats.dB_nlpp[en[0]](en[1], en[2]) == Approx(ref.dB_nlpp[ie]).epsilon(ref_eps).margin(ref_mar));
      }
    }
  };

  SECTION("no jastrow") { run("noj", "qmc_strained.noj.wfj.xml", noj_references, 6); }

  SECTION("jastrow") { run("j", "qmc_strained.wfj.xml", j_references, 6); }

  LRCoulombSingleton::CoulombHandler      = nullptr;
  LRCoulombSingleton::CoulombDerivHandler = nullptr;
}
#endif // !QMC_COMPLEX

namespace
{
using StrainTensor = Tensor<QMCTraits::RealType, OHMMS_DIM>;

void print_golden_tensor(const char* label, const char* name, const StrainTensor& t)
{
  if (!std::getenv("ZVZB_PRINT_GOLDEN"))
    return;
  for (int mu = 0; mu < OHMMS_DIM; ++mu)
    for (int nu = 0; nu < OHMMS_DIM; ++nu)
      std::printf("GOLDEN %s %s %d %d %.15e\n", label, name, mu, nu, t(mu, nu));
}

void check_golden_tensor(const StrainTensor& t, const double (&ref)[OHMMS_DIM][OHMMS_DIM])
{
  for (int mu = 0; mu < OHMMS_DIM; ++mu)
    for (int nu = 0; nu < OHMMS_DIM; ++nu)
    {
      CAPTURE(mu, nu);
#if defined(MIXED_PRECISION)
      // Largest deviation observed in mixed precision (Clang, 20 Ry orbitals): 3.7e-4 absolute, and
      // 4.0e-4 relative for elements larger than 0.1; the tolerances are 10x that.
      CHECK(t(mu, nu) == Approx(ref[mu][nu]).epsilon(4e-3).margin(4e-3));
#else
      CHECK(t(mu, nu) == Approx(ref[mu][nu]).epsilon(1e-9).margin(1e-11));
#endif
    }
}
} // namespace

TEST_CASE("ZVZB evaluateStrainDerivsFast golden", "[hamiltonian]")
{
  Communicate& c(*OHMMS::Controller);

  LRCoulombSingleton::CoulombHandler      = nullptr;
  LRCoulombSingleton::CoulombDerivHandler = nullptr;
  LRCoulombSingleton::this_lr_type        = LRCoulombSingleton::EWALD;

  Lattice lattice;
  lattice.BoxBConds[0]  = 1;
  lattice.BoxBConds[1]  = 1;
  lattice.BoxBConds[2]  = 1;
  lattice.R             = {3.37653431, 3.37653431, -0.00674632, -0.00674632, 3.37653431,
                           3.37653431, 3.36304166, 0.00674632,  3.36304166};
  lattice.LR_dim_cutoff = 30;
  lattice.reset();

  const SimulationCell simulation_cell(lattice);

  const char* hamiltonian_xml = "<hamiltonian name=\"h0\" pbc=\"yes\" type=\"generic\" target=\"e\"> \
         <pairpot type=\"coulomb\" name=\"ElecElec\" source=\"e\" target=\"e\"/> \
         <pairpot type=\"coulomb\" name=\"IonIon\" source=\"ion0\" target=\"ion0\"/> \
         <pairpot name=\"PseudoPot\" type=\"pseudo\" source=\"ion0\" wavefunction=\"psi0\" format=\"xml\" algorithm=\"batched\"> \
           <pseudo elementType=\"C\" href=\"C.ccECP.xml\"/> \
         </pairpot> \
       </hamiltonian>";

  auto run = [&](const char* label, const char* wfj_xml, StrainTensor& dE, StrainTensor& dwf) {
    auto ions_ptr = std::make_unique<ParticleSet>(simulation_cell);
    auto elec_ptr = std::make_unique<ParticleSet>(simulation_cell);
    create_C_pbc_strained_particlesets(*elec_ptr, *ions_ptr);

    auto sys = build_stress_test_system(std::move(ions_ptr), std::move(elec_ptr), wfj_xml, hamiltonian_xml, c);

    TWFFastDerivWrapper twf;
    sys.psi().initializeTWFFastDerivWrapper(sys.elec(), twf);

    dE  = 0.0;
    dwf = 0.0;
    sys.ham().evaluateStrainDerivsFast(sys.elec(), sys.psi(), twf, dE, dwf);
    print_golden_tensor(label, "dE", dE);
    print_golden_tensor(label, "dwf", dwf);
  };

  StrainTensor dE, dwf;

  SECTION("no jastrow")
  {
    run("noj", "qmc_strained.noj.wfj.xml", dE, dwf);
#if defined(QMC_COMPLEX)
    const double ref_dE[3][3] = {{-4.485327792739412e+00, 2.359142618339414e+00, -2.613485412548382e+00},
                                 {2.340410188604567e+00, 3.657877742079226e+00, -1.889463913467021e-01},
                                 {-2.590645722207618e+00, -1.503930063319402e-01, -5.149686730070049e-01}};
#else
    const double ref_dE[3][3] = {{4.694688789159507e-02, 2.574736720775041e+00, -3.596144027899686e-01},
                                 {2.531720276447125e+00, 8.640023160229724e+00, -3.381148689046651e+00},
                                 {-3.926271154522681e-01, -3.379534141384239e+00, -1.291728696022554e+01}};
#endif
    check_golden_tensor(dE, ref_dE);
#if defined(QMC_COMPLEX)
    const double ref_dwf[3][3] = {{0.000000000000000e+00, 0.000000000000000e+00, 0.000000000000000e+00},
                                  {0.000000000000000e+00, 0.000000000000000e+00, 0.000000000000000e+00},
                                  {0.000000000000000e+00, 0.000000000000000e+00, 0.000000000000000e+00}};
#else
    const double ref_dwf[3][3] = {{0.000000000000000e+00, 0.000000000000000e+00, 0.000000000000000e+00},
                                  {0.000000000000000e+00, 0.000000000000000e+00, 0.000000000000000e+00},
                                  {0.000000000000000e+00, 0.000000000000000e+00, 0.000000000000000e+00}};
#endif
    check_golden_tensor(dwf, ref_dwf);
  }

  SECTION("jastrow")
  {
    run("j", "qmc_strained.wfj.xml", dE, dwf);
#if defined(QMC_COMPLEX)
    const double ref_dE[3][3] = {{-3.127959577980286e+00, 1.874632405259832e+00, -1.704301572858610e+00},
                                 {1.853415975930859e+00, 4.426919254057397e+00, 4.875597229061586e-01},
                                 {-1.683933661787843e+00, 5.257671166452836e-01, 4.530779625699020e-01}};
#else
    const double ref_dE[3][3] = {{-6.202609855194545e-01, 9.832380656425563e-01, 1.663320309348537e+00},
                                 {9.408751604646733e-01, 7.964787166252783e+00, -2.791057262896104e+00},
                                 {1.633713129449952e+00, -2.787202365014592e+00, -1.032174652958435e+01}};
#endif
    check_golden_tensor(dE, ref_dE);
#if defined(QMC_COMPLEX)
    const double ref_dwf[3][3] = {{2.642843696261481e-01, -9.838911567157524e-02, -1.281068934476943e-01},
                                  {-9.838911567157524e-02, 4.073741049260642e-01, 1.536207454699982e-01},
                                  {-1.281068934476943e-01, 1.536207454699982e-01, 5.936627122807223e-01}};
#else
    const double ref_dwf[3][3] = {{2.642843696261481e-01, -9.838911567157524e-02, -1.281068934476943e-01},
                                  {-9.838911567157524e-02, 4.073741049260642e-01, 1.536207454699982e-01},
                                  {-1.281068934476943e-01, 1.536207454699982e-01, 5.936627122807223e-01}};
#endif
    check_golden_tensor(dwf, ref_dwf);
  }

  LRCoulombSingleton::CoulombHandler      = nullptr;
  LRCoulombSingleton::CoulombDerivHandler = nullptr;
}

/** mw_evaluateStrainDerivsFast currently falls back to the single-walker host path, so its per-walker
 *  results must equal evaluateStrainDerivsFast called walker by walker.
 */
TEST_CASE("ZVZB mw_evaluateStrainDerivsFast matches single walker", "[hamiltonian]")
{
  using StrainTensor = Tensor<QMCTraits::RealType, OHMMS_DIM>;
  Communicate& c(*OHMMS::Controller);

  // These are process-wide statics: force a fresh Ewald breakup for this lattice and restore the previous
  // state on exit (also when a CHECK fails) so later tests in this binary are not affected.
  struct LRCoulombSingletonGuard
  {
    const LRCoulombSingleton::lr_type saved_type = LRCoulombSingleton::this_lr_type;
    LRCoulombSingletonGuard()
    {
      LRCoulombSingleton::CoulombHandler      = nullptr;
      LRCoulombSingleton::CoulombDerivHandler = nullptr;
      LRCoulombSingleton::this_lr_type        = LRCoulombSingleton::EWALD;
    }
    ~LRCoulombSingletonGuard()
    {
      LRCoulombSingleton::CoulombHandler      = nullptr;
      LRCoulombSingleton::CoulombDerivHandler = nullptr;
      LRCoulombSingleton::this_lr_type        = saved_type;
    }
  } lr_guard;

  Lattice lattice;
  lattice.BoxBConds[0]  = 1;
  lattice.BoxBConds[1]  = 1;
  lattice.BoxBConds[2]  = 1;
  lattice.R             = {3.37653431, 3.37653431, -0.00674632, -0.00674632, 3.37653431,
                           3.37653431, 3.36304166, 0.00674632,  3.36304166};
  lattice.LR_dim_cutoff = 30;
  lattice.reset();

  const SimulationCell simulation_cell(lattice);

  // forces="yes" is required on every coulomb term for the stress derivatives.
  const char* hamiltonian_xml = "<hamiltonian name=\"h0\" pbc=\"yes\" type=\"generic\" target=\"e\"> \
         <pairpot type=\"coulomb\" name=\"ElecElec\" source=\"e\" target=\"e\" forces=\"yes\"/> \
         <pairpot type=\"coulomb\" name=\"IonIon\" source=\"ion0\" target=\"ion0\" forces=\"yes\"/> \
         <pairpot name=\"PseudoPot\" type=\"pseudo\" source=\"ion0\" wavefunction=\"psi0\" format=\"xml\" algorithm=\"batched\" forces=\"yes\"> \
           <pseudo elementType=\"C\" href=\"C.ccECP.xml\"/> \
         </pairpot> \
       </hamiltonian>";

  auto ions_ptr = std::make_unique<ParticleSet>(simulation_cell);
  auto elec_ptr = std::make_unique<ParticleSet>(simulation_cell);
  create_C_pbc_strained_particlesets(*elec_ptr, *ions_ptr);

  auto sys =
      build_stress_test_system(std::move(ions_ptr), std::move(elec_ptr), "qmc_strained.wfj.xml", hamiltonian_xml, c);

  // Second walker: same system with one electron displaced, so the two walkers give different tensors.
  ParticleSet elec2(sys.elec());
  elec2.R[0] += QMCTraits::PosType(0.1, -0.05, 0.07);
  elec2.update();
  auto psi2 = sys.psi().makeClone(elec2);
  auto ham2 = sys.ham().makeClone(elec2, *psi2);
  psi2->evaluateLog(elec2);
  sys.psi().evaluateLog(sys.elec());

  StrainTensor ref_dE[2], ref_wf[2], mw_dE[2], mw_wf[2];
  sys.ham().evaluateStrainDerivsFast(sys.elec(), sys.psi(), sys.psi().getOrCreateTWFFastDerivWrapper(sys.elec()),
                                     ref_dE[0], ref_wf[0]);
  ham2->evaluateStrainDerivsFast(elec2, *psi2, psi2->getOrCreateTWFFastDerivWrapper(elec2), ref_dE[1], ref_wf[1]);

  RefVectorWithLeader<QMCHamiltonian> ham_list(sys.ham());
  ham_list.push_back(sys.ham());
  ham_list.push_back(*ham2);
  RefVectorWithLeader<TrialWaveFunction> wf_list(sys.psi());
  wf_list.push_back(sys.psi());
  wf_list.push_back(*psi2);
  RefVectorWithLeader<ParticleSet> p_list(sys.elec());
  p_list.push_back(sys.elec());
  p_list.push_back(elec2);
  RefVector<StrainTensor> dE_list;
  RefVector<StrainTensor> wf_list_out;
  for (int iw = 0; iw < 2; ++iw)
  {
    dE_list.push_back(mw_dE[iw]);
    wf_list_out.push_back(mw_wf[iw]);
  }

  QMCHamiltonian::mw_evaluateStrainDerivsFast(ham_list, wf_list, p_list, dE_list, wf_list_out);

  for (int iw = 0; iw < 2; ++iw)
    for (int mu = 0; mu < OHMMS_DIM; ++mu)
      for (int nu = 0; nu < OHMMS_DIM; ++nu)
      {
        CHECK(mw_dE[iw](mu, nu) == ref_dE[iw](mu, nu));
        CHECK(mw_wf[iw](mu, nu) == ref_wf[iw](mu, nu));
      }

  // The two walkers must actually differ, otherwise the comparison above proves little.
  CHECK(ref_wf[0](0, 0) != Approx(ref_wf[1](0, 0)));
  CHECK(ref_dE[0](0, 0) != Approx(ref_dE[1](0, 0)));
}

namespace
{
/// Fresh Ewald handlers for the strained cell on entry, and restored state on exit (process-wide statics).
struct ACStressLRGuard
{
  const LRCoulombSingleton::lr_type saved_type = LRCoulombSingleton::this_lr_type;
  ACStressLRGuard()
  {
    LRCoulombSingleton::CoulombHandler      = nullptr;
    LRCoulombSingleton::CoulombDerivHandler = nullptr;
    LRCoulombSingleton::this_lr_type        = LRCoulombSingleton::EWALD;
  }
  ~ACStressLRGuard()
  {
    LRCoulombSingleton::CoulombHandler      = nullptr;
    LRCoulombSingleton::CoulombDerivHandler = nullptr;
    LRCoulombSingleton::this_lr_type        = saved_type;
  }
};

Lattice make_strained_diamond_lattice()
{
  Lattice lattice;
  lattice.BoxBConds[0]  = 1;
  lattice.BoxBConds[1]  = 1;
  lattice.BoxBConds[2]  = 1;
  lattice.R             = {3.37653431, 3.37653431, -0.00674632, -0.00674632, 3.37653431,
                           3.37653431, 3.36304166, 0.00674632,  3.36304166};
  lattice.LR_dim_cutoff = 30;
  lattice.reset();
  return lattice;
}

/// Hamiltonian of the integration tests (tests/estimator/acstress) with an ACStress estimator named "acs".
std::string acstress_hamiltonian_xml(const std::string& estimator_attributes, bool with_pseudopotential = true)
{
  std::string xml = "<hamiltonian name=\"h0\" pbc=\"yes\" type=\"generic\" target=\"e\">"
                    "<pairpot type=\"coulomb\" name=\"ElecElec\" source=\"e\" target=\"e\" forces=\"yes\"/>"
                    "<pairpot type=\"coulomb\" name=\"IonIon\" source=\"ion0\" target=\"ion0\" forces=\"yes\"/>";
  if (with_pseudopotential)
    xml += "<pairpot name=\"PseudoPot\" type=\"pseudo\" source=\"ion0\" wavefunction=\"psi0\" format=\"xml\" "
           "algorithm=\"batched\" forces=\"yes\"><pseudo elementType=\"C\" href=\"C.ccECP.xml\"/></pairpot>";
  xml += "<estimator type=\"Force\" name=\"acs\" mode=\"acstress\" " + estimator_attributes + "/></hamiltonian>";
  return xml;
}

/// order of the symmetric components and of the four columns per component written by ACStress
constexpr std::array<std::pair<int, int>, 6> acstress_components = {{{0, 0}, {1, 1}, {2, 2}, {0, 1}, {0, 2}, {1, 2}}};
const std::array<std::string, 4> acstress_columns                = {"hf", "pulay", "Ewfgrad", "wfgrad"};

std::string acstress_column_name(int column, int mu, int nu)
{ return "ACStress_" + acstress_columns[column] + "_" + std::to_string(mu) + "_" + std::to_string(nu); }

/** The 24 ACStress columns of one walker, assembled independently of ACStress from
 *  QMCHamiltonian::evaluateStrainDerivsFast: symmetric part of each tensor, E_L times d log(psi)/d(strain), and the
 *  Pathak-Wagner factor of |grad log(psi)| applied to every column.  Call after QMCHamiltonian::evaluate.
 */
std::vector<double> expected_acstress_columns(QMCHamiltonian& ham,
                                              TrialWaveFunction& psi,
                                              ParticleSet& P,
                                              double epsilon)
{
  using StrainTensor  = Tensor<QMCTraits::RealType, OHMMS_DIM>;
  const double energy = ham.getLocalEnergy();
  const double f      = ACStress::compute_regularizer_f(psi.getG(), epsilon);
  StrainTensor dE, dwf;
  dE  = 0.0;
  dwf = 0.0;
  ham.evaluateStrainDerivsFast(P, psi, psi.getOrCreateTWFFastDerivWrapper(P), dE, dwf);
  std::vector<double> columns;
  for (const auto& [mu, nu] : acstress_components)
  {
    const double hf     = 0.5 * (dE(mu, nu) + dE(nu, mu));
    const double wfgrad = 0.5 * (dwf(mu, nu) + dwf(nu, mu));
    columns.insert(columns.end(), {hf * f, 0.0, energy * wfgrad * f, wfgrad * f});
  }
  return columns;
}

/// ACStress columns as written into the Hamiltonian observables, in the order of expected_acstress_columns
std::vector<double> observed_acstress_columns(const QMCHamiltonian& ham)
{
  std::vector<double> columns;
  for (const auto& [mu, nu] : acstress_components)
    for (int column = 0; column < 4; ++column)
    {
      const int index = const_cast<QMCHamiltonian&>(ham).getObservable(acstress_column_name(column, mu, nu));
      REQUIRE(index >= 0);
      columns.push_back(ham.getObservable(index));
    }
  return columns;
}

/// a few particle-by-particle moves, so that the distance tables and the structure factor are in the incrementally
/// updated state the drivers leave them in when the auxiliary operators are evaluated
void move_electrons(ParticleSet& P)
{
  const ParticleSet::SingleParticlePos delta(0.12, -0.07, 0.05);
  for (int iel = 0; iel < P.getTotalNum(); ++iel)
  {
    P.makeMove(iel, delta * (1.0 + 0.1 * iel));
    P.acceptMove(iel);
  }
  P.donePbyP();
}

// The columns written by ACStress and the reference assembled from evaluateStrainDerivsFast run the same code on the
// same walker and differ only in rounding.  Deviations observed locally (Clang): 2e-16 relative in double precision and
// 4.8e-8 relative (7.1e-10 absolute) in mixed precision.  CI builds show larger rounding level differences in mixed
// precision, so the mixed precision tolerances are 1e-5 relative and 1e-7 absolute.  acstress_store_eps is the
// tolerance for comparing a value stored in the full precision walker property list with the same value read back
// through QMCHamiltonian::getObservable, which returns RealType: float rounding in mixed precision, exact in double
// precision.
#if defined(MIXED_PRECISION)
constexpr double acstress_eps       = 1e-5;
constexpr double acstress_mar       = 1e-7;
constexpr double acstress_store_eps = 1e-6;
#else
constexpr double acstress_eps       = 1e-12;
constexpr double acstress_mar       = 1e-14;
constexpr double acstress_store_eps = 0.0;
#endif

void check_acstress_columns(const std::vector<double>& observed, const std::vector<double>& expected)
{
  REQUIRE(observed.size() == 24);
  REQUIRE(expected.size() == 24);
  for (int i = 0; i < 24; ++i)
  {
    const auto& [mu, nu] = acstress_components[i / 4];
    CAPTURE(acstress_column_name(i % 4, mu, nu));
    if (i % 4 == 1)
      CHECK(observed[i] == 0.0); // pulay columns are always zero
    else
      CHECK(observed[i] == Approx(expected[i]).epsilon(acstress_eps).margin(acstress_mar));
  }
}
} // namespace

TEST_CASE("ACStress input and regularizer", "[hamiltonian]")
{
  using Real = QMCTraits::RealType;
  Communicate& c(*OHMMS::Controller);
  ACStressLRGuard lr_guard;
  const SimulationCell simulation_cell(make_strained_diamond_lattice());

  // Pathak-Wagner regularizer, same values as for ACForce: |G| = 1 below.
  {
    ParticleSet elec(simulation_cell);
    elec.create({2});
    ParticleSet::ParticleGradient g(elec.getTotalNum());
    g[0][0] = std::sqrt(1.0 / 2.0);
    g[1][2] = std::sqrt(1.0 / 2.0);
    CHECK(ACStress::compute_regularizer_f(g, 2) == Approx(Real(1.421875)));
    CHECK(ACStress::compute_regularizer_f(g, 0.001) == Approx(Real(1.0)));
    CHECK(ACStress::compute_regularizer_f(g, 0.0) == Approx(Real(1.0)));
  }

  // a negative epsilon is rejected
  {
    auto ions_ptr = std::make_unique<ParticleSet>(simulation_cell);
    auto elec_ptr = std::make_unique<ParticleSet>(simulation_cell);
    create_C_pbc_strained_particlesets(*elec_ptr, *ions_ptr);
    CHECK_THROWS_WITH(build_stress_test_system(std::move(ions_ptr), std::move(elec_ptr), "qmc_strained.noj.wfj.xml",
                                               acstress_hamiltonian_xml("epsilon=\"-1.0\""), c),
                      Catch::Matchers::ContainsSubstring("epsilon<0"));
  }

  // the estimator needs an associated wavefunction
  {
    HamiltonianFactory::PSetMap particle_set_map;
    auto ions_ptr = std::make_unique<ParticleSet>(simulation_cell);
    auto elec_ptr = std::make_unique<ParticleSet>(simulation_cell);
    create_C_pbc_strained_particlesets(*elec_ptr, *ions_ptr);
    ParticleSet& elec = *elec_ptr;
    particle_set_map.emplace("e", std::move(elec_ptr));
    particle_set_map.emplace("ion0", std::move(ions_ptr));
    HamiltonianFactory hf("h0", elec, particle_set_map, std::nullopt, c);
    Libxml2Document hdoc;
    REQUIRE(hdoc.parseFromString(acstress_hamiltonian_xml("", false)));
    CHECK_THROWS_WITH(hf.put(hdoc.getRoot()),
                      Catch::Matchers::ContainsSubstring("Assaraf-Caffarel stress estimator requires an explicitly "
                                                         "associated wavefunction"));
  }
}

TEST_CASE("ACStress estimator columns", "[hamiltonian]")
{
  Communicate& c(*OHMMS::Controller);
  ACStressLRGuard lr_guard;
  const SimulationCell simulation_cell(make_strained_diamond_lattice());

  auto run = [&](const char* wfj_xml, double epsilon) {
    auto ions_ptr = std::make_unique<ParticleSet>(simulation_cell);
    auto elec_ptr = std::make_unique<ParticleSet>(simulation_cell);
    create_C_pbc_strained_particlesets(*elec_ptr, *ions_ptr);
    auto sys = build_stress_test_system(std::move(ions_ptr), std::move(elec_ptr), wfj_xml,
                                        acstress_hamiltonian_xml("epsilon=\"" + std::to_string(epsilon) + "\""), c);
    ParticleSet& P         = sys.elec();
    TrialWaveFunction& psi = sys.psi();
    QMCHamiltonian& ham    = sys.ham();

    // The estimator registers its 24 columns, named and ordered as documented, as one contiguous block.
    REQUIRE(ham.addObservables(P) >= 24);
    const int first = ham.getObservable(acstress_column_name(0, 0, 0));
    REQUIRE(first >= 0);
    for (int i = 0; i < 24; ++i)
    {
      const auto& [mu, nu] = acstress_components[i / 4];
      CHECK(ham.getObservableName(first + i) == acstress_column_name(i % 4, mu, nu));
    }

    // the nonlocal pseudopotential rotates its quadrature grid at every evaluation, as in a run
    RandomGenerator rng;
    ham.setRandomGenerator(&rng);

    move_electrons(P);
    psi.evaluateLog(P);
    ham.evaluate(psi, P);
    ham.auxHevaluate(psi, P);
    const auto observed = observed_acstress_columns(ham);

    // The same values are written into the walker property list.
    for (int i = 0; i < 24; ++i)
    {
      const auto& [mu, nu] = acstress_components[i / 4];
      const auto& names    = P.PropertyList.Names;
      const auto it        = std::find(names.begin(), names.end(), acstress_column_name(i % 4, mu, nu));
      REQUIRE(it != names.end());
      CHECK(P.PropertyList[it - names.begin()] == Approx(observed[i]).epsilon(acstress_store_eps).margin(0.0));
    }

    const double f = ACStress::compute_regularizer_f(psi.getG(), epsilon);
    if (epsilon > 0)
    {
      CHECK(f > 0.0);
      CHECK(f != Approx(1.0)); // the regularizer is active for this configuration
    }
    check_acstress_columns(observed, expected_acstress_columns(ham, psi, P, epsilon));
    return observed;
  };

  SECTION("no jastrow")
  {
    const auto observed = run("qmc_strained.noj.wfj.xml", 0.0);
    // d log(psi)/d(strain) of a determinant of strained orbitals vanishes
    for (int i = 0; i < 24; i += 4)
    {
      CHECK(observed[i] != 0.0);
      CHECK(observed[i + 2] == Approx(0.0).margin(acstress_mar));
      CHECK(observed[i + 3] == Approx(0.0).margin(acstress_mar));
    }
  }

  SECTION("jastrow")
  {
    const auto observed = run("qmc_strained.wfj.xml", 0.0);
    for (int i = 0; i < 24; i += 4)
      CHECK(observed[i + 3] != 0.0);
  }

  SECTION("jastrow, regularized") { run("qmc_strained.wfj.xml", 10.0); }
}

TEST_CASE("ACStress clones evaluate their own walker", "[hamiltonian]")
{
  Communicate& c(*OHMMS::Controller);
  ACStressLRGuard lr_guard;
  const SimulationCell simulation_cell(make_strained_diamond_lattice());

  auto ions_ptr = std::make_unique<ParticleSet>(simulation_cell);
  auto elec_ptr = std::make_unique<ParticleSet>(simulation_cell);
  create_C_pbc_strained_particlesets(*elec_ptr, *ions_ptr);
  auto sys               = build_stress_test_system(std::move(ions_ptr), std::move(elec_ptr), "qmc_strained.wfj.xml",
                                                    acstress_hamiltonian_xml("epsilon=\"0.0\""), c);
  ParticleSet& P         = sys.elec();
  TrialWaveFunction& psi = sys.psi();
  QMCHamiltonian& ham    = sys.ham();
  REQUIRE(ham.addObservables(P) >= 24);

  // Second walker: the Hamiltonian clone carries an ACStress clone (add2Hamiltonian), which must evaluate the cloned
  // walker with the cloned Hamiltonian, not the walker or Hamiltonian it was cloned from.
  ParticleSet P2(P);
  P2.R[0] += QMCTraits::PosType(0.1, -0.05, 0.07);
  P2.update();
  auto psi2 = psi.makeClone(P2);
  auto ham2 = ham.makeClone(P2, *psi2);
  REQUIRE(ham2->addObservables(P2) >= 24);

  // the nonlocal pseudopotential rotates its quadrature grid at every evaluation, as in a run
  RandomGenerator rng1, rng2;
  ham.setRandomGenerator(&rng1);
  ham2->setRandomGenerator(&rng2);

  psi.evaluateLog(P);
  ham.evaluate(psi, P);
  ham.auxHevaluate(psi, P);
  const auto observed1 = observed_acstress_columns(ham);

  psi2->evaluateLog(P2);
  ham2->evaluate(*psi2, P2);
  ham2->auxHevaluate(*psi2, P2);
  const auto observed2 = observed_acstress_columns(*ham2);

  // the original walker's columns are not changed by evaluating the clone
  CHECK(observed_acstress_columns(ham) == observed1);

  check_acstress_columns(observed1, expected_acstress_columns(ham, psi, P, 0.0));
  check_acstress_columns(observed2, expected_acstress_columns(*ham2, *psi2, P2, 0.0));
  CHECK(observed1[0] != Approx(observed2[0])); // the two walkers differ
}

} // namespace qmcplusplus

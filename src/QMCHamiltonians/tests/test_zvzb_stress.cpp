//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2026 QMCPACK developers.
//////////////////////////////////////////////////////////////////////////////////////

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include "Utilities/for_testing/Catch2Approx.h"

#include "type_traits/template_types.hpp"
#include "type_traits/ConvertToReal.h"

#include "QMCHamiltonians/HamiltonianFactory.h"
#include "QMCWaveFunctions/TWFFastDerivWrapper.h"
#include "QMCWaveFunctions/Fermion/MultiSlaterDetTableMethod.h"
#include <MinimalWaveFunctionPool.h>
#include "LongRange/EwaldHandler3D.h"
#include "QMCHamiltonians/CoulombPBCAB.h"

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
  // deviation from the double precision reference observed was 4.3e-4 (Clang, 100 Ry orbitals);
  // the tolerance is 10x that.
  tol = std::max(tol, 5e-3);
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
//5.) The orbitals were later regenerated at a 100 Ry plane-wave cutoff to reduce the size of the test
//    data (inputs in tests/solids/diamondC_1x1x1_pp_strained_cplx/dft-inputs), and every reference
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

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(9.582610198));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(2.325095135e-07));

      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);

      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(-9.622713764)); //validated against finite difference
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(5.891797733e-07));

      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.001444537418));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(7.442252043e-10));

      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(-0.01277533097)); //validated against finite difference
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(-1.358461135e-09));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(0.902611381, -0.8270689024));
      check_matrix_element(mats.dB_kin, 0, 0, 1, QMCTraits::ValueType(0.2493350691, 0.5328391268));
      check_matrix_element(mats.dB_kin, 0, 3, 3, QMCTraits::ValueType(-0.6062799583, -2.715379842));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(0.6200548907, -0.5681603203));
      check_matrix_element(mats.dB_kin, 1, 1, 3, QMCTraits::ValueType(0.7686021382, 3.442381262));
      check_matrix_element(mats.dB_kin, 1, 3, 1, QMCTraits::ValueType(-0.4605636705, -0.9842433998));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(0.008824318729, -0.008085784059));
      check_matrix_element(mats.dB_nlpp, 0, 0, 1, QMCTraits::ValueType(-0.002619674367, -0.005598347113));
      check_matrix_element(mats.dB_nlpp, 0, 2, 1, QMCTraits::ValueType(0.007192091471, 0.01536978677));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(0.0008006919642, -0.0007336795601));
      check_matrix_element(mats.dB_nlpp, 1, 1, 1, QMCTraits::ValueType(-0.001522630021, -0.003253920229));
      check_matrix_element(mats.dB_nlpp, 1, 2, 1, QMCTraits::ValueType(0.001822868339, 0.003895542418));
    }

    SECTION("mu=0 nu=1")
    {
      const int mu = 0;
      const int nu = 1;

      auto mats         = extract_stress_matrices(sys.elec(), sys.psi(), sys.ham(), twf, mu, nu, KINETIC, NONLOCALECP);
      auto contractions = compute_stress_contractions(twf, mats);
      print_stress_contractions("no-jastrow", mu, nu, contractions);

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(9.582610198));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(2.325095135e-07));

      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);

      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(0.4382414464)); //validated against finite difference
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(2.35442556e-07));

      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.001444537418));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(7.442252043e-10));

      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(0.01962282158)); //validated against finite difference
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(-1.506630948e-09));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(0.02666378685, -0.02443223062));
      check_matrix_element(mats.dB_kin, 0, 0, 2, QMCTraits::ValueType(-0.4920479096, 1.770385252));
      check_matrix_element(mats.dB_kin, 0, 3, 2, QMCTraits::ValueType(-0.7202640176, 2.59150548));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(0.2365710679, -0.2167717111));
      check_matrix_element(mats.dB_kin, 1, 1, 2, QMCTraits::ValueType(0.2189248534, -0.7876902499));
      check_matrix_element(mats.dB_kin, 1, 3, 3, QMCTraits::ValueType(0.4110250026, 1.840880658));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(0.01185468861, -0.01086253282));
      check_matrix_element(mats.dB_nlpp, 0, 0, 2, QMCTraits::ValueType(-0.001215671199, 0.004373977471));
      check_matrix_element(mats.dB_nlpp, 0, 3, 0, QMCTraits::ValueType(0.002954409398, -0.002707145729));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(0.003901213613, -0.003574708828));
      check_matrix_element(mats.dB_nlpp, 1, 1, 2, QMCTraits::ValueType(-0.001224380961, 0.004405315086));
      check_matrix_element(mats.dB_nlpp, 1, 2, 0, QMCTraits::ValueType(-0.01215519749, 0.01113789157));
    }

    SECTION("mu=1 nu=0")
    {
      const int mu = 1;
      const int nu = 0;

      auto mats         = extract_stress_matrices(sys.elec(), sys.psi(), sys.ham(), twf, mu, nu, KINETIC, NONLOCALECP);
      auto contractions = compute_stress_contractions(twf, mats);
      print_stress_contractions("no-jastrow", mu, nu, contractions);

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(9.582610198));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(2.325095135e-07));
      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(0.4382414464)); //validated against finite difference
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(2.35442556e-07));
      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.001444537418));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(7.442252043e-10));
      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(0.002051633658)); //validated against finite difference
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(-1.613101894e-09));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(0.02666378685, -0.02443223062));
      check_matrix_element(mats.dB_kin, 0, 0, 2, QMCTraits::ValueType(-0.4920479096, 1.770385252));
      check_matrix_element(mats.dB_kin, 0, 3, 2, QMCTraits::ValueType(-0.7202640176, 2.59150548));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(0.2365710679, -0.2167717111));
      check_matrix_element(mats.dB_kin, 1, 1, 2, QMCTraits::ValueType(0.2189248534, -0.7876902499));
      check_matrix_element(mats.dB_kin, 1, 3, 3, QMCTraits::ValueType(0.4110250026, 1.840880658));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(0.0117786722, -0.01079287856));
      check_matrix_element(mats.dB_nlpp, 0, 0, 2, QMCTraits::ValueType(0.001305097146, -0.004695731354));
      check_matrix_element(mats.dB_nlpp, 0, 3, 0, QMCTraits::ValueType(0.002981730649, -0.002732180441));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(0.003746947833, -0.003433354219));
      check_matrix_element(mats.dB_nlpp, 1, 1, 2, QMCTraits::ValueType(0.001296386975, -0.004664392268));
      check_matrix_element(mats.dB_nlpp, 1, 2, 0, QMCTraits::ValueType(-0.01212787624, 0.01111285685));
    }

    SECTION("mu=1 nu=1")
    {
      const int mu = 1;
      const int nu = 1;

      auto mats         = extract_stress_matrices(sys.elec(), sys.psi(), sys.ham(), twf, mu, nu, KINETIC, NONLOCALECP);
      auto contractions = compute_stress_contractions(twf, mats);
      print_stress_contractions("no-jastrow", mu, nu, contractions);

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(9.582610198));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(2.325095135e-07));
      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(-4.563098803)); //validated against finite difference
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(2.57568477e-07));
      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.001444537418));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(7.442252043e-10));
      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(0.01260618299)); //validated against finite difference
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(-6.585129169e-09));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(0.8835292314, -0.8095838735));
      check_matrix_element(mats.dB_kin, 0, 0, 2, QMCTraits::ValueType(0.985161216, -3.544603917));
      check_matrix_element(mats.dB_kin, 0, 3, 1, QMCTraits::ValueType(0.6635776741, 1.418093045));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(0.5781517613, -0.5297645067));
      check_matrix_element(mats.dB_kin, 1, 1, 3, QMCTraits::ValueType(0.4609702477, 2.064573176));
      check_matrix_element(mats.dB_kin, 1, 3, 2, QMCTraits::ValueType(0.4468814303, -1.607876596));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(0.01538589618, -0.01409820272));
      check_matrix_element(mats.dB_nlpp, 0, 1, 1, QMCTraits::ValueType(0.008561390804, 0.01829602866));
      check_matrix_element(mats.dB_nlpp, 0, 3, 0, QMCTraits::ValueType(0.0001613784102, -0.0001478721426));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(0.01423423033, -0.01304292336));
      //check_matrix_element(mats.dB_nlpp, 1, 1, 2, QMCTraits::ValueType(-0.00004590211803,-0.0007665468298));
      check_matrix_element(mats.dB_nlpp, 1, 3, 1, QMCTraits::ValueType(0.008030721927, 0.01716197356));
    }

    SECTION("mu=2 nu=2")
    {
      const int mu = 2;
      const int nu = 2;

      auto mats         = extract_stress_matrices(sys.elec(), sys.psi(), sys.ham(), twf, mu, nu, KINETIC, NONLOCALECP);
      auto contractions = compute_stress_contractions(twf, mats);
      print_stress_contractions("no-jastrow", mu, nu, contractions);

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(9.582610198));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(2.325095135e-07));
      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(-4.97940783)); //validated against finite difference
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(-1.311767273e-06));
      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.001444537418));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(7.442252043e-10));
      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(0.03057935932)); //validated against finite difference
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(-7.723740502e-09));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(0.3306425952, -0.3029701569));
      check_matrix_element(mats.dB_kin, 0, 0, 2, QMCTraits::ValueType(0.5984195921, -2.153109862));
      check_matrix_element(mats.dB_kin, 0, 3, 3, QMCTraits::ValueType(0.2790030942, 1.249586759));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(0.5958416956, -0.5459738846));
      check_matrix_element(mats.dB_kin, 1, 1, 2, QMCTraits::ValueType(0.5717274438, -2.057071643));
      check_matrix_element(mats.dB_kin, 1, 3, 2, QMCTraits::ValueType(0.2992321409, -1.076635384));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(0.004021472338, -0.003684902831));
      check_matrix_element(mats.dB_nlpp, 0, 1, 1, QMCTraits::ValueType(-9.069404736e-05, -0.0001938167036));
      check_matrix_element(mats.dB_nlpp, 0, 3, 0, QMCTraits::ValueType(0.00656705801, -0.006017440666));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(0.01319676474, -0.01209228649));
      check_matrix_element(mats.dB_nlpp, 1, 1, 2, QMCTraits::ValueType(3.831203437e-05, -0.0001378463593));
      check_matrix_element(mats.dB_nlpp, 1, 3, 0, QMCTraits::ValueType(0.0004791640118, -0.0004390612896));
    }

    SECTION("mu=1 nu=2")
    {
      const int mu = 1;
      const int nu = 2;

      auto mats         = extract_stress_matrices(sys.elec(), sys.psi(), sys.ham(), twf, mu, nu, KINETIC, NONLOCALECP);
      auto contractions = compute_stress_contractions(twf, mats);
      print_stress_contractions("no-jastrow", mu, nu, contractions);

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(9.582610198));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(2.325095135e-07));
      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(-0.2399736792));
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(-2.853167993e-07));
      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.001444537418));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(7.442252043e-10));
      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(0.0009531449857));
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(-2.290493257e-09));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(0.6618176271, -0.6064278143));
      check_matrix_element(mats.dB_kin, 0, 0, 2, QMCTraits::ValueType(-0.2507683455, 0.902262889));
      check_matrix_element(mats.dB_kin, 0, 3, 2, QMCTraits::ValueType(-0.4540593025, 1.633702557));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(-0.1672589417, 0.1532600971));
      check_matrix_element(mats.dB_kin, 1, 1, 2, QMCTraits::ValueType(-0.6252853899, 2.249772898));
      check_matrix_element(mats.dB_kin, 1, 3, 3, QMCTraits::ValueType(-0.4268845559, -1.911911676));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(-0.009056859215, 0.008298862761));
      check_matrix_element(mats.dB_nlpp, 0, 1, 1, QMCTraits::ValueType(0.0008153331442, 0.001742399574));
      check_matrix_element(mats.dB_nlpp, 0, 3, 0, QMCTraits::ValueType(0.001634944764, -0.001498111184));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(0.01377369236, -0.01262092913));
      check_matrix_element(mats.dB_nlpp, 1, 1, 2, QMCTraits::ValueType(0.0004623351059, -0.001663478829));
      check_matrix_element(mats.dB_nlpp, 1, 3, 1, QMCTraits::ValueType(0.001360066468, 0.002906516367));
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

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(10.42917775));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(1.731995898e-07));

      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);

      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(-8.298944359)); //validated against finite difference
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(3.090702524e-07));

      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.001761573861));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(8.035477791e-10));

      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(-0.01037029268)); //validated against finite difference
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(-1.462084453e-09));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(1.464555813, -1.341982445));
      check_matrix_element(mats.dB_kin, 0, 0, 1, QMCTraits::ValueType(0.3109402008, 0.6644917453));
      check_matrix_element(mats.dB_kin, 0, 3, 3, QMCTraits::ValueType(-0.6884469483, -3.083385719));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(0.5702766066, -0.522548139));
      check_matrix_element(mats.dB_kin, 1, 1, 3, QMCTraits::ValueType(0.5719725711, 2.561725447));
      check_matrix_element(mats.dB_kin, 1, 3, 2, QMCTraits::ValueType(0.4244058421, -1.527009563));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(0.009346962224, -0.008564685901));
      check_matrix_element(mats.dB_nlpp, 0, 0, 1, QMCTraits::ValueType(-0.003108394019, -0.0066427603));
      check_matrix_element(mats.dB_nlpp, 0, 3, 3, QMCTraits::ValueType(-0.0003658211803, -0.001638423691));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(0.0007755748947, -0.0007106646119));
      check_matrix_element(mats.dB_nlpp, 1, 1, 1, QMCTraits::ValueType(-0.00170068073, -0.003634421661));
      check_matrix_element(mats.dB_nlpp, 1, 2, 1, QMCTraits::ValueType(0.001683708709, 0.00359815273));
    }

    SECTION("mu=0 nu=1")
    {
      const int mu = 0;
      const int nu = 1;

      auto mats         = extract_stress_matrices(sys.elec(), sys.psi(), sys.ham(), twf, mu, nu, KINETIC, NONLOCALECP);
      auto contractions = compute_stress_contractions(twf, mats);
      print_stress_contractions("jastrow", mu, nu, contractions);

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(10.42917775));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(1.731995898e-07));

      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);

      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(-0.004583115652)); //validated against finite difference
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(1.130216755e-07));

      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.001761573861));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(8.035477791e-10));

      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(0.02171644267)); //validated against finite difference
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(-1.715430791e-09));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(1.024397681, -0.9386626681));
      check_matrix_element(mats.dB_kin, 0, 0, 2, QMCTraits::ValueType(-0.2095462359, 0.7539460042));
      check_matrix_element(mats.dB_kin, 0, 3, 2, QMCTraits::ValueType(-0.7906601536, 2.844790342));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(0.764490396, -0.70050781));
      check_matrix_element(mats.dB_kin, 1, 1, 3, QMCTraits::ValueType(-0.3250263389, -1.45571362));
      check_matrix_element(mats.dB_kin, 1, 3, 3, QMCTraits::ValueType(0.3703738071, 1.658813881));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(0.01242371434, -0.01138393506));
      check_matrix_element(mats.dB_nlpp, 0, 0, 2, QMCTraits::ValueType(-0.001521475526, 0.005474259529));
      check_matrix_element(mats.dB_nlpp, 0, 3, 3, QMCTraits::ValueType(-0.0002789698784, -0.001249437934));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(0.003634615022, -0.003330422754));
      check_matrix_element(mats.dB_nlpp, 1, 1, 2, QMCTraits::ValueType(-0.001261525023, 0.004538959174));
      check_matrix_element(mats.dB_nlpp, 1, 3, 3, QMCTraits::ValueType(-0.0003800651464, -0.001702218944));
    }

    SECTION("mu=1 nu=0")
    {
      const int mu = 1;
      const int nu = 0;

      auto mats         = extract_stress_matrices(sys.elec(), sys.psi(), sys.ham(), twf, mu, nu, KINETIC, NONLOCALECP);
      auto contractions = compute_stress_contractions(twf, mats);
      print_stress_contractions("jastrow", mu, nu, contractions);

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(10.42917775));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(1.731995898e-07));
      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(-0.004583115652)); //validated against finite difference
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(1.130216756e-07));
      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.001761573861));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(8.035477791e-10));
      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(0.001919187728)); //validated against finite difference
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(-1.549996814e-09));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(1.024397681, -0.9386626681));
      check_matrix_element(mats.dB_kin, 0, 0, 2, QMCTraits::ValueType(-0.2095462359, 0.7539460042));
      check_matrix_element(mats.dB_kin, 0, 3, 2, QMCTraits::ValueType(-0.7906601536, 2.844790342));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(0.764490396, -0.70050781));
      check_matrix_element(mats.dB_kin, 1, 1, 3, QMCTraits::ValueType(-0.3250263389, -1.45571362));
      check_matrix_element(mats.dB_kin, 1, 3, 3, QMCTraits::ValueType(0.3703738071, 1.658813881));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(0.01242934295, -0.01138909264));
      check_matrix_element(mats.dB_nlpp, 0, 0, 2, QMCTraits::ValueType(0.001297388096, -0.004667994235));
      check_matrix_element(mats.dB_nlpp, 0, 3, 0, QMCTraits::ValueType(0.002397594972, -0.002196932864));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(0.003704564566, -0.00339451808));
      check_matrix_element(mats.dB_nlpp, 1, 1, 2, QMCTraits::ValueType(0.001340109855, -0.004821706907));
      check_matrix_element(mats.dB_nlpp, 1, 2, 0, QMCTraits::ValueType(-0.01073945023, 0.009840632472));
    }

    SECTION("mu=1 nu=1")
    {
      const int mu = 1;
      const int nu = 1;

      auto mats         = extract_stress_matrices(sys.elec(), sys.psi(), sys.ham(), twf, mu, nu, KINETIC, NONLOCALECP);
      auto contractions = compute_stress_contractions(twf, mats);
      print_stress_contractions("jastrow", mu, nu, contractions);

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(10.42917775));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(1.731995898e-07));
      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(-3.825029018)); //validated against finite difference
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(1.195704834e-07));
      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.001761573861));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(8.035477791e-10));
      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(0.00967475077)); //validated against finite difference
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(-6.506899663e-09));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(1.321918339, -1.211282843));
      check_matrix_element(mats.dB_kin, 0, 0, 2, QMCTraits::ValueType(1.139047824, -4.098286963));
      check_matrix_element(mats.dB_kin, 0, 3, 1, QMCTraits::ValueType(-0.2069013003, -0.4421551333));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(0.3347168351, -0.3067034214));
      check_matrix_element(mats.dB_kin, 1, 1, 2, QMCTraits::ValueType(0.06772408181, -0.2436708041));
      check_matrix_element(mats.dB_kin, 1, 3, 2, QMCTraits::ValueType(0.7168125002, -2.579086894));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(0.01629479862, -0.0149310363));
      check_matrix_element(mats.dB_nlpp, 0, 1, 1, QMCTraits::ValueType(0.009956126565, 0.02127663406));
      check_matrix_element(mats.dB_nlpp, 0, 3, 0, QMCTraits::ValueType(7.100164174e-05, -6.505929153e-05));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(0.01398712487, -0.01281649892));
      check_matrix_element(mats.dB_nlpp, 1, 1, 2, QMCTraits::ValueType(-3.130614299e-05, 0.0001126392909));
      check_matrix_element(mats.dB_nlpp, 1, 3, 1, QMCTraits::ValueType(0.007118175809, 0.01521182603));
    }

    SECTION("mu=2 nu=2")
    {
      const int mu = 2;
      const int nu = 2;

      auto mats         = extract_stress_matrices(sys.elec(), sys.psi(), sys.ham(), twf, mu, nu, KINETIC, NONLOCALECP);
      auto contractions = compute_stress_contractions(twf, mats);
      print_stress_contractions("jastrow", mu, nu, contractions);

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(10.42917775));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(1.731995898e-07));
      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(-3.909345805)); //validated against finite difference
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(-1.23092449e-06));
      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.001761573861));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(8.035477791e-10));
      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(0.03808215706)); //validated against finite difference
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(-9.001162699e-09));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(-0.3033746778, 0.2779842401));
      check_matrix_element(mats.dB_kin, 0, 0, 2, QMCTraits::ValueType(0.4533582312, -1.631179995));
      check_matrix_element(mats.dB_kin, 0, 3, 3, QMCTraits::ValueType(0.1130816615, 0.5064651801));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(0.746711508, -0.6842168398));
      check_matrix_element(mats.dB_kin, 1, 1, 2, QMCTraits::ValueType(0.7415092093, -2.667945364));
      check_matrix_element(mats.dB_kin, 1, 3, 2, QMCTraits::ValueType(0.1826362363, -0.6571240537));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(0.004505894673, -0.004128782358));
      check_matrix_element(mats.dB_nlpp, 0, 1, 1, QMCTraits::ValueType(-5.982864479e-05, -0.0001278561155));
      check_matrix_element(mats.dB_nlpp, 0, 3, 0, QMCTraits::ValueType(0.005152945578, -0.004721679656));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(0.0134250846, -0.01230149756));
      check_matrix_element(mats.dB_nlpp, 1, 1, 2, QMCTraits::ValueType(-0.0004642503896, 0.001670370098));
      check_matrix_element(mats.dB_nlpp, 1, 3, 0, QMCTraits::ValueType(0.0005037552235, -0.0004615943827));
    }

    SECTION("mu=1 nu=2")
    {
      const int mu = 1;
      const int nu = 2;

      auto mats         = extract_stress_matrices(sys.elec(), sys.psi(), sys.ham(), twf, mu, nu, KINETIC, NONLOCALECP);
      auto contractions = compute_stress_contractions(twf, mats);
      print_stress_contractions("jastrow", mu, nu, contractions);

      CHECK(std::real(contractions.tr_Minv_Bkin) == Approx(10.42917775));
      CHECK(std::imag(contractions.tr_Minv_Bkin) == Approx(1.731995898e-07));
      CHECK(std::abs(std::real(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::abs(std::imag(contractions.tr_Minv_dM)) < 1e-12);
      CHECK(std::real(contractions.dBkin_minus_XdM) == Approx(0.3839702406));
      CHECK(std::imag(contractions.dBkin_minus_XdM) == Approx(-3.708006826e-07));
      CHECK(std::real(contractions.tr_Minv_Bnlpp) == Approx(-0.001761573861));
      CHECK(std::imag(contractions.tr_Minv_Bnlpp) == Approx(8.035477791e-10));
      CHECK(std::real(contractions.dBnlpp_minus_XdM) == Approx(0.004736592771));
      CHECK(std::imag(contractions.dBnlpp_minus_XdM) == Approx(-3.154213668e-09));

      check_matrix_element(mats.dB_kin, 0, 0, 0, QMCTraits::ValueType(-0.3263574069, 0.2990438003));
      check_matrix_element(mats.dB_kin, 0, 0, 2, QMCTraits::ValueType(-0.5492265439, 1.976113625));
      check_matrix_element(mats.dB_kin, 0, 3, 2, QMCTraits::ValueType(-0.3771821556, 1.35709906));

      check_matrix_element(mats.dB_kin, 1, 0, 0, QMCTraits::ValueType(0.4844007129, -0.443860168));
      check_matrix_element(mats.dB_kin, 1, 1, 2, QMCTraits::ValueType(-0.6258248612, 2.251713907));
      check_matrix_element(mats.dB_kin, 1, 3, 3, QMCTraits::ValueType(-0.4476199336, -2.00478037));

      check_matrix_element(mats.dB_nlpp, 0, 0, 0, QMCTraits::ValueType(-0.009538754172, 0.008740426447));
      check_matrix_element(mats.dB_nlpp, 0, 1, 1, QMCTraits::ValueType(0.0009640501631, 0.002060213712));
      check_matrix_element(mats.dB_nlpp, 0, 3, 0, QMCTraits::ValueType(0.001319127542, -0.001208725664));

      check_matrix_element(mats.dB_nlpp, 1, 0, 0, QMCTraits::ValueType(0.01389067817, -0.01272812397));
      check_matrix_element(mats.dB_nlpp, 1, 1, 2, QMCTraits::ValueType(0.000411015557, -0.001478831407));
      check_matrix_element(mats.dB_nlpp, 1, 3, 1, QMCTraits::ValueType(0.001199289487, 0.002562929538));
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
    {0, 0, 9.255072579, -4.178992318, 0.00284559389, -0.0214943488, {-0.3944350994, 3.713083604, -0.713285183, -0.2224805331, 1.355828989, 1.377372472}, {-0.01139847642, -4.120845254e-05, -9.415958613e-05, -0.001150500225, -2.850414294e-05, -3.198112594e-05}},
    {0, 1, 9.255072579, 0.6706497045, 0.00284559389, 0.02401926087, {0.1843618706, -1.596455764, 1.162618779, -0.169977837, 0.1782100044, 1.990423233}, {-0.01525791523, 0.002729779884, -0.0008346775613, -0.005064015424, 0.002774893937, -0.0008038326762}},
    {1, 0, 9.255072579, 0.6706497045, 0.00284559389, -0.02285563771, {0.1843618706, -1.596455764, 1.162618779, -0.169977837, 0.1782100044, 1.990423233}, {-0.01522695237, -0.002074886729, 0.001593170322, -0.005004156921, -0.00202977188, 0.0016240155}},
    {1, 1, 9.255072579, 0.7809157562, 0.00284559389, 0.01914907993, {-0.4857324491, -0.1807565108, -1.510937609, -0.4194528953, -0.6916325527, -0.08065145219}, {-0.01978243669, -6.845614083e-05, -1.576975211e-05, -0.01831150034, -1.526324902e-05, -9.210779597e-05}},
    {2, 2, 9.255072579, -15.1120686, 0.00284559389, -0.05755979815, {-0.32009361, 3.611309265, -2.749747309, -0.4171933806, -2.618324021, -1.034810509}, {-0.00526544893, -2.905946154e-05, -2.87950665e-05, -0.0169843612, -9.495665074e-05, -1.463549173e-05}},
    {1, 2, 9.255072579, -3.35494091, 0.00284559389, -0.02339792876, {-0.2194229868, 0.9175256371, 0.8807375057, -0.008667091123, 1.236022901, -2.061925577}, {0.01049091591, 0.00206841744, -0.001595981728, -0.01780595697, 0.002031921617, -0.001594875762}}};
const RealStressReference j_references[6] = {
    {0, 0, 10.19918362, -4.816214851, 0.003458005213, -0.02092653665, {-0.9334825888, 4.464137662, -1.176500157, -0.171868941, 1.52903845, 1.49916687}, {-0.0123399912, -0.0005317251802, -0.001153256105, -0.001136527973, -0.0002150160425, -0.0004052117616}},
    {0, 1, 10.19918362, -0.9224504614, 0.003458005213, 0.02304548096, {-0.7953263585, 0.1433174984, 1.789513012, -0.6852965541, 0.3793094445, 1.794546629}, {-0.01639316356, 0.002248362298, -0.000643133475, -0.004899120616, 0.002507284906, -4.910058169e-05}},
    {1, 0, 10.19918362, -0.9224504614, 0.003458005213, -0.02299633117, {-0.7953263585, 0.1433174984, 1.789513012, -0.6852965541, 0.3793094445, 1.794546629}, {-0.0163668742, -0.002932692357, 0.001498804803, -0.004920608397, -0.001668642726, 0.002108506534}},
    {1, 1, 10.19918362, 0.01774673226, 0.003458005213, 0.01242409498, {-0.9237524692, 0.9313484695, -0.2656133732, -0.1941499626, -0.4527880118, 0.233691278}, {-0.02142395847, -0.001026163609, -0.000127913389, -0.01829197158, -5.554867184e-05, -0.001526942559}},
    {2, 2, 10.19918362, -12.66221134, 0.003458005213, -0.06459989023, {0.3105729183, 2.515895578, -3.04028301, -0.4414618579, -2.813158969, -0.312185301}, {-0.006047397896, -0.0003824285484, -0.000241847123, -0.01758906049, -0.00113683366, -4.823049728e-05}},
    {1, 2, 10.19918362, -2.755261616, 0.003458005213, -0.03027476094, {0.7820925511, -0.59863593, 1.073616783, -0.7214432937, 1.509621264, -2.161821549}, {0.01110281813, 0.002875701421, -0.00118309766, -0.01819253257, 0.00176131017, -0.001086330195}}};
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
  // Largest deviation from double precision observed in mixed precision (Clang): 1.3e-3 relative for entries
  // larger than 1e-2, and 7e-8 absolute for the smallest ones; the tolerances are 10x that or more.
  constexpr double ref_eps = 1.5e-2;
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
      // Largest deviation observed in mixed precision (Clang, 100 Ry orbitals): 3.5e-4 absolute, and
      // 1.9e-4 relative for elements larger than 0.1; the tolerances are 10x that or more.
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
    const double ref_dE[3][3] = {{-3.021069136089523e+00, 1.984960092209166e+00, -2.091976845293548e+00},
                                 {1.967388904285605e+00, 4.801905945584493e+00, -2.753713811086225e-01},
                                 {-2.068050230765973e+00, -2.364230927900584e-01, -1.010797403095626e+00}};
#else
    const double ref_dE[3][3] = {{2.413933291467310e+00, 2.221764789621266e+00, 4.034577375302513e-01},
                                 {2.174889891033444e+00, 1.015246340204610e+01, -3.414689686052658e+00},
                                 {3.652568205592722e-01, -3.415044354561085e+00, -1.123159732605098e+01}};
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
    const double ref_dE[3][3] = {{-1.694894692769152e+00, 1.544229151284188e+00, -1.148496821429860e+00},
                                 {1.524431896344237e+00, 5.537044299211512e+00, 3.523559864720479e-01},
                                 {-1.127698514331352e+00, 3.903028495728612e-01, 6.676741965958266e-02}};
#else
    const double ref_dE[3][3] = {{1.777278571131280e+00, 6.276908438317629e-01, 2.591261691645880e+00},
                                 {5.816490317004767e-01, 9.382569393191165e+00, -2.821887223865285e+00},
                                 {2.557986885756533e+00, -2.818696736174229e+00, -8.788780161182785e+00}};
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

} // namespace qmcplusplus

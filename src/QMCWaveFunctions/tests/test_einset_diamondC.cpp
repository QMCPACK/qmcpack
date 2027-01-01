//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Mark Dewing, markdewing@gmail.com, University of Illinois at Urbana-Champaign
//
// File created by: Mark Dewing, markdewing@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "Utilities/for_testing/Catch2Approx.h"
#include "Message/UniformCommunicateError.h"

#include "OhmmsData/Libxml2Doc.h"
#include "OhmmsPETE/OhmmsMatrix.h"
#include "Particle/ParticleSet.h"
#include "Particle/ParticleSetPool.h"
#include "QMCWaveFunctions/WaveFunctionComponent.h"
#include "BsplineFactory/EinsplineSetBuilder.h"
#include "BsplineFactory/EinsplineSpinorSetBuilder.h"
#include <ResourceCollection.h>

#include <stdio.h>
#include <string>
#include <limits>
#include <regex>

using std::string;

namespace qmcplusplus
{
void test_einset_diamond_1x1x1(bool use_offload,
                               int distributed_ranks   = 1,
                               int shared_ranks        = 1,
                               int device_shared_ranks = 1)
{
  Communicate& c(*OHMMS::Controller);

  Lattice lattice;
  // monoO
  // lattice.R(0,0) = {5.10509515, -3.23993545,  0.0, 5.10509515, 3.23993545, 0.0, -6.49690625, 0.0, 7.08268015};

  // diamondC_1x1x1
  lattice.R = {3.37316115, 3.37316115, 0.0, 0.0, 3.37316115, 3.37316115, 3.37316115, 0.0, 3.37316115};

  ParticleSetPool ptcl = ParticleSetPool(c);
  ptcl.createSimulationCellByLattice(lattice);
  auto ions_uptr = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
  auto elec_uptr = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
  ParticleSet& ions_(*ions_uptr);
  ParticleSet& elec_(*elec_uptr);

  ions_.setName("ion");
  ptcl.addParticleSet(std::move(ions_uptr));
  ions_.create({2});
  ions_.R[0] = {0.0, 0.0, 0.0};
  ions_.R[1] = {1.68658058, 1.68658058, 1.68658058};
  ions_.update();

  elec_.setName("elec");
  ptcl.addParticleSet(std::move(elec_uptr));
  elec_.create({2});
  elec_.R[0] = {0.0, 0.0, 0.0};
  elec_.R[1] = {0.0, 1.0, 0.0};
  elec_.update();

  SpeciesSet& tspecies       = elec_.getSpeciesSet();
  int upIdx                  = tspecies.addSpecies("u");
  int chargeIdx              = tspecies.addAttribute("charge");
  tspecies(chargeIdx, upIdx) = -1;

  //diamondC_1x1x1
  // add save_coefs="yes" to create an HDF file of spline coefficients for the eval_bspline_spo.py script
  std::string spo_xml = R"XML(
<sposet_collection type="einspline" href="diamondC_1x1x1.pwscf.h5" tilematrix="1 0 0 0 1 0 0 0 1" twistnum="0" source="ion" meshfactor="1.0" precision="float" gpu="omptarget">
    <sposet name="updet" size="8">
        <coefs_mem distributed_ranks="DISTRIBUTED_RANKS" shared_ranks="HOST_SHARED_RANKS" device_shared_ranks="DEVICE_SHARED_RANKS"/>
    </sposet>
</sposet_collection>)XML";

  if (!use_offload)
    spo_xml = std::regex_replace(spo_xml, std::regex("omptarget"), "no");

  spo_xml = std::regex_replace(spo_xml, std::regex("DISTRIBUTED_RANKS"), std::to_string(distributed_ranks));
  spo_xml = std::regex_replace(spo_xml, std::regex("HOST_SHARED_RANKS"), std::to_string(shared_ranks));
  spo_xml = std::regex_replace(spo_xml, std::regex("DEVICE_SHARED_RANKS"), std::to_string(device_shared_ranks));

  Libxml2Document doc;
  REQUIRE(doc.parseFromString(spo_xml));

  xmlNodePtr root = doc.getRoot();

  xmlNodePtr ein1 = xmlFirstElementChild(root);

  EinsplineSetBuilder einSet(elec_, ptcl.getPool(), c, root);
  auto spo = einSet.createSPOSetFromXML(ein1);
  REQUIRE(spo);
  REQUIRE(spo->isOMPoffload() == use_offload);

  // Test the case where the number of psi values is not the orbital set size
  // or the number of electrons/2
  const int psi_size = 3;
  SPOSet::ValueMatrix psiM(elec_.R.size(), psi_size);
  SPOSet::GradMatrix dpsiM(elec_.R.size(), psi_size);
  SPOSet::ValueMatrix d2psiM(elec_.R.size(), psi_size);
  spo->evaluate_notranspose(elec_, 0, elec_.R.size(), psiM, dpsiM, d2psiM);

  // value
  CHECK(std::real(psiM[0][0]) == Approx(-0.42546836868));
  CHECK(std::real(psiM[0][1]) == Approx(0.0));
  CHECK(std::real(psiM[1][0]) == Approx(-0.8886948824));
  CHECK(std::real(psiM[1][1]) == Approx(1.419412370359));
  // grad
  CHECK(std::real(dpsiM[1][0][0]) == Approx(-0.0000183403));
  CHECK(std::real(dpsiM[1][0][1]) == Approx(0.1655139178));
  CHECK(std::real(dpsiM[1][0][2]) == Approx(-0.0000193077));
  CHECK(std::real(dpsiM[1][1][0]) == Approx(-1.3131694794));
  CHECK(std::real(dpsiM[1][1][1]) == Approx(-1.1174004078));
  CHECK(std::real(dpsiM[1][1][2]) == Approx(-0.8462534547));
  // lapl
  CHECK(std::real(d2psiM[1][0]) == Approx(1.3313053846).epsilon(2e-5));
  CHECK(std::real(d2psiM[1][1]) == Approx(-4.712583065));

  // for vgh
  SPOSet::ValueVector psiV(psiM[1], psi_size);
  SPOSet::GradVector dpsiV(dpsiM[1], psi_size);
  SPOSet::HessVector ddpsiV(psi_size);
  spo->evaluateVGH(elec_, 1, psiV, dpsiV, ddpsiV);

  // Catch default is 100*(float epsilson)
  double eps = 2000 * std::numeric_limits<float>::epsilon();
  //hess
  CHECK(std::real(ddpsiV[1](0, 0)) == Approx(-2.3160984034));
  CHECK(std::real(ddpsiV[1](0, 1)) == Approx(1.8089479397));
  CHECK(std::real(ddpsiV[1](0, 2)) == Approx(0.5608575749));
  CHECK(std::real(ddpsiV[1](1, 0)) == Approx(1.8089479397));
  CHECK(std::real(ddpsiV[1](1, 1)) == Approx(-0.07996207476).epsilon(eps));
  CHECK(std::real(ddpsiV[1](1, 2)) == Approx(0.5237969314));
  CHECK(std::real(ddpsiV[1](2, 0)) == Approx(0.5608575749));
  CHECK(std::real(ddpsiV[1](2, 1)) == Approx(0.5237969314));
  CHECK(std::real(ddpsiV[1](2, 2)) == Approx(-2.316497764));

  SPOSet::HessMatrix hesspsiV(elec_.R.size(), psi_size);
  SPOSet::GGGMatrix d3psiV(elec_.R.size(), psi_size);
  spo->evaluate_notranspose(elec_, 0, elec_.R.size(), psiM, dpsiM, hesspsiV, d3psiV);

  //The reference values for grad_grad_grad_psi.
  /*
  d3psiV(1,0)[0][0]=(0.046337127685546875,-0.046337127685546875)
  d3psiV(1,0)[0][1]=(1.1755813360214233,-1.1755813360214233)
  d3psiV(1,0)[0][2]=(0.066015571355819702,-0.066015541553497314)
  d3psiV(1,0)[0][4]=(0.041470438241958618,-0.041470438241958618)
  d3psiV(1,0)[0][5]=(-0.51674127578735352,0.51674127578735352)
  d3psiV(1,0)[0][8]=(0.065953642129898071,-0.065953642129898071)
  d3psiV(1,0)[1][4]=(-4.8771157264709473,4.8771157264709473)
  d3psiV(1,0)[1][5]=(0.041532635688781738,-0.041532605886459351)
  d3psiV(1,0)[1][8]=(1.1755810976028442,-1.1755810976028442)
  d3psiV(1,0)[2][8]=(0.046399354934692383,-0.046399354934692383)

  d3psiV(1,1)[0][0]=(6.7155771255493164,-7.5906991958618164)
  d3psiV(1,1)[0][1]=(5.545051097869873,-5.0280308723449707)
  d3psiV(1,1)[0][2]=(0.98297119140625,-0.50021600723266602)
  d3psiV(1,1)[0][4]=(-3.1704092025756836,3.8900821208953857)
  d3psiV(1,1)[0][5]=(-1.9537661075592041,1.7758266925811768)
  d3psiV(1,1)[0][8]=(1.9305641651153564,-2.1480715274810791)
  d3psiV(1,1)[1][4]=(3.605137825012207,-3.2767453193664551)
  d3psiV(1,1)[1][5]=(-0.73825764656066895,-0.33745908737182617)
  d3psiV(1,1)[1][8]=(5.5741839408874512,-5.0784988403320312)
  d3psiV(1,1)[2][8]=(3.131234884262085,-1.3596141338348389)
*/

#if 0 //Enable when finite precision issue on Rhea is found.
  CHECK(std::real(d3psiV(1,0)[0][0] ) == Approx(0.0463371276));
  CHECK(std::real(d3psiV(1,0)[0][1] ) == Approx(1.1755813360));
  CHECK(std::real(d3psiV(1,0)[0][2] ) == Approx(0.0660155713));
  CHECK(std::real(d3psiV(1,0)[0][4] ) == Approx(0.0414704382));
  CHECK(std::real(d3psiV(1,0)[0][5] ) == Approx(-0.5167412758));
  CHECK(std::real(d3psiV(1,0)[0][8] ) == Approx(0.0659536421));
  CHECK(std::real(d3psiV(1,0)[1][4] ) == Approx(-4.8771157264));
  CHECK(std::real(d3psiV(1,0)[1][5] ) == Approx(0.0415326356));
  CHECK(std::real(d3psiV(1,0)[1][8] ) == Approx(1.1755810976));
  CHECK(std::real(d3psiV(1,0)[2][8] ) == Approx(0.0463993549));

  CHECK(std::real(d3psiV(1,1)[0][0] ) == Approx(6.7155771255));
  CHECK(std::real(d3psiV(1,1)[0][1] ) == Approx(5.5450510978));
  CHECK(std::real(d3psiV(1,1)[0][2] ) == Approx(0.9829711914));
  CHECK(std::real(d3psiV(1,1)[0][4] ) == Approx(-3.1704092025));
  CHECK(std::real(d3psiV(1,1)[0][5] ) == Approx(-1.9537661075));
  CHECK(std::real(d3psiV(1,1)[0][8] ) == Approx(1.9305641651));
  CHECK(std::real(d3psiV(1,1)[1][4] ) == Approx(3.6051378250));
  CHECK(std::real(d3psiV(1,1)[1][5] ) == Approx(-0.7382576465));
  CHECK(std::real(d3psiV(1,1)[1][8] ) == Approx(5.5741839408));
  CHECK(std::real(d3psiV(1,1)[2][8] ) == Approx(3.1312348842));
#endif

  // Test the batched interface
  ParticleSet elec_2(elec_);
  // interchange positions
  elec_2.R[0] = elec_.R[1];
  elec_2.R[1] = elec_.R[0];
  RefVectorWithLeader<ParticleSet> p_list(elec_);
  p_list.push_back(elec_);
  p_list.push_back(elec_2);

  std::unique_ptr<SPOSet> spo_2(spo->makeClone());
  RefVectorWithLeader<SPOSet> spo_list(*spo);
  spo_list.push_back(*spo);
  spo_list.push_back(*spo_2);

  ResourceCollection pset_res("test_pset_res");
  ResourceCollection spo_res("test_spo_res");

  elec_.createResource(pset_res);
  spo->createResource(spo_res);

  ResourceCollectionTeamLock<ParticleSet> mw_pset_lock(pset_res, p_list);
  ResourceCollectionTeamLock<SPOSet> mw_sposet_lock(spo_res, spo_list);

  const int ne = elec_.R.size();
  SPOSet::ValueMatrix psi(ne, psi_size);
  SPOSet::GradMatrix dpsi(ne, psi_size);
  SPOSet::ValueMatrix d2psi(ne, psi_size);
  SPOSet::ValueMatrix psi_2(ne, psi_size);
  SPOSet::GradMatrix dpsi_2(ne, psi_size);
  SPOSet::ValueMatrix d2psi_2(ne, psi_size);

  RefVector<SPOSet::ValueMatrix> psi_v_list;
  RefVector<SPOSet::GradMatrix> dpsi_v_list;
  RefVector<SPOSet::ValueMatrix> d2psi_v_list;

  psi_v_list.push_back(psi);
  psi_v_list.push_back(psi_2);
  dpsi_v_list.push_back(dpsi);
  dpsi_v_list.push_back(dpsi_2);
  d2psi_v_list.push_back(d2psi);
  d2psi_v_list.push_back(d2psi_2);
  spo->mw_evaluate_notranspose(spo_list, p_list, 0, elec_.R.size(), psi_v_list, dpsi_v_list, d2psi_v_list);

  CHECK(std::real(psi_v_list[0].get()[0][0]) == Approx(-0.42546836868));
  CHECK(std::real(psi_v_list[0].get()[1][0]) == Approx(-0.8886948824));
  // Second particle set had particle positions flipped
  CHECK(std::real(psi_v_list[1].get()[0][0]) == Approx(-0.8886948824));
  CHECK(std::real(psi_v_list[1].get()[1][0]) == Approx(-0.42546836868));

  const size_t nw = 2;
  std::vector<SPOSet::ValueType> ratio_v(nw);
  std::vector<SPOSet::GradType> grads_v(nw);

  Vector<SPOSet::ValueType, OffloadPinnedAllocator<SPOSet::ValueType>> inv_row(5);
  inv_row = {0.1, 0.2, 0.3, 0.4, 0.5};
  inv_row.updateTo();

  std::vector<const SPOSet::ValueType*> inv_row_ptr(nw, use_offload ? inv_row.device_data() : inv_row.data());

  SPOSet::OffloadMWVGLArray phi_vgl_v;
  phi_vgl_v.resize(QMCTraits::DIM_VGL, nw, 5);
  spo->mw_evaluateVGLandDetRatioGrads(spo_list, p_list, 0, inv_row_ptr, phi_vgl_v, ratio_v, grads_v);
#if defined(QMC_COMPLEX)
  CHECK(ratio_v[0] == ComplexApprox(std::complex{-0.0425468, 0.0425468}));
  CHECK(grads_v[0][0] == ComplexApprox(std::complex{99.0451, 2.22151}));
  CHECK(grads_v[0][1] == ComplexApprox(std::complex{52.8267, -6.65955}));
  CHECK(grads_v[0][2] == ComplexApprox(std::complex{156.207, 4.43802}));
  CHECK(ratio_v[1] == ComplexApprox(std::complex{-0.523449, 0.641483}));
  CHECK(grads_v[1][0] == ComplexApprox(std::complex{1.59725, 0.227989}));
  CHECK(grads_v[1][1] == ComplexApprox(std::complex{-0.543437, 0.0247015}));
  CHECK(grads_v[1][2] == ComplexApprox(std::complex{2.15262, 0.306102}));
#else
  CHECK(std::real(ratio_v[0]) == Approx(-0.0425468457));
  CHECK(std::real(grads_v[0][0]) == Approx(101.2666081556));
  CHECK(std::real(grads_v[0][1]) == Approx(46.1671284048));
  CHECK(std::real(grads_v[0][2]) == Approx(160.644753288));
  CHECK(std::real(ratio_v[1]) == Approx(-0.5234490454));
  CHECK(std::real(grads_v[1][0]) == Approx(1.8766445844));
  CHECK(std::real(grads_v[1][1]) == Approx(-0.513164153));
  CHECK(std::real(grads_v[1][2]) == Approx(2.5277422458));
#endif
#if 0
  // Dump values of the orbitals
  int orbSize= spo->getOrbitalSetSize();
  int basisSize= spo->getBasisSetSize();
  printf("orb size = %d basis set size = %d\n",orbSize, basisSize);

  FILE *fspo = fopen("spo.dat", "w");
  for (int ix = 0; ix < 30; ix++) {
    for (int iy = 0; iy < 30; iy++) {
      for (int iz = 0; iz < 30; iz++) {
        double x = 0.1*ix - 1.5;
        double y = 0.1*iy - 1.5;
        double z = 0.1*iz - 1.5;
        elec_.R[0] = {x, y, z};
        elec_.update();
        SPOSet::ValueVector orbs(orbSize);
        spo->evaluate(elec_, 0, orbs);
        fprintf(fspo, "%g %g %g",x,y,z);
        for (int j = 0; j < orbSize; j++) {
          fprintf(fspo, " %g ",orbs[j]);
        }
        fprintf(fspo, "\n");
      }
    }
  }
  fclose(fspo);

#endif
}

TEST_CASE("Einspline SPO from HDF diamond_1x1x1", "[wavefunction]")
{
  test_einset_diamond_1x1x1(true);
  test_einset_diamond_1x1x1(false);

  Communicate& c(*OHMMS::Controller);

  if (c.size() % 2 == 0)
  {
    test_einset_diamond_1x1x1(true, 2, 1);
    test_einset_diamond_1x1x1(false, 2, 1);
    test_einset_diamond_1x1x1(true, 1, 2);
    test_einset_diamond_1x1x1(false, 1, 2);
  }
  if (c.size() % 6 == 0)
  {
    test_einset_diamond_1x1x1(true, 2, 3);
    test_einset_diamond_1x1x1(false, 2, 3);
    test_einset_diamond_1x1x1(true, 2, 3, 3);
    test_einset_diamond_1x1x1(true, 3, 2);
    test_einset_diamond_1x1x1(false, 3, 2);
  }
}

// Strain derivatives of the orbitals under the strained-coordinate convention phi_eps(r') = phi(r):
//   d phi / d e_{mu,nu} = 0,  d (d_lambda phi) / d e_{mu,nu} = -delta_{lambda,mu} d_nu phi,
//   d (laplacian phi) / d e_{mu,nu} = -2 d_mu d_nu phi.
// The single-component and all-components entry points of SPOSet must reproduce this exactly.
void test_einset_diamond_strain(bool use_offload)
{
  using ValueMatrix = SPOSet::ValueMatrix;
  using GradMatrix  = SPOSet::GradMatrix;
  using ValueType   = SPOSet::ValueType;

  Communicate& c(*OHMMS::Controller);

  Lattice lattice;
  lattice.R = {3.37316115, 3.37316115, 0.0, 0.0, 3.37316115, 3.37316115, 3.37316115, 0.0, 3.37316115};

  ParticleSetPool ptcl = ParticleSetPool(c);
  ptcl.createSimulationCellByLattice(lattice);
  auto ions_uptr = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
  auto elec_uptr = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
  ParticleSet& ions_(*ions_uptr);
  ParticleSet& elec_(*elec_uptr);

  ions_.setName("ion");
  ptcl.addParticleSet(std::move(ions_uptr));
  ions_.create({2});
  ions_.R[0] = {0.0, 0.0, 0.0};
  ions_.R[1] = {1.68658058, 1.68658058, 1.68658058};
  ions_.update();

  elec_.setName("elec");
  ptcl.addParticleSet(std::move(elec_uptr));
  elec_.create({2});
  elec_.R[0] = {0.1, 0.2, 0.3};
  elec_.R[1] = {0.0, 1.0, 0.5};
  elec_.update();

  SpeciesSet& tspecies       = elec_.getSpeciesSet();
  int upIdx                  = tspecies.addSpecies("u");
  int chargeIdx              = tspecies.addAttribute("charge");
  tspecies(chargeIdx, upIdx) = -1;

  std::string spo_xml = R"XML(
<sposet_collection type="einspline" href="diamondC_1x1x1.pwscf.h5" tilematrix="1 0 0 0 1 0 0 0 1" twistnum="0" source="ion" meshfactor="1.0" precision="float" gpu="omptarget">
    <sposet name="updet" size="8"/>
</sposet_collection>)XML";
  if (!use_offload)
    spo_xml = std::regex_replace(spo_xml, std::regex("omptarget"), "no");

  Libxml2Document doc;
  REQUIRE(doc.parseFromString(spo_xml));
  xmlNodePtr root = doc.getRoot();
  xmlNodePtr ein1 = xmlFirstElementChild(root);

  EinsplineSetBuilder einSet(elec_, ptcl.getPool(), c, root);
  auto spo = einSet.createSPOSetFromXML(ein1);
  REQUIRE(spo);
  REQUIRE(spo->isOMPoffload() == use_offload);

  const int nel   = elec_.R.size();
  const int norbs = spo->getOrbitalSetSize();

  // reference orbital derivatives
  SPOSet::ValueVector psiV(norbs);
  SPOSet::GradVector gradV(norbs);
  SPOSet::HessVector hessV(norbs);

  // all-components output, filled once and compared with every single-component call
  SPOSet::StrainValueMatrices dphi_all, dlapl_all;
  SPOSet::StrainGradMatrices dgrad_all;
  for (int comp = 0; comp < OHMMS_DIM * OHMMS_DIM; ++comp)
  {
    dphi_all[comp].resize(nel, norbs);
    dlapl_all[comp].resize(nel, norbs);
    dgrad_all[comp].resize(nel, norbs);
  }
  spo->evaluateGradStrainAll(elec_, 0, nel, dphi_all, dgrad_all, dlapl_all);

  for (int mu = 0; mu < OHMMS_DIM; ++mu)
    for (int nu = 0; nu < OHMMS_DIM; ++nu)
    {
      CAPTURE(mu, nu);
      const int comp = mu * OHMMS_DIM + nu;

      ValueMatrix dphi(nel, norbs), dlapl(nel, norbs);
      GradMatrix dgrad(nel, norbs);
      spo->evaluateGradStrain(elec_, 0, nel, mu, nu, dphi, dgrad, dlapl);

      // values-only overload: must overwrite stale data with zeros
      ValueMatrix dphi_only(nel, norbs);
      dphi_only = ValueType(1.0);
      spo->evaluateGradStrain(elec_, 0, nel, mu, nu, dphi_only);

      for (int iel = 0; iel < nel; ++iel)
      {
        spo->evaluateVGH(elec_, iel, psiV, gradV, hessV);
        for (int iorb = 0; iorb < norbs; ++iorb)
        {
          CAPTURE(iel, iorb);
          // the definition, from the orbital gradient and Hessian
          CHECK(dphi(iel, iorb) == ValueType(0.0));
          CHECK(dphi_only(iel, iorb) == ValueType(0.0));
          for (int lambda = 0; lambda < OHMMS_DIM; ++lambda)
          {
            CAPTURE(lambda);
            if (lambda == mu)
              CHECK(dgrad(iel, iorb)[lambda] == -gradV[iorb][nu]);
            else
              CHECK(dgrad(iel, iorb)[lambda] == ValueType(0.0));
          }
          CHECK(dlapl(iel, iorb) == ValueType(-2.0) * hessV[iorb](mu, nu));

          // the all-components entry point reproduces the single-component call exactly
          CHECK(dphi_all[comp](iel, iorb) == dphi(iel, iorb));
          CHECK(dlapl_all[comp](iel, iorb) == dlapl(iel, iorb));
          for (int lambda = 0; lambda < OHMMS_DIM; ++lambda)
            CHECK(dgrad_all[comp](iel, iorb)[lambda] == dgrad(iel, iorb)[lambda]);
        }
      }
    }
}

TEST_CASE("Einspline SPO strain derivatives", "[wavefunction]")
{
  test_einset_diamond_strain(true);
  test_einset_diamond_strain(false);
}

TEST_CASE("Einspline SPO from HDF diamond_2x1x1 5 electrons", "[wavefunction]")
{
  Communicate& c(*OHMMS::Controller);

  Lattice lattice;
  // diamondC_2x1x1
  lattice.R = {6.7463223, 6.7463223, 0.0, 0.0, 3.37316115, 3.37316115, 3.37316115, 0.0, 3.37316115};

  ParticleSetPool ptcl = ParticleSetPool(c);
  ptcl.createSimulationCellByLattice(lattice);
  auto ions_uptr = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
  auto elec_uptr = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
  ParticleSet& ions_(*ions_uptr);
  ParticleSet& elec_(*elec_uptr);

  ions_.setName("ion");
  ptcl.addParticleSet(std::move(ions_uptr));
  ions_.create({4});
  ions_.R[0] = {0.0, 0.0, 0.0};
  ions_.R[1] = {1.68658058, 1.68658058, 1.68658058};
  ions_.R[2] = {3.37316115, 3.37316115, 0.0};
  ions_.R[3] = {5.05974173, 5.05974173, 1.68658058};
  ions_.update();

  elec_.setName("elec");
  ptcl.addParticleSet(std::move(elec_uptr));
  elec_.create({5});
  elec_.R[0] = {0.0, 0.0, 0.0};
  elec_.R[1] = {0.0, 1.0, 0.0};
  elec_.R[2] = {0.0, 1.1, 0.0};
  elec_.R[3] = {0.0, 1.2, 0.0};
  elec_.R[4] = {0.0, 1.3, 0.0};
  elec_.update();

  SpeciesSet& tspecies       = elec_.getSpeciesSet();
  int upIdx                  = tspecies.addSpecies("u");
  int chargeIdx              = tspecies.addAttribute("charge");
  tspecies(chargeIdx, upIdx) = -1;

  //diamondC_2x1x1
  const char* spo_xml = R"(
<sposet_collection type="einspline" href="diamondC_2x1x1.pwscf.h5" tilematrix="2 0 0 0 1 0 0 0 1" twistnum="0" source="ion" meshfactor="1.0" precision="float">
  <sposet name="updet" size="5"/>
</sposet_collection>
)";

  Libxml2Document doc;
  REQUIRE(doc.parseFromString(spo_xml));

  xmlNodePtr root = doc.getRoot();

  xmlNodePtr ein1 = xmlFirstElementChild(root);

  EinsplineSetBuilder einSet(elec_, ptcl.getPool(), c, root);
  auto spo = einSet.createSPOSetFromXML(ein1);
  REQUIRE(spo);

  // for vgl
  SPOSet::ValueMatrix psiM(elec_.R.size(), spo->getOrbitalSetSize());
  SPOSet::GradMatrix dpsiM(elec_.R.size(), spo->getOrbitalSetSize());
  SPOSet::ValueMatrix d2psiM(elec_.R.size(), spo->getOrbitalSetSize());
  spo->evaluate_notranspose(elec_, 0, elec_.R.size(), psiM, dpsiM, d2psiM);

  // real part
  // due to the different ordering of bands skip the tests on CUDA+Real builds
  // checking evaluations, reference values are not independently generated.
  // value
  CHECK(std::real(psiM[1][0]) == Approx(0.9008999467));
  CHECK(std::real(psiM[1][1]) == Approx(1.2383049726));
  // grad
  CHECK(std::real(dpsiM[1][0][0]) == Approx(0.0025820041));
  CHECK(std::real(dpsiM[1][0][1]) == Approx(-0.1880052537));
  CHECK(std::real(dpsiM[1][0][2]) == Approx(-0.0025404284));
  CHECK(std::real(dpsiM[1][1][0]) == Approx(0.1069662273));
  CHECK(std::real(dpsiM[1][1][1]) == Approx(-0.4364597797));
  CHECK(std::real(dpsiM[1][1][2]) == Approx(-0.106951952));
  // lapl
  CHECK(std::real(d2psiM[1][0]) == Approx(-1.3757134676));
  CHECK(std::real(d2psiM[1][1]) == Approx(-2.4803137779));

#if defined(QMC_COMPLEX)
  // imaginary part
  // value
  CHECK(std::imag(psiM[1][0]) == Approx(0.9008999467));
  CHECK(std::imag(psiM[1][1]) == Approx(1.2383049726));
  // grad
  CHECK(std::imag(dpsiM[1][0][0]) == Approx(0.0025820041));
  CHECK(std::imag(dpsiM[1][0][1]) == Approx(-0.1880052537));
  CHECK(std::imag(dpsiM[1][0][2]) == Approx(-0.0025404284));
  CHECK(std::imag(dpsiM[1][1][0]) == Approx(0.1069453433));
  CHECK(std::imag(dpsiM[1][1][1]) == Approx(-0.43649593));
  CHECK(std::imag(dpsiM[1][1][2]) == Approx(-0.1069145575));
  // lapl
  CHECK(std::imag(d2psiM[1][0]) == Approx(-1.3757134676));
  CHECK(std::imag(d2psiM[1][1]) == Approx(-2.4919104576));
#endif

  // test batched interfaces
  ParticleSet elec_2(elec_);
  // interchange positions
  elec_2.R[0] = elec_.R[1];
  elec_2.R[1] = elec_.R[0];
  RefVectorWithLeader<ParticleSet> p_list(elec_);
  p_list.push_back(elec_);
  p_list.push_back(elec_2);

  std::unique_ptr<SPOSet> spo_2(spo->makeClone());
  RefVectorWithLeader<SPOSet> spo_list(*spo);
  spo_list.push_back(*spo);
  spo_list.push_back(*spo_2);

  ResourceCollection pset_res("test_pset_res");
  ResourceCollection spo_res("test_spo_res");

  elec_.createResource(pset_res);
  spo->createResource(spo_res);

  ResourceCollectionTeamLock<ParticleSet> mw_pset_lock(pset_res, p_list);
  ResourceCollectionTeamLock<SPOSet> mw_sposet_lock(spo_res, spo_list);

  SPOSet::ValueVector psi(spo->getOrbitalSetSize());
  SPOSet::GradVector dpsi(spo->getOrbitalSetSize());
  SPOSet::ValueVector d2psi(spo->getOrbitalSetSize());
  SPOSet::ValueVector psi_2(spo->getOrbitalSetSize());
  SPOSet::GradVector dpsi_2(spo->getOrbitalSetSize());
  SPOSet::ValueVector d2psi_2(spo->getOrbitalSetSize());

  RefVector<SPOSet::ValueVector> psi_v_list;
  RefVector<SPOSet::GradVector> dpsi_v_list;
  RefVector<SPOSet::ValueVector> d2psi_v_list;

  psi_v_list.push_back(psi);
  psi_v_list.push_back(psi_2);
  dpsi_v_list.push_back(dpsi);
  dpsi_v_list.push_back(dpsi_2);
  d2psi_v_list.push_back(d2psi);
  d2psi_v_list.push_back(d2psi_2);

  spo->mw_evaluateVGL(spo_list, p_list, 0, psi_v_list, dpsi_v_list, d2psi_v_list);
  // real part
  // due to the different ordering of bands skip the tests on CUDA+Real builds
  // checking evaluations, reference values are not independently generated.
  // value
  CHECK(std::real(psi_v_list[1].get()[0]) == Approx(0.9008999467));
  CHECK(std::real(psi_v_list[1].get()[1]) == Approx(1.2383049726));
  // grad
  CHECK(std::real(dpsi_v_list[1].get()[0][0]) == Approx(0.0025820041));
  CHECK(std::real(dpsi_v_list[1].get()[0][1]) == Approx(-0.1880052537));
  CHECK(std::real(dpsi_v_list[1].get()[0][2]) == Approx(-0.0025404284));
  CHECK(std::real(dpsi_v_list[1].get()[1][0]) == Approx(0.1069662273));
  CHECK(std::real(dpsi_v_list[1].get()[1][1]) == Approx(-0.4364597797));
  CHECK(std::real(dpsi_v_list[1].get()[1][2]) == Approx(-0.106951952));
  // lapl
  CHECK(std::real(d2psi_v_list[1].get()[0]) == Approx(-1.3757134676));
  CHECK(std::real(d2psi_v_list[1].get()[1]) == Approx(-2.4803137779));

#if defined(QMC_COMPLEX)
  // imaginary part
  // value
  CHECK(std::imag(psi_v_list[1].get()[0]) == Approx(0.9008999467));
  CHECK(std::imag(psi_v_list[1].get()[1]) == Approx(1.2383049726));
  // grad
  CHECK(std::imag(dpsi_v_list[1].get()[0][0]) == Approx(0.0025820041));
  CHECK(std::imag(dpsi_v_list[1].get()[0][1]) == Approx(-0.1880052537));
  CHECK(std::imag(dpsi_v_list[1].get()[0][2]) == Approx(-0.0025404284));
  CHECK(std::imag(dpsi_v_list[1].get()[1][0]) == Approx(0.1069453433));
  CHECK(std::imag(dpsi_v_list[1].get()[1][1]) == Approx(-0.43649593));
  CHECK(std::imag(dpsi_v_list[1].get()[1][2]) == Approx(-0.1069145575));
  // lapl
  CHECK(std::imag(d2psi_v_list[1].get()[0]) == Approx(-1.3757134676));
  CHECK(std::imag(d2psi_v_list[1].get()[1]) == Approx(-2.4919104576));
#endif

  const size_t nw = 2;
  std::vector<SPOSet::ValueType> ratio_v(nw);
  std::vector<SPOSet::GradType> grads_v(nw);

  Vector<SPOSet::ValueType, OffloadPinnedAllocator<SPOSet::ValueType>> inv_row(5);
  inv_row = {0.1, 0.2, 0.3, 0.4, 0.5};
  inv_row.updateTo();

  std::vector<const SPOSet::ValueType*> inv_row_ptr(nw, inv_row.device_data());

  SPOSet::OffloadMWVGLArray phi_vgl_v;
  phi_vgl_v.resize(QMCTraits::DIM_VGL, nw, 5);
  spo->mw_evaluateVGLandDetRatioGrads(spo_list, p_list, 0, inv_row_ptr, phi_vgl_v, ratio_v, grads_v);
#if !defined(QMC_COMPLEX)
  CHECK(std::real(ratio_v[0]) == Approx(0.2365307168));
  CHECK(std::real(grads_v[0][0]) == Approx(-5.4095164399));
  CHECK(std::real(grads_v[0][1]) == Approx(14.37990087));
  CHECK(std::real(grads_v[0][2]) == Approx(16.9374788259));
  CHECK(std::real(ratio_v[1]) == Approx(1.0560744941));
  CHECK(std::real(grads_v[1][0]) == Approx(-0.0863436466));
  CHECK(std::real(grads_v[1][1]) == Approx(-0.7499371447));
  CHECK(std::real(grads_v[1][2]) == Approx(0.8570534314));
#endif
}

TEST_CASE("EinsplineSetBuilder CheckLattice", "[wavefunction]")
{
  Communicate& c(*OHMMS::Controller);

  Lattice lattice;
  lattice.R       = 0.0;
  lattice.R(0, 0) = 1.0;
  lattice.R(1, 1) = 1.0;
  lattice.R(2, 2) = 1.0;

  const SimulationCell simulation_cell(lattice);
  auto elec_ptr = std::make_unique<ParticleSet>(simulation_cell);
  auto& elec(*elec_ptr);

  elec.setName("elec");
  std::vector<int> agroup(2);
  agroup[0] = 1;
  agroup[1] = 1;
  elec.create(agroup);
  elec.R[0] = {0.0, 0.0, 0.0};
  elec.R[1] = {0.0, 1.0, 0.0};

  EinsplineSetBuilder::PSetMap ptcl_map;
  ptcl_map.emplace(elec_ptr->getName(), std::move(elec_ptr));

  xmlNodePtr cur = NULL;
  EinsplineSetBuilder esb(elec, ptcl_map, c, cur);

  esb.SuperLattice       = 0.0;
  esb.SuperLattice(0, 0) = 1.0;
  esb.SuperLattice(1, 1) = 1.0;
  esb.SuperLattice(2, 2) = 1.0;

  REQUIRE(esb.CheckLattice());

  esb.SuperLattice(0, 0) = 1.1;
  REQUIRE_FALSE(esb.CheckLattice());
}

TEST_CASE("EinsplineSetBuilder throws", "[wavefunction]")
{
  Communicate& c(*OHMMS::Controller);

  Lattice lattice;
  lattice.R = {3.37316115, 3.37316115, 0.0, 0.0, 3.37316115, 3.37316115, 3.37316115, 0.0, 3.37316115};

  ParticleSetPool ptcl = ParticleSetPool(c);
  ptcl.createSimulationCellByLattice(lattice);
  auto ions_uptr = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
  auto elec_uptr = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
  ParticleSet& ions_(*ions_uptr);
  ParticleSet& elec_(*elec_uptr);

  ions_.setName("ion");
  ptcl.addParticleSet(std::move(ions_uptr));
  ions_.create({2});
  ions_.R[0] = {0.0, 0.0, 0.0};
  ions_.R[1] = {1.68658058, 1.68658058, 1.68658058};
  ions_.update();

  elec_.setName("elec");
  ptcl.addParticleSet(std::move(elec_uptr));
  elec_.create({1, 1});
  elec_.R[0] = {0.0, 0.0, 0.0};
  elec_.R[1] = {0.0, 1.0, 0.0};
  elec_.update();

  SECTION("Non-positive orbital set size")
  {
    const char* spo_xml = R"(
      <sposet_collection type="einspline" href="diamondC_1x1x1.pwscf.h5" tilematrix="1 0 0 0 1 0 0 0 1" twistnum="0" source="ion" meshfactor="1.0" precision="float">
        <sposet name="updet" size="0"/>
      </sposet_collection>
    )";
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(spo_xml));
    EinsplineSetBuilder einSet(elec_, ptcl.getPool(), c, doc.getRoot());
    CHECK_THROWS_MATCHES(einSet.createSPOSetFromXML(xmlFirstElementChild(doc.getRoot())), UniformCommunicateError,
                         Catch::Matchers::Message("Non-positive orbital set size! Please correct attribute \"size\"."));
  }

  SECTION("Missing source particleset")
  {
    const char* spo_xml = R"(
      <sposet_collection type="einspline" href="diamondC_1x1x1.pwscf.h5" tilematrix="1 0 0 0 1 0 0 0 1" twistnum="0" source="nonexistent_ion" meshfactor="1.0" precision="float">
        <sposet name="updet" size="4"/>
      </sposet_collection>
    )";
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(spo_xml));
    EinsplineSetBuilder einSet(elec_, ptcl.getPool(), c, doc.getRoot());
    CHECK_THROWS_MATCHES(einSet.createSPOSetFromXML(xmlFirstElementChild(doc.getRoot())), UniformCommunicateError,
                         Catch::Matchers::Message("Einspline needs the source particleset"));
  }

  SECTION("First SPO set must have spindataset 0")
  {
    const char* spo_xml = R"(
      <sposet_collection type="einspline" href="diamondC_1x1x1.pwscf.h5" tilematrix="1 0 0 0 1 0 0 0 1" twistnum="0" source="ion" meshfactor="1.0" precision="float">
        <sposet name="updet" size="4" spindataset="1"/>
      </sposet_collection>
    )";
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(spo_xml));
    EinsplineSetBuilder einSet(elec_, ptcl.getPool(), c, doc.getRoot());
    CHECK_THROWS_MATCHES(einSet.createSPOSetFromXML(xmlFirstElementChild(doc.getRoot())), UniformCommunicateError,
                         Catch::Matchers::Message("The first SPO set must have spindataset=\"0\""));
  }

  SECTION("Unsupported occupation mode")
  {
    const char* spo_xml = R"(
      <sposet_collection type="einspline" href="diamondC_1x1x1.pwscf.h5" tilematrix="1 0 0 0 1 0 0 0 1" twistnum="0" source="ion" meshfactor="1.0" precision="float">
        <sposet name="updet" size="4">
          <occupation mode="unsupported_mode"/>
        </sposet>
      </sposet_collection>
    )";
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(spo_xml));
    EinsplineSetBuilder einSet(elec_, ptcl.getPool(), c, doc.getRoot());
    CHECK_THROWS_MATCHES(einSet.createSPOSetFromXML(xmlFirstElementChild(doc.getRoot())), UniformCommunicateError,
                         Catch::Matchers::Message("EinsplineSetBuilder::createSPOSet Only ground state occupation currently supported in EinsplineSetBuilder."));
  }

  SECTION("Truncate feature removed")
  {
    const char* spo_xml = R"(
      <sposet_collection type="einspline" href="diamondC_1x1x1.pwscf.h5" tilematrix="1 0 0 0 1 0 0 0 1" twistnum="0" source="ion" meshfactor="1.0" precision="float" truncate="yes">
        <sposet name="updet" size="4"/>
      </sposet_collection>
    )";
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(spo_xml));
    EinsplineSetBuilder einSet(elec_, ptcl.getPool(), c, doc.getRoot());
    CHECK_THROWS_MATCHES(einSet.createSPOSetFromXML(xmlFirstElementChild(doc.getRoot())), UniformCommunicateError,
                         Catch::Matchers::Message("The 'truncate' feature of spline SPO has been removed. Please use hybrid orbital representation."));
  }

  SECTION("Twistnum outside acceptable range")
  {
    const char* spo_xml = R"(
      <sposet_collection type="einspline" href="diamondC_1x1x1.pwscf.h5" tilematrix="1 0 0 0 1 0 0 0 1" twistnum="10" source="ion" meshfactor="1.0" precision="float">
        <sposet name="updet" size="4"/>
      </sposet_collection>
    )";
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(spo_xml));
    EinsplineSetBuilder einSet(elec_, ptcl.getPool(), c, doc.getRoot());
    CHECK_THROWS_MATCHES(einSet.createSPOSetFromXML(xmlFirstElementChild(doc.getRoot())), UniformCommunicateError,
                         Catch::Matchers::Message("AnalyzeTwists2. twistnum input value 10 is outside the acceptable range [0, 1).\n"));
  }

  SECTION("Input twist not found in super twists")
  {
    const char* spo_xml = R"(
      <sposet_collection type="einspline" href="diamondC_1x1x1.pwscf.h5" tilematrix="1 0 0 0 1 0 0 0 1" twist="0.1 0.2 0.3" source="ion" meshfactor="1.0" precision="float">
        <sposet name="updet" size="4"/>
      </sposet_collection>
    )";
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(spo_xml));
    EinsplineSetBuilder einSet(elec_, ptcl.getPool(), c, doc.getRoot());
    CHECK_THROWS_MATCHES(einSet.createSPOSetFromXML(xmlFirstElementChild(doc.getRoot())), UniformCommunicateError,
                         Catch::Matchers::Message("AnalyzeTwists2. Input twist [   0.10000   0.20000   0.30000] not found in the list of super twists above.\n"));
  }

  SECTION("Orbital H5 file contains no spin down data")
  {
    const char* spo_xml = R"(
      <sposet_collection type="einspline" href="diamondC_1x1x1.pwscf.h5" tilematrix="1 0 0 0 1 0 0 0 1" twistnum="0" source="ion" meshfactor="1.0" precision="float">
        <sposet name="updet" size="4" spindataset="0"/>
        <sposet name="downdet" size="4" spindataset="1"/>
      </sposet_collection>
    )";
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(spo_xml));
    EinsplineSetBuilder einSet(elec_, ptcl.getPool(), c, doc.getRoot());
    xmlNodePtr spo1 = xmlFirstElementChild(doc.getRoot());
    auto spo_up = einSet.createSPOSetFromXML(spo1);
    REQUIRE(spo_up);
    xmlNodePtr spo2 = xmlNextElementSibling(spo1);
    CHECK_THROWS_MATCHES(einSet.createSPOSetFromXML(spo2), UniformCommunicateError,
                         Catch::Matchers::MessageMatches(Catch::Matchers::ContainsSubstring("Orbital H5 file contains no spin down data")));
  }

  SECTION("spindataset must be non-negative and smaller than number of groups in target particleset")
  {
    const char* spo_xml = R"(
      <sposet_collection type="einspline" href="diamondC_1x1x1.pwscf.h5" tilematrix="1 0 0 0 1 0 0 0 1" twistnum="0" source="ion" meshfactor="1.0" precision="float">
        <sposet name="updet" size="4" spindataset="0"/>
        <sposet name="downdet" size="4" spindataset="2"/>
      </sposet_collection>
    )";
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(spo_xml));
    EinsplineSetBuilder einSet(elec_, ptcl.getPool(), c, doc.getRoot());
    xmlNodePtr spo1 = xmlFirstElementChild(doc.getRoot());
    auto spo_up = einSet.createSPOSetFromXML(spo1);
    REQUIRE(spo_up);
    xmlNodePtr spo2 = xmlNextElementSibling(spo1);
    CHECK_THROWS_MATCHES(einSet.createSPOSetFromXML(xmlNextElementSibling(spo1)), UniformCommunicateError,
                         Catch::Matchers::Message(
                             "spindataset must be non-negative and smaller than number of groups in target particleset."));
  }
}

TEST_CASE("BsplineSet explicit SP/DP precision APIs", "[wavefunction]")
{
  using SPValue = SPOSet::SPValue;
  using DPValue = SPOSet::DPValue;

  auto run_check = [](const std::string& spo_xml, const Lattice& lattice, bool is_2x1x1, bool with_hybrid_species) {
    Communicate& c(*OHMMS::Controller);
    ParticleSetPool ptcl(c);
    ptcl.createSimulationCellByLattice(lattice);
    auto ions_uptr = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
    auto elec_uptr = std::make_unique<ParticleSet>(ptcl.getSimulationCell());
    ParticleSet& ions_(*ions_uptr);
    ParticleSet& elec_(*elec_uptr);

    ions_.setName("ion");
    ptcl.addParticleSet(std::move(ions_uptr));
    if (is_2x1x1)
    {
      ions_.create({4});
      ions_.R[0] = {0.0, 0.0, 0.0};
      ions_.R[1] = {1.68658058, 1.68658058, 1.68658058};
      ions_.R[2] = {3.37316115, 3.37316115, 0.0};
      ions_.R[3] = {5.05974173, 5.05974173, 1.68658058};
    }
    else
    {
      ions_.create({2});
      ions_.R[0] = {0.0, 0.0, 0.0};
      ions_.R[1] = {1.68658058, 1.68658058, 1.68658058};
    }
    if (with_hybrid_species)
    {
      SpeciesSet& ion_species = ions_.getSpeciesSet();
      int C_Idx               = ion_species.addSpecies("C");
      int C_chargeIdx         = ion_species.addAttribute("charge");
      int cutoffIdx           = ion_species.addAttribute("cutoff_radius");
      int lmaxIdx             = ion_species.addAttribute("lmax");
      ion_species(C_chargeIdx, C_Idx) = 4;
      ion_species(cutoffIdx, C_Idx)   = 0.9;
      ion_species(lmaxIdx, C_Idx)     = 3;
    }
    ions_.update();

    elec_.setName("elec");
    ptcl.addParticleSet(std::move(elec_uptr));
    elec_.create({3});
    elec_.R[0] = {0.4, 0.0, 0.0};
    elec_.R[1] = {0.0, 1.0, 0.0};
    elec_.R[2] = {0.0, 0.5, 0.5};
    elec_.update();
    SpeciesSet& tspecies       = elec_.getSpeciesSet();
    int upIdx                  = tspecies.addSpecies("u");
    int chargeIdx              = tspecies.addAttribute("charge");
    tspecies(chargeIdx, upIdx) = -1;

    Libxml2Document doc;
    REQUIRE(doc.parseFromString(spo_xml));
    xmlNodePtr root = doc.getRoot();
    EinsplineSetBuilder einSet(elec_, ptcl.getPool(), c, root);
    auto spo0 = einSet.createSPOSetFromXML(xmlFirstElementChild(root));
    REQUIRE(spo0);
    auto spo1 = spo0->makeClone();

    ions_.update();
    elec_.update();

    ParticleSet elec1(elec_);
    elec1.R[0] = {0.2, 0.3, 0.1};
    elec1.R[1] = {0.5, 0.8, 0.2};
    elec1.R[2] = {0.1, 0.4, 0.6};
    elec1.update();

    const int nelec = elec_.getTotalNum();
    const int norb  = spo0->getOrbitalSetSize();

    // 1. evaluateValue
    SPOSet::ValueVectorT<SPValue> psi_sp(norb), d2psi_sp(norb);
    SPOSet::GradVectorT<SPValue> dpsi_sp(norb);
    SPOSet::ValueVectorT<DPValue> psi_dp(norb), d2psi_dp(norb);
    SPOSet::GradVectorT<DPValue> dpsi_dp(norb);

    spo0->evaluateValue(elec_, 1, psi_dp);
    spo0->evaluateValue(elec_, 1, psi_sp);
    for (int j = 0; j < norb; ++j)
      CHECK(psi_sp[j] == ValueApprox(static_cast<SPValue>(psi_dp[j])).epsilon(1e-5));

    // 2. evaluateVGL
    spo0->evaluateVGL(elec_, 1, psi_dp, dpsi_dp, d2psi_dp);
    spo0->evaluateVGL(elec_, 1, psi_sp, dpsi_sp, d2psi_sp);
    for (int j = 0; j < norb; ++j)
    {
      CHECK(psi_sp[j] == ValueApprox(static_cast<SPValue>(psi_dp[j])).epsilon(1e-5));
      CHECK(d2psi_sp[j] == ValueApprox(static_cast<SPValue>(d2psi_dp[j])).epsilon(1e-4));
      for (int d = 0; d < OHMMS_DIM; ++d)
        CHECK(dpsi_sp[j][d] == ValueApprox(static_cast<SPValue>(dpsi_dp[j][d])).epsilon(1e-4));
    }

    // 3. evaluate_notranspose
    SPOSet::ValueMatrixT<SPValue> m_sp(nelec, norb), l_sp(nelec, norb);
    SPOSet::GradMatrixT<SPValue> g_sp(nelec, norb);
    SPOSet::ValueMatrixT<DPValue> m_dp(nelec, norb), l_dp(nelec, norb);
    SPOSet::GradMatrixT<DPValue> g_dp(nelec, norb);

    spo0->evaluate_notranspose(elec_, 0, nelec, m_dp, g_dp, l_dp);
    spo0->evaluate_notranspose(elec_, 0, nelec, m_sp, g_sp, l_sp);
    for (int i = 0; i < nelec; ++i)
      for (int j = 0; j < norb; ++j)
      {
        CHECK(m_sp(i, j) == ValueApprox(static_cast<SPValue>(m_dp(i, j))).epsilon(1e-5));
        CHECK(l_sp(i, j) == ValueApprox(static_cast<SPValue>(l_dp(i, j))).epsilon(1e-4));
        for (int d = 0; d < OHMMS_DIM; ++d)
          CHECK(g_sp(i, j)[d] == ValueApprox(static_cast<SPValue>(g_dp(i, j)[d])).epsilon(1e-4));
      }

    // 4. evaluateDetRatios
    VirtualParticleSet vp0(elec_), vp1(elec1);
    std::vector<ParticleSet::SingleParticlePos> delta(2);
    delta[0] = {0.1, 0.2, 0.3};
    delta[1] = {-0.15, 0.05, 0.25};
    vp0.makeMoves(elec_, 0, delta);
    vp1.makeMoves(elec1, 0, delta);

    Vector<SPValue, OffloadPinnedAllocator<SPValue>> inv_sp(norb);
    Vector<DPValue, OffloadPinnedAllocator<DPValue>> inv_dp(norb);
    for (int j = 0; j < norb; ++j)
    {
      inv_dp[j] = DPValue(0.2 + 0.05 * j);
      inv_sp[j] = static_cast<SPValue>(inv_dp[j]);
    }
    inv_sp.updateTo();
    inv_dp.updateTo();

    SPOSet::ValueVectorT<SPValue> inv_sp_view(inv_sp.data(), norb);
    SPOSet::ValueVectorT<DPValue> inv_dp_view(inv_dp.data(), norb);
    std::vector<SPOSet::ValueType> ratios_sp(2);
    std::vector<SPOSet::ValueType> ratios_dp(2);
    spo0->evaluateDetRatios(vp0, psi_dp, inv_dp_view, ratios_dp);
    spo0->evaluateDetRatios(vp0, psi_sp, inv_sp_view, ratios_sp);
    for (int q = 0; q < 2; ++q)
      CHECK(ratios_sp[q] == ValueApprox(ratios_dp[q]).epsilon(1e-5));

    // 5. Batched mw_* APIs (with resource collection for offload path)
    RefVectorWithLeader<SPOSet> spo_list(*spo0, {*spo0, *spo1});
    RefVectorWithLeader<ParticleSet> p_list(elec_, {elec_, elec1});
    ResourceCollection spo_res("test_spo_res");
    spo0->createResource(spo_res);
    ResourceCollectionTeamLock<SPOSet> mw_lock(spo_res, spo_list);

    SPOSet::ValueVectorT<SPValue> psi_sp1(norb), d2psi_sp1(norb);
    SPOSet::GradVectorT<SPValue> dpsi_sp1(norb);
    SPOSet::ValueVectorT<DPValue> psi_dp1(norb), d2psi_dp1(norb);
    SPOSet::GradVectorT<DPValue> dpsi_dp1(norb);

    spo0->mw_evaluateValue(spo_list, p_list, 1, {psi_dp, psi_dp1});
    spo0->mw_evaluateValue(spo_list, p_list, 1, {psi_sp, psi_sp1});
    for (int j = 0; j < norb; ++j)
      CHECK(psi_sp1[j] == ValueApprox(static_cast<SPValue>(psi_dp1[j])).epsilon(1e-5));

    spo0->mw_evaluateVGL(spo_list, p_list, 1, {psi_dp, psi_dp1}, {dpsi_dp, dpsi_dp1}, {d2psi_dp, d2psi_dp1});
    spo0->mw_evaluateVGL(spo_list, p_list, 1, {psi_sp, psi_sp1}, {dpsi_sp, dpsi_sp1}, {d2psi_sp, d2psi_sp1});
    for (int j = 0; j < norb; ++j)
    {
      CHECK(psi_sp1[j] == ValueApprox(static_cast<SPValue>(psi_dp1[j])).epsilon(1e-5));
      CHECK(d2psi_sp1[j] == ValueApprox(static_cast<SPValue>(d2psi_dp1[j])).epsilon(1e-4));
    }

    SPOSet::ValueMatrixT<SPValue> m_sp1(nelec, norb), l_sp1(nelec, norb);
    SPOSet::GradMatrixT<SPValue> g_sp1(nelec, norb);
    SPOSet::ValueMatrixT<DPValue> m_dp1(nelec, norb), l_dp1(nelec, norb);
    SPOSet::GradMatrixT<DPValue> g_dp1(nelec, norb);
    spo0->mw_evaluate_notranspose(spo_list, p_list, 0, nelec, {m_dp, m_dp1}, {g_dp, g_dp1}, {l_dp, l_dp1});
    spo0->mw_evaluate_notranspose(spo_list, p_list, 0, nelec, {m_sp, m_sp1}, {g_sp, g_sp1}, {l_sp, l_sp1});
    for (int i = 0; i < nelec; ++i)
      for (int j = 0; j < norb; ++j)
        CHECK(m_sp1(i, j) == ValueApprox(static_cast<SPValue>(m_dp1(i, j))).epsilon(1e-5));

    const auto* inv_dp_ptr = spo0->isOMPoffload() ? inv_dp.device_data() : inv_dp.data();
    const auto* inv_sp_ptr = spo0->isOMPoffload() ? inv_sp.device_data() : inv_sp.data();
    RefVectorWithLeader<const VirtualParticleSet> vp_list(vp0, {vp0, vp1});
    std::vector<std::vector<SPOSet::ValueType>> mw_ratios_sp(2, std::vector<SPOSet::ValueType>(2));
    std::vector<std::vector<SPOSet::ValueType>> mw_ratios_dp(2, std::vector<SPOSet::ValueType>(2));
    spo0->mw_evaluateDetRatios(spo_list, vp_list, {psi_dp, psi_dp1}, {inv_dp_ptr, inv_dp_ptr}, mw_ratios_dp);
    spo0->mw_evaluateDetRatios(spo_list, vp_list, {psi_sp, psi_sp1}, {inv_sp_ptr, inv_sp_ptr}, mw_ratios_sp);
    for (int iw = 0; iw < 2; ++iw)
      for (int q = 0; q < 2; ++q)
        CHECK(mw_ratios_sp[iw][q] == ValueApprox(mw_ratios_dp[iw][q]).epsilon(1e-5));

    SPOSet::OffloadMWVGLArrayT<SPValue> phi_vgl_sp(SPOSet::DIM_VGL, 2, norb);
    SPOSet::OffloadMWVGLArrayT<DPValue> phi_vgl_dp(SPOSet::DIM_VGL, 2, norb);
    std::vector<SPValue> rg_ratios_sp(2);
    std::vector<DPValue> rg_ratios_dp(2);
    std::vector<SPOSet::GradTypeT<SPValue>> rg_grads_sp(2);
    std::vector<SPOSet::GradTypeT<DPValue>> rg_grads_dp(2);
    spo0->mw_evaluateVGLandDetRatioGrads(spo_list, p_list, 1, {inv_dp_ptr, inv_dp_ptr}, phi_vgl_dp, rg_ratios_dp,
                                         rg_grads_dp);
    spo0->mw_evaluateVGLandDetRatioGrads(spo_list, p_list, 1, {inv_sp_ptr, inv_sp_ptr}, phi_vgl_sp, rg_ratios_sp,
                                         rg_grads_sp);
    for (int iw = 0; iw < 2; ++iw)
    {
      CHECK(rg_ratios_sp[iw] == ValueApprox(static_cast<SPValue>(rg_ratios_dp[iw])).epsilon(1e-5));
      for (int d = 0; d < OHMMS_DIM; ++d)
        CHECK(rg_grads_sp[iw][d] == ValueApprox(static_cast<SPValue>(rg_grads_dp[iw][d])).epsilon(1e-4));
    }
  };

  Lattice lattice_1x1x1;
  lattice_1x1x1.R = {3.37316115, 3.37316115, 0.0, 0.0, 3.37316115, 3.37316115, 3.37316115, 0.0, 3.37316115};

  SECTION("SplineR2R / SplineC2C host")
  {
    run_check(
        R"(<sposet_collection type="einspline" href="diamondC_1x1x1.pwscf.h5" tilematrix="1 0 0 0 1 0 0 0 1" twistnum="0" source="ion" meshfactor="1.0" precision="float" gpu="no"><sposet name="updet" size="4"/></sposet_collection>)",
        lattice_1x1x1, false, false);
  }

  SECTION("SplineR2R / SplineC2C omptarget")
  {
    run_check(
        R"(<sposet_collection type="einspline" href="diamondC_1x1x1.pwscf.h5" tilematrix="1 0 0 0 1 0 0 0 1" twistnum="0" source="ion" meshfactor="1.0" precision="float" gpu="omptarget"><sposet name="updet" size="4"/></sposet_collection>)",
        lattice_1x1x1, false, false);
  }

  SECTION("SplineC2R / SplineC2C host")
  {
    Lattice lattice_2x1x1;
    lattice_2x1x1.R = {6.7463223, 6.7463223, 0.0, 0.0, 3.37316115, 3.37316115, 3.37316115, 0.0, 3.37316115};
    run_check(
        R"(<sposet_collection type="einspline" href="diamondC_2x1x1.pwscf.h5" tilematrix="2 0 0 0 1 0 0 0 1" twistnum="0" source="ion" meshfactor="1.0" precision="float" gpu="no"><sposet name="updet" size="4"/></sposet_collection>)",
        lattice_2x1x1, true, false);
  }

  SECTION("SplineC2R / SplineC2C omptarget")
  {
    Lattice lattice_2x1x1;
    lattice_2x1x1.R = {6.7463223, 6.7463223, 0.0, 0.0, 3.37316115, 3.37316115, 3.37316115, 0.0, 3.37316115};
    run_check(
        R"(<sposet_collection type="einspline" href="diamondC_2x1x1.pwscf.h5" tilematrix="2 0 0 0 1 0 0 0 1" twistnum="0" source="ion" meshfactor="1.0" precision="float" gpu="omptarget"><sposet name="updet" size="4"/></sposet_collection>)",
        lattice_2x1x1, true, false);
  }

  SECTION("HybridRep")
  {
    run_check(
        R"(<sposet_collection type="einspline" href="diamondC_1x1x1.pwscf.h5" tilematrix="1 0 0 0 1 0 0 0 1" twistnum="0" source="ion" meshfactor="1.0" precision="float" hybridrep="yes"><sposet name="updet" size="4"/></sposet_collection>)",
        lattice_1x1x1, false, true);
  }
}

} // namespace qmcplusplus

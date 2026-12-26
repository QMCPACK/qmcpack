//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2022 QMCPACK developers.
//
// File developed by: Mark Dewing, mdewing@anl.gov, Argonne National Laboratory
//
// File created by: Mark Dewing, mdewing@anl.gov, Argonne National Laboratory
//////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>
#include "Utilities/for_testing/Catch2Approx.h"

#include "Message/UniformCommunicateError.h"
#include "OhmmsData/Libxml2Doc.h"
#include "Particle/MCWalkerConfiguration.h"
#include "Particle/SampleStack.h"
#include "QMCDrivers/WFOpt/CostFunction.h"
#include "QMCWaveFunctions/WaveFunctionComponent.h"
#include "Utilities/RuntimeOptions.h"


namespace qmcplusplus
{

class CostFunctionTest : public CostFunction
{
public:
  CostFunctionTest(MCWalkerConfiguration& w, TrialWaveFunction& psi, QMCHamiltonian& h, Communicate& c)
      : CostFunction(w, psi, h, samples_, {1}, c)
  {}

  void GradCost(std::vector<Return_rt>& PGradient, const std::vector<Return_rt>& PM, Return_rt FiniteDiff = 0) override
  {}

  void resetPsi(bool final_reset = false) override {}
  Return_rt fillOverlapHamiltonianMatrices(Matrix<Return_rt>& Left,
                                           Matrix<Return_rt>& Right,
                                           bool compute_overlap_neff = false) override
  {
    return 0;
  }
  void getConfigurations(const std::string& aroot) override {}
  void checkConfigurations(EngineHandle& handle) override {}
  EffectiveWeight correlatedSampling(bool needGrad = true) override { return 0; }

  void callUpdateXmlNodes()
  {
    do_override_output = true;
    updateXmlNodes();
  }

  // Print the updated XML nodes. Useful for debugging.
  void printXml()
  {
    char* buf;
    int out_buflen;
    xmlDocDumpFormatMemory(m_doc_out, (xmlChar**)&buf, &out_buflen, 1);
    app_log() << "XML buffer length = " << out_buflen << std::endl;
    app_log() << "XML: " << std::endl << buf << std::endl;
    xmlFree(buf);
  }

  xmlDocPtr getDoc() { return m_doc_out; }

private:
  SampleStack samples_;
};

class DummyOptimizableWFC : public WaveFunctionComponent, public OptimizableObject
{
public:
  DummyOptimizableWFC(const std::string& name, const std::vector<std::string>& var_names)
      : WaveFunctionComponent(name), OptimizableObject(name)
  {
    for (const auto& var_name : var_names)
      myVars.insert(var_name, 1.0);
  }

  std::string getClassName() const override { return "DummyOptimizableWFC"; }
  bool isOptimizable() const override { return true; }
  void extractOptimizableObjectRefs(UniqueOptObjRefs& opt_obj_refs) override { opt_obj_refs.push_back(*this); }
  void checkInVariablesExclusive(OptVariables& active) override { active.insertFrom(myVars); }
  void checkOutVariables(const OptVariables& active) override { myVars.getIndex(active); }
  void resetParametersExclusive(const OptVariables& active) override {}

  LogValue evaluateLog(const ParticleSet&, ParticleSet::ParticleGradient&, ParticleSet::ParticleLaplacian&) override
  {
    return 0;
  }
  void acceptMove(ParticleSet&, int, bool) override {}
  void restore(int) override {}
  PsiValue ratio(ParticleSet&, int) override { return PsiValue(1); }
  void registerData(ParticleSet&, WFBufferType&) override {}
  LogValue updateBuffer(ParticleSet&, WFBufferType&, bool) override { return 0; }
  void copyFromBuffer(ParticleSet&, WFBufferType&) override {}
  void evaluateDerivatives(ParticleSet&, const OptVariables&, Vector<ValueType>&, Vector<ValueType>&) override {}
};


TEST_CASE("updateXmlNodes", "[drivers]")
{
  const SimulationCell simulation_cell;
  MCWalkerConfiguration w(simulation_cell);
  QMCHamiltonian h;
  RuntimeOptions runtime_options;
  TrialWaveFunction psi(runtime_options);

  Communicate& comm(*OHMMS::Controller);

  CostFunctionTest cost(w, psi, h, comm);

  cost.setRootName("tmp");

  const char* wf_xml = R"(
<wavefunction/>
    )";

  Libxml2Document doc;
  REQUIRE(doc.parseFromString(wf_xml));
  cost.setWaveFunctionNode(doc.getRoot());

  cost.callUpdateXmlNodes();
  //cost.printXml();

  xmlXPathContextPtr acontext = xmlXPathNewContext(cost.getDoc());
  OhmmsXPathObject check_elem("//override_variational_parameters", acontext);
  REQUIRE(check_elem.size() == 1);

  std::string href = getXMLAttributeValue(check_elem[0], "href");
  REQUIRE(href == "tmp.vp.h5");

  xmlXPathFreeContext(acontext);
}

TEST_CASE("updateXmlNodes with existing element", "[drivers]")
{
  const SimulationCell simulation_cell;
  MCWalkerConfiguration w(simulation_cell);
  QMCHamiltonian h;
  RuntimeOptions runtime_options;
  TrialWaveFunction psi(runtime_options);

  Communicate& comm(*OHMMS::Controller);

  CostFunctionTest cost(w, psi, h, comm);
  cost.setRootName("tmp2");

  const char* wf_xml = R"(
<wavefunction>
  <override_variational_parameters href="vp.tmp.h5"/>
</wavefunction>
    )";

  Libxml2Document doc;
  REQUIRE(doc.parseFromString(wf_xml));
  cost.setWaveFunctionNode(doc.getRoot());

  cost.callUpdateXmlNodes();
  //cost.printXml();

  xmlXPathContextPtr acontext = xmlXPathNewContext(cost.getDoc());
  OhmmsXPathObject check_elem("//override_variational_parameters", acontext);
  REQUIRE(check_elem.size() == 1);

  std::string href = getXMLAttributeValue(check_elem[0], "href");
  REQUIRE(href == "tmp2.vp.h5");

  xmlXPathFreeContext(acontext);
}

TEST_CASE("CostFunction variational_subset", "[drivers]")
{
  const SimulationCell simulation_cell;
  MCWalkerConfiguration w(simulation_cell);
  QMCHamiltonian h;
  RuntimeOptions runtime_options;
  TrialWaveFunction psi(runtime_options);
  psi.addComponent(std::make_unique<DummyOptimizableWFC>("uu", std::vector<std::string>{"uu_0", "uu_1"}));
  psi.addComponent(std::make_unique<DummyOptimizableWFC>("ud", std::vector<std::string>{"ud_0"}));

  Communicate& comm(*OHMMS::Controller);
  CostFunctionTest cost(w, psi, h, comm);

  SECTION("invalid variational_subset throws")
  {
    const char* opt_xml = R"(
<qmc method="linear">
  <parameter name="variational_subset"> uu ee </parameter>
</qmc>
)";
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(opt_xml));
    CHECK_THROWS_MATCHES(
        cost.put(doc.getRoot()), UniformCommunicateError,
        Catch::Matchers::Message(
            "Variational subset entry 'ee' doesn't exist in the trial wavefunction which contains 'uu' 'ud'.\n"));
  }

  SECTION("valid variational_subset selects only listed objects")
  {
    const char* opt_xml = R"(
<qmc method="linear">
  <parameter name="variational_subset"> uu </parameter>
</qmc>
)";
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(opt_xml));
    REQUIRE(cost.put(doc.getRoot()));

    const auto& opt_vars = cost.getOptVariables();
    REQUIRE(opt_vars.size() == 2);
    CHECK(opt_vars.getIndex("uu_0") != -1);
    CHECK(opt_vars.getIndex("uu_1") != -1);
    CHECK(opt_vars.getIndex("ud_0") == -1);

    const auto opt_obj_refs = psi.extractOptimizableObjectRefs();
    REQUIRE(opt_obj_refs.size() == 2);
    CHECK(opt_obj_refs[0].isOptimized());
    CHECK_FALSE(opt_obj_refs[1].isOptimized());
  }

  SECTION("omitted variational_subset selects all objects")
  {
    const char* opt_xml = R"(
<qmc method="linear"/>
)";
    Libxml2Document doc;
    REQUIRE(doc.parseFromString(opt_xml));
    REQUIRE(cost.put(doc.getRoot()));

    const auto& opt_vars = cost.getOptVariables();
    REQUIRE(opt_vars.size() == 3);
    CHECK(opt_vars.getIndex("uu_0") != -1);
    CHECK(opt_vars.getIndex("uu_1") != -1);
    CHECK(opt_vars.getIndex("ud_0") != -1);
  }
}


} // namespace qmcplusplus

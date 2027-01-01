//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Bryan Clark, bclark@Princeton.edu, Princeton University
//                    Ken Esler, kpesler@gmail.com, University of Illinois at Urbana-Champaign
//                    Miguel Morales, moralessilva2@llnl.gov, Lawrence Livermore National Laboratory
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jaron T. Krogel, krogeljt@ornl.gov, Oak Ridge National Laboratory
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#include "SlaterDetBuilder.h"
#include <type_traits>
#include <bitset>
#include <unordered_map>
#include "QMCWaveFunctions/SPOSetBuilderFactory.h"
#include "Utilities/ProgressReportEngine.h"
#include "OhmmsData/AttributeSet.h"
#include "PlatformSelector.hpp"
#include <Message/UniformCommunicateError.h>

#include "QMCWaveFunctions/Fermion/SlaterDet.h"
#include "QMCWaveFunctions/Fermion/MultiSlaterDetTableMethod.h"
#include "QMCWaveFunctions/Fermion/MultiSlaterDetAdjoint.h"
#include "QMCWaveFunctions/Fermion/BackflowBuilder.h"
#include "QMCWaveFunctions/Fermion/SlaterDetWithBackflow.h"
#include "QMCWaveFunctions/Fermion/DiracDeterminant.h"
#include "QMCWaveFunctions/Fermion/DiracDeterminantBatched.h"
#include "QMCWaveFunctions/Fermion/DiracDeterminantWithBackflow.h"
#include <vector>
//#include "QMCWaveFunctions/Fermion/ci_node.h"
#include "QMCWaveFunctions/Fermion/ci_configuration.h"
#include "QMCWaveFunctions/Fermion/ci_configuration2.h"

namespace qmcplusplus
{
SlaterDetBuilder::SlaterDetBuilder(Communicate& comm,
                                   SPOSetBuilderFactory& factory,
                                   ParticleSet& els,
                                   TrialWaveFunction& psi,
                                   const PSetMap& psets,
                                   const RuntimeOptions& runtime_options)
    : WaveFunctionComponentBuilder(comm, els, "SlaterDetBuilder"),
      sposet_builder_factory_(factory),
      targetPsi(psi),
      ptclPool(psets),
      runtime_options_(runtime_options)
{}

/** process <determinantset>
 *
 * determinantset
 * - basiset 0..1
 * - sposet 0..*
 * - slaterdeterminant
 *   - determinant 0..*
 * - ci
 */
std::unique_ptr<WaveFunctionComponent> SlaterDetBuilder::buildComponent(xmlNodePtr cur)
{
  ReportEngine PRE(class_name_, "put(xmlNodePtr)");
  ///save the current node
  bool multiDet = false;
  std::string msd_algorithm;

  std::unique_ptr<WaveFunctionComponent> built_singledet_or_multidets;

  std::unique_ptr<SPOSetBuilder> legacy_input_sposet_builder;

  if (sposet_builder_factory_.empty())
  { //always create one, using singleton and just to access the member functions
    app_warning() << "!!!!!!! Deprecated input style: creating SPO set inside determinantset. Support for this usage "
                     "will soon be removed. SPO sets should be built outside using sposet_collection."
                  << std::endl;
    legacy_input_sposet_builder = sposet_builder_factory_.createSPOSetBuilder(cur);
  }

  //check the basisset and backflow transformation
  std::unique_ptr<BackflowTransformation> BFTrans;
  processChildren(cur, [&](const std::string& cname, const xmlNodePtr element) {
    if (cname == sposet_tag)
    {
      app_warning() << "!!!!!!! Deprecated input style: creating SPO set inside determinantset. Support for this usage "
                       "will soon be removed. SPO sets should be built outside using sposet_collection."
                    << std::endl;
      app_log() << "Creating SPOSet in SlaterDetBuilder::put(xmlNodePtr cur).\n";
      assert(legacy_input_sposet_builder);
      sposet_builder_factory_.addSPOSet(legacy_input_sposet_builder->createSPOSet(element));
    }
    else if (cname == backflow_tag)
    {
      app_log() << "Creating Backflow transformation in SlaterDetBuilder::put(xmlNodePtr cur).\n";
      // to simplify the logic inside DiracDeterminantWithBackflow,
      // I'm requiring that only a single <backflow> block appears
      // in the xml file
      if (BFTrans)
        throw UniformCommunicateError("Only a single backflow block is allowed in the xml. "
                                      "Please collect all transformations into a single block.");

      BackflowBuilder bfbuilder(targetPtcl, ptclPool);
      BFTrans = bfbuilder.buildBackflowTransformation(element);
    }
  });

  if (sposet_builder_factory_.empty())
  {
    processChildren(cur, [&](const std::string& cname, const xmlNodePtr element) {
      if (cname == sd_tag)
      {
        // look for sposet inside slaterdeterminant and nested determinant tag
        processChildren(element, [&](const std::string& cname, const xmlNodePtr element) {
          if (cname == det_tag)
          {
            app_warning() << "!!!!!!! Deprecated input style: creating SPO set inside slaterdeterminant and nested "
                             "determinant tags. Support for this usage "
                             "will soon be removed. SPO sets should be built outside using sposet_collection."
                          << std::endl;
            auto sposet_name = getXMLAttributeValue(element, "sposet");
            if (sposet_name.empty())
              sposet_name = getXMLAttributeValue(element, "id");
            if (sposet_name.empty())
              sposet_name = "0";

            app_log() << "      Create a new SPOSet " << sposet_name << std::endl;
            assert(legacy_input_sposet_builder);
            auto sposet = legacy_input_sposet_builder->createSPOSet(element);
            sposet_builder_factory_.addSPOSet(std::move(sposet));
          }
        });
      }
    });
  }

  // unique sposets used by determinants. unique doesn't refer to unique_ptr. For example, there is only one SPOSet in restricted HF.
  std::vector<std::unique_ptr<SPOSet>> unique_sposets;
  processChildren(cur, [&](const std::string& cname, const xmlNodePtr element) {
    if (cname == sd_tag)
    {
      app_summary() << std::endl;
      app_summary() << "   Single Slater determinant" << std::endl;
      app_summary() << "   -------------------------" << std::endl;

      if (built_singledet_or_multidets)
        throw UniformCommunicateError("Only one slaterdeterminant or multideterminant entry allowed in XML");

      std::vector<std::unique_ptr<DiracDeterminantBase>> dirac_dets;
      size_t spin_group = 0;
      processChildren(element, [&](const std::string& cname, const xmlNodePtr element) {
        if (cname == det_tag || cname == rn_tag)
        {
          if (spin_group >= targetPtcl.groups())
          {
            std::ostringstream err_msg;
            err_msg << "Need only " << targetPtcl.groups() << " determinant input elements. Found more." << std::endl;
            throw std::runtime_error(err_msg.str());
          }
          dirac_dets.push_back(putDeterminant(element, spin_group, unique_sposets, BFTrans));
          spin_group++;
        }
      });

      if (spin_group < targetPtcl.groups())
      {
        std::ostringstream err_msg;
        err_msg << "Not enough determinant input elements. "
                << "Need " << targetPtcl.groups() << " but only found " << spin_group << "." << std::endl;
        throw std::runtime_error(err_msg.str());
      }

      if (BFTrans)
      {
        app_summary() << "    Using backflow transformation." << std::endl;
        std::vector<std::unique_ptr<DiracDeterminantWithBackflow>> dirac_dets_bf;
        for (auto& det : dirac_dets)
          dirac_dets_bf.emplace_back(dynamic_cast<DiracDeterminantWithBackflow*>(det.release()));
        auto single_det = std::make_unique<SlaterDetWithBackflow>(targetPtcl, std::move(unique_sposets),
                                                                  std::move(BFTrans), std::move(dirac_dets_bf));
        built_singledet_or_multidets = std::move(single_det);
      }
      else
        built_singledet_or_multidets =
            std::make_unique<SlaterDet>(targetPtcl, std::move(unique_sposets), std::move(dirac_dets));
    }
    else if (cname == multisd_tag)
    {
      app_summary() << std::endl;
      app_summary() << "   Multi Slater determinants" << std::endl;
      app_summary() << "   -------------------------" << std::endl;
      app_summary() << std::endl;

      if (built_singledet_or_multidets)
        throw UniformCommunicateError("Only one slaterdeterminant or multideterminant entry allowed in XML");

      const int nGroups = targetPtcl.groups();
      std::vector<std::string> spoNames(nGroups);

      std::string fastAlg;
      OhmmsAttributeSet spoAttrib;
      for (int grp = 0; grp < nGroups; grp++)
        spoAttrib.add(spoNames[grp], "spo_" + std::to_string(grp));
      if (nGroups == 2)
      { //for legacy
        spoAttrib.add(spoNames[0], "spo_up");
        spoAttrib.add(spoNames[1], "spo_dn");
      }
      spoAttrib.add(fastAlg, "Fast", {"", "yes", "no"}, TagStatus::DELETED);
      spoAttrib.add(msd_algorithm, "algorithm", {"precomputed_table_method", "table_method", "adjoint"});
      spoAttrib.put(element);

      //new format
      std::vector<std::unique_ptr<SPOSet>> spo_clones;

      for (int grp = 0; grp < nGroups; grp++)
      {
        const SPOSet* spo_tmp = sposet_builder_factory_.getSPOSet(spoNames[grp]);
        if (spo_tmp == nullptr)
        {
          std::stringstream err_msg;
          err_msg << "In SlaterDetBuilder: SPOSet \"" << spoNames[grp]
                  << "\" is not found. Expected for MultiSlaterDeterminant." << std::endl;
          throw UniformCommunicateError(err_msg.str());
        }
        spo_clones.emplace_back(spo_tmp->makeClone());
      }

      if (BFTrans)
        throw UniformCommunicateError("Backflow is not supported by Multi-Slater determinants using the table method!");

      if (msd_algorithm == "adjoint")
      {
        app_summary() << "    Using adjoint/cofactor method (CPU-only, precomputed) for multideterminant evaluation"
                      << std::endl
                      << "    See C. Filippi, R. Assaraf, and S. Moroni, J. Chem. Phys. 144, 194105 (2016)"
                      << std::endl;
      }
      else
      {
        app_summary() << "    Using table method for multideterminant evaluation" << std::endl
                      << "    See B. K. Clark et al. J. Chem. Phys. 135 244105 (2011) https://doi.org/10.1063/1.3665391"
                      << std::endl;
        if (msd_algorithm == "precomputed_table_method")
          app_summary() << "    Using precomputing for faster evaluation" << std::endl;
        else
          app_summary() << "    Not using precomputing for faster evaluation" << std::endl;
      }

      built_singledet_or_multidets =
          createMSDFast(element, targetPtcl, std::move(spo_clones), targetPtcl.isSpinor(), msd_algorithm);
    }
  });

  if (built_singledet_or_multidets)
    return built_singledet_or_multidets;
  else
  {
    //fatal
    PRE.error("Failed to create a Single Slater determinant or Multi Slater determinants object.", true);
    return nullptr;
  }
}


/** process determiment element
 *
 * determinant has
 * - id unique name
 * - sposet reference to the pre-defined sposet; when missing, use id
 * - group electron species name, u or d
magnetic system
 * Extra attributes to handled the original released-node case
 */
std::unique_ptr<DiracDeterminantBase> SlaterDetBuilder::putDeterminant(
    xmlNodePtr cur,
    int spin_group,
    std::vector<std::unique_ptr<SPOSet>>& unique_sposets,
    const std::unique_ptr<BackflowTransformation>& BFTrans)
{
  ReportEngine PRE(class_name_, "putDeterminant(xmlNodePtr,int)");

  const SpeciesSet& target_species = targetPtcl.getSpeciesSet();

  std::string spin_name = target_species.speciesName[spin_group];
  std::string sposet_name;
  std::string basisName("invalid");
  std::string detname("0");

  OhmmsAttributeSet aAttrib;
  aAttrib.add(basisName, "basisset");
  aAttrib.add(detname, "id");
  aAttrib.add(sposet_name, "sposet");
  aAttrib.add(spin_name, "group");
  aAttrib.put(cur);

  std::string matrix_inverter;
  std::string use_batch;
  std::string useGPU;
  std::string precision;
  int delay_rank(0);

  OhmmsAttributeSet sdAttrib;
  sdAttrib.add(delay_rank, "delay_rank");
  sdAttrib.add(matrix_inverter, "matrix_inverter", {"gpu", "host"});
  sdAttrib.add(precision, "precision");
#if defined(ENABLE_OFFLOAD)
  sdAttrib.add(use_batch, "batch", {"yes", "no"});
#else
  sdAttrib.add(use_batch, "batch", {"no", "yes"});
#endif
#if defined(ENABLE_OFFLOAD)
#if defined(ENABLE_CUDA) || defined(ENABLE_SYCL)
  sdAttrib.add(useGPU, "gpu", CPUOMPTargetVendorSelector::candidate_values);
#else
  sdAttrib.add(useGPU, "gpu", PlatformSelector<SelectorKind::CPU_OMPTARGET>::candidate_values);
#endif
#endif
  sdAttrib.put(cur->parent);

  { //check determinant@group
    int spin_group_in = spin_group;
    if (isdigit(spin_name[0]))
      spin_group_in = atoi(spin_name.c_str());
    else
      spin_group_in = target_species.findSpecies(spin_name);
    if (spin_group_in < target_species.size() && spin_group_in != spin_group)
    {
      spin_group = spin_group_in;
      app_log() << "  Overwrite group = " << spin_group << std::endl;
    }
  }

  //old input does not have sposet
  if (sposet_name.empty())
    sposet_name = detname;

  app_summary() << std::endl;
  app_summary() << "     Determinant" << std::endl;
  app_summary() << "     -----------" << std::endl;
  app_summary() << "      Name: " << detname << "   Spin group: " << spin_group << "   SPO name: " << sposet_name
                << std::endl;
  app_summary() << std::endl;

  auto add_sposet_if_unique = [&](std::vector<std::unique_ptr<SPOSet>>& unique_sposets,
                                  const std::string& name) -> SPOSet& {
    auto it = std::find_if(unique_sposets.begin(), unique_sposets.end(),
                           [&](const std::unique_ptr<SPOSet>& sposet) { return sposet->getName() == name; });
    if (it == unique_sposets.end())
    {
      if (const SPOSet* psi = sposet_builder_factory_.getSPOSet(name); psi == nullptr)
      {
        //check if the named sposet exists
        std::ostringstream err_msg;
        err_msg << "A sposet named \"" << name
                << "\" cannot be found for constructing a Slater determinant! Please check the xml input file!"
                << std::endl;
        throw UniformCommunicateError(err_msg.str());
      }
      else
      {
        unique_sposets.emplace_back(psi->makeClone());
        unique_sposets.back()->checkObject();
        return *unique_sposets.back();
      }
    }
    return **it;
  };

  SPOSet& psi_ref = add_sposet_if_unique(unique_sposets, sposet_name);

  if (const auto nptcl_group = targetPtcl.groupsize(spin_group); psi_ref.getOrbitalSetSize() < nptcl_group)
  {
    std::ostringstream err_msg;
    err_msg << "The SPOSet " << psi_ref.getName() << " only has " << psi_ref.getOrbitalSetSize() << " orbitals "
            << "but this determinant needs at least " << nptcl_group << std::endl;
    throw UniformCommunicateError(err_msg.str());
  }

  const int firstIndex = targetPtcl.first(spin_group);
  const int lastIndex  = targetPtcl.last(spin_group);

  if (delay_rank < 0 || delay_rank > lastIndex - firstIndex)
  {
    std::ostringstream err_msg;
    err_msg << "SlaterDetBuilder::putDeterminant delay_rank must be positive "
            << "and no larger than the electron count within a determinant!\n"
            << "Acceptable value [1," << lastIndex - firstIndex << "], "
            << "user input " + std::to_string(delay_rank);
    throw UniformCommunicateError(err_msg.str());
  }
  else if (delay_rank == 0)
  {
    if (lastIndex - firstIndex >= 192)
      delay_rank = 32;
    else
      delay_rank = 1;
    app_summary() << "      Setting delay_rank to default value " << delay_rank << std::endl;
  }

  if (delay_rank > 1)
    app_summary()
        << "      Using rank-" << delay_rank << " delayed update" << std::endl
        << "      See Y. Luo et al. J. Chem. Theory Comput. 21 12064 (2025) https://doi.org/10.1021/acs.jctc.5c01541"
        << std::endl;
  else
    app_summary() << "      Using rank-1 Sherman-Morrison Fahy update (SM1)" << std::endl
                  << "      See S. Fahy et al. Phys. Rev. B 42 3503 (1990) https://doi.org/10.1103/PhysRevB.42.3503"
                  << std::endl;

  std::unique_ptr<DiracDeterminantBase> adet;

  if (BFTrans)
  {
    app_summary() << "      Using backflow transformation." << std::endl;
    adet = std::make_unique<DiracDeterminantWithBackflow>(psi_ref, *BFTrans, firstIndex, lastIndex);
  }
  else
  {
    const DetMatInvertor matrix_inverter_kind =
        (matrix_inverter == "host") ? DetMatInvertor::HOST : DetMatInvertor::ACCEL;
    if (matrix_inverter_kind == DetMatInvertor::HOST)
      app_summary() << "      Matrix inversion running on host." << std::endl;

    Precision det_prec = runtime_options_.precision;
    if (!precision.empty())
    {
      const std::string prec = lowerCase(precision);
      if (prec == "fp32")
        det_prec = Precision::FP32;
      else if (prec == "fp64")
        det_prec = Precision::FP64;
      else
        throw UniformCommunicateError("SlaterDetBuilder precision must be 'fp32' or 'fp64', got '" + precision + "'.");
    }
#if defined(MIXED_PRECISION)
    if (det_prec == Precision::FP64)
    {
      app_log() << "      MIXED_PRECISION=1 Overwriting determinant precision to fp32." << std::endl;
      det_prec = Precision::FP32;
    }
#endif
    const bool use_single = (det_prec == Precision::FP32);
    app_summary() << "      Using " << (use_single ? "fp32" : "fp64") << " precision determinant." << std::endl;

    auto make_det_with_precision = [&](auto tag) -> std::unique_ptr<DiracDeterminantBase> {
      using DetVT = decltype(tag);
      if (use_batch == "yes")
      {
        app_summary() << "      Using walker batching." << std::endl;

#if defined(ENABLE_CUDA) && defined(ENABLE_OFFLOAD)
        if (CPUOMPTargetVendorSelector::selectPlatform(useGPU) == PlatformKind::CUDA)
        {
          app_summary() << "      Running on a GPU via CUDA/HIP acceleration and OpenMP offload." << std::endl;
          return std::make_unique<
              DiracDeterminantBatched<PlatformKind::CUDA, DetVT, QMCTraits::QTFull::ValueType>>(psi_ref, firstIndex,
                                                                                                lastIndex, delay_rank,
                                                                                                matrix_inverter_kind);
        }
        else
#endif
#if defined(ENABLE_SYCL) && defined(ENABLE_OFFLOAD)
            if (CPUOMPTargetVendorSelector::selectPlatform(useGPU) == PlatformKind::SYCL)
        {
          app_summary() << "      Running on a GPU via SYCL acceleration and OpenMP offload." << std::endl;
          return std::make_unique<
              DiracDeterminantBatched<PlatformKind::SYCL, DetVT, QMCTraits::QTFull::ValueType>>(psi_ref, firstIndex,
                                                                                                lastIndex, delay_rank,
                                                                                                matrix_inverter_kind);
        }
        else
#endif
        {
#if defined(ENABLE_OFFLOAD)
          if (CPUOMPTargetVendorSelector::selectPlatform(useGPU) == PlatformKind::CPU)
            throw std::runtime_error("No pure CPU implementation of walker-batched Slater determinant.");
          app_summary() << "      Running OpenMP offload code path on a GPU. " << std::endl;
#else
          app_summary() << "      Running OpenMP offload code path on a CPU. " << std::endl;
#endif
          return std::make_unique<
              DiracDeterminantBatched<PlatformKind::OMPTARGET, DetVT, QMCTraits::QTFull::ValueType>>(
              psi_ref, firstIndex, lastIndex, delay_rank, matrix_inverter_kind);
        }
      }
      else
      {
        if (useGPU == "omptarget")
          throw std::runtime_error("No OpenMP offload implementation of single-walker Slater determinant.");
#if defined(ENABLE_CUDA)
        else if (CPUOMPTargetVendorSelector::selectPlatform(useGPU) == PlatformKind::CUDA)
        {
          app_summary() << "      Running on a GPU via CUDA/HIP acceleration." << std::endl;
          return std::make_unique<DiracDeterminant<PlatformKind::CUDA, DetVT, QMCTraits::QTFull::ValueType>>(
              psi_ref, firstIndex, lastIndex, delay_rank, matrix_inverter_kind);
        }
#elif defined(ENABLE_SYCL)
        else if (CPUOMPTargetVendorSelector::selectPlatform(useGPU) == PlatformKind::SYCL)
        {
          app_summary() << "      Running on a GPU via SYCL acceleration." << std::endl;
          return std::make_unique<DiracDeterminant<PlatformKind::SYCL, DetVT, QMCTraits::QTFull::ValueType>>(
              psi_ref, firstIndex, lastIndex, delay_rank, matrix_inverter_kind);
        }
#endif
        else
        {
          app_summary() << "      Running on CPU." << std::endl;
          return std::make_unique<DiracDeterminant<PlatformKind::CPU, DetVT, QMCTraits::QTFull::ValueType>>(
              psi_ref, firstIndex, lastIndex, delay_rank, matrix_inverter_kind);
        }
      }
    };

#if defined(MIXED_PRECISION)
    adet = make_det_with_precision(QMCTraits::ValueType{});
#else
    if (use_single)
      adet = make_det_with_precision(ValueAlias<float, QMCTraits::ValueType>{});
    else
      adet = make_det_with_precision(QMCTraits::ValueType{});
#endif
  }

  app_log() << std::endl;
  app_log().flush();
  return adet;
}

std::unique_ptr<WaveFunctionComponent> SlaterDetBuilder::createMSDFast(
    xmlNodePtr cur,
    ParticleSet& target_ptcl,
    std::vector<std::unique_ptr<SPOSet>>&& spo_clones,
    const bool spinor,
    const std::string& msd_algorithm) const
{
  const size_t nGroups = targetPtcl.groups();

  std::vector<std::vector<size_t>> C2nodes(nGroups);
  auto C2nodes_sorted_ptr = std::make_unique<std::vector<std::vector<size_t>>>(nGroups);
  auto& C2nodes_sorted(*C2nodes_sorted_ptr);

  auto C_ptr = std::make_unique<std::vector<ValueType>>();
  auto& C(*C_ptr);

  bool optimizeCI = false;
  std::vector<std::vector<ci_configuration>> uniqueConfgs(nGroups);
  std::vector<std::string> CItags;

  // Check if multideterminants are in HDF5
  xmlNodePtr curTemp = cur->children, DetListNode = nullptr;
  while (curTemp != nullptr)
  {
    if (std::string(getNodeName(curTemp)) == "detlist")
      DetListNode = curTemp;
    curTemp = curTemp->next;
  }

  std::unique_ptr<CSFData> csf_data_ptr;
  {
    std::vector<int> nptcls(nGroups);
    for (size_t grp = 0; grp < nGroups; grp++)
      nptcls[grp] = targetPtcl.groupsize(grp);

    std::string HDF5Path(getXMLAttributeValue(DetListNode, "href"));
    if (!HDF5Path.empty())
    {
      app_log() << "Found Multideterminants in H5 File" << std::endl;
      readDetListH5(cur, uniqueConfgs, C2nodes, CItags, C, optimizeCI, nptcls);
    }
    else
      readDetList(cur, uniqueConfgs, C2nodes, CItags, C, optimizeCI, nptcls, csf_data_ptr);
  }

  const auto maxloc   = std::max_element(C.begin(), C.end(), [](ValueType const& lhs, ValueType const& rhs) {
    return std::norm(lhs) < std::norm(rhs);
  });
  const int refdet_id = std::distance(C.begin(), maxloc);
  app_log() << "max CI coeff at det number " << refdet_id << " with value " << std::abs(C[refdet_id]) << std::endl;

  assert(nGroups == spo_clones.size());
  std::vector<std::vector<ci_configuration2>> config_lists(nGroups);
  for (size_t grp = 0; grp < nGroups; grp++)
  {
    const auto nptcl_group = targetPtcl.groupsize(grp);
    auto& list             = config_lists[grp];
    list.resize(uniqueConfgs[grp].size());
    for (size_t i = 0; i < list.size(); i++)
    {
      std::ostringstream err_msg;
      if (const auto orb_space_size = uniqueConfgs[grp][i].occup.size();
          orb_space_size > spo_clones[grp]->getOrbitalSetSize())
        err_msg << "The unique determinant " << i << " needs at least " << orb_space_size
                << " occupied and unoccupied single particle orbitals but SPOSet '" << spo_clones[grp]->getName()
                << "' only contains " << spo_clones[grp]->getOrbitalSetSize() << "." << std::endl;
      else
      {
        list[i].occup.resize(nptcl_group);
        int cnt = 0;
        for (size_t k = 0; k < orb_space_size; k++)
          if (uniqueConfgs[grp][i].occup[k])
            list[i].occup[cnt++] = k;
        if (cnt != nptcl_group)
          err_msg << "The unique determinant configuration " << i << " contains " << cnt
                  << " occupied orbitals not matching " << nptcl_group << " particles." << std::endl;
      }
      if (const std::string msg = err_msg.str(); msg.length())
        throw UniformCommunicateError("SlaterDetBuilder::createMSDFast Issues found in the particle group " +
                                      std::to_string(grp) + " :\n" + msg);
    }
  }

  auto myVars_ptr     = std::make_unique<OptVariables>();
  auto& myVars(*myVars_ptr);
  bool Optimizable    = false;
  bool CI_Optimizable = false;

  if (csf_data_ptr && csf_data_ptr->coeffs.size() == 1)
    optimizeCI = false;

  if (optimizeCI)
  {
    app_log() << "CI coefficients are optimizable. \n";
    std::string resetCI("no");
    OhmmsAttributeSet spoAttrib;
    spoAttrib.add(resetCI, "reset_coeff");
    spoAttrib.put(cur);
    if (resetCI == "yes")
    {
      if (csf_data_ptr)
        for (int i = 1; i < csf_data_ptr->coeffs.size(); i++)
          csf_data_ptr->coeffs[i] = 0;
      else
        for (int i = 1; i < C.size(); i++)
          C[i] = 0;
      app_log() << "CI coefficients are reset. \n";
    }
    Optimizable = CI_Optimizable = true;
    if (csf_data_ptr)
      for (int i = 1; i < csf_data_ptr->coeffs.size(); i++)
        myVars.insert(CItags[i], std::real(csf_data_ptr->coeffs[i]), true, optimize::LINEAR_P);
    else
      for (int i = 1; i < C.size(); i++)
        myVars.insert(CItags[i], std::real(C[i]), true, optimize::LINEAR_P);
  }
  else
  {
    app_log() << "CI coefficients are not optimizable. \n";
    CI_Optimizable = false;
  }

  bool any_optimizable = false;
  for (size_t grp = 0; grp < nGroups; grp++)
  {
    if (spo_clones[grp]->isOptimizable() == true)
    {
      any_optimizable = true;
      break;
    }
  }
  if (any_optimizable)
  {
    for (size_t grp = 0; grp < nGroups; grp++)
    {
      if (spo_clones[grp]->isOptimizable() != true)
        APP_ABORT("Optimizing the SPOSet of only only species is not supported!\n");
    }
    if (csf_data_ptr)
      APP_ABORT("Currently, Using CSF is not available with MSJ Orbital Optimization!\n");

    for (size_t grp = 0; grp < nGroups; grp++)
      for (int i = 0; i < targetPtcl.groupsize(grp); i++)
      {
        if (uniqueConfgs[grp][0].occup[i] != true)
          APP_ABORT(
              "The Hartee Fock Reference Determinant must be the first in the Multi-Slater expansion for the input!\n");
      }
    app_warning() << "Unrestricted Orbital Optimization will be performed. Spin symmetry is not guaranteed to be "
                     "preserved!\n";

    Optimizable = true;
  }

  if (msd_algorithm == "adjoint")
  {
    std::vector<std::unique_ptr<MultiDiracDeterminantAdjoint>> dets;
    dets.reserve(nGroups);
    for (size_t grp = 0; grp < nGroups; grp++)
    {
      dets.emplace_back(std::make_unique<MultiDiracDeterminantAdjoint>(std::move(spo_clones[grp]), spinor,
                                                                       targetPtcl.first(grp),
                                                                       targetPtcl.groupsize(grp)));
      dets[grp]->createDetData(C2nodes[grp][refdet_id], config_lists[grp], C2nodes[grp], C2nodes_sorted[grp]);
    }

    auto msd_adjoint = std::make_unique<MultiSlaterDetAdjoint>(target_ptcl, std::move(dets));
    msd_adjoint->initialize(std::move(C2nodes_sorted_ptr), std::move(C_ptr), std::move(myVars_ptr),
                            std::move(csf_data_ptr), Optimizable, CI_Optimizable);
    msd_adjoint->buildOptVariables();
    return msd_adjoint;
  }

  std::vector<std::unique_ptr<MultiDiracDeterminant>> dets;
  dets.reserve(nGroups);
  for (size_t grp = 0; grp < nGroups; grp++)
  {
    dets.emplace_back(std::make_unique<MultiDiracDeterminant>(std::move(spo_clones[grp]), spinor, targetPtcl.first(grp),
                                                              targetPtcl.groupsize(grp)));
    // reorder unique determinants for a given spin based on the selected reference determinant
    dets[grp]->createDetData(C2nodes[grp][refdet_id], config_lists[grp], C2nodes[grp], C2nodes_sorted[grp]);
  }

  const bool use_precompute = (msd_algorithm == "precomputed_table_method");
  auto msd_fast             = std::make_unique<MultiSlaterDetTableMethod>(targetPtcl, std::move(dets), use_precompute);
  msd_fast->initialize(std::move(C2nodes_sorted_ptr), std::move(C_ptr), std::move(myVars_ptr), std::move(csf_data_ptr),
                       Optimizable, CI_Optimizable);

  // The primary purpose of this function is to create all the optimizable orbital rotation parameters.
  // But if orbital rotation parameters were supplied by the user it will also apply a unitary transformation
  // and then remove the orbital rotation parameters
  msd_fast->buildOptVariables();
  return msd_fast;
}

bool SlaterDetBuilder::readDetList(xmlNodePtr cur,
                                   std::vector<std::vector<ci_configuration>>& uniqueConfgs,
                                   std::vector<std::vector<size_t>>& C2nodes,
                                   std::vector<std::string>& CItags,
                                   std::vector<ValueType>& coeff,
                                   bool& optimizeCI,
                                   const std::vector<int>& nptcls,
                                   std::unique_ptr<CSFData>& csf_data_ptr) const
{
  bool success = true;

  const int nGroups = uniqueConfgs.size();
  for (int grp = 0; grp < nGroups; grp++)
  {
    uniqueConfgs[grp].clear();
    C2nodes[grp].clear();
  }
  CItags.clear();
  coeff.clear();
  std::vector<std::vector<ci_configuration>> confgLists(nGroups);
  std::string optCI    = "no";
  RealType cutoff      = 0.0;
  RealType zero_cutoff = 0.0;
  OhmmsAttributeSet ciAttrib;
  ciAttrib.add(optCI, "optimize");
  ciAttrib.add(optCI, "Optimize");
  ciAttrib.put(cur);
  optimizeCI         = (optCI == "yes");
  xmlNodePtr curRoot = cur, DetListNode = nullptr;
  cur = curRoot->children;
  while (cur != NULL) //check the basis set
  {
    std::string cname(getNodeName(cur));
    if (cname == "detlist")
    {
      DetListNode = cur;
      app_log() << "Found determinant list. \n";
    }
    cur = cur->next;
  }

  std::vector<size_t> NCs(nGroups);
  std::vector<size_t> NEs(nGroups);
  size_t nstates        = 0;
  size_t ndets          = 0;
  size_t cnt0           = 0;
  std::string Dettype   = "DETS";
  std::string CSFChoice = "qchem_coeff";
  OhmmsAttributeSet spoAttrib;
  for (int grp = 0; grp < nGroups; grp++)
  {
    spoAttrib.add(NCs[grp], "nc" + std::to_string(grp));
    spoAttrib.add(NEs[grp], "ne" + std::to_string(grp));
  }
  if (nGroups == 2)
  { //for legacy
    spoAttrib.add(NCs[0], "nca");
    spoAttrib.add(NCs[1], "ncb");
    spoAttrib.add(NEs[0], "nea");
    spoAttrib.add(NEs[1], "neb");
  }
  spoAttrib.add(ndets, "size");
  spoAttrib.add(nstates, "nstates");
  spoAttrib.add(Dettype, "type");
  spoAttrib.add(cutoff, "cutoff");
  spoAttrib.add(zero_cutoff, "zero_cutoff");
  spoAttrib.add(zero_cutoff, "zerocutoff");
  spoAttrib.add(CSFChoice, "sortby");
  spoAttrib.put(DetListNode);

  if (ndets == 0)
  {
    APP_ABORT("size==0 in detlist is not allowed. Use slaterdeterminant in this case.\n");
  }

  if (Dettype == "CSF")
    csf_data_ptr = std::make_unique<CSFData>();
  else if (Dettype != "DETS" && Dettype != "Determinants")
  {
    APP_ABORT("Only allowed type in detlist is DETS or CSF.\n");
  }

  if (zero_cutoff > 0)
    app_log() << "  Initializing CI coeffs less than " << zero_cutoff << " to zero." << std::endl;

  for (int grp = 0; grp < nGroups; grp++)
  {
    if (NEs[grp] == 0)
      NEs[grp] = nptcls[grp] - NCs[grp];
    else if (NEs[grp] != nptcls[grp] - NCs[grp])
      throw std::runtime_error("ne is not equal to n - nc for group " + std::to_string(grp));
  }

  cur = DetListNode->children;
  std::vector<ci_configuration> dummyCs(nGroups);
  for (int grp = 0; grp < nGroups; grp++)
  {
    dummyCs[grp].occup.resize(NCs[grp] + nstates, false);
    for (size_t i = 0; i < NCs[grp] + NEs[grp]; i++)
      dummyCs[grp].occup[i] = true;
  }
  RealType sumsq_qc = 0.0;
  RealType sumsq    = 0.0;
  if (csf_data_ptr)
  {
    auto& CSFcoeff     = csf_data_ptr->coeffs;
    auto& DetsPerCSF   = csf_data_ptr->dets_per_csf;
    auto& CSFexpansion = csf_data_ptr->expansion;

    app_log() << "Reading CSFs." << std::endl;
    while (cur != NULL) //check the basis set
    {
      std::string cname(getNodeName(cur));
      if (cname == "csf")
      {
        RealType exctLvl, qc_ci = 0.0;
        OhmmsAttributeSet confAttrib;
        std::string tag, OccString;
        RealType ci_real = 0.0, ci_imag = 0.0;
        confAttrib.add(ci_real, "coeff");
        confAttrib.add(ci_real, "coeff_real");
        confAttrib.add(ci_imag, "coeff_imag");
        confAttrib.add(qc_ci, "qchem_coeff");
        confAttrib.add(tag, "id");
        confAttrib.add(OccString, "occ");
        confAttrib.add(exctLvl, "exctLvl");
        confAttrib.put(cur);

        if (qc_ci == 0.0)
          qc_ci = ci_real;

        ValueType ci;
#ifdef QMC_COMPLEX
        ci = ValueType(ci_real, ci_imag);
#else
        if (ci_imag != RealType(0))
          throw UniformCommunicateError(
              "SlaterDetBuilder::readDetList. Build with QMC_COMPLEX if using complex CI expansion coefficients.");
        ci = ci_real;
#endif
        //Can discriminate based on any of 3 criterion
        if (((std::abs(qc_ci) < cutoff) && (CSFChoice == "qchem_coeff")) ||
            ((CSFChoice == "exctLvl") && (exctLvl > cutoff)) || ((CSFChoice == "coeff") && (std::abs(ci) < cutoff)))
        {
          cur = cur->next;
          cnt0++;
          continue;
        }
        cnt0++;
        if (std::abs(qc_ci) < zero_cutoff)
          ci = 0.0;
        CSFcoeff.push_back(ci);
        sumsq_qc += qc_ci * qc_ci;
        DetsPerCSF.push_back(0);
        CItags.push_back(tag);
        xmlNodePtr csf = cur->children;
        while (csf != NULL)
        {
          std::string cname0(getNodeName(csf));
          if (cname0 == "det")
          {
            std::vector<std::string> occs(nGroups);
            std::string tag0;
            RealType coef = 0.0;
            OhmmsAttributeSet detAttrib;
            detAttrib.add(tag0, "id");
            detAttrib.add(coef, "coeff");
            for (int grp = 0; grp < nGroups; grp++)
              detAttrib.add(occs[grp], "occ" + std::to_string(grp));
            if (nGroups == 2)
            { //for legacy
              detAttrib.add(occs[0], "alpha");
              detAttrib.add(occs[1], "beta");
            }
            detAttrib.put(csf);
            for (int grp = 0; grp < nGroups; grp++)
            {
              size_t nq = 0;
              if (occs[grp].size() < nstates)
              {
                std::cerr << "occ" << grp << ": " << occs[grp] << std::endl;
                APP_ABORT("Found incorrect group" + std::to_string(grp) + " determinant label. size < nc+nstates");
              }
              for (size_t i = 0; i < nstates; i++)
              {
                if (occs[grp][i] != '0' && occs[grp][i] != '1')
                {
                  std::cerr << occs[grp] << std::endl;
                  APP_ABORT("Found incorrect determinant label.");
                }
                if (occs[grp][i] == '1')
                  nq++;
              }
              if (nq != NEs[grp])
              {
                std::cerr << "occ" << grp << ": " << occs[grp] << std::endl;
                APP_ABORT("Found incorrect group" + std::to_string(grp) + " determinant label. nocc != nc+ne");
              }
            }
            DetsPerCSF.back()++;
            CSFexpansion.push_back(coef);
            coeff.push_back(coef * ci);
            for (int grp = 0; grp < nGroups; grp++)
            {
              confgLists[grp].push_back(dummyCs[grp]);
              for (size_t i = 0; i < NCs[grp]; i++)
                confgLists[grp].back().occup[i] = true;
              for (size_t i = NCs[grp]; i < NCs[grp] + nstates; i++)
                confgLists[grp].back().occup[i] = (occs[grp][i - NCs[grp]] == '1');
            }
          } // if(name=="det")
          csf = csf->next;
        } // csf loop
        if (DetsPerCSF.back() == 0)
        {
          APP_ABORT("Found empty CSF (no det blocks).");
        }
      } // if (name == "csf")
      cur = cur->next;
    }
    if (cnt0 != ndets)
    {
      std::cerr << "count, ndets: " << cnt0 << "  " << ndets << std::endl;
      APP_ABORT("Problems reading determinant ci_configurations. Found a number of determinants inconsistent with xml "
                "file size parameter.\n");
    }

    for (int grp = 0; grp < nGroups; grp++)
      C2nodes[grp].resize(coeff.size());
    app_log() << "Found " << coeff.size() << " terms in the MSD expansion.\n";
    RealType sumsq = 0.0;
    for (size_t i = 0; i < coeff.size(); i++)
      sumsq += std::abs(coeff[i] * coeff[i]);
    app_log() << "Norm of ci vector (sum of ci^2): " << sumsq << std::endl;
    app_log() << "Norm of qchem ci vector (sum of qchem_ci^2): " << sumsq_qc << std::endl;
    for (int grp = 0; grp < nGroups; grp++)
    {
      for (size_t i = 0; i < confgLists[grp].size(); i++)
      {
        bool found = false;
        int k      = -1;
        for (size_t j = 0; j < uniqueConfgs[grp].size(); j++)
        {
          if (confgLists[grp][i] == uniqueConfgs[grp][j])
          {
            found = true;
            k     = j;
            break;
          }
        }
        if (found)
        {
          C2nodes[grp][i] = k;
        }
        else
        {
          uniqueConfgs[grp].push_back(confgLists[grp][i]);
          C2nodes[grp][i] = uniqueConfgs[grp].size() - 1;
        }
      }
    }
  }
  else
  {
    app_log() << "Reading CI expansion." << std::endl;

    std::vector<int> cnts(nGroups, 0);
    std::vector<std::unordered_map<std::string, int>> MyMaps(nGroups);
    while (cur != NULL) //check the basis set
    {
      std::string cname(getNodeName(cur));
      if (cname == "configuration" || cname == "ci")
      {
        RealType qc_ci = 0.0;
        std::vector<std::string> occs(nGroups);
        std::string tag;
        OhmmsAttributeSet confAttrib;
        RealType ci_real = 0.0, ci_imag = 0.0;
        confAttrib.add(ci_real, "coeff");
        confAttrib.add(ci_real, "coeff_real");
        confAttrib.add(ci_imag, "coeff_imag");
        confAttrib.add(qc_ci, "qchem_coeff");
        for (int grp = 0; grp < nGroups; grp++)
          confAttrib.add(occs[grp], "occ" + std::to_string(grp));
        if (nGroups == 2)
        { //legacy
          confAttrib.add(occs[0], "alpha");
          confAttrib.add(occs[1], "beta");
        }
        confAttrib.add(tag, "id");
        confAttrib.put(cur);

        ValueType ci;
#ifdef QMC_COMPLEX
        ci = ValueType(ci_real, ci_imag);
#else
        if (ci_imag != RealType(0))
          throw UniformCommunicateError(
              "SlaterDetBuilder::readDetList. Build with QMC_COMPLEX if using complex CI expansion coefficients.");
        ci = ci_real;
#endif

        //Will always loop through the whole determinant set as no assumption on the order of the determinant is made
        if (std::abs(ci) < cutoff)
        {
          cur = cur->next;
          continue;
        }

        for (int grp = 0; grp < nGroups; grp++)
        {
          for (size_t i = 0; i < nstates; i++)
          {
            if (occs[grp][i] != '0' && occs[grp][i] != '1')
            {
              std::cerr << occs[grp] << std::endl;
              APP_ABORT("Found incorrect determinant label for group " + std::to_string(grp));
            }
          }
          if (occs[grp].size() < nstates)
          {
            std::cerr << "occ" << grp << ": " << occs[grp] << std::endl;
            APP_ABORT("Found incorrect group" + std::to_string(grp) + " determinant label. size < nc+nstates");
          }
        }

        coeff.push_back(ci);
        CItags.push_back(tag);

        for (int grp = 0; grp < nGroups; grp++)
        {
          std::unordered_map<std::string, int>::const_iterator got = MyMaps[grp].find(occs[grp]);
          if (got == MyMaps[grp].end())
          {
            uniqueConfgs[grp].push_back(dummyCs[grp]);
            uniqueConfgs[grp].back().add_occupation(occs[grp]);
            C2nodes[grp].push_back(cnts[grp]);
            MyMaps[grp].insert(std::pair<std::string, int>(occs[grp], cnts[grp]));
            cnts[grp]++;
          }
          else
          {
            C2nodes[grp].push_back(got->second);
          }
        }

        cnt0++;
        sumsq_qc += qc_ci * qc_ci;
        sumsq += std::abs(ci * ci);
      }
      cur = cur->next;
    }

    app_log() << "Found " << coeff.size() << " terms in the MSD expansion.\n";

    if (coeff.size() == 0)
      throw std::runtime_error(
          "MSD expansion is empty with either zero determinants input or remaining after cutoff applied.");

    app_log() << "Norm of ci vector (sum of ci^2): " << sumsq << std::endl;
    app_log() << "Norm of qchem ci vector (sum of qchem_ci^2): " << sumsq_qc << std::endl;

  } //usingCSF

  for (auto grp = 0; grp < nGroups; grp++)
    app_log() << "Found " << uniqueConfgs[grp].size() << " unique group " << grp << " determinants.\n";

  return success;
}

bool SlaterDetBuilder::readDetListH5(xmlNodePtr cur,
                                     std::vector<std::vector<ci_configuration>>& uniqueConfgs,
                                     std::vector<std::vector<size_t>>& C2nodes,
                                     std::vector<std::string>& CItags,
                                     std::vector<ValueType>& coeff,
                                     bool& optimizeCI,
                                     const std::vector<int>& nptcls) const
{
  bool success = true;
  int extlevel(0);
  const int nGroups = uniqueConfgs.size();
  for (int grp = 0; grp < nGroups; grp++)
  {
    uniqueConfgs[grp].clear();
    C2nodes[grp].clear();
  }
  CItags.clear();
  coeff.clear();
  std::string CICoeffH5path("");
  std::vector<std::vector<ci_configuration>> confgLists(nGroups);
  std::vector<ValueType> CIcoeff;
  std::vector<std::string> ConfigTag;
  std::string optCI = "no";
  RealType cutoff   = 0.0;
  OhmmsAttributeSet ciAttrib;
  ciAttrib.add(optCI, "optimize");
  ciAttrib.put(cur);
  optimizeCI         = (optCI == "yes");
  xmlNodePtr curRoot = cur, DetListNode = nullptr;
  std::string multidetH5path;
  cur = curRoot->children;
  while (cur != NULL) //check the basis set
  {
    std::string cname(getNodeName(cur));
    if (cname == "detlist")
    {
      DetListNode = cur;
      app_log() << "Found determinant list. \n";
    }
    cur = cur->next;
  }

  app_log() << "  H5 code path implicitly assumes NC0 = NC1 = ...  = 0" << std::endl;
  for (int grp = 0; grp < nGroups; grp++)
    app_log() << "NE" << grp << " = " << nptcls[grp] << ", ";
  app_log() << std::endl;
  size_t nstates = 0;
  size_t ndets   = 0;
  size_t H5_ndets, H5_nstates;
  /// 64 bit fixed width integer
  const unsigned bit_kind = 64;
  static_assert(bit_kind == sizeof(uint64_t) * 8, "Must be 64 bit fixed width integer");
  /// the number of 64 bit integers which represent the binary string for occupation
  int N_int;
  std::string Dettype = "DETS";
  ValueType sumsq     = 0.0;
  OhmmsAttributeSet spoAttrib;
  spoAttrib.add(ndets, "size");
  spoAttrib.add(Dettype, "type");
  spoAttrib.add(nstates, "nstates");
  spoAttrib.add(extlevel, "ext_level");
  spoAttrib.add(cutoff, "cutoff");
  spoAttrib.add(multidetH5path, "href");
  spoAttrib.add(CICoeffH5path, "opt_coeffs");
  spoAttrib.put(DetListNode);
  if (ndets == 0)
  {
    APP_ABORT("size==0 in detlist is not allowed. Use slaterdeterminant in this case.\n");
  }
  if (Dettype != "DETS" && Dettype != "Determinants")
    APP_ABORT("Reading from HDF5 is only enabled for CI DETS. Must be accessed through (type=\"DETS\") or "
              "(type=\"Determinants\") .\n");
  app_log() << "Reading CI expansion from HDF5:" << multidetH5path << std::endl;

  hdf_archive hin;
  if (!hin.open(multidetH5path.c_str(), H5F_ACC_RDONLY))
  {
    std::cerr << "Could not open H5 file" << std::endl;
    abort();
  }


  hin.push("MultiDet", false);

  hin.read(H5_ndets, "NbDet");
  if (ndets != H5_ndets)
  {
    std::cerr << "Number of determinants in H5 file (" << H5_ndets << ") different from number of dets in XML ("
              << ndets << ")" << std::endl;
    abort();
  }

  hin.read(H5_nstates, "nstate");
  if (nstates == 0)
    nstates = H5_nstates;
  else if (nstates != H5_nstates)
  {
    std::cerr << "Number of states/orbitals in H5 file (" << H5_nstates
              << ") different from number of states/orbitals in XML (" << nstates << ")" << std::endl;
    abort();
  }

  hin.read(N_int, "Nbits");
  CIcoeff.resize(ndets);
  ConfigTag.resize(ndets);

  readCoeffs(hin, CIcoeff, ndets, extlevel);

  ///IF OPTIMIZED COEFFICIENTS ARE PRESENT IN opt_coeffs Path
  ///THEY ARE READ FROM DIFFERENT HDF5 the replace the previous coeff
  ///It is important to still read all old coeffs and only replace the optimized ones
  ///in order to keep coherence with the cutoff on the number of determinants
  ///REMEMBER!! FIRST COEFF IS FIXED. THEREFORE WE DO NOT REPLACE IT!!!
  if (CICoeffH5path != "")
  {
    int OptCiSize = 0;
    std::vector<ValueType> CIcoeffopt;
    hdf_archive coeffin;
    if (!coeffin.open(CICoeffH5path.c_str(), H5F_ACC_RDONLY))
    {
      std::cerr << "Could not open H5 file containing Optimized Coefficients" << std::endl;
      abort();
    }

    coeffin.push("MultiDet", false);

    coeffin.read(OptCiSize, "NbDet");
    CIcoeffopt.resize(OptCiSize);

    readCoeffs(coeffin, CIcoeffopt, ndets, extlevel);

    coeffin.close();

    for (int i = 0; i < OptCiSize; i++)
      CIcoeff[i + 1] = CIcoeffopt[i];

    app_log() << "The first " << OptCiSize
              << " Optimized coefficients were substituted to the original set of coefficients." << std::endl;
  }

  std::vector<Matrix<uint64_t>> temps;
  for (int grp = 0; grp < nGroups; grp++)
  {
    Matrix<uint64_t> tmp(ndets, N_int);
    temps.push_back(tmp);
    std::string ci_str;

    std::string ds_tag = "CI_" + std::to_string(grp);
    if (!hin.is_dataset(ds_tag))
    {
      //for backwards compatibility
      if (grp == 0)
        ds_tag = "CI_Alpha";
      else if (grp == 1)
        ds_tag = "CI_Beta";
    }

    if (!hin.is_dataset_of_type<uint64_t>(ds_tag))
    {
      if (hin.is_dataset_of_type<int64_t>(ds_tag))
        APP_ABORT(
            "QMCPACK expects the HDF5 CI vectors to be stored as unsigned 64 bit integers. This HDF5 uses signed 64 "
            "bit integers. The determinants_tools.py script can transform this file using the 'transform' flag.");
      APP_ABORT("Unknown HDF5 CI format");
    }

    if (!hin.readEntry(temps[grp], ds_tag))
      throw std::runtime_error("Unknown HDF5 CI format");
  }

  std::vector<std::string> MyCIs(nGroups);
  std::vector<ci_configuration> dummyCs(nGroups);
  for (int grp = 0; grp < nGroups; grp++)
  {
    MyCIs[grp].resize(nstates);
    dummyCs[grp].occup.resize(nstates, false);
    for (size_t i = 0; i < nstates; i++)
      dummyCs[grp].occup[i] = true;
  }

  hin.close();
  app_log() << " Done reading " << ndets << " CIs from H5!" << std::endl;

  std::vector<int> cnts(nGroups, 0);
  std::vector<std::unordered_map<std::string, int>> MyMaps(nGroups);

  app_log() << " Sorting unique CIs" << std::endl;
  ///This loop will find all unique Determinants in and store them "unsorted" in a new container uniqueConfg_up
  ///and uniqueConfg_dn. The sorting is not done here
  for (int ni = 0; ni < ndets; ni++)
  {
    if (std::abs(CIcoeff[ni]) < cutoff)
      continue;

    int j = 0;
    for (int k = 0; k < N_int; k++)
    {
      std::vector<std::bitset<bit_kind>> a2s(nGroups);
      for (int grp = 0; grp < nGroups; grp++)
      {
        uint64_t a = temps[grp][ni][k];
        a2s[grp]   = a;
      }

      for (int i = 0; i < bit_kind; i++)
      {
        if (j < nstates)
        {
          for (int grp = 0; grp < nGroups; grp++)
            MyCIs[grp][j] = a2s[grp][i] ? '1' : '0';
          j++;
        }
      }
    }
    coeff.push_back(CIcoeff[ni]);
    std::ostringstream h5tag;
    h5tag << "CIcoeff_" << ni;
    CItags.push_back(h5tag.str());

    for (int grp = 0; grp < nGroups; grp++)
    {
      std::unordered_map<std::string, int>::const_iterator got = MyMaps[grp].find(MyCIs[grp]);

      if (got == MyMaps[grp].end())
      {
        uniqueConfgs[grp].push_back(dummyCs[grp]);
        uniqueConfgs[grp].back().add_occupation(MyCIs[grp]);
        C2nodes[grp].push_back(cnts[grp]);
        MyMaps[grp].insert(std::pair<std::string, int>(MyCIs[grp], cnts[grp]));
        cnts[grp]++;
      }
      else
      {
        C2nodes[grp].push_back(got->second);
      }
    }
    sumsq += CIcoeff[ni] * CIcoeff[ni];
  }

  app_log() << " Done Sorting unique CIs" << std::endl;
  app_log() << "Found " << coeff.size() << " terms in the MSD expansion.\n";
  if (coeff.size() == 0)
    throw std::runtime_error(
        "MSD expansion is empty with either zero determinants input or remaining after cutoff applied.");

  app_log() << "Norm of ci vector (sum of ci^2): " << sumsq << std::endl;

  for (auto grp = 0; grp < nGroups; grp++)
    app_log() << "Found " << uniqueConfgs[grp].size() << " unique group " << grp << " determinants.\n";

  return success;
}
} // namespace qmcplusplus

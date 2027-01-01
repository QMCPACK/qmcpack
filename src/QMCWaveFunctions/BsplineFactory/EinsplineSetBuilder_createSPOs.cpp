//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jaron T. Krogel, krogeljt@ornl.gov, Oak Ridge National Laboratory
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Paul R. C. Kent, kentpr@ornl.gov, Oak Ridge National Laboratory
//                    Raymond Clay III, j.k.rofling@gmail.com, Lawrence Livermore National Laboratory
//                    Ying Wai Li, yingwaili@ornl.gov, Oak Ridge National Laboratory
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//                    Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#include "EinsplineSetBuilder.h"
#include <PlatformSelector.hpp>
#include "CPU/e2iphi.h"
#include "CPU/SIMD/vmath.hpp"
#include "OhmmsData/AttributeSet.h"
#include "Message/CommOperators.h"
#include "Message/UniformCommunicateError.h"
#include "Utilities/Timer.h"
#include "ParticleBase/RandomSeqGenerator.h"
#include "Particle/DistanceTable.h"
#include "einspline_helper.hpp"
#include "BsplineReader.h"
#include "BsplineSet.h"
#include "SplineSetReader.h"
#include "HybridRepSetReader.h"

#include <array>
#include <string_view>

namespace qmcplusplus
{
void EinsplineSetBuilder::set_metadata(int numOrbs,
                                       int twist_num_inp,
                                       const TinyVector<double, OHMMS_DIM>& twist_inp,
                                       bool skipChecks)
{
  // 1. set a lot of internal parameters in the EinsplineSetBuilder class
  //  e.g. TileMatrix, use_real_splines_, DistinctTwists, MakeTwoCopies.
  // 2. this is also where metadata for the orbitals are read from the wavefunction hdf5 file
  //  and broadcast to MPI groups. Variables broadcasted are listed in
  //  EinsplineSetBuilderCommon.cpp EinsplineSetBuilder::BroadcastOrbitalInfo()
  //

  Timer orb_info_timer;
  // The tiling can be set by a simple vector, (e.g. 2x2x2), or by a
  // full 3x3 matrix of integers.  If the tilematrix was not set in
  // the input file...
  bool matrixNotSet = true;
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      matrixNotSet = matrixNotSet && (TileMatrix(i, j) == 0);
  // then set the matrix to identity.
  if (matrixNotSet)
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++)
        TileMatrix(i, j) = (i == j) ? 1 : 0;
  if (myComm.rank() == 0)
  {
    std::array<char, 1000> buff;
    int length =
        std::snprintf(buff.data(), buff.size(), "  TileMatrix = \n [ %2d %2d %2d\n   %2d %2d %2d\n   %2d %2d %2d ]\n",
                      TileMatrix(0, 0), TileMatrix(0, 1), TileMatrix(0, 2), TileMatrix(1, 0), TileMatrix(1, 1),
                      TileMatrix(1, 2), TileMatrix(2, 0), TileMatrix(2, 1), TileMatrix(2, 2));
    if (length < 0)
      throw std::runtime_error("Error converting TileMatrix to a string");
    app_log() << std::string_view(buff.data(), length);
  }
  if (numOrbs == 0)
    throw UniformCommunicateError(
        "EinsplineSetBuilder::createSPOSet You must specify the number of orbitals in the input file.");
  else
    app_log() << "  Reading " << numOrbs << " orbitals from HDF5 file.\n";

  /////////////////////////////////////////////////////////////////
  // Read the basic orbital information, without reading all the //
  // orbitals themselves.                                        //
  /////////////////////////////////////////////////////////////////
  orb_info_timer.restart();
  if (myComm.rank() == 0)
    ReadOrbitalInfo(skipChecks);
  app_log() << "TIMER  EinsplineSetBuilder::ReadOrbitalInfo " << orb_info_timer.elapsed() << std::endl;
  myComm.barrier();

  orb_info_timer.restart();
  BroadcastOrbitalInfo();
  app_log() << "TIMER  EinsplineSetBuilder::BroadcastOrbitalInfo " << orb_info_timer.elapsed() << std::endl;
  app_log().flush();

  // setup primitive cell and supercell
  PrimCell.set(Lattice);
  SuperCell.set(SuperLattice);

  // Now, analyze the k-point mesh to figure out the what k-points  are needed
  AnalyzeTwists2(twist_num_inp, twist_inp);
}


SplineMemDistribution EinsplineSetBuilder::obtainMemoryAttributes(const xmlNodePtr cur) const
{
  SplineMemDistribution dist;
  processChildren(cur, [&](const std::string& cname, const xmlNodePtr element) {
    if (cname == "coefs_mem")
    {
      OhmmsAttributeSet mem_attr;
      mem_attr.add(dist.distributed_ranks, "distributed_ranks");
      mem_attr.add(dist.host_shared_ranks, "shared_ranks");
      mem_attr.add(dist.device_shared_ranks, "device_shared_ranks");
      mem_attr.put(element);
    }
  });

  if (dist.distributed_ranks < 1)
    dist.distributed_ranks = 1;

  if (dist.host_shared_ranks < 1)
    dist.host_shared_ranks = 1;

  if (dist.device_shared_ranks < 1)
    dist.device_shared_ranks = 1;

  const int vnode_ranks = myComm.getVirtualNodeRankCount();
  if (vnode_ranks % (dist.distributed_ranks * dist.host_shared_ranks) > 0)
    throw std::runtime_error("The virtual node rank count (" + std::to_string(vnode_ranks) +
                             ") is not divisible by the product of distributed_ranks (" +
                             std::to_string(dist.distributed_ranks) + ") and shared_ranks (" +
                             std::to_string(dist.host_shared_ranks) +
                             ") = " + std::to_string(dist.distributed_ranks * dist.host_shared_ranks) + ".");
  if (vnode_ranks % (dist.distributed_ranks * dist.device_shared_ranks) > 0)
    throw std::runtime_error("The virtual node rank count (" + std::to_string(vnode_ranks) +
                             ") is not divisible by the product of distributed_ranks (" +
                             std::to_string(dist.distributed_ranks) + ") and device_shared_ranks (" +
                             std::to_string(dist.device_shared_ranks) +
                             ") = " + std::to_string(dist.distributed_ranks * dist.device_shared_ranks) + ".");

  if (dist.distributed_ranks * dist.host_shared_ranks > 1 || dist.distributed_ranks * dist.device_shared_ranks > 1)
    app_log() << "  Virtual node rank count: " << vnode_ranks << std::endl;

  return dist;
}

std::unique_ptr<SPOSet> EinsplineSetBuilder::createSPOSetFromXML(const xmlNodePtr cur)
{
  //use 2 bohr as the default when truncated orbitals are used based on the extend of the ions
  std::string spo_object_name;
  int numOrbs = 0;
  int sortBands(1);
  int spinSet       = 0;
  bool skipChecks   = false;
  int twist_num_inp = TWISTNUM_NO_INPUT;
  TinyVector<double, OHMMS_DIM> twist_inp(TWIST_NO_INPUT);

  std::string sourceName;
  std::string spo_prec;
  std::string truncate("no");
  std::string hybrid_rep;
  std::string skip_checks("no");

  ScopedTimer spo_timer_scope(createGlobalTimer("einspline::CreateSPOSetFromXML", timer_level_medium));

  {
    // sposet builder XML node
    TinyVector<int, OHMMS_DIM> TileFactor_do_not_use;
    OhmmsAttributeSet a_root;
    a_root.add(H5FileName, "href");
    a_root.add(TileFactor_do_not_use, "tile", {}, TagStatus::DELETED);
    a_root.add(sortBands, "sort");
    a_root.add(TileMatrix, "tilematrix");
    a_root.add(twist_num_inp, "twistnum");
    a_root.add(twist_inp, "twist");
    a_root.add(sourceName, "source");
    a_root.add(MeshFactor, "meshfactor");
    a_root.add(hybrid_rep, "hybridrep", {"no", "yes"});
    a_root.add(spo_prec, "precision");
    a_root.add(truncate, "truncate");
    a_root.add(skip_checks, "skip_checks");
    a_root.put(XMLRoot);

    // sposet XML node
    OhmmsAttributeSet a;
    a.add(numOrbs, "norbs", {0}, TagStatus::DELETED);
    a.add(numOrbs, "size");
    a.add(spinSet, "spindataset");
    a.add(spinSet, "group");
    a.add(spo_object_name, "name");
    a.add(spo_object_name, "id", {}, TagStatus::DEPRECATED);
    a.put(cur);
  }

  if (skip_checks == "yes")
    skipChecks = true;

  if (numOrbs < 1)
    throw UniformCommunicateError("Non-positive orbital set size! Please correct attribute \"size\".");

  auto pit(ParticleSets.find(sourceName));
  if (pit == ParticleSets.end())
    throw UniformCommunicateError("Einspline needs the source particleset");
  else
    SourcePtcl = pit->second.get();

  ///////////////////////////////////////////////
  // Read occupation information from XML file //
  ///////////////////////////////////////////////
  const std::vector<int> last_occ(Occ);
  Occ.resize(0, 0); // correspond to ground

  processChildren(cur, [&](const std::string& cname, const xmlNodePtr element) {
    if (cname == "occupation")
    {
      std::string occ_mode("ground");
      occ_format          = "energy";
      particle_hole_pairs = 0;
      OhmmsAttributeSet oAttrib;
      oAttrib.add(occ_mode, "mode");
      oAttrib.add(spinSet, "spindataset");
      oAttrib.add(occ_format, "format");
      oAttrib.add(particle_hole_pairs, "pairs");
      oAttrib.put(element);
      if (occ_mode == "excited")
        putContent(Occ, element);
      else if (occ_mode != "ground")
        throw UniformCommunicateError("EinsplineSetBuilder::createSPOSet Only ground state occupation "
                                      "currently supported in EinsplineSetBuilder.");
    }
  });

  // Ensure the first SPO set must be spinSet==0
  // to correctly initialize key data of EinsplineSetBuilder
  if (SPOSetMap.size() == 0 && spinSet != 0)
    throw UniformCommunicateError("The first SPO set must have spindataset=\"0\"");

  if (spinSet >= TargetPtcl.groups() || spinSet < 0)
    throw UniformCommunicateError(
        "spindataset must be non-negative and smaller than number of groups in target particleset.");

  H5OrbSet aset(H5FileName, spinSet, numOrbs);
  const auto iter = SPOSetMap.find(aset);
  if ((iter != SPOSetMap.end()) && (Occ == last_occ))
    app_warning() << "!!!!!!! Identical SPOSets are detected by EinsplineSetBuilder! "
                     "Implicit sharing one SPOSet for spin-up and spin-down electrons has been removed. "
                     "Each determinant creates its own SPOSet with dedicated memory for spline coefficients. "
                     "To avoid increasing the memory footprint of spline coefficients, "
                     "create a single SPOset outside the determinantset using 'sposet_collection' "
                     "and reference it by name on the determinant line."
                  << std::endl;

  if (FullBands[spinSet] == 0)
    FullBands[spinSet] = std::make_unique<std::vector<BandInfo>>();

  // set the internal parameters
  if (spinSet == 0)
    set_metadata(numOrbs, twist_num_inp, twist_inp, skipChecks);

  //////////////////////////////////
  // Create the OrbitalSet object
  //////////////////////////////////
  Timer mytimer;
  mytimer.restart();
  OccupyBands(spinSet, sortBands, numOrbs, skipChecks);
  if (spinSet == 0)
    TileIons();

  //read g-vectors and set MeshSize based on g-vectors and meshfactor
  if (!ReadGvectors_ESHDF())
    throw UniformCommunicateError("Failed to load g-vectors.");

  Precision spo_precision = runtime_options_.precision;
  if (!spo_prec.empty())
  {
    if (spo_prec == "single" || spo_prec == "float" || spo_prec == "fp32")
      spo_precision = Precision::FP32;
    else if (spo_prec == "double" || spo_prec == "fp64")
      spo_precision = Precision::FP64;
    else
      throw UniformCommunicateError("EinsplineSetBuilder precision must be 'fp32'/'fp64' (or 'single'/'float'/'double'), got '" +
                                    spo_prec + "'.");
  }
#if defined(MIXED_PRECISION)
  if (spo_precision == Precision::FP64)
  {
    app_log() << "\t  MIXED_PRECISION=1 Overwriting the einspline storage to fp32.\n";
    spo_precision = Precision::FP32;
  }
#endif
  const bool use_single = (spo_precision == Precision::FP32);
  app_summary() << "    Using " << (use_single ? "fp32" : "fp64") << " precision B-spline coefficients."
                << std::endl;

  const bool use_hybridrep = hybrid_rep == "yes";
  app_summary() << "    Using " << (use_hybridrep ? "hybrid" : "regular 3D cublic B-spline")
                << " orbital representation." << std::endl;

  // safeguard for a removed feature
  if (truncate == "yes")
    throw UniformCommunicateError(
        "The 'truncate' feature of spline SPO has been removed. Please use hybrid orbital representation.");

  if (!MixedSplineReader)
  {
    if (use_hybridrep)
      if (use_single)
        MixedSplineReader = std::make_unique<HybridRepSetReader<float>>(this, !use_real_splines_);
      else
        MixedSplineReader = std::make_unique<HybridRepSetReader<double>>(this, !use_real_splines_);
    else if (use_single)
      MixedSplineReader = std::make_unique<SplineSetReader<float>>(this, !use_real_splines_);
    else
      MixedSplineReader = std::make_unique<SplineSetReader<double>>(this, !use_real_splines_);
  }

  MixedSplineReader->setCommon(XMLRoot);
  auto OrbitalSet =
      MixedSplineReader->create_spline_set(spo_object_name, spinSet, obtainMemoryAttributes(cur), numOrbs);
  if (!OrbitalSet)
    throw UniformCommunicateError("Failed to create SPOSet*");
  app_log() << "Time spent in creating B-spline SPOs " << mytimer.elapsed() << " sec" << std::endl;
  OrbitalSet->finalizeConstruction();
  SPOSetMap[aset] = OrbitalSet.get();
  return OrbitalSet;
}

std::unique_ptr<SPOSet> EinsplineSetBuilder::createSPOSet(xmlNodePtr cur, SPOSetInputInfo& input_info)
{
  if (MixedSplineReader == 0)
    throw UniformCommunicateError("EinsplineSetExtended<T> cannot create a SPOSet");

  std::string spo_object_name;
  int spinSet(0);
  OhmmsAttributeSet a;
  a.add(spinSet, "spindataset");
  a.add(spinSet, "group");
  a.add(spo_object_name, "name");
  a.add(spo_object_name, "id", {}, TagStatus::DEPRECATED);

  a.put(cur);

  //allow only non-overlapping index sets and use the max index as the identifier
  int norb = input_info.max_index();
  H5OrbSet aset(H5FileName, spinSet, norb);

  auto bspline_zd =
      MixedSplineReader->create_spline_set(spo_object_name, spinSet, obtainMemoryAttributes(cur), input_info);
  if (bspline_zd)
    SPOSetMap[aset] = bspline_zd.get();
  return bspline_zd;
}

} // namespace qmcplusplus

//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Luke Shulenburger, lshulen@sandia.gov, Sandia National Laboratories
//                    Jaron T. Krogel, krogeljt@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Luke Shulenburger, lshulen@sandia.gov, Sandia National Laboratories
//////////////////////////////////////////////////////////////////////////////////////

#include "RadialJastrowBuilder.h"
#include "Utilities/ModernStringUtils.hpp"
#include <type_traits>
#include <PlatformSelector.hpp>
#include "QMCWaveFunctions/Jastrow/J1OrbitalSoA.h"
#include "QMCWaveFunctions/Jastrow/J1Spin.h"
#include "QMCWaveFunctions/Jastrow/TwoBodyJastrow.h"
#include "QMCWaveFunctions/CorrelationsBuilder.h"
#include "QMCWaveFunctions/Jastrow/RPAJastrow.h"
#include "LongRange/LRHandlerBase.h"
#include "QMCWaveFunctions/Jastrow/SplineFunctors.h"
#include "QMCWaveFunctions/Jastrow/LRBreakupUtilities.h"
#include "LongRange/LRRPAHandlerTemp.h"
#include "QMCWaveFunctions/Jastrow/LRBreakupUtilities.h"
#include "QMCWaveFunctions/Jastrow/BsplineFunctor.h"
#include "QMCWaveFunctions/Jastrow/PadeFunctors.h"
#include "QMCWaveFunctions/Jastrow/ShortRangeCuspFunctor.h"
#include "QMCWaveFunctions/Jastrow/UserFunctor.h"
#include "Platforms/Host/OutputManager.h"
#include "Message/UniformCommunicateError.h"
#include <iostream>


namespace qmcplusplus
{
// quick helper class to allow use of RPA
class RPAFunctor
{};

RadialJastrowBuilder::RadialJastrowBuilder(Communicate& comm,
                                           ParticleSet& target,
                                           ParticleSet& source,
                                           const RuntimeOptions& runtime_options)
    : WaveFunctionComponentBuilder(comm, target, "RadialJastrowBuilder"),
      SourcePtcl(&source),
      runtime_options_(runtime_options)
{
  NameOpt      = "0";
  TypeOpt      = "unknown";
  Jastfunction = "unknown";
  SpinOpt      = "no";
}

RadialJastrowBuilder::RadialJastrowBuilder(Communicate& comm,
                                           ParticleSet& target,
                                           const RuntimeOptions& runtime_options)
    : WaveFunctionComponentBuilder(comm, target, "RadialJastrowBuilder"),
      SourcePtcl(NULL),
      runtime_options_(runtime_options)
{
  NameOpt      = "0";
  TypeOpt      = "unknown";
  Jastfunction = "unknown";
  SpinOpt      = "no";
}

// helper method for dealing with functor incompatible with Open Boundaries
void RadialJastrowBuilder::guardAgainstOBC()
{
  if (targetPtcl.getLattice().SuperCellEnum == SUPERCELL_OPEN)
  {
    app_error() << Jastfunction << " relies on the total density for its form\n";
    app_error() << "but open boundary conditions are requested.  Please choose other forms of Jastrow\n";
  }
}

// helper method for dealing with functor incompatible with PBC
void RadialJastrowBuilder::guardAgainstPBC()
{
  if (targetPtcl.getLattice().SuperCellEnum != SUPERCELL_OPEN)
  {
    app_error() << Jastfunction << " does not support a cutoff, but is requested with\n";
    app_error() << "periodic boundary conditions, please choose other forms of Jastrow\n";
  }
}

template<class RadFuncType>
void RadialJastrowBuilder::initTwoBodyFunctor(RadFuncType& functor, double fac)
{}

template<>
void RadialJastrowBuilder::initTwoBodyFunctor(BsplineFunctor<RealType>& bfunc, double fac)
{
  if (targetPtcl.getLattice().SuperCellEnum == SUPERCELL_OPEN) // for open systems, do nothing
  {
    return;
  }
  app_log() << "  Initializing Two-Body with RPA Jastrow " << std::endl;
  std::vector<RealType> rpaValues;
  int npts = bfunc.NumParams;
  if (rpaValues.empty())
  {
    rpaValues.resize(npts);
    LRRPAHandlerTemp<RPABreakup<RealType>, LPQHIBasis> rpa(targetPtcl, -1.0);
    rpa.Breakup(targetPtcl, -1.0);
    RealType dr = bfunc.cutoff_radius / static_cast<RealType>(npts);
    RealType r  = 0;
    for (int i = 0; i < npts; i++)
    {
      rpaValues[i] = rpa.evaluate(r, 1.0 / r); //y[i]=fac*rpa.evaluate(r,1.0/r);
      r += dr;
    }
  }
  RealType last = rpaValues[npts - 1];

  for (int i = 0; i < npts; i++)
    bfunc.Parameters[i] = fac * (rpaValues[i] - last);
  bfunc.reset();
}


template<class RadFuncType>
std::unique_ptr<WaveFunctionComponent> RadialJastrowBuilder::createJ2(xmlNodePtr cur, bool use_offload)
{
  ReportEngine PRE(class_name_, "createJ2(xmlNodePtr)");
  using Real = typename RadFuncType::real_type;

  std::string input_name(getXMLAttributeValue(cur, "name"));
  std::string j2name = input_name.empty() ? "J2_" + Jastfunction : input_name;
  const size_t ndim  = targetPtcl.getLattice().ndim;
  SpeciesSet& species(targetPtcl.getSpeciesSet());
  auto J2 = std::make_unique<TwoBodyJastrow<Real>>(j2name, targetPtcl, use_offload);

  std::string init_mode("0");
  {
    OhmmsAttributeSet hAttrib;
    hAttrib.add(init_mode, "init");
    hAttrib.put(cur);
  }

  cur = cur->xmlChildrenNode;
  while (cur != NULL)
  {
    std::string cname((const char*)cur->name);
    if (cname == "correlation")
    {
      OhmmsAttributeSet rAttrib;
      RealType cusp = -1e10;
      std::string spA(species.speciesName[0]);
      std::string spB(species.speciesName[0]);
      std::string pairType("0");
      rAttrib.add(spA, "speciesA");
      rAttrib.add(spB, "speciesB");
      rAttrib.add(pairType, "pairType");
      rAttrib.add(cusp, "cusp");

      rAttrib.put(cur);
      if (pairType[0] == '0')
      {
        pairType = spA + spB;
      }
      else
      {
        PRE.warning("pairType is deprecated. Use speciesA/speciesB");
        //overwrite the species
        spA = pairType[0];
        spB = pairType[1];
      }

      int ia        = species.findSpecies(spA);
      int ib        = species.findSpecies(spB);
      int chargeInd = species.addAttribute("charge");
      int massInd   = species.addAttribute("mass");
      std::string illegal_species;
      if (ia == species.size())
        illegal_species = spA;
      if (ib == species.size())
      {
        if (illegal_species.size())
          illegal_species += " and ";
        illegal_species += spB;
      }
      if (illegal_species.size())
        PRE.error("species " + illegal_species + " requested for Jastrow " + j2name +
                      " does not exist in ParticleSet " + targetPtcl.getName(),
                  true);
      if (ia == ib && (targetPtcl.last(ia) - targetPtcl.first(ia) == 1))
        PRE.error("Failed to add " + spA + spB + " correlation for only 1 " + spA +
                      " particle. Please remove it from two-body Jastrow.",
                  true);
      if (cusp < -1e6)
      { // see eq. (9) in https://arxiv.org/abs/2003.06506
        RealType qq       = species(chargeInd, ia) * species(chargeInd, ib);
        RealType red_mass = species(massInd, ia) * species(massInd, ib) / (species(massInd, ia) + species(massInd, ib));
        RealType dim_factor = (ia == ib) ? 1.0 / (ndim + 1) : 1.0 / (ndim - 1);
        if (ndim == 1)
          dim_factor = 1.0 / (ndim + 1);
        cusp = -2 * qq * red_mass * dim_factor;
      }
      app_summary() << "    Radial function for species: " << spA << " - " << spB << std::endl;
      app_debug() << "    RadialJastrowBuilder adds a functor with cusp = " << cusp << std::endl;

      const auto coef_id = extractCoefficientsID(cur);
      auto functor       = std::make_unique<RadFuncType>(coef_id.empty() ? j2name + "_" + spA + spB : coef_id);
      functor->setCusp(cusp);
      functor->setPeriodic(targetPtcl.getLattice().SuperCellEnum != SUPERCELL_OPEN);
      functor->cutoff_radius   = targetPtcl.getLattice().WignerSeitzRadius;
      bool functor_initialized = functor->put(cur);
      if (!functor_initialized && init_mode == "rpa")
      {
        initTwoBodyFunctor(*functor, -cusp / 0.5);
      }

      app_summary() << std::endl;

      if (is_manager() && outputManager.isActive(Verbosity::DEBUG))
      {
        const std::string fname = "J2." + NameOpt + "." + pairType + ".g" + zeroPadInteger(getGroupID(), 3) + ".dat";
        std::ofstream os(fname);
        if (os)
          print(*functor, os);
        else
          app_warning() << "Could not open Jastrow diagnostic " << fname << '\n';
      }

      J2->addFunc(ia, ib, std::move(functor));
    }
    cur = cur->next;
  }

  // compute Chiesa Correction based on the current J2 parameters
  J2->ChiesaKEcorrection();

  // Ye: actually don't know what uk.dat is used for
  if (targetPtcl.getLattice().SuperCellEnum)
    computeJ2uk(J2->getPairFunctions());

  // sanity check before returning the constructed J2
  J2->checkSanity();

  return J2;
}


template<class RadFuncType>
void RadialJastrowBuilder::computeJ2uk(const std::vector<RadFuncType*>& functors)
{
  const int numPoints = 1000;
  RealType vol        = targetPtcl.getLattice().Volume;
  int nsp             = targetPtcl.groups();
  FILE* fout          = nullptr;
  if (is_manager() && outputManager.isActive(Verbosity::DEBUG))
  {
    const std::string fname = "uk." + NameOpt + ".g" + zeroPadInteger(getGroupID(), 3) + ".dat";
    fout                    = fopen(fname.c_str(), "w");
    if (!fout)
      app_warning() << "Could not open Jastrow diagnostic " << fname << '\n';
  }
  for (int iG = 0; iG < targetPtcl.getSimulationCell().getKLists().getKSQ().size(); iG++)
  {
    RealType Gmag = std::sqrt(targetPtcl.getSimulationCell().getKLists().getKSQ()[iG]);
    RealType sum  = 0.0;
    RealType uk   = 0.0;
    for (int i = 0; i < targetPtcl.groups(); i++)
    {
      int Ni          = targetPtcl.last(i) - targetPtcl.first(i);
      RealType aparam = 0.0;
      for (int j = 0; j < targetPtcl.groups(); j++)
      {
        int Nj = targetPtcl.last(j) - targetPtcl.first(j);
        if (functors[i * nsp + j])
        {
          auto& ufunc     = *functors[i * nsp + j];
          RealType radius = ufunc.cutoff_radius;
          RealType k      = Gmag;
          RealType dr     = radius / (RealType)(numPoints - 1);
          for (int ir = 0; ir < numPoints; ir++)
          {
            RealType r = dr * (RealType)ir;
            RealType u = ufunc.evaluate(r);
            aparam += (1.0 / 4.0) * k * k * 4.0 * M_PI * r * std::sin(k * r) / k * u * dr;
            uk += 0.5 * 4.0 * M_PI * r * std::sin(k * r) / k * u * dr * (RealType)Nj / (RealType)(Ni + Nj);
          }
        }
      }
      //app_log() << "A = " << aparam << std::endl;
      sum += Ni * aparam / vol;
    }
    if (fout)
      fprintf(fout, "%1.8f %1.12e %1.12e\n", Gmag, uk, sum);
  }
  if (fout)
    fclose(fout);
}

// specialiation for J2 RPA jastrow.
template<>
std::unique_ptr<WaveFunctionComponent> RadialJastrowBuilder::createJ2<RPAFunctor>(xmlNodePtr cur, bool use_offload)
{
  auto rpajastrow = std::make_unique<RPAJastrow>(targetPtcl);
  rpajastrow->put(cur);
  return rpajastrow;
}

template<class RadFuncType, bool SPIN>
std::unique_ptr<WaveFunctionComponent> RadialJastrowBuilder::createJ1(xmlNodePtr cur)
{
  ReportEngine PRE(class_name_, "createJ1(xmlNodePtr)");
  using Real   = typename RadFuncType::real_type;
  using J1Type = typename std::conditional<SPIN, J1Spin<RealType>, J1OrbitalSoA<Real>>::type;

  std::string input_name(getXMLAttributeValue(cur, "name"));
  std::string jname = input_name.empty() ? Jastfunction : input_name;

  std::string useGPU;
  OhmmsAttributeSet attr;
  attr.add(useGPU, "gpu", CPUOMPTargetSelector::candidate_values);
  attr.put(cur);

  if (useGPU.empty())
    useGPU = SourcePtcl->getCoordinates().getKind() == DynamicCoordinateKind::DC_POS_OFFLOAD ? "yes" : "no";

  bool use_offload = false;
  if (CPUOMPTargetSelector::selectPlatform(useGPU) == PlatformKind::OMPTARGET)
  {
    if (SourcePtcl->getCoordinates().getKind() != DynamicCoordinateKind::DC_POS_OFFLOAD)
    {
      std::ostringstream msg;
      msg << R"(Offload enabled Jastrow needs the gpu="yes" attribute in the ")" << SourcePtcl->getName()
          << "\" particleset" << std::endl;
      throw UniformCommunicateError(msg.str());
    }
    app_summary() << "    Running OpenMP offload code path." << std::endl;
    use_offload = true;
  }

  auto J1 = std::make_unique<J1Type>(jname, *SourcePtcl, targetPtcl, use_offload);

  xmlNodePtr kids = cur->xmlChildrenNode;

  // Find the number of the source species
  SpeciesSet& sSet = SourcePtcl->getSpeciesSet();
  SpeciesSet& tSet = targetPtcl.getSpeciesSet();
  bool success     = false;
  while (kids != NULL)
  {
    std::string kidsname(lowerCase(castXMLCharToChar(kids->name)));
    if (kidsname == "correlation")
    {
      std::string speciesA;
      std::string speciesB;
      RealType cusp(0);
      OhmmsAttributeSet rAttrib;
      rAttrib.add(speciesA, "elementType");
      rAttrib.add(speciesA, "speciesA");
      rAttrib.add(speciesB, "speciesB");
      rAttrib.add(cusp, "cusp");
      rAttrib.put(kids);

      const auto coef_id = extractCoefficientsID(kids);
      auto functor       = std::make_unique<RadFuncType>(coef_id.empty() ? jname + "_" + speciesA + speciesB : coef_id);
      functor->setPeriodic(SourcePtcl->getLattice().SuperCellEnum != SUPERCELL_OPEN);
      functor->cutoff_radius = targetPtcl.getLattice().WignerSeitzRadius;
      functor->setCusp(cusp);
      const int ig = sSet.findSpecies(speciesA);
      const int jg = speciesB.size() ? tSet.findSpecies(speciesB) : -1;
      if (ig == sSet.getTotalNum())
      {
        PRE.error("species " + speciesA + " requested for Jastrow " + jname + " does not exist in ParticleSet " +
                      SourcePtcl->getName(),
                  true);
      }
      if (jg == tSet.getTotalNum())
      {
        PRE.error("species " + speciesB + " requested for Jastrow " + jname + " does not exist in ParticleSet " +
                      targetPtcl.getName(),
                  true);
      }
      app_summary() << "    Radial function for element: " << speciesA << " - "
                    << (speciesB.empty() ? targetPtcl.getName() : speciesB) << std::endl;
      functor->put(kids);
      app_summary() << std::endl;
      if (is_manager() && outputManager.isActive(Verbosity::DEBUG))
      {
        const std::string fname =
            jname + "." + NameOpt + "." + speciesA + speciesB + ".g" + zeroPadInteger(getGroupID(), 3) + ".dat";
        std::ofstream os(fname);
        if (!os)
          app_warning() << "Could not open Jastrow diagnostic " << fname << '\n';
        else if constexpr (std::is_same_v<RadFuncType, PadeFunctor<RealType>> ||
                           std::is_same_v<RadFuncType, Pade2ndOrderFunctor<RealType>>)
        {
          double plotextent = 10.0;
          print(*functor.get(), os, plotextent);
        }
        else
        {
          print(*functor.get(), os);
        }
      }
      J1->addFunc(ig, std::move(functor), jg);
      success = true;
    }
    kids = kids->next;
  }

  // sanity check before returning the constructed J1
  J1->checkSanity();

  if (success)
    return J1;
  else
  {
    PRE.error("BsplineJastrowBuilder failed to add an One-Body Jastrow.");
    return std::unique_ptr<WaveFunctionComponent>();
  }
}

// specialiation for J1 RPA jastrow.  Note that the long range part is not implemented
template<>
std::unique_ptr<WaveFunctionComponent> RadialJastrowBuilder::createJ1<RPAFunctor>(xmlNodePtr cur)
{
  using Real             = RealType;
  using SplineEngineType = CubicBspline<Real, LINEAR_1DGRID, FIRSTDERIV_CONSTRAINTS>;
  using RadFunctorType   = CubicSplineSingle<Real, SplineEngineType>;
  using GridType         = LinearGrid<Real>;
  using HandlerType      = LRHandlerBase;
  using J1Type           = J1OrbitalSoA<Real>;

  std::string input_name;
  std::string rpafunc = "RPA";
  OhmmsAttributeSet a;
  a.add(input_name, "name");
  a.add(rpafunc, "function");
  a.put(cur);
  ParameterSet params;
  RealType Rs(-1.0);
  RealType Kc(-1.0);
  params.add(Rs, "rs");
  params.add(Kc, "kc");
  params.put(cur);

  std::string jname = input_name.empty() ? Jastfunction : input_name;

  HandlerType* myHandler = nullptr;
  if (Rs < 0)
  {
    Rs = std::pow(3.0 / 4.0 / M_PI * targetPtcl.getLattice().Volume / static_cast<RealType>(targetPtcl.getTotalNum()),
                  1.0 / 3.0);
  }
  if (Kc < 0)
  {
    Kc = 1e-6;
  }
  if (rpafunc == "RPA")
  {
    myHandler = new LRRPAHandlerTemp<EPRPABreakup<RealType>, LPQHIBasis>(targetPtcl, Kc);
    app_log() << "  using e-p RPA" << std::endl;
  }
  else if (rpafunc == "dRPA")
  {
    myHandler = new LRRPAHandlerTemp<derivEPRPABreakup<RealType>, LPQHIBasis>(targetPtcl, Kc);
    app_log() << "  using e-p derivRPA" << std::endl;
  }
  myHandler->Breakup(targetPtcl, Rs);

  Real Rcut        = myHandler->get_rc() - 0.1;
  GridType* myGrid = new GridType;
  int npts         = static_cast<int>(Rcut / 0.01) + 1;
  myGrid->set(0, Rcut, npts);

  //create the numerical functor
  auto nfunc                       = std::make_unique<RadFunctorType>();
  ShortRangePartAdapter<Real>* SRA = new ShortRangePartAdapter<Real>(myHandler);
  SRA->setRmax(Rcut);
  nfunc->initialize(SRA, myGrid);

  auto J1 = std::make_unique<J1Type>(jname, *SourcePtcl, targetPtcl, false);

  SpeciesSet& sSet = SourcePtcl->getSpeciesSet();
  for (int ig = 0; ig < sSet.getTotalNum(); ig++)
  {
    J1->addFunc(ig, std::move(nfunc));
  }

  return J1;
}


std::unique_ptr<WaveFunctionComponent> RadialJastrowBuilder::buildComponent(xmlNodePtr cur)
{
  ReportEngine PRE(class_name_, "put(xmlNodePtr)");
  std::string useGPU;
  std::string precision;
  OhmmsAttributeSet aAttrib;
  aAttrib.add(NameOpt, "name");
  aAttrib.add(TypeOpt, "type");
  aAttrib.add(Jastfunction, "function");
  aAttrib.add(SpinOpt, "spin", {"no", "yes"});
  aAttrib.add(useGPU, "gpu", CPUOMPTargetSelector::candidate_values);
  aAttrib.add(precision, "precision");
  aAttrib.put(cur);
  NameOpt      = lowerCase(NameOpt);
  TypeOpt      = lowerCase(TypeOpt);
  Jastfunction = lowerCase(Jastfunction);
  SpinOpt   = lowerCase(SpinOpt);
  precision = lowerCase(precision);
  Precision jastrow_prec = runtime_options_.precision;
  if (!precision.empty())
  {
    if (precision == "fp32")
      jastrow_prec = Precision::FP32;
    else if (precision == "fp64")
      jastrow_prec = Precision::FP64;
    else
      throw UniformCommunicateError("RadialJastrowBuilder precision must be 'fp32' or 'fp64'.");
  }
#if defined(MIXED_PRECISION)
  jastrow_prec = Precision::FP32;
#endif
  const bool use_fp32 = (jastrow_prec == Precision::FP32);

  SpeciesSet& species(targetPtcl.getSpeciesSet());
  int chargeInd = species.addAttribute("charge");

  if (TypeOpt.find("one") < TypeOpt.size())
  {
    // it's a one body jastrow factor
    if (Jastfunction == "bspline")
    {
      if (SpinOpt == "yes")
        return createJ1<BsplineFunctor<RealType>, true>(cur);
      else
      {
#ifndef MIXED_PRECISION
        if (use_fp32)
          return createJ1<BsplineFunctor<float>>(cur);
#endif
        return createJ1<BsplineFunctor<RealType>>(cur);
      }
    }
    else if (Jastfunction == "pade")
    {
      guardAgainstPBC();
      if (SpinOpt == "yes")
        return createJ1<PadeFunctor<RealType>, true>(cur);
      else
        return createJ1<PadeFunctor<RealType>>(cur);
    }
    else if (Jastfunction == "pade2")
    {
      guardAgainstPBC();
      return createJ1<Pade2ndOrderFunctor<RealType>>(cur);
    }
    else if (Jastfunction == "shortrangecusp")
    {
      //guardAgainstPBC(); // is this needed?
      if (SpinOpt == "yes")
        return createJ1<ShortRangeCuspFunctor<RealType>, true>(cur);
      else
        return createJ1<ShortRangeCuspFunctor<RealType>>(cur);
    }
    else if (Jastfunction == "user")
    {
      if (SpinOpt == "yes")
        return createJ1<UserFunctor<RealType>, true>(cur);
      else
        return createJ1<UserFunctor<RealType>>(cur);
    }
    else if (Jastfunction == "rpa")
    {
#if !(OHMMS_DIM == 3)
      app_error() << "RPA for one-body jastrow is only available for 3D\n";
#endif
      guardAgainstOBC();
      app_error() << "one body RPA jastrow is not supported at the moment\n";
      //return createJ1<RPAFunctor>(cur);
    }
    else
      app_error() << "Unknown one jastrow body function: " << Jastfunction << ".\n";
  }
  else if (TypeOpt.find("two") < TypeOpt.size())
  {
    // it's a two body jastrow factor
    if (Jastfunction == "bspline")
    {
      if (useGPU.empty())
        useGPU = targetPtcl.getCoordinates().getKind() == DynamicCoordinateKind::DC_POS_OFFLOAD ? "yes" : "no";

      if (CPUOMPTargetSelector::selectPlatform(useGPU) == PlatformKind::OMPTARGET)
      {
        if (targetPtcl.getCoordinates().getKind() != DynamicCoordinateKind::DC_POS_OFFLOAD)
        {
          std::ostringstream msg;
          msg << R"(Offload enabled Jastrow needs the gpu="yes" attribute in the ")" << targetPtcl.getName()
              << "\" particleset" << std::endl;
          throw UniformCommunicateError(msg.str());
        }
        app_summary() << "    Running OpenMP offload code path (precision = " << (use_fp32 ? "fp32" : "fp64") << ")."
                      << std::endl;
#ifndef MIXED_PRECISION
        if (use_fp32)
          return createJ2<BsplineFunctor<float>>(cur, true);
#endif
        return createJ2<BsplineFunctor<RealType>>(cur, true);
      }
      else
      {
#ifndef MIXED_PRECISION
        if (use_fp32)
          return createJ2<BsplineFunctor<float>>(cur);
#endif
        return createJ2<BsplineFunctor<RealType>>(cur);
      }
    }
    else if (Jastfunction == "pade")
    {
      guardAgainstPBC();
      return createJ2<PadeFunctor<RealType>>(cur);
    }
    else if (Jastfunction == "user")
    {
      return createJ2<UserFunctor<RealType>>(cur);
    }
    else if (Jastfunction == "rpa" || Jastfunction == "yukawa")
    {
#if !(OHMMS_DIM == 3)
      app_error() << "RPA for one-body jastrow is only available for 3D\n";
#else
      guardAgainstOBC();
      return createJ2<RPAFunctor>(cur);
#endif
    }
    else
      app_error() << "Unknown two jastrow body function: " << Jastfunction << ".\n";
  }

  APP_ABORT("RadialJastrowBuilder::buildComponent not able to create Jastrow!\n");
  return nullptr;
}

} // namespace qmcplusplus

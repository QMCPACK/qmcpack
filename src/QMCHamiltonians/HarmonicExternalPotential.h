//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Jaron T. Krogel, krogeljt@ornl.gov, Oak Ridge National Laboratory
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Jaron T. Krogel, krogeljt@ornl.gov, Oak Ridge National Laboratory
//////////////////////////////////////////////////////////////////////////////////////


#ifndef QMCPLUSPLUS_HARMONIC_EXTERNAL_POTENTIAL_H
#define QMCPLUSPLUS_HARMONIC_EXTERNAL_POTENTIAL_H

#include "QMCHamiltonians/OperatorBase.h"


namespace qmcplusplus
{
struct HarmonicExternalPotential : public OperatorDependsOnlyOnParticleSet
{
  //data members
  RealType mass;
  RealType energy;
  RealType length;
  PosType center;
  const ParticleSet& Ps;


  //construction/destruction
  HarmonicExternalPotential(ParticleSet& P) : Ps(P)
  {
    setEnergyDomain(POTENTIAL);
    oneBodyQuantumDomain(P);
  }

  ~HarmonicExternalPotential() override {}

  std::string getClassName() const override { return "HarmonicExternalPotential"; }
  //standard interface functions
  bool put(xmlNodePtr cur) override;
  bool get(std::ostream& os) const override;
  std::unique_ptr<OperatorBase> makeClone(ParticleSet& P) const final;

  //functions for physical (hamiltonian component) estimator
  Return_t evaluate(ParticleSet& P) override;

};
} // namespace qmcplusplus
#endif

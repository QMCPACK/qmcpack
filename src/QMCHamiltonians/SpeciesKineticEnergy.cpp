//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Yubo Yang, paul.young.0414@gmail.com, University of Illinois at Urbana-Champaign
//
// File created by: Yubo Yang, paul.young.0414@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////

#include "SpeciesKineticEnergy.h"
#include "QMCWaveFunctions/TrialWaveFunction.h"
#include "BareKineticHelper.h"
#include "OhmmsData/AttributeSet.h"

namespace qmcplusplus
{
SpeciesKineticEnergy::SpeciesKineticEnergy(ParticleSet& P) : tpset(P), hdf5_out(false)
{
  SpeciesSet& tspecies(P.getSpeciesSet());
  int massind = tspecies.getAttribute("mass");

  num_species = tspecies.size();
  app_log() << "SpeciesKineticEnergy is tracking " << num_species << " species." << std::endl;

  species_kinetic.resize(num_species);
  vec_minus_over_2m.resize(num_species);
  species_names.resize(num_species);
  for (int ispec = 0; ispec < num_species; ispec++)
  {
    species_names[ispec]     = tspecies.speciesName[ispec];
    RealType mass            = tspecies(massind, ispec);
    vec_minus_over_2m[ispec] = -1. / (2. * mass);
    app_log() << "  " << species_names[ispec] << " mass = " << mass << std::endl;
  }
};

bool SpeciesKineticEnergy::put(xmlNodePtr cur)
{
  // read hdf5="yes" or "no"
  OhmmsAttributeSet attrib;
  std::string hdf5_flag = "no";
  attrib.add(hdf5_flag, "hdf5");
  attrib.put(cur);

  if (hdf5_flag == "yes")
    hdf5_out = true;
  else if (hdf5_flag == "no")
    hdf5_out = false;
  else
    APP_ABORT("SpeciesKineticEnergy::put() - Please choose \"yes\" or \"no\" for hdf5 flag");
  // end if

  if (hdf5_out)
  { // add this estimator to stat.h5
    update_mode_.set(COLLECTABLE, 1);
  }
  return true;
}

bool SpeciesKineticEnergy::get(std::ostream& os) const
{ // class description
  os << "SpeciesKineticEnergy: " << name_;
  return true;
}

void SpeciesKineticEnergy::addObservables(PropertySetType& plist, BufferType& collectables)
{
  my_index_ = plist.size();
  for (int ispec = 0; ispec < num_species; ispec++)
  { // make columns named "$myName_u", "$myName_d" etc.
    plist.add(name_ + "_" + species_names[ispec]);
  }
  if (hdf5_out)
  { // make room in h5 file and save its index
    h5_index = collectables.size();
    std::vector<RealType> tmp(num_species);
    collectables.add(tmp.begin(), tmp.end());
  }
}

void SpeciesKineticEnergy::registerCollectables(std::vector<ObservableHelper>& h5desc, hdf_archive& file) const
{
  if (!hdf5_out)
    return;

  std::vector<int> ndim(1, num_species);
  h5desc.emplace_back(hdf_path{name_});
  auto& h5o = h5desc.back();
  h5o.set_dimensions(ndim, h5_index);
}

void SpeciesKineticEnergy::setObservables(PropertySetType& plist)
{ // slots in plist must be allocated by addObservables() first
  copy(species_kinetic.begin(), species_kinetic.end(), plist.begin() + my_index_);
}

SpeciesKineticEnergy::Return_t SpeciesKineticEnergy::evaluate(TrialWaveFunction& psi, ParticleSet& P)
{
  std::fill(species_kinetic.begin(), species_kinetic.end(), 0.0);
  RealType wgt  = t_walker_->Weight;
  const auto& G = psi.getG();
  const auto& L = psi.getL();

  for (int iat = 0; iat < P.getTotalNum(); iat++)
  {
    int ispec           = P.GroupID[iat];
    RealType my_kinetic = vec_minus_over_2m[ispec] * laplacian(G[iat], L[iat]);
    if (hdf5_out)
    {
      P.Collectables[h5_index + ispec] += my_kinetic * wgt;
    }
    species_kinetic[ispec] += my_kinetic;
  }

  value_ = 0.0; // Value is no longer used
  return value_;
}

std::unique_ptr<OperatorBase> SpeciesKineticEnergy::makeClone(ParticleSet& qp, const TrialWaveFunction& psi) const
{
  return std::make_unique<SpeciesKineticEnergy>(*this);
}

} // namespace qmcplusplus

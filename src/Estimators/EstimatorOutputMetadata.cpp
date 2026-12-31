//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
// Copyright (c) 2026 QMCPACK developers.
//////////////////////////////////////////////////////////////////////////////////////
#include "EstimatorOutputMetadata.h"
#include "Particle/ParticleSet.h"
#include "hdf/hdf_boolean.h"
#include <vector>

namespace qmcplusplus
{
namespace
{
using Real = QMCTraits::FullPrecRealType;

void writeMeasurementCell(hdf_archive& file, const ParticleSet& particles)
{
  const auto& lattice           = particles.getLattice();
  const std::string particleset = particles.getName();
  file.write(particleset, "particleset");

  std::vector<std::string> boundaries;
  for (int axis = 0; axis < QMCTraits::DIM; ++axis)
    boundaries.emplace_back(lattice.BoxBConds[axis] ? "periodic" : "open");
  file.write(boundaries, "simulation_boundary_conditions");

  if (lattice.getExplicitlyDefined() || lattice.SuperCellEnum != SUPERCELL_OPEN)
  {
    file.write(lattice.R, "simulation_cell");
    file.write(std::string("Bohr"), "simulation_cell_units");
  }

  if (lattice.SuperCellEnum != SUPERCELL_OPEN)
  {
    file.write(TinyVector<Real, QMCTraits::DIM>(particles.getTwist()), "twist");
    file.write(std::string("simulation_cell"), "twist_frame");
  }
}
} // namespace

void EstimatorOutputMetadata::writeContext(hdf_archive& file) const
{
  if (!qmc_method.empty())
    file.write(qmc_method, "qmc_method");
  if (!wavefunction.empty())
    file.write(wavefunction, "wavefunction");
  if (!hamiltonian.empty())
    file.write(hamiltonian, "hamiltonian");

  if (particles)
  {
    file.write(hdf_bool_enum{particles->isSpinor()}, "is_spinor");
    writeMeasurementCell(file, *particles);
    writeSpecies(file, *particles);
  }
}

void EstimatorOutputMetadata::writeSpecies(hdf_archive& file, const ParticleSet& particles, bool fixed)
{
  if (fixed)
    file.write(std::string(particles.getName()), "fixed_particleset");

  const auto& species = particles.getSpeciesSet();
  file.push(fixed ? "fixed_species" : "species", true);
  for (int group = 0; group < particles.groups(); ++group)
  {
    file.push(std::to_string(group), true);
    writeSpeciesProperties(file, species, group, particles.groupsize(group));

    // Store both the species-local row order and the corresponding particle-set indices.
    if (fixed)
    {
      Matrix<Real> positions(particles.groupsize(group), QMCTraits::DIM);
      std::vector<int> particle_indices;
      for (int particle = particles.first(group); particle < particles.last(group); ++particle)
      {
        particle_indices.push_back(particle);
        for (int axis = 0; axis < QMCTraits::DIM; ++axis)
          positions(particle - particles.first(group), axis) = particles.R[particle][axis];
      }

      if (!particle_indices.empty())
      {
        file.write(particle_indices, "particle_indices");
        file.write(positions, "positions");
        file.write(std::string("Bohr"), "position_units");
      }
    }
    file.pop();
  }
  file.pop();
}

void EstimatorOutputMetadata::writeSpeciesProperties(hdf_archive& file,
                                                     const SpeciesSet& species,
                                                     int group,
                                                     int population)
{
  file.write(species.speciesName.at(group), "name");
  file.write(population, "population");

  const int charge = species.findAttribute("charge");
  const int mass   = species.findAttribute("mass");
  if (charge >= 0)
  {
    file.write(species(charge, group), "charge");
    file.write(std::string("e"), "charge_units");
  }
  if (mass >= 0)
  {
    file.write(species(mass, group), "mass");
    file.write(std::string("electron_mass"), "mass_units");
  }
}
} // namespace qmcplusplus

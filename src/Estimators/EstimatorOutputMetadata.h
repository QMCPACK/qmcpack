//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
// Copyright (c) 2026 QMCPACK developers.
//////////////////////////////////////////////////////////////////////////////////////
#ifndef QMCPLUSPLUS_ESTIMATOR_OUTPUT_METADATA_H
#define QMCPLUSPLUS_ESTIMATOR_OUTPUT_METADATA_H

#include "Configuration.h"
#include "hdf/hdf_archive.h"
#include <string>

namespace qmcplusplus
{
class ParticleSet;
class SpeciesSet;

/// Shared stat.h5 context. Clones borrow the measured set and copy the resolved names.
struct EstimatorOutputMetadata
{
  const ParticleSet* particles = nullptr;
  std::string wavefunction;
  std::string hamiltonian;
  std::string qmc_method;

  /// Write the instance's typed input and common output fields, leaving the parent group open.
  template<class Input>
  void write(hdf_archive& file,
             const std::string& name,
             const std::string& type,
             const Input& input,
             int schema_version,
             const std::string& representation) const
  {
    file.push(name, true);
    file.push("input", true);
    file.push("_provenance", true);
    // Increment if the public layout, types or meaning of the provenance fields change.
    file.write(0, "schema_version");
    file.pop();
    input.writeHDF(file);
    file.pop();

    file.push("output_metadata", true);
    file.write(type, "type");
    file.write(name, "name");
    file.write(schema_version, "schema_version");
    file.write(representation, "representation");
    writeContext(file);
    file.pop();
    file.pop();
  }

  /// Write ordered species groups beneath the current group, including positions for fixed sites.
  static void writeSpecies(hdf_archive& file, const ParticleSet& particles, bool fixed = false);
  static void writeSpeciesProperties(hdf_archive& file, const SpeciesSet& species, int group, int population);

private:
  void writeContext(hdf_archive& file) const;
};
} // namespace qmcplusplus
#endif

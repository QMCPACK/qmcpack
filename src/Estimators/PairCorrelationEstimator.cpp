//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2025 QMCPACK developers.
//
// File developed by: Peter W. Doak, doakpw@ornl.gov, Oak Ridge National Laboratory
//
// Some code refactored from: QMCHamiltonian/PairCorrEstimator.h
//////////////////////////////////////////////////////////////////////////////////////

#include "PairCorrelationEstimator.h"
#include "EstimatorInput.h"
#include "CPU/math.hpp"
#include "hdf/hdf_boolean.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace qmcplusplus
{

namespace
{
using Real = PairCorrelationEstimator::Real;

Real shellVolume(Real lower, Real upper)
{
  return (4.0 * M_PI / 3) * (upper - lower) * (upper * upper + upper * lower + lower * lower);
}
} // namespace

PairCorrelationEstimator::PairCorrelationEstimator(const PairCorrelationInput& pci,
                                                   const PSPool& pset_pool,
                                                   ParticleSet& elecs,
                                                   DataLocality data_locality)
    : OperatorEstBase(data_locality, pci.get_name(), std::string{PairCorrelationInput::type_tag}),
      input_(pci),
      lattice_(elecs.getLattice())
{
  output_metadata_.particles = &elecs;
  num_species_               = elecs.groups();
  if (num_species_ == 0 || num_species_ != elecs.getSpeciesSet().size())
    throw UniformCommunicateError("PairCorrelation: invalid target species layout");

  n_vec_.resize(num_species_, 0);
  for (int i = 0; i < num_species_; i++)
    n_vec_[i] = elecs.last(i) - elecs.first(i);
  n_e_ = elecs.getTotalNum();

  if (n_e_ <= 0)
    throw UniformCommunicateError("PairCorrelation requires a nonempty target particle set");

  d_aa_id_ = elecs.addTable(elecs, DTModes::ALL_OFF);
  aa_distances_.resize(n_e_);
  aa_displacements_.resize(n_e_);

  if (elecs.getLattice().SuperCellEnum)
  {
    rmax_   = input_.get_explicit_set_rmax() ? input_.get_rmax() : elecs.getLattice().WignerSeitzRadius;
    volume_ = elecs.getLattice().Volume;
  }
  else // Open BC's
  {
    rmax_   = input_.get_rmax();
    volume_ = 1.0;
  }

  if (!qmcplusplus::isfinite(volume_) || volume_ <= 0)
    throw UniformCommunicateError("PairCorrelation requires a finite positive normalization volume");
  if (!qmcplusplus::isfinite(rmax_) || rmax_ <= 0)
    throw UniformCommunicateError("PairCorrelation requires a finite positive cutoff");

  // With both dr and num_bin specified, their product fixes the extent. Otherwise fit whole bins to the cutoff.
  num_bins_ = input_.get_nbins();
  if (input_.get_explicit_set_delta() && input_.get_explicit_set_nbins())
  {
    const Real extent    = input_.get_delta() * num_bins_;
    const Real tolerance = 32 * std::numeric_limits<Real>::epsilon() * std::max(rmax_, extent);
    if (!qmcplusplus::isfinite(extent) || (input_.get_explicit_set_rmax() && std::abs(rmax_ - extent) > tolerance))
      throw UniformCommunicateError("PairCorrelation: explicit bins, spacing and cutoff are inconsistent");
    if (!input_.get_explicit_set_rmax())
      rmax_ = extent;
  }
  else if (input_.get_explicit_set_delta())
    num_bins_ = estimatorinput::uniformBinCount(rmax_, input_.get_delta());

  delta_     = rmax_ / num_bins_;
  delta_inv_ = 1.0 / delta_;
  if (!qmcplusplus::isfinite(rmax_) || !qmcplusplus::isfinite(delta_inv_) || delta_ <= 0)
    throw UniformCommunicateError("PairCorrelation: derived histogram extent or spacing is not representable");

  if (static_cast<size_t>(num_species_) > static_cast<size_t>(std::numeric_limits<int>::max()) / num_species_)
    throw UniformCommunicateError("PairCorrelation: species-pair index range is too large");

  // Map either ordering of a dynamic pair to one channel in the upper triangle.
  pair_ids_.resize(static_cast<size_t>(num_species_) * num_species_);
  for (int i = 0; i < num_species_; ++i)
    for (int j = 0; j < num_species_; ++j)
      pair_ids_[i * num_species_ + j] = gen_pair_id(i, j, num_species_);

  for (int i = 0; i < num_species_; ++i)
    for (int j = i; j < num_species_; ++j)
      pair_counts_.push_back(i == j ? Real(n_vec_[i]) * (n_vec_[i] - 1) / 2 : Real(n_vec_[i]) * n_vec_[j]);

  std::string fixed_name;
  for (const auto& source : input_.get_sources())
    if (source != elecs.getName())
    {
      if (!fixed_name.empty() && source != fixed_name)
        throw UniformCommunicateError("PairCorrelation: each estimator accepts one fixed particle set");
      fixed_name = source;
    }

  if (!fixed_name.empty())
  {
    for (int k = 0; k < elecs.getNumDistTables(); ++k)
      if (elecs.getDistTable(k).get_origin().getName() == fixed_name)
      {
        fixed_ = &elecs.getDistTable(k).get_origin();
        break;
      }
    if (!fixed_)
      fixed_ = &getParticleSet(pset_pool, fixed_name);
    if (fixed_->groups() != fixed_->getSpeciesSet().size())
      throw UniformCommunicateError("PairCorrelation: invalid fixed species layout");
    ab_id_ = elecs.addTable(*fixed_, DTModes::NEED_FULL_TABLE_ANYTIME);

    // Fixed-dynamic channels follow the dynamic pairs, with the dynamic species varying fastest.
    ab_offset_ = pair_counts_.size();
    for (int i = 0; i < fixed_->groups(); ++i)
      for (int j = 0; j < num_species_; ++j)
        pair_counts_.push_back(Real(fixed_->groupsize(i)) * n_vec_[j]);
  }

  if (pair_counts_.size() > static_cast<size_t>(std::numeric_limits<int>::max()) / num_bins_)
    throw UniformCommunicateError("PairCorrelation: requested histogram is too large");
  data_.resize(num_bins_ * pair_counts_.size());
  set_norm_factor();
  report();
}

PairCorrelationEstimator::PairCorrelationEstimator(const PairCorrelationEstimator& pce, DataLocality dl)
    : qmcplusplus::PairCorrelationEstimator(pce)
{
  data_locality_ = dl;
  data_.resize(pce.data_.size());
}

// Both orders of a species pair index the same row of norm_factor_.
int PairCorrelationEstimator::gen_pair_id(const int ig, const int jg, const int ns)
{
  if (jg < ig)
    return ns * (ns - 1) / 2 - (ns - jg) * (ns - jg - 1) / 2 + ig;
  else
    return ns * (ns - 1) / 2 - (ns - ig) * (ns - ig - 1) / 2 + jg;
}

void PairCorrelationEstimator::accumulate(const RefVector<MCPWalker>& walkers,
                                          const RefVector<ParticleSet>& psets,
                                          const RefVector<TrialWaveFunction>& wfns,
                                          const RefVector<QMCHamiltonian>& hams,
                                          RandomBase<FullPrecReal>& rng)
{
  if (walkers.empty())
    return;

  // The shell normalization was computed for the original simulation cell.
  const auto& cell = psets.front().get().getLattice();
  if (!(cell.R == lattice_.R && cell.BoxBConds == lattice_.BoxBConds))
    throw std::runtime_error("PairCorrelation: target cell changed; reconstruct the estimator");

  for (int iw = 0; iw < walkers.size(); ++iw)
  {
    const Real weight = walkers[iw].get().Weight;
    if (weight == 0)
      continue;

    // Visit the lower triangle of the distance table so each unordered pair contributes once.
    ParticleSet& pset = psets[iw];
    const auto& dii(pset.getDistTableAA(d_aa_id_));
    for (int iat = 1; iat < dii.centers(); ++iat)
    {
      dii.evalRow(pset, iat, aa_distances_, aa_displacements_, 0, iat);
      const int ig = pset.GroupID[iat];
      for (int j = 0; j < iat; ++j)
      {
        const Real r = aa_distances_[j];
        if (r < rmax_)
        {
          const int loc     = std::min(num_bins_ - 1, static_cast<int>(delta_inv_ * r));
          const int jg      = pset.GroupID[j];
          const int pair_id = pair_ids_[ig * num_species_ + jg];
          data_[pair_id * num_bins_ + loc] += weight * norm_factor_(pair_id, loc);
        }
      }
    }

    // For distinct particle sets every entry in the rectangular table is a separate pair.
    if (fixed_)
    {
      const auto& ab           = pset.getDistTableAB(ab_id_);
      const auto& fixed_groups = ab.get_origin().GroupID;
      for (int iat = 0; iat < ab.targets(); ++iat)
      {
        const int dynamic_group = pset.GroupID[iat];
        const auto& dist        = ab.getDistRow(iat);
        const int offset        = ab_offset_ + dynamic_group;
        for (int j = 0; j < ab.centers(); ++j)
        {
          const Real r = dist[j];
          if (r < rmax_)
          {
            const int pair_id = offset + fixed_groups[j] * num_species_;
            const int bin     = std::min(num_bins_ - 1, static_cast<int>(delta_inv_ * r));
            data_[pair_id * num_bins_ + bin] += weight * norm_factor_(pair_id, bin);
          }
        }
      }
    }

    walkers_weight_ += weight;
  }
}

const ParticleSet& PairCorrelationEstimator::getParticleSet(const PSPool& pset_pool, const std::string& psname) const
{
  auto pset_iter(pset_pool.find(psname));
  if (pset_iter == pset_pool.end())
  {
    throw UniformCommunicateError("Particle set pool does not contain \"" + psname +
                                  "\" so PairCorrelationEstimator::getParticleSet fails!");
  }
  return *(pset_iter->second.get());
}

void PairCorrelationEstimator::registerOperatorEstimator(hdf_archive& file)
{
  // Bump when public paths, fields (required or optional), types, axes, encoding, units or conventions change.
  // Bump when public paths, fields, types, axes, units or normalization conventions change.
  constexpr int schema_version = 0;

  std::vector<Real> edges(static_cast<std::size_t>(num_bins_) + 1);
  for (int i = 0; i < num_bins_; ++i)
    edges[i] = i * delta_;
  edges.back() = rmax_;

  h5desc_.clear();
  const auto add_history = [&](const char* kind, int i, int j) {
    h5desc_.emplace_back(hdf_path(my_name_) / kind / std::to_string(i) / std::to_string(j));
    h5desc_.back().set_dimensions({num_bins_}, (h5desc_.size() - 1) * num_bins_);
  };

  for (int i = 0; i < num_species_; ++i)
    for (int j = i; j < num_species_; ++j)
      add_history("species", i, j);
  if (fixed_)
    for (int i = 0; i < fixed_->groups(); ++i)
      for (int j = 0; j < num_species_; ++j)
        add_history("fixed_species", i, j);

  output_metadata_.write(file, my_name_, my_type_, input_, schema_version, "radial_histogram");
  file.push(hdf_path(my_name_) / "output_metadata");
  std::vector<Real> shell_volumes(num_bins_);
  for (int bin = 0; bin < num_bins_; ++bin)
    shell_volumes[bin] = shellVolume(edges[bin], edges[bin + 1]);
  file.write(edges, "bin_edges");
  file.write(shell_volumes, "shell_volumes");
  file.write(delta_, "bin_width");
  file.write(rmax_, "cutoff");
  file.write(volume_, "normalization_volume");
  file.write(std::string("Bohr"), "length_units");
  file.write(std::string("Bohr^3"), "volume_units");
  file.write(std::string("1"), "value_units");
  file.write(hdf_bool_enum{lattice_.SuperCellEnum != SUPERCELL_OPEN}, "periodic_normalization");
  file.write(std::string("pair_count*normalization_volume/(pair_population*shell_volume)"), "normalization");
  if (fixed_)
    EstimatorOutputMetadata::writeSpecies(file, *fixed_, true);

  // Write the number of possible pairs in the same order as the histogram slices.
  int channel           = 0;
  const auto write_pair = [&](const char* kind, int i, int j) {
    file.push(hdf_path(kind) / std::to_string(i) / std::to_string(j), true);
    file.write(pair_counts_[channel++], "pair_population");
    file.pop();
  };
  for (int i = 0; i < num_species_; ++i)
    for (int j = i; j < num_species_; ++j)
      write_pair("species", i, j);
  if (fixed_)
    for (int i = 0; i < fixed_->groups(); ++i)
      for (int j = 0; j < num_species_; ++j)
        write_pair("fixed_species", i, j);
  file.pop();
}

void PairCorrelationEstimator::set_norm_factor()
{
  norm_factor_.resize(pair_counts_.size(), num_bins_);
  for (int bin = 0; bin < num_bins_; ++bin)
  {
    const Real lower        = bin * delta_;
    const Real upper        = bin == num_bins_ - 1 ? rmax_ : (bin + 1) * delta_;
    const Real shell_volume = shellVolume(lower, upper);
    if (!qmcplusplus::isfinite(shell_volume) || shell_volume <= 0)
      throw UniformCommunicateError("PairCorrelation: shell volume is not representable");

    // Divide by the expected shell count for uniform particles. An empty channel stays zero.
    for (std::size_t channel = 0; channel < pair_counts_.size(); ++channel)
    {
      norm_factor_(channel, bin) = pair_counts_[channel] > 0 ? volume_ / (pair_counts_[channel] * shell_volume) : 0;
      if (pair_counts_[channel] > 0 &&
          (!qmcplusplus::isfinite(norm_factor_(channel, bin)) || norm_factor_(channel, bin) <= 0))
        throw UniformCommunicateError("PairCorrelation: histogram normalization is not representable");
    }
  }
}

void PairCorrelationEstimator::startBlock(int steps) {}

void PairCorrelationEstimator::report()
{
  app_log() << "PairCorrEstimator report" << std::endl;
  app_log() << "  num_species = " << num_species_ << std::endl;
  app_log() << "  Volume      = " << volume_ << std::endl;
  app_log() << "  Dmax        = " << rmax_ << std::endl;
  app_log() << "  NumBins     = " << num_bins_ << std::endl;
  app_log() << "  Delta       = " << delta_ << std::endl;
  app_log() << "  DeltaInv    = " << delta_inv_ << std::endl;
  //app_log()<<"  x = "<< x << std::endl;
  app_log() << "end PairCorrEstimator report" << std::endl;
}

UPtr<OperatorEstBase> PairCorrelationEstimator::spawnCrowdClone() const
{
  UPtr<PairCorrelationEstimator> spawn(std::make_unique<PairCorrelationEstimator>(*this, data_locality_));
  //default constructor is sufficient
  return spawn;
}


} // namespace qmcplusplus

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
#ifndef QMCPLUSPLUS_PAIRCORRELATIONESTIMATOR_H
#define QMCPLUSPLUS_PAIRCORRELATIONESTIMATOR_H

#include "PairCorrelationInput.h"
#include <ParticleSetPool.h>
#include "OperatorEstBase.h"
#include "Particle/DistanceTable.h"

namespace qmcplusplus
{
/** gofr estimator
 *
 * Compute pair correlation function for the target particle set and optionally one fixed particle set
 */
class PairCorrelationEstimator : public OperatorEstBase
{
public:
  using QMCT         = QMCTraits;
  using Real         = QMCT::FullPrecRealType;
  using FullPrecReal = QMCT::FullPrecRealType;
  using PSPool       = typename ParticleSetPool::PoolType;

  /** Set up unique target pairs and optional fixed-target pairs.
   * The mutable target may need a new distance table or an updated table mode.
   */
  PairCorrelationEstimator(const PairCorrelationInput& pci,
                           const PSPool& pset_pool,
                           ParticleSet& elecs,
                           DataLocality data_locality = DataLocality::crowd);

  PairCorrelationEstimator(const PairCorrelationEstimator& pce, DataLocality dl);

  /** accumulate 1 or more walkers of PairCorrelationEstimator
   */
  void accumulate(const RefVector<MCPWalker>& walkers,
                  const RefVector<ParticleSet>& psets,
                  const RefVector<TrialWaveFunction>& wfns,
                  const RefVector<QMCHamiltonian>& hams,
                  RandomBase<FullPrecReal>& rng) override;

  /** start block entry point
   */
  void startBlock(int steps) override;

  UPtr<OperatorEstBase> spawnCrowdClone() const override;

  /// Register radial axes, populations and block histories.
  void registerOperatorEstimator(hdf_archive& file) override;

private:
  /// generate the unique pair id from the group ids of particle i and j and the number of species
  static int gen_pair_id(const int ig, const int jg, const int ns);

  void report();

  void set_norm_factor();

  const ParticleSet& getParticleSet(const PSPool& psetpool, const std::string& psname) const;

private:
  PairCorrelationInput input_;
  const ParticleSet* fixed_ = nullptr;
  Lattice lattice_;
  // Reused by AA evalRow; every crowd clone owns its rows.
  DistanceTable::DistRow aa_distances_;
  DistanceTable::DisplRow aa_displacements_;

  // Resolved radial grid after applying cutoff and spacing defaults.
  Real rmax_;
  int num_bins_;
  Real delta_;
  Real delta_inv_;
  /// Normalization volume (one cubic Bohr for open boundaries).
  Real volume_;
  /// Symmetric mapping from target species to upper-triangle channel indices.
  std::vector<int> pair_ids_;
  int ab_id_     = -1;
  int ab_offset_ = 0;
  /// Per-channel inverse ideal pair counts in each shell.
  Matrix<Real> norm_factor_;
  int num_species_;
  int n_e_;
  std::vector<Real> n_vec_;
  /// Number of contributing distinct pairs for each histogram channel.
  std::vector<Real> pair_counts_;
  int d_aa_id_;
};

} // namespace qmcplusplus

#endif

//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#ifndef QMCPLUSPLUS_STRUCTFACT_H
#define QMCPLUSPLUS_STRUCTFACT_H

#include "OhmmsPETE/OhmmsMatrix.h"
#include "Configuration.h"
#include "LongRange/PhaseFactors1D.h"
#include <NewTimer.h>
#include <type_traits/template_types.hpp>

namespace qmcplusplus
{
class ParticleSet;
template<typename T>
class KContainerT;

/** @ingroup longrange
 *\brief Calculates the structure-factor for a particle set
 *
 * Structure factor per species
 *   Rhok[alpha][k] \f$ \equiv \rho_{k}^{\alpha} = \sum_{i} e^{i{\bf k}\cdot{\bf r_i}}\f$
 */
class StructFact : public QMCTraits
{
public:
  using KContainer = KContainerT<RealType>;

  /** enumeration for the methods to handle mixed bconds
   *
   * Allow overwriting lattice::SuperCellEnum to use D-dim k-point sets with mixed BC
   */
  int SuperCellEnum;
  ///2-D container for the phase
  Matrix<RealType> rhok_r, rhok_i;
  /** Constructor - init from k-lists
   * @param k_lists k-vector container from SimulationCell
   *
   * At least in the batched version Structure factor is _NOT_ valid
   * after construction.
   */
  explicit StructFact(const KContainer& k_lists);
  /// destructor
  ~StructFact();

  /// Update Rhok if all particles moved
  void updateAllPart(const ParticleSet& P);

  /** Update RhoK for all particles for multiple walkers.
   *
   *  In batched context until this is called StructFact is invalid and will cause a crash if any Hamiltonian using StructFact
   *  indirectly through ParticleSet is evaluated.
   */
  static void mw_updateAllPart(const RefVectorWithLeader<StructFact>& sk_list,
                               const RefVectorWithLeader<ParticleSet>& p_list);

private:
  /// Compute all rhok elements from the start
  void computeRhok(const ParticleSet& P);

  /// K-Vector List.
  const KContainer& k_lists_;
  /// 1D-factorized phase tables reused across computeRhok calls
  PhaseFactors1D<QMCTraits::DIM, 64> phase1d_;
  /// timer for updateAllPart
  NewTimer& update_all_timer_;
};

} // namespace qmcplusplus

#endif

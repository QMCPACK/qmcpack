//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2019 QMCPACK developers.
//
// File developed by: Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jaron T. Krogel, krogeljt@ornl.gov, Oak Ridge National Laboratory
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//                    Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


/** @file BsplineSet.h
 *
 * BsplineSet is a SPOSet derived class and serves as a base class for B-spline SPO C2C/C2R/R2R implementation
 */
#ifndef QMCPLUSPLUS_BSPLINESET_H
#define QMCPLUSPLUS_BSPLINESET_H

#include "QMCWaveFunctions/SPOSet.h"

namespace qmcplusplus
{

template<class ST>
class SplineSetReader;
template<class ST>
class HybridRepSetReader;

/** BsplineSet is the base class for SplineC2C, SplineC2R, SplineR2R.
 * Its derived template classes manage the storage and evaluation at given precision.
 * BsplineSet also implements a few fallback routines in case optimized implementation is not necessary in the derived class.
 */
class BsplineSet : public SPOSet
{
protected:
  static const int D = DIM;
  ///primitive cell
  const Lattice prim_lattice_;
  ///sign bits at the G/2 boundaries
  TinyVector<int, D> HalfG;
  ///flags to unpack sin/cos
  std::vector<bool> MakeTwoCopies;
  /** kpoints for each unique orbitals.
   * Note: for historic reason, this sign is opposite to what was used in DFT when orbitals were generated.
   * Changing the sign requires updating all the evaluation code.
   */
  std::vector<SPOSet::PosType> kPoints;
  ///remap splines to orbitals
  aligned_vector<int> BandIndexMap;

public:
  BsplineSet(const std::string& my_name, size_t size, const Lattice& prim_lattice)
      : SPOSet(my_name, size), prim_lattice_(prim_lattice)
  {}

  virtual std::string getKeyword() const = 0;

  auto& getHalfG() const { return HalfG; }

  inline void init_base(int n)
  {
    kPoints.resize(n);
    MakeTwoCopies.resize(n);
    BandIndexMap.resize(n);
    for (int i = 0; i < n; i++)
      BandIndexMap[i] = i;
  }

  /// resize vectors related to spline evaluaton results.
  virtual void resizeStorage(size_t n) = 0;

  /** remap kPoints to pack the double copy */
  virtual void resize_kpoints() {}

  ///remap kpoints to group general kpoints & special kpoints
  int remap_kpoints()
  {
    std::vector<SPOSet::PosType> k_copy(kPoints);
    const int nk = kPoints.size();
    int nCB      = 0;
    //two pass
    for (int i = 0; i < nk; ++i)
    {
      if (MakeTwoCopies[i])
      {
        kPoints[nCB]        = k_copy[i];
        BandIndexMap[nCB++] = i;
      }
    }
    int nRealBands = nCB;
    for (int i = 0; i < nk; ++i)
    {
      if (!MakeTwoCopies[i])
      {
        kPoints[nRealBands]        = k_copy[i];
        BandIndexMap[nRealBands++] = i;
      }
    }
    return nCB; //return the number of complex bands
  }

  // propagate SPOSet virtual functions
  using SPOSet::evaluateDetRatios;
  using SPOSet::evaluateValue;
  using SPOSet::evaluateVGH;
  using SPOSet::evaluateVGHGH;
  using SPOSet::evaluateVGL;
  using SPOSet::finalizeConstruction;
  using SPOSet::mw_evaluateDetRatios;
  using SPOSet::mw_evaluateValue;
  using SPOSet::mw_evaluateVGL;
  using SPOSet::mw_evaluateVGLandDetRatioGrads;
  using SPOSet::evaluate_notranspose;
  using SPOSet::mw_evaluate_notranspose;

  using SPOSet::acquireResource;
  using SPOSet::createResource;
  using SPOSet::releaseResource;

  std::unique_ptr<SPOSet> makeClone() const override = 0;

private:
  template<typename VT>
  void evaluate_notranspose_impl(const ParticleSet& P,
                                 int first,
                                 int last,
                                 ValueMatrixT<VT>& logdet,
                                 GradMatrixT<VT>& dlogdet,
                                 ValueMatrixT<VT>& d2logdet)
  {
    for (int iat = first, i = 0; iat < last; ++iat, ++i)
    {
      ValueVectorT<VT> v(logdet[i], logdet.cols());
      GradVectorT<VT> g(dlogdet[i], dlogdet.cols());
      ValueVectorT<VT> l(d2logdet[i], d2logdet.cols());
      evaluateVGL(P, iat, v, g, l);
    }
  }

  template<typename VT>
  void mw_evaluate_notranspose_impl(const RefVectorWithLeader<SPOSet>& spo_list,
                                    const RefVectorWithLeader<ParticleSet>& P_list,
                                    int first,
                                    int last,
                                    const RefVector<ValueMatrixT<VT>>& logdet_list,
                                    const RefVector<GradMatrixT<VT>>& dlogdet_list,
                                    const RefVector<ValueMatrixT<VT>>& d2logdet_list) const
  {
    assert(this == &spo_list.getLeader());

    const size_t nw = spo_list.size();
    std::vector<ValueVectorT<VT>> mw_psi_v;
    std::vector<GradVectorT<VT>> mw_dpsi_v;
    std::vector<ValueVectorT<VT>> mw_d2psi_v;
    RefVector<ValueVectorT<VT>> psi_v_list;
    RefVector<GradVectorT<VT>> dpsi_v_list;
    RefVector<ValueVectorT<VT>> d2psi_v_list;
    mw_psi_v.reserve(nw);
    mw_dpsi_v.reserve(nw);
    mw_d2psi_v.reserve(nw);
    psi_v_list.reserve(nw);
    dpsi_v_list.reserve(nw);
    d2psi_v_list.reserve(nw);

    for (int iat = first, i = 0; iat < last; ++iat, ++i)
    {
      mw_psi_v.clear();
      mw_dpsi_v.clear();
      mw_d2psi_v.clear();
      psi_v_list.clear();
      dpsi_v_list.clear();
      d2psi_v_list.clear();

      for (int iw = 0; iw < nw; iw++)
      {
        mw_psi_v.emplace_back(logdet_list[iw].get()[i], logdet_list[iw].get().cols());
        mw_dpsi_v.emplace_back(dlogdet_list[iw].get()[i], dlogdet_list[iw].get().cols());
        mw_d2psi_v.emplace_back(d2logdet_list[iw].get()[i], d2logdet_list[iw].get().cols());
        psi_v_list.push_back(mw_psi_v.back());
        dpsi_v_list.push_back(mw_dpsi_v.back());
        d2psi_v_list.push_back(mw_d2psi_v.back());
      }

      mw_evaluateVGL(spo_list, P_list, iat, psi_v_list, dpsi_v_list, d2psi_v_list);
    }
  }

public:
  void evaluate_notranspose(const ParticleSet& P,
                            int first,
                            int last,
                            ValueMatrixT<SPValue>& logdet,
                            GradMatrixT<SPValue>& dlogdet,
                            ValueMatrixT<SPValue>& d2logdet) override
  { evaluate_notranspose_impl<SPValue>(P, first, last, logdet, dlogdet, d2logdet); }

  void evaluate_notranspose(const ParticleSet& P,
                            int first,
                            int last,
                            ValueMatrixT<DPValue>& logdet,
                            GradMatrixT<DPValue>& dlogdet,
                            ValueMatrixT<DPValue>& d2logdet) override
  { evaluate_notranspose_impl<DPValue>(P, first, last, logdet, dlogdet, d2logdet); }

  void mw_evaluate_notranspose(const RefVectorWithLeader<SPOSet>& spo_list,
                               const RefVectorWithLeader<ParticleSet>& P_list,
                               int first,
                               int last,
                               const RefVector<ValueMatrixT<SPValue>>& logdet_list,
                               const RefVector<GradMatrixT<SPValue>>& dlogdet_list,
                               const RefVector<ValueMatrixT<SPValue>>& d2logdet_list) const override
  { mw_evaluate_notranspose_impl<SPValue>(spo_list, P_list, first, last, logdet_list, dlogdet_list, d2logdet_list); }

  void mw_evaluate_notranspose(const RefVectorWithLeader<SPOSet>& spo_list,
                               const RefVectorWithLeader<ParticleSet>& P_list,
                               int first,
                               int last,
                               const RefVector<ValueMatrixT<DPValue>>& logdet_list,
                               const RefVector<GradMatrixT<DPValue>>& dlogdet_list,
                               const RefVector<ValueMatrixT<DPValue>>& d2logdet_list) const override
  { mw_evaluate_notranspose_impl<DPValue>(spo_list, P_list, first, last, logdet_list, dlogdet_list, d2logdet_list); }

  void evaluate_notranspose(const ParticleSet& P,
                            int first,
                            int last,
                            ValueMatrix& logdet,
                            GradMatrix& dlogdet,
                            HessMatrix& grad_grad_logdet) override
  {
    for (int iat = first, i = 0; iat < last; ++iat, ++i)
    {
      ValueVector v(logdet[i], logdet.cols());
      GradVector g(dlogdet[i], dlogdet.cols());
      HessVector h(grad_grad_logdet[i], grad_grad_logdet.cols());
      evaluateVGH(P, iat, v, g, h);
    }
  }

  void evaluate_notranspose(const ParticleSet& P,
                            int first,
                            int last,
                            ValueMatrix& logdet,
                            GradMatrix& dlogdet,
                            HessMatrix& grad_grad_logdet,
                            GGGMatrix& grad_grad_grad_logdet) override
  {
    for (int iat = first, i = 0; iat < last; ++iat, ++i)
    {
      ValueVector v(logdet[i], logdet.cols());
      GradVector g(dlogdet[i], dlogdet.cols());
      HessVector h(grad_grad_logdet[i], grad_grad_logdet.cols());
      GGGVector gh(grad_grad_grad_logdet[i], grad_grad_grad_logdet.cols());
      evaluateVGHGH(P, iat, v, g, h, gh);
    }
  }

  void evaluateGradSource(const ParticleSet& P,
                          int first,
                          int last,
                          const ParticleSet& source,
                          int iat_src,
                          GradMatrix& gradphi) override
  {
    //Do nothing, since Einsplines don't explicitly depend on ion positions.
  }

  void evaluateGradSource(const ParticleSet& P,
                          int first,
                          int last,
                          const ParticleSet& source,
                          int iat_src,
                          GradMatrix& grad_phi,
                          HessMatrix& grad_grad_phi,
                          GradMatrix& grad_lapl_phi) override
  {
    //Do nothing, since Einsplines don't explicitly depend on ion positions.
  }

  template<class ST>
  friend class SplineSetReader;
  template<class ST>
  friend class HybridRepSetReader;
  friend class BsplineReader;
};

} // namespace qmcplusplus
#endif

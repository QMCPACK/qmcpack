//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by:
//
// File created by: Jeongnim Kim, jeongnim.kim@intel.com, Intel Corp.
//////////////////////////////////////////////////////////////////////////////////////

/** @file SoaAtomicBasisSet.h
 */
#ifndef QMCPLUSPLUS_SOA_SPHERICALORBITAL_BASISSET_H
#define QMCPLUSPLUS_SOA_SPHERICALORBITAL_BASISSET_H

#include "CPU/math.hpp"
#include "OptimizableObject.h"
#include <ResourceCollection.h>
#include "OMPTarget/OffloadAlignedAllocators.hpp"

namespace qmcplusplus
{
/* A basis set for a center type 
   *
   * @tparam ROT : radial function type, e.g.,NGFunctor<T>
   * @tparam SH : spherical or carteisan Harmonics for (l,m) expansion
   *
   * \f$ \phi_{n,l,m}({\bf r})=R_{n,l}(r) Y_{l,m}(\theta) \f$
   */
template<typename ROT, typename SH>
class SoaAtomicBasisSet
{
public:
  using RadialOrbital_t  = ROT;
  using RealType         = typename ROT::RealType;
  using GridType         = typename ROT::GridType;
  using ValueType        = typename QMCTraits::ValueType;
  using OffloadArray4D   = Array<RealType, 4, OffloadPinnedAllocator<RealType>>;
  using OffloadArray3D   = Array<RealType, 3, OffloadPinnedAllocator<RealType>>;
  using OffloadArray2D   = Array<RealType, 2, OffloadPinnedAllocator<RealType>>;
  using OffloadVector    = Vector<ValueType, OffloadPinnedAllocator<ValueType>>;
  using OffloadIntVector = Vector<int, OffloadPinnedAllocator<int>>;

  ///the constructor
  explicit SoaAtomicBasisSet(int lmax, bool addsignforM = false)
      : Ylm(lmax, addsignforM),
        periodic_image_phase_factors_ptr_(std::make_shared<OffloadVector>()),
        periodic_image_displacements_ptr_(std::make_shared<OffloadArray2D>()),
        periodic_image_phase_factors_(*periodic_image_phase_factors_ptr_),
        periodic_image_displacements_(*periodic_image_displacements_ptr_),
        NL_ptr_(std::make_shared<OffloadIntVector>()),
        LM_ptr_(std::make_shared<OffloadIntVector>()),
        NL(*NL_ptr_),
        LM(*LM_ptr_),
        ylm_timer_(createGlobalTimer("SoaAtomicBasisSet::Ylm", timer_level_fine)),
        rnl_timer_(createGlobalTimer("SoaAtomicBasisSet::Rnl", timer_level_fine)),
        pbc_timer_(createGlobalTimer("SoaAtomicBasisSet::pbc_images", timer_level_fine)),
        nelec_pbc_timer_(createGlobalTimer("SoaAtomicBasisSet::nelec_pbc_images", timer_level_fine)),
        phase_timer_(createGlobalTimer("SoaAtomicBasisSet::phase", timer_level_fine)),
        psi_timer_(createGlobalTimer("SoaAtomicBasisSet::psi", timer_level_fine))
  {}

  void checkInVariables(OptVariables& active)
  {
    //for(size_t nl=0; nl<Rnl.size(); nl++)
    //  Rnl[nl]->checkInVariables(active);
  }

  void checkOutVariables(const OptVariables& active)
  {
    //for(size_t nl=0; nl<Rnl.size(); nl++)
    //  Rnl[nl]->checkOutVariables(active);
  }

  void resetParameters(const OptVariables& active)
  {
    //for(size_t nl=0; nl<Rnl.size(); nl++)
    //  Rnl[nl]->resetParameters(active);
  }

  /** return the number of basis functions
      */
  inline int getBasisSetSize() const
  {
    //=NL.size();
    return BasisSetSize;
  }

  /** Set the number of periodic image for the evaluation of the orbitals and the phase factor.
   * In the case of Non-PBC, PBCImages=(1,1,1), SuperTwist(0,0,0) and the PhaseFactor=1.
   */
  void setPBCParams(const TinyVector<int, 3>& pbc_images,
                    const TinyVector<double, 3> supertwist,
                    const OffloadVector& PeriodicImagePhaseFactors,
                    const OffloadArray2D& PeriodicImageDisplacements)
  {
    PBCImages                     = pbc_images;
    periodic_image_phase_factors_ = PeriodicImagePhaseFactors;
    periodic_image_displacements_ = PeriodicImageDisplacements;
    SuperTwist                    = supertwist;

    periodic_image_phase_factors_.updateTo();
    periodic_image_displacements_.updateTo();
  }


  /** implement a BasisSetBase virtual function
   *
   * Set Rmax and BasisSetSize
   * @todo Should be able to overwrite Rmax to be much smaller than the maximum grid
   */
  inline void finalize()
  {
    BasisSetSize = LM.size();
    NL.updateTo();
    LM.updateTo();
    tempS.resize(std::max(Ylm.size(), RnlID.size()));
  }

  /** Set Rmax */
  template<typename T>
  inline void setRmax(T rmax)
  { Rmax = (rmax > 0) ? rmax : MultiRnl.rmax(); }

  ///set the current offset
  inline void setCenter(int c, int offset) {}

  /// Sets a boolean vector for S-type orbitals.  Used for cusp correction.
  void queryOrbitalsForSType(std::vector<bool>& s_orbitals) const
  {
    for (int i = 0; i < BasisSetSize; i++)
    {
      s_orbitals[i] = (RnlID[NL[i]][1] == 0);
    }
  }

  /** evaluate VGL
   */
  template<typename LAT, typename T, typename PosType, typename VGL>
  inline void evaluateVGL(const LAT& lattice, const T r, const PosType& dr, const size_t offset, VGL& vgl, PosType Tv)
  {
    int TransX, TransY, TransZ;

    PosType dr_new;
    T r_new;
    // T psi_new, dpsi_x_new, dpsi_y_new, dpsi_z_new,d2psi_new;

#if not defined(QMC_COMPLEX)
    const ValueType correctphase = 1;
#else

    RealType phasearg = SuperTwist[0] * Tv[0] + SuperTwist[1] * Tv[1] + SuperTwist[2] * Tv[2];
    RealType s, c;
    qmcplusplus::sincos(-phasearg, &s, &c);
    const ValueType correctphase(c, s);
#endif

    constexpr T cone(1);
    constexpr T ctwo(2);


    //one can assert the alignment
    RealType* restrict phi   = tempS.data(0);
    RealType* restrict dphi  = tempS.data(1);
    RealType* restrict d2phi = tempS.data(2);

    //V,Gx,Gy,Gz,L
    auto* restrict psi      = vgl.data(0) + offset;
    const T* restrict ylm_v = Ylm[0]; //value
    auto* restrict dpsi_x   = vgl.data(1) + offset;
    const T* restrict ylm_x = Ylm[1]; //gradX
    auto* restrict dpsi_y   = vgl.data(2) + offset;
    const T* restrict ylm_y = Ylm[2]; //gradY
    auto* restrict dpsi_z   = vgl.data(3) + offset;
    const T* restrict ylm_z = Ylm[3]; //gradZ
    auto* restrict d2psi    = vgl.data(4) + offset;
    const T* restrict ylm_l = Ylm[4]; //lap

    for (size_t ib = 0; ib < BasisSetSize; ++ib)
    {
      psi[ib]    = 0;
      dpsi_x[ib] = 0;
      dpsi_y[ib] = 0;
      dpsi_z[ib] = 0;
      d2psi[ib]  = 0;
    }
    //Phase_idx (iter) needs to be initialized at -1 as it has to be incremented first to comply with the if statement (r_new >=Rmax)
    int iter = -1;
    for (int i = 0; i <= PBCImages[0]; i++) //loop Translation over X
    {
      //Allows to increment cells from 0,1,-1,2,-2,3,-3 etc...
      TransX = ((i % 2) * 2 - 1) * ((i + 1) / 2);
      for (int j = 0; j <= PBCImages[1]; j++) //loop Translation over Y
      {
        //Allows to increment cells from 0,1,-1,2,-2,3,-3 etc...
        TransY = ((j % 2) * 2 - 1) * ((j + 1) / 2);
        for (int k = 0; k <= PBCImages[2]; k++) //loop Translation over Z
        {
          //Allows to increment cells from 0,1,-1,2,-2,3,-3 etc...
          TransZ = ((k % 2) * 2 - 1) * ((k + 1) / 2);

          dr_new[0] = dr[0] + (TransX * lattice.R(0, 0) + TransY * lattice.R(1, 0) + TransZ * lattice.R(2, 0));
          dr_new[1] = dr[1] + (TransX * lattice.R(0, 1) + TransY * lattice.R(1, 1) + TransZ * lattice.R(2, 1));
          dr_new[2] = dr[2] + (TransX * lattice.R(0, 2) + TransY * lattice.R(1, 2) + TransZ * lattice.R(2, 2));

          r_new = std::sqrt(dot(dr_new, dr_new));

          iter++;
          if (r_new >= Rmax)
            continue;

          //SIGN Change!!
          const T x = -dr_new[0], y = -dr_new[1], z = -dr_new[2];
          Ylm.evaluateVGL(x, y, z);

          MultiRnl.evaluate(r_new, phi, dphi, d2phi);

          const T rinv = cone / r_new;

          ///Phase for PBC containing the phase for the nearest image displacement and the correction due to the Distance table.
          const ValueType Phase = periodic_image_phase_factors_[iter] * correctphase;

          for (size_t ib = 0; ib < BasisSetSize; ++ib)
          {
            const int nl(NL[ib]);
            const int lm(LM[ib]);
            const T drnloverr = rinv * dphi[nl];
            const T ang       = ylm_v[lm];
            const T gr_x      = drnloverr * x;
            const T gr_y      = drnloverr * y;
            const T gr_z      = drnloverr * z;
            const T ang_x     = ylm_x[lm];
            const T ang_y     = ylm_y[lm];
            const T ang_z     = ylm_z[lm];
            const T vr        = phi[nl];

            psi[ib] += ang * vr * Phase;
            dpsi_x[ib] += (ang * gr_x + vr * ang_x) * Phase;
            dpsi_y[ib] += (ang * gr_y + vr * ang_y) * Phase;
            dpsi_z[ib] += (ang * gr_z + vr * ang_z) * Phase;
            d2psi[ib] += (ang * (ctwo * drnloverr + d2phi[nl]) + ctwo * (gr_x * ang_x + gr_y * ang_y + gr_z * ang_z) +
                          vr * ylm_l[lm]) *
                Phase;
          }
        }
      }
    }
  }

  template<typename LAT, typename T, typename PosType, typename VGH>
  inline void evaluateVGH(const LAT& lattice, const T r, const PosType& dr, const size_t offset, VGH& vgh, PosType Tv)
  {
    int TransX, TransY, TransZ;

    PosType dr_new;
    T r_new;

    //This is needed because of mixed precision builds.  Putting 1.0 and 2.0 directly into final
    //dpsi and dhpsi assignments at the end of this function can occasionally cause whole RHS
    //to be typed as double, which is bad.
    constexpr T cone(1.);
    constexpr T ctwo(2.);

#if not defined(QMC_COMPLEX)
    const ValueType correctphase = 1;
#else

    RealType phasearg = SuperTwist[0] * Tv[0] + SuperTwist[1] * Tv[1] + SuperTwist[2] * Tv[2];
    RealType s, c;
    qmcplusplus::sincos(-phasearg, &s, &c);
    const ValueType correctphase(c, s);
#endif

    //one can assert the alignment
    RealType* restrict phi   = tempS.data(0);
    RealType* restrict dphi  = tempS.data(1);
    RealType* restrict d2phi = tempS.data(2);

    //V,Gx,Gy,Gz,L
    auto* restrict psi      = vgh.data(0) + offset;
    const T* restrict ylm_v = Ylm[0]; //value
    auto* restrict dpsi_x   = vgh.data(1) + offset;
    const T* restrict ylm_x = Ylm[1]; //gradX
    auto* restrict dpsi_y   = vgh.data(2) + offset;
    const T* restrict ylm_y = Ylm[2]; //gradY
    auto* restrict dpsi_z   = vgh.data(3) + offset;
    const T* restrict ylm_z = Ylm[3]; //gradZ

    auto* restrict dhpsi_xx  = vgh.data(4) + offset;
    const T* restrict ylm_xx = Ylm[4];
    auto* restrict dhpsi_xy  = vgh.data(5) + offset;
    const T* restrict ylm_xy = Ylm[5];
    auto* restrict dhpsi_xz  = vgh.data(6) + offset;
    const T* restrict ylm_xz = Ylm[6];
    auto* restrict dhpsi_yy  = vgh.data(7) + offset;
    const T* restrict ylm_yy = Ylm[7];
    auto* restrict dhpsi_yz  = vgh.data(8) + offset;
    const T* restrict ylm_yz = Ylm[8];
    auto* restrict dhpsi_zz  = vgh.data(9) + offset;
    const T* restrict ylm_zz = Ylm[9];

    for (size_t ib = 0; ib < BasisSetSize; ++ib)
    {
      psi[ib]      = 0;
      dpsi_x[ib]   = 0;
      dpsi_y[ib]   = 0;
      dpsi_z[ib]   = 0;
      dhpsi_xx[ib] = 0;
      dhpsi_xy[ib] = 0;
      dhpsi_xz[ib] = 0;
      dhpsi_yy[ib] = 0;
      dhpsi_yz[ib] = 0;
      dhpsi_zz[ib] = 0;
      //      d2psi[ib]  = 0;
    }

    //Phase_idx (iter) needs to be initialized at -1 as it has to be incremented first to comply with the if statement (r_new >=Rmax)
    int iter = -1;
    for (int i = 0; i <= PBCImages[0]; i++) //loop Translation over X
    {
      //Allows to increment cells from 0,1,-1,2,-2,3,-3 etc...
      TransX = ((i % 2) * 2 - 1) * ((i + 1) / 2);
      for (int j = 0; j <= PBCImages[1]; j++) //loop Translation over Y
      {
        //Allows to increment cells from 0,1,-1,2,-2,3,-3 etc...
        TransY = ((j % 2) * 2 - 1) * ((j + 1) / 2);
        for (int k = 0; k <= PBCImages[2]; k++) //loop Translation over Z
        {
          //Allows to increment cells from 0,1,-1,2,-2,3,-3 etc...
          TransZ    = ((k % 2) * 2 - 1) * ((k + 1) / 2);
          dr_new[0] = dr[0] + TransX * lattice.R(0, 0) + TransY * lattice.R(1, 0) + TransZ * lattice.R(2, 0);
          dr_new[1] = dr[1] + TransX * lattice.R(0, 1) + TransY * lattice.R(1, 1) + TransZ * lattice.R(2, 1);
          dr_new[2] = dr[2] + TransX * lattice.R(0, 2) + TransY * lattice.R(1, 2) + TransZ * lattice.R(2, 2);
          r_new     = std::sqrt(dot(dr_new, dr_new));

          //const size_t ib_max=NL.size();
          iter++;
          if (r_new >= Rmax)
            continue;

          //SIGN Change!!
          const T x = -dr_new[0], y = -dr_new[1], z = -dr_new[2];
          Ylm.evaluateVGH(x, y, z);

          MultiRnl.evaluate(r_new, phi, dphi, d2phi);

          const T rinv = cone / r_new;

          ///Phase for PBC containing the phase for the nearest image displacement and the correction due to the Distance table.
          const ValueType Phase = periodic_image_phase_factors_[iter] * correctphase;

          for (size_t ib = 0; ib < BasisSetSize; ++ib)
          {
            const int nl(NL[ib]);
            const int lm(LM[ib]);
            const T drnloverr = rinv * dphi[nl];
            const T ang       = ylm_v[lm];
            const T gr_x      = drnloverr * x;
            const T gr_y      = drnloverr * y;
            const T gr_z      = drnloverr * z;

            //The non-strictly diagonal term in \partial_i \partial_j R_{nl} is
            // \frac{x_i x_j}{r^2}\left(\frac{\partial^2 R_{nl}}{\partial r^2} - \frac{1}{r}\frac{\partial R_{nl}}{\partial r})
            // To save recomputation, I evaluate everything except the x_i*x_j term once, and store it in
            // gr2_tmp.  The full term is obtained by x_i*x_j*gr2_tmp.
            const T gr2_tmp = rinv * rinv * (d2phi[nl] - drnloverr);
            const T gr_xx   = x * x * gr2_tmp + drnloverr;
            const T gr_xy   = x * y * gr2_tmp;
            const T gr_xz   = x * z * gr2_tmp;
            const T gr_yy   = y * y * gr2_tmp + drnloverr;
            const T gr_yz   = y * z * gr2_tmp;
            const T gr_zz   = z * z * gr2_tmp + drnloverr;

            const T ang_x  = ylm_x[lm];
            const T ang_y  = ylm_y[lm];
            const T ang_z  = ylm_z[lm];
            const T ang_xx = ylm_xx[lm];
            const T ang_xy = ylm_xy[lm];
            const T ang_xz = ylm_xz[lm];
            const T ang_yy = ylm_yy[lm];
            const T ang_yz = ylm_yz[lm];
            const T ang_zz = ylm_zz[lm];

            const T vr = phi[nl];

            psi[ib] += ang * vr * Phase;
            dpsi_x[ib] += (ang * gr_x + vr * ang_x) * Phase;
            dpsi_y[ib] += (ang * gr_y + vr * ang_y) * Phase;
            dpsi_z[ib] += (ang * gr_z + vr * ang_z) * Phase;


            // \partial_i \partial_j (R*Y) = Y \partial_i \partial_j R + R \partial_i \partial_j Y
            //                             + (\partial_i R) (\partial_j Y) + (\partial_j R)(\partial_i Y)
            dhpsi_xx[ib] += (gr_xx * ang + ang_xx * vr + ctwo * gr_x * ang_x) * Phase;
            dhpsi_xy[ib] += (gr_xy * ang + ang_xy * vr + gr_x * ang_y + gr_y * ang_x) * Phase;
            dhpsi_xz[ib] += (gr_xz * ang + ang_xz * vr + gr_x * ang_z + gr_z * ang_x) * Phase;
            dhpsi_yy[ib] += (gr_yy * ang + ang_yy * vr + ctwo * gr_y * ang_y) * Phase;
            dhpsi_yz[ib] += (gr_yz * ang + ang_yz * vr + gr_y * ang_z + gr_z * ang_y) * Phase;
            dhpsi_zz[ib] += (gr_zz * ang + ang_zz * vr + ctwo * gr_z * ang_z) * Phase;
          }
        }
      }
    }
  }

  template<typename LAT, typename T, typename PosType, typename VGHGH>
  inline void evaluateVGHGH(const LAT& lattice,
                            const T r,
                            const PosType& dr,
                            const size_t offset,
                            VGHGH& vghgh,
                            PosType Tv)
  {
    int TransX, TransY, TransZ;

    PosType dr_new;
    T r_new;

    //This is needed because of mixed precision builds.  Putting 1.0, 2.0, and 3.0 directly into final
    //dpsi, dhpsi, and dghpsi assignments at the end of this function can occasionally cause whole RHS
    //to be typed as double, which is bad.
    constexpr T cone(1.0);
    constexpr T ctwo(2.0);
    constexpr T cthree(3.0);

#if not defined(QMC_COMPLEX)
    const ValueType correctphase = 1.0;
#else

    RealType phasearg = SuperTwist[0] * Tv[0] + SuperTwist[1] * Tv[1] + SuperTwist[2] * Tv[2];
    RealType s, c;
    qmcplusplus::sincos(-phasearg, &s, &c);
    const ValueType correctphase(c, s);
#endif

    //one can assert the alignment
    RealType* restrict phi   = tempS.data(0);
    RealType* restrict dphi  = tempS.data(1);
    RealType* restrict d2phi = tempS.data(2);
    RealType* restrict d3phi = tempS.data(3);

    //V,Gx,Gy,Gz,L
    auto* restrict psi      = vghgh.data(0) + offset;
    const T* restrict ylm_v = Ylm[0]; //value
    auto* restrict dpsi_x   = vghgh.data(1) + offset;
    const T* restrict ylm_x = Ylm[1]; //gradX
    auto* restrict dpsi_y   = vghgh.data(2) + offset;
    const T* restrict ylm_y = Ylm[2]; //gradY
    auto* restrict dpsi_z   = vghgh.data(3) + offset;
    const T* restrict ylm_z = Ylm[3]; //gradZ

    auto* restrict dhpsi_xx  = vghgh.data(4) + offset;
    const T* restrict ylm_xx = Ylm[4];
    auto* restrict dhpsi_xy  = vghgh.data(5) + offset;
    const T* restrict ylm_xy = Ylm[5];
    auto* restrict dhpsi_xz  = vghgh.data(6) + offset;
    const T* restrict ylm_xz = Ylm[6];
    auto* restrict dhpsi_yy  = vghgh.data(7) + offset;
    const T* restrict ylm_yy = Ylm[7];
    auto* restrict dhpsi_yz  = vghgh.data(8) + offset;
    const T* restrict ylm_yz = Ylm[8];
    auto* restrict dhpsi_zz  = vghgh.data(9) + offset;
    const T* restrict ylm_zz = Ylm[9];

    auto* restrict dghpsi_xxx = vghgh.data(10) + offset;
    const T* restrict ylm_xxx = Ylm[10];
    auto* restrict dghpsi_xxy = vghgh.data(11) + offset;
    const T* restrict ylm_xxy = Ylm[11];
    auto* restrict dghpsi_xxz = vghgh.data(12) + offset;
    const T* restrict ylm_xxz = Ylm[12];
    auto* restrict dghpsi_xyy = vghgh.data(13) + offset;
    const T* restrict ylm_xyy = Ylm[13];
    auto* restrict dghpsi_xyz = vghgh.data(14) + offset;
    const T* restrict ylm_xyz = Ylm[14];
    auto* restrict dghpsi_xzz = vghgh.data(15) + offset;
    const T* restrict ylm_xzz = Ylm[15];
    auto* restrict dghpsi_yyy = vghgh.data(16) + offset;
    const T* restrict ylm_yyy = Ylm[16];
    auto* restrict dghpsi_yyz = vghgh.data(17) + offset;
    const T* restrict ylm_yyz = Ylm[17];
    auto* restrict dghpsi_yzz = vghgh.data(18) + offset;
    const T* restrict ylm_yzz = Ylm[18];
    auto* restrict dghpsi_zzz = vghgh.data(19) + offset;
    const T* restrict ylm_zzz = Ylm[19];

    for (size_t ib = 0; ib < BasisSetSize; ++ib)
    {
      psi[ib] = 0;

      dpsi_x[ib] = 0;
      dpsi_y[ib] = 0;
      dpsi_z[ib] = 0;

      dhpsi_xx[ib] = 0;
      dhpsi_xy[ib] = 0;
      dhpsi_xz[ib] = 0;
      dhpsi_yy[ib] = 0;
      dhpsi_yz[ib] = 0;
      dhpsi_zz[ib] = 0;

      dghpsi_xxx[ib] = 0;
      dghpsi_xxy[ib] = 0;
      dghpsi_xxz[ib] = 0;
      dghpsi_xyy[ib] = 0;
      dghpsi_xyz[ib] = 0;
      dghpsi_xzz[ib] = 0;
      dghpsi_yyy[ib] = 0;
      dghpsi_yyz[ib] = 0;
      dghpsi_yzz[ib] = 0;
      dghpsi_zzz[ib] = 0;
    }

    //Phase_idx (iter) needs to be initialized at -1 as it has to be incremented first to comply with the if statement (r_new >=Rmax)
    int iter = -1;
    for (int i = 0; i <= PBCImages[0]; i++) //loop Translation over X
    {
      //Allows to increment cells from 0,1,-1,2,-2,3,-3 etc...
      TransX = ((i % 2) * 2 - 1) * ((i + 1) / 2);
      for (int j = 0; j <= PBCImages[1]; j++) //loop Translation over Y
      {
        //Allows to increment cells from 0,1,-1,2,-2,3,-3 etc...
        TransY = ((j % 2) * 2 - 1) * ((j + 1) / 2);
        for (int k = 0; k <= PBCImages[2]; k++) //loop Translation over Z
        {
          //Allows to increment cells from 0,1,-1,2,-2,3,-3 etc...
          TransZ    = ((k % 2) * 2 - 1) * ((k + 1) / 2);
          dr_new[0] = dr[0] + TransX * lattice.R(0, 0) + TransY * lattice.R(1, 0) + TransZ * lattice.R(2, 0);
          dr_new[1] = dr[1] + TransX * lattice.R(0, 1) + TransY * lattice.R(1, 1) + TransZ * lattice.R(2, 1);
          dr_new[2] = dr[2] + TransX * lattice.R(0, 2) + TransY * lattice.R(1, 2) + TransZ * lattice.R(2, 2);
          r_new     = std::sqrt(dot(dr_new, dr_new));

          //const size_t ib_max=NL.size();
          iter++;
          if (r_new >= Rmax)
            continue;

          //SIGN Change!!
          const T x = -dr_new[0], y = -dr_new[1], z = -dr_new[2];
          Ylm.evaluateVGHGH(x, y, z);

          MultiRnl.evaluate(r_new, phi, dphi, d2phi, d3phi);

          const T rinv = cone / r_new;
          const T xu = x * rinv, yu = y * rinv, zu = z * rinv;

          ///Phase for PBC containing the phase for the nearest image displacement and the correction due to the Distance table.
          const ValueType Phase = periodic_image_phase_factors_[iter] * correctphase;

          for (size_t ib = 0; ib < BasisSetSize; ++ib)
          {
            const int nl(NL[ib]);
            const int lm(LM[ib]);
            const T drnloverr = rinv * dphi[nl];
            const T ang       = ylm_v[lm];
            const T gr_x      = drnloverr * x;
            const T gr_y      = drnloverr * y;
            const T gr_z      = drnloverr * z;

            //The non-strictly diagonal term in \partial_i \partial_j R_{nl} is
            // \frac{x_i x_j}{r^2}\left(\frac{\partial^2 R_{nl}}{\partial r^2} - \frac{1}{r}\frac{\partial R_{nl}}{\partial r})
            // To save recomputation, I evaluate everything except the x_i*x_j term once, and store it in
            // gr2_tmp.  The full term is obtained by x_i*x_j*gr2_tmp.  This is p(r) in the notes.
            const T gr2_tmp = rinv * (d2phi[nl] - drnloverr);

            const T gr_xx = x * xu * gr2_tmp + drnloverr;
            const T gr_xy = x * yu * gr2_tmp;
            const T gr_xz = x * zu * gr2_tmp;
            const T gr_yy = y * yu * gr2_tmp + drnloverr;
            const T gr_yz = y * zu * gr2_tmp;
            const T gr_zz = z * zu * gr2_tmp + drnloverr;

            //This is q(r) in the notes.
            const T gr3_tmp = d3phi[nl] - cthree * gr2_tmp;

            const T gr_xxx = xu * xu * xu * gr3_tmp + gr2_tmp * (3. * xu);
            const T gr_xxy = xu * xu * yu * gr3_tmp + gr2_tmp * yu;
            const T gr_xxz = xu * xu * zu * gr3_tmp + gr2_tmp * zu;
            const T gr_xyy = xu * yu * yu * gr3_tmp + gr2_tmp * xu;
            const T gr_xyz = xu * yu * zu * gr3_tmp;
            const T gr_xzz = xu * zu * zu * gr3_tmp + gr2_tmp * xu;
            const T gr_yyy = yu * yu * yu * gr3_tmp + gr2_tmp * (3. * yu);
            const T gr_yyz = yu * yu * zu * gr3_tmp + gr2_tmp * zu;
            const T gr_yzz = yu * zu * zu * gr3_tmp + gr2_tmp * yu;
            const T gr_zzz = zu * zu * zu * gr3_tmp + gr2_tmp * (3. * zu);


            //Angular derivatives up to third
            const T ang_x = ylm_x[lm];
            const T ang_y = ylm_y[lm];
            const T ang_z = ylm_z[lm];

            const T ang_xx = ylm_xx[lm];
            const T ang_xy = ylm_xy[lm];
            const T ang_xz = ylm_xz[lm];
            const T ang_yy = ylm_yy[lm];
            const T ang_yz = ylm_yz[lm];
            const T ang_zz = ylm_zz[lm];

            const T ang_xxx = ylm_xxx[lm];
            const T ang_xxy = ylm_xxy[lm];
            const T ang_xxz = ylm_xxz[lm];
            const T ang_xyy = ylm_xyy[lm];
            const T ang_xyz = ylm_xyz[lm];
            const T ang_xzz = ylm_xzz[lm];
            const T ang_yyy = ylm_yyy[lm];
            const T ang_yyz = ylm_yyz[lm];
            const T ang_yzz = ylm_yzz[lm];
            const T ang_zzz = ylm_zzz[lm];

            const T vr = phi[nl];

            psi[ib] += ang * vr * Phase;
            dpsi_x[ib] += (ang * gr_x + vr * ang_x) * Phase;
            dpsi_y[ib] += (ang * gr_y + vr * ang_y) * Phase;
            dpsi_z[ib] += (ang * gr_z + vr * ang_z) * Phase;


            // \partial_i \partial_j (R*Y) = Y \partial_i \partial_j R + R \partial_i \partial_j Y
            //                             + (\partial_i R) (\partial_j Y) + (\partial_j R)(\partial_i Y)
            dhpsi_xx[ib] += (gr_xx * ang + ang_xx * vr + ctwo * gr_x * ang_x) * Phase;
            dhpsi_xy[ib] += (gr_xy * ang + ang_xy * vr + gr_x * ang_y + gr_y * ang_x) * Phase;
            dhpsi_xz[ib] += (gr_xz * ang + ang_xz * vr + gr_x * ang_z + gr_z * ang_x) * Phase;
            dhpsi_yy[ib] += (gr_yy * ang + ang_yy * vr + ctwo * gr_y * ang_y) * Phase;
            dhpsi_yz[ib] += (gr_yz * ang + ang_yz * vr + gr_y * ang_z + gr_z * ang_y) * Phase;
            dhpsi_zz[ib] += (gr_zz * ang + ang_zz * vr + ctwo * gr_z * ang_z) * Phase;

            dghpsi_xxx[ib] += (gr_xxx * ang + vr * ang_xxx + cthree * gr_xx * ang_x + cthree * gr_x * ang_xx) * Phase;
            dghpsi_xxy[ib] += (gr_xxy * ang + vr * ang_xxy + gr_xx * ang_y + ang_xx * gr_y + ctwo * gr_xy * ang_x +
                               ctwo * ang_xy * gr_x) *
                Phase;
            dghpsi_xxz[ib] += (gr_xxz * ang + vr * ang_xxz + gr_xx * ang_z + ang_xx * gr_z + ctwo * gr_xz * ang_x +
                               ctwo * ang_xz * gr_x) *
                Phase;
            dghpsi_xyy[ib] += (gr_xyy * ang + vr * ang_xyy + gr_yy * ang_x + ang_yy * gr_x + ctwo * gr_xy * ang_y +
                               ctwo * ang_xy * gr_y) *
                Phase;
            dghpsi_xyz[ib] += (gr_xyz * ang + vr * ang_xyz + gr_xy * ang_z + ang_xy * gr_z + gr_yz * ang_x +
                               ang_yz * gr_x + gr_xz * ang_y + ang_xz * gr_y) *
                Phase;
            dghpsi_xzz[ib] += (gr_xzz * ang + vr * ang_xzz + gr_zz * ang_x + ang_zz * gr_x + ctwo * gr_xz * ang_z +
                               ctwo * ang_xz * gr_z) *
                Phase;
            dghpsi_yyy[ib] += (gr_yyy * ang + vr * ang_yyy + cthree * gr_yy * ang_y + cthree * gr_y * ang_yy) * Phase;
            dghpsi_yyz[ib] += (gr_yyz * ang + vr * ang_yyz + gr_yy * ang_z + ang_yy * gr_z + ctwo * gr_yz * ang_y +
                               ctwo * ang_yz * gr_y) *
                Phase;
            dghpsi_yzz[ib] += (gr_yzz * ang + vr * ang_yzz + gr_zz * ang_y + ang_zz * gr_y + ctwo * gr_yz * ang_z +
                               ctwo * ang_yz * gr_z) *
                Phase;
            dghpsi_zzz[ib] += (gr_zzz * ang + vr * ang_zzz + cthree * gr_zz * ang_z + cthree * gr_z * ang_zz) * Phase;
          }
        }
      }
    }
  }

  /** evaluate V
  */
  template<typename LAT, typename T, typename PosType, typename VT>
  inline void evaluateV(const LAT& lattice, const T r, const PosType& dr, VT* restrict psi, PosType Tv)
  {
    int TransX, TransY, TransZ;

    PosType dr_new;
    T r_new;

#if not defined(QMC_COMPLEX)
    const ValueType correctphase = 1.0;
#else

    RealType phasearg = SuperTwist[0] * Tv[0] + SuperTwist[1] * Tv[1] + SuperTwist[2] * Tv[2];
    RealType s, c;
    qmcplusplus::sincos(-phasearg, &s, &c);
    const ValueType correctphase(c, s);

#endif

    RealType* restrict ylm_v = tempS.data(0);
    RealType* restrict phi_r = tempS.data(1);

    for (size_t ib = 0; ib < BasisSetSize; ++ib)
      psi[ib] = 0;
    //Phase_idx (iter) needs to be initialized at -1 as it has to be incremented first to comply with the if statement (r_new >=Rmax)
    int iter = -1;
    for (int i = 0; i <= PBCImages[0]; i++) //loop Translation over X
    {
      //Allows to increment cells from 0,1,-1,2,-2,3,-3 etc...
      TransX = ((i % 2) * 2 - 1) * ((i + 1) / 2);
      for (int j = 0; j <= PBCImages[1]; j++) //loop Translation over Y
      {
        //Allows to increment cells from 0,1,-1,2,-2,3,-3 etc...
        TransY = ((j % 2) * 2 - 1) * ((j + 1) / 2);
        for (int k = 0; k <= PBCImages[2]; k++) //loop Translation over Z
        {
          //Allows to increment cells from 0,1,-1,2,-2,3,-3 etc...
          TransZ = ((k % 2) * 2 - 1) * ((k + 1) / 2);

          dr_new[0] = dr[0] + (TransX * lattice.R(0, 0) + TransY * lattice.R(1, 0) + TransZ * lattice.R(2, 0));
          dr_new[1] = dr[1] + (TransX * lattice.R(0, 1) + TransY * lattice.R(1, 1) + TransZ * lattice.R(2, 1));
          dr_new[2] = dr[2] + (TransX * lattice.R(0, 2) + TransY * lattice.R(1, 2) + TransZ * lattice.R(2, 2));

          r_new = std::sqrt(dot(dr_new, dr_new));
          iter++;
          if (r_new >= Rmax)
            continue;

          Ylm.evaluateV(-dr_new[0], -dr_new[1], -dr_new[2], ylm_v);
          MultiRnl.evaluate(r_new, phi_r);
          ///Phase for PBC containing the phase for the nearest image displacement and the correction due to the Distance table.
          const ValueType Phase = periodic_image_phase_factors_[iter] * correctphase;
#if defined(QMC_COMPLEX) && defined(__GNUC__) && (__GNUC__ >= 15)
          //workaround GCC 15 incorrect results in "LCAOrbitalSet batched PBC DiamondC" test on Intel SPR and GNR when built as complex.
          #pragma GCC novector
#endif
          for (size_t ib = 0; ib < BasisSetSize; ++ib)
            psi[ib] += ylm_v[LM[ib]] * phi_r[NL[ib]] * Phase;
        }
      }
    }
  }

  /**
  * @brief Batched evaluation of VGL for multiple centers of the same species
  *
  * This function accumulates contributions from multiple centers of the same atomic species
  * into the specified basis function range. The basis function values are stored in
  * psi_vgl[[0:4], [0:nElec-1], [basis_offset: basis_offset + basis_size]].
  *
  * @param[in] atom_bs_list     Multi-walker list of SoaAtomicBasisSet (size nWalkers)
  * @param[in] lattice          Crystal lattice information
  * @param[in,out] psi_vgl      Output array for VGL values [5][nWalkers][nBasTot]
  * @param[in] displ_list       Displacement vectors for all centers and walkers
  *                             (layout: 3 * NumCenters * nWalkers)
  * @param[in] Tv_list          Phase translation vectors for all centers and walkers
  *                             (layout: 3 * NumCenters * nWalkers)
  * @param[in] nWalkers         Number of walkers (P_list.size())
  * @param[in] nBasTot          Total number of basis functions in the system
  * @param[in] c_list           List of center indices for this atomic species
  * @param[in] basis_offsets    Basis function offsets for each center in c_list
  * @param[in] NumCenters       Total number of centers in the system (for bounds checking)
 */
  template<typename LAT, typename VT>
  inline void mw_evaluateVGL_multiCenter(const RefVectorWithLeader<SoaAtomicBasisSet>& atom_bs_list,
                                         const LAT& lattice,
                                         Array<VT, 3, OffloadPinnedAllocator<VT>>& psi_vgl,
                                         const Vector<RealType, OffloadPinnedAllocator<RealType>>& displ_list,
                                         const Vector<RealType, OffloadPinnedAllocator<RealType>>& Tv_list,
                                         const size_t nElec,
                                         const size_t nBasTot,
                                         const Vector<size_t, OffloadPinnedAllocator<size_t>>& c_list,
                                         const Vector<size_t, OffloadPinnedAllocator<size_t>>& basis_offsets,
                                         const size_t NumCenters)
  {
    assert(this == &atom_bs_list.getLeader());
    auto& atom_bs_leader = atom_bs_list.template getCastedLeader<SoaAtomicBasisSet>();

    const size_t num_centers = c_list.size();
    const int Nx             = PBCImages[0] + 1;
    const int Ny             = PBCImages[1] + 1;
    const int Nz             = PBCImages[2] + 1;
    const int Nxyz           = Nx * Ny * Nz;


    auto& ylm_vgl = atom_bs_leader.mw_mem_handle_.getResource().ylm_vgl;
    auto& rnl_vgl = atom_bs_leader.mw_mem_handle_.getResource().rnl_vgl;
    auto& dr      = atom_bs_leader.mw_mem_handle_.getResource().dr;
    auto& r       = atom_bs_leader.mw_mem_handle_.getResource().r;

    // Resize arrays for batched processing
    const size_t nRnl = RnlID.size();
    const size_t nYlm = Ylm.size();

    ylm_vgl.resize(5, nElec, Nxyz * num_centers, nYlm);
    rnl_vgl.resize(3, nElec, Nxyz * num_centers, nRnl);
    dr.resize(nElec, Nxyz * num_centers, 3);
    r.resize(nElec, Nxyz * num_centers);
    const auto* c_list_ptr        = c_list.device_data();
    const auto* basis_offsets_ptr = basis_offsets.device_data();

    auto* dr_ptr         = dr.device_data();
    auto* r_ptr          = r.device_data();
    auto* displ_list_ptr = displ_list.device_data();
    auto* Tv_list_ptr    = Tv_list.device_data();

    auto& correctphase = atom_bs_leader.mw_mem_handle_.getResource().correctphase;
    correctphase.resize(nElec * num_centers);
    auto* correctphase_ptr = correctphase.device_data();
    const double SuperTwist_loc[3] = {SuperTwist[0], SuperTwist[1], SuperTwist[2]};


    constexpr RealType cone(1);
    constexpr RealType ctwo(2);


    {
      ScopedTimer local_timer(phase_timer_);

      PRAGMA_OFFLOAD("omp target teams distribute parallel for collapse(2) \
                    is_device_ptr(correctphase_ptr, Tv_list_ptr,c_list_ptr)")
      for (size_t i_c = 0; i_c < num_centers; ++i_c)
      {
        for (size_t i_e = 0; i_e < nElec; ++i_e)
        {
          const size_t center_idx = c_list_ptr[i_c];
#if defined(QMC_COMPLEX)
          RealType phasearg = 0;
          for (size_t i_dim = 0; i_dim < 3; i_dim++)
            phasearg += SuperTwist_loc[i_dim] * Tv_list_ptr[i_dim + 3 * (i_e + center_idx * nElec)];
          RealType s, c;
          qmcplusplus::sincos(-phasearg, &s, &c);
          correctphase_ptr[i_e + i_c * nElec] = ValueType(c, s);
#else
          correctphase_ptr[i_e + i_c * nElec] = RealType(1.0);
#endif
        }
      }
    }

    {
      ScopedTimer local_timer(nelec_pbc_timer_);
      auto* periodic_image_displacements_ptr = periodic_image_displacements_.device_data();

      PRAGMA_OFFLOAD("omp target teams distribute parallel for collapse(3) \
                    is_device_ptr(periodic_image_displacements_ptr, dr_ptr, r_ptr, displ_list_ptr,c_list_ptr)")
      for (size_t i_c = 0; i_c < num_centers; ++i_c)
      {
        for (size_t i_e = 0; i_e < nElec; ++i_e)
        {
          for (int i_xyz = 0; i_xyz < Nxyz; ++i_xyz)
          {
            const size_t center_idx = c_list_ptr[i_c];
            const size_t idx        = i_xyz + Nxyz * (i_e + i_c * nElec);

            RealType tmp_r2 = 0.0;
            for (size_t i_dim = 0; i_dim < 3; i_dim++)
            {
              dr_ptr[i_dim + 3 * idx] = -(displ_list_ptr[i_dim + 3 * (i_e + center_idx * nElec)] +
                                          periodic_image_displacements_ptr[i_dim + 3 * i_xyz]);
              tmp_r2 += dr_ptr[i_dim + 3 * idx] * dr_ptr[i_dim + 3 * idx];
            }
            r_ptr[idx] = std::sqrt(tmp_r2);
          }
        }
      }
    }

    {
      ScopedTimer local(rnl_timer_);
      MultiRnl.batched_evaluateVGL(r, rnl_vgl, Rmax);
    }

    {
      ScopedTimer local(ylm_timer_);
      Ylm.batched_evaluateVGL(dr, ylm_vgl);
    }

    {
      ScopedTimer local_timer(psi_timer_);
      const int bset_size = BasisSetSize;
      auto* phase_fac_ptr = periodic_image_phase_factors_.device_data();
      auto* LM_ptr        = LM.device_data();
      auto* NL_ptr        = NL.device_data();

      // Device pointers for radial and angular components
      RealType* restrict phi_ptr   = rnl_vgl.device_data_at(0, 0, 0, 0);
      RealType* restrict dphi_ptr  = rnl_vgl.device_data_at(1, 0, 0, 0);
      RealType* restrict d2phi_ptr = rnl_vgl.device_data_at(2, 0, 0, 0);

      const RealType* restrict ylm_v_ptr = ylm_vgl.device_data_at(0, 0, 0, 0);
      const RealType* restrict ylm_x_ptr = ylm_vgl.device_data_at(1, 0, 0, 0);
      const RealType* restrict ylm_y_ptr = ylm_vgl.device_data_at(2, 0, 0, 0);
      const RealType* restrict ylm_z_ptr = ylm_vgl.device_data_at(3, 0, 0, 0);
      const RealType* restrict ylm_l_ptr = ylm_vgl.device_data_at(4, 0, 0, 0);

      ///Assumed to be already on DEVICE
      //V,Gx,Gy,Gz,L
      auto* restrict psi_ptr    = psi_vgl.device_data_at(0, 0, 0);
      auto* restrict dpsi_x_ptr = psi_vgl.device_data_at(1, 0, 0);
      auto* restrict dpsi_y_ptr = psi_vgl.device_data_at(2, 0, 0);
      auto* restrict dpsi_z_ptr = psi_vgl.device_data_at(3, 0, 0);
      auto* restrict d2psi_ptr  = psi_vgl.device_data_at(4, 0, 0);

      PRAGMA_OFFLOAD("omp target teams distribute parallel for collapse(3) \
                  is_device_ptr(ylm_v_ptr, ylm_x_ptr, ylm_y_ptr, ylm_z_ptr, ylm_l_ptr, \
                  phi_ptr, dphi_ptr, d2phi_ptr,psi_ptr, dpsi_x_ptr, dpsi_y_ptr, dpsi_z_ptr, d2psi_ptr) \
                  is_device_ptr(phase_fac_ptr, LM_ptr, NL_ptr, correctphase_ptr, r_ptr, dr_ptr,basis_offsets_ptr)")
      for (size_t i_c = 0; i_c < num_centers; ++i_c)
      {
        for (int i_e = 0; i_e < nElec; ++i_e)
        {
          for (int ib = 0; ib < bset_size; ++ib)
          {
            const int nl = NL_ptr[ib];
            const int lm = LM_ptr[ib];
            VT psi = 0, dpsi_x = 0, dpsi_y = 0, dpsi_z = 0, d2psi = 0;

            // Get center-specific offset
            const size_t center_offset = basis_offsets_ptr[i_c];

            for (int i_xyz = 0; i_xyz < Nxyz; ++i_xyz)
            {
              // Calculate global index accounting for center batching
              const size_t global_idx = i_xyz + Nxyz * (i_e + i_c * nElec);

              // Phase factor with center-specific correction
              const ValueType Phase = phase_fac_ptr[i_xyz] * correctphase_ptr[i_e + i_c * nElec];

              // Distance components
              const RealType rinv = 1.0 / r_ptr[global_idx];
              const RealType x    = dr_ptr[3 * global_idx];
              const RealType y    = dr_ptr[3 * global_idx + 1];
              const RealType z    = dr_ptr[3 * global_idx + 2];

              // Radial component calculations
              const RealType drnloverr = rinv * dphi_ptr[nl + nRnl * global_idx];
              const RealType vr        = phi_ptr[nl + nRnl * global_idx];

              // Angular component calculations
              const RealType ang   = ylm_v_ptr[lm + nYlm * global_idx];
              const RealType ang_x = ylm_x_ptr[lm + nYlm * global_idx];
              const RealType ang_y = ylm_y_ptr[lm + nYlm * global_idx];
              const RealType ang_z = ylm_z_ptr[lm + nYlm * global_idx];

              // Gradient components
              const RealType gr_x = drnloverr * x;
              const RealType gr_y = drnloverr * y;
              const RealType gr_z = drnloverr * z;

              // Accumulate values
              psi += ang * vr * Phase;
              dpsi_x += (ang * gr_x + vr * ang_x) * Phase;
              dpsi_y += (ang * gr_y + vr * ang_y) * Phase;
              dpsi_z += (ang * gr_z + vr * ang_z) * Phase;
              d2psi += (ang * (ctwo * drnloverr + d2phi_ptr[nl + nRnl * global_idx]) +
                        ctwo * (gr_x * ang_x + gr_y * ang_y + gr_z * ang_z) + vr * ylm_l_ptr[lm + nYlm * global_idx]) *
                  Phase;
            }

            const size_t BasisOffset = basis_offsets_ptr[i_c];
            const size_t store_index = BasisOffset + ib + i_e * nBasTot;

            psi_ptr[store_index]    = psi;
            dpsi_x_ptr[store_index] = dpsi_x;
            dpsi_y_ptr[store_index] = dpsi_y;
            dpsi_z_ptr[store_index] = dpsi_z;
            d2psi_ptr[store_index]  = d2psi;
          }
        }
      }
    }
  }


  template<typename LAT, typename VT>
  inline void mw_evaluateVGL(const RefVectorWithLeader<SoaAtomicBasisSet>& atom_bs_list,
                             const LAT& lattice,
                             Array<VT, 3, OffloadPinnedAllocator<VT>>& psi_vgl,
                             const Vector<RealType, OffloadPinnedAllocator<RealType>>& displ_list,
                             const Vector<RealType, OffloadPinnedAllocator<RealType>>& Tv_list,
                             const size_t nElec,
                             const size_t nBasTot,
                             const size_t center_idx,
                             const size_t BasisOffset,
                             const size_t NumCenters)
  {
    assert(this == &atom_bs_list.getLeader());
    auto& atom_bs_leader = atom_bs_list.template getCastedLeader<SoaAtomicBasisSet<ROT, SH>>();

    int Nx         = PBCImages[0] + 1;
    int Ny         = PBCImages[1] + 1;
    int Nz         = PBCImages[2] + 1;
    const int Nxyz = Nx * Ny * Nz;

    assert(psi_vgl.size(0) == 5);
    assert(psi_vgl.size(1) == nElec);
    assert(psi_vgl.size(2) == nBasTot);


    auto& ylm_vgl = atom_bs_leader.mw_mem_handle_.getResource().ylm_vgl;
    auto& rnl_vgl = atom_bs_leader.mw_mem_handle_.getResource().rnl_vgl;
    auto& dr      = atom_bs_leader.mw_mem_handle_.getResource().dr;
    auto& r       = atom_bs_leader.mw_mem_handle_.getResource().r;

    size_t nRnl = RnlID.size();
    size_t nYlm = Ylm.size();

    ylm_vgl.resize(5, nElec, Nxyz, nYlm);
    rnl_vgl.resize(3, nElec, Nxyz, nRnl);
    dr.resize(nElec, Nxyz, 3);
    r.resize(nElec, Nxyz);


    // TODO: move these outside?
    auto& correctphase = atom_bs_leader.mw_mem_handle_.getResource().correctphase;
    correctphase.resize(nElec);

    auto* dr_ptr = dr.device_data();
    auto* r_ptr  = r.device_data();

    auto* correctphase_ptr = correctphase.device_data();
    const double SuperTwist_loc[3] = {SuperTwist[0], SuperTwist[1], SuperTwist[2]};

    ///Updated From Distance table in SoaLocalizedBasisSet.cpp
    auto* displ_list_ptr = displ_list.device_data();
    auto* Tv_list_ptr    = Tv_list.device_data();

    constexpr RealType cone(1);
    constexpr RealType ctwo(2);


    ///Assumed to be already on DEVICE
    //V,Gx,Gy,Gz,L
    auto* restrict psi_ptr    = psi_vgl.device_data_at(0, 0, 0);
    auto* restrict dpsi_x_ptr = psi_vgl.device_data_at(1, 0, 0);
    auto* restrict dpsi_y_ptr = psi_vgl.device_data_at(2, 0, 0);
    auto* restrict dpsi_z_ptr = psi_vgl.device_data_at(3, 0, 0);
    auto* restrict d2psi_ptr  = psi_vgl.device_data_at(4, 0, 0);

    {
      ScopedTimer local_timer(phase_timer_);
#if !defined(QMC_COMPLEX)

      PRAGMA_OFFLOAD("omp target teams distribute parallel for \
                      is_device_ptr(correctphase_ptr) ")
      for (size_t i_e = 0; i_e < nElec; i_e++)
        correctphase_ptr[i_e] = RealType(1.0);
#else

      PRAGMA_OFFLOAD("omp target teams distribute parallel for \
                      is_device_ptr(Tv_list_ptr, correctphase_ptr) ")
      for (size_t i_e = 0; i_e < nElec; i_e++)
      {
        RealType phasearg = 0;
        for (size_t i_dim = 0; i_dim < 3; i_dim++)
          phasearg += SuperTwist_loc[i_dim] * Tv_list_ptr[i_dim + 3 * (i_e + center_idx * nElec)];
        RealType s, c;
        qmcplusplus::sincos(-phasearg, &s, &c);
        correctphase_ptr[i_e] = ValueType(c, s);
      }
#endif
    }

    {
      ScopedTimer local_timer(nelec_pbc_timer_);
      auto* periodic_image_displacements_ptr = periodic_image_displacements_.device_data();
      PRAGMA_OFFLOAD("omp target teams distribute parallel for collapse(2) \
                      is_device_ptr(periodic_image_displacements_ptr) \
                      is_device_ptr( dr_ptr, r_ptr, displ_list_ptr) ")
      for (size_t i_e = 0; i_e < nElec; i_e++)
        for (int i_xyz = 0; i_xyz < Nxyz; i_xyz++)
        {
          RealType tmp_r2 = 0.0;
          for (size_t i_dim = 0; i_dim < 3; i_dim++)
          {
            dr_ptr[i_dim + 3 * (i_xyz + Nxyz * i_e)] = -(displ_list_ptr[i_dim + 3 * (i_e + center_idx * nElec)] +
                                                         periodic_image_displacements_ptr[i_dim + 3 * i_xyz]);
            tmp_r2 += dr_ptr[i_dim + 3 * (i_xyz + Nxyz * i_e)] * dr_ptr[i_dim + 3 * (i_xyz + Nxyz * i_e)];
          }
          r_ptr[i_xyz + Nxyz * i_e] = std::sqrt(tmp_r2);
          //printf("particle %lu image %d, %lf, %lf\n", i_e, i_xyz, tmp_r2, dr_ptr[3 * (i_xyz + Nxyz * i_e)]);
        }
    }

    {
      ScopedTimer local(rnl_timer_);
      MultiRnl.batched_evaluateVGL(r, rnl_vgl, Rmax);
    }

    {
      ScopedTimer local(ylm_timer_);
      Ylm.batched_evaluateVGL(dr, ylm_vgl);
    }

    {
      ScopedTimer local_timer(psi_timer_);
      const int bset_size = BasisSetSize;
      auto* phase_fac_ptr = periodic_image_phase_factors_.device_data();
      auto* LM_ptr        = LM.device_data();
      auto* NL_ptr        = NL.device_data();

      RealType* restrict phi_ptr   = rnl_vgl.device_data_at(0, 0, 0, 0);
      RealType* restrict dphi_ptr  = rnl_vgl.device_data_at(1, 0, 0, 0);
      RealType* restrict d2phi_ptr = rnl_vgl.device_data_at(2, 0, 0, 0);

      const RealType* restrict ylm_v_ptr = ylm_vgl.device_data_at(0, 0, 0, 0); //value
      const RealType* restrict ylm_x_ptr = ylm_vgl.device_data_at(1, 0, 0, 0); //gradX
      const RealType* restrict ylm_y_ptr = ylm_vgl.device_data_at(2, 0, 0, 0); //gradY
      const RealType* restrict ylm_z_ptr = ylm_vgl.device_data_at(3, 0, 0, 0); //gradZ
      const RealType* restrict ylm_l_ptr = ylm_vgl.device_data_at(4, 0, 0, 0); //lap

      PRAGMA_OFFLOAD("omp target teams distribute parallel for collapse(2) \
		      is_device_ptr(ylm_v_ptr, ylm_x_ptr, ylm_y_ptr, ylm_z_ptr, ylm_l_ptr, \
                      phi_ptr, dphi_ptr, d2phi_ptr,psi_ptr, dpsi_x_ptr, dpsi_y_ptr, dpsi_z_ptr, d2psi_ptr) \
                      is_device_ptr(phase_fac_ptr, LM_ptr, NL_ptr) \
                      is_device_ptr(correctphase_ptr, r_ptr, dr_ptr) ")
      for (int i_e = 0; i_e < nElec; i_e++)
        for (int ib = 0; ib < bset_size; ++ib)
        {
          const int nl(NL_ptr[ib]);
          const int lm(LM_ptr[ib]);
          VT psi    = 0;
          VT dpsi_x = 0;
          VT dpsi_y = 0;
          VT dpsi_z = 0;
          VT d2psi  = 0;

          for (int i_xyz = 0; i_xyz < Nxyz; i_xyz++)
          {
            const ValueType Phase    = phase_fac_ptr[i_xyz] * correctphase_ptr[i_e];
            const RealType rinv      = cone / r_ptr[i_xyz + Nxyz * i_e];
            const RealType x         = dr_ptr[0 + 3 * (i_xyz + Nxyz * i_e)];
            const RealType y         = dr_ptr[1 + 3 * (i_xyz + Nxyz * i_e)];
            const RealType z         = dr_ptr[2 + 3 * (i_xyz + Nxyz * i_e)];
            const RealType drnloverr = rinv * dphi_ptr[nl + nRnl * (i_xyz + Nxyz * i_e)];
            const RealType ang       = ylm_v_ptr[lm + nYlm * (i_xyz + Nxyz * i_e)];
            const RealType gr_x      = drnloverr * x;
            const RealType gr_y      = drnloverr * y;
            const RealType gr_z      = drnloverr * z;
            const RealType ang_x     = ylm_x_ptr[lm + nYlm * (i_xyz + Nxyz * i_e)];
            const RealType ang_y     = ylm_y_ptr[lm + nYlm * (i_xyz + Nxyz * i_e)];
            const RealType ang_z     = ylm_z_ptr[lm + nYlm * (i_xyz + Nxyz * i_e)];
            const RealType vr        = phi_ptr[nl + nRnl * (i_xyz + Nxyz * i_e)];

            psi += ang * vr * Phase;
            dpsi_x += (ang * gr_x + vr * ang_x) * Phase;
            dpsi_y += (ang * gr_y + vr * ang_y) * Phase;
            dpsi_z += (ang * gr_z + vr * ang_z) * Phase;
            d2psi += (ang * (ctwo * drnloverr + d2phi_ptr[nl + nRnl * (i_xyz + Nxyz * i_e)]) +
                      ctwo * (gr_x * ang_x + gr_y * ang_y + gr_z * ang_z) +
                      vr * ylm_l_ptr[lm + nYlm * (i_xyz + Nxyz * i_e)]) *
                Phase;
          }

          psi_ptr[BasisOffset + ib + i_e * nBasTot]    = psi;
          dpsi_x_ptr[BasisOffset + ib + i_e * nBasTot] = dpsi_x;
          dpsi_y_ptr[BasisOffset + ib + i_e * nBasTot] = dpsi_y;
          dpsi_z_ptr[BasisOffset + ib + i_e * nBasTot] = dpsi_z;
          d2psi_ptr[BasisOffset + ib + i_e * nBasTot]  = d2psi;
        }
    }
  }
  /**
 * @brief Batched evaluation of V for multiple centers of the same species
 *
 * This function accumulates contributions from multiple centers of the same atomic species
 * into the specified basis function range. The results are stored in psi, which has shape
 * [nElec, nBasTot]. For each center c in c_list, we place the final values in
 * psi[ (basis_offsets[c_idx]) + i_b + i_e*nBasTot ].
 *
 * @param[in] atom_bs_list    Multi-walker list of SoaAtomicBasisSet (size nElec/walkers)
 * @param[in] lattice         Crystal lattice info
 * @param[in,out] psi         Output array [nElec, nBasTot]
 * @param[in] displ_list      Displacement vectors for all centers & electrons
 *                            layout: 3 * NumCenters * nElec
 * @param[in] Tv_list         Phase translation vectors for all centers & electrons
 *                            layout: 3 * NumCenters * nElec
 * @param[in] nElec           Number of electrons/walkers
 * @param[in] nBasTot         Total # of basis functions in the entire system
 * @param[in] c_list          List of center indices for this atomic species
 * @param[in] basis_offsets   Offsets in the wavefunction array for each center in c_list
 * @param[in] NumCenters      Total number of centers in the system
 */
  template<typename LAT, typename VT>
  inline void mw_evaluateV_multiCenter(const RefVectorWithLeader<SoaAtomicBasisSet>& atom_bs_list,
                                       const LAT& lattice,
                                       Array<VT, 2, OffloadPinnedAllocator<VT>>& psi,
                                       const Vector<RealType, OffloadPinnedAllocator<RealType>>& displ_list,
                                       const Vector<RealType, OffloadPinnedAllocator<RealType>>& Tv_list,
                                       size_t nElec,
                                       size_t nBasTot,
                                       const Vector<size_t, OffloadPinnedAllocator<size_t>>& c_list,
                                       const Vector<size_t, OffloadPinnedAllocator<size_t>>& basis_offsets,
                                       size_t NumCenters)
  {
    assert(this == &atom_bs_list.getLeader());
    auto& atom_bs_leader = atom_bs_list.template getCastedLeader<SoaAtomicBasisSet<ROT, SH>>();

    const size_t num_centers = c_list.size();
    const int Nx             = PBCImages[0] + 1;
    const int Ny             = PBCImages[1] + 1;
    const int Nz             = PBCImages[2] + 1;
    const int Nxyz           = Nx * Ny * Nz;

    auto& ylm_v        = atom_bs_leader.mw_mem_handle_.getResource().ylm_v;
    auto& rnl_v        = atom_bs_leader.mw_mem_handle_.getResource().rnl_v;
    auto& dr           = atom_bs_leader.mw_mem_handle_.getResource().dr;
    auto& r            = atom_bs_leader.mw_mem_handle_.getResource().r;
    auto& correctphase = atom_bs_leader.mw_mem_handle_.getResource().correctphase;

    const size_t nRnl = RnlID.size();
    const size_t nYlm = Ylm.size();

    // We flatten dimension => nElec * num_centers
    // Then for each center c_off in [0..num_centers-1], e in [0..nElec-1],
    // we index them in local arrays at offset (c_off*nElec + e).
    const size_t bigElec = nElec * num_centers;

    ylm_v.resize(bigElec, Nxyz, nYlm);
    rnl_v.resize(bigElec, Nxyz, nRnl);
    dr.resize(bigElec, Nxyz, 3);
    r.resize(bigElec, Nxyz);
    correctphase.resize(bigElec);

    auto* dr_ptr    = dr.device_data();
    auto* r_ptr     = r.device_data();
    auto* phase_ptr = correctphase.device_data();
    const double SuperTwist_loc[3] = {SuperTwist[0], SuperTwist[1], SuperTwist[2]};

    auto* displ_list_ptr    = displ_list.device_data();
    auto* Tv_list_ptr       = Tv_list.device_data();
    const auto* c_list_ptr  = c_list.device_data();
    const auto* basis_off_p = basis_offsets.device_data();

    auto* psi_ptr = psi.device_data();
    {
      ScopedTimer local_timer(phase_timer_);

#if !defined(QMC_COMPLEX)
      PRAGMA_OFFLOAD("omp target teams distribute parallel for collapse(2) \
                    is_device_ptr(phase_ptr, Tv_list_ptr, c_list_ptr)")
      for (size_t i_c = 0; i_c < num_centers; i_c++)
        for (size_t i_e = 0; i_e < nElec; i_e++)
        {
          // flatten idx in [0..bigElec-1]
          size_t flatten_idx     = i_e + i_c * nElec;
          phase_ptr[flatten_idx] = RealType(1.0);
        }
#else
      PRAGMA_OFFLOAD("omp target teams distribute parallel for collapse(2) \
                    is_device_ptr(phase_ptr, Tv_list_ptr, c_list_ptr)")
      for (size_t i_c = 0; i_c < num_centers; i_c++)
        for (size_t i_e = 0; i_e < nElec; i_e++)
        {
          size_t center_idx  = c_list_ptr[i_c];
          size_t flatten_idx = i_e + i_c * nElec;

          RealType phasearg = 0;
          for (int dim = 0; dim < 3; dim++)
            phasearg += SuperTwist_loc[dim] * Tv_list_ptr[dim + 3 * (i_e + center_idx * nElec)];

          RealType s, cval;
          qmcplusplus::sincos(-phasearg, &s, &cval);
          phase_ptr[flatten_idx] = ValueType(cval, s);
        }
#endif
    }

    {
      ScopedTimer local_timer(nelec_pbc_timer_);
      auto* periodic_ptr = periodic_image_displacements_.device_data();

      PRAGMA_OFFLOAD("omp target teams distribute parallel for collapse(3) \
                    is_device_ptr(periodic_ptr, dr_ptr, r_ptr, displ_list_ptr, c_list_ptr)")
      for (size_t i_c = 0; i_c < num_centers; i_c++)
        for (size_t i_e = 0; i_e < nElec; i_e++)
          for (int i_xyz = 0; i_xyz < Nxyz; i_xyz++)
          {
            size_t center_idx  = c_list_ptr[i_c];
            size_t flatten_idx = i_e + i_c * nElec; // local index for dr/r
            size_t local_idx   = i_xyz + Nxyz * flatten_idx;

            RealType r2 = 0.0;
            for (int dim = 0; dim < 3; dim++)
            {
              RealType shift = displ_list_ptr[dim + 3ULL * (i_e + center_idx * nElec)] + periodic_ptr[dim + 3 * i_xyz];
              dr_ptr[3 * local_idx + dim] = -shift;
              r2 += shift * shift;
            }
            r_ptr[local_idx] = std::sqrt(r2);
          }
    }

    {
      ScopedTimer local(rnl_timer_);
      MultiRnl.batched_evaluate(r, rnl_v, Rmax);
    }
    {
      ScopedTimer local(ylm_timer_);
      Ylm.batched_evaluateV(dr, ylm_v);
    }

    {
      ScopedTimer local_timer(psi_timer_);

      auto* rnl_data = rnl_v.device_data();
      auto* ylm_data = ylm_v.device_data();

      auto* LM_dev_ptr = LM.device_data();

      auto* NL_dev_ptr    = NL.device_data();
      auto* phase_fac_ptr = periodic_image_phase_factors_.device_data();


      PRAGMA_OFFLOAD("omp target teams distribute parallel for collapse(3) \
                    is_device_ptr( rnl_data, ylm_data, psi_ptr, LM_dev_ptr, NL_dev_ptr, phase_ptr, dr_ptr, r_ptr, basis_off_p )")
      for (size_t i_c = 0; i_c < num_centers; i_c++)
        for (size_t i_e = 0; i_e < nElec; i_e++)
          for (int ib = 0; ib < (int)BasisSetSize; ib++)
          {
            const int nl = NL_dev_ptr[ib];
            const int lm = LM_dev_ptr[ib];

            const size_t offset_c    = basis_off_p[i_c];
            const size_t flatten_idx = i_e + i_c * nElec; // for local arrays

            VT val = 0.0;

            for (int i_xyz = 0; i_xyz < Nxyz; i_xyz++)
            {
              size_t local_idx = i_xyz + Nxyz * flatten_idx;

              ValueType Phase = phase_fac_ptr[i_xyz] * phase_ptr[flatten_idx];

              RealType ylmv = ylm_data[(local_idx)*nYlm + lm];
              RealType rnlv = rnl_data[(local_idx)*nRnl + nl];

              val += (ylmv * rnlv) * Phase;
            }
            // store result in psi => shape [nElec, nBasTot]
            size_t store_idx   = offset_c + ib + i_e * nBasTot;
            psi_ptr[store_idx] = val;
          }
    }
  }


  /**
   * @brief evaluate for multiple electrons
   * 
   * This function should only assign to elements of psi in the range [[0:nElec],[BasisOffset:BasisOffset+BasisSetSize]].
   * These elements are assumed to be zero when passed to this function.
   * This function only uses only one center (center_idx) from displ_list
   * 
   * @param [in] atom_bs_list multi-walker list of SoaAtomicBasisSet [nWalkers]
   * @param [in] lattice crystal lattice
   * @param [in,out] psi wavefunction values for all electrons [nElec, nBasTot]
   * @param [in] displ_list displacement from each electron to each center [NumCenters, nElec, 3] (flattened)
   * @param [in] Tv_list translation vectors for computing overall phase factor [NumCenters, nElec, 3] (flattened)
   * @param [in] nElec number of electrons
   * @param [in] nBasTot total number of basis functions represented in psi
   * @param [in] center_idx current center index (for indexing into displ_list)
   * @param [in] BasisOffset index of first basis function of this center (for indexing into psi)
   * @param [in] NumCenters total number of centers in system (for indexing into displ_list)
   *  
  */
  template<typename LAT, typename VT>
  inline void mw_evaluateV(const RefVectorWithLeader<SoaAtomicBasisSet>& atom_bs_list,
                           const LAT& lattice,
                           Array<VT, 2, OffloadPinnedAllocator<VT>>& psi,
                           const Vector<RealType, OffloadPinnedAllocator<RealType>>& displ_list,
                           const Vector<RealType, OffloadPinnedAllocator<RealType>>& Tv_list,
                           const size_t nElec,
                           const size_t nBasTot,
                           const size_t center_idx,
                           const size_t BasisOffset,
                           const size_t NumCenters)
  {
    assert(this == &atom_bs_list.getLeader());
    auto& atom_bs_leader = atom_bs_list.template getCastedLeader<SoaAtomicBasisSet<ROT, SH>>();
    //TODO: use QMCTraits::DIM instead of 3?
    //      DIM==3 is baked into so many parts here that it's probably not worth it for now
    const int Nx   = PBCImages[0] + 1;
    const int Ny   = PBCImages[1] + 1;
    const int Nz   = PBCImages[2] + 1;
    const int Nxyz = Nx * Ny * Nz;
    assert(psi.size(0) == nElec);
    assert(psi.size(1) == nBasTot);

    auto& ylm_v = atom_bs_leader.mw_mem_handle_.getResource().ylm_v;
    auto& rnl_v = atom_bs_leader.mw_mem_handle_.getResource().rnl_v;
    auto& dr    = atom_bs_leader.mw_mem_handle_.getResource().dr;
    auto& r     = atom_bs_leader.mw_mem_handle_.getResource().r;

    const size_t nRnl = RnlID.size();
    const size_t nYlm = Ylm.size();

    ylm_v.resize(nElec, Nxyz, nYlm);
    rnl_v.resize(nElec, Nxyz, nRnl);
    dr.resize(nElec, Nxyz, 3);
    r.resize(nElec, Nxyz);

    // TODO: move these outside?
    auto& correctphase = atom_bs_leader.mw_mem_handle_.getResource().correctphase;
    correctphase.resize(nElec);

    auto* dr_ptr = dr.device_data();
    auto* r_ptr  = r.device_data();

    auto* correctphase_ptr = correctphase.device_data();
    const double SuperTwist_loc[3] = {SuperTwist[0], SuperTwist[1], SuperTwist[2]};

    //Values updated to Device in SoaLocalizedBasisSet.cpp
    auto* Tv_list_ptr    = Tv_list.device_data();
    auto* displ_list_ptr = displ_list.device_data();

    {
      ScopedTimer local_timer(phase_timer_);
#if !defined(QMC_COMPLEX)
      PRAGMA_OFFLOAD("omp target teams distribute parallel for \
                      is_device_ptr(correctphase_ptr) ")
      for (size_t i_e = 0; i_e < nElec; i_e++)
        correctphase_ptr[i_e] = RealType(1.0);
#else

      PRAGMA_OFFLOAD("omp target teams distribute parallel for \
                      is_device_ptr(Tv_list_ptr, correctphase_ptr) ")
      for (size_t i_e = 0; i_e < nElec; i_e++)
      {
        RealType phasearg = 0;
        for (size_t i_dim = 0; i_dim < 3; i_dim++)
          phasearg += SuperTwist_loc[i_dim] * Tv_list_ptr[i_dim + 3 * (i_e + center_idx * nElec)];
        RealType s, c;
        qmcplusplus::sincos(-phasearg, &s, &c);
        correctphase_ptr[i_e] = ValueType(c, s);
      }
#endif
    }


    {
      ScopedTimer local_timer(nelec_pbc_timer_);
      auto* periodic_image_displacements_ptr = periodic_image_displacements_.device_data();
      PRAGMA_OFFLOAD("omp target teams distribute parallel for collapse(2) \
                      is_device_ptr(periodic_image_displacements_ptr) \
                      is_device_ptr( dr_ptr, r_ptr, displ_list_ptr) ")
      for (size_t i_e = 0; i_e < nElec; i_e++)
        for (int i_xyz = 0; i_xyz < Nxyz; i_xyz++)
        {
          RealType tmp_r2 = 0.0;
          for (size_t i_dim = 0; i_dim < 3; i_dim++)
          {
            dr_ptr[i_dim + 3 * (i_xyz + Nxyz * i_e)] = -(displ_list_ptr[i_dim + 3 * (i_e + center_idx * nElec)] +
                                                         periodic_image_displacements_ptr[i_dim + 3 * i_xyz]);
            tmp_r2 += dr_ptr[i_dim + 3 * (i_xyz + Nxyz * i_e)] * dr_ptr[i_dim + 3 * (i_xyz + Nxyz * i_e)];
          }
          r_ptr[i_xyz + Nxyz * i_e] = std::sqrt(tmp_r2);
        }
    }

    {
      ScopedTimer local(rnl_timer_);
      MultiRnl.batched_evaluate(r, rnl_v, Rmax);
    }

    {
      ScopedTimer local(ylm_timer_);
      Ylm.batched_evaluateV(dr, ylm_v);
    }

    {
      ScopedTimer local_timer(psi_timer_);
      ///Phase for PBC containing the phase for the nearest image displacement and the correction due to the Distance table.
      auto* phase_fac_ptr = periodic_image_phase_factors_.device_data();
      auto* LM_ptr        = LM.device_data();
      auto* NL_ptr        = NL.device_data();
      auto* psi_ptr       = psi.device_data();
      const int bset_size = BasisSetSize;

      auto* ylm_ptr = ylm_v.device_data();
      auto* rnl_ptr = rnl_v.device_data();
      PRAGMA_OFFLOAD("omp target teams distribute parallel for collapse(2)\
                      is_device_ptr(phase_fac_ptr, LM_ptr, NL_ptr, \
                                  psi_ptr, correctphase_ptr, \
                                  ylm_ptr, rnl_ptr)")
      for (int i_e = 0; i_e < nElec; i_e++)
        for (int ib = 0; ib < bset_size; ++ib)
        {
          VT psi = 0;
          for (int i_xyz = 0; i_xyz < Nxyz; i_xyz++)
          {
            const ValueType Phase = phase_fac_ptr[i_xyz] * correctphase_ptr[i_e];
            psi += ylm_ptr[(i_xyz + Nxyz * i_e) * nYlm + LM_ptr[ib]] *
                rnl_ptr[(i_xyz + Nxyz * i_e) * nRnl + NL_ptr[ib]] * Phase;
          }
          psi_ptr[BasisOffset + ib + i_e * nBasTot] = psi;
        }
    }
  }

  void createResource(ResourceCollection& collection) const
  { collection.addResource(std::make_unique<SoaAtomicBSetMultiWalkerMem>()); }

  void acquireResource(ResourceCollection& collection,
                       const RefVectorWithLeader<SoaAtomicBasisSet>& atom_basis_list) const
  {
    assert(this == &atom_basis_list.getLeader());
    atom_basis_list.template getCastedLeader<SoaAtomicBasisSet>().mw_mem_handle_ =
        collection.lendResource<SoaAtomicBSetMultiWalkerMem>();
  }

  void releaseResource(ResourceCollection& collection,
                       const RefVectorWithLeader<SoaAtomicBasisSet>& atom_basis_list) const
  {
    assert(this == &atom_basis_list.getLeader());
    collection.takebackResource(atom_basis_list.template getCastedLeader<SoaAtomicBasisSet>().mw_mem_handle_);
  }

private:
  /// multi walker shared memory buffer
  struct SoaAtomicBSetMultiWalkerMem : public Resource
  {
    SoaAtomicBSetMultiWalkerMem() : Resource("SoaAtomicBasisSet") {}

    SoaAtomicBSetMultiWalkerMem(const SoaAtomicBSetMultiWalkerMem&) : SoaAtomicBSetMultiWalkerMem() {}

    std::unique_ptr<Resource> makeClone() const override
    { return std::make_unique<SoaAtomicBSetMultiWalkerMem>(*this); }

    OffloadArray4D ylm_vgl;     // [5][Nelec][PBC][NYlm]
    OffloadArray4D rnl_vgl;     // [5][Nelec][PBC][NRnl]
    OffloadArray3D ylm_v;       // [Nelec][PBC][NYlm]
    OffloadArray3D rnl_v;       // [Nelec][PBC][NRnl]
    OffloadArray3D dr;          // [Nelec][PBC][xyz] ion->elec displacement for each image
    OffloadArray2D r;           // [Nelec][PBC]      ion->elec distance for each image
    OffloadVector correctphase; // [Nelec]           overall phase
  };

  /// multi walker resource handle
  ResourceHandle<SoaAtomicBSetMultiWalkerMem> mw_mem_handle_;
  ///size of the basis set
  int BasisSetSize;
  ///Number of Cell images for the evaluation of the orbital with PBC. If No PBC, should be 0;
  TinyVector<int, 3> PBCImages;
  ///Coordinates of SuperTwist
  TinyVector<double, 3> SuperTwist;
  ///maximum radius of this center
  RealType Rmax;
  ///spherical harmonics
  SH Ylm;
  ///radial orbitals
  ROT MultiRnl;
  ///container for the quantum-numbers
  std::vector<QuantumNumberType> RnlID;
  ///temporary storage
  VectorSoaContainer<RealType, 4> tempS;
  ///Phase Factor array of images
  std::shared_ptr<OffloadVector> periodic_image_phase_factors_ptr_;
  ///Displacements of images
  std::shared_ptr<OffloadArray2D> periodic_image_displacements_ptr_;
  ///reference to the phase factor array of images
  OffloadVector& periodic_image_phase_factors_;
  ///reference to the displacements of images
  OffloadArray2D& periodic_image_displacements_;
  /**index of the corresponding radial orbital with quantum numbers \f$ (n,l) \f$ */
  const std::shared_ptr<OffloadIntVector> NL_ptr_;
  ///index of the corresponding real Spherical Harmonic with quantum numbers \f$ (l,m) \f$
  const std::shared_ptr<OffloadIntVector> LM_ptr_;
  /// reference to NL_ptr_
  OffloadIntVector& NL;
  /// reference to LM_ptr_
  OffloadIntVector& LM;
  // timers
  NewTimer& ylm_timer_;
  NewTimer& rnl_timer_;
  NewTimer& pbc_timer_;
  NewTimer& nelec_pbc_timer_;
  NewTimer& phase_timer_;
  NewTimer& psi_timer_;

  template<typename COT>
  friend class AOBasisBuilder;
  template<typename COT>
  friend class RadialOrbitalSetBuilder;
};

} // namespace qmcplusplus
#endif

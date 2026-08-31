/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef SOTONAFDTOTALFLUX_HPP_
#define SOTONAFDTOTALFLUX_HPP_

#include "SotonAFDJacobian.hpp"
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>
#include <cmath>

#if defined(AMREX_USE_GPU)
#include <AMReX_GpuAtomic.H>
#endif

//! `G = A d_i U + sum_m C_m d_i g_m`, the total flux derivative used by the
//! eq. (14) correction of Balsara (2024):
//!
//!   G_H = HH . d_i U_H  +  dFH_dB . d_i B  +  sum_m C[0..4][m] d_i g_m
//!   G_A = AA . d_i U_A  +  sum_m C[5..8][m] d_i g_m      (AH = 0)
//!
//! F_H depends on U_A only through B = curl(A), so the banded block (2)
//! reduces to one local contraction,
//!
//!     sum_{m,j} HA(m,j) d_i A[m,j]  ==  dFH_dB . d_i B.
//!
//! This is exact when `d_i B` is the fixed-weight curl of `d_i A`. The sweep
//! uses the derivative of the stored B instead, for which it holds to
//! O(dx^4), enough for the correction.
//!
//! If the 5x5 LU of dU_H/dP is rejected, or G has a non-finite entry, G is
//! set to zero, `lu_drops` or `nonfinite_drops` is incremented and `false` is
//! returned. The correction then vanishes for that (cell, direction) and the
//! Riemann flux is unchanged, so the scheme stays conservative.
namespace SotonAFDTotalFlux
{
using Real = amrex::Real;

//! Vector-potential sector state at a point: U_A = (A_x, A_y, A_z, Psi).
struct SotonAFDVecPotState
{
    Real A[3];
    Real Psi;
};

//! Cell-centred magnetic field at a point: the undensitised Eulerian B^i
//! (GRHydro `Bvec`) stored by GRMHDRHS.cpp pass 1.
struct SotonAFDBField
{
    Real B[3];
};

//! Per-step drop counters.  The driver allocates one of
//! these in memory the kernel can reach (device memory under a GPU build),
//! zeroes it at the start of each RHS evaluation and reads it back afterwards.
//! A silently non-zero drop rate is how an order-reduction bug hides, so it
//! must be visible; it is reported, never asserted.
struct SotonAFDDropCounters
{
    unsigned long long lu_drops;        //!< LU rejected
    unsigned long long nonfinite_drops; //!< non-finite G
};

//! Device-safe increment.  `amrex::Gpu::Atomic::Add` is used whenever AMReX is
//! configured with GPU support (it is correct on the host side too); the plain
//! increment is the CPU-only / stand-alone-test path, where the header
//! AMReX_GpuAtomic.H is not available.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
soton_afd_bump(unsigned long long *counter)
{
    if (counter == nullptr)
        return;
#if defined(AMREX_USE_GPU)
    amrex::Gpu::Atomic::Add(counter, 1ull);
#else
    *counter += 1ull;
#endif
}

//! The directional derivatives eq. (14) needs at one cell centre, all taken
//! along the swept direction `i`.
struct SotonAFDDerivatives
{
    //! d_i U_H, from `weno_recon_o5`'s `dq0` byproduct on the conserved
    //! stencil, the same interpolant, per paper Sec. V step 3, not a
    //! separate finite difference.
    Real dU_H[5];
    //! d_i U_A = d_i (A_x, A_y, A_z, Psi), same kernel.
    Real dU_A[4];
    //! d_i B, obtained by applying the frozen-weight discrete curl to d_i A
    //! (see the header note).  Not a difference of the stored B field.
    Real dB[3];
    //! d_i g_m, m = 0..9 = (alpha, beta^x, beta^y, beta^z,
    //!                      gxx, gxy, gxz, gyy, gyz, gzz).
    Real dg[10];
};

//! Assemble `G[9]` from pre-computed Jacobian blocks.  Returns false and sets
//! `G` to exactly zero when the correction must be dropped (LU rejected or non-finite G).
AMREX_GPU_DEVICE AMREX_FORCE_INLINE bool
soton_afd_total_flux_derivative(
    const SotonAFDJacobian::SotonAFDJacobianBlocks &blocks,
    const SotonAFDDerivatives &d, Real G[9], SotonAFDDropCounters *counters)
{
    for (int r = 0; r < 9; ++r)
        G[r] = 0.0;

    // ---- the LU of M was rejected -> drop, do not use the blocks.
    if (!blocks.lu_accepted)
    {
        soton_afd_bump(counters == nullptr ? nullptr : &counters->lu_drops);
        return false;
    }

    // ---- hydro rows 0-4 --------------------------------------------------
    for (int r = 0; r < 5; ++r)
    {
        Real s = 0.0;
        for (int c = 0; c < 5; ++c) // block (1)
            s += blocks.HH[r][c] * d.dU_H[c];
        for (int i = 0; i < 3; ++i) // block (2), via the contraction identity
            s += blocks.dFH_dB[r][i] * d.dB[i];
        for (int m = 0; m < 10; ++m) // geometry term
            s += blocks.C[r][m] * d.dg[m];
        G[r] = s;
    }

    // ---- gauge rows 5-8 --------------------------------------------------
    // Block (3) `AH` is analytically zero, but it is
    // contracted here rather than skipped: the code must not silently assume
    // what test_afd_jacobian.cpp's block (3) check is there to verify.  Its cost is 20 fmas.
    for (int r = 0; r < 4; ++r)
    {
        Real s = 0.0;
        for (int c = 0; c < 4; ++c) // block (4)
            s += blocks.AA[r][c] * d.dU_A[c];
        for (int c = 0; c < 5; ++c) // block (3), == 0
            s += blocks.AH[r][c] * d.dU_H[c];
        for (int m = 0; m < 10; ++m) // gauge geometry rows of C
            s += blocks.C[5 + r][m] * d.dg[m];
        G[5 + r] = s;
    }

    // ---- finiteness, in every build type -----------------------------------
    // AMREX_ASSERT covers the blocks in debug builds only; this is the
    // release-build branch, and it degrades
    // rather than aborting.
    bool finite = true;
    for (int r = 0; r < 9; ++r)
        if (!std::isfinite(G[r]))
            finite = false;
    if (!finite)
    {
        for (int r = 0; r < 9; ++r)
            G[r] = 0.0;
        soton_afd_bump(counters == nullptr ? nullptr : &counters->nonfinite_drops);
        return false;
    }
    return true;
}

//! Convenience overload: build the blocks from the local state first.
//! `Avec`/`Psi` are needed only for rows 5-8 of the geometry term `C`, which
//! `soton_afd_jacobian_blocks` cannot fill (it does not take U_A).
AMREX_GPU_DEVICE AMREX_FORCE_INLINE bool
soton_afd_total_flux_derivative(const GRMHDPrimState &prim,
                                const GRMHDConsState &cons,
                                const GRMetricState &metric,
                                const SotonAFDVecPotState &upot, int direction,
                                Real gamma, const SotonAFDDerivatives &d,
                                Real G[9], SotonAFDDropCounters *counters)
{
    SotonAFDJacobian::SotonAFDJacobianBlocks blocks =
        SotonAFDJacobian::soton_afd_jacobian_blocks(prim, cons, metric,
                                                    direction, gamma);
    SotonAFDJacobian::soton_afd_gauge_geometry_rows(metric, direction, upot.A,
                                                    upot.Psi, blocks);
    return soton_afd_total_flux_derivative(blocks, d, G, counters);
}

} // namespace SotonAFDTotalFlux

#endif /* SOTONAFDTOTALFLUX_HPP_ */

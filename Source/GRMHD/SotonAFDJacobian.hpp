/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef SOTONAFDJACOBIAN_HPP_
#define SOTONAFDJACOBIAN_HPP_

#include "GRMHDExternal.hpp" // GRMHDPrimState, GRMHDConsState, GRMetricState
#include <AMReX_BLassert.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>
#include <cmath>

//! The coupled AFD Jacobian A = dF/dU over the evolved state
//! U = (D, S_x, S_y, S_z, tau | A_x, A_y, A_z, Psi), gamma-law EOS, no Y_e.
//!
//!         [ dF_H/dU_H   dF_H/dU_A ]     [ HH (5x5)     HA(m,j) (banded) ]
//!   A  =  [                       ]  =  [                              ]
//!         [ dF_A/dU_H   dF_A/dU_A ]     [ AH (4x5) = 0  AA (4x4)        ]
//!
//! There is no 9x9 array: block (2), HA, maps A_k at several cells to F_H at
//! one cell, so it is a banded stencil operator.
//!
//! Block (2) is linearised: dB/dA is taken with the nonlinear WENO weights
//! held fixed, so the dw_m/dA_k terms are omitted. With that choice
//!
//!     sum_{m,j} HA(m,j) d_i A[m,j]  ==  dFH_dB . d_i B
//!
//! is exact, and one local 5x3 contraction replaces the sum over the banded
//! matrices. Tests/GRMHD/test_afd_jacobian.cpp measures the size of
//! the omitted terms.
//!
//! Curl stencil weights w_m: the smooth limit of AFDAO5::afd_deriv_o5, the
//! operator ComputeBFromA::curl applies. It combines three AO(5,3) stages,
//! with linear-optimal weights
//!
//!   face value qR : a  = ( 3, -20, 90, 60, -5 ) / 128
//!   weno_bz_o5 d1 : b1 = ( 0, 1/24, -9/8, 9/8, -1/24 )
//!   weno_bz_o5 d3 : b3 = ( 0, -1, 3, -3, 1 )
//!   dq0           : g  = ( 1/12, -2/3, 0, 2/3, -1/12 )
//!
//! where b1 and b3 act on the dq0 array, so that
//!
//!   w_n = (a_n - a_{n+1})
//!       + c0 * ((b1*g)_n - (b1*g)_{n+1})
//!       + c1 * ((b3*g)_n - (b3*g)_{n+1}),      c0 = -1/24, c1 = 7/5760,
//!
//! `*` being discrete convolution. The table spans m = -5..+4 and satisfies
//! sum_m w_m = 0 and sum_m m w_m = 1 exactly (checked at compile time below).
//! w[-5] is zero in the smooth limit, although weno_bz_o5 reads that point.
//!
//! sqrt(gamma) in the curl: B^i = eps^{ijk} d_j A_k / sqrt(g), and
//! ComputeBFromA::curl applies the 1/sqrt(g) factor. `soton_afd_block_HA`
//! and SotonAFDFluid.hpp's `curl_of_dA` follow
//! `soton_afd_curl_includes_inv_sqrtg`, which is false, so on a curved metric
//! they differ from ComputeBFromA::curl by that factor. The AFD sweep does
//! not use them; it differentiates the stored B, which has the factor.
//!
//! A rejected LU is returned as `lu_accepted = false`, not asserted: a
//! degenerate state can occur in a run, and the caller then drops the
//! correction. AMREX_ASSERT is used only for programming errors.

//! Suppress "unused variable" in the generated per-direction branches without
//! depending on <AMReX_Extension.H> (keeps this header usable by the
//! stand-alone test build).
#define SOTON_AFD_TOUCH(x) static_cast<void>(x)

namespace SotonAFDJacobian
{
using Real = amrex::Real;

//! See the header comment.  Index 0..9 <-> offset m = -5..+4.
//! Linear-optimal stencil weights of the curl derivative, offsets
//! `curl_stencil_lo_offset .. curl_stencil_hi_offset`, indexed
//! `curl_stencil_w[m - curl_stencil_lo_offset]`.
inline constexpr int curl_stencil_lo_offset = -AFDAO5::afd_deriv_reach_lo;
inline constexpr int curl_stencil_hi_offset = AFDAO5::afd_deriv_reach_hi;
inline constexpr int curl_stencil_n =
    curl_stencil_hi_offset - curl_stencil_lo_offset + 1;

inline constexpr Real curl_stencil_w[curl_stencil_n] = {
    0.0,                 // m = -5  (read by weno_bz_o5, but cancels exactly)
    17.0 / 69120.0,      // m = -4
    -43.0 / 1440.0,      // m = -3
    7733.0 / 34560.0,    // m = -2
    -16057.0 / 17280.0,  // m = -1
    15.0 / 64.0,         // m =  0
    4991.0 / 8640.0,     // m = +1
    -2873.0 / 34560.0,   // m = +2
    37.0 / 5760.0,       // m = +3
    -17.0 / 69120.0};    // m = +4

constexpr Real curl_w_sum_0 = []
{
    Real s = 0.0;
    for (int i = 0; i < curl_stencil_n; ++i)
        s += curl_stencil_w[i];
    return s;
}();
constexpr Real curl_w_sum_1 = []
{
    Real s = 0.0;
    for (int i = 0; i < curl_stencil_n; ++i)
        s += (i + curl_stencil_lo_offset) * curl_stencil_w[i];
    return s;
}();
static_assert(curl_w_sum_0 < 1.0e-15 && curl_w_sum_0 > -1.0e-15,
              "curl stencil weights must sum to zero");
static_assert(curl_w_sum_1 - 1.0 < 1.0e-15 && curl_w_sum_1 - 1.0 > -1.0e-15,
              "curl stencil must be consistent: sum_m m w_m = 1");

//! See "sqrt(gamma) CONVENTION" above.  false == flat Levi-Civita symbol,
//! without the 1/sqrt(gamma) factor that ComputeBFromA::curl applies.
inline constexpr bool soton_afd_curl_includes_inv_sqrtg = false;

//! LU-rejection drop counter.
//! Incremented whenever the 5x5 LU of M is rejected and the eq. (14)
//! correction is therefore dropped for that (cell, direction).  A silently
//! non-zero drop rate is how an order-reduction bug hides, so it must be
//! visible in the per-step report.
//!
//! Host side only: a function-local static cannot live
//! in device code, and AMReX_GpuAtomic.H is not available in the stand-alone
//! test build of this file.  Host builds count correctly.  The device-side
//! counters and the per-step report live in the RHS driver (GRMHDRHS.cpp,
//! via SotonAFDTotalFlux::SotonAFDDropCounters), together with the
//! non-finite-G drop count, which belongs with the assembly of G.
inline unsigned long long &soton_afd_jacobian_lu_drops()
{
    static unsigned long long counter = 0;
    return counter;
}

//! Flat Levi-Civita symbol eps^{ijk}.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE Real levi_civita(int i, int j, int k)
{
    if (i == j || j == k || i == k)
        return 0.0;
    // even permutations of (0,1,2)
    if ((i == 0 && j == 1 && k == 2) || (i == 1 && j == 2 && k == 0) ||
        (i == 2 && j == 0 && k == 1))
        return 1.0;
    return -1.0;
}

AMREX_GPU_DEVICE AMREX_FORCE_INLINE Real metric_det(const GRMetricState &g)
{
    return g.gxx * (g.gyy * g.gzz - g.gyz * g.gyz) -
           g.gxy * (g.gxy * g.gzz - g.gyz * g.gxz) +
           g.gxz * (g.gxy * g.gyz - g.gyy * g.gxz);
}

//! The four blocks of A = dF/dU plus the additive geometry term.
//! Block (2) is represented by its local factor `dFH_dB` only; the banded
//! per-offset matrices are produced on demand by soton_afd_block_HA().
struct SotonAFDJacobianBlocks
{
    Real HH[5][5];     //!< block (1) dF_H/dU_H = N M^{-1}, local
    Real AH[4][5];     //!< block (3) dF_A/dU_H, local, analytically zero
    Real AA[4][4];     //!< block (4) dF_A/dU_A, local, exact closed form
    Real dFH_dB[5][3]; //!< local factor of block (2)
    //! Geometry term C_m = dF^dir/dg_m|_U.  Metric index order
    //! 0..9 = (alpha, betax, betay, betaz, gxx, gxy, gxz, gyy, gyz, gzz).
    //! ROWS 0-4 (hydro) are filled here.  ROWS 5-8 (the gauge rows A_x, A_y,
    //! A_z, Psi) depend on U_A, which is not an argument of
    //! soton_afd_jacobian_blocks(); they are zero-initialised here and are
    //! filled by soton_afd_gauge_geometry_rows(), which takes (A, Psi).
    Real C[9][10];
    //! Was the 5x5 LU of M accepted?  Consumers must drop the
    //! eq. (14) correction for this (cell, direction) when false.  Not an
    //! assert; a degenerate state is physically reachable.
    bool lu_accepted;
    //! Auxiliary: M and N, kept for eigen-analysis and for the tests.
    Real M[5][5];
    Real N[5][5];
};

//! -------------------------------------------------------------------------
//! 5x5 LU with partial pivoting and a condition floor (LU acceptance).
//! Solves A x = b for `nrhs` right-hand sides.  Returns false (and leaves the
//! solutions untouched) when the pivot magnitudes fall below the floor.
//! -------------------------------------------------------------------------
AMREX_GPU_DEVICE AMREX_FORCE_INLINE bool
lu_solve5(const Real Ain[5][5], Real x[5][5], const Real b[5][5], int nrhs)
{
    Real a[5][5];
    Real amax = 0.0;
    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 5; ++j)
        {
            a[i][j] = Ain[i][j];
            const Real m = std::fabs(a[i][j]);
            if (!(m == m) || m > 1.0e300)
                return false; // NaN/Inf in M: reject rather than propagate
            if (m > amax)
                amax = m;
        }
    if (!(amax > 0.0))
        return false;

    int piv[5] = {0, 1, 2, 3, 4};
    const Real floor_tol = 1.0e-12 * amax;
    for (int k = 0; k < 5; ++k)
    {
        int p       = k;
        Real pmaxv = std::fabs(a[k][k]);
        for (int i = k + 1; i < 5; ++i)
        {
            const Real m = std::fabs(a[i][k]);
            if (m > pmaxv)
            {
                pmaxv = m;
                p     = i;
            }
        }
        if (pmaxv < floor_tol)
            return false; // reject: the caller drops the correction
        if (p != k)
        {
            for (int j = 0; j < 5; ++j)
            {
                const Real t = a[k][j];
                a[k][j]      = a[p][j];
                a[p][j]      = t;
            }
            const int t = piv[k];
            piv[k]      = piv[p];
            piv[p]      = t;
        }
        for (int i = k + 1; i < 5; ++i)
        {
            a[i][k] /= a[k][k];
            for (int j = k + 1; j < 5; ++j)
                a[i][j] -= a[i][k] * a[k][j];
        }
    }

    for (int r = 0; r < nrhs; ++r)
    {
        Real y[5];
        for (int i = 0; i < 5; ++i)
        {
            Real s = b[r][piv[i]];
            for (int j = 0; j < i; ++j)
                s -= a[i][j] * y[j];
            y[i] = s;
        }
        for (int i = 4; i >= 0; --i)
        {
            Real s = y[i];
            for (int j = i + 1; j < 5; ++j)
                s -= a[i][j] * x[r][j];
            x[r][i] = s / a[i][i];
        }
    }
    return true;
}

// ==== the SymPy-derived local partials ====
#include "SotonAFDJacobian_generated.inc"

//! -------------------------------------------------------------------------
//! Entry point 1: the materialised local blocks (1), (3), (4), the local
//! factor dFH_dB of block (2), and the hydro rows of the geometry term C.
//!
//! `cons` is accepted for interface symmetry with the rest of the GRMHD
//! kernels and for the admissibility checks; the Jacobian itself is a
//! function of (prim, metric, direction, gamma) only, because U_H is a
//! function of those.
//! -------------------------------------------------------------------------
AMREX_GPU_DEVICE AMREX_FORCE_INLINE SotonAFDJacobianBlocks
soton_afd_jacobian_blocks(const GRMHDPrimState &prim, const GRMHDConsState &cons,
                          const GRMetricState &metric, int direction, Real gamma)
{
    SOTON_AFD_TOUCH(cons);
    const Real det   = metric_det(metric);
    const Real sqrtg = std::sqrt(det);

    // ---- input admissibility (debug-only invariants) ---------------------
    AMREX_ASSERT(direction >= 0 && direction < 3);
    AMREX_ASSERT(gamma > 1.0);
    AMREX_ASSERT(det > 0.0);
    AMREX_ASSERT(sqrtg > 0.0);
    AMREX_ASSERT(metric.alpha > 0.0);
    AMREX_ASSERT(prim.rho > 0.0);

    SotonAFDJacobianBlocks out{};
    for (int r = 0; r < 9; ++r)
        for (int c = 0; c < 10; ++c)
            out.C[r][c] = 0.0;

    // ---- blocks (1) and (2)-local, and the hydro rows of C ---------------
    Real M[5][5], N[5][5], dUdB[5][3], dFdB[5][3], dUdg[5][10], dFdg[5][10];
    soton_afd_hydro_partials(prim, metric, direction, gamma, M, N, dUdB, dFdB,
                             dUdg, dFdg);
    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 5; ++j)
        {
            out.M[i][j] = M[i][j];
            out.N[i][j] = N[i][j];
        }

    // HH = N M^{-1}  <=>  M^T HH[r]^T = N[r]^T for each row r.
    Real Mt[5][5];
    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 5; ++j)
            Mt[i][j] = M[j][i];

    out.lu_accepted = lu_solve5(Mt, out.HH, N, 5);

    if (out.lu_accepted)
    {
        // Block (2) local factor: dFH_dB = dF_H/dB|_P - (N M^{-1})(dU_H/dB|_P).
        // The second term is essential: at fixed U_H, changing B changes P.
        for (int r = 0; r < 5; ++r)
            for (int i = 0; i < 3; ++i)
            {
                Real s = dFdB[r][i];
                for (int q = 0; q < 5; ++q)
                    s -= out.HH[r][q] * dUdB[q][i];
                out.dFH_dB[r][i] = s;
            }
        // Geometry term, hydro rows:
        //   dF/dg_m|_U = dF/dg_m|_P - (N M^{-1}) (dU/dg_m|_P),
        // with d sqrt(g)/d gamma_ij retained (it does not cancel here).
        for (int r = 0; r < 5; ++r)
            for (int m = 0; m < 10; ++m)
            {
                Real s = dFdg[r][m];
                for (int q = 0; q < 5; ++q)
                    s -= out.HH[r][q] * dUdg[q][m];
                out.C[r][m] = s;
            }
    }
    else
    {
        // LU rejected: bump the drop counter, then leave HH, dFH_dB and
        // the hydro C rows at zero so
        // that a caller which ignores `lu_accepted` still produces G = 0
        // (the drop policy) rather than garbage.
#if !defined(__CUDA_ARCH__) && !defined(__HIP_DEVICE_COMPILE__)
        ++soton_afd_jacobian_lu_drops();
#endif
        for (int r = 0; r < 5; ++r)
        {
            for (int j = 0; j < 5; ++j)
                out.HH[r][j] = 0.0;
            for (int i = 0; i < 3; ++i)
                out.dFH_dB[r][i] = 0.0;
        }
    }

    // ---- block (3): dF_A/dU_H, analytically zero ------------
    // The four gauge flux rows contain only geometry and members of U_A;
    // no rho, v^i, p, eps, D, S_i or tau appears anywhere in them, so this
    // block vanishes exactly, for every direction.
    // This is a property of the flux, not of
    // the physics.  The A_i equation's SOURCE -E_i = (v x B)_i depends
    // strongly on the hydro velocity, so dS_A/dU_H != 0.  "The magnetic
    // sector does not feel the fluid" would be false.
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 5; ++c)
            out.AH[r][c] = 0.0;

    // ---- block (4): dF_A/dU_A, exact closed form ------------
    // Taken from the same SymPy derivation as the gauge geometry rows, so it
    // cannot drift from the flux definition it is supposed to differentiate.
    {
        const Real A_dummy[3] = {0.0, 0.0, 0.0};
        Real dFAdg[4][10];
        soton_afd_gauge_partials(metric, direction, A_dummy, 0.0, dFAdg, out.AA);
    }

    // ---- every materialised entry is finite --------------------------------
#ifdef AMREX_DEBUG
    for (int r = 0; r < 5; ++r)
    {
        for (int c = 0; c < 5; ++c)
            AMREX_ASSERT(std::isfinite(out.HH[r][c]));
        for (int c = 0; c < 3; ++c)
            AMREX_ASSERT(std::isfinite(out.dFH_dB[r][c]));
    }
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c)
            AMREX_ASSERT(std::isfinite(out.AA[r][c]));
    for (int r = 0; r < 9; ++r)
        for (int c = 0; c < 10; ++c)
            AMREX_ASSERT(std::isfinite(out.C[r][c]));
    // ---- block (3) is exactly zero as written ------------------------------
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 5; ++c)
            AMREX_ASSERT(out.AH[r][c] == 0.0);
#endif
    return out;
}

//! -------------------------------------------------------------------------
//! Fills rows 5-8 (A_x, A_y, A_z, Psi) of the geometry term C, which need
//! U_A and therefore cannot be produced by soton_afd_jacobian_blocks().
//! No N M^{-1} correction appears: F_A does not depend on the hydro sector
//! (block (3) is zero), so dF_A/dg|_U == dF_A/dg|_P.
//! -------------------------------------------------------------------------
AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
soton_afd_gauge_geometry_rows(const GRMetricState &metric, int direction,
                              const Real A[3], Real Psi,
                              SotonAFDJacobianBlocks &blocks)
{
    AMREX_ASSERT(direction >= 0 && direction < 3);
    AMREX_ASSERT(metric.alpha > 0.0);
    AMREX_ASSERT(metric_det(metric) > 0.0);
    Real dFAdg[4][10];
    Real dFAdUA[4][4];
    soton_afd_gauge_partials(metric, direction, A, Psi, dFAdg, dFAdUA);
    for (int r = 0; r < 4; ++r)
        for (int m = 0; m < 10; ++m)
        {
            blocks.C[5 + r][m] = dFAdg[r][m];
            AMREX_ASSERT(std::isfinite(blocks.C[5 + r][m])); // finite entry
        }
}

//! -------------------------------------------------------------------------
//! The explicit per-offset matrix of the banded block (2):
//!
//!   HA(m,j)[row][k] = sum_i dFH_dB[row][i] * eps^{ijk} * w_m
//!                          / ( [sqrt(g)] * dx_j )
//!
//! `m` in [curl_stencil_lo_offset..curl_stencil_hi_offset] is the stencil
//! offset along curl direction `j` in {0,1,2}: 10 offsets x 3 directions, 30
//! matrices per cell per sweep. The Psi column (k = 3) and the terms with
//! j == k are zero.
//!
//! The sweep does not call this; it contracts dFH_dB with d_i B instead. The
//! function is used to test that contraction.
//! -------------------------------------------------------------------------
AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
soton_afd_block_HA(int m, int j, const SotonAFDJacobianBlocks &blocks,
                   const GRMetricState &metric, Real dx_j, Real HA_out[5][4])
{
    AMREX_ASSERT(m >= curl_stencil_lo_offset && m <= curl_stencil_hi_offset);
    AMREX_ASSERT(j >= 0 && j < 3);
    AMREX_ASSERT(dx_j > 0.0); // admissibility
    const Real det = metric_det(metric);
    AMREX_ASSERT(det > 0.0);  // admissibility
    AMREX_ASSERT(metric.alpha > 0.0);

    const Real sqrtg = std::sqrt(det);
    const Real w_m   = curl_stencil_w[m - curl_stencil_lo_offset];
    const Real scale =
        soton_afd_curl_includes_inv_sqrtg ? w_m / (sqrtg * dx_j) : w_m / dx_j;

    for (int row = 0; row < 5; ++row)
    {
        HA_out[row][3] = 0.0; // Psi column: Psi enters B nowhere
        for (int k = 0; k < 3; ++k)
        {
            Real s = 0.0;
            for (int i = 0; i < 3; ++i)
                s += blocks.dFH_dB[row][i] * levi_civita(i, j, k);
            HA_out[row][k] = s * scale;
        }
    }

#ifdef AMREX_DEBUG
    for (int row = 0; row < 5; ++row)
    {
        AMREX_ASSERT(HA_out[row][3] == 0.0);    // Psi column is zero
        AMREX_ASSERT(HA_out[row][j] == 0.0);    // eps^{ijk}, j == k, is zero
        for (int k = 0; k < 4; ++k)
            AMREX_ASSERT(std::isfinite(HA_out[row][k])); // finite entry
    }
#endif
}

} // namespace SotonAFDJacobian

// The convenience macro is an implementation detail of the generated code
// above; do not leak it into translation units that include this header.
#undef SOTON_AFD_TOUCH

#endif /* SOTONAFDJACOBIAN_HPP_ */

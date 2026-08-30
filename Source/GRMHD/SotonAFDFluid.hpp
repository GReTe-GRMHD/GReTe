/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef SOTONAFDFLUID_HPP_
#define SOTONAFDFLUID_HPP_

#include "AFDAO5.hpp"
#include "GRMHDExternal.hpp" // GRMHDPrimState/ConsState/GRMetricState + GRMHD_HLLE
#include "SotonAFDFaceGeometry.hpp"
#include "SotonAFDJacobian.hpp"
#include "SotonAFDTotalFlux.hpp"
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

//! The AFD-WENO(5,3) dimension-by-dimension sweep for the fluid conserved
//! variables (dens, scon_{x,y,z}, tau). The legacy alternative is
//! `GRMHDSweepDirection::add_flux_divergence` (GRMHDFluxes.hpp), selected by
//! grmhd.use_soton_afd = 0.
//!
//! Steps:
//!   1. Gather the stencil along `direction`.
//!   2. `weno_recon_o5` on each primitive gives the face states: `qR` of cell
//!      i-1 with `qL` of cell i at i-1/2, `qR` of cell i with `qL` of cell
//!      i+1 at i+1/2.
//!   3. Each face gets its own metric, from `SotonAFDFaceGeometry::face_metric`.
//!   4. `GRMHD_HLLE` at each face (densitized by sqrt(g_face)).
//!   5. `G = A d_i U + C_m d_i g_m` at the cell centres c-2..c+2
//!      (SotonAFDTotalFlux.hpp).
//!   6. `weno_bz_o5` for the derivatives of G at each face: `corr_pos` from
//!      G[c-1..c+2], `corr_neg` from G[c-2..c+1].
//!   7. corr = -dx^2/24 * d1(G) + 7 dx^4/5760 * d3(G)
//!      (`AFDAO5::correction_c0`, `correction_c1`).
//!   8. ADD `corr` to the Riemann flux before taking -(F_hi - F_lo)/dx.  That
//!      ordering is what keeps eq. (14) in conservation form: whatever the
//!      correction is, the same face value is added on the high side of cell c
//!      and subtracted on the low side of cell c+1, so the update telescopes.
//!
//! DELIBERATE DEVIATION FROM PAPER Sec. V STEP 3, BY NAME.  Sec. V step 3
//! interpolates the conserved state to the faces and recovers primitives there
//! with a con2prim.  This implementation instead interpolates the primitives
//! to the faces (plan sec. 4 option (i), and the ruling recorded for this
//! task).  Reason: GReTe's con2prim is RePrimAnd and host-only, while this
//! sweep is a device kernel; a face con2prim would need a new device gamma-law
//! inversion.  Option (ii), interpolate U and invert on the face, is a
//! self-contained later upgrade and is the fully faithful choice.
//! The eq. (14) CORRECTION is unaffected by this: it depends only on `A` and
//! `d_i U` at cell CENTRES, and
//!
//!   `d_i U_H` here comes from the conserved stencil, through the `dq0`
//!   byproduct of the same `weno_recon_o5` interpolant, exactly paper
//!   Sec. V step 3, not a separate finite difference.
//!
//! Difference from Balsara (2024), Sec. V step 3: the paper interpolates the
//! conserved state to the faces and inverts it there; this sweep interpolates
//! the primitives. The eq. (14) correction is not affected, since it uses
//! only cell-centre quantities. Its `d_i U_H` comes from the conserved
//! stencil through `weno_recon_o5`'s `dq0`, as in the paper.
//!
//! `d_i B` is obtained by applying the FROZEN-WEIGHT discrete curl to `d_i A`,
//! never by differencing the stored B field; see SotonAFDTotalFlux.hpp.
//! This is what makes the plan sec. 5.4.2 contraction identity exact.
//!
//! If the LU is rejected or G is not finite at a cell, G is set to zero at
//! that cell only. G depends only on the cell and the direction, so the two
//! cells sharing a face compute bit-for-bit the same flux.
//!
//! Stencil WIDTH.  9 cells along `direction` for the conserved state and the
//! metric: the correction needs `G` at c-2..c+2, and `G` at each of those
//! needs its own 5-point `weno_recon_o5` stencil for `d_i U`.  Primitives are
//! read over c-3..c+3 (the two neighbours' face reconstructions).  The VECTOR
//! POTENTIAL is the widest: `d_i B` applies the curl stencil to `d_i A`
//! (itself a +-2 stencil along the swept direction) at every slot (+-2).
//! The curl stencil is SotonAFDJacobian::curl_stencil_{lo,hi}_offset, i.e.
//! -5..+4 since ComputeBFromA::curl moved to AFDAO5::afd_deriv_o5 (it was
//! +-2 with weno_deriv_o5).  So along the swept direction the potential is
//! read over c-9..c+8, and -5..+4 transversely.  A driver with fewer than 9
//! ghost cells must widen them or restrict the box this sweep is applied
//! over.
//! ===========================================================================
namespace SotonAFDFluid
{
using Real = amrex::Real;
using SotonAFDTotalFlux::SotonAFDDerivatives;
using SotonAFDTotalFlux::SotonAFDDropCounters;
using SotonAFDTotalFlux::SotonAFDVecPotState;

//! Number of primitive components in GRMHDPrimState
//! (rho, press, eps, vel{x,y,z}, B{x,y,z}).
inline constexpr int n_prim = 9;
//! Number of metric components in GRMetricState
//! (alpha, beta{x,y,z}, gxx, gxy, gxz, gyy, gyz, gzz), the index order of
//! the geometry term `C_m`.
inline constexpr int n_metric = 10;

//! `d_i B` at one cell, by applying the frozen-weight discrete curl to
//! `d_i A`.
//!
//! `dA[j][k]` holds `d_i A_k` at the cell offset `m` along direction `j`,
//! indexed `dA[j][k][m + 2]`. The weights (`curl_stencil_w`) and the
//! sqrt(gamma) convention (`soton_afd_curl_includes_inv_sqrtg`) are those of
//! `soton_afd_block_HA`.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
curl_of_dA(const Real dA[3][3][SotonAFDJacobian::curl_stencil_n],
          const Real dx[3], Real sqrtg, Real dB[3])
{
    Real dcurl[3][3]; // dcurl[j][k] = d_j (d_i A_k)
    for (int j = 0; j < 3; ++j)
        for (int k = 0; k < 3; ++k)
        {
            Real s = 0.0;
            for (int m = 0; m < SotonAFDJacobian::curl_stencil_n; ++m)
                s += SotonAFDJacobian::curl_stencil_w[m] * dA[j][k][m];
            dcurl[j][k] = s / dx[j];
        }

    for (int a = 0; a < 3; ++a)
    {
        Real s = 0.0;
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k)
                s += SotonAFDJacobian::levi_civita(a, j, k) * dcurl[j][k];
        dB[a] = SotonAFDJacobian::soton_afd_curl_includes_inv_sqrtg ? s / sqrtg
                                                                    : s;
    }
}

//! Adds `-(F_num_{i+1/2} - F_num_{i-1/2})/dx` to `rhs_out` for one cell and
//! one direction; call once per direction per RK stage and accumulate.
//!
//! Accessors (small device-callable lambdas supplied by the driver):
//!   `prim_at(off)`   -> GRMHDPrimState  at `off` cells along `direction`,
//!                       off in [-3, 3]
//!   `cons_at(off)`   -> GRMHDConsState  (the evolved, densitized state),
//!                       off in [-4, 4]
//!   `pot_at(off, j, off_j)` -> SotonAFDVecPotState at `off` cells along
//!                       `direction` AND `off_j` cells along direction `j`;
//!                       off in [-4, 4], off_j in [-2, 2].  The transverse
//!                       offsets are unavoidable: `d_i B` is a curl, so it
//!                       reads A off the sweep line.  Note that when
//!                       `j == direction` the two offsets ADD, so the vector
//!                       potential is read out to +-6 cells ALONG the swept
//!                       direction: `d_i B` then contains a second derivative
//!                       along that direction (offset +-2 of the curl stencil
//!                       on top of the +-2 of the d_i stencil, at slot +-2).
//!   `metric_at(off)` -> GRMetricState, cell-centred, off in [-4, 4]
//!
//! `dx[3]` is the full cell spacing vector (all three are needed: the curl in
//! `d_i B` differentiates along every direction, not just the swept one).
//! `counters` may be null; when non-null it receives the correction-drop
//! counts.
template <class PrimAccessor, class ConsAccessor, class PotAccessor,
          class MetricAccessor>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
add_flux_divergence(int direction, const Real dx[3], PrimAccessor prim_at,
                    ConsAccessor cons_at, PotAccessor pot_at,
                    MetricAccessor metric_at, Real adiabatic_gamma,
                    Real rhs_out[5], SotonAFDDropCounters *counters)
{
    AMREX_ASSERT(direction >= 0 && direction < 3); // admissibility
    AMREX_ASSERT(dx[0] > 0.0 && dx[1] > 0.0 && dx[2] > 0.0);
    AMREX_ASSERT(adiabatic_gamma > 1.0);
    const Real h = dx[direction];

    // =====================================================================
    // Steps 1-2: face states from interpolated primitives.
    // Three reconstruction groups, centred on cells c-1, c and c+1.  Cell c's
    // group is used for both of its faces (its qL on the low face, its qR on
    // the high face), so a face's two states always come from the two cells
    // that own it, never from one cell's stencil evaluated twice.
    // =====================================================================
    Real qL[3][n_prim]; // [group 0,1,2 <-> cell c-1, c, c+1][component]
    Real qR[3][n_prim];
    for (int grp = 0; grp < 3; ++grp)
    {
        const int base = grp - 1; // cell c-1, c, c+1
        Real stencil[n_prim][5];
        for (int t = -2; t <= 2; ++t)
        {
            const GRMHDPrimState p    = prim_at(base + t);
            const Real *const as_array = reinterpret_cast<const Real *>(&p);
            for (int comp = 0; comp < n_prim; ++comp)
                stencil[comp][t + 2] = as_array[comp];
        }
        for (int comp = 0; comp < n_prim; ++comp)
        {
            Real dq0_unused = 0.0;
            AFDAO5::weno_recon_o5(&stencil[comp][2], h, &qL[grp][comp],
                                  &qR[grp][comp], &dq0_unused);
        }
    }

    GRMHDPrimState primL_lo{}, primR_lo{}, primL_hi{}, primR_hi{};
    {
        Real *const pLlo = reinterpret_cast<Real *>(&primL_lo);
        Real *const pRlo = reinterpret_cast<Real *>(&primR_lo);
        Real *const pLhi = reinterpret_cast<Real *>(&primL_hi);
        Real *const pRhi = reinterpret_cast<Real *>(&primR_hi);
        for (int comp = 0; comp < n_prim; ++comp)
        {
            pLlo[comp] = qR[0][comp]; // cell c-1, right edge  -> face c-1/2
            pRlo[comp] = qL[1][comp]; // cell c,   left  edge  -> face c-1/2
            pLhi[comp] = qR[1][comp]; // cell c,   right edge  -> face c+1/2
            pRhi[comp] = qL[2][comp]; // cell c+1, left  edge  -> face c+1/2
        }
    }

    // =====================================================================
    // Step 3: each face gets its own 6th-order pointwise metric. A 4-point
    // (/16) face metric would cap the assembled sweep at 4th order on a
    // curved background even though its design order is 5 (see the
    // SotonAFDFaceGeometry.hpp header). The two windows are the six cells
    // straddling each face, so along the swept direction this reads
    // metric_at(off) for off in [-3, +3], within the declared [-4,4]
    // contract.
    // =====================================================================
    const GRMetricState gm3 = metric_at(-3);
    const GRMetricState gm2 = metric_at(-2);
    const GRMetricState gm1 = metric_at(-1);
    const GRMetricState g0  = metric_at(0);
    const GRMetricState gp1 = metric_at(1);
    const GRMetricState gp2 = metric_at(2);
    const GRMetricState gp3 = metric_at(3);
    const GRMetricState g_face_lo = SotonAFDFaceGeometry::face_metric(
        gm3, gm2, gm1, g0, gp1, gp2); // face c-1/2
    const GRMetricState g_face_hi = SotonAFDFaceGeometry::face_metric(
        gm2, gm1, g0, gp1, gp2, gp3); // face c+1/2

    // =====================================================================
    // Step 4: the Riemann fluxes (already densitized by sqrt(g) inside
    // SotonHLLE::state_and_flux).
    // =====================================================================
    GRMHDConsFlux Fstar_lo{}, Fstar_hi{};
    GRMHD_HLLE(primL_lo, primR_lo, g_face_lo, direction, adiabatic_gamma,
               Fstar_lo);
    GRMHD_HLLE(primL_hi, primR_hi, g_face_hi, direction, adiabatic_gamma,
               Fstar_hi);

    // =====================================================================
    // Step 5: the G mesh at the five zone centres c-2..c+2.
    // =====================================================================
    Real Gmesh[5][5]; // [conserved row][slot index = s + 2]
    for (int s = -2; s <= 2; ++s)
    {
        SotonAFDDerivatives d{};

        // --- d_i U_H, from the conserved stencil via weno_recon_o5's dq0 ---
        {
            Real stencil[5][5];
            for (int t = -2; t <= 2; ++t)
            {
                const GRMHDConsState u    = cons_at(s + t);
                const Real *const as_array = reinterpret_cast<const Real *>(&u);
                for (int comp = 0; comp < 5; ++comp)
                    stencil[comp][t + 2] = as_array[comp];
            }
            for (int comp = 0; comp < 5; ++comp)
            {
                Real a = 0.0, b = 0.0;
                AFDAO5::weno_recon_o5(&stencil[comp][2], h, &a, &b,
                                      &d.dU_H[comp]);
            }
        }

        // --- d_i U_A, same kernel on (A_x, A_y, A_z, Psi) ------------------
        {
            Real stencil[4][5];
            for (int t = -2; t <= 2; ++t)
            {
                const SotonAFDVecPotState u = pot_at(s + t, direction, 0);
                stencil[0][t + 2]           = u.A[0];
                stencil[1][t + 2]           = u.A[1];
                stencil[2][t + 2]           = u.A[2];
                stencil[3][t + 2]           = u.Psi;
            }
            for (int comp = 0; comp < 4; ++comp)
            {
                Real a = 0.0, b = 0.0;
                AFDAO5::weno_recon_o5(&stencil[comp][2], h, &a, &b,
                                      &d.dU_A[comp]);
            }
        }

        // --- d_i B, as the frozen-weight curl of d_i A --------------------
        // [curl direction j][component k][offset m - curl_stencil_lo_offset].
        // The offset range is the curl's, which widened when
        // ComputeBFromA::curl moved to AFDAO5::afd_deriv_o5; the INNER
        // derivative stays weno_recon_o5's dq0, since that is the
        // flux-derivative field AO(5,3)'s correction series is defined on.
        Real dA[3][3][SotonAFDJacobian::curl_stencil_n];
        for (int j = 0; j < 3; ++j)
            for (int m = SotonAFDJacobian::curl_stencil_lo_offset;
                 m <= SotonAFDJacobian::curl_stencil_hi_offset; ++m)
            {
                Real stencil[3][5];
                for (int t = -2; t <= 2; ++t)
                {
                    const SotonAFDVecPotState u = pot_at(s + t, j, m);
                    for (int k = 0; k < 3; ++k)
                        stencil[k][t + 2] = u.A[k];
                }
                for (int k = 0; k < 3; ++k)
                {
                    Real a = 0.0, b = 0.0;
                    AFDAO5::weno_recon_o5(
                        &stencil[k][2], h, &a, &b,
                        &dA[j][k][m - SotonAFDJacobian::curl_stencil_lo_offset]);
                }
            }

        const GRMetricState g_slot = metric_at(s);
        const Real det_slot = SotonAFDJacobian::metric_det(g_slot);
        AMREX_ASSERT(det_slot > 0.0); // positive determinant
        curl_of_dA(dA, dx, std::sqrt(det_slot), d.dB);

        // --- d_i g_m ------------------------------------------------------
        {
            Real stencil[n_metric][5];
            for (int t = -2; t <= 2; ++t)
            {
                const GRMetricState g     = metric_at(s + t);
                const Real *const as_array = reinterpret_cast<const Real *>(&g);
                for (int comp = 0; comp < n_metric; ++comp)
                    stencil[comp][t + 2] = as_array[comp];
            }
            for (int comp = 0; comp < n_metric; ++comp)
            {
                Real a = 0.0, b = 0.0;
                AFDAO5::weno_recon_o5(&stencil[comp][2], h, &a, &b,
                                      &d.dg[comp]);
            }
        }

        // --- G at this slot (gates P2/P3 handled inside; on a drop G is
        //     exactly zero, which is the plan sec. 5.7 policy) -------------
        Real G[9];
        SotonAFDTotalFlux::soton_afd_total_flux_derivative(
            prim_at(s), cons_at(s), g_slot, pot_at(s, direction, 0), direction,
            adiabatic_gamma, d, G, counters);
        for (int row = 0; row < 5; ++row)
            Gmesh[row][s + 2] = G[row];
    }

    // =====================================================================
    // Steps 6-8: eq. (14), distinct face windows, correction added to the
    // Riemann flux before the difference.
    // =====================================================================
    const Real h2 = h * h;
    const Real h4 = h2 * h2;
    Real *const F_lo = reinterpret_cast<Real *>(&Fstar_lo);
    Real *const F_hi = reinterpret_cast<Real *>(&Fstar_hi);
    for (int row = 0; row < 5; ++row)
    {
        Real ddf_pos[2];
        Real ddf_neg[2];
        // weno_bz_o5 reads f[-1..2]; pointing it at cell c gives the window
        // G[c-1..c+2] (face c+1/2), at cell c-1 the window G[c-2..c+1]
        // (face c-1/2).  Slot index of cell c is 2, of cell c-1 is 1.
        AFDAO5::weno_bz_o5(&Gmesh[row][2], h, ddf_pos);
        AFDAO5::weno_bz_o5(&Gmesh[row][1], h, ddf_neg);

        const Real corr_pos = AFDAO5::correction_c0 * h2 * ddf_pos[0] +
                              AFDAO5::correction_c1 * h4 * ddf_pos[1];
        const Real corr_neg = AFDAO5::correction_c0 * h2 * ddf_neg[0] +
                              AFDAO5::correction_c1 * h4 * ddf_neg[1];

        const Real Fnum_hi = F_hi[row] + corr_pos;
        const Real Fnum_lo = F_lo[row] + corr_neg;
        rhs_out[row] += -(Fnum_hi - Fnum_lo) / h;
    }
}

} // namespace SotonAFDFluid

#endif /* SOTONAFDFLUID_HPP_ */

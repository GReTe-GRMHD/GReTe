/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef SOTONAFDFLUID_HPP_
#define SOTONAFDFLUID_HPP_

#include "AFDAO5.hpp"
#include "GRMHDPPLim.hpp"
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
//! task).  Reason: when this was written GReTe's con2prim was RePrimAnd and
//! host-only, while this sweep is a device kernel.  The in-house
//! Con2PrimIdealGas::recover is now AMREX_GPU_HOST_DEVICE, so option (ii),
//! interpolate U and invert on the face, is no longer blocked; it remains a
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
//! `d_i B` is the same centre derivative applied to the stored, ghost-filled
//! B field (GRMHDRHS.cpp pass 1). It equals the curl of `d_i A` to O(dx^4),
//! which is enough for the correction term.
//!
//! If the LU is rejected or G is not finite at a cell, G is set to zero at
//! that cell only. G depends only on the cell and the direction, so the two
//! cells sharing a face compute bit-for-bit the same flux.
//!
//! Ghost cells: G at c-2..c+2 needs a 5-point stencil at each point, so the
//! sweep reads c-4..c+4 (4 ghost cells); primitives are read over c-3..c+3.
//! ComputeBFromA::curl needs 5 and runs as a separate earlier pass, so the
//! driver requires max(4, 5) = 5.
namespace SotonAFDFluid
{
using Real = amrex::Real;
using SotonAFDTotalFlux::SotonAFDBField;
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
//!                       off in [-2, 2], off_j == 0, j == direction. Used
//!                       only for the gauge derivative `d_i U_A`.
//!   `bcached_at(off)` -> SotonAFDBField, the cell-centred B^i materialised by
//!                       the A->B pass and ghost-synchronised before this
//!                       sweep, at `off` cells along `direction`, off in
//!                       [-4, 4].
//!   `metric_at(off)` -> GRMetricState, cell-centred, off in [-4, 4]
//!
//! `dx[3]` is the cell spacing; only `dx[direction]` is used.
//! `counters` (may be null) receives the correction-drop counts (LU
//! rejected, non-finite G).
//! `force_minmod`: use `AFDAO5::minmod_recon_o2` (2nd-order TVD) everywhere
//! instead of `weno_recon_o5`, and skip the eq. (14) correction.
//! `pplim`: when enabled, each face's complete flux (Riemann + correction)
//! is blended towards a local Lax-Friedrichs flux just enough to keep both
//! neighbours' forward-Euler dens update >= `pplim.floor` (GRMHDPPLim.hpp,
//! after RAKI). The LF flux uses the evolved conserved state and the
//! physical flux at the two cell centres, with the light-cone speed
//! |beta^i| + alpha sqrt(gamma^ii) as the wave-speed bound. Disabled (the
//! default) leaves the result bit-for-bit unchanged. `pp_counters` may be
//! null.

//! Dispatch: MINMOD when `force`, else the AO(5,3) reconstruction. Same
//! (q, dx, qL, qR, dq0) contract for both.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
recon_dispatch(bool force, const Real *q, Real dx, Real *qL, Real *qR,
               Real *dq0)
{
    if (force)
        AFDAO5::minmod_recon_o2(q, dx, qL, qR, dq0);
    else
        AFDAO5::weno_recon_o5(q, dx, qL, qR, dq0);
}

template <class PrimAccessor, class ConsAccessor, class PotAccessor,
          class BCachedAccessor, class MetricAccessor>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
add_flux_divergence(int direction, const Real dx[3], PrimAccessor prim_at,
                    ConsAccessor cons_at, PotAccessor pot_at,
                    BCachedAccessor bcached_at, MetricAccessor metric_at,
                    Real adiabatic_gamma, bool force_minmod, Real rhs_out[5],
                    SotonAFDDropCounters *counters,
                    const GRMHDPPLim::Options &pplim = GRMHDPPLim::Options{},
                    GRMHDPPLim::Counters *pp_counters = nullptr)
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
            recon_dispatch(force_minmod, &stencil[comp][2], h, &qL[grp][comp],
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
                recon_dispatch(force_minmod, &stencil[comp][2], h, &a, &b,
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
                recon_dispatch(force_minmod, &stencil[comp][2], h, &a, &b,
                               &d.dU_A[comp]);
            }
        }

        // --- d_i B, from the already-materialised & ghost-synced cached B
        //     field, differenced with the same pointwise WENO-AO centre
        //     operator (weno_recon_o5's dq0) used for d_i U_H and d_i g.
        //     Differencing B instead of curling d_i A keeps the curl stencil
        //     (-5..+4) from composing onto this sweep's own +-2 stencils.
        //     The two agree to O(dx^4), which the eq. (14) correction
        //     (an O(dx^2)/O(dx^4) term) does not resolve.  See the header note.
        {
            Real stencil[3][5];
            for (int t = -2; t <= 2; ++t)
            {
                const SotonAFDBField b = bcached_at(s + t);
                for (int k = 0; k < 3; ++k)
                    stencil[k][t + 2] = b.B[k];
            }
            for (int k = 0; k < 3; ++k)
            {
                Real a = 0.0, bb = 0.0;
                recon_dispatch(force_minmod, &stencil[k][2], h, &a, &bb,
                               &d.dB[k]);
            }
        }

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
                recon_dispatch(force_minmod, &stencil[comp][2], h, &a, &b,
                               &d.dg[comp]);
            }
        }

        // --- G at this slot (drops handled inside; on a drop G is
        //     exactly zero) -------------
        const GRMetricState g_slot = metric_at(s);
        AMREX_ASSERT(SotonAFDJacobian::metric_det(g_slot) > 0.0); // admissibility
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
    Real Fnum_lo[5];
    Real Fnum_hi[5];
    for (int row = 0; row < 5; ++row)
    {
        Real corr_pos = 0.0;
        Real corr_neg = 0.0;
        if (!force_minmod)
        {
            Real ddf_pos[2];
            Real ddf_neg[2];
            // weno_bz_o5 reads f[-1..2]; pointing it at cell c gives the
            // window G[c-1..c+2] (face c+1/2), at cell c-1 the window
            // G[c-2..c+1] (face c-1/2).  Slot index of cell c is 2, of cell
            // c-1 is 1.
            AFDAO5::weno_bz_o5(&Gmesh[row][2], h, ddf_pos);
            AFDAO5::weno_bz_o5(&Gmesh[row][1], h, ddf_neg);

            corr_pos = AFDAO5::correction_c0 * h2 * ddf_pos[0] +
                       AFDAO5::correction_c1 * h4 * ddf_pos[1];
            corr_neg = AFDAO5::correction_c0 * h2 * ddf_neg[0] +
                       AFDAO5::correction_c1 * h4 * ddf_neg[1];
        }
        Fnum_hi[row] = F_hi[row] + corr_pos;
        Fnum_lo[row] = F_lo[row] + corr_neg;
    }

    // =====================================================================
    // Optional density positivity limiter on the complete flux, after the
    // correction (GRMHDPPLim.hpp). Face c-1/2 is (c-1, c), face c+1/2 is
    // (c, c+1); both owners of a face see identical inputs.
    // =====================================================================
    if (pplim.enabled)
    {
        const Real q = 2 * pplim.dimensions * pplim.dt / h;
        auto limit_face = [&](int left, Real high[5], bool count_limited)
        {
            Real U[2][5];
            Real H[2][5];
            Real speed = 0.0;
            for (int k = 0; k < 2; ++k)
            {
                const GRMetricState g = metric_at(left + k);
                const auto sf = SotonHLLE::state_and_flux(
                    prim_at(left + k), g, direction, adiabatic_gamma);
                const GRMHDConsState u = cons_at(left + k);
                const Real *const u_arr = reinterpret_cast<const Real *>(&u);
                for (int n = 0; n < 5; ++n)
                {
                    U[k][n] = u_arr[n];
                    H[k][n] = sf.F[n];
                }
                Real guu[3];
                SotonHLLE::inverse_diagonal(
                    g, SotonHLLE::floored_determinant(g), guu);
                const Real beta[3] = {g.betax, g.betay, g.betaz};
                const Real a = std::fabs(beta[direction]) +
                               g.alpha * std::sqrt(guu[direction]);
                speed = std::fmax(speed, a);
            }
            if (!(q * speed <= 1.0))
            {
                if (pp_counters != nullptr)
                    SotonAFDTotalFlux::soton_afd_bump(
                        &pp_counters->cfl_failures);
                return;
            }
            Real low[5];
            for (int n = 0; n < 5; ++n)
                low[n] = 0.5 * (H[0][n] + H[1][n] + speed * (U[0][n] - U[1][n]));
            const GRMHDPPLim::Result r =
                GRMHDPPLim::limit(U[0][0], U[1][0], low, high, q, pplim.floor);
            if (pp_counters == nullptr)
                return;
            if (!r.ok)
                SotonAFDTotalFlux::soton_afd_bump(&pp_counters->other_failures);
            else if (count_limited && r.theta < 1.0)
                SotonAFDTotalFlux::soton_afd_bump(&pp_counters->limited_faces);
        };
        // Count each limited face once, from its low-side owner.
        limit_face(-1, Fnum_lo, false);
        limit_face(0, Fnum_hi, true);
    }

    for (int row = 0; row < 5; ++row)
        rhs_out[row] += -(Fnum_hi[row] - Fnum_lo[row]) / h;
}

} // namespace SotonAFDFluid

#endif /* SOTONAFDFLUID_HPP_ */

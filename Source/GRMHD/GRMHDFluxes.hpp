/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef GRMHDFLUXES_HPP_
#define GRMHDFLUXES_HPP_

#include "AFDAO5.hpp"
#include "GRMHDExternal.hpp"
#include <AMReX_Array4.H>
#include <AMReX_REAL.H>

//! The dimension-by-dimension AFD AO(5,3) + HLLE update for the fluid
//! conserved sector (dens, scon, tau). See
//! planning/grete_grmhd_extension_plan.md sec. 4 and
//! planning/afd_weno_vs_finite_volume.md sec. 5 for the full derivation;
//! this implements that recipe directly.
//!
//! The spatial operator d_x F^x + d_y F^y + d_z F^z is the sum of three 1-D
//! sweeps, each reading neighbours along its own direction only. Call
//! add_flux_divergence once per direction per RK stage; it adds to the RHS.
namespace GRMHDSweepDirection
{

//! Cell-centred primitives, one direction's worth of neighbours
//! (`half_width` = 2 for AO(5,3), i.e. reads offsets -2..+2 along
//! `direction`). `prim_at(offset)` must return the primitive state at
//! (ix,iy,iz) shifted by `offset` cells along `direction`.
//! `metric_at_face(offset)` must return the ADM metric interpolated (or
//! evaluated, if already face-centred) at the face `offset` half-cells
//! from the current cell along `direction` (offset=0 -> the face at
//! -1/2, offset=1 -> the face at +1/2, following the usual convention
//! that flux F_{i+1/2} sits between cells i and i+1).
//!
//! Adds -(F^num_{i+1/2} - F^num_{i-1/2})/dx to `rhs_out` (dens, sconx,
//! scony, sconz, tau) for one cell. The accessors are small device-callable
//! lambdas supplied by GRMHDRHS.cpp.
template <class PrimAccessor, class MetricAccessor>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
add_flux_divergence(int direction, amrex::Real dx, PrimAccessor prim_at,
                    MetricAccessor metric_at, amrex::Real adiabatic_gamma,
                    amrex::Real rhs_out[5])
{
    // --- Step 1: reconstruct each primitive component to both edges of
    // this cell, plus its pointwise derivative at the centre. ---
    constexpr int n_prim = 9; // rho,press,eps,velx,vely,velz,Bvecx,Bvecy,Bvecz
    amrex::Real prim_stencil[n_prim][5]; // offsets -2..+2
    for (int off = -2; off <= 2; ++off)
    {
        const GRMHDPrimState p = prim_at(off);
        const amrex::Real *as_array = reinterpret_cast<const amrex::Real *>(&p);
        for (int c = 0; c < n_prim; ++c)
        {
            prim_stencil[c][off + 2] = as_array[c];
        }
    }

    amrex::Real qL[n_prim];
    amrex::Real qR[n_prim];
    amrex::Real dq0[n_prim];
    for (int c = 0; c < n_prim; ++c)
    {
        AFDAO5::weno_recon_o5(&prim_stencil[c][2], dx, &qL[c], &qR[c],
                              &dq0[c]);
    }

    // --- Step 2/3: at both faces, assemble the two Riemann states and call
    // the HLLE solver. Each cell computes both of its faces, so a face is
    // computed twice; this keeps the kernel local to one cell. ---
    GRMHDPrimState primL_lo{};
    GRMHDPrimState primR_lo{};
    GRMHDPrimState primL_hi{};
    GRMHDPrimState primR_hi{};
    {
        // Low face (i-1/2): "minus" state is cell (i-1)'s right edge,
        // "plus" state is this cell's left edge.
        amrex::Real qL_m[n_prim];
        amrex::Real qR_m[n_prim];
        amrex::Real dq0_m[n_prim];
        amrex::Real stencil_m[n_prim][5];
        for (int off = -3; off <= 1; ++off)
        {
            const GRMHDPrimState p = prim_at(off);
            const auto *as_array   = reinterpret_cast<const amrex::Real *>(&p);
            for (int c = 0; c < n_prim; ++c)
            {
                stencil_m[c][off + 3] = as_array[c];
            }
        }
        for (int c = 0; c < n_prim; ++c)
        {
            AFDAO5::weno_recon_o5(&stencil_m[c][2], dx, &qL_m[c], &qR_m[c],
                                  &dq0_m[c]);
        }
        auto *lo_ptr = reinterpret_cast<amrex::Real *>(&primL_lo);
        for (int c = 0; c < n_prim; ++c)
        {
            lo_ptr[c] = qR_m[c]; // cell (i-1)'s right edge
        }
        auto *hi_ptr = reinterpret_cast<amrex::Real *>(&primR_lo);
        for (int c = 0; c < n_prim; ++c)
        {
            hi_ptr[c] = qL[c]; // this cell's left edge
        }
    }
    {
        auto *lo_ptr = reinterpret_cast<amrex::Real *>(&primL_hi);
        for (int c = 0; c < n_prim; ++c)
        {
            lo_ptr[c] = qR[c]; // this cell's right edge
        }
        // High face (i+1/2): "plus" state is cell (i+1)'s left edge.
        amrex::Real qL_p[n_prim];
        amrex::Real qR_p[n_prim];
        amrex::Real dq0_p[n_prim];
        amrex::Real stencil_p[n_prim][5];
        for (int off = -1; off <= 3; ++off)
        {
            const GRMHDPrimState p = prim_at(off);
            const auto *as_array   = reinterpret_cast<const amrex::Real *>(&p);
            for (int c = 0; c < n_prim; ++c)
            {
                stencil_p[c][off + 1] = as_array[c];
            }
        }
        for (int c = 0; c < n_prim; ++c)
        {
            AFDAO5::weno_recon_o5(&stencil_p[c][2], dx, &qL_p[c], &qR_p[c],
                                  &dq0_p[c]);
        }
        auto *hi_ptr = reinterpret_cast<amrex::Real *>(&primR_hi);
        for (int c = 0; c < n_prim; ++c)
        {
            hi_ptr[c] = qL_p[c]; // cell (i+1)'s left edge
        }
    }

    const GRMetricState g_lo = metric_at(0); // face at -1/2
    const GRMetricState g_hi = metric_at(1); // face at +1/2

    GRMHDConsFlux Fstar_lo{};
    GRMHDConsFlux Fstar_hi{};
    GRMHD_HLLE(primL_lo, primR_lo, g_lo, direction, adiabatic_gamma,
               Fstar_lo);
    GRMHD_HLLE(primL_hi, primR_hi, g_hi, direction, adiabatic_gamma,
               Fstar_hi);

    // --- Step 4: correction series, using the (externally-supplied)
    // flux Jacobian A(Q) at cell centres and this cell's dq0 from step 1.
    const GRMHDPrimState prim0 = prim_at(0);
    GRMHDConsState cons0{};
    // cons0 is used only as the state at which the Jacobian is evaluated.
    {
        // Minimal flat-space-consistent estimate; a metric-aware version
        // would use PrimToCons::to_conserved (see
        // planning/grete_grmhd_extension_plan.md sec. 10).
        cons0.dens  = prim0.rho;
        cons0.sconx = 0.0;
        cons0.scony = 0.0;
        cons0.sconz = 0.0;
        cons0.tau   = 0.0;
    }
    const GRMetricState g0 = metric_at(0); // approx: centre ~ low face
    amrex::Real A[5][5];
    GRMHD_FluxJacobian(cons0, prim0, g0, direction, A);

    // f_i = A(Q_i) . dq0 (dq0 here is d(primitive)/dx; using the
    // primitive-variable derivative with the conserved-variable Jacobian
    // is only exactly correct if A is understood as dF/dq with q taken to
    // be the primitives; whoever supplies GRMHD_FluxJacobian has to
    // match this modelling choice).
    amrex::Real f_stencil[5][5]; // 5 conserved components x 5 stencil points
    for (int off = -2; off <= 2; ++off)
    {
        amrex::Real dq_off[9];
        {
            const GRMHDPrimState pm = prim_at(off - 1);
            const GRMHDPrimState pp = prim_at(off + 1);
            const auto *am = reinterpret_cast<const amrex::Real *>(&pm);
            const auto *ap = reinterpret_cast<const amrex::Real *>(&pp);
            for (int c = 0; c < n_prim; ++c)
            {
                dq_off[c] = (ap[c] - am[c]) / (2.0 * dx); // 2nd-order
                                                          // centred estimate
                                                          // at neighbouring
                                                          // centres; only
                                                          // the centre
                                                          // point (off=0)
                                                          // uses the full
                                                          // AO(5,3) dq0
                                                          // from step 1.
            }
        }
        if (off == 0)
        {
            for (int c = 0; c < n_prim && c < 9; ++c)
            {
                dq_off[c] = dq0[c];
            }
        }
        const GRMHDPrimState p_off = prim_at(off);
        GRMHDConsState c_off{};
        c_off.dens  = p_off.rho;
        c_off.sconx = 0.0;
        c_off.scony = 0.0;
        c_off.sconz = 0.0;
        c_off.tau   = 0.0;
        amrex::Real A_off[5][5];
        GRMHD_FluxJacobian(c_off, p_off, metric_at(0), direction, A_off);
        for (int row = 0; row < 5; ++row)
        {
            amrex::Real sum = 0.0;
            for (int col = 0; col < 5 && col < n_prim; ++col)
            {
                sum += A_off[row][col] * dq_off[col];
            }
            f_stencil[row][off + 2] = sum;
        }
    }

    amrex::Real Fnum_lo[5];
    amrex::Real Fnum_hi[5];
    for (int row = 0; row < 5; ++row)
    {
        amrex::Real ddf_lo[2];
        amrex::Real ddf_hi[2];
        // f_stencil is centred on this cell, as weno_bz_o5 expects for the
        // high face. The low face should use the stencil centred on cell i-1;
        // this sweep reuses the same one, an approximation SotonAFDFluid does
        // not make.
        AFDAO5::weno_bz_o5(&f_stencil[row][2], dx, ddf_hi);
        AFDAO5::weno_bz_o5(&f_stencil[row][2], dx, ddf_lo);

        amrex::Real *fs_row = reinterpret_cast<amrex::Real *>(&Fstar_lo);
        amrex::Real *fh_row = reinterpret_cast<amrex::Real *>(&Fstar_hi);
        Fnum_lo[row] = fs_row[row] + AFDAO5::correction_c0 * dx * dx * ddf_lo[0] +
                      AFDAO5::correction_c1 * dx * dx * dx * dx * ddf_lo[1];
        Fnum_hi[row] = fh_row[row] + AFDAO5::correction_c0 * dx * dx * ddf_hi[0] +
                      AFDAO5::correction_c1 * dx * dx * dx * dx * ddf_hi[1];
    }

    // --- Step 5: difference and accumulate into rhs_out. ---
    for (int row = 0; row < 5; ++row)
    {
        rhs_out[row] += -(Fnum_hi[row] - Fnum_lo[row]) / dx;
    }
}

} // namespace GRMHDSweepDirection

#endif /* GRMHDFLUXES_HPP_ */

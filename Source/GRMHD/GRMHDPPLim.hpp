/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef GRMHDPPLIM_HPP_
#define GRMHDPPLIM_HPP_

#include "GRMHDExternal.hpp" // GRMHDConsState, GRMetricState
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include <cmath>
#include <limits>

//! Two safeguards for near-vacuum states next to stellar surfaces, ported
//! from RAKI, our own GRMHD code (src/Raki_PPLim.h), to GReTe's five fluid
//! components (dens, scon_x, scon_y, scon_z, tau; no Ye):
//!
//! 1. `limit`: density-only two-sided flux limiting. This is a GRMHD version
//!    of the positivity-preserving limiter in WhiskyTHC (arXiv:1312.5004;
//!    HRSCCore, hrscc_finite_difference.hh), which uses the convex flux
//!    blend of Hu, Adams & Shu (arXiv:1203.1540).
//!    At each face the complete high-order AFD flux (HLLE + eq. (14)
//!    correction) is blended towards a first-order Lax-Friedrichs flux just
//!    enough that both neighbours' forward-Euler density updates stay at or
//!    above `floor`. Positivity of the full step needs an SSP integrator
//!    (grmhd.rk_order = 3) and q * a <= 1, q = 2 * ndim * dt / dx, a the
//!    light-cone speed. It guarantees nothing about pressure or full GRMHD
//!    admissibility.
//! 2. `project_cons_admissible`: before con2prim, project the conserved
//!    state onto the admissible cone: tau >= sqrt(gamma) B^2 / 2 and
//!    S_i S^i <= (dens + tau)^2. The second bound is what the |S| >> tau + D
//!    cells just outside a BNS surface violate.
namespace GRMHDPPLim
{
using Real = amrex::Real;

struct Options
{
    bool enabled   = false;
    Real dt        = 0.0;    //!< full forward-Euler step, not an RK weight
    Real floor     = 1e-300; //!< densitized dens floor (not rho_atmo)
    int dimensions = 3;
};

//! Device-safe tallies, bumped atomically from the sweep kernel.
struct Counters
{
    unsigned long long limited_faces = 0; //!< faces with theta < 1
    unsigned long long cfl_failures  = 0; //!< q * a > 1
    unsigned long long other_failures = 0; //!< inadmissible LF / bad input
};

struct Result
{
    bool ok    = false;
    bool cfl   = true; //!< false: failed because q * a > 1
    Real theta = 1.0;
};

//! `DL`, `DR`: dens in the two cells sharing the face; `low`: the LF flux;
//! `high`: the high-order flux, overwritten with the blended flux. Both
//! cells sharing a face must call this with the same inputs so they agree
//! bit-for-bit and the update stays conservative.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Result
limit(Real DL, Real DR, const Real low[5], Real high[5], Real q, Real floor)
{
    Result r;
    if (!(std::isfinite(q) && q > 0 && std::isfinite(floor) && floor > 0 &&
          std::isfinite(DL) && std::isfinite(DR) && DL >= floor &&
          DR >= floor))
        return r;
    for (int n = 0; n < 5; ++n)
        if (!std::isfinite(low[n]) || !std::isfinite(high[n]))
            return r;
    const Real loL = DL - q * low[0], loR = DR + q * low[0];
    const Real hiL = DL - q * high[0], hiR = DR + q * high[0];
    if (!(std::isfinite(loL) && std::isfinite(loR) && std::isfinite(hiL) &&
          std::isfinite(hiR)))
        return r;
    if (loL < floor || loR < floor)
        return r; // inadmissible LF update: reduce the CFL factor
    if (hiL < floor)
        r.theta = std::fmin(r.theta, (loL - floor) / (loL - hiL));
    if (hiR < floor)
        r.theta = std::fmin(r.theta, (loR - floor) / (loR - hiR));
    if (!(std::isfinite(r.theta) && r.theta >= 0 && r.theta <= 1))
        return r;
    if (r.theta < 1)
    {
        // Stay inside the admissible interval in floating point: check the
        // blended flux actually used, never repair it with a floor.
        r.theta *= 1.0 - 32 * std::numeric_limits<Real>::epsilon();
        Real blended[5];
        for (int attempt = 0; attempt < 8; ++attempt)
        {
            for (int n = 0; n < 5; ++n)
                blended[n] = r.theta == 0
                                 ? low[n]
                                 : r.theta * high[n] + (1 - r.theta) * low[n];
            if (DL - q * blended[0] >= floor && DR + q * blended[0] >= floor)
            {
                for (int n = 0; n < 5; ++n)
                {
                    if (!std::isfinite(blended[n]))
                        return r;
                    high[n] = blended[n];
                }
                r.ok = true;
                return r;
            }
            r.theta *= 0.5;
        }
        return r; // roundoff prevented an admissible blend
    }
    r.ok = true;
    return r;
}

//! Projects (dens, scon, tau) onto the admissible cone in place;
//! `Bcons` = sqrt(gamma) B^i. Returns true if anything was clamped.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool
project_cons_admissible(GRMHDConsState &u, const Real Bcons[3],
                        const GRMetricState &g)
{
    const Real detg = g.gxx * (g.gyy * g.gzz - g.gyz * g.gyz) -
                      g.gxy * (g.gxy * g.gzz - g.gyz * g.gxz) +
                      g.gxz * (g.gxy * g.gyz - g.gyy * g.gxz);
    if (!(std::isfinite(detg) && detg > 0.0))
        return false;
    const Real sqrt_detg = std::sqrt(detg);

    const Real Bl0 = g.gxx * Bcons[0] + g.gxy * Bcons[1] + g.gxz * Bcons[2];
    const Real Bl1 = g.gxy * Bcons[0] + g.gyy * Bcons[1] + g.gyz * Bcons[2];
    const Real Bl2 = g.gxz * Bcons[0] + g.gyz * Bcons[1] + g.gzz * Bcons[2];
    const Real B2  = Bcons[0] * Bl0 + Bcons[1] * Bl1 + Bcons[2] * Bl2;

    bool clamped         = false;
    const Real tau_floor = 0.5 * (B2 > 0.0 ? B2 : 0.0) / sqrt_detg;
    if (!(u.tau >= tau_floor))
    {
        u.tau   = tau_floor;
        clamped = true;
    }

    const Real ixx = (g.gyy * g.gzz - g.gyz * g.gyz) / detg;
    const Real ixy = (g.gxz * g.gyz - g.gxy * g.gzz) / detg;
    const Real ixz = (g.gxy * g.gyz - g.gxz * g.gyy) / detg;
    const Real iyy = (g.gxx * g.gzz - g.gxz * g.gxz) / detg;
    const Real iyz = (g.gxy * g.gxz - g.gxx * g.gyz) / detg;
    const Real izz = (g.gxx * g.gyy - g.gxy * g.gxy) / detg;
    const Real S2 = ixx * u.sconx * u.sconx + iyy * u.scony * u.scony +
                    izz * u.sconz * u.sconz +
                    2.0 * (ixy * u.sconx * u.scony + ixz * u.sconx * u.sconz +
                           iyz * u.scony * u.sconz);
    const Real Smax = u.dens + u.tau;
    if (std::isfinite(S2) && Smax >= 0.0 && S2 > Smax * Smax)
    {
        const Real f = std::sqrt(Smax * Smax / S2) * (1.0 - 1e-12);
        u.sconx *= f;
        u.scony *= f;
        u.sconz *= f;
        clamped = true;
    }
    return clamped;
}

} // namespace GRMHDPPLim

#endif /* GRMHDPPLIM_HPP_ */

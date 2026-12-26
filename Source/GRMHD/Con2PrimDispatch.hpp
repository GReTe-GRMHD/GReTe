/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef CON2PRIMDISPATCH_HPP_
#define CON2PRIMDISPATCH_HPP_

#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include "Con2PrimNoble.hpp"
#include "GRMHDExternal.hpp"
#include "PrimToCons.hpp"

#include <algorithm>
#include <cmath>

//! Con2prim with GReTe's speed limit and atmosphere rules around the
//! Noble et al. (2006) solver (Con2PrimNoble.hpp). Plain data, so a device
//! kernel can capture Params by value.
namespace Con2PrimDispatch
{
using Real = amrex::Real;

struct Params
{
    Con2PrimNoble::Params noble;
    Real rho_strict; //!< below this density a failure becomes atmosphere
    Real v_lim;      //!< speed limit z_lim / sqrt(1 + z_lim^2)
    Real max_eps;    //!< upper bound for eps on speed-limited points
};

//! Params from the user-facing settings. max_eps bounds eps where the
//! speed limiter rescales a point. For Gamma > 2 it is also capped at
//! 1 / (Gamma (Gamma - 2)), the largest eps with a subluminal sound speed
//! (cs^2 = Gamma (Gamma - 1) eps / (1 + Gamma eps) < 1).
[[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Params
make_params(Real gamma, Real rho_atmo, Real rho_strict, Real z_lim)
{
    Params p{};
    p.noble      = Con2PrimNoble::make_params(gamma, rho_atmo, z_lim);
    p.rho_strict = rho_strict;
    p.v_lim      = z_lim / p.noble.w_lim;
    p.max_eps    = 1.0e6;
    if (gamma > 2.0)
        p.max_eps = std::min(p.max_eps, 1.0 / (gamma * (gamma - 2.0)));
    return p;
}

namespace detail
{
//! Low-density fallback for a point con2prim could not recover: finite
//! input, a valid metric and dens / sqrt(gamma) < rho_strict ->
//! atmosphere (rho_atmo, eps = press = 0, v = 0, B unchanged), cons_out
//! from to_conserved, atmo_reset = true, return true. Otherwise return
//! false.
[[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool
atmosphere_fallback(Real rho_atmo, Real rho_strict, const GRMHDConsState &cons,
                    const Real Bcons[3], const GRMetricState &metric,
                    GRMHDPrimState &prim_out, GRMHDConsState &cons_out,
                    bool &atmo_reset)
{
    const bool finite_input =
        std::isfinite(cons.dens) && std::isfinite(cons.tau) &&
        std::isfinite(cons.sconx) && std::isfinite(cons.scony) &&
        std::isfinite(cons.sconz) && std::isfinite(Bcons[0]) &&
        std::isfinite(Bcons[1]) && std::isfinite(Bcons[2]);
    const Real vol_elem = PrimToCons::sqrt_det_gamma(metric);
    if (!finite_input || !std::isfinite(vol_elem) || !(vol_elem > 0.0) ||
        !(cons.dens / vol_elem < rho_strict))
    {
        return false;
    }

    prim_out.rho   = rho_atmo;
    prim_out.eps   = 0.0;
    prim_out.press = 0.0;
    prim_out.velx = prim_out.vely = prim_out.velz = 0.0;
    prim_out.Bx                                   = Bcons[0] / vol_elem;
    prim_out.By                                   = Bcons[1] / vol_elem;
    prim_out.Bz                                   = Bcons[2] / vol_elem;

    Real Bcons_unused[3];
    PrimToCons::to_conserved(prim_out, metric, cons_out, Bcons_unused);
    atmo_reset = true;
    return true;
}

//! Lorentz factor of prim's velocity.
[[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
lorentz_factor(const GRMHDPrimState &p, const GRMetricState &g)
{
    const Real vsq = g.gxx * p.velx * p.velx + g.gyy * p.vely * p.vely +
                     g.gzz * p.velz * p.velz +
                     2.0 * (g.gxy * p.velx * p.vely + g.gxz * p.velx * p.velz +
                            g.gyz * p.vely * p.velz);
    return 1.0 / std::sqrt(1.0 - vsq);
}
} // namespace detail

//! Recovers primitives. `seed` (previous primitives) is Noble's initial
//! guess. Returns false only for a genuine failure at a dense point or
//! non-finite input; a low-density failure is reset to the atmosphere
//! (atmo_reset) and counts as success. cons_out is the conserved state
//! matching prim_out.
//!
//! Speed limit (Noble has none of its own): W > w_lim at a dense point
//! is a failure; at low density (d / w_lim < rho_strict) rho = d / w_lim
//! and v is scaled down to v_lim.
[[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool
recover_with_fallback(const Params &p, const GRMHDConsState &cons,
                      const Real Bcons[3], const GRMetricState &metric,
                      const GRMHDPrimState &seed, GRMHDPrimState &prim_out,
                      GRMHDConsState &cons_out, bool &atmo_reset)
{
    atmo_reset = false;
    cons_out   = cons;
    if (Con2PrimNoble::recover(p.noble, cons, Bcons, metric, seed, prim_out))
    {
        const Real W = detail::lorentz_factor(prim_out, metric);
        if (W <= p.noble.w_lim)
            return true;
        if (std::isfinite(W))
        {
            const Real d   = cons.dens / PrimToCons::sqrt_det_gamma(metric);
            const Real rho = d / p.noble.w_lim;
            if (rho < p.rho_strict)
            {
                const Real v     = std::sqrt(1.0 - 1.0 / (W * W));
                const Real scale = p.v_lim / v;
                prim_out.velx *= scale;
                prim_out.vely *= scale;
                prim_out.velz *= scale;
                prim_out.rho   = rho;
                prim_out.eps =
                    std::min(std::max(prim_out.eps, 0.0), p.max_eps);
                prim_out.press = (p.noble.gamma - 1.0) * rho * prim_out.eps;
                return true;
            }
        }
    }
    return detail::atmosphere_fallback(p.noble.rho_atmo, p.rho_strict, cons,
                                       Bcons, metric, prim_out, cons_out,
                                       atmo_reset);
}

} // namespace Con2PrimDispatch

#endif /* CON2PRIMDISPATCH_HPP_ */

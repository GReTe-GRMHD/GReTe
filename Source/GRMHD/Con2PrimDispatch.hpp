/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef CON2PRIMDISPATCH_HPP_
#define CON2PRIMDISPATCH_HPP_

#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include "Con2PrimIdealGas.hpp"
#include "Con2PrimNoble.hpp"
#include "GRMHDExternal.hpp"

#include <cmath>
#include <string>

//! The con2prim method, chosen with `grmhd.con2prim_method`:
//!   kastaun  Con2PrimIdealGas (Kastaun, Kalinani & Ohme 2021), default
//!   noble    Con2PrimNoble (Noble et al. 2006 2D, ported from GRHydro)
enum class Con2PrimMethod : int
{
    Kastaun = 0,
    Noble   = 1
};

//! Calls the chosen con2prim method and applies the same low-density
//! atmosphere fallback to both. Plain data, so a device kernel can
//! capture Params by value.
namespace Con2PrimDispatch
{
using Real = amrex::Real;

struct Params
{
    Con2PrimMethod method;
    Con2PrimIdealGas::Params kastaun;
    Con2PrimNoble::Params noble;
    Real rho_strict; //!< below this density a failure becomes atmosphere
};

//! Host only. "kastaun" / "noble" (exact, lower case); false otherwise.
inline bool method_from_string(const std::string &s, Con2PrimMethod &out)
{
    if (s == "kastaun")
    {
        out = Con2PrimMethod::Kastaun;
        return true;
    }
    if (s == "noble")
    {
        out = Con2PrimMethod::Noble;
        return true;
    }
    return false;
}

namespace detail
{
//! The fallback rule of Con2PrimIdealGas::recover_with_fallback, for a
//! method that has just failed: finite input, a valid metric and
//! dens / sqrt(gamma) < rho_strict -> atmosphere (rho_atmo, eps = press =
//! 0, v = 0, B unchanged), cons_out from to_conserved, atmo_reset = true,
//! return true. Otherwise return false.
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
    const Real vol_elem = Con2PrimIdealGas::detail::sqrt_det_gamma(metric);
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
    Con2PrimIdealGas::to_conserved(prim_out, metric, cons_out, Bcons_unused);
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

//! Recovers primitives with p.method. `seed` (previous primitives) is
//! used by noble only. Same contract as
//! Con2PrimIdealGas::recover_with_fallback: false only for a genuine
//! failure at a dense point or non-finite input; a low-density failure is
//! reset to the atmosphere (atmo_reset) and counts as success; cons_out
//! is the conserved state matching prim_out. For kastaun the result is
//! exactly Con2PrimIdealGas::recover_with_fallback's.
[[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool
recover_with_fallback(const Params &p, const GRMHDConsState &cons,
                      const Real Bcons[3], const GRMetricState &metric,
                      const GRMHDPrimState &seed, GRMHDPrimState &prim_out,
                      GRMHDConsState &cons_out, bool &atmo_reset)
{
    if (p.method == Con2PrimMethod::Kastaun)
    {
        return Con2PrimIdealGas::recover_with_fallback(
            p.kastaun, cons, Bcons, metric, prim_out, cons_out, atmo_reset);
    }

    atmo_reset = false;
    cons_out   = cons;
    if (Con2PrimNoble::recover(p.noble, cons, Bcons, metric, seed, prim_out))
    {
        // Noble has no speed limit of its own; apply Con2PrimIdealGas's:
        // W > w_lim at a dense point fails, at low density rho = d/w_lim
        // and v is scaled down to v_lim.
        const Real W = detail::lorentz_factor(prim_out, metric);
        if (W <= p.noble.w_lim)
            return true;
        if (std::isfinite(W))
        {
            const Real d   = cons.dens /
                           Con2PrimIdealGas::detail::sqrt_det_gamma(metric);
            const Real rho = d / p.kastaun.w_lim;
            if (rho < p.rho_strict)
            {
                const Real v     = std::sqrt(1.0 - 1.0 / (W * W));
                const Real scale = p.kastaun.v_lim / v;
                prim_out.velx *= scale;
                prim_out.vely *= scale;
                prim_out.velz *= scale;
                prim_out.rho   = rho;
                prim_out.eps   = p.kastaun.eos.clamp_eps(prim_out.eps);
                prim_out.press = p.kastaun.eos.press(rho, prim_out.eps);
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

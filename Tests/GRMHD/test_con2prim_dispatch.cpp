/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// Standalone checks for Source/GRMHD/Con2PrimDispatch.hpp: parameters,
// recovery of exact states, the cold path, the speed limiter and the
// atmosphere fallback. Compiled against
// Tests/GRMHD/stub_amrex/ (run_con2prim_dispatch_test.sh).

#include <AMReX_REAL.H>

#include "Con2PrimDispatch.hpp"
#include "PrimToCons.hpp"
#include "cold_mhd_reference.hpp"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

using amrex::Real;

static int failures = 0;

static void check_true(const std::string &what, bool ok)
{
    if (!ok)
    {
        std::printf("  FAIL %s\n", what.c_str());
        ++failures;
    }
}

static void check_rel(const std::string &what, Real got, Real want)
{
    // relative 1e-8, with an absolute floor of 1e-12 for values that are
    // zero up to round-off
    const bool ok = std::fabs(got - want) <= std::fmax(1e-8 * std::fabs(want), 1e-12);
    if (!ok)
    {
        std::printf("  FAIL %-28s got %+.17g want %+.17g\n", what.c_str(), got,
                    want);
        ++failures;
    }
}

static void check_tol(const std::string &what, Real got, Real want, Real tol)
{
    if (!(std::fabs(got - want) <= tol * std::fabs(want)))
    {
        std::printf("  FAIL %-36s got %+.17g want %+.17g\n", what.c_str(), got,
                    want);
        ++failures;
    }
}

static bool same_bits(const void *a, const void *b, std::size_t n)
{
    return std::memcmp(a, b, n) == 0;
}

struct Case
{
    std::string name;
    GRMHDPrimState prim;
    GRMetricState g;
};

static constexpr Real gamma_eos = 2.0;

static GRMetricState flat_metric()
{
    GRMetricState g{};
    g.alpha = 1.0;
    g.gxx = g.gyy = g.gzz = 1.0;
    return g;
}

static GRMHDPrimState prim(Real rho, Real eps, Real vx, Real vy, Real vz,
                           Real Bx, Real By, Real Bz)
{
    return GRMHDPrimState{rho, (gamma_eos - 1.0) * rho * eps, eps, vx, vy, vz,
                          Bx,  By,                             Bz};
}

static Con2PrimDispatch::Params make(Real z_lim)
{
    return Con2PrimDispatch::make_params(gamma_eos, 1e-10, 1e-5, z_lim);
}

int main()
{
    std::printf("Con2PrimDispatch standalone checks\n\n");

    GRMetricState curved{};
    curved.alpha = 0.8;
    curved.betax = 0.1;
    curved.betay = -0.05;
    curved.betaz = 0.02;
    curved.gxx   = 1.2;
    curved.gxy   = 0.05;
    curved.gxz   = 0.02;
    curved.gyy   = 1.1;
    curved.gyz   = 0.03;
    curved.gzz   = 1.3;

    const std::vector<Case> cases = {
        {"flat_static", prim(1e-3, 0.1, 0, 0, 0, 0, 0, 0), flat_metric()},
        {"flat_moving_B", prim(1e-3, 0.2, 0.3, -0.2, 0.1, 1e-3, 2e-3, -5e-4),
         flat_metric()},
        {"curved_shift", prim(1e-3, 0.15, 0.2, 0.1, -0.1, 1e-3, 0, 1e-3),
         curved},
        {"strong_B", prim(1e-6, 0.01, 0.1, 0, 0, 1e-2, 1e-2, 0), flat_metric()},
        {"hot", prim(1e-4, 1.0, 0.5, 0, 0, 1e-4, 0, 0), flat_metric()},
        {"fast", prim(1e-3, 0.1, 0.95, 0, 0, 0, 0, 0), flat_metric()},
    };

    const Con2PrimDispatch::Params pn = make(100.0);

    // make_params
    check_true("make_params w_lim", pn.noble.w_lim == std::sqrt(1.0 + 1e4));
    check_true("make_params v_lim", pn.v_lim == 100.0 / pn.noble.w_lim);
    check_true("make_params rho_strict", pn.rho_strict == 1e-5);
    check_true("make_params max_eps Gamma=2", pn.max_eps == 1e6);
    check_true("make_params max_eps Gamma=3",
               Con2PrimDispatch::make_params(3.0, 1e-10, 1e-5, 100.0).max_eps ==
                   1.0 / 3.0);

    // exact states: recovered to the primitives they came from
    for (const Case &tc : cases)
    {
        GRMHDConsState cons{};
        Real Bcons[3];
        PrimToCons::to_conserved(tc.prim, tc.g, cons, Bcons);

        GRMHDPrimState got{};
        GRMHDConsState got_c{};
        bool got_r = true;
        const bool ok = Con2PrimDispatch::recover_with_fallback(
            pn, cons, Bcons, tc.g, tc.prim, got, got_c, got_r);
        check_true(tc.name + ": ok, no reset", ok && !got_r);
        check_rel(tc.name + " rho", got.rho, tc.prim.rho);
        check_rel(tc.name + " eps", got.eps, tc.prim.eps);
        check_rel(tc.name + " press", got.press, tc.prim.press);
        check_rel(tc.name + " velx", got.velx, tc.prim.velx);
        check_rel(tc.name + " vely", got.vely, tc.prim.vely);
        check_rel(tc.name + " velz", got.velz, tc.prim.velz);
        check_true(tc.name + ": cons_out = cons",
                   same_bits(&got_c, &cons, sizeof(cons)));
    }

    // superluminal_S: |S| = 10 (tau + D). No eps >= 0 solution; Noble's
    // cold (epsnegative) solve gives the independent cold solution.
    for (const Real rho : {1e-8, 1e-3})
    {
        const GRMetricState g = flat_metric();
        const GRMHDPrimState truth = prim(rho, 0.1, 0, 0, 0, 0, 0, 0);
        GRMHDConsState cons{};
        Real Bcons[3];
        PrimToCons::to_conserved(truth, g, cons, Bcons);
        cons.sconx = 10.0 * (cons.tau + cons.dens);

        GRMHDPrimState no{}, ref{};
        GRMHDConsState nc{};
        bool nr = true;
        const bool nok = Con2PrimDispatch::recover_with_fallback(
            pn, cons, Bcons, g, truth, no, nc, nr);
        check_true("superluminal_S: reference",
                   cold_mhd_reference(cons, Bcons, g, ref));
        const std::string at = " rho=" + std::to_string(rho);
        check_true("superluminal_S: ok" + at, nok && !nr);
        check_tol("superluminal_S rho" + at, no.rho, ref.rho, 1e-10);
        check_tol("superluminal_S velx" + at, no.velx, ref.velx, 1e-10);
        check_true("superluminal_S eps" + at, no.eps == 0.0);
    }

    // atmosphere_fallback: the low-density reset / dense failure rule
    for (const Real rho : {1e-8, 1e-3})
    {
        const GRMetricState g = flat_metric();
        const GRMHDPrimState truth = prim(rho, 0.1, 0.2, 0, 0, 1e-4, 0, 0);
        GRMHDConsState cons{};
        Real Bcons[3];
        PrimToCons::to_conserved(truth, g, cons, Bcons);
        GRMHDPrimState out{};
        GRMHDConsState cout{};
        bool reset = false;
        const bool ok = Con2PrimDispatch::detail::atmosphere_fallback(
            1e-10, pn.rho_strict, cons, Bcons, g, out, cout, reset);
        if (rho < pn.rho_strict)
        {
            check_true("atmosphere_fallback low: ok", ok);
            check_true("atmosphere_fallback low: atmo_reset", reset);
            check_true("atmosphere_fallback low: rho", out.rho == 1e-10);
            check_true("atmosphere_fallback low: v",
                       out.velx == 0 && out.vely == 0 && out.velz == 0);
            check_true("atmosphere_fallback low: B kept", out.Bx == 1e-4);
            GRMHDConsState want{};
            Real Bw[3];
            PrimToCons::to_conserved(out, g, want, Bw);
            check_true("atmosphere_fallback low: cons_out",
                       same_bits(&want, &cout, sizeof(want)));
        }
        else
        {
            check_true("atmosphere_fallback dense: returns false", !ok);
            check_true("atmosphere_fallback dense: no reset", !reset);
        }
    }

    // too_fast: W ~ 3.2 > w_lim = sqrt(2)
    {
        const Con2PrimDispatch::Params pslow = make(1.0);
        const GRMetricState g = flat_metric();
        const GRMHDPrimState truth = prim(1e-3, 0.1, 0.95, 0, 0, 0, 0, 0);
        GRMHDConsState cons{};
        Real Bcons[3];
        PrimToCons::to_conserved(truth, g, cons, Bcons);
        GRMHDPrimState out{};
        GRMHDConsState cout{};
        bool reset = false;
        check_true("too_fast: returns false",
                   !Con2PrimDispatch::recover_with_fallback(
                       pslow, cons, Bcons, g, truth, out, cout, reset));
    }

    // fast_low_density: W > w_lim at low density is speed-limited
    // (rho = d/w_lim, v scaled to v_lim, eps kept, press = (Gamma-1) rho eps),
    // not reset to the atmosphere
    {
        const Con2PrimDispatch::Params ns = make(1.0);
        const GRMetricState g = flat_metric();
        const GRMHDPrimState truth = prim(1e-7, 0.1, 0.95, 0.1, 0, 1e-5, 0, 0);
        GRMHDConsState cons{};
        Real Bcons[3];
        PrimToCons::to_conserved(truth, g, cons, Bcons);
        GRMHDPrimState no{};
        GRMHDConsState nc{};
        bool nr = true;
        const bool nok = Con2PrimDispatch::recover_with_fallback(
            ns, cons, Bcons, g, truth, no, nc, nr);
        const Real v     = std::sqrt(0.95 * 0.95 + 0.1 * 0.1);
        const Real scale = ns.v_lim / v;
        check_true("fast_low_density: ok, no reset", nok && !nr);
        check_rel("fast_low_density rho", no.rho, cons.dens / ns.noble.w_lim);
        check_rel("fast_low_density eps", no.eps, 0.1);
        check_rel("fast_low_density press", no.press,
                  (gamma_eos - 1.0) * no.rho * 0.1);
        check_rel("fast_low_density velx", no.velx, 0.95 * scale);
        check_rel("fast_low_density vely", no.vely, 0.1 * scale);
    }

    if (failures == 0)
    {
        std::printf("ALL Con2PrimDispatch checks PASSED.\n");
        return 0;
    }
    std::printf("\n%d check(s) FAILED.\n", failures);
    return 1;
}

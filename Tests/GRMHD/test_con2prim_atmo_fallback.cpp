/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// GRHydroCon2Prim's atmosphere fallback: a con2prim failure in a
// low-density cell (dens / sqrt(gamma) < rho_strict) resets the point to
// the artificial atmosphere instead of returning NaN primitives; a failure
// in a dense cell, or on non-finite input, still fails.
//
// The low-density case is a real cell from a BNS run (rho_atmo = 1e-13):
// one or two cells outside a stellar surface, the surface pressure pushes
// momentum into the atmosphere but no energy, giving |S| >> tau + D, for
// which there is no physical solution with eps >= 0. Noble's cold
// (epsnegative) solve gives rho = D/W <= rho_atmo_cut there, so Noble
// itself sets the atmosphere primitives and succeeds: no failure, hence
// no atmo_reset, and the conserved state is passed through unchanged.
// The dispatch-level reset (atmo_reset, cons_out from the atmosphere) is
// exercised by an input Noble cannot solve at all: tau below the
// magnetic energy.
//
// Build and run:  Tests/GRMHD/run_con2prim_atmo_fallback_test.sh

#include "GRHydroCon2Prim.hpp"

#include <cmath>
#include <cstdio>
#include <limits>

using amrex::Real;

static int failures = 0;

static void check(bool ok, const char *name)
{
    std::printf("%s %s\n", ok ? "[ ok ]" : "[FAIL]", name);
    if (!ok)
        ++failures;
}

static GRHydroCon2Prim::Params bns_params()
{
    GRHydroCon2Prim::Params p;
    p.gamma_ideal = 2.0;
    p.rho_atmo    = 1e-13;
    p.rho_strict  = 1e-5;
    p.z_lim       = 100.0;
    return p;
}

// Conformally flat metric from the same BNS cell.
static GRMetricState bns_metric()
{
    GRMetricState g{};
    g.alpha = 0.84;
    g.gxx   = 1.3971;
    g.gyy   = 1.3971;
    g.gzz   = 1.3971;
    return g;
}

static Real sqrt_det(const GRMetricState &g)
{
    return std::sqrt(g.gxx * g.gyy * g.gzz);
}

static void test_low_density_unphysical_cell_is_atmosphere()
{
    const GRHydroCon2Prim c2p(bns_params());
    const GRMetricState g = bns_metric();

    GRMHDConsState cons{};
    cons.dens  = 2.106e-13;
    cons.sconx = 1.916e-9;
    cons.scony = 2.412e-17;
    cons.sconz = 1.213e-16;
    cons.tau   = 1.738e-24;
    const Real Bcons[3] = {0.0, 0.0, 0.0};

    GRMHDPrimState seed{};
    seed.rho = 1e-13;
    GRMHDPrimState out{};
    GRMHDConsState cons_out{};
    bool reset = true;
    const bool ok = c2p.recover(cons, Bcons, g, seed, out, &cons_out, &reset);

    check(ok && !reset, "BNS cell: recovered (Noble's own atmosphere)");
    check(out.rho == 1e-13 && out.velx == 0.0 && out.vely == 0.0 &&
              out.velz == 0.0 && out.eps == 0.0 && out.press == 0.0,
          "BNS cell: primitives are the atmosphere (rho_atmo, v = 0)");
}

static void test_low_density_failure_resets_to_atmosphere()
{
    const GRHydroCon2Prim c2p(bns_params());
    const GRMetricState g = bns_metric();

    // tau = 1e-12 < B^2/2 ~ 5e-9: no state with p >= 0, Noble fails.
    GRMHDConsState cons{};
    cons.dens  = 2.1e-9;
    cons.sconx = 1e-12;
    cons.tau   = 1e-12;
    const Real Bcons[3] = {1e-4, 0.0, 0.0};

    GRMHDPrimState seed{};
    seed.rho = 1e-13;
    GRMHDPrimState out{};
    GRMHDConsState cons_out{};
    bool reset = false;
    const bool ok = c2p.recover(cons, Bcons, g, seed, out, &cons_out, &reset);

    check(ok && reset, "low density: failure becomes an atmosphere reset");
    check(out.rho == 1e-13 && out.velx == 0.0 && out.vely == 0.0 &&
              out.velz == 0.0 && std::isfinite(out.press) &&
              std::isfinite(out.eps),
          "low density: primitives are the atmosphere (rho_atmo, v = 0)");
    check(std::fabs(cons_out.dens - sqrt_det(g) * 1e-13) < 1e-25 &&
              cons_out.sconx == 0.0 && cons_out.scony == 0.0 &&
              cons_out.sconz == 0.0 && std::isfinite(cons_out.tau),
          "low density: conserved state is the atmosphere's (S = 0)");
}

static void test_dense_failure_still_fails()
{
    const GRHydroCon2Prim c2p(bns_params());
    const GRMetricState g = bns_metric();

    // Same unphysical |S| >> tau + D, but dense enough that even the
    // speed-limit correction (rho = d / W_lim) stays above rho_strict, so
    // con2prim itself rejects it.
    GRMHDConsState cons{};
    cons.dens  = 0.1 * sqrt_det(g);
    cons.sconx = 1e3;
    cons.tau   = 1e-12;
    const Real Bcons[3] = {0.0, 0.0, 0.0};

    GRMHDPrimState seed{};
    seed.rho = 0.1;
    GRMHDPrimState out{};
    bool reset = true;
    const bool ok = c2p.recover(cons, Bcons, g, seed, out, nullptr, &reset);
    check(!ok && !reset, "dense: failure is not hidden by the atmosphere");
}

static void test_nonfinite_input_still_fails()
{
    const GRHydroCon2Prim c2p(bns_params());
    const GRMetricState g = bns_metric();

    GRMHDConsState cons{};
    cons.dens  = 2e-13;
    cons.sconx = std::numeric_limits<Real>::quiet_NaN();
    const Real Bcons[3] = {0.0, 0.0, 0.0};

    GRMHDPrimState seed{};
    GRMHDPrimState out{};
    bool reset = true;
    const bool ok = c2p.recover(cons, Bcons, g, seed, out, nullptr, &reset);
    check(!ok && !reset, "NaN input: not reset to atmosphere");
}

static void test_regular_point_unchanged()
{
    const GRHydroCon2Prim c2p(bns_params());
    const GRMetricState g = bns_metric();

    GRMHDPrimState prim{};
    prim.rho   = 1e-3;
    prim.eps   = 0.1;
    prim.press = (2.0 - 1.0) * prim.rho * prim.eps;
    prim.velx  = 0.1;
    GRMHDConsState cons{};
    Real Bcons[3];
    c2p.to_conserved(prim, g, cons, Bcons);

    GRMHDPrimState out{};
    GRMHDConsState cons_out{};
    bool reset = true;
    const bool ok =
        c2p.recover(cons, Bcons, g, prim, out, &cons_out, &reset);
    check(ok && !reset && std::fabs(out.rho - prim.rho) < 1e-10 &&
              std::fabs(out.velx - prim.velx) < 1e-8,
          "regular point: recovered, no reset");
    check(std::fabs(cons_out.dens - cons.dens) < 1e-15 &&
              std::fabs(cons_out.sconx - cons.sconx) < 1e-15 &&
              std::fabs(cons_out.tau - cons.tau) < 1e-15,
          "regular point: conserved output equals the input");
}

int main()
{
    test_low_density_unphysical_cell_is_atmosphere();
    test_low_density_failure_resets_to_atmosphere();
    test_dense_failure_still_fails();
    test_nonfinite_input_still_fails();
    test_regular_point_unchanged();

    if (failures == 0)
        std::printf("\nAll con2prim atmosphere-fallback checks passed.\n");
    else
        std::printf("\n%d con2prim atmosphere-fallback check(s) FAILED.\n",
                    failures);
    return failures == 0 ? 0 : 1;
}

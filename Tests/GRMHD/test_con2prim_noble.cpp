/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// Standalone checks for Source/GRMHD/Con2PrimNoble.hpp, the Noble et al.
// (2006) 2D con2prim ported from GRHydro. Conserved states are built with
// Con2PrimIdealGas::to_conserved, then recovered with Con2PrimNoble::recover
// and compared with the primitives they came from. No AMReX build needed:
// compiled against Tests/GRMHD/stub_amrex/ (run_con2prim_noble_test.sh).

#include <AMReX_REAL.H>

#include "Con2PrimIdealGas.hpp"
#include "Con2PrimNoble.hpp"
#include "EOSIdealGas.hpp"

#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

using amrex::Real;

static int failures = 0;

static void check_close(const std::string &what, Real got, Real want, Real tol)
{
    const Real scale = std::fmax(1.0, std::fmax(std::fabs(got), std::fabs(want)));
    if (!(std::fabs(got - want) <= tol * scale))
    {
        std::printf("  FAIL %-28s got %+.17g want %+.17g (rel %.3g)\n",
                    what.c_str(), got, want, std::fabs(got - want) / scale);
        ++failures;
    }
}

static void check_rel(const std::string &what, Real got, Real want)
{
    // relative 1e-8 against the value itself; absolute 1e-12 for zeros
    const bool ok = (want == 0.0) ? std::fabs(got) < 1e-12
                                  : std::fabs(got - want) <= 1e-8 * std::fabs(want);
    if (!ok)
    {
        std::printf("  FAIL %-28s got %+.17g want %+.17g\n", what.c_str(), got,
                    want);
        ++failures;
    }
}

static void check_true(const std::string &what, bool ok)
{
    if (!ok)
    {
        std::printf("  FAIL %s\n", what.c_str());
        ++failures;
    }
}

struct Case
{
    std::string name;
    Real rho, eps, velx, vely, velz, Bx, By, Bz;
    Real gxx, gxy, gxz, gyy, gyz, gzz;
    Real alpha, betax, betay, betaz;
};

static GRMetricState to_metric(const Case &tc)
{
    GRMetricState g{};
    g.alpha = tc.alpha;
    g.betax = tc.betax;
    g.betay = tc.betay;
    g.betaz = tc.betaz;
    g.gxx = tc.gxx;
    g.gxy = tc.gxy;
    g.gxz = tc.gxz;
    g.gyy = tc.gyy;
    g.gyz = tc.gyz;
    g.gzz = tc.gzz;
    return g;
}

static GRMHDPrimState to_prim(const Case &tc, Real gamma)
{
    GRMHDPrimState p{};
    p.rho = tc.rho;
    p.eps = tc.eps;
    p.press = (gamma - 1.0) * p.rho * p.eps;
    p.velx = tc.velx;
    p.vely = tc.vely;
    p.velz = tc.velz;
    p.Bx = tc.Bx;
    p.By = tc.By;
    p.Bz = tc.Bz;
    return p;
}

static constexpr Real gamma_eos = 2.0;

static Case flat(const std::string &name, Real rho, Real eps, Real vx, Real vy,
                 Real vz, Real Bx, Real By, Real Bz)
{
    return Case{name, rho, eps, vx, vy, vz, Bx, By, Bz, 1.0, 0.0, 0.0, 1.0,
                0.0,  1.0, 1.0, 0.0, 0.0, 0.0};
}

static Case curved_shift()
{
    return Case{"curved_shift", 1e-3, 0.15, 0.2,  0.1,  -0.1, 1e-3, 0.0,
                1e-3,           1.2,  0.05, 0.02, 1.1,  0.03, 1.3,  0.8,
                0.1,            -0.05, 0.02};
}

// Recovers `tc` with Noble from the given seed and checks every primitive.
static void run_case(const Con2PrimNoble::Params &p, const Case &tc,
                     const GRMHDPrimState &seed, const std::string &label)
{
    const GRMetricState g = to_metric(tc);
    const GRMHDPrimState truth = to_prim(tc, gamma_eos);
    GRMHDConsState cons{};
    Real Bcons[3];
    Con2PrimIdealGas::to_conserved(truth, g, cons, Bcons);

    GRMHDPrimState out{};
    const bool ok = Con2PrimNoble::recover(p, cons, Bcons, g, seed, out);
    check_true(label + ": recover succeeds", ok);
    if (!ok)
        return;
    check_rel(label + " rho", out.rho, truth.rho);
    check_rel(label + " eps", out.eps, truth.eps);
    check_rel(label + " press", out.press, truth.press);
    check_rel(label + " velx", out.velx, truth.velx);
    check_rel(label + " vely", out.vely, truth.vely);
    check_rel(label + " velz", out.velz, truth.velz);
    check_rel(label + " Bx", out.Bx, truth.Bx);
    check_rel(label + " By", out.By, truth.By);
    check_rel(label + " Bz", out.Bz, truth.Bz);
}

int main()
{
    std::printf("Con2PrimNoble standalone checks\n\n");

    const Con2PrimNoble::Params p =
        Con2PrimNoble::make_params(gamma_eos, /*rho_atmo=*/1e-10, /*z_lim=*/100.0);
    check_close("make_params gamma", p.gamma, gamma_eos, 0.0);
    check_close("make_params rho_atmo_cut", p.rho_atmo_cut, 1e-10 * (1.0 + 1e-3),
                1e-15);
    check_close("make_params w_lim", p.w_lim, std::sqrt(1.0 + 100.0 * 100.0),
                1e-15);

    const Case flat_static = flat("flat_static", 1e-3, 0.1, 0, 0, 0, 0, 0, 0);
    const Case flat_moving_B =
        flat("flat_moving_B", 1e-3, 0.2, 0.3, -0.2, 0.1, 1e-3, 2e-3, -5e-4);
    const Case strong_B =
        flat("strong_B", 1e-6, 0.01, 0.1, 0, 0, 1e-2, 1e-2, 0);
    const Case hot = flat("hot", 1e-4, 1.0, 0.5, 0, 0, 1e-4, 0, 0);
    const Case fast = flat("fast", 1e-3, 0.1, 0.95, 0, 0, 0, 0, 0);
    const Case no_B_hydro = flat("no_B_hydro", 1e-4, 1.0, 0.5, 0, 0, 0, 0, 0);
    const Case cs = curved_shift();

    // (1) seeded with the true primitives
    for (const Case &tc :
         {flat_static, flat_moving_B, cs, strong_B, hot, fast, no_B_hydro})
        run_case(p, tc, to_prim(tc, gamma_eos), tc.name);

    // (2) seed from an atmosphere cell (Review Focus 1)
    {
        GRMHDPrimState seed{};
        seed.rho = 1e-10;
        run_case(p, flat_moving_B, seed, "seed_atmosphere");
    }
    // (3) stale seed, W and eps far off (Review Focus 3)
    {
        GRMHDPrimState seed = to_prim(cs, gamma_eos);
        seed.rho *= 10.0;
        seed.eps *= 10.0;
        seed.velx = seed.vely = seed.velz = 0.0;
        run_case(p, cs, seed, "seed_stale");
    }
    // (4) invalid seed (v^2 > 1): fallback guess
    {
        GRMHDPrimState seed = to_prim(flat_moving_B, gamma_eos);
        seed.velx = 2.0;
        run_case(p, flat_moving_B, seed, "seed_invalid");
    }

    // (4b) dense and cold (eps ~ 0): clamped to eps = 0 like Kastaun,
    // not a failure (review finding: Noble returned false here)
    {
        const Case cold = flat("dense_cold", 1e-3, 0.0, 0.3, -0.1, 0.05, 1e-3,
                               -2e-3, 5e-4);
        const GRMetricState g = to_metric(cold);
        const GRMHDPrimState truth = to_prim(cold, gamma_eos);
        GRMHDConsState cons{};
        Real Bcons[3];
        Con2PrimIdealGas::to_conserved(truth, g, cons, Bcons);
        for (const Real dtau : {0.0, -1e-9})
        {
            GRMHDConsState c = cons;
            c.tau += dtau * c.dens;
            GRMHDPrimState out{};
            const std::string label =
                std::string("dense_cold dtau=") + (dtau == 0.0 ? "0" : "-1e-9*D");
            const bool ok = Con2PrimNoble::recover(p, c, Bcons, g, truth, out);
            check_true(label + ": recover succeeds", ok);
            if (!ok)
                continue;
            check_close(label + " rho", out.rho, truth.rho, 1e-6);
            // exact cons can give round-off eps > 0; a deficit gives 0
            check_true(label + " eps ~ 0", out.eps >= 0.0 && out.eps < 1e-12);
            check_true(label + " press ~ 0",
                       out.press >= 0.0 && out.press < 1e-15);
            check_close(label + " velx", out.velx, truth.velx, 1e-6);
            check_close(label + " vely", out.vely, truth.vely, 1e-6);
        }
    }

    // (4c) star surface from a TOV run (Gamma = 2, rho_atmo = 1e-7):
    // D just above the atmosphere, tau below the kinetic energy, so
    // eps_raw ~ -1.8e-3. Kastaun clamps eps to 0; so must Noble.
    {
        GRMetricState g{};
        g.alpha = 1.0;
        g.gxx = g.gyy = g.gzz = 1.0;
        const GRMHDConsState c{1.59439e-07, 1.04313e-10, 1.25244e-10,
                               9.70083e-09, 2.02946e-12};
        const Real Bz[3] = {0.0, 0.0, 0.0};
        const Con2PrimNoble::Params ps =
            Con2PrimNoble::make_params(gamma_eos, 1e-7, 100.0);
        GRMHDPrimState seed{};
        GRMHDPrimState out{};
        const bool ok = Con2PrimNoble::recover(ps, c, Bz, g, seed, out);
        check_true("tov_surface: recover succeeds", ok);
        check_true("tov_surface: eps == 0", ok && out.eps == 0.0);
        check_true("tov_surface: rho close to D/W",
                   ok && std::fabs(out.rho - 1.59143e-07) < 1e-3 * 1.59e-7);
    }

    // (5) failures
    {
        const GRMetricState g = to_metric(flat_static);
        const GRMHDPrimState truth = to_prim(flat_static, gamma_eos);
        GRMHDConsState cons{};
        Real Bcons[3];
        Con2PrimIdealGas::to_conserved(truth, g, cons, Bcons);
        GRMHDPrimState out{};

        GRMHDConsState bad = cons;
        bad.tau = std::numeric_limits<Real>::quiet_NaN();
        check_true("nan_input: recover returns false",
                   !Con2PrimNoble::recover(p, bad, Bcons, g, truth, out));

        bad = cons;
        bad.sconx = 10.0 * (cons.tau + cons.dens);
        check_true("unphysical: recover returns false",
                   !Con2PrimNoble::recover(p, bad, Bcons, g, truth, out));
    }

    // (6) below rho_atmo_cut: atmosphere directly
    {
        const Case tc = flat("atmo", 1e-12, 0.1, 0.1, 0, 0, 1e-6, 0, 0);
        const GRMetricState g = to_metric(tc);
        GRMHDConsState cons{};
        Real Bcons[3];
        Con2PrimIdealGas::to_conserved(to_prim(tc, gamma_eos), g, cons, Bcons);
        GRMHDPrimState out{};
        const bool ok =
            Con2PrimNoble::recover(p, cons, Bcons, g, to_prim(tc, gamma_eos), out);
        check_true("atmo: recover succeeds", ok);
        check_close("atmo rho", out.rho, p.rho_atmo, 1e-14);
        check_close("atmo eps", out.eps, 0.0, 1e-14);
        check_close("atmo velx", out.velx, 0.0, 1e-14);
        check_close("atmo Bx", out.Bx, 1e-6, 1e-14);
    }

    if (failures == 0)
    {
        std::printf("ALL Con2PrimNoble checks PASSED.\n");
        return 0;
    }
    std::printf("\n%d check(s) FAILED.\n", failures);
    return 1;
}

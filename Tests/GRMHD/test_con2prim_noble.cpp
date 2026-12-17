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
#include <utility>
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

// Kastaun's recovery of the same state: the reference for Noble's cold
// (eps = 0) fallback, which Kastaun reaches by clamping eps_raw < 0.
static GRMHDPrimState kastaun_answer(const GRMHDConsState &c,
                                     const Real Bcons[3],
                                     const GRMetricState &g, Real rho_atmo)
{
    const Con2PrimIdealGas::Params pk = Con2PrimIdealGas::make_params(
        make_eos_idealgas(2.0, 1e6, 1e6), rho_atmo, 1e-5, 100.0, 100.0,
        1e-13, 200);
    GRMHDPrimState out{};
    GRMHDConsState cout{};
    bool reset = false;
    if (!Con2PrimIdealGas::recover_with_fallback(pk, c, Bcons, g, out, cout,
                                                 reset) ||
        reset)
        out.rho = -1.0; // makes every comparison below fail loudly
    return out;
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

    // (4b) dense and cold (eps ~ 0). Exact cons: Noble's own root, eps a
    // round-off positive number. A tau deficit (u < 0): GRHydro's
    // epsnegative path, the cold (eps = 0) solve, same answer as Kastaun.
    {
        const Case cold = flat("dense_cold", 1e-3, 0.0, 0.3, -0.1, 0.05, 1e-3,
                               -2e-3, 5e-4);
        const GRMetricState g = to_metric(cold);
        const GRMHDPrimState truth = to_prim(cold, gamma_eos);
        GRMHDConsState cons{};
        Real Bcons[3];
        Con2PrimIdealGas::to_conserved(truth, g, cons, Bcons);
        for (const Real dtau : {0.0, -1e-9, -1e-5})
        {
            GRMHDConsState c = cons;
            c.tau += dtau * c.dens;
            GRMHDPrimState out{};
            const std::string label =
                std::string("dense_cold dtau=") + std::to_string(dtau);
            const bool ok = Con2PrimNoble::recover(p, c, Bcons, g, truth, out);
            check_true(label + ": recover succeeds", ok);
            if (!ok)
                continue;
            check_true(label + " eps ~ 0", out.eps >= 0.0 && out.eps < 1e-12);
            check_true(label + " press ~ 0",
                       out.press >= 0.0 && out.press < 1e-15);
            if (dtau == 0.0)
            {
                check_close(label + " rho", out.rho, truth.rho, 1e-6);
                check_close(label + " velx", out.velx, truth.velx, 1e-6);
                continue;
            }
            const GRMHDPrimState k = kastaun_answer(c, Bcons, g, 1e-10);
            check_true(label + " eps == 0", out.eps == 0.0);
            check_close(label + " rho = kastaun", out.rho, k.rho, 1e-9);
            check_close(label + " velx = kastaun", out.velx, k.velx, 1e-9);
            check_close(label + " vely = kastaun", out.vely, k.vely, 1e-9);
            check_close(label + " velz = kastaun", out.velz, k.velz, 1e-9);
        }
    }

    // (4c) stellar-surface cells from TOV runs (Gamma = 2, rho_atmo =
    // 1e-7, B = 0): tau below the kinetic energy. Noble's root has u < 0
    // (48^3: eps_raw ~ -1.8e-3; 96^3: the enthalpy collapses, h ~ 0) ->
    // cold solve -> Kastaun's answer.
    {
        GRMetricState g{};
        g.alpha = 1.0;
        g.gxx = g.gyy = g.gzz = 1.0;
        const Real B0[3] = {0.0, 0.0, 0.0};
        const Con2PrimNoble::Params ps =
            Con2PrimNoble::make_params(gamma_eos, 1e-7, 100.0);
        const std::vector<std::pair<std::string, GRMHDConsState>> surf = {
            {"tov_surface48",
             {1.59439e-07, 1.04313e-10, 1.25244e-10, 9.70083e-09,
              2.02946e-12}},
            {"tov_surface96",
             {2.169006e-07, -7.848472e-10, 1.544865e-08, -1.784789e-07,
              1.465268e-09}},
        };
        for (const auto &[name, c] : surf)
        {
            GRMHDPrimState seed{1e-7, 0.0, 0.0, 0, 0, 0, 0, 0, 0};
            GRMHDPrimState out{};
            const bool ok = Con2PrimNoble::recover(ps, c, B0, g, seed, out);
            check_true(name + ": recover succeeds", ok);
            if (!ok)
                continue;
            const GRMHDPrimState k = kastaun_answer(c, B0, g, 1e-7);
            check_true(name + ": eps == 0", out.eps == 0.0);
            check_close(name + " rho = kastaun", out.rho, k.rho, 1e-9);
            check_close(name + " velx = kastaun", out.velx, k.velx, 1e-9);
            check_close(name + " vely = kastaun", out.vely, k.vely, 1e-9);
            check_close(name + " velz = kastaun", out.velz, k.velz, 1e-9);
        }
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

        // |S| > tau + D: no solution with eps >= 0 exists for the energy
        // equation; Noble's root has collapsed enthalpy (u < 0) and the
        // cold solve (which does not use tau) gives Kastaun's answer.
        bad = cons;
        bad.sconx = 10.0 * (cons.tau + cons.dens);
        const bool ok = Con2PrimNoble::recover(p, bad, Bcons, g, truth, out);
        check_true("superluminal_S: recover succeeds", ok);
        const GRMHDPrimState k = kastaun_answer(bad, Bcons, g, 1e-10);
        check_close("superluminal_S rho = kastaun", out.rho, k.rho, 1e-9);
        check_close("superluminal_S velx = kastaun", out.velx, k.velx, 1e-9);
        check_true("superluminal_S eps == 0", out.eps == 0.0);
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

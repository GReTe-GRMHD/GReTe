/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// Standalone checks for Source/GRMHD/Con2PrimDispatch.hpp: method
// selection (kastaun | noble), the shared atmosphere fallback, and
// agreement between the two methods. Compiled against
// Tests/GRMHD/stub_amrex/ (run_con2prim_dispatch_test.sh).

#include <AMReX_REAL.H>

#include "Con2PrimDispatch.hpp"
#include "Con2PrimIdealGas.hpp"
#include "EOSIdealGas.hpp"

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
    // zero up to round-off (the two methods' round-off differs)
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

static Con2PrimDispatch::Params make(Con2PrimMethod m, Real z_lim)
{
    const EOSIdealGas eos = make_eos_idealgas(gamma_eos, 1e6, 1e6);
    Con2PrimDispatch::Params p{};
    p.method     = m;
    p.kastaun    = Con2PrimIdealGas::make_params(eos, 1e-10, 1e-5, z_lim, 100.0,
                                                 1e-10, 200);
    p.noble      = Con2PrimNoble::make_params(gamma_eos, 1e-10, z_lim);
    p.rho_strict = 1e-5;
    return p;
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

    const Con2PrimDispatch::Params pk = make(Con2PrimMethod::Kastaun, 100.0);
    const Con2PrimDispatch::Params pn = make(Con2PrimMethod::Noble, 100.0);

    for (const Case &tc : cases)
    {
        GRMHDConsState cons{};
        Real Bcons[3];
        Con2PrimIdealGas::to_conserved(tc.prim, tc.g, cons, Bcons);

        // kastaun_identical: bit-for-bit the engine's own fallback call
        GRMHDPrimState ref{}, got{};
        GRMHDConsState ref_c{}, got_c{};
        bool ref_r = false, got_r = true;
        const bool ref_ok = Con2PrimIdealGas::recover_with_fallback(
            pk.kastaun, cons, Bcons, tc.g, ref, ref_c, ref_r);
        const bool got_ok = Con2PrimDispatch::recover_with_fallback(
            pk, cons, Bcons, tc.g, tc.prim, got, got_c, got_r);
        check_true(tc.name + ": kastaun_identical ok", ref_ok == got_ok);
        check_true(tc.name + ": kastaun_identical reset", ref_r == got_r);
        check_true(tc.name + ": kastaun_identical prim",
                   same_bits(&ref, &got, sizeof(ref)));
        check_true(tc.name + ": kastaun_identical cons",
                   same_bits(&ref_c, &got_c, sizeof(ref_c)));

        // methods_agree
        GRMHDPrimState nob{};
        GRMHDConsState nob_c{};
        bool nob_r = true;
        const bool nob_ok = Con2PrimDispatch::recover_with_fallback(
            pn, cons, Bcons, tc.g, tc.prim, nob, nob_c, nob_r);
        check_true(tc.name + ": noble ok", nob_ok && !nob_r);
        check_rel(tc.name + " agree rho", nob.rho, got.rho);
        check_rel(tc.name + " agree eps", nob.eps, got.eps);
        check_rel(tc.name + " agree velx", nob.velx, got.velx);
        check_rel(tc.name + " agree vely", nob.vely, got.vely);
        check_rel(tc.name + " agree velz", nob.velz, got.velz);
    }

    // noble_superluminal_S: |S| = 10 (tau + D). Kastaun clamps eps and
    // succeeds; Noble's cold (epsnegative) solve must give the same.
    for (const Real rho : {1e-8, 1e-3})
    {
        const GRMetricState g = flat_metric();
        const GRMHDPrimState truth = prim(rho, 0.1, 0, 0, 0, 0, 0, 0);
        GRMHDConsState cons{};
        Real Bcons[3];
        Con2PrimIdealGas::to_conserved(truth, g, cons, Bcons);
        cons.sconx = 10.0 * (cons.tau + cons.dens);

        GRMHDPrimState ko{}, no{};
        GRMHDConsState kc{}, nc{};
        bool kr = true, nr = true;
        const bool kok = Con2PrimDispatch::recover_with_fallback(
            pk, cons, Bcons, g, truth, ko, kc, kr);
        const bool nok = Con2PrimDispatch::recover_with_fallback(
            pn, cons, Bcons, g, truth, no, nc, nr);
        const std::string at = " rho=" + std::to_string(rho);
        check_true("noble_superluminal_S: kastaun ok" + at, kok && !kr);
        check_true("noble_superluminal_S: noble ok" + at, nok && !nr);
        check_tol("noble_superluminal_S rho" + at, no.rho, ko.rho, 1e-8);
        check_tol("noble_superluminal_S velx" + at, no.velx, ko.velx, 1e-8);
        check_true("noble_superluminal_S eps" + at, no.eps == ko.eps);
    }

    // atmosphere_fallback: the low-density reset / dense failure rule
    for (const Real rho : {1e-8, 1e-3})
    {
        const GRMetricState g = flat_metric();
        const GRMHDPrimState truth = prim(rho, 0.1, 0.2, 0, 0, 1e-4, 0, 0);
        GRMHDConsState cons{};
        Real Bcons[3];
        Con2PrimIdealGas::to_conserved(truth, g, cons, Bcons);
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
            Con2PrimIdealGas::to_conserved(out, g, want, Bw);
            check_true("atmosphere_fallback low: cons_out",
                       same_bits(&want, &cout, sizeof(want)));
        }
        else
        {
            check_true("atmosphere_fallback dense: returns false", !ok);
            check_true("atmosphere_fallback dense: no reset", !reset);
        }
    }

    // noble_too_fast (Review Focus 4): W ~ 3.2 > w_lim = sqrt(2)
    {
        const Con2PrimDispatch::Params pslow = make(Con2PrimMethod::Noble, 1.0);
        const GRMetricState g = flat_metric();
        const GRMHDPrimState truth = prim(1e-3, 0.1, 0.95, 0, 0, 0, 0, 0);
        GRMHDConsState cons{};
        Real Bcons[3];
        Con2PrimIdealGas::to_conserved(truth, g, cons, Bcons);
        GRMHDPrimState out{};
        GRMHDConsState cout{};
        bool reset = false;
        check_true("noble_too_fast: returns false",
                   !Con2PrimDispatch::recover_with_fallback(
                       pslow, cons, Bcons, g, truth, out, cout, reset));
    }

    // noble_fast_low_density: W > w_lim at low density is speed-limited
    // exactly like Kastaun (rho = d/w_lim, v scaled to v_lim), not reset
    // to the atmosphere (review finding)
    {
        const Con2PrimDispatch::Params ks = make(Con2PrimMethod::Kastaun, 1.0);
        const Con2PrimDispatch::Params ns = make(Con2PrimMethod::Noble, 1.0);
        const GRMetricState g = flat_metric();
        const GRMHDPrimState truth = prim(1e-7, 0.1, 0.95, 0.1, 0, 1e-5, 0, 0);
        GRMHDConsState cons{};
        Real Bcons[3];
        Con2PrimIdealGas::to_conserved(truth, g, cons, Bcons);
        GRMHDPrimState ko{}, no{};
        GRMHDConsState kc{}, nc{};
        bool kr = true, nr = true;
        const bool kok = Con2PrimDispatch::recover_with_fallback(
            ks, cons, Bcons, g, truth, ko, kc, kr);
        const bool nok = Con2PrimDispatch::recover_with_fallback(
            ns, cons, Bcons, g, truth, no, nc, nr);
        check_true("noble_fast_low_density: kastaun ok, no reset", kok && !kr);
        check_true("noble_fast_low_density: noble ok, no reset", nok && !nr);
        check_rel("noble_fast_low_density rho", no.rho, ko.rho);
        check_rel("noble_fast_low_density eps", no.eps, ko.eps);
        check_rel("noble_fast_low_density press", no.press, ko.press);
        check_rel("noble_fast_low_density velx", no.velx, ko.velx);
        check_rel("noble_fast_low_density vely", no.vely, ko.vely);
    }

    // parse
    {
        Con2PrimMethod m = Con2PrimMethod::Noble;
        check_true("parse kastaun", Con2PrimDispatch::method_from_string(
                                        "kastaun", m) &&
                                        m == Con2PrimMethod::Kastaun);
        check_true("parse noble",
                   Con2PrimDispatch::method_from_string("noble", m) &&
                       m == Con2PrimMethod::Noble);
        check_true("parse Noble rejected",
                   !Con2PrimDispatch::method_from_string("Noble", m));
        check_true("parse empty rejected",
                   !Con2PrimDispatch::method_from_string("", m));
        check_true("parse foo rejected",
                   !Con2PrimDispatch::method_from_string("foo", m));
    }

    if (failures == 0)
    {
        std::printf("ALL Con2PrimDispatch checks PASSED.\n");
        return 0;
    }
    std::printf("\n%d check(s) FAILED.\n", failures);
    return 1;
}

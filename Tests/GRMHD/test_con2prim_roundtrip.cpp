/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// Does the in-house con2prim engine (Con2PrimIdealGas.hpp, via the
// GRHydroCon2Prim wrapper) recover the Alfven-wave initial data exactly
// at t = 0? Originally written against the RePrimAnd-backed
// GRHydroCon2Prim (see planning/grete_reprimand_replacement_plan.md);
// kept unchanged as the primary compatibility gate for the native
// replacement, passing here with no edits to this file's tolerances is
// strong evidence the swap didn't regress the regime GReTe actually
// runs.
//
// Compiles with plain g++ against the minimal checked-in AMReX stand-ins
// in Tests/GRMHD/stub_amrex/ (no built AMReX/GRTeclyn/RePrimAnd required),
// possible now that GRHydroCon2Prim no longer links RePrimAnd.
// GRHydroCon2Prim.hpp's own `#include "GRMHDExternal.hpp"` still resolves
// to the *real* Source/GRMHD/GRMHDExternal.hpp (a same-directory quoted
// include always wins over anything on the -I path), which in turn
// includes GRTeclyn's CCZ4Geometry.hpp/Tensor.hpp; those two, not
// GRMHDExternal.hpp itself, are what's stood in for, via
// Tests/GRMHD/stub_amrex/Tensor.hpp and .../CCZ4Geometry.hpp (neither
// has a same-directory real counterpart to compete with, so the -I
// stand-ins are found correctly). This works for both translation units
// this test's build compiles (this file and
// Source/GRMHD/GRHydroCon2Prim.cpp; see run_con2prim_roundtrip_test.sh)
// without needing any per-file preprocessor shim.
//
// Build and run:  Tests/GRMHD/run_con2prim_roundtrip_test.sh

#include "GRHydroCon2Prim.hpp"

#include <cmath>
#include <cstdio>
#include <string>

using amrex::Real;

static int failures = 0;

static void check_close(const std::string &what, Real got, Real want, Real tol)
{
    const Real scale = std::fmax(1.0, std::fmax(std::fabs(got),
                                                std::fabs(want)));
    if (!(std::fabs(got - want) <= tol * scale))
    {
        std::printf("  FAIL %-26s got %+.17g want %+.17g  (rel %.3g)\n",
                    what.c_str(), got, want,
                    std::fabs(got - want) / scale);
        ++failures;
    }
}

// The parameters in Examples/AlfvenWave/params.txt.
static constexpr Real rho0        = 1.0;
static constexpr Real p0          = 1.0;
static constexpr Real B0          = 1.0;
static constexpr Real eta         = 1.0;
static constexpr Real adiab_gamma = 1.333333333333;
static constexpr int  kwave       = 1;

//! v_A^2, transcribed from AlfvenWaveInitialData's constructor.
static Real alfven_vA2()
{
    const Real h     = 1.0 + adiab_gamma / (adiab_gamma - 1.0) * p0 / rho0;
    const Real rhoh  = rho0 * h;
    const Real denom = rhoh + B0 * B0 * (1.0 + eta * eta);
    const Real ratio = 2.0 * eta * B0 * B0 / denom;
    const Real disc  = 1.0 - ratio * ratio;
    return (B0 * B0 / denom) / (0.5 * (1.0 + std::sqrt(disc)));
}

//! The primitive state at coordinate x, transcribed from
//! AlfvenWaveInitialData::operator().
static GRMHDPrimState alfven_prim_at(Real x)
{
    const Real vA = std::sqrt(alfven_vA2());
    const Real kx = kwave * x;

    GRMHDPrimState p{};
    p.rho   = rho0;
    p.press = p0;
    p.eps   = p0 / (rho0 * (adiab_gamma - 1.0));
    p.Bx    = B0;
    p.By    = eta * B0 * std::cos(kx);
    p.Bz    = eta * B0 * std::sin(kx);
    p.velx  = 0.0;
    p.vely  = -vA * p.By / B0;
    p.velz  = -vA * p.Bz / B0;
    return p;
}

static GRMetricState flat_metric()
{
    GRMetricState g{};
    g.alpha = 1.0;
    g.gxx = g.gyy = g.gzz = 1.0;
    return g;
}

int main()
{
    std::printf("con2prim round-trip on the Alfven-wave initial data\n\n");

    GRHydroCon2Prim::Params params{};
    params.gamma_ideal = adiab_gamma;
    params.rho_atmo    = 1.0e-10;
    params.rho_strict  = 1.0e-5;
    params.z_lim       = 100.0;
    params.b_lim       = 100.0;
    params.acc         = 1.0e-8;
    params.max_iter    = 100;

    const GRMetricState g = flat_metric();

    std::printf("v_A     = %.17g\n", std::sqrt(alfven_vA2()));
    {
        const GRMHDPrimState p = alfven_prim_at(0.0);
        const Real v2 = p.velx * p.velx + p.vely * p.vely + p.velz * p.velz;
        std::printf("v^2     = %.17g  (W = %.17g)\n", v2,
                    1.0 / std::sqrt(1.0 - v2));
        std::printf("eps     = %.17g\n", p.eps);
        std::printf("b^2/rho = %.17g\n\n",
                    (p.Bx * p.Bx + p.By * p.By + p.Bz * p.Bz) / p.rho);
    }

    // The 32 cell centres of the x-grid in params.txt: n_cell = 32 over
    // prob_extent 2*pi, cell-centred.
    const int n_cell = 32;
    const Real dx    = 6.283185307 / n_cell;

    int n_failed_recover = 0;
    for (const Con2PrimMethod method :
         {Con2PrimMethod::Kastaun, Con2PrimMethod::Noble})
    {
    params.method = method;
    const GRHydroCon2Prim c2p(params);
    const std::string mname =
        method == Con2PrimMethod::Kastaun ? "kastaun" : "noble";
    for (int i = 0; i < n_cell; ++i)
    {
        const Real x           = (i + 0.5) * dx;
        const GRMHDPrimState p = alfven_prim_at(x);

        GRMHDConsState cons{};
        Real Bcons[3] = {0.0, 0.0, 0.0};
        c2p.to_conserved(p, g, cons, Bcons);

        // Seed the Newton iteration with the exact answer, the friendliest
        // possible case. If recovery fails even from here, the conserved
        // state itself is inconsistent.
        GRMHDPrimState out{};
        const bool ok = c2p.recover(cons, Bcons, g, p, out);

        if (!ok)
        {
            ++n_failed_recover;
            if (n_failed_recover <= 3)
            {
                std::printf("  [%s] recover() FAILED at i=%d x=%.6f "
                            "(dens=%.6g tau=%.6g scon=%.6g,%.6g,%.6g)\n",
                            mname.c_str(), i, x, cons.dens, cons.tau, cons.sconx, cons.scony,
                            cons.sconz);
            }
            ++failures;
            continue;
        }

        const std::string at = " [" + mname + "] @i=" + std::to_string(i);
        // acc = 1e-8, so demand a little looser than that.
        const Real tol = 1.0e-7;
        check_close("rho" + at, out.rho, p.rho, tol);
        check_close("press" + at, out.press, p.press, tol);
        check_close("eps" + at, out.eps, p.eps, tol);
        check_close("velx" + at, out.velx, p.velx, tol);
        check_close("vely" + at, out.vely, p.vely, tol);
        check_close("velz" + at, out.velz, p.velz, tol);
        check_close("Bx" + at, out.Bx, p.Bx, tol);
        check_close("By" + at, out.By, p.By, tol);
        check_close("Bz" + at, out.Bz, p.Bz, tol);
    }
    }

    if (n_failed_recover > 0)
    {
        std::printf("\n%d of %d points failed recover().\n", n_failed_recover,
                    2 * n_cell);
    }
    if (failures == 0)
    {
        std::printf("\nRound-trip exact at all %d points, both methods.\n",
                    n_cell);
        return 0;
    }
    std::printf("\n%d check(s) FAILED.\n", failures);
    return 1;
}

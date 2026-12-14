/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// GRMHDPPLim.hpp (density positivity limiter + conserved-state projection,
// ported from RAKI's Raki_PPLim.h) and its use in
// SotonAFDFluid::add_flux_divergence.
//
//  1. limit(): RAKI's own unit cases, on five components.
//  2. project_cons_admissible(): the |S| >> tau + D cell from a BNS run is
//     clamped onto S^2 <= (D + tau)^2; tau gets the magnetic-energy floor;
//     an admissible state is untouched.
//  3. The sweep: a periodic 1D "stellar surface" (a static rho = 1e-3
//     polytrope next to a static 1e-14 atmosphere) advanced by one
//     forward-Euler step. Nothing moves, yet the AO(5,3) flux takes ~1% of
//     the mass out of the atmosphere cell next to each surface; a purely
//     numerical undershoot. With the floor at 0.995 x the atmosphere's dens,
//     the unlimited step crosses it and the limited one does not, only the
//     two surface faces are limited, and the update still telescopes.
//
// Build and run:  Tests/GRMHD/run_grmhd_pplim_test.sh

#include <AMReX_REAL.H>

// Same plain-data shim as test_afd_conservation.cpp: the real
// GRMHDExternal.hpp pulls in far more than stub_amrex/ stands in for.
#ifndef GRMHDEXTERNAL_HPP_
#define GRMHDEXTERNAL_HPP_
struct GRMHDPrimState
{
    amrex::Real rho, press, eps;
    amrex::Real velx, vely, velz;
    amrex::Real Bx, By, Bz;
};
struct GRMHDConsState
{
    amrex::Real dens;
    amrex::Real sconx, scony, sconz;
    amrex::Real tau;
};
using GRMHDConsFlux = GRMHDConsState;
struct GRMetricState
{
    amrex::Real alpha;
    amrex::Real betax, betay, betaz;
    amrex::Real gxx, gxy, gxz, gyy, gyz, gzz;
};
#endif

#ifndef AMREX_GPU_HOST_DEVICE
#define AMREX_GPU_HOST_DEVICE
#endif

#include "AFDAO5.hpp"
#include "SotonHLLE.hpp"
#include "GRMHDPPLim.hpp"
#include "SotonAFDFluid.hpp"
#include "SotonAFDTotalFlux.hpp"

#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>

using amrex::Real;

static int g_failures = 0;

static void check(bool ok, const char *what)
{
    std::printf("  [%s] %s\n", ok ? "PASS" : "FAIL", what);
    if (!ok)
        ++g_failures;
}

static void test_limit()
{
    Real lo[5] = {0, 1, 2, 3, 4}, hi[5] = {0.1, 2, 4, 6, 8};
    auto r = GRMHDPPLim::limit(1, 1, lo, hi, 1, 1e-12);
    check(r.ok && r.theta == 1 && hi[1] == 2,
          "limit: admissible high-order flux untouched");

    hi[0] = 10;
    r     = GRMHDPPLim::limit(1, 1, lo, hi, 1, 1e-12);
    check(r.ok && r.theta < 1 && 1 - hi[0] >= 1e-12 &&
              std::fabs(hi[1] - (1 + r.theta)) < 1e-14,
          "limit: outflow blended so the left cell stays >= floor");

    hi[0] = -10;
    r     = GRMHDPPLim::limit(1, 1, lo, hi, 1, 1e-12);
    check(r.ok && 1 + hi[0] >= 1e-12,
          "limit: inflow blended so the right cell stays >= floor");

    lo[0] = 2;
    check(!GRMHDPPLim::limit(1, 1, lo, hi, 1, 1e-12).ok,
          "limit: inadmissible LF flux is a failure, not clipped");

    lo[0] = 0;
    hi[0] = std::numeric_limits<Real>::quiet_NaN();
    check(!GRMHDPPLim::limit(1, 1, lo, hi, 1, 1e-12).ok,
          "limit: NaN flux is a failure");

    hi[0] = 10;
    r     = GRMHDPPLim::limit(1e-12, 1, lo, hi, 1, 1e-12);
    check(r.ok && r.theta == 0 && hi[0] == 0,
          "limit: cell already at the floor gets the LF flux (theta = 0)");

    // The unsplit 3D forward-Euler update is the average of six
    // admissible split updates.
    Real sum = 0;
    bool all_ok = true;
    for (int f = 0; f < 6; ++f)
    {
        Real h[5] = {(f % 2 ? -1 : 1) * 100., 0, 0, 0, 0};
        all_ok    = all_ok && GRMHDPPLim::limit(1, 1, lo, h, 0.6, 1e-12).ok;
        sum += 1 + (f % 2 ? 1 : -1) * 0.6 * h[0];
    }
    check(all_ok && sum / 6 >= 1e-12, "limit: 3D unsplit update bound");
}

static GRMetricState conformally_flat(Real psi4)
{
    GRMetricState g{};
    g.alpha = 0.84;
    g.gxx = g.gyy = g.gzz = psi4;
    return g;
}

static void test_projection()
{
    const GRMetricState g = conformally_flat(1.3971);
    const Real B0[3]      = {0, 0, 0};

    // The failing cell from a BNS run with rho_atmo = 1e-13.
    GRMHDConsState u{2.106e-13, 1.916e-9, 2.412e-17, 1.213e-16, 1.738e-24};
    const bool clamped = GRMHDPPLim::project_cons_admissible(u, B0, g);
    const Real S2      = (u.sconx * u.sconx + u.scony * u.scony +
                     u.sconz * u.sconz) / g.gxx;
    check(clamped && S2 <= (u.dens + u.tau) * (u.dens + u.tau) &&
              u.dens == 2.106e-13,
          "project: |S| >> tau + D clamped to S^2 <= (D + tau)^2, D kept");

    GRMHDConsState v{1e-3, 1e-5, 0, 0, 1e-4};
    const GRMHDConsState v0 = v;
    check(!GRMHDPPLim::project_cons_admissible(v, B0, g) &&
              v.dens == v0.dens && v.sconx == v0.sconx && v.tau == v0.tau,
          "project: admissible state untouched");

    const Real Bcons[3] = {1e-3, 0, 0};
    GRMHDConsState w{1e-6, 0, 0, 0, 0.0};
    GRMHDPPLim::project_cons_admissible(w, Bcons, g);
    const Real sqrtg = std::sqrt(g.gxx * g.gyy * g.gzz);
    check(std::fabs(w.tau - 0.5 * g.gxx * Bcons[0] * Bcons[0] / sqrtg) <
              1e-20,
          "project: tau floored at the magnetic energy sqrt(g) B^2 / 2");
}

// ---------------------------------------------------------------------------
//  1D periodic sweep along x on flat space.
// ---------------------------------------------------------------------------
namespace Surface
{
constexpr int N           = 64;
constexpr Real dx         = 0.1;
constexpr Real gamma_law  = 2.0;
constexpr Real K          = 100.0;
constexpr Real rho_star   = 1e-3;
constexpr Real rho_atmo   = 1e-14;

static GRMHDPrimState prim_at_index(int i)
{
    const int c = (i % N + N) % N;
    const bool inside = c >= N / 4 && c < 3 * N / 4;
    GRMHDPrimState p{};
    p.rho   = inside ? rho_star : rho_atmo;
    p.eps   = K * p.rho;
    p.press = (gamma_law - 1.0) * p.rho * p.eps;
    // Everything at rest.
    return p;
}

static GRMetricState flat()
{
    GRMetricState g{};
    g.alpha = 1.0;
    g.gxx = g.gyy = g.gzz = 1.0;
    return g;
}

static GRMHDConsState cons_at_index(int i)
{
    const auto sf =
        SotonHLLE::state_and_flux(prim_at_index(i), flat(), 0, gamma_law);
    return GRMHDConsState{sf.U[0], sf.U[1], sf.U[2], sf.U[3], sf.U[4]};
}

//! dens after one forward-Euler step with dt, per cell; `limited` and
//! `failures` from the limiter's counters; `sum`/`abs_sum` of d(dens)/dt.
static std::vector<Real> step(const GRMHDPPLim::Options &opt,
                              GRMHDPPLim::Counters &ctr, Real &sum,
                              Real &abs_sum)
{
    std::vector<Real> d_new(N);
    sum = abs_sum = 0;
    for (int c = 0; c < N; ++c)
    {
        auto prim_at = [&](int off) { return prim_at_index(c + off); };
        auto cons_at = [&](int off) { return cons_at_index(c + off); };
        auto pot_at  = [&](int, int, int)
        { return SotonAFDTotalFlux::SotonAFDVecPotState{}; };
        auto b_at = [&](int) { return SotonAFDTotalFlux::SotonAFDBField{}; };
        auto metric_at = [&](int) { return flat(); };
        const Real dxv[3] = {dx, dx, dx};
        Real rhs[5]       = {0, 0, 0, 0, 0};
        SotonAFDTotalFlux::SotonAFDDropCounters drops{0, 0};
        SotonAFDFluid::add_flux_divergence(0, dxv, prim_at, cons_at, pot_at,
                                           b_at, metric_at, gamma_law, false,
                                           rhs, &drops, opt, &ctr);
        d_new[c] = cons_at_index(c).dens + opt.dt * rhs[0];
        sum += rhs[0];
        abs_sum += std::fabs(rhs[0]);
    }
    return d_new;
}
} // namespace Surface

static void test_sweep()
{
    using namespace Surface;
    GRMHDPPLim::Options off{};
    off.dt         = 0.45 * dx; // q * a = 2 * 1 * 0.45 = 0.9 <= 1
    off.dimensions = 1;
    off.floor      = 0.995 * rho_atmo; // flat space: dens = rho at rest
    GRMHDPPLim::Options on = off;
    on.enabled             = true;

    GRMHDPPLim::Counters c_off{}, c_on{};
    Real s_off, a_off, s_on, a_on;
    const auto d_off = step(off, c_off, s_off, a_off);
    const auto d_on  = step(on, c_on, s_on, a_on);

    Real min_off = d_off[0], min_on = d_on[0];
    for (int c = 0; c < N; ++c)
    {
        min_off = std::fmin(min_off, d_off[c]);
        min_on  = std::fmin(min_on, d_on[c]);
    }
    std::printf("  min dens after one step: unlimited %.3e, limited %.3e;"
                " limited faces %llu\n",
                min_off, min_on, c_on.limited_faces);

    check(min_off < off.floor,
          "sweep: without the limiter dens undershoots the floor "
          "(test not vacuous)");
    check(min_on >= on.floor, "sweep: with the limiter dens stays >= floor");
    check(c_on.limited_faces == 2 && c_on.cfl_failures == 0 &&
              c_on.other_failures == 0,
          "sweep: exactly the two surface faces limited, no failures");
    check(c_off.limited_faces == 0, "sweep: disabled limiter does nothing");
    check(a_on > 0 && std::fabs(s_on) / a_on < 1e-13,
          "sweep: limited update still telescopes (conservative)");

    GRMHDPPLim::Options big = on;
    big.dt                  = 0.6 * dx; // q * a = 1.2 > 1
    GRMHDPPLim::Counters c_big{};
    Real s, a;
    step(big, c_big, s, a);
    check(c_big.cfl_failures > 0, "sweep: q * a > 1 is reported");
}

int main()
{
    std::printf("GRMHDPPLim::limit\n");
    test_limit();
    std::printf("GRMHDPPLim::project_cons_admissible\n");
    test_projection();
    std::printf("SotonAFDFluid::add_flux_divergence with the limiter\n");
    test_sweep();

    if (g_failures == 0)
        std::printf("\nAll GRMHDPPLim checks passed.\n");
    else
        std::printf("\n%d GRMHDPPLim check(s) FAILED.\n", g_failures);
    return g_failures == 0 ? 0 : 1;
}

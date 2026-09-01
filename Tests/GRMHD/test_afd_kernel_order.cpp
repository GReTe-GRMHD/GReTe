/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// ===========================================================================
// Design-order check for the AFD-WENO(5,3) kernels and for the fluid sweep
// built on them, plus the correction-drop paths.
//
// Build and run (from the GReTe repo root):
//   Tests/GRMHD/run_afd_kernel_order_test.sh
// or directly:
//   g++ -O2 -Wall -Wextra -g -DAMREX_DEBUG -I Tests/GRMHD/stub_amrex
//       -I Source/GRMHD -o /tmp/t Tests/GRMHD/test_afd_kernel_order.cpp && /tmp/t
//
// The refinement runs from dx = 0.4 to 0.1. The third derivative of
// `weno_bz_o5` divides by dx^3, so at smaller dx its roundoff (~eps*|f|/dx^3)
// hides the truncation error and the measured order is meaningless.
//
// On smooth data the WENO weights converge to the linear-optimal ones, so the
// expected orders are those of the centred stencils:
//     weno_recon_o5 face value (qL/qR) : 5
//     weno_recon_o5 dq0 (centre)       : 4
//     weno_bz_o5    d1 (at the edge)   : 4
//     weno_bz_o5    d3 (at the edge)   : 2
// The correction is -dx^2/24 d1 + 7 dx^4/5760 d3, so both terms carry an
// O(dx^6) error and the corrected flux stays 5th-order accurate.
//
// ASSERTIONS: AMREX_ALWAYS_ASSERT (active in every build type).
// ===========================================================================

#include <AMReX_REAL.H>

// The real GRMHDExternal.hpp pulls in CCZ4Geometry.hpp/Tensor.hpp, far beyond
// what Tests/GRMHD/stub_amrex/ stands in for.  Define the plain-data structs
// here, matching Source/GRMHD/GRMHDExternal.hpp:31-60 exactly; its own include
// guard then makes the #include in the AFD headers a no-op.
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
// SotonHLLE.hpp first: in a real build GRMHDExternal.hpp includes it at its
// end, but this file short-circuits that header (see above), so GRMHD_HLLE
// must be declared before SotonAFDFluid.hpp's non-dependent call to it.
#include "SotonHLLE.hpp"
#include "SotonAFDFluid.hpp"
#include "SotonAFDTotalFlux.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>

#ifndef AMREX_ALWAYS_ASSERT
#define AMREX_ALWAYS_ASSERT(cond)                                             \
    do {                                                                      \
        if (!(cond))                                                          \
        {                                                                     \
            std::fprintf(stderr,                                              \
                         "AMREX_ALWAYS_ASSERT FAILED: %s  at %s:%d\n", #cond, \
                         __FILE__, __LINE__);                                 \
            std::abort();                                                     \
        }                                                                     \
    } while (0)
#endif

using Real = amrex::Real;

static int g_failures = 0;

// ---------------------------------------------------------------------------
// Least-squares slope of log|err| against log(dx): the measured order.
// ---------------------------------------------------------------------------
static Real fitted_order(const Real *dx, const Real *err, int n)
{
    Real sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
    for (int i = 0; i < n; ++i)
    {
        const Real X = std::log(dx[i]);
        const Real Y = std::log(err[i]);
        sx += X;
        sy += Y;
        sxx += X * X;
        sxy += X * Y;
    }
    return (n * sxy - sx * sy) / (n * sxx - sx * sx);
}

static void report_order(const char *what, const Real *dx, const Real *err,
                         int n, Real design, Real tol)
{
    const Real p = fitted_order(dx, err, n);
    std::printf("  %-34s design %.0f  measured %6.3f   errs:", what, design, p);
    for (int i = 0; i < n; ++i)
        std::printf(" %.3e", err[i]);
    std::printf("\n");
    if (!(std::fabs(p - design) <= tol))
    {
        std::fprintf(stderr,
                     "  FAIL %s: measured order %.4f, design %.0f, tol %.2f\n",
                     what, p, design, tol);
        ++g_failures;
    }
}

// ===========================================================================
//                    PART A, the two kernels, in isolation
// ===========================================================================
// A smooth, non-symmetric test function.  Wavenumbers are kept below ~1.3 so
// that k*dx <= 0.52 at the coarsest point: the asymptotic regime must already
// have been entered at dx = 0.4, or the fitted slope means nothing.
static Real f_test(Real x)
{
    return std::sin(x) + 0.5 * std::cos(0.8 * x) + 0.25 * std::sin(1.3 * x);
}
static Real f_d1(Real x)
{
    return std::cos(x) - 0.4 * std::sin(0.8 * x) + 0.325 * std::cos(1.3 * x);
}
static Real f_d3(Real x)
{
    return -std::cos(x) + 0.4 * 0.64 * std::sin(0.8 * x) -
           0.325 * 1.69 * std::cos(1.3 * x);
}

static void part_a_kernel_orders()
{
    std::printf("PART A -- kernel design order (evaluated at dx = "
                "0.4 .. 0.1, NOT 0.05; see the header)\n");

    constexpr int nlev      = 5;
    const Real dxs[nlev]    = {0.4, 0.32, 0.25, 0.16, 0.1};
    const Real x0           = 0.37; // deliberately off any symmetry point

    Real e_qL[nlev], e_qR[nlev], e_dq0[nlev], e_d1[nlev], e_d3[nlev];

    for (int L = 0; L < nlev; ++L)
    {
        const Real dx = dxs[L];

        Real q[5];
        for (int m = -2; m <= 2; ++m)
            q[m + 2] = f_test(x0 + m * dx);

        Real qL = 0.0, qR = 0.0, dq0 = 0.0;
        AFDAO5::weno_recon_o5(&q[2], dx, &qL, &qR, &dq0);

        e_qL[L]  = std::fabs(qL - f_test(x0 - 0.5 * dx));
        e_qR[L]  = std::fabs(qR - f_test(x0 + 0.5 * dx));
        e_dq0[L] = std::fabs(dq0 - f_d1(x0));

        // weno_bz_o5 targets the edge immediately to the right of f[0], i.e.
        // x0 + dx/2, and reads f[-1..2].
        Real ddf[2];
        AFDAO5::weno_bz_o5(&q[2], dx, ddf);
        e_d1[L] = std::fabs(ddf[0] - f_d1(x0 + 0.5 * dx));
        e_d3[L] = std::fabs(ddf[1] - f_d3(x0 + 0.5 * dx));
    }

    // Tolerance on the fitted slope: 0.35 for the reconstruction quantities
    // (the nonlinear weights leave an O(dx^{p+1}) residue that tilts the fit
    // slightly), 0.5 for d3, whose own magnitude is only O(dx^2) so its
    // relative conditioning is the worst of the five.
    report_order("weno_recon_o5 qL (face value)", dxs, e_qL, nlev, 5.0, 0.35);
    report_order("weno_recon_o5 qR (face value)", dxs, e_qR, nlev, 5.0, 0.35);
    report_order("weno_recon_o5 dq0 (centre)", dxs, e_dq0, nlev, 4.0, 0.35);
    report_order("weno_bz_o5 d1 (edge)", dxs, e_d1, nlev, 4.0, 0.35);
    report_order("weno_bz_o5 d3 (edge)", dxs, e_d3, nlev, 2.0, 0.5);
}

// ===========================================================================
//                PART B, the LU-rejection drop path is actually executed
// ===========================================================================
// The LU-drop counter is only reached on a degenerate state, which no other
// test manufactures.  An untested error
// path is how a silent order loss hides, so this drives the guard for real
// and checks both counters and that G comes back exactly zero.
static GRMetricState flat_metric()
{
    GRMetricState g{};
    g.alpha = 1.0;
    g.betax = g.betay = g.betaz = 0.0;
    g.gxx = g.gyy = g.gzz = 1.0;
    g.gxy = g.gxz = g.gyz = 0.0;
    return g;
}

static void part_b_drop_paths()
{
    std::printf("PART B -- LU-rejection / non-finite-G drop paths (counter increment "
                "coverage)\n");
    namespace TF = SotonAFDTotalFlux;
    const Real gamma        = 5.0 / 3.0;
    const GRMetricState g   = flat_metric();
    TF::SotonAFDVecPotState upot{};
    upot.A[0] = 0.1;
    upot.A[1] = -0.2;
    upot.A[2] = 0.3;
    upot.Psi  = 0.05;

    TF::SotonAFDDerivatives d{};
    for (int i = 0; i < 5; ++i)
        d.dU_H[i] = 0.1 * (i + 1);
    for (int i = 0; i < 4; ++i)
        d.dU_A[i] = -0.07 * (i + 1);
    for (int i = 0; i < 3; ++i)
        d.dB[i] = 0.03 * (i + 1);
    for (int i = 0; i < 10; ++i)
        d.dg[i] = 0.01 * (i + 1);

    // --- a healthy state first: the guard must not fire, or the negative
    //     result below would be vacuous. -----------------------------------
    {
        GRMHDPrimState p{};
        p.rho  = 1.0;
        p.eps  = 0.5;
        p.press = (gamma - 1.0) * p.rho * p.eps;
        p.velx = 0.2;
        p.vely = -0.1;
        p.velz = 0.15;
        p.Bx   = 0.3;
        p.By   = -0.2;
        p.Bz   = 0.4;
        GRMHDConsState c{};
        TF::SotonAFDDropCounters ctr{0, 0};
        const unsigned long long lu_before =
            SotonAFDJacobian::soton_afd_jacobian_lu_drops();
        Real G[9];
        const bool ok = TF::soton_afd_total_flux_derivative(
            p, c, g, upot, 0, gamma, d, G, &ctr);
        std::printf("  healthy state: ok=%d  lu_drops=%llu  nonfinite=%llu\n",
                    static_cast<int>(ok), ctr.lu_drops, ctr.nonfinite_drops);
        AMREX_ALWAYS_ASSERT(ok);
        AMREX_ALWAYS_ASSERT(ctr.lu_drops == 0);
        AMREX_ALWAYS_ASSERT(ctr.nonfinite_drops == 0);
        AMREX_ALWAYS_ASSERT(SotonAFDJacobian::soton_afd_jacobian_lu_drops() ==
                            lu_before);
        bool any_nonzero = false;
        for (int r = 0; r < 9; ++r)
            if (G[r] != 0.0)
                any_nonzero = true;
        AMREX_ALWAYS_ASSERT(any_nonzero); // vacuity guard
    }

    // --- a genuinely degenerate state: rho -> 0 at fixed eps.  M = dU_H/dP
    //     then has a column of magnitude ~rho against entries of O(1) coming
    //     from the (rho-independent) magnetic terms, so its pivots fall below
    //     the condition floor and the LU check must reject.  This is a state the
    //     physics can reach, which is exactly why it is a runtime drop and not
    //     an assert. --------------------------------------------------------
    {
        GRMHDPrimState p{};
        p.rho   = 1.0e-22;
        p.eps   = 0.5;
        p.press = (gamma - 1.0) * p.rho * p.eps;
        p.velx  = 0.2;
        p.vely  = -0.1;
        p.velz  = 0.15;
        p.Bx    = 0.3;
        p.By    = -0.2;
        p.Bz    = 0.4;
        GRMHDConsState c{};
        TF::SotonAFDDropCounters ctr{0, 0};
        const unsigned long long lu_before =
            SotonAFDJacobian::soton_afd_jacobian_lu_drops();
        Real G[9];
        for (int r = 0; r < 9; ++r)
            G[r] = 12345.0; // must be overwritten with exact zeros
        const bool ok = TF::soton_afd_total_flux_derivative(
            p, c, g, upot, 0, gamma, d, G, &ctr);
        const unsigned long long lu_after =
            SotonAFDJacobian::soton_afd_jacobian_lu_drops();
        std::printf("  rho=%.1e   : ok=%d  ctr.lu_drops=%llu  "
                    "host lu_drops %llu -> %llu\n",
                    p.rho, static_cast<int>(ok), ctr.lu_drops, lu_before,
                    lu_after);
        AMREX_ALWAYS_ASSERT(!ok);              // the correction was dropped
        AMREX_ALWAYS_ASSERT(ctr.lu_drops == 1); // LU-rejection counter (device path)
        AMREX_ALWAYS_ASSERT(ctr.nonfinite_drops == 0);
        AMREX_ALWAYS_ASSERT(lu_after == lu_before + 1); // host-side mirror counter
        for (int r = 0; r < 9; ++r)
            AMREX_ALWAYS_ASSERT(G[r] == 0.0); // exactly zero, not small
    }

    // --- non-finite G drop: a non-finite G with an accepted LU.  Feeding a non-finite
    //     derivative is the only way to reach this branch without corrupting
    //     the Jacobian itself; it is the same branch a NaN arriving from a
    //     neighbouring block would take. -----------------------------------
    {
        GRMHDPrimState p{};
        p.rho   = 1.0;
        p.eps   = 0.5;
        p.press = (gamma - 1.0) * p.rho * p.eps;
        p.velx  = 0.2;
        p.vely  = -0.1;
        p.velz  = 0.15;
        p.Bx    = 0.3;
        p.By    = -0.2;
        p.Bz    = 0.4;
        GRMHDConsState c{};
        TF::SotonAFDDropCounters ctr{0, 0};
        TF::SotonAFDDerivatives bad = d;
        bad.dU_H[2]                 = std::nan("");
        Real G[9];
        for (int r = 0; r < 9; ++r)
            G[r] = 12345.0;
        const bool ok = TF::soton_afd_total_flux_derivative(
            p, c, g, upot, 0, gamma, bad, G, &ctr);
        std::printf("  NaN in d_i U_H: ok=%d  ctr.nonfinite_drops=%llu\n",
                    static_cast<int>(ok), ctr.nonfinite_drops);
        AMREX_ALWAYS_ASSERT(!ok);
        AMREX_ALWAYS_ASSERT(ctr.nonfinite_drops == 1);
        AMREX_ALWAYS_ASSERT(ctr.lu_drops == 0);
        for (int r = 0; r < 9; ++r)
            AMREX_ALWAYS_ASSERT(G[r] == 0.0);
    }
}

// ===========================================================================
//              PART C, sweep-level order, against an analytic reference
// ===========================================================================
// A manufactured smooth 1-D state along x.  Everything (primitives, metric
// and vector potential) is an analytic function of x alone, so
//   * the exact answer is -d_x F^x(x), obtained by differentiating the same
//     closed-form flux SotonHLLE::state_and_flux evaluates, with an 8th-order
//     central difference at h = 1e-3 (truncation ~1e-24, roundoff ~1e-13,
//     both far below the discretisation errors measured here);
//   * B is consistent with curl(A): with A = (0, a(x), b(x)),
//     B = (0, -b'(x), a'(x)) exactly, so the block-(2) coupling is exercised
//     rather than being silently zero.
// This is a genuine reference, not self-convergence.
namespace Manufactured
{
static Real a_of(Real x) { return 0.30 * std::sin(0.9 * x) + 0.10 * x; }
static Real ap_of(Real x) { return 0.27 * std::cos(0.9 * x) + 0.10; }
static Real b_of(Real x) { return 0.20 * std::cos(1.1 * x); }
static Real bp_of(Real x) { return -0.22 * std::sin(1.1 * x); }
static Real psi_of(Real x) { return 0.05 * std::sin(0.7 * x); }

static GRMHDPrimState prim(Real x)
{
    GRMHDPrimState p{};
    p.rho   = 1.0 + 0.20 * std::sin(x);
    p.eps   = 0.8 + 0.15 * std::cos(0.8 * x);
    p.press = (5.0 / 3.0 - 1.0) * p.rho * p.eps;
    p.velx  = 0.15 * std::sin(1.1 * x);
    p.vely  = 0.10 * std::cos(0.9 * x);
    p.velz  = -0.08 * std::sin(0.7 * x);
    p.Bx    = 0.0;        // eps^{xjk} d_j A_k with A = A(x) only
    p.By    = -bp_of(x);  // = d_z A_x - d_x A_z
    p.Bz    = ap_of(x);   // = d_x A_y - d_y A_x
    return p;
}

//! When false the metric is constant in x, which isolates the sweep from the
//! one 4th-order ingredient it contains (the face-metric interpolation);
//! see part_c_sweep_order().
static bool g_metric_varies = true;

static GRMetricState metric(Real x)
{
    GRMetricState g{};
    if (!g_metric_varies)
    {
        g.alpha = 1.05;
        g.betax = 0.04;
        g.betay = -0.03;
        g.betaz = 0.02;
        g.gxx   = 1.06;
        g.gyy   = 1.05;
        g.gzz   = 1.04;
        g.gxy   = 0.03;
        g.gxz   = 0.02;
        g.gyz   = 0.025;
        return g;
    }
    g.alpha = 1.0 + 0.05 * std::sin(0.6 * x);
    g.betax = 0.04 * std::cos(0.5 * x);
    g.betay = -0.03 * std::sin(0.4 * x);
    g.betaz = 0.02 * std::cos(0.7 * x);
    g.gxx   = 1.0 + 0.06 * std::sin(0.5 * x);
    g.gyy   = 1.0 + 0.05 * std::cos(0.6 * x);
    g.gzz   = 1.0 + 0.04 * std::sin(0.7 * x);
    g.gxy   = 0.03 * std::sin(0.4 * x);
    g.gxz   = 0.02 * std::cos(0.5 * x);
    g.gyz   = 0.025 * std::sin(0.3 * x);
    return g;
}

static GRMHDConsState cons(Real x)
{
    const auto sf = SotonHLLE::state_and_flux(prim(x), metric(x), 0, 5.0 / 3.0);
    GRMHDConsState c{};
    Real *const out = reinterpret_cast<Real *>(&c);
    for (int n = 0; n < 5; ++n)
        out[n] = sf.U[n];
    return c;
}

static void flux(Real x, Real F[5])
{
    const auto sf = SotonHLLE::state_and_flux(prim(x), metric(x), 0, 5.0 / 3.0);
    for (int n = 0; n < 5; ++n)
        F[n] = sf.F[n];
}

//! -d_x F^x, by an 8th-order central difference of the analytic flux.
static void exact_rhs(Real x, Real rhs[5])
{
    const Real h        = 1.0e-3;
    const Real w[4]     = {4.0 / 5.0, -1.0 / 5.0, 4.0 / 105.0, -1.0 / 280.0};
    Real acc[5]         = {0.0, 0.0, 0.0, 0.0, 0.0};
    for (int k = 1; k <= 4; ++k)
    {
        Real Fp[5], Fm[5];
        flux(x + k * h, Fp);
        flux(x - k * h, Fm);
        for (int n = 0; n < 5; ++n)
            acc[n] += w[k - 1] * (Fp[n] - Fm[n]);
    }
    for (int n = 0; n < 5; ++n)
        rhs[n] = -acc[n] / h;
}
} // namespace Manufactured

//! One convergence sweep.  `varying_metric` selects the manufactured
//! background; `err` receives the max-row relative error at each dx.
static void run_sweep_convergence(bool varying_metric, const Real *dxs,
                                  int nlev, Real *err)
{
    namespace M  = Manufactured;
    namespace TF = SotonAFDTotalFlux;
    const Real x0    = 0.31;
    const Real gamma = 5.0 / 3.0;

    M::g_metric_varies = varying_metric;
    Real ref[5];
    M::exact_rhs(x0, ref);

    for (int L = 0; L < nlev; ++L)
    {
        const Real h     = dxs[L];
        const Real dx[3] = {h, h, h};

        // The manufactured state is a function of x only, so the transverse
        // offsets of pot_at change nothing when j != 0, which is the correct
        // physical statement here (d_y and d_z of A vanish), not a shortcut.
        auto prim_at   = [&](int off) { return M::prim(x0 + off * h); };
        auto cons_at   = [&](int off) { return M::cons(x0 + off * h); };
        auto metric_at = [&](int off) { return M::metric(x0 + off * h); };
        auto pot_at    = [&](int off, int j, int off_j)
        {
            const Real x = x0 + (off + (j == 0 ? off_j : 0)) * h;
            TF::SotonAFDVecPotState u{};
            u.A[0] = 0.0;
            u.A[1] = M::a_of(x);
            u.A[2] = M::b_of(x);
            u.Psi  = M::psi_of(x);
            return u;
        };
        // The materialised cached B the sweep now differences for d_i B: the
        // manufactured prim's own B^i, which is curl(A) for this A(x) profile
        // (exactly what GRMHDRHS.cpp Pass 1 writes into the cache).
        auto bcached_at = [&](int off)
        {
            const auto p = M::prim(x0 + off * h);
            TF::SotonAFDBField b{};
            b.B[0] = p.Bx;
            b.B[1] = p.By;
            b.B[2] = p.Bz;
            return b;
        };

        TF::SotonAFDDropCounters ctr{0, 0};
        Real rhs[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
        SotonAFDFluid::add_flux_divergence(0, dx, prim_at, cons_at, pot_at,
                                           bcached_at, metric_at, gamma,
                                           /*force_minmod=*/false, rhs, &ctr);
        // Vacuity guard: a run in which the correction was dropped everywhere
        // would be measuring the uncorrected scheme.
        AMREX_ALWAYS_ASSERT(ctr.lu_drops == 0);
        AMREX_ALWAYS_ASSERT(ctr.nonfinite_drops == 0);

        Real e = 0.0, scale = 0.0;
        for (int n = 0; n < 5; ++n)
        {
            const Real dif = std::fabs(rhs[n] - ref[n]);
            if (dif > e)
                e = dif;
            if (std::fabs(ref[n]) > scale)
                scale = std::fabs(ref[n]);
        }
        AMREX_ALWAYS_ASSERT(scale > 1.0e-3); // the reference is not trivially 0
        err[L] = e / scale;
    }
    M::g_metric_varies = true;
}

static void part_c_sweep_order()
{
    std::printf("PART C -- sweep-level order of "
                "SotonAFDFluid::add_flux_divergence, against an ANALYTIC "
                "reference\n");

    // Coarse table, reported only: at dx >= 0.2 the manufactured state is not
    // yet in the asymptotic regime (the fitted slope there comes out above
    // design, ~7, because the leading term has not taken over).  Printed so
    // that nobody re-derives that surprise from scratch.
    {
        constexpr int nc     = 4;
        const Real dxc[nc]   = {0.4, 0.32, 0.25, 0.2};
        Real ec[nc];
        run_sweep_convergence(true, dxc, nc, ec);
        std::printf("  pre-asymptotic (dx 0.4..0.2), REPORTED, not enforced: "
                    "slope %.3f  errs:", fitted_order(dxc, ec, nc));
        for (int i = 0; i < nc; ++i)
            std::printf(" %.3e", ec[i]);
        std::printf("\n");
    }

    // Two backgrounds, both with expected order 5: a constant metric and a
    // varying one. For the varying metric this relies on the 6th-order face
    // metric (`SotonAFDFaceGeometry::face_metric_o6`); with the 4th-order one
    // the divergence is limited to O(dx^4) and this check fails.
    constexpr int nlev   = 6;
    const Real dxs[nlev] = {0.125, 0.1, 0.08, 0.064, 0.05, 0.04};

    Real err_flat[nlev];
    run_sweep_convergence(false, dxs, nlev, err_flat);
    report_order("sweep, x-independent metric", dxs, err_flat, nlev, 5.0, 0.35);

    Real err_curved[nlev];
    run_sweep_convergence(true, dxs, nlev, err_curved);
    report_order("sweep, x-dependent metric", dxs, err_curved, nlev, 5.0, 0.35);
}

int main()
{
    std::printf("=== AFD kernel / sweep design-order test ===\n");
    part_a_kernel_orders();
    part_b_drop_paths();
    part_c_sweep_order();
    if (g_failures != 0)
    {
        std::fprintf(stderr, "\n%d ORDER CHECK(S) FAILED\n", g_failures);
        return 1;
    }
    std::printf("\nALL ORDER CHECKS PASSED\n");
    return 0;
}

/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// Design-order check for AFDAO5::afd_deriv_o5 against AFDAO5::weno_deriv_o5.
//
// weno_deriv_o5 returns dq0, the centred derivative of the AO(5,3)
// reconstruction. Its design order is 4 and cannot be better: a 5-point
// centred stencil admits no 5th-order first derivative. (The face VALUES
// qL/qR reach 5 because they are interpolations, not derivatives,
// Tests/GRMHD/test_afd_kernel_order.cpp verifies both symbolically.)
//
// This matters in practice: with B = curl(A) built from weno_deriv_o5, the
// whole Alfven-wave evolution converges at 4th order even though the
// isolated fluid sweep is 5th. afd_deriv_o5 recovers 5th
// order from the same 5-point reconstruction by differencing the 5th-order
// face values and cancelling the leading truncation terms with AO(5,3)'s
// correction series, at the cost of a wider stencil, q[-5..+4].
//
// Build and run:  Tests/GRMHD/run_afd_deriv_order_test.sh

#include <AMReX_REAL.H>
#ifndef AMREX_GPU_DEVICE
#define AMREX_GPU_DEVICE
#endif
#ifndef AMREX_GPU_HOST_DEVICE
#define AMREX_GPU_HOST_DEVICE
#endif
#ifndef AMREX_FORCE_INLINE
#define AMREX_FORCE_INLINE
#endif

#include "AFDAO5.hpp"

#include <cmath>
#include <cstdio>
#include <vector>

using amrex::Real;

static int failures = 0;

//! Least-squares slope of log(err) against log(dx).
static Real fitted_order(const int *ns, const Real *err, int n)
{
    Real sx = 0.0, sy = 0.0;
    for (int i = 0; i < n; ++i)
    {
        sx += std::log(1.0 / ns[i]);
        sy += std::log(err[i]);
    }
    const Real mx = sx / n, my = sy / n;
    Real num = 0.0, den = 0.0;
    for (int i = 0; i < n; ++i)
    {
        const Real dxl = std::log(1.0 / ns[i]) - mx;
        num += dxl * (std::log(err[i]) - my);
        den += dxl * dxl;
    }
    return num / den;
}

static void report(const char *what, const int *ns, const Real *err, int n,
                   Real design, Real tol)
{
    const Real p = fitted_order(ns, err, n);
    std::printf("  %-34s measured %.4f, design %.0f\n", what, p, design);
    if (!(std::fabs(p - design) <= tol))
    {
        std::printf("  FAIL %s: measured %.4f, design %.0f, tol %.2f\n", what,
                    p, design, tol);
        ++failures;
    }
}

int main()
{
    std::printf("AFD derivative design order\n\n");

    // A smooth periodic function, sampled at cell centres over [0, 2 pi).
    // Resolutions are kept coarse enough that weno_bz_o5's dx^-3 roundoff
    // floor stays far below the truncation error, the same conditioning
    // caveat test_afd_kernel_order.cpp documents at length.
    const int ns[] = {16, 32, 64, 128, 256};
    const int nlev = 5;
    Real e_plain[nlev];
    Real e_afd[nlev];

    for (int l = 0; l < nlev; ++l)
    {
        const int n    = ns[l];
        const Real dx  = 2.0 * M_PI / n;
        const int ghost = 10; // > afd_deriv_reach_lo, with room to spare

        std::vector<Real> f(n + 2 * ghost);
        for (int j = 0; j < n + 2 * ghost; ++j)
        {
            f[j] = std::sin((j - ghost + 0.5) * dx);
        }

        Real worst_plain = 0.0;
        Real worst_afd   = 0.0;
        for (int i = 0; i < n; ++i)
        {
            const int j    = i + ghost;
            const Real x   = (i + 0.5) * dx;
            const Real want = std::cos(x);
            worst_plain = std::fmax(
                worst_plain,
                std::fabs(AFDAO5::weno_deriv_o5(&f[j], dx) - want));
            worst_afd = std::fmax(
                worst_afd, std::fabs(AFDAO5::afd_deriv_o5(&f[j], dx) - want));
        }
        e_plain[l] = worst_plain;
        e_afd[l]   = worst_afd;
    }

    std::printf("%6s %14s %14s\n", "N", "weno_deriv_o5", "afd_deriv_o5");
    for (int l = 0; l < nlev; ++l)
    {
        std::printf("%6d %14.4e %14.4e\n", ns[l], e_plain[l], e_afd[l]);
    }
    std::printf("\n");

    report("weno_deriv_o5 (centre dq0)", ns, e_plain, nlev, 4.0, 0.2);
    report("afd_deriv_o5 (flux-difference)", ns, e_afd, nlev, 5.0, 0.2);

    // The whole point: the AFD form must actually be more accurate, not just
    // steeper on a log-log fit.
    if (!(e_afd[nlev - 1] < e_plain[nlev - 1]))
    {
        std::printf("  FAIL afd_deriv_o5 is not more accurate at the finest "
                    "resolution\n");
        ++failures;
    }

    if (failures == 0)
    {
        std::printf("\nAll AFD derivative order checks passed.\n");
        return 0;
    }
    std::printf("\n%d check(s) FAILED.\n", failures);
    return 1;
}

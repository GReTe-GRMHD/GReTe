/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// Kernel identities and monotonicity for AFDAO5::minmod_recon_o2.
// Build and run:  Tests/GRMHD/run_afd_minmod_test.sh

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

using amrex::Real;
static int failures = 0;

static void check(bool ok, const char *what)
{
    std::printf("%-58s %s\n", what, ok ? "ok" : "FAIL");
    if (!ok)
        ++failures;
}

int main()
{
    // 1. minmod2 truth table
    check(AFDAO5::minmod2(2.0, 3.0) == 2.0, "minmod2 same sign -> smaller mag");
    check(AFDAO5::minmod2(-2.0, -3.0) == -2.0, "minmod2 same sign negative");
    check(AFDAO5::minmod2(2.0, -3.0) == 0.0, "minmod2 opposite sign -> 0");
    check(AFDAO5::minmod2(0.0, 3.0) == 0.0, "minmod2 zero arg -> 0");

    // 2. exact on a linear field q(x) = 3 + 2x, dx = 0.5, centre at x=0
    {
        const Real dx = 0.5;
        Real q[3] = {3.0 - 2.0 * dx, 3.0, 3.0 + 2.0 * dx};
        Real qL = 0, qR = 0, d = 0;
        AFDAO5::minmod_recon_o2(&q[1], dx, &qL, &qR, &d);
        check(std::fabs(d - 2.0) < 1e-13, "linear field: dq0 == slope");
        check(std::fabs(qL - (3.0 - dx)) < 1e-13, "linear field: qL");
        check(std::fabs(qR - (3.0 + dx)) < 1e-13, "linear field: qR");
    }

    // 3. monotonicity at a jump: q = {1, 1, -1}. No new extremum.
    {
        const Real dx = 1.0;
        Real q[3] = {1.0, 1.0, -1.0};
        Real qL = 0, qR = 0, d = 0;
        AFDAO5::minmod_recon_o2(&q[1], dx, &qL, &qR, &d);
        const Real lo = -1.0, hi = 1.0;
        check(qL >= lo - 1e-13 && qL <= hi + 1e-13, "jump: qL in [min,max]");
        check(qR >= lo - 1e-13 && qR <= hi + 1e-13, "jump: qR in [min,max]");
        // slopes {0, -2} -> minmod 0 -> flat reconstruction
        check(std::fabs(qL - 1.0) < 1e-13 && std::fabs(qR - 1.0) < 1e-13,
              "jump: opposite slopes -> flat");
    }

    // 4. second-order on a smooth field: q(x) = sin(x). Refine dx, expect ~2.
    {
        const int ns[3] = {40, 80, 160};
        Real err[3];
        for (int i = 0; i < 3; ++i)
        {
            const Real dx = 1.0 / ns[i];
            const Real x0 = 0.7;
            Real q[3] = {std::sin(x0 - dx), std::sin(x0), std::sin(x0 + dx)};
            Real qL = 0, qR = 0, d = 0;
            AFDAO5::minmod_recon_o2(&q[1], dx, &qL, &qR, &d);
            err[i] = std::fabs(qR - std::sin(x0 + 0.5 * dx));
        }
        const Real p = std::log(err[0] / err[2]) / std::log(4.0);
        std::printf("smooth qR order ~ %.2f\n", p);
        check(p > 1.7, "smooth field: qR at least ~2nd order");
    }

    std::printf(failures ? "\nFAILED (%d)\n" : "\nPASSED\n", failures);
    return failures ? 1 : 0;
}

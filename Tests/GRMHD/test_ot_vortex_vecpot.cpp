/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// Checks the closed-form vector potential OTVortexInitialData.hpp uses for
// the relativistic Orszag-Tang vortex: does curl(Avec), evaluated with
// periodic ghost filling (as amr.n_cell's periodic domain does), reproduce
// the standard OT vortex magnetic field
//
//     B_x = -sin(y),   B_y = sin(2x),   B_z = 0
//
// (Beckwith & Stone 2011 sec 4.8; Del Zanna et al. 2007 ECHO paper sec 4.3;
// Mignone & Bodo 2006; B0 = 1, no 4*pi factor)?
//
// Both components of B have zero mean over the domain, so a periodic vector
// potential exists and no ComputeBFromA::BackgroundField is needed (compare
// Tests/GRMHD/test_bfroma_periodic.cpp).
//
//   A_z(x, y) = cos(y) + 0.5 * cos(2x),   A_x = A_y = 0
//
//   d(A_z)/dy =  -sin(y)          =  B_x                     (correct sign)
//  -d(A_z)/dx =  sin(2x)          =  B_y                     (correct sign)
//
// Build and run:  Tests/GRMHD/run_ot_vortex_vecpot_test.sh

#include <AMReX_REAL.H>

#ifndef AMREX_GPU_HOST_DEVICE
#define AMREX_GPU_HOST_DEVICE
#endif
#ifndef AMREX_GPU_DEVICE
#define AMREX_GPU_DEVICE
#endif
#ifndef AMREX_FORCE_INLINE
#define AMREX_FORCE_INLINE
#endif

#include "ComputeBFromA.hpp"

#include <cmath>
#include <cstdio>
#include <string>

using amrex::Real;

static int failures = 0;

static void check_close(const std::string &what, Real got, Real want,
                        Real tol = 1.0e-10)
{
    const Real scale =
        std::fmax(1.0, std::fmax(std::fabs(got), std::fabs(want)));
    if (!(std::fabs(got - want) <= tol * scale))
    {
        std::printf("  FAIL %-30s got %+.12g want %+.12g\n", what.c_str(), got,
                    want);
        ++failures;
    }
}

// Grid: n_cell = 64 64 8 over prob_extent = 2*pi, 2*pi, thin; see
// Examples/OTVortex/params.txt.
static constexpr int  nx = 64, ny = 64;
static constexpr Real Lx = 6.283185307179586;
static constexpr Real dx = Lx / nx;

static Real coord(int i) { return (i + 0.5) * dx; }
static int  wrap(int i, int n) { return ((i % n) + n) % n; }

//! The closed-form vector potential OTVortexInitialData.hpp writes
//! directly (A_x = A_y = 0, only A_z nonzero).
static Real Az(int i, int j)
{
    const Real x = coord(wrap(i, nx));
    const Real y = coord(wrap(j, ny));
    return std::cos(y) + 0.5 * std::cos(2.0 * x);
}

static void analytic_B(int i, int j, Real B[3])
{
    const Real x = coord(wrap(i, nx));
    const Real y = coord(wrap(j, ny));
    B[0] = -std::sin(y);
    B[1] = std::sin(2.0 * x);
    B[2] = 0.0;
}

int main()
{
    std::printf("OT vortex: B = curl(A) under periodic ghost filling\n\n");

    const ComputeBFromA::BackgroundField no_background{0.0, 0.0, 0.0};

    Real worst = 0.0;
    // z is trivial (A, B independent of z); check a handful of x-y cells.
    constexpr int k = 0;
    for (int j = 0; j < ny; j += 3)
    {
        for (int i = 0; i < nx; i += 3)
        {
            constexpr int nS = ComputeBFromA::stencil_size;
            constexpr int cS = ComputeBFromA::stencil_centre;
            Real Az_along_y[nS], Ay_along_z[nS], Ax_along_z[nS];
            Real Az_along_x[nS], Ay_along_x[nS], Ax_along_y[nS];
            for (int o = -cS; o < nS - cS; ++o)
            {
                // A_y = A_x = 0 everywhere -> those stencils are all zero.
                Az_along_y[o + cS] = Az(i, wrap(j + o, ny));
                Ay_along_z[o + cS] = 0.0;
                Ax_along_z[o + cS] = 0.0;
                Az_along_x[o + cS] = Az(wrap(i + o, nx), j);
                Ay_along_x[o + cS] = 0.0;
                Ax_along_y[o + cS] = 0.0;
            }
            (void)k;

            Real B_got[3];
            ComputeBFromA::curl(Az_along_y, Ay_along_z, Ax_along_z, Az_along_x,
                                Ay_along_x, Ax_along_y, dx,
                                /*sqrt_det_gamma=*/1.0, no_background, B_got);

            Real B_want[3];
            analytic_B(i, j, B_want);

            for (int c = 0; c < 3; ++c)
            {
                worst = std::fmax(worst, std::fabs(B_got[c] - B_want[c]));
            }

            const std::string at =
                " @(" + std::to_string(i) + "," + std::to_string(j) + ")";
            // AFD is 5th order, not exact, on a sinusoid at finite dx.
            check_close("B_x" + at, B_got[0], B_want[0], 5.0e-4);
            check_close("B_y" + at, B_got[1], B_want[1], 5.0e-4);
            check_close("B_z" + at, B_got[2], B_want[2], 1.0e-12);
        }
    }

    std::printf("worst |B_got - B_analytic| over the sampled grid: %.3g\n",
               worst);

    if (failures == 0)
    {
        std::printf("\nAll sampled cells reproduce the analytic OT-vortex "
                    "B field.\n");
        return 0;
    }
    std::printf("\n%d check(s) FAILED.\n", failures);
    return 1;
}

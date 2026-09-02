/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// Does B = curl(A), evaluated with periodic ghost filling, reproduce the
// Alfven wave's analytic B?
//
// A vector potential carrying the uniform field as a term A_z = B0*y is
// not periodic in y, so periodic ghost cells would introduce a jump of
// B0*Ly and wreck B_x in the rows nearest the y boundary.
//
// This is not a fixable choice of gauge: in a fully periodic box,
//   \int B_x dy dz = \oint A . dl = 0
// for any periodic A, so a uniform B_x = B0 != 0 cannot be the curl of a
// periodic vector potential. The uniform part must be carried separately,
// which is what ComputeBFromA::curl's `background` argument is for.
//
// Build and run:  Tests/GRMHD/run_bfroma_periodic_test.sh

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
    const Real scale = std::fmax(1.0, std::fmax(std::fabs(got),
                                                std::fabs(want)));
    if (!(std::fabs(got - want) <= tol * scale))
    {
        std::printf("  FAIL %-30s got %+.12g want %+.12g\n", what.c_str(),
                    got, want);
        ++failures;
    }
}

// Grid from Examples/AlfvenWave/params.txt: n_cell = 32 8 8 over
// prob_extent = 2*pi, pi/2, pi/2, cubic cells, dx = 2*pi/32.
static constexpr int    nx = 32, ny = 8, nz = 8;
static constexpr Real   Lx = 6.283185307;
static constexpr Real   dx = Lx / nx;
static constexpr Real   B0 = 1.0, eta = 1.0;
static constexpr int    kwave = 1;

static Real coord(int i) { return (i + 0.5) * dx; }

//! Periodic index wrap, i.e. exactly what AMReX's periodic ghost fill does.
static int wrap(int i, int n) { return ((i % n) + n) % n; }

//! The perturbation vector potential: the closed form from
//! AlfvenWaveInitialData.hpp with the non-periodic B0*y term removed.
static Real Avec(int comp, int i, int j, int k)
{
    (void)j;
    (void)k;
    const Real x = coord(wrap(i, nx));
    switch (comp)
    {
    case 0: return 0.0;                                        // A_x
    case 1: return -(eta * B0 / kwave) * std::cos(kwave * x);  // A_y
    case 2: return -(eta * B0 / kwave) * std::sin(kwave * x);  // A_z
    default: return 0.0;
    }
}

//! The analytic field the wave is supposed to have, INCLUDING the uniform part.
static void analytic_B(int i, Real B[3])
{
    const Real x = coord(wrap(i, nx));
    B[0] = B0;
    B[1] = eta * B0 * std::cos(kwave * x);
    B[2] = eta * B0 * std::sin(kwave * x);
}

int main()
{
    std::printf("B = background + curl(A) under periodic ghost filling\n\n");

    const ComputeBFromA::BackgroundField background{B0, 0.0, 0.0};

    Real worst = 0.0;
    for (int k = 0; k < nz; ++k)
    {
        for (int j = 0; j < ny; ++j)
        {
            for (int i = 0; i < nx; ++i)
            {
                constexpr int nS = ComputeBFromA::stencil_size;
                constexpr int cS = ComputeBFromA::stencil_centre;
                Real Az_along_y[nS], Ay_along_z[nS], Ax_along_z[nS];
                Real Az_along_x[nS], Ay_along_x[nS], Ax_along_y[nS];
                for (int o = -cS; o < nS - cS; ++o)
                {
                    // Every gather wraps periodically, the whole point.
                    Az_along_y[o + cS] = Avec(2, i, wrap(j + o, ny), k);
                    Ay_along_z[o + cS] = Avec(1, i, j, wrap(k + o, nz));
                    Ax_along_z[o + cS] = Avec(0, i, j, wrap(k + o, nz));
                    Az_along_x[o + cS] = Avec(2, wrap(i + o, nx), j, k);
                    Ay_along_x[o + cS] = Avec(1, wrap(i + o, nx), j, k);
                    Ax_along_y[o + cS] = Avec(0, i, wrap(j + o, ny), k);
                }

                Real B_got[3];
                // Flat metric: sqrt(det gamma) = 1.
                ComputeBFromA::curl(Az_along_y, Ay_along_z, Ax_along_z,
                                    Az_along_x, Ay_along_x, Ax_along_y, dx,
                                    /*sqrt_det_gamma=*/1.0, background, B_got);

                Real B_want[3];
                analytic_B(i, B_want);

                for (int c = 0; c < 3; ++c)
                {
                    worst = std::fmax(worst, std::fabs(B_got[c] - B_want[c]));
                }

                // The AO(5,3) derivative is 5th-order, not exact, on a
                // sinusoid, so B_y/B_z carry a real truncation error at
                // dx = 2*pi/32. B_x, however, comes entirely from the
                // background plus derivatives of terms constant along the
                // differentiated direction, so it must be exact.
                const std::string at = " @(" + std::to_string(i) + "," +
                                       std::to_string(j) + "," +
                                       std::to_string(k) + ")";
                check_close("B_x" + at, B_got[0], B_want[0], 1.0e-12);
                check_close("B_y" + at, B_got[1], B_want[1], 5.0e-4);
                check_close("B_z" + at, B_got[2], B_want[2], 5.0e-4);
            }
        }
    }

    std::printf("worst |B_got - B_analytic| over the grid: %.3g\n", worst);

    if (failures == 0)
    {
        std::printf("\nAll %d cells reproduce the analytic B.\n",
                    nx * ny * nz);
        return 0;
    }
    std::printf("\n%d check(s) FAILED.\n", failures);
    return 1;
}

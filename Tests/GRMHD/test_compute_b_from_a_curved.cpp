/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// Curved-metric check for ComputeBFromA::curl.  The magnetic field built
// from the (lower-index) vector potential A_i is
//
//     B^i = eps^{ijk} d_j A_k / sqrt(gamma)
//
// where eps^{ijk} is the Levi-Civita symbol (+-1, 0). The factor is 1 on the
// flat metrics of AlfvenWave and Balsara, and O(1.3-1.5) at the surface of a
// neutron star.
//
// The test uses
//   * a polynomial A_i of degree <= 2, which afd_deriv_o5 differentiates
//     exactly up to round-off;
//   * a smooth positive analytic field sqrt_det_gamma;
// and checks B == background + (flat curl) / sqrt_det_gamma at every cell. A
// second pass uses sqrt_det_gamma == 1, and a third checks that the uniform
// background is not divided by sqrt(gamma).
//
// Build and run:  Tests/GRMHD/run_compute_b_from_a_curved_test.sh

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
        std::printf("  FAIL %-34s got %+.12g want %+.12g\n", what.c_str(), got,
                    want);
        ++failures;
    }
}

// Small grid centred on the origin so coordinates stay O(1).
static constexpr int  ncell = 16;
static constexpr Real dx     = 0.1;
static Real coord(int i) { return (i - ncell / 2 + 0.5) * dx; }

// Degree-2 vector potential A_i(x, y, z); afd_deriv_o5 is exact on it.
//   A_x = 0.30 y^2 - 0.10 z^2 + 0.02 x
//   A_y = 0.20 z^2 - 0.15 x^2 + 0.03 y
//   A_z = 0.25 x^2 - 0.05 y^2 + 0.04 z
static Real Avec(int comp, Real x, Real y, Real z)
{
    switch (comp)
    {
    case 0: return 0.30 * y * y - 0.10 * z * z + 0.02 * x;
    case 1: return 0.20 * z * z - 0.15 * x * x + 0.03 * y;
    case 2: return 0.25 * x * x - 0.05 * y * y + 0.04 * z;
    default: return 0.0;
    }
}

// Exact flat curl, eps^{ijk} d_j A_k, of the A_i above:
//   (curl)_x = d_y A_z - d_z A_y = -0.10 y - 0.40 z
//   (curl)_y = d_z A_x - d_x A_z = -0.20 z - 0.50 x
//   (curl)_z = d_x A_y - d_y A_x = -0.30 x - 0.60 y
static void flat_curl_exact(Real x, Real y, Real z, Real c[3])
{
    c[0] = -0.10 * y - 0.40 * z;
    c[1] = -0.20 * z - 0.50 * x;
    c[2] = -0.30 * x - 0.60 * y;
}

// Smooth, strictly positive sqrt(det gamma): use a conformally-flat metric
// gamma_ij = psi4 delta_ij, so sqrt(gamma) = psi4^{3/2}, with
//   psi4(x,y,z) = 1 + 0.20 * exp(-(x^2 + y^2 + z^2))    in [1, 1.2].
static Real sqrt_det_gamma_at(Real x, Real y, Real z)
{
    const Real psi4 = 1.0 + 0.20 * std::exp(-(x * x + y * y + z * z));
    return std::pow(psi4, 1.5);
}

// Fill the six offset stencils curl() expects, from the analytic A_i.
static void gather(int i, int j, int k, Real Az_along_y[], Real Ay_along_z[],
                   Real Ax_along_z[], Real Az_along_x[], Real Ay_along_x[],
                   Real Ax_along_y[])
{
    constexpr int nS = ComputeBFromA::stencil_size;
    constexpr int cS = ComputeBFromA::stencil_centre;
    for (int o = -cS; o < nS - cS; ++o)
    {
        Az_along_y[o + cS] = Avec(2, coord(i), coord(j + o), coord(k));
        Ay_along_z[o + cS] = Avec(1, coord(i), coord(j), coord(k + o));
        Ax_along_z[o + cS] = Avec(0, coord(i), coord(j), coord(k + o));
        Az_along_x[o + cS] = Avec(2, coord(i + o), coord(j), coord(k));
        Ay_along_x[o + cS] = Avec(1, coord(i + o), coord(j), coord(k));
        Ax_along_y[o + cS] = Avec(0, coord(i), coord(j + o), coord(k));
    }
}

int main()
{
    std::printf("ComputeBFromA::curl on a curved (conformally flat) metric\n\n");

    constexpr int nS = ComputeBFromA::stencil_size;
    const ComputeBFromA::BackgroundField no_bg{0.0, 0.0, 0.0};
    const ComputeBFromA::BackgroundField bg{0.7, -0.3, 0.11};

    Real worst_curved = 0.0;

    for (int k = 3; k < ncell - 3; ++k)
    {
        for (int j = 3; j < ncell - 3; ++j)
        {
            for (int i = 3; i < ncell - 3; ++i)
            {
                const Real x = coord(i), y = coord(j), z = coord(k);
                const Real sg = sqrt_det_gamma_at(x, y, z);

                Real ay[nS], byz[nS], bxz[nS], bzx[nS], byx[nS], bxy[nS];
                gather(i, j, k, ay, byz, bxz, bzx, byx, bxy);

                Real cexact[3];
                flat_curl_exact(x, y, z, cexact);

                const std::string at = " @(" + std::to_string(i) + "," +
                                       std::to_string(j) + "," +
                                       std::to_string(k) + ")";

                // 1. curved metric, no background: B^i = flatcurl / sqrt(gamma)
                Real Bc[3];
                ComputeBFromA::curl(ay, byz, bxz, bzx, byx, bxy, dx, sg, no_bg,
                                    Bc);
                for (int c = 0; c < 3; ++c)
                {
                    const Real want = cexact[c] / sg;
                    check_close("curved B" + std::to_string(c) + at, Bc[c],
                                want, 1.0e-9);
                    worst_curved =
                        std::fmax(worst_curved, std::fabs(Bc[c] - want));
                }

                // 2. sqrt(gamma) == 1 reproduces the plain flat curl.
                Real Bflat[3];
                ComputeBFromA::curl(ay, byz, bxz, bzx, byx, bxy, dx, 1.0, no_bg,
                                    Bflat);
                for (int c = 0; c < 3; ++c)
                {
                    check_close("flat B" + std::to_string(c) + at, Bflat[c],
                                cexact[c], 1.0e-9);
                }

                // 3. background is a vector B^i: added after the 1/sqrt(gamma),
                //    not divided by it.
                Real Bbg[3];
                ComputeBFromA::curl(ay, byz, bxz, bzx, byx, bxy, dx, sg, bg,
                                    Bbg);
                const Real bgc[3] = {bg.Bx, bg.By, bg.Bz};
                for (int c = 0; c < 3; ++c)
                {
                    const Real want = bgc[c] + cexact[c] / sg;
                    check_close("bg+curved B" + std::to_string(c) + at, Bbg[c],
                                want, 1.0e-9);
                }
            }
        }
    }

    std::printf("worst |B_got - flatcurl/sqrt(gamma)| : %.3g\n", worst_curved);

    if (failures == 0)
    {
        std::printf("\nAll cells: B^i = background + eps^{ijk} d_j A_k / "
                    "sqrt(gamma).\n");
        return 0;
    }
    std::printf("\n%d check(s) FAILED.\n", failures);
    return 1;
}

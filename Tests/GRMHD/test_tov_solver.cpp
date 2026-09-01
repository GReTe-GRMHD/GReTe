/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// Standalone (no AMReX, no external library) tests for
// Examples/TOV/TOVSolver.hpp: a from-scratch RK4 TOV solver in
// Schwarzschild (areal) radial coordinate, remapped to isotropic
// coordinates via the standard companion ODE + exact exterior
// Schwarzschild-isotropic matching (see that header's derivation
// comment). This is the genuine physics, not a shortcut profile.
//
// Build and run: Tests/GRMHD/run_tov_solver_test.sh

#include "TOVSolver.hpp"

#include <cmath>
#include <cstdio>
#include <string>

static int failures = 0;

static void check(bool ok, const std::string &name)
{
    std::printf("%s %s\n", ok ? "[ ok ]" : "[FAIL]", name.c_str());
    if (!ok)
        ++failures;
}

static bool close(double a, double b, double tol)
{
    return std::fabs(a - b) <= tol * std::fmax(1.0, std::fmax(std::fabs(a), std::fabs(b)));
}

// Standard "gallery" polytrope: Gamma=2, K=100, rho_c=1.28e-3 (code units
// G=c=Msun=1), the same benchmark family the Einstein Toolkit TOV gallery
// (https://einsteintoolkit.org/gallery/ns/index.html) and the wider
// numerical-relativity literature (Cook, Shapiro & Teukolsky-style
// polytropes) use.
static tov::params_t gallery_params()
{
    tov::params_t p;
    p.rho_center = 1.28e-3;
    p.K           = 100.0;
    p.Gamma        = 2.0;
    return p;
}

static void test_central_values()
{
    tov::TOVSolver solver(gallery_params());
    const tov::TOVPoint c = solver.evaluate(0.0);
    check(close(c.rho, 1.28e-3, 1.0e-2), "rho(0) ~ rho_center");
    check(close(c.press, 100.0 * std::pow(1.28e-3, 2.0), 1.0e-2),
          "press(0) ~ K rho_center^Gamma");
    check(c.alpha > 0.0 && c.alpha < 1.0, "alpha(0) in (0,1) (deep in a well)");
    check(c.psi4 > 1.0, "psi4(0) > 1 (space is stretched at the centre)");
}

static void test_monotonic_interior()
{
    tov::TOVSolver solver(gallery_params());
    const double rsurf = solver.isotropic_radius();
    double prev_rho = 1.0e300, prev_press = 1.0e300;
    bool monotonic = true;
    for (int i = 1; i <= 20; ++i)
    {
        const double rbar = rsurf * (i / 21.0);
        const tov::TOVPoint p = solver.evaluate(rbar);
        if (p.rho > prev_rho || p.press > prev_press)
            monotonic = false;
        prev_rho   = p.rho;
        prev_press = p.press;
    }
    check(monotonic, "rho and press decrease monotonically with rbar inside the star");
}

static void test_surface_continuity()
{
    tov::TOVSolver solver(gallery_params());
    const double rsurf = solver.isotropic_radius();
    const tov::TOVPoint inside  = solver.evaluate(rsurf * (1.0 - 1.0e-6));
    const tov::TOVPoint outside = solver.evaluate(rsurf * (1.0 + 1.0e-6));
    check(close(inside.alpha, outside.alpha, 1.0e-4),
          "alpha continuous across the interior/exterior switch");
    check(close(inside.psi4, outside.psi4, 1.0e-4),
          "psi4 continuous across the interior/exterior switch");
}

static void test_exterior_matches_schwarzschild_isotropic()
{
    tov::TOVSolver solver(gallery_params());
    const double M = solver.gravitational_mass();
    for (double rbar : {solver.isotropic_radius() * 2.0,
                        solver.isotropic_radius() * 10.0, 100.0, 1000.0})
    {
        const tov::TOVPoint p = solver.evaluate(rbar);
        const double x         = M / (2.0 * rbar);
        const double alpha_exact = (1.0 - x) / (1.0 + x);
        const double psi_exact    = 1.0 + x;
        check(close(p.alpha, alpha_exact, 1.0e-12),
              "exterior alpha matches exact Schwarzschild-isotropic formula");
        check(close(p.psi4, psi_exact * psi_exact * psi_exact * psi_exact, 1.0e-12),
              "exterior psi4 matches exact Schwarzschild-isotropic formula");
        check(p.rho == solver.evaluate(rbar * 1.0001).rho,
              "exterior rho stays at the atmosphere floor");
    }
}

static void test_mass_radius_physically_sane()
{
    tov::TOVSolver solver(gallery_params());
    const double M = solver.gravitational_mass();
    const double R = solver.areal_radius();
    // A generous bracket around the well-known Gamma=2,K=100,
    // rho_c=1.28e-3 benchmark family (M ~ 1.4 Msun in this convention);
    // wide enough to tolerate a few-percent difference from any single
    // remembered literature digit, tight enough to catch a real bug
    // (wrong units, wrong sign, order-of-magnitude error).
    check(M > 1.0 && M < 1.8, "gravitational mass in a plausible NS range");
    check(R > 6.0 && R < 14.0, "areal radius in a plausible NS range (code units)");
    check(R > 2.0 * M, "star is not inside its own horizon (R > 2M)");
    check(2.0 * M / R < 8.0 / 9.0, "Buchdahl bound 2M/R < 8/9 holds");
}

static void test_eos_consistency_interior()
{
    tov::TOVSolver solver(gallery_params());
    const double rsurf = solver.isotropic_radius();
    tov::ColdPolytropeEOS eos{100.0, 2.0};
    for (int i = 1; i <= 10; ++i)
    {
        const double rbar = rsurf * (i / 11.0);
        const tov::TOVPoint p = solver.evaluate(rbar);
        check(close(p.press, eos.press(p.rho), 1.0e-6),
              "press = K rho^Gamma holds on the tabulated interior profile");
        check(close(p.eps, eos.eps(p.rho), 1.0e-6),
              "eps matches the cold-polytrope closed form on the interior profile");
    }
}

int main()
{
    test_central_values();
    test_monotonic_interior();
    test_surface_continuity();
    test_exterior_matches_schwarzschild_isotropic();
    test_mass_radius_physically_sane();
    test_eos_consistency_interior();

    tov::TOVSolver solver(gallery_params());
    std::printf("\nM = %.6f, R_areal = %.6f, R_isotropic = %.6f, 2M/R = %.6f\n",
               solver.gravitational_mass(), solver.areal_radius(),
               solver.isotropic_radius(),
               2.0 * solver.gravitational_mass() / solver.areal_radius());

    if (failures == 0)
    {
        std::printf("\nALL TESTS PASSED\n");
        return 0;
    }
    std::printf("\n%d CHECK(S) FAILED\n", failures);
    return 1;
}

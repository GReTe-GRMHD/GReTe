/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 *
 * Parts of this file are ported from the Einstein Toolkit thorn
 * Seed_Magnetic_Fields (WVUThorns,
 * https://bitbucket.org/zach_etienne/wvuthorns), which carries this notice:
 *
 * Copyright (c) 2015, Zachariah B. Etienne
 * All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice,
 *    this list of conditions and the following disclaimer.
 * 2. Redistributions in binary form must reproduce the above copyright
 *    notice, this list of conditions and the following disclaimer in the
 *    documentation and/or other materials provided with the distribution.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE
 * LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
 * CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
 * SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
 * INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
 * CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
 * ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
 * POSSIBILITY OF SUCH DAMAGE.
 */

// Pure-math checks for bns::seed_vector_potential (no AMReX, no LORENE).
// Ported from et_thorns/Seed_Magnetic_Fields/src/Seed_Magnetic_Fields_{TOV,BNS}.C
// (the non-staggered branches).

#include "SeedMagneticField.hpp"
#include <cassert>
#include <cmath>
#include <cstdio>

static int failures = 0;
static void check(bool ok, const char *what)
{
    if (!ok) { std::printf("  [FAIL] %s\n", what); ++failures; }
    else       std::printf("  [ ok ] %s\n", what);
}
static bool close(double a, double b, double tol = 1e-13)
{
    return std::fabs(a - b) <= tol * (1.0 + std::fabs(a) + std::fabs(b));
}

int main()
{
    using namespace bns;

    // --- tov_pressure: A_x = -y A_b (P-P_cut)^n_s, A_y = x A_b (...)^n_s
    {
        SeedFieldParams p{};
        p.type = SeedFieldType::tov_pressure;
        p.A_b = 3.0; p.P_cut = 0.5; p.n_s = 2.0; p.enable_varpi2 = true;
        double Ax, Ay, Az;
        seed_vector_potential(p, 2.0, -1.0, 7.0, /*press=*/1.5, /*rho=*/0.0,
                              Ax, Ay, Az);
        const double f = 3.0 * std::pow(1.5 - 0.5, 2.0); // = 3.0
        check(close(Ax, -(-1.0) * f), "tov_pressure A_x");
        check(close(Ay,  ( 2.0) * f), "tov_pressure A_y");
        check(close(Az, 0.0),         "tov_pressure A_z");
    }
    // --- tov_pressure below cutoff -> zero
    {
        SeedFieldParams p{};
        p.type = SeedFieldType::tov_pressure;
        p.A_b = 3.0; p.P_cut = 2.0; p.n_s = 2.0; p.enable_varpi2 = true;
        double Ax, Ay, Az;
        seed_vector_potential(p, 2.0, -1.0, 0.0, 1.5, 0.0, Ax, Ay, Az);
        check(close(Ax, 0.0) && close(Ay, 0.0), "tov_pressure below P_cut -> 0");
    }
    // --- enable_varpi2 == false divides by varpi^2 = x^2+y^2
    {
        SeedFieldParams p{};
        p.type = SeedFieldType::tov_pressure;
        p.A_b = 1.0; p.P_cut = 0.0; p.n_s = 1.0; p.enable_varpi2 = false;
        double Ax, Ay, Az;
        seed_vector_potential(p, 3.0, 4.0, 0.0, /*press=*/2.0, 0.0, Ax, Ay, Az);
        const double varpi2 = 9.0 + 16.0;
        check(close(Ax, -4.0 * 1.0 * 2.0 / varpi2), "no-varpi2 A_x /= varpi^2");
        check(close(Ay,  3.0 * 1.0 * 2.0 / varpi2), "no-varpi2 A_y /= varpi^2");
    }
    // --- tov_density: f = A_b max(rho - rho_cut, 0)
    {
        SeedFieldParams p{};
        p.type = SeedFieldType::tov_density;
        p.A_b = 2.0; p.rho_cut = 0.2; p.enable_varpi2 = true;
        double Ax, Ay, Az;
        seed_vector_potential(p, 1.0, 1.0, 0.0, /*press=*/9.9, /*rho=*/0.7,
                              Ax, Ay, Az);
        const double f = 2.0 * (0.7 - 0.2);
        check(close(Ax, -1.0 * f) && close(Ay, 1.0 * f), "tov_density A_x,A_y");
    }
    // --- bns_poloidal_interior, two NS along x, point inside star 1 only
    {
        SeedFieldParams p{};
        p.type = SeedFieldType::bns_poloidal_interior;
        p.A_b = 1.0; p.P_cut = 0.0; p.n_s = 1.0;
        p.two_NS_along_x = true;
        p.x_c1 = -10.0; p.x_c2 = 10.0; p.r_NS1 = 3.0; p.r_NS2 = 3.0;
        double Ax, Ay, Az;
        // (x,y,z) = (-9, 0, 0): r1 = 1 <= r_NS1, r2 = 19 > r_NS2
        seed_vector_potential(p, -9.0, 0.0, 0.0, /*press=*/4.0, 0.0,
                              Ax, Ay, Az);
        const double f = 1.0 * std::pow(4.0, 1.0);
        check(close(Ax, -0.0 * f),               "bns_poloidal A_x = -y f");
        check(close(Ay, (-9.0 - (-10.0)) * f),   "bns_poloidal A_y = (x-x_c1) f inside NS1");
    }
    // --- bns_poloidal_interior, two NS, point outside both -> A_y = 0
    {
        SeedFieldParams p{};
        p.type = SeedFieldType::bns_poloidal_interior;
        p.A_b = 1.0; p.P_cut = 0.0; p.n_s = 1.0;
        p.two_NS_along_x = true;
        p.x_c1 = -10.0; p.x_c2 = 10.0; p.r_NS1 = 3.0; p.r_NS2 = 3.0;
        double Ax, Ay, Az;
        seed_vector_potential(p, 0.0, 0.0, 0.0, 4.0, 0.0, Ax, Ay, Az);
        check(close(Ay, 0.0), "bns_poloidal A_y = 0 outside both NS");
    }
    // --- bns_dipolar_everywhere: matches Paschalidis Eq.(2) closed form
    {
        SeedFieldParams p{};
        p.type = SeedFieldType::bns_dipolar_everywhere;
        p.x_c1 = -5.0; p.x_c2 = 5.0; p.r_NS1 = 2.0; p.r_NS2 = 2.0;
        p.r_zero_NS1 = 1.0; p.r_zero_NS2 = 1.0;
        p.I_zero_NS1 = 1.0; p.I_zero_NS2 = 0.0; // only star 1 active
        double Ax, Ay, Az;
        const double x = 0.0, y = 1.0, z = 0.0;
        seed_vector_potential(p, x, y, z, /*press=*/0.0, 0.0, Ax, Ay, Az);
        const double pi = 3.141592653589793;
        const double x1 = x - p.x_c1;
        const double r1 = std::sqrt(x1*x1 + y*y + z*z);
        const double varpi1_2 = x1*x1 + y*y;
        const double r01 = p.r_zero_NS1 * p.r_NS1;
        const double Ap1 = pi*r01*r01*p.I_zero_NS1*std::pow(r01*r01 + r1*r1, -1.5)
            * (1.0 + 1.875*r01*r01*(r01*r01 + varpi1_2)*std::pow(r01*r01 + r1*r1, -2.0));
        check(close(Ax, -y * Ap1),          "bns_dipolar A_x");
        check(close(Ay, (x - p.x_c1) * Ap1), "bns_dipolar A_y");
        check(close(Az, 0.0),               "bns_dipolar A_z");
    }

    std::printf(failures ? "\nFAILED (%d)\n" : "\nALL TESTS PASSED\n", failures);
    return failures ? 1 : 0;
}

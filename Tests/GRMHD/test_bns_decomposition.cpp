/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// Standalone tests for the pure (double-only, no AMReX, no LORENE)
// BNS initial-data headers.  Build/run:
//   Tests/GRMHD/run_bns_decomposition_test.sh

#include "LoreneBinNSData.hpp"
#include "ColdPolytropeEOS.hpp"
#include "LoreneUnits.hpp"
#include "BNSDecomposition.hpp"

#include <cmath>
#include <cstdio>

static int failures = 0;

static void check(bool ok, const char *name)
{
    std::printf("%s %s\n", ok ? "[ ok ]" : "[FAIL]", name);
    if (!ok)
        ++failures;
}

static bool close(double a, double b, double tol) { return std::fabs(a - b) <= tol; }

static void test_data_resize()
{
    bns::LoreneBinNSData d;
    d.resize(7);
    check(d.np == 7, "resize sets np");
    check(d.nnn.size() == 7, "resize sizes nnn");
    check(d.k_zz.size() == 7, "resize sizes k_zz");
    check(d.u_euler_z.size() == 7, "resize sizes u_euler_z");
    check(d.nnn[0] == 0.0, "resize zero-fills");
}

static void test_cold_polytrope_eos()
{
    bns::ColdPolytropeEOS eos{/*K=*/100.0, /*Gamma=*/2.0};

    check(close(eos.press(1.3e-3), 100.0 * std::pow(1.3e-3, 2.0), 1e-18),
          "cold EOS press = K rho^Gamma");
    check(close(eos.eps(1.3e-3),
                100.0 * std::pow(1.3e-3, 1.0) / (2.0 - 1.0), 1e-15),
          "cold EOS eps = K rho^(Gamma-1)/(Gamma-1)");

    // Thermodynamic consistency with an ideal-gas evolution EOS of the
    // same Gamma: P = (Gamma - 1) rho eps must hold identically.
    for (double rho : {1e-10, 1e-6, 1e-3, 3e-3})
        check(close(eos.press(rho), (eos.Gamma - 1.0) * rho * eos.eps(rho),
                    1e-14 * eos.press(rho) + 1e-300),
              "cold EOS is consistent with Gamma-law P=(G-1) rho eps");

    bns::ColdPolytropeEOS eos3{/*K=*/1.5, /*Gamma=*/2.75};
    check(close(eos3.press(2.0), 1.5 * std::pow(2.0, 2.75), 1e-12),
          "cold EOS Gamma != 2 press");
}

static void test_lorene_units()
{
    using U = bns::LoreneUnits;

    // Independently recomputed from the constants in Global Constraints.
    const double cactusL = U::cactusM * U::g_si / (U::c_si * U::c_si);
    check(close(U::cactusL, cactusL, 1e-6 * cactusL), "cactusL");
    check(close(U::coord_unit, cactusL / 1.0e3, 1e-9 * cactusL / 1e3),
          "coord_unit = cactusL/1e3 (~1.4768 km per code unit)");
    check(U::coord_unit > 1.47 && U::coord_unit < 1.48,
          "coord_unit is ~1.4768");

    const double rho_unit = U::cactusM / (cactusL * cactusL * cactusL);
    check(close(U::rho_unit, rho_unit, 1e-6 * rho_unit), "rho_unit");

    // K conversion for a Gamma = 2 polytrope: exponent (gamma-1) = 1, so
    // K_code = kappa_poly1 * (c^6 / (G^3 M_sun^2 rhonuc_si)).
    const double bracket = std::pow(U::c_si, 6.0) /
        (std::pow(U::g_si, 3.0) * U::msol_si * U::msol_si * U::rhonuc_si);
    check(close(U::kappa_si_to_code(1.0, 2.0), bracket, 1e-9 * bracket),
          "kappa_si_to_code, Gamma=2");
    check(close(U::kappa_si_to_code(0.5, 2.0), 0.5 * bracket, 1e-9 * bracket),
          "kappa_si_to_code scales linearly in kappa_poly1");
    // Gamma = 2.5 -> exponent 1.5
    check(close(U::kappa_si_to_code(1.0, 2.5), std::pow(bracket, 1.5),
                1e-6 * std::pow(bracket, 1.5)),
          "kappa_si_to_code, Gamma=2.5");
}

static void test_sym3_helpers()
{
    bns::Sym3 id{1, 0, 0, 1, 0, 1};
    check(close(bns::sym3_det(id), 1.0, 1e-15), "det(identity) = 1");
    bns::Sym3 inv = bns::sym3_inv(id);
    check(close(inv.xx, 1.0, 1e-15) && close(inv.xy, 0.0, 1e-15) &&
              close(inv.zz, 1.0, 1e-15),
          "inv(identity) = identity");

    // A known SPD matrix.
    bns::Sym3 m{2.0, 0.3, -0.1, 1.5, 0.2, 1.1};
    // det by cofactor expansion, computed by hand:
    //  2*(1.5*1.1 - 0.2*0.2) - 0.3*(0.3*1.1 - 0.2*(-0.1))
    //    + (-0.1)*(0.3*0.2 - 1.5*(-0.1))
    const double det_expected =
        2.0 * (1.5 * 1.1 - 0.2 * 0.2) - 0.3 * (0.3 * 1.1 - 0.2 * (-0.1)) +
        (-0.1) * (0.3 * 0.2 - 1.5 * (-0.1));
    check(close(bns::sym3_det(m), det_expected, 1e-13), "det(SPD) matches hand calc");

    // m * inv(m) = I  (contract as full matrices)
    bns::Sym3 mi = bns::sym3_inv(m);
    auto full = [](const bns::Sym3 &s, int r, int c) {
        const double a[3][3] = {{s.xx, s.xy, s.xz},
                                {s.xy, s.yy, s.yz},
                                {s.xz, s.yz, s.zz}};
        return a[r][c];
    };
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c)
        {
            double sum = 0.0;
            for (int k = 0; k < 3; ++k) sum += full(m, r, k) * full(mi, k, c);
            check(close(sum, r == c ? 1.0 : 0.0, 1e-12),
                  "m * inv(m) = I element");
        }

    // contract: gamma^{ij} K_ij with K_ij = c * gamma_ij  ->  3c
    bns::Sym3 g_up = bns::sym3_inv(m);
    bns::Sym3 K_lo{0.7 * m.xx, 0.7 * m.xy, 0.7 * m.xz,
                   0.7 * m.yy, 0.7 * m.yz, 0.7 * m.zz};
    check(close(bns::sym3_contract(g_up, K_lo), 3.0 * 0.7, 1e-12),
          "gamma^{ij} (0.7 gamma_ij) = 2.1");
}

static void test_adm_from_lorene()
{
    bns::LoreneBinNSData d;
    d.resize(2);
    d.nnn = {0.8, 0.9};
    d.beta_x = {0.1, -0.2};
    d.beta_y = {0.0, 0.3};
    d.beta_z = {-0.05, 0.0};
    d.g_xx = {1.10, 1.00};  d.g_xy = {0.02, 0.0}; d.g_xz = {0.0, 0.0};
    d.g_yy = {1.20, 1.00};  d.g_yz = {0.0, 0.0};  d.g_zz = {1.30, 1.00};
    d.k_xx = {1.0, 0.0};    d.k_xy = {0.5, 0.0};  d.k_xz = {0.0, 0.0};
    d.k_yy = {2.0, 0.0};    d.k_yz = {0.0, 0.0};  d.k_zz = {3.0, 0.0};

    bns::ADMPoint p = bns::adm_from_lorene(d, 0);
    check(close(p.alpha, 0.8, 1e-15), "adm alpha = nnn");
    check(close(p.betax, -0.1, 1e-15) && close(p.betay, 0.0, 1e-15) &&
              close(p.betaz, 0.05, 1e-15),
          "adm beta^i = -beta_i (LORENE sign)");
    check(close(p.gamma.xx, 1.10, 1e-15) && close(p.gamma.yz, 0.0, 1e-15),
          "adm gamma_ij = g_ij");
    check(close(p.Kij.xx, 1.0 * bns::LoreneUnits::coord_unit, 1e-13) &&
              close(p.Kij.yy, 2.0 * bns::LoreneUnits::coord_unit, 1e-13) &&
              close(p.Kij.xy, 0.5 * bns::LoreneUnits::coord_unit, 1e-13),
          "adm K_ij = k_ij * coord_unit");
}

[[maybe_unused]] static bns::Sym3 scale(const bns::Sym3 &m, double s)
{
    return {s * m.xx, s * m.xy, s * m.xz, s * m.yy, s * m.yz, s * m.zz};
}

static void test_ccz4_flat()
{
    bns::ADMPoint adm{};
    adm.alpha = 1.0;
    adm.betax = adm.betay = adm.betaz = 0.0;
    adm.gamma = {1, 0, 0, 1, 0, 1};
    adm.Kij   = {0, 0, 0, 0, 0, 0};

    bns::CCZ4Point c = bns::ccz4_from_adm(adm);
    check(close(c.chi, 1.0, 1e-15), "flat: chi = 1");
    check(close(c.h.xx, 1.0, 1e-15) && close(c.h.xy, 0.0, 1e-15) &&
              close(c.h.zz, 1.0, 1e-15),
          "flat: h_ij = delta_ij");
    check(close(bns::sym3_det(c.h), 1.0, 1e-14), "flat: det(h) = 1");
    check(close(c.Ktrace, 0.0, 1e-15), "flat: K = 0");
    check(close(c.A.xx, 0.0, 1e-15) && close(c.A.yz, 0.0, 1e-15),
          "flat: A_ij = 0");
    check(close(c.lapse, 1.0, 1e-15) && close(c.shift1, 0.0, 1e-15),
          "flat: lapse/shift pass through");
    check(c.Theta == 0.0, "flat: Theta = 0");
}

static void test_ccz4_conformally_flat()
{
    // gamma_ij = psi^4 delta_ij, psi^4 = 1.44  ->  chi = psi^-4 = 1/1.44,
    // h_ij = delta_ij, det(h) = 1.
    const double psi4 = 1.44;
    bns::ADMPoint adm{};
    adm.alpha = 0.95;
    adm.gamma = {psi4, 0, 0, psi4, 0, psi4};
    adm.Kij   = {0.10, 0.01, 0.0, 0.20, 0.0, 0.30};

    bns::CCZ4Point c = bns::ccz4_from_adm(adm);
    check(close(c.chi, 1.0 / psi4, 1e-13), "conf-flat: chi = psi^-4");
    check(close(c.h.xx, 1.0, 1e-13) && close(c.h.xy, 0.0, 1e-13),
          "conf-flat: h_ij = delta_ij");
    check(close(bns::sym3_det(c.h), 1.0, 1e-12), "conf-flat: det(h) = 1");

    // gamma^{ij} = (1/psi4) delta  ->  K = (1/psi4)(Kxx + Kyy + Kzz)
    const double Ktr = (0.10 + 0.20 + 0.30) / psi4;
    check(close(c.Ktrace, Ktr, 1e-12), "conf-flat: K trace");

    // A_ij must be traceless w.r.t. h: h^{ij} A_ij = 0  (h = delta here)
    check(close(c.A.xx + c.A.yy + c.A.zz, 0.0, 1e-12),
          "conf-flat: A_ij traceless wrt h");
}

static void test_ccz4_roundtrip()
{
    // Arbitrary SPD gamma, arbitrary symmetric K_ij: decompose then
    // reconstruct, must recover the input to round-off.
    bns::ADMPoint in{};
    in.alpha = 0.77;
    in.betax = 0.1;  in.betay = -0.2;  in.betaz = 0.05;
    in.gamma = {1.30, 0.10, -0.05, 1.15, 0.07, 1.22};
    in.Kij   = {0.9, -0.3, 0.2, 0.4, 0.1, -0.6};

    bns::CCZ4Point c = bns::ccz4_from_adm(in);
    bns::ADMPoint out = bns::adm_from_ccz4(c);

    check(close(out.alpha, in.alpha, 1e-14), "roundtrip alpha");
    check(close(out.betax, in.betax, 1e-14) && close(out.betaz, in.betaz, 1e-14),
          "roundtrip shift");
    check(close(out.gamma.xx, in.gamma.xx, 1e-11) &&
              close(out.gamma.xy, in.gamma.xy, 1e-11) &&
              close(out.gamma.zz, in.gamma.zz, 1e-11),
          "roundtrip gamma_ij");
    check(close(out.Kij.xx, in.Kij.xx, 1e-11) &&
              close(out.Kij.xy, in.Kij.xy, 1e-11) &&
              close(out.Kij.zz, in.Kij.zz, 1e-11),
          "roundtrip K_ij");
}

static void test_prim_from_lorene()
{
    bns::LoreneBinNSData d;
    d.resize(2);
    // point 0: dense interior; point 1: vacuum (tiny nbar, junk velocity)
    const double rho0_code = 1.2e-3;
    d.nbar = {rho0_code * bns::LoreneUnits::rho_unit, 1.0e-25};
    d.u_euler_x = {0.05, 9.9e9};
    d.u_euler_y = {-0.02, -8.8e9};
    d.u_euler_z = {0.0, 7.7e9};

    bns::ColdPolytropeEOS eos{/*K=*/123.0, /*Gamma=*/2.0};
    const double rho_atmo = 1.0e-11;

    bns::PrimPoint a = bns::prim_from_lorene(d, 0, eos, rho_atmo);
    check(close(a.rho, rho0_code, 1e-6 * rho0_code), "prim rho = nbar / rho_unit");
    check(close(a.velx, 0.05, 1e-15) && close(a.vely, -0.02, 1e-15),
          "prim v^i = u_euler_i written directly");
    check(close(a.press, eos.press(a.rho), 1e-14), "prim press from cold EOS");
    check(close(a.eps, eos.eps(a.rho), 1e-14), "prim eps from cold EOS");
    check(!a.is_atmosphere, "dense point is not atmosphere");

    bns::PrimPoint b = bns::prim_from_lorene(d, 1, eos, rho_atmo);
    check(close(b.rho, rho_atmo, 1e-300), "vacuum point clamped to rho_atmo");
    check(b.velx == 0.0 && b.vely == 0.0 && b.velz == 0.0,
          "vacuum point velocity zeroed (LORENE junk discarded)");
    check(close(b.press, eos.press(rho_atmo), 1e-20) &&
              close(b.eps, eos.eps(rho_atmo), 1e-20),
          "vacuum point press/eps from eos(rho_atmo)");
    check(b.is_atmosphere, "vacuum point flagged as atmosphere");
}

int main()
{
    test_data_resize();
    test_cold_polytrope_eos();
    test_lorene_units();
    test_sym3_helpers();
    test_adm_from_lorene();
    test_ccz4_flat();
    test_ccz4_conformally_flat();
    test_ccz4_roundtrip();
    test_prim_from_lorene();
    if (failures == 0)
        std::printf("\nALL TESTS PASSED\n");
    else
        std::printf("\n%d CHECK(S) FAILED\n", failures);
    return failures == 0 ? 0 : 1;
}

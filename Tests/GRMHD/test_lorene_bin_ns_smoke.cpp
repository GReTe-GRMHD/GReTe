/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// LORENE-linked smoke test: reads the real gallery Bin_NS file, checks
// metadata is in range and every evaluated field is finite, and runs a
// handful of points through the BNS decomposition.  Only built/run by
// run_lorene_bin_ns_smoke_test.sh when LORENE_HOME and BNS_ID_FILE
// resolve.

#include "BNSDecomposition.hpp"
#include "LoreneBinNSReader.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

static int failures = 0;
static void check(bool ok, const char *name)
{
    std::printf("%s %s\n", ok ? "[ ok ]" : "[FAIL]", name);
    if (!ok) ++failures;
}

int main()
{
    const char *file = std::getenv("BNS_ID_FILE");
    if (!file)
    {
        std::printf("[SKIP] BNS_ID_FILE not set\n");
        return 0;
    }

    // A small line of points along the binary (x) axis, in km, spanning
    // roughly the separation.
    std::vector<double> xs, ys, zs;
    for (double x = -30.0; x <= 30.0; x += 5.0)
    {
        xs.push_back(x);
        ys.push_back(0.0);
        zs.push_back(0.0);
    }
    const int np = static_cast<int>(xs.size());

    bns::LoreneBinNSData d =
        bns::read_lorene_bin_ns(np, xs.data(), ys.data(), zs.data(), file);

    std::printf("observed: mass_adm=%.6g Msun  dist=%.6g km  "
                "gamma_poly1=%.6g  kappa_poly1=%.6g\n",
                d.mass_adm, d.dist, d.gamma_poly1, d.kappa_poly1);

    check(d.np == np, "reader returns np == npoints");
    check(d.mass_adm > 2.0 && d.mass_adm < 2.8, "mass_adm in [2.0, 2.8] Msun");
    check(d.dist > 30.0 && d.dist < 60.0, "dist in [30, 60] km");
    check(std::fabs(d.gamma_poly1 - 2.0) < 0.2, "gamma_poly1 ~ 2");

    bool all_finite = true;
    for (int i = 0; i < np; ++i)
        all_finite &= std::isfinite(d.nnn[i]) && std::isfinite(d.g_xx[i]) &&
                      std::isfinite(d.k_xx[i]) && std::isfinite(d.nbar[i]) &&
                      std::isfinite(d.u_euler_x[i]);
    check(all_finite, "all evaluated fields finite");

    // The two stellar centres should carry the highest baryon density.
    int imax = 0;
    for (int i = 1; i < np; ++i)
        if (d.nbar[i] > d.nbar[imax]) imax = i;
    check(d.nbar[imax] > 0.0, "found a positive-density point");

    bns::ColdPolytropeEOS eos{
        bns::LoreneUnits::kappa_si_to_code(d.kappa_poly1, d.gamma_poly1),
        d.gamma_poly1};
    for (int i = 0; i < np; ++i)
    {
        bns::CCZ4Point c = bns::ccz4_from_adm(bns::adm_from_lorene(d, i));
        check(std::isfinite(c.chi) && c.chi > 0.0 &&
                  std::fabs(bns::sym3_det(c.h) - 1.0) < 1e-9,
              "decomposition: chi>0 and det(h)=1 at each point");
        bns::PrimPoint p = bns::prim_from_lorene(d, i, eos, 1e-11);
        check(std::isfinite(p.rho) && p.rho > 0.0 && std::isfinite(p.press),
              "primitives finite and positive at each point");
    }

    if (failures == 0) std::printf("\nSMOKE TEST PASSED\n");
    else               std::printf("\n%d CHECK(S) FAILED\n", failures);
    return failures == 0 ? 0 : 1;
}

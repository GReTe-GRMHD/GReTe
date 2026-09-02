/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// Standalone correctness test for Source/GRMHD/GRMHDSources.hpp; compiles
// with plain g++ against the minimal checked-in AMReX stand-ins in
// Tests/GRMHD/stub_amrex/ (no built AMReX required), following
// the same pattern as test_soton_emtensor.cpp / test_soton_hlle.cpp.
//
// What this checks: GRMHDSources::add_geometric_sources documents itself as
// returning "the UN-densitized contraction: the caller must multiply the
// result by sqrt(det gamma) before adding it to the RHS" (see that header's
// own comment, and GRMHDRHS.cpp's call site). This test reconstructs the
// momentum/energy source terms independently, from the *raw* covariant
// formula (S_j)_source = 1/2 * alpha * sqrt(gamma) * T^{mu nu} d_j g_{mu nu},
// transcribed directly from raki/src/Raki_Sources.cc's dg[][]/Tx_contract
// construction (the code this project was ported from, itself ported from
// SotonGRMHD/src/Soton_sources.cc), not from GRMHDSources.hpp itself, and
// compares it against what GRMHDRHS.cpp's production pipeline actually
// computes: add_geometric_sources' rhs_out[], densitized by the caller's
// `sqrtg0 * rhs_sources[...]`.
//
// Build and run:  Tests/GRMHD/run_grmhd_sources_test.sh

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

// Same GRMHDExternal.hpp shim as test_soton_emtensor.cpp / test_soton_hlle.cpp:
// defines the plain-data structs by hand (matching
// Source/GRMHD/GRMHDExternal.hpp exactly) so its include guard makes the
// real header (which pulls in CCZ4Geometry.hpp/Tensor.hpp) a no-op.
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
struct GRMHDStressTensor4D
{
    amrex::Real T00;
    amrex::Real T0x, T0y, T0z;
    amrex::Real Txx, Txy, Txz, Tyy, Tyz, Tzz;
};

namespace Tensor
{
struct Rank1
{
    amrex::Real m[3]{};
    amrex::Real &operator()(int i) { return m[i]; }
    const amrex::Real &operator()(int i) const { return m[i]; }
};
struct Rank2
{
    amrex::Real m[3][3]{};
    amrex::Real &operator()(int i, int j) { return m[i][j]; }
    const amrex::Real &operator()(int i, int j) const { return m[i][j]; }
};
} // namespace Tensor
struct emtensor_t
{
    Tensor::Rank2 S{};
    Tensor::Rank1 j{};
    amrex::Real trS{};
    amrex::Real rho{};
};
#endif

#include "SotonEMTensor.hpp"
#include "GRMHDSources.hpp"

#include <cmath>
#include <cstdio>
#include <string>

using amrex::Real;

static int failures = 0;

static void check_close(const std::string &what, Real got, Real want,
                        Real tol = 1.0e-9)
{
    const Real scale = std::fmax(1.0, std::fmax(std::fabs(got), std::fabs(want)));
    if (!(std::fabs(got - want) <= tol * scale))
    {
        std::printf("  FAIL %-46s got %+.12g want %+.12g\n", what.c_str(), got,
                    want);
        ++failures;
    }
}

static Real sqrt_det_gamma(const GRMetricState &g)
{
    const Real det = g.gxx * (g.gyy * g.gzz - g.gyz * g.gyz) -
                     g.gxy * (g.gxy * g.gzz - g.gyz * g.gxz) +
                     g.gxz * (g.gxy * g.gyz - g.gyy * g.gxz);
    return std::sqrt(det);
}

//! Direct transcription of raki/src/Raki_Sources.cc's per-direction dg[][]
//! construction and Tx_contract/tau_source contractions, independent of
//! GRMHDSources.hpp, built only from the (already independently-verified,
//! see test_soton_emtensor.cpp) T^{mu nu} this project already computes.
//! Returns the fully-densitized RHS contribution (sqrt(gamma)*alpha already
//! applied), exactly as Raki_Sources.cc's `Stilde_*_rhs[ijk] += source_*`
//! and `tautilde_rhs[ijk] += sqrt_det*alpha*tau_source` do.
struct RakiSources
{
    Real Sx, Sy, Sz, tau;
};

static RakiSources raki_reference_sources(const GRMHDStressTensor4D &T,
                                          const GRMetricState &g,
                                          const Real K[3][3],
                                          const GRMHDSources::SpatialMetricDerivs &d)
{
    const Real alpha = g.alpha;
    const Real beta[3] = {g.betax, g.betay, g.betaz};
    const Real gamma_low[3][3] = {{g.gxx, g.gxy, g.gxz},
                                  {g.gxy, g.gyy, g.gyz},
                                  {g.gxz, g.gyz, g.gzz}};
    const Real sqrt_det = sqrt_det_gamma(g);

    Real beta_low[3] = {0.0, 0.0, 0.0};
    for (int i = 0; i < 3; ++i)
        for (int l = 0; l < 3; ++l)
            beta_low[i] += gamma_low[i][l] * beta[l];

    const Real T0i[3] = {T.T0x, T.T0y, T.T0z};
    const Real Tlm[3][3] = {{T.Txx, T.Txy, T.Txz},
                            {T.Txy, T.Tyy, T.Tyz},
                            {T.Txz, T.Tyz, T.Tzz}};

    Real source[3];
    for (int j = 0; j < 3; ++j)
    {
        // dg_tt/d x^j = d_j(gamma_lm) beta^l beta^m + 2 beta_l d_j(beta^l)
        //               - 2 alpha d_j(alpha)      [Raki_Sources.cc dg[dir][0]]
        Real dg_tt = -2.0 * alpha * d.dalpha[j];
        for (int l = 0; l < 3; ++l)
        {
            for (int m = 0; m < 3; ++m)
            {
                dg_tt += d.dgamma[j][l][m] * beta[l] * beta[m];
            }
            dg_tt += 2.0 * beta_low[l] * d.dbeta[j][l];
        }

        // dg_ti/d x^j, i = 0..2                     [Raki_Sources.cc dg[dir][1..3]]
        Real dg_ti[3] = {0.0, 0.0, 0.0};
        for (int i = 0; i < 3; ++i)
        {
            for (int l = 0; l < 3; ++l)
            {
                dg_ti[i] += d.dgamma[j][i][l] * beta[l] +
                            gamma_low[i][l] * d.dbeta[j][l];
            }
        }

        // T^{mu nu} d_j g_{mu nu} = T00 dg_tt + 2 T0i dg_ti + Tlm dg_lm
        Real contract = T.T00 * dg_tt;
        for (int i = 0; i < 3; ++i)
        {
            contract += 2.0 * T0i[i] * dg_ti[i];
        }
        for (int l = 0; l < 3; ++l)
        {
            for (int m = 0; m < 3; ++m)
            {
                contract += Tlm[l][m] * d.dgamma[j][l][m];
            }
        }

        source[j] = 0.5 * sqrt_det * alpha * contract;
    }

    // tau_source, beta/K terms                       [Raki_Sources.cc tau_source]
    Real shiftshiftk = 0.0;
    Real b_dalpha    = 0.0;
    Real shiftk[3]   = {0.0, 0.0, 0.0};
    for (int i = 0; i < 3; ++i)
    {
        b_dalpha += beta[i] * d.dalpha[i];
        for (int j = 0; j < 3; ++j)
        {
            shiftshiftk += beta[i] * beta[j] * K[i][j];
            shiftk[i] += K[i][j] * beta[j];
        }
    }
    Real sumTK = 0.0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            sumTK += Tlm[i][j] * K[i][j];

    Real tau_source = T.T00 * (shiftshiftk - b_dalpha);
    for (int i = 0; i < 3; ++i)
        tau_source += T0i[i] * (-d.dalpha[i] + 2.0 * shiftk[i]);
    tau_source += sumTK;

    RakiSources out{};
    out.Sx  = source[0];
    out.Sy  = source[1];
    out.Sz  = source[2];
    out.tau = sqrt_det * alpha * tau_source;
    return out;
}

//! Reproduces exactly what GRMHDRHS.cpp's production pipeline currently
//! computes: add_geometric_sources()'s rhs_out[], densitized the way the
//! call site in GRMHD_ComputeRHS actually does it today
//! (`rhs(...) = rhs_fluid[k] + sqrtg0 * rhs_sources[k]` for all four
//! components, momentum included; see GRMHDRHS.cpp's Pass 3).
static RakiSources current_pipeline_sources(const GRMHDPrimState &prim,
                                            const GRMetricState &g,
                                            const Real K[3][3],
                                            const GRMHDSources::SpatialMetricDerivs &d)
{
    Real rhs_sources[4] = {0.0, 0.0, 0.0, 0.0};
    GRMHDSources::add_geometric_sources(prim, g, K, d, rhs_sources);
    const Real sqrtg0 = sqrt_det_gamma(g);

    RakiSources out{};
    out.Sx  = sqrtg0 * rhs_sources[0];
    out.Sy  = sqrtg0 * rhs_sources[1];
    out.Sz  = sqrtg0 * rhs_sources[2];
    out.tau = sqrtg0 * rhs_sources[3];
    return out;
}

static GRMetricState tov_like_metric(Real alpha, Real chi_r)
{
    // Conformally-flat, static, zero-shift metric, exactly TOVInitialData's
    // gamma_ij = psi4 * delta_ij with psi4 = 1/chi(r). beta = 0 identically
    // (fixed_spacetime TOV never has a shift), matching Examples/TOV.
    GRMetricState g{};
    g.alpha = alpha;
    g.betax = g.betay = g.betaz = 0.0;
    const Real psi4 = 1.0 / chi_r;
    g.gxx = g.gyy = g.gzz = psi4;
    g.gxy = g.gxz = g.gyz = 0.0;
    return g;
}

// T1: TOV-like point, static fluid (v=0), zero shift everywhere (so
// d_j beta^i == 0 too), K_ij = 0 (time-symmetric initial data), only
// d_j(alpha) and d_j(gamma_lm) nonzero (a real stellar interior has both:
// the conformal factor varies with radius). This isolates exactly the
// configuration Examples/TOV/params.txt (fixed_spacetime=1) runs in.
static void test_tov_like_hydrostatic_point()
{
    std::printf("T1 TOV-like point (v=0, beta=0, K=0, alpha=0.8)\n");

    const Real alpha = 0.8; // representative interior lapse for a
                            // 2M/R ~ 0.29 compact star (alpha < 1 always
                            // inside; alpha_center is well below 1)
    const Real chi_r  = 0.85; // chi = 1/psi4, varies with radius near the
                              // centre of the star

    const GRMetricState g = tov_like_metric(alpha, chi_r);

    GRMHDPrimState prim{};
    prim.rho   = 1.28e-3;
    prim.press = 100.0 * std::pow(prim.rho, 2.0); // K=100, Gamma=2 polytrope
    prim.eps   = prim.press / (prim.rho * (2.0 - 1.0));
    prim.velx = prim.vely = prim.velz = 0.0;
    prim.Bx = prim.By = prim.Bz = 0.0;

    const Real K[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};

    GRMHDSources::SpatialMetricDerivs d{};
    // Only the radial-direction (x, at a point off-centre so d/dx != 0)
    // derivatives are nonzero, matching a spherically symmetric profile
    // sampled off the origin.
    d.dalpha[0] = -0.02; // alpha decreases inward
    d.dalpha[1] = d.dalpha[2] = 0.0;
    const Real dchi_dx = -0.01; // chi decreases inward -> psi4 increases
    // gamma_lm = (1/chi) delta_lm  =>  d_x(gamma_lm) = -(1/chi^2) dchi/dx * delta_lm
    const Real dpsi4_dx = -dchi_dx / (chi_r * chi_r);
    d.dgamma[0][0][0] = dpsi4_dx;
    d.dgamma[0][1][1] = dpsi4_dx;
    d.dgamma[0][2][2] = dpsi4_dx;
    // d.dbeta, d.dgamma[1], d.dgamma[2] all left zero (beta==0 everywhere,
    // and this point only has a radial gradient along x by construction).

    const GRMHDStressTensor4D T = GRMHD_ComputeStressTensor4D(prim, g);

    const RakiSources ref  = raki_reference_sources(T, g, K, d);
    const RakiSources pipe = current_pipeline_sources(prim, g, K, d);

    std::printf("  reference (raki-style, alpha*sqrt(gamma)*bracket):\n");
    std::printf("    Sx = %+.12g  Sy = %+.12g  Sz = %+.12g  tau = %+.12g\n",
                ref.Sx, ref.Sy, ref.Sz, ref.tau);
    std::printf("  current GRMHDRHS.cpp pipeline (sqrt(gamma)*bracket only):\n");
    std::printf("    Sx = %+.12g  Sy = %+.12g  Sz = %+.12g  tau = %+.12g\n",
                pipe.Sx, pipe.Sy, pipe.Sz, pipe.tau);

    // tau has always carried its own alpha factor (baked into
    // add_geometric_sources itself), the two must already agree.
    check_close("tau: pipeline == reference", pipe.tau, ref.tau);

    // Sx is the one this test exists to catch: the current pipeline is
    // documented/intended to match the reference (both are meant to be the
    // production RHS contribution for the same physical setup), but the
    // caller's `sqrtg0 * rhs_sources[0]` is missing the alpha factor that
    // raki_reference_sources applies explicitly. Report the ratio: if this
    // fails with pipe.Sx/ref.Sx ~= 1/alpha, that IS the bug (a whole missing
    // factor of the lapse), not a rounding-level disagreement.
    if (std::fabs(ref.Sx) > 1.0e-300)
    {
        std::printf("  Sx ratio reference/pipeline = %.6f  (expect alpha = %.6f "
                    "if the pipeline is missing exactly one factor of alpha)\n",
                    ref.Sx / pipe.Sx, alpha);
    }
    check_close("Sx: pipeline == reference (momentum source, full formula)",
               pipe.Sx, ref.Sx);
    check_close("Sy: pipeline == reference", pipe.Sy, ref.Sy, 1.0e-9);
    check_close("Sz: pipeline == reference", pipe.Sz, ref.Sz, 1.0e-9);
}

// T2: general curved metric with nonzero shift and a moving, magnetised
// fluid, exercises every term in the momentum-source bracket (the
// T^{0i} beta^l d_j gamma_il, T^0_i d_j beta^i, and beta.dbeta pieces that
// T1's beta=0 configuration cannot reach), still checked against the same
// raki-style full covariant reference.
static void test_general_curved_state()
{
    std::printf("T2 general curved state (shift, moving magnetised fluid)\n");

    GRMetricState g{};
    g.alpha = 0.7312;
    g.betax = 0.1234; g.betay = -0.0871; g.betaz = 0.0435;
    g.gxx = 1.3100; g.gxy = 0.1700; g.gxz = -0.0900;
    g.gyy = 1.1900; g.gyz = 0.0600;
    g.gzz = 0.9700;

    GRMHDPrimState prim{};
    prim.rho = 0.8130; prim.eps = 0.3310; prim.press = 0.1790;
    prim.velx = 0.2100; prim.vely = -0.1300; prim.velz = 0.0900;
    prim.Bx = 0.3300; prim.By = 0.1500; prim.Bz = -0.2400;

    const Real K[3][3] = {{0.05, 0.01, -0.02},
                          {0.01, 0.04, 0.015},
                          {-0.02, 0.015, 0.03}};

    GRMHDSources::SpatialMetricDerivs d{};
    for (int j = 0; j < 3; ++j)
    {
        d.dalpha[j] = 0.01 * (j + 1);
        for (int i = 0; i < 3; ++i)
        {
            d.dbeta[j][i] = 0.003 * (i + 1) - 0.001 * j;
        }
        d.dgamma[j][0][0] = 0.02 * (j + 1);
        d.dgamma[j][1][1] = 0.015 * (j + 1);
        d.dgamma[j][2][2] = -0.01 * (j + 1);
        d.dgamma[j][0][1] = d.dgamma[j][1][0] = 0.004 * (j + 1);
        d.dgamma[j][0][2] = d.dgamma[j][2][0] = -0.002 * (j + 1);
        d.dgamma[j][1][2] = d.dgamma[j][2][1] = 0.003 * (j + 1);
    }

    const GRMHDStressTensor4D T = GRMHD_ComputeStressTensor4D(prim, g);
    const RakiSources ref  = raki_reference_sources(T, g, K, d);
    const RakiSources pipe = current_pipeline_sources(prim, g, K, d);

    check_close("tau: pipeline == reference", pipe.tau, ref.tau);
    check_close("Sx: pipeline == reference", pipe.Sx, ref.Sx, 1.0e-9);
    check_close("Sy: pipeline == reference", pipe.Sy, ref.Sy, 1.0e-9);
    check_close("Sz: pipeline == reference", pipe.Sz, ref.Sz, 1.0e-9);
}

int main()
{
    std::printf("GRMHDSources.hpp / GRMHDRHS.cpp source-term densitization "
                "standalone test\n\n");
    test_tov_like_hydrostatic_point();
    std::printf("\n");
    test_general_curved_state();

    if (failures == 0)
    {
        std::printf("\nAll GRMHD source-term checks passed.\n");
        return 0;
    }
    std::printf("\n%d check(s) FAILED.\n", failures);
    return 1;
}

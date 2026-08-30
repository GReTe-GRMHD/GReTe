// Standalone correctness test for Source/GRMHD/SotonHLLE.hpp; compiles
// with plain g++ against the minimal checked-in AMReX stand-ins in
// Tests/GRMHD/stub_amrex/ (no built AMReX or RePrimAnd required).
//
// The reference values are re-derived here from planning/spritz_equations.md
// ("Conserved variables" section) and from the Cactus thorn this header was
// ported from (SotonGRMHD/src/Soton_HLLE2.cc, grmhd_physical_flux_dir /
// grmhd_state_wave_speeds), not from SotonHLLE.hpp itself; the point is to
// catch the header disagreeing with its own source material.
//
// Build and run:  Tests/GRMHD/run_soton_hlle_test.sh

// The real GRMHDExternal.hpp pulls in CCZ4Geometry.hpp/Tensor.hpp, far
// beyond what Tests/GRMHD/stub_amrex/ stands in for.  Define the plain-data
// structs here, matching Source/GRMHD/GRMHDExternal.hpp:31-60 exactly; its
// own include guard then makes any #include of it a no-op.  Same shim as
// Tests/GRMHD/test_afd_conservation.cpp.
#include <AMReX_REAL.H>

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
#endif

#ifndef AMREX_GPU_HOST_DEVICE
#define AMREX_GPU_HOST_DEVICE
#endif
#ifndef AMREX_FORCE_INLINE
#define AMREX_FORCE_INLINE
#endif

// Mirrors the declaration in Source/GRMHD/GRMHDExternal.hpp:67-70; a
// default argument may be given only once per translation unit, and
// SotonHLLE.hpp's definition (included below) intentionally omits the
// `= -1.0` defaults, exactly as GRMHDExternal.hpp does for real builds.
AMREX_GPU_HOST_DEVICE void
GRMHD_HLLE(const GRMHDPrimState &prim_L, const GRMHDPrimState &prim_R,
           const GRMetricState &metric, int direction,
           amrex::Real adiabatic_gamma, GRMHDConsFlux &flux_star,
           amrex::Real cs2_L = -1.0, amrex::Real cs2_R = -1.0);

#include "SotonHLLE.hpp"

#include <cassert>
#include <cmath>
#include <cstdio>
#include <initializer_list>

using amrex::Real;

// ---------------------------------------------------------------------
// Test fixtures
// ---------------------------------------------------------------------

// Flat space: alpha = 1, beta = 0, gamma_ij = delta_ij, det = 1.
static GRMetricState flat_metric()
{
    return GRMetricState{1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0};
}

// A deliberately generic curved metric: non-unit lapse, non-zero shift,
// non-zero off-diagonal 3-metric, det(gamma) != 1.  Chosen so that every
// term in the flux and in the wave speeds is exercised; positive-definite
// (diagonally dominant) so sqrt(det) is real.
static GRMetricState curved_metric()
{
    return GRMetricState{0.83,  0.11, -0.07, 0.04,
                         1.21,  0.13,  0.05, 1.34, -0.09, 1.17};
}

// A state with B^i v_i != 0; this is what makes the spurious -Bv*Bv term
// in tau observable.  B is not parallel or orthogonal to v.
static GRMHDPrimState oblique_state()
{
    return GRMHDPrimState{/*rho=*/1.7,  /*press=*/0.62, /*eps=*/1.4,
                          /*velx=*/0.23, /*vely=*/-0.17, /*velz=*/0.31,
                          /*Bx=*/0.51,  /*By=*/0.29,   /*Bz=*/-0.44};
}

// ---------------------------------------------------------------------
// Independent reference implementation (Spritz / Soton_HLLE2.cc)
// ---------------------------------------------------------------------

static Real ref_lower_dot(Real ax, Real ay, Real az, Real bx, Real by, Real bz,
                          const GRMetricState &g)
{
    return ax * (g.gxx * bx + g.gxy * by + g.gxz * bz) +
           ay * (g.gxy * bx + g.gyy * by + g.gyz * bz) +
           az * (g.gxz * bx + g.gyz * by + g.gzz * bz);
}

static Real ref_det(const GRMetricState &g)
{
    return g.gxx * (g.gyy * g.gzz - g.gyz * g.gyz) -
           g.gxy * (g.gxy * g.gzz - g.gyz * g.gxz) +
           g.gxz * (g.gxy * g.gyz - g.gyy * g.gxz);
}

//! tau from planning/spritz_equations.md, written in the *unsimplified*
//! form  (rho h + b^2) W^2 - (p_gas + p_mag) - alpha^2 (b^0)^2 - D,
//! densitized by sqrt(det gamma) to match RePrimAnd's cons_vars_mhd
//! convention (see the plan's Global Constraints).  Not
//! algebraically pre-simplified, so that it is an independent check on the
//! simplified expression the header uses.
static Real reference_tau(const GRMHDPrimState &p, const GRMetricState &g)
{
    const Real v2 = ref_lower_dot(p.velx, p.vely, p.velz,
                                  p.velx, p.vely, p.velz, g);
    const Real W = 1.0 / std::sqrt(1.0 - v2);
    const Real h = 1.0 + p.eps + p.press / p.rho;
    const Real B2 = ref_lower_dot(p.Bx, p.By, p.Bz, p.Bx, p.By, p.Bz, g);
    const Real Bv = ref_lower_dot(p.Bx, p.By, p.Bz,
                                  p.velx, p.vely, p.velz, g);
    const Real b2 = B2 / (W * W) + Bv * Bv;
    const Real b0 = W * Bv / g.alpha;              // b^0
    const Real p_mag = 0.5 * b2;
    const Real sqrtg = std::sqrt(ref_det(g));
    const Real D = sqrtg * p.rho * W;
    return sqrtg * ((p.rho * h + b2) * W * W - (p.press + p_mag) -
                    g.alpha * g.alpha * b0 * b0) -
           D;
}

//! The full 5-vector (D, S_x, S_y, S_z, tau), same conventions.
static void reference_conserved(const GRMHDPrimState &p,
                                const GRMetricState &g, Real U_out[5])
{
    const Real v2 = ref_lower_dot(p.velx, p.vely, p.velz,
                                  p.velx, p.vely, p.velz, g);
    const Real W = 1.0 / std::sqrt(1.0 - v2);
    const Real h = 1.0 + p.eps + p.press / p.rho;
    const Real B2 = ref_lower_dot(p.Bx, p.By, p.Bz, p.Bx, p.By, p.Bz, g);
    const Real Bv = ref_lower_dot(p.Bx, p.By, p.Bz,
                                  p.velx, p.vely, p.velz, g);
    const Real sqrtg = std::sqrt(ref_det(g));

    const Real vlow[3] = {
        g.gxx * p.velx + g.gxy * p.vely + g.gxz * p.velz,
        g.gxy * p.velx + g.gyy * p.vely + g.gyz * p.velz,
        g.gxz * p.velx + g.gyz * p.vely + g.gzz * p.velz};
    const Real Blow[3] = {
        g.gxx * p.Bx + g.gxy * p.By + g.gxz * p.Bz,
        g.gxy * p.Bx + g.gyy * p.By + g.gyz * p.Bz,
        g.gxz * p.Bx + g.gyz * p.By + g.gzz * p.Bz};

    const Real Q = p.rho * h * W * W + B2;
    U_out[0] = sqrtg * p.rho * W;
    for (int m = 0; m < 3; ++m)
        U_out[m + 1] = sqrtg * (Q * vlow[m] - Bv * Blow[m]);
    U_out[4] = reference_tau(p, g);
}

static void check_close(Real got, Real want, Real tol, const char *what)
{
    const Real scale = std::fabs(want) > 1.0 ? std::fabs(want) : 1.0;
    const Real err = std::fabs(got - want) / scale;
    if (!(err <= tol))
    {
        std::fprintf(stderr,
                     "FAIL %s: got %.17g, want %.17g, rel err %.3g > %.3g\n",
                     what, got, want, err, tol);
        std::abort();
    }
}

// ---------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------

//! tau from state_and_flux must equal the Spritz definition, in flat AND
//! curved space, for a state with B^i v_i != 0.  This is the test that the
//! spurious "- Bv*Bv" term fails.
static void test_tau_matches_spritz()
{
    const GRMHDPrimState p = oblique_state();
    for (const GRMetricState &g : {flat_metric(), curved_metric()})
    {
        const auto sf = SotonHLLE::state_and_flux(p, g, 0, 5.0 / 3.0);
        check_close(sf.U[4], reference_tau(p, g), 1.0e-13, "tau");
    }
}

//! All five conserved components, all three sweep directions, curved metric.
static void test_conserved_vector_matches_reference()
{
    const GRMHDPrimState p = oblique_state();
    const GRMetricState g = curved_metric();
    Real want[5];
    reference_conserved(p, g, want);
    static const char *names[5] = {"D", "S_x", "S_y", "S_z", "tau"};
    for (int dir = 0; dir < 3; ++dir)
    {
        const auto sf = SotonHLLE::state_and_flux(p, g, dir, 5.0 / 3.0);
        for (int n = 0; n < 5; ++n)
            check_close(sf.U[n], want[n], 1.0e-13, names[n]);
    }
}

//! With identical left and right states, HLLE must return the physical
//! flux of that state exactly, for every component and every direction,
//! the dissipation term sL*sR*(U_R - U_L) vanishes identically.  A wrong
//! U would still cancel here, so this is a flux check, not a tau check;
//! it guards against the tau fix perturbing F[4].
static void test_equal_states_give_physical_flux()
{
    const GRMHDPrimState p = oblique_state();
    const GRMetricState g = curved_metric();
    static const char *names[5] = {"F_D", "F_Sx", "F_Sy", "F_Sz", "F_tau"};
    for (int dir = 0; dir < 3; ++dir)
    {
        const auto sf = SotonHLLE::state_and_flux(p, g, dir, 5.0 / 3.0);
        GRMHDConsFlux flux{};
        GRMHD_HLLE(p, p, g, dir, 5.0 / 3.0, flux);
        const auto *got = reinterpret_cast<const Real *>(&flux);
        for (int n = 0; n < 5; ++n)
            check_close(got[n], sf.F[n], 1.0e-13, names[n]);
    }
}

//! Every output stays finite for the fixtures above (the old test's only
//! real assertion; kept).
static void test_outputs_finite()
{
    const GRMHDPrimState p = oblique_state();
    const GRMetricState g = curved_metric();
    GRMHDConsFlux flux{};
    GRMHD_HLLE(p, p, g, 1, 4.0 / 3.0, flux);
    const auto *values = reinterpret_cast<const Real *>(&flux);
    for (int n = 0; n < 5; ++n)
        assert(std::isfinite(values[n]));
}

//! The thorn's pure-GRHD branch (Soton_HLLE2.cc, grhd_banyuls_wave_speeds),
//! re-derived here from Banyuls et al.:
//!   lambda_+- = alpha/(1 - v^2 cs^2) * ( v^d (1-cs^2)
//!                 +- cs sqrt( (1-v^2)(gamma^dd (1-v^2 cs^2)
//!                                      - (v^d)^2 (1-cs^2)) ) ) - beta^d
static void ref_banyuls_speeds(const GRMHDPrimState &p,
                               const GRMetricState &g, int dir, Real cs2,
                               Real &lambda_m, Real &lambda_p)
{
    const Real v2 = ref_lower_dot(p.velx, p.vely, p.velz,
                                  p.velx, p.vely, p.velz, g);
    const Real vcon[3] = {p.velx, p.vely, p.velz};
    const Real beta[3] = {g.betax, g.betay, g.betaz};

    // gamma^dd via cofactor / det, matching SotonHLLE::inverse_diagonal.
    const Real det = ref_det(g);
    const Real guu[3] = {(g.gyy * g.gzz - g.gyz * g.gyz) / det,
                         (g.gxx * g.gzz - g.gxz * g.gxz) / det,
                         (g.gxx * g.gyy - g.gxy * g.gxy) / det};

    const Real cs = std::sqrt(cs2);
    const Real denom = 1.0 - v2 * cs2;
    const Real vd = vcon[dir];
    const Real root = std::sqrt((1.0 - v2) * (guu[dir] * (1.0 - v2 * cs2) -
                                              vd * vd * (1.0 - cs2)));
    lambda_m = g.alpha * (vd * (1.0 - cs2) - cs * root) / denom - beta[dir];
    lambda_p = g.alpha * (vd * (1.0 - cs2) + cs * root) / denom - beta[dir];
}

//! With B^i = 0 the MHD fast-magnetosonic speeds must collapse onto the
//! Banyuls acoustic speeds exactly (b^2 = 0 => va2 = 0 => u2 = cs2).
static void test_wave_speeds_reduce_to_banyuls()
{
    GRMHDPrimState p = oblique_state();
    p.Bx = 0.0;
    p.By = 0.0;
    p.Bz = 0.0;
    const GRMetricState g = curved_metric();
    const Real gamma = 5.0 / 3.0;
    const Real h = 1.0 + p.eps + p.press / p.rho;
    const Real cs2 = gamma * p.press / (p.rho * h);

    for (int dir = 0; dir < 3; ++dir)
    {
        Real want_m, want_p;
        ref_banyuls_speeds(p, g, dir, cs2, want_m, want_p);
        const auto sf = SotonHLLE::state_and_flux(p, g, dir, gamma);
        check_close(sf.lambda_minus, want_m, 1.0e-13, "lambda_minus (B=0)");
        check_close(sf.lambda_plus, want_p, 1.0e-13, "lambda_plus (B=0)");
    }
}

//! Basic physical sanity of the magnetised speeds: ordered, subluminal
//! relative to the coordinate light cone (|lambda + beta^d| <= alpha *
//! sqrt(gamma^dd)), and bracketing the fluid advection speed
//! alpha v^d - beta^d.  Also: adding a magnetic field must not slow the
//! fast wave down below the acoustic one.
static void test_wave_speeds_sane_with_field()
{
    const GRMHDPrimState magnetised = oblique_state();
    GRMHDPrimState unmagnetised = magnetised;
    unmagnetised.Bx = 0.0;
    unmagnetised.By = 0.0;
    unmagnetised.Bz = 0.0;
    const GRMetricState g = curved_metric();
    const Real gamma = 5.0 / 3.0;
    const Real det = ref_det(g);
    const Real guu[3] = {(g.gyy * g.gzz - g.gyz * g.gyz) / det,
                         (g.gxx * g.gzz - g.gxz * g.gxz) / det,
                         (g.gxx * g.gyy - g.gxy * g.gxy) / det};
    const Real vcon[3] = {magnetised.velx, magnetised.vely, magnetised.velz};
    const Real beta[3] = {g.betax, g.betay, g.betaz};

    for (int dir = 0; dir < 3; ++dir)
    {
        const auto mag = SotonHLLE::state_and_flux(magnetised, g, dir, gamma);
        const auto aco =
            SotonHLLE::state_and_flux(unmagnetised, g, dir, gamma);

        assert(mag.lambda_minus <= mag.lambda_plus);

        const Real advect = g.alpha * vcon[dir] - beta[dir];
        assert(mag.lambda_minus <= advect && advect <= mag.lambda_plus);

        const Real light = g.alpha * std::sqrt(guu[dir]);
        assert(std::fabs(mag.lambda_minus + beta[dir]) <= light * (1.0 + 1e-12));
        assert(std::fabs(mag.lambda_plus + beta[dir]) <= light * (1.0 + 1e-12));

        assert(mag.lambda_plus >= aco.lambda_plus - 1e-13);
        assert(mag.lambda_minus <= aco.lambda_minus + 1e-13);
    }
}

//! Degenerate inputs must degrade gracefully (finite outputs), the way
//! Soton_HLLE2.cc's floors and denominator fallback do, not divide by
//! zero.  In an optimised build AMREX_ASSERT is compiled out, so asserts
//! alone are not guards.  Every case here is a state the atmosphere /
//! low-density regions of a real run actually produce.
static void test_degenerate_states_stay_finite()
{
    const GRMetricState g = curved_metric();
    const Real gamma = 5.0 / 3.0;

    GRMHDPrimState cases[4] = {oblique_state(), oblique_state(),
                               oblique_state(), oblique_state()};
    cases[0].rho = 0.0;                  // vacuum: h = 1 + eps + p/rho
    cases[1].press = 0.0;                // cold: cs2 = 0
    cases[2].rho = 0.0;
    cases[2].press = 0.0;                // both
    cases[3].velx = 0.0;                 // v -> 0 with a strong field,
    cases[3].vely = 0.0;                 // driving 1 - v^2 u^2 -> 1 but
    cases[3].velz = 0.0;                 // Bv -> 0
    cases[3].Bx = 1.0e3;

    GRMetricState small_alpha = g;
    small_alpha.alpha = 1.0e-16;         // deep inside a horizon

    for (int c = 0; c < 4; ++c)
    {
        for (const GRMetricState &gg : {g, small_alpha})
        {
            for (int dir = 0; dir < 3; ++dir)
            {
                const auto sf =
                    SotonHLLE::state_and_flux(cases[c], gg, dir, gamma);
                for (int n = 0; n < 5; ++n)
                {
                    assert(std::isfinite(sf.U[n]));
                    assert(std::isfinite(sf.F[n]));
                }
                assert(std::isfinite(sf.lambda_minus));
                assert(std::isfinite(sf.lambda_plus));
                assert(sf.lambda_minus <= sf.lambda_plus);

                GRMHDConsFlux flux{};
                GRMHD_HLLE(cases[c], cases[c], gg, dir, gamma, flux);
                const auto *out = reinterpret_cast<const Real *>(&flux);
                for (int n = 0; n < 5; ++n)
                    assert(std::isfinite(out[n]));
            }
        }
    }
}

//! The floors must not perturb a healthy state: with rho and press well
//! above the floors, results are bit-for-bit those of the
//! unfloored formulas.
static void test_floors_do_not_perturb_healthy_states()
{
    const GRMHDPrimState p = oblique_state();
    const GRMetricState g = curved_metric();
    Real want[5];
    reference_conserved(p, g, want);
    const auto sf = SotonHLLE::state_and_flux(p, g, 0, 5.0 / 3.0);
    for (int n = 0; n < 5; ++n)
        check_close(sf.U[n], want[n], 1.0e-13, "U (floors inactive)");
}

//! An explicitly supplied cs^2 must be used verbatim for the wave speeds,
//! while a negative one falls back to the gamma law, matching the
//! cs_l/cs_r arguments Soton_HLLE2.cc's computeflux* take.  The conserved
//! state and the physical fluxes must not depend on cs^2 at all.
static void test_explicit_sound_speed_is_used()
{
    GRMHDPrimState p = oblique_state();
    p.Bx = 0.0;
    p.By = 0.0;
    p.Bz = 0.0; // B = 0 so the MHD speeds reduce to Banyuls exactly
    const GRMetricState g = curved_metric();
    const Real gamma = 5.0 / 3.0;

    // A cs^2 deliberately different from the gamma-law value.
    const Real cs2_explicit = 0.09;

    for (int dir = 0; dir < 3; ++dir)
    {
        Real want_m, want_p;
        ref_banyuls_speeds(p, g, dir, cs2_explicit, want_m, want_p);
        const auto sf =
            SotonHLLE::state_and_flux(p, g, dir, gamma, cs2_explicit);
        check_close(sf.lambda_minus, want_m, 1.0e-13, "lambda_m (explicit cs2)");
        check_close(sf.lambda_plus, want_p, 1.0e-13, "lambda_p (explicit cs2)");

        // Negative cs2 => gamma-law fallback, identical to the 4-arg call.
        const auto fallback = SotonHLLE::state_and_flux(p, g, dir, gamma, -1.0);
        const auto legacy = SotonHLLE::state_and_flux(p, g, dir, gamma);
        check_close(fallback.lambda_minus, legacy.lambda_minus, 1.0e-15,
                    "lambda_m (gamma-law fallback)");
        check_close(fallback.lambda_plus, legacy.lambda_plus, 1.0e-15,
                    "lambda_p (gamma-law fallback)");

        // cs^2 must not touch U or F.
        for (int n = 0; n < 5; ++n)
        {
            check_close(sf.U[n], legacy.U[n], 1.0e-15, "U (cs2-independent)");
            check_close(sf.F[n], legacy.F[n], 1.0e-15, "F (cs2-independent)");
        }
    }
}

int main()
{
    test_tau_matches_spritz();
    test_conserved_vector_matches_reference();
    test_equal_states_give_physical_flux();
    test_outputs_finite();
    test_wave_speeds_reduce_to_banyuls();
    test_wave_speeds_sane_with_field();
    test_degenerate_states_stay_finite();
    test_floors_do_not_perturb_healthy_states();
    test_explicit_sound_speed_is_used();
    std::printf("test_soton_hlle: all checks passed\n");
    return 0;
}

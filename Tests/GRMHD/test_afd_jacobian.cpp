/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// ===========================================================================
// Checks Source/GRMHD/SotonAFDJacobian.hpp block by block against
// independent finite-difference references.  The rest of the AFD path relies
// on this Jacobian, so this test has to pass first.
//
// Build and run (from the GReTe repo root):
//   Tests/GRMHD/run_afd_jacobian_test.sh
// or directly:
//   g++ -O2 -Wall -Wextra -g -DAMREX_DEBUG -I Tests/GRMHD/stub_amrex
//       -I Source/GRMHD -o /tmp/t Tests/GRMHD/test_afd_jacobian.cpp && /tmp/t
//
// The finite-difference references are independent of SotonAFDJacobian.hpp.
// They use only
//   * SotonHLLE::state_and_flux  (U_H(P,B,g) and F^d_H(P,B,g)),
//   * ComputeBFromA::curl        (the discrete curl the code applies),
//   * gauge_flux() below, transcribed from the gauge flux formula,
//   * con2prim_ref() below, a Newton solve that uses only state_and_flux.
//
// ASSERTIONS: AMREX_ALWAYS_ASSERT (active in every build type), never plain
// assert(), never a printed-and-ignored failure.
// ===========================================================================

#include <AMReX_REAL.H>

// The real GRMHDExternal.hpp pulls in CCZ4Geometry.hpp/Tensor.hpp, far beyond
// what Tests/GRMHD/stub_amrex/ stands in for.  Define the plain-data structs
// here, matching Source/GRMHD/GRMHDExternal.hpp:31-60 exactly; its own include
// guard then makes the #include in SotonAFDJacobian.hpp a no-op.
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

// Tests/GRMHD/stub_amrex/AMReX_GpuQualifiers.H (checked in, not to be
// modified) provides AMREX_GPU_DEVICE and AMREX_FORCE_INLINE but not
// AMREX_GPU_HOST_DEVICE, which SotonHLLE.hpp uses.  Supply it here.
#ifndef AMREX_GPU_HOST_DEVICE
#define AMREX_GPU_HOST_DEVICE
#endif

#include "AFDAO5.hpp"
#include "ComputeBFromA.hpp"
#include "SotonAFDJacobian.hpp"
#include "SotonHLLE.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>

// AMREX_ALWAYS_ASSERT is not part of the minimal stub set; define the same
// semantics here (abort, regardless of build type).
#ifndef AMREX_ALWAYS_ASSERT
#define AMREX_ALWAYS_ASSERT(cond)                                             \
    do {                                                                      \
        if (!(cond))                                                          \
        {                                                                     \
            std::fprintf(stderr,                                              \
                         "AMREX_ALWAYS_ASSERT FAILED: %s  at %s:%d\n", #cond, \
                         __FILE__, __LINE__);                                 \
            std::abort();                                                     \
        }                                                                     \
    } while (0)
#endif

using Real = amrex::Real;
namespace J = SotonAFDJacobian;

static int g_failures = 0;

// ---------------------------------------------------------------------------
// Comparison policy.  Entries are compared with
//     rel = |got - ref| / (|ref| + block_scale)
// where block_scale is the largest |ref| in the block being checked.  Dividing
// by the entry alone is meaningless for entries that are ~0 relative to their
// neighbours, because the FD reference for those is pure cancellation noise.
// ---------------------------------------------------------------------------
static bool check(const char *what, Real got, Real ref, Real block_scale,
                  Real tol, Real &worst)
{
    const Real den = std::fabs(ref) + block_scale;
    const Real rel = (den > 0.0) ? std::fabs(got - ref) / den : std::fabs(got - ref);
    if (rel > worst)
        worst = rel;
    if (!(rel <= tol) || !std::isfinite(got) || !std::isfinite(ref))
    {
        std::fprintf(stderr,
                     "  FAIL %s: got % .17g  ref % .17g  rel %.3g > tol %.3g\n",
                     what, got, ref, rel, tol);
        ++g_failures;
        return false;
    }
    return true;
}

// ===========================================================================
//                      Independent reference
// ===========================================================================

//! p = (Gamma-1) rho eps, the only EOS in play (gamma-law, no Y_e).
static GRMHDPrimState make_prim(Real rho, Real vx, Real vy, Real vz, Real eps,
                                const Real B[3], Real gamma)
{
    GRMHDPrimState p{};
    p.rho   = rho;
    p.eps   = eps;
    p.press = (gamma - 1.0) * rho * eps;
    p.velx  = vx;
    p.vely  = vy;
    p.velz  = vz;
    p.Bx    = B[0];
    p.By    = B[1];
    p.Bz    = B[2];
    return p;
}

//! The four gauge flux rows:
//!   F^d_Ai  = delta^d_i ( alpha Psi/sqrt(g) - beta^j A_j )
//!   F^d_Psi = alpha sqrt(g) gamma^{dj} A_j - beta^d Psi
//! Written here independently, not taken from SotonAFDJacobian.hpp.
static void gauge_flux(const GRMetricState &g, int d, const Real A[3], Real Psi,
                       Real F[4])
{
    const Real det = g.gxx * (g.gyy * g.gzz - g.gyz * g.gyz) -
                     g.gxy * (g.gxy * g.gzz - g.gyz * g.gxz) +
                     g.gxz * (g.gxy * g.gyz - g.gyy * g.gxz);
    const Real sqrtg = std::sqrt(det);
    // inverse 3-metric (upper indices)
    Real gu[3][3];
    gu[0][0] = (g.gyy * g.gzz - g.gyz * g.gyz) / det;
    gu[0][1] = (g.gxz * g.gyz - g.gxy * g.gzz) / det;
    gu[0][2] = (g.gxy * g.gyz - g.gxz * g.gyy) / det;
    gu[1][1] = (g.gxx * g.gzz - g.gxz * g.gxz) / det;
    gu[1][2] = (g.gxy * g.gxz - g.gxx * g.gyz) / det;
    gu[2][2] = (g.gxx * g.gyy - g.gxy * g.gxy) / det;
    gu[1][0] = gu[0][1];
    gu[2][0] = gu[0][2];
    gu[2][1] = gu[1][2];

    const Real beta[3] = {g.betax, g.betay, g.betaz};
    const Real gauge   = g.alpha * Psi / sqrtg -
                       (beta[0] * A[0] + beta[1] * A[1] + beta[2] * A[2]);
    for (int i = 0; i < 3; ++i)
        F[i] = (i == d) ? gauge : 0.0;
    F[3] = g.alpha * sqrtg *
               (gu[d][0] * A[0] + gu[d][1] * A[1] + gu[d][2] * A[2]) -
           beta[d] * Psi;
}

//! Dense 5x5 Gaussian elimination with partial pivoting (test-local).
static bool solve5(Real A[5][5], Real b[5])
{
    for (int k = 0; k < 5; ++k)
    {
        int p     = k;
        Real best = std::fabs(A[k][k]);
        for (int i = k + 1; i < 5; ++i)
            if (std::fabs(A[i][k]) > best)
            {
                best = std::fabs(A[i][k]);
                p    = i;
            }
        if (!(best > 0.0))
            return false;
        if (p != k)
        {
            for (int j = 0; j < 5; ++j)
            {
                Real t  = A[k][j];
                A[k][j] = A[p][j];
                A[p][j] = t;
            }
            Real t = b[k];
            b[k]   = b[p];
            b[p]   = t;
        }
        for (int i = k + 1; i < 5; ++i)
        {
            const Real f = A[i][k] / A[k][k];
            for (int j = k; j < 5; ++j)
                A[i][j] -= f * A[k][j];
            b[i] -= f * b[k];
        }
    }
    for (int i = 4; i >= 0; --i)
    {
        Real s = b[i];
        for (int j = i + 1; j < 5; ++j)
            s -= A[i][j] * b[j];
        b[i] = s / A[i][i];
    }
    return true;
}

//! Independent con2prim: find P = (rho, vx, vy, vz, eps) such that
//! SotonHLLE::state_and_flux(P, B, g).U equals `Utar`.  Newton with an FD
//! Jacobian; uses only state_and_flux.  This is what makes "at fixed U_H"
//! meaningful in the block (2) and C_m references.
static bool con2prim_ref(const Real Utar[5], const Real B[3],
                         const GRMetricState &g, Real gamma, Real P[5])
{
    for (int it = 0; it < 200; ++it)
    {
        GRMHDPrimState p = make_prim(P[0], P[1], P[2], P[3], P[4], B, gamma);
        if (!(p.rho > 0.0) || !(p.eps > 0.0))
            return false;
        const auto sf = SotonHLLE::state_and_flux(p, g, 0, gamma);
        Real R[5];
        Real uscale = 0.0;
        for (int i = 0; i < 5; ++i)
            uscale = std::fmax(uscale, std::fabs(Utar[i]));
        Real rmax = 0.0;
        for (int i = 0; i < 5; ++i)
        {
            R[i] = sf.U[i] - Utar[i];
            if (!std::isfinite(R[i]))
                return false;
            rmax = std::fmax(rmax, std::fabs(R[i]));
        }
        // Converged when the residual has reached the roundoff floor of the
        // U(P) evaluation itself; no further progress is possible.
        if (rmax <= 4.0 * 2.220446049250313e-16 * uscale)
            return true;
        Real Jm[5][5];
        for (int c = 0; c < 5; ++c)
        {
            const Real hc = 1.0e-7 * std::fmax(1.0e-8, std::fabs(P[c]));
            Real Pp[5], Pm[5];
            for (int i = 0; i < 5; ++i)
                Pp[i] = Pm[i] = P[i];
            Pp[c] += hc;
            Pm[c] -= hc;
            const auto sp =
                SotonHLLE::state_and_flux(make_prim(Pp[0], Pp[1], Pp[2], Pp[3],
                                                    Pp[4], B, gamma),
                                          g, 0, gamma);
            const auto sm =
                SotonHLLE::state_and_flux(make_prim(Pm[0], Pm[1], Pm[2], Pm[3],
                                                    Pm[4], B, gamma),
                                          g, 0, gamma);
            for (int r = 0; r < 5; ++r)
                Jm[r][c] = (sp.U[r] - sm.U[r]) / (2.0 * hc);
        }
        Real dP[5];
        for (int i = 0; i < 5; ++i)
            dP[i] = -R[i];
        if (!solve5(Jm, dP))
            return false;

        // damping: keep the iterate inside the admissible region
        Real lambda = 1.0;
        for (int i = 0; i < 5; ++i)
            if (!std::isfinite(dP[i]))
                return false;
        while (lambda > 1.0e-8)
        {
            const Real rn = P[0] + lambda * dP[0];
            const Real en = P[4] + lambda * dP[4];
            const Real vx = P[1] + lambda * dP[1];
            const Real vy = P[2] + lambda * dP[2];
            const Real vz = P[3] + lambda * dP[3];
            const Real v2 = SotonHLLE::spatial_dot(vx, vy, vz, vx, vy, vz, g);
            if (rn > 0.0 && en > 0.0 && v2 < 0.999)
                break;
            lambda *= 0.5;
        }
        Real step = 0.0;
        for (int i = 0; i < 5; ++i)
        {
            P[i] += lambda * dP[i];
            step = std::fmax(step, std::fabs(lambda * dP[i]) /
                                       std::fmax(1.0e-12, std::fabs(P[i])));
        }
        if (step < 1.0e-17)
            return true;
    }
    return false;
}

// ---------------------------------------------------------------------------
// A stencil holder: A_stencil[j][k][m+2] = A_k sampled at offset m along
// direction j.  Only the six j != k slots feed ComputeBFromA::curl, exactly
// mirroring the eps^{ijk} sparsity of block (2).
// ---------------------------------------------------------------------------
struct AStencil
{
    Real a[3][3][ComputeBFromA::stencil_size];
};

static void curl_of(const AStencil &s, Real dx, Real B[3])
{
    ComputeBFromA::curl(/*Az_along_y*/ s.a[1][2], /*Ay_along_z*/ s.a[2][1],
                        /*Ax_along_z*/ s.a[2][0], /*Az_along_x*/ s.a[0][2],
                        /*Ay_along_x*/ s.a[0][1], /*Ax_along_y*/ s.a[1][0], dx,
                        /*sqrt_det_gamma=*/1.0,
                        // Zero background: this test probes dB/dA, and a
                        // uniform background field contributes nothing to
                        // any derivative with respect to A.
                        ComputeBFromA::BackgroundField{}, B);
}

//! Affine A field: A_k(x) = a0[k] + c[k][j] x_j.  On affine data every WENO
//! smoothness indicator of weno_recon_o5 takes the same value, so tau == 0
//! exactly, hence wbar[j] == gammas[j], wbarc == gamma_hi, and the live
//! nonlinear weights coincide with the optimal linear ones.  Moreover w
//! depends on tau only through tau^2, so dw/dA == 0 at such a state: the
//! "frozen at their unperturbed values" reference of the block (2) check is realised by
//! calling the actual ComputeBFromA::curl, with no weight surgery.
static AStencil affine_stencil(const Real a0[3], const Real c[3][3], Real dx)
{
    AStencil s{};
    for (int j = 0; j < 3; ++j)
        for (int k = 0; k < 3; ++k)
            for (int m = -ComputeBFromA::stencil_centre; m < ComputeBFromA::stencil_size - ComputeBFromA::stencil_centre; ++m)
                s.a[j][k][m + ComputeBFromA::stencil_centre] = a0[k] + c[k][j] * (m * dx);
    return s;
}

//! Test fields for A.
//!
//! The non-affine (quadratic + cubic) field is used by the
//! linearisation-gap check, where the WENO weights differ from the optimal
//! ones.
//!
//! The gently curved field (affine plus a small quadratic term) is used by
//! the block (2) check, which compares the linear-weight block (2) with a
//! finite difference of the actual curl and so needs weights close to
//! optimal. A purely affine A does not work: its dq0 array is constant, so
//! the weno_bz_o5 smoothness indicators vanish and the weights are
//! ill-conditioned. With a quadratic A, dq0 is linear and tau is zero.
//! The amplitude is large enough that the FD step HFD does not dominate the
//! curvature, and small enough that the O(quad_amp^2) deviation of the
//! weno_recon_o5 weights stays below the tolerances.
inline constexpr Real optimal_baseline_quad_amp = 1.0e-3;

static AStencil gently_curved_stencil(const Real a0[3], const Real c[3][3],
                                      Real dx, Real quad_amp)
{
    AStencil s{};
    for (int j = 0; j < 3; ++j)
        for (int k = 0; k < 3; ++k)
            for (int m = -ComputeBFromA::stencil_centre;
                 m < ComputeBFromA::stencil_size - ComputeBFromA::stencil_centre;
                 ++m)
            {
                const Real x = m * dx;
                s.a[j][k][m + ComputeBFromA::stencil_centre] =
                    a0[k] + c[k][j] * x + quad_amp * (k + 1) * x * x;
            }
    return s;
}

static AStencil curved_stencil(const Real a0[3], const Real c[3][3], Real dx)
{
    AStencil s{};
    for (int j = 0; j < 3; ++j)
        for (int k = 0; k < 3; ++k)
            for (int m = -ComputeBFromA::stencil_centre; m < ComputeBFromA::stencil_size - ComputeBFromA::stencil_centre; ++m)
            {
                const Real x = m * dx;
                s.a[j][k][m + ComputeBFromA::stencil_centre] = a0[k] + c[k][j] * x +
                                   0.37 * (k + 1) * x * x +
                                   0.11 * (j + 1) * x * x * x;
            }
    return s;
}

// ===========================================================================
//                                SCENARIO
// ===========================================================================
struct Scenario
{
    const char *name;
    GRMetricState g;
    Real rho, vx, vy, vz, eps;
    Real gamma;
    Real dx;
    Real a0[3];
    Real c[3][3];
    Real Avec[3];
    Real Psi;
};

// ---------------------------------------------------------------------------
static void run_scenario(const Scenario &sc)
{
    std::printf("\n================ scenario: %s ================\n", sc.name);
    const GRMetricState &g = sc.g;
    const Real gamma       = sc.gamma;

    // ---- state construction: B is the curl of the affine A stencil, so the
    // ---- hydro state and the vector-potential state are mutually consistent.
    // See gently_curved_stencil: affine data degenerates weno_bz_o5 now that
    // the curl carries AO(5,3)'s correction series.
    const AStencil S0 = gently_curved_stencil(sc.a0, sc.c, sc.dx,
                                              optimal_baseline_quad_amp);
    Real B0[3];
    curl_of(S0, sc.dx, B0);

    GRMHDPrimState prim = make_prim(sc.rho, sc.vx, sc.vy, sc.vz, sc.eps, B0, gamma);

    // =======================================================================
    // Vacuity guard: the state must be non-trivial.  Without these the off-sweep columns of blocks (2)
    // and (4) are silently untested and the whole test can pass on zeros.
    // =======================================================================
    {
        const Real Bmag = std::sqrt(B0[0] * B0[0] + B0[1] * B0[1] + B0[2] * B0[2]);
        const Real vmag = std::sqrt(sc.vx * sc.vx + sc.vy * sc.vy + sc.vz * sc.vz);
        const Real bmag = std::sqrt(g.betax * g.betax + g.betay * g.betay +
                                    g.betaz * g.betaz);
        Real dAmax = 0.0;
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k)
                dAmax = std::fmax(dAmax, std::fabs(AFDAO5::weno_deriv_o5(
                                             &S0.a[j][k][2], sc.dx)));
        const Real offdiag = std::fabs(g.gxy) + std::fabs(g.gxz) + std::fabs(g.gyz);
        std::printf("non-trivial state: |B|=%.6g |v|=%.6g |beta|=%.6g offdiag=%.6g "
                    "|dA|max=%.6g\n",
                    Bmag, vmag, bmag, offdiag, dAmax);
        AMREX_ALWAYS_ASSERT(Bmag > 1.0e-3);
        AMREX_ALWAYS_ASSERT(vmag > 1.0e-3);
        AMREX_ALWAYS_ASSERT(bmag > 1.0e-3);
        AMREX_ALWAYS_ASSERT(offdiag > 1.0e-3);
        AMREX_ALWAYS_ASSERT(dAmax > 1.0e-3);
        // Also: at least one B component must be non-zero in each slot that
        // block (2) couples through, or dFH_dB columns go untested.
        AMREX_ALWAYS_ASSERT(std::fabs(B0[0]) > 1.0e-3 &&
                            std::fabs(B0[1]) > 1.0e-3 &&
                            std::fabs(B0[2]) > 1.0e-3);
    }

    for (int dir = 0; dir < 3; ++dir)
    {
        std::printf("--- direction %d ---\n", dir);
        const auto sf0 = SotonHLLE::state_and_flux(prim, g, dir, gamma);
        Real U0[5];
        for (int i = 0; i < 5; ++i)
        {
            U0[i] = sf0.U[i];

        }
        GRMHDConsState cons{U0[0], U0[1], U0[2], U0[3], U0[4]};

        auto blocks = J::soton_afd_jacobian_blocks(prim, cons, g, dir, gamma);
        J::soton_afd_gauge_geometry_rows(g, dir, sc.Avec, sc.Psi, blocks);

        // ===================================================================
        // Vacuity guard: the LU must have been accepted, otherwise the
        // whole comparison below is zeros against zeros.
        // ===================================================================
        std::printf("lu_accepted = %s\n", blocks.lu_accepted ? "true" : "false");
        AMREX_ALWAYS_ASSERT(blocks.lu_accepted);

        // ===================================================================
        // Finiteness: every entry of every block is finite.
        // ===================================================================
        {
            bool ok = true;
            for (int r = 0; r < 5; ++r)
            {
                for (int c = 0; c < 5; ++c)
                    ok = ok && std::isfinite(blocks.HH[r][c]);
                for (int c = 0; c < 3; ++c)
                    ok = ok && std::isfinite(blocks.dFH_dB[r][c]);
            }
            for (int r = 0; r < 4; ++r)
            {
                for (int c = 0; c < 4; ++c)
                    ok = ok && std::isfinite(blocks.AA[r][c]);
                for (int c = 0; c < 5; ++c)
                    ok = ok && std::isfinite(blocks.AH[r][c]);
            }
            for (int r = 0; r < 9; ++r)
                for (int c = 0; c < 10; ++c)
                    ok = ok && std::isfinite(blocks.C[r][c]);
            AMREX_ALWAYS_ASSERT(ok);
            std::printf("finiteness: PASS\n");
        }

        // Baseline primitives recovered from U0, also the Newton seed for
        // every perturbed solve.  If this fails the reference cannot be
        // formed at all (part of the FD reference check).
        Real Pbase[5] = {prim.rho, prim.velx, prim.vely, prim.velz, prim.eps};
        AMREX_ALWAYS_ASSERT(con2prim_ref(U0, B0, g, gamma, Pbase));
        {
            Real e = 0.0;
            e = std::fmax(e, std::fabs(Pbase[0] - prim.rho));
            e = std::fmax(e, std::fabs(Pbase[4] - prim.eps));
            std::printf("con2prim round-trip residual: %.3g\n", e);
            AMREX_ALWAYS_ASSERT(e < 1.0e-10);
        }

        // ---- FD helper: block (1) column c, step h -------------------------
        auto fd_block1_col = [&](int c, Real h, Real dF[5], Real dFA[5]) -> bool
        {
            Real Up[5], Um[5];
            for (int i = 0; i < 5; ++i)
                Up[i] = Um[i] = U0[i];
            const Real hs = h * std::fmax(1.0e-6, std::fabs(U0[c]));
            Up[c] += hs;
            Um[c] -= hs;
            Real Pp[5], Pm[5];
            for (int i = 0; i < 5; ++i)
                Pp[i] = Pm[i] = Pbase[i];
            if (!con2prim_ref(Up, B0, g, gamma, Pp))
                return false;
            if (!con2prim_ref(Um, B0, g, gamma, Pm))
                return false;
            const auto sp = SotonHLLE::state_and_flux(
                make_prim(Pp[0], Pp[1], Pp[2], Pp[3], Pp[4], B0, gamma), g, dir,
                gamma);
            const auto sm = SotonHLLE::state_and_flux(
                make_prim(Pm[0], Pm[1], Pm[2], Pm[3], Pm[4], B0, gamma), g, dir,
                gamma);
            for (int r = 0; r < 5; ++r)
                dF[r] = (sp.F[r] - sm.F[r]) / (2.0 * hs);
            // block (3): the gauge flux does not read the hydro sector at all,
            // so re-evaluating it after a hydro perturbation must give 0.
            Real FAp[4], FAm[4];
            gauge_flux(g, dir, sc.Avec, sc.Psi, FAp);
            gauge_flux(g, dir, sc.Avec, sc.Psi, FAm);
            for (int r = 0; r < 4; ++r)
                dFA[r] = (FAp[r] - FAm[r]) / (2.0 * hs);
            dFA[4] = 0.0;
            return true;
        };

        // ===================================================================
        // FD reference check, h-sweep: the FD reference must show a truncation/cancellation
        // minimum, and every perturbed state must have stayed admissible.
        // ===================================================================
        {
            const Real hs[7] = {1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9};
            Real err[7];
            Real scale = 0.0;
            for (int r = 0; r < 5; ++r)
                for (int c = 0; c < 5; ++c)
                    scale = std::fmax(scale, std::fabs(blocks.HH[r][c]));
            int argmin  = -1;
            Real minerr = 1.0e300;
            for (int q = 0; q < 7; ++q)
            {
                Real e = 0.0;
                for (int c = 0; c < 5; ++c)
                {
                    Real dF[5], dFA[5];
                    const bool ok = fd_block1_col(c, hs[q], dF, dFA);
                    AMREX_ALWAYS_ASSERT(ok); // reference could not be formed
                    for (int r = 0; r < 5; ++r)
                        e = std::fmax(e, std::fabs(dF[r] - blocks.HH[r][c]) /
                                             (std::fabs(dF[r]) + scale));
                }
                err[q] = e;
                if (e < minerr)
                {
                    minerr = e;
                    argmin = q;
                }
            }
            std::printf("FD h-sweep (rel err vs h):");
            for (int q = 0; q < 7; ++q)
                std::printf("  %.0e:%.2e", hs[q], err[q]);
            std::printf("\n     minimum at h=%.0e (err %.3e)\n", hs[argmin], minerr);
            // A genuine truncation/cancellation minimum: the error must rise
            // again on both sides, i.e. the minimum is interior.
            AMREX_ALWAYS_ASSERT(argmin > 0 && argmin < 6);
            AMREX_ALWAYS_ASSERT(minerr < 1.0e-6);
        }

        const Real HFD = 1.0e-5; // working step, near the h-sweep minimum

        // ===================================================================
        // block (1) dF_H/dU_H, all 25 entries.
        // block (3) dF_A/dU_H, all 20 entries, must be zero.
        // ===================================================================
        {
            Real scale = 0.0;
            for (int r = 0; r < 5; ++r)
                for (int c = 0; c < 5; ++c)
                    scale = std::fmax(scale, std::fabs(blocks.HH[r][c]));
            Real worst3 = 0.0, worst4 = 0.0;
            for (int c = 0; c < 5; ++c)
            {
                Real dF[5], dFA[5];
                AMREX_ALWAYS_ASSERT(fd_block1_col(c, HFD, dF, dFA));
                for (int r = 0; r < 5; ++r)
                {
                    char nm[64];
                    std::snprintf(nm, sizeof(nm), "HH[%d][%d]", r, c);
                    check(nm, blocks.HH[r][c], dF[r], scale, 1.0e-6, worst3);
                }
                for (int r = 0; r < 4; ++r)
                {
                    // absolute criterion, < 1e-14
                    const Real d = std::fabs(blocks.AH[r][c] - dFA[r]);
                    if (d > worst4)
                        worst4 = d;
                    if (!(d < 1.0e-14))
                    {
                        std::fprintf(stderr, "  FAIL AH[%d][%d]: %.17g vs %.17g\n",
                                     r, c, blocks.AH[r][c], dFA[r]);
                        ++g_failures;
                    }
                }
            }
            std::printf("block(1) 25 entries: worst rel %.3e (tol 1e-6)\n", worst3);
            std::printf("block(3) 20 entries: worst abs %.3e (tol 1e-14)\n", worst4);
            AMREX_ALWAYS_ASSERT(worst3 <= 1.0e-6);
            AMREX_ALWAYS_ASSERT(worst4 < 1.0e-14);
        }

        // ===================================================================
        // block (4) dF_A/dU_A, all 16 entries, vs FD on the gauge flux.
        // Eigenvalues of the (A_d, Psi) 2x2.
        // ===================================================================
        {
            Real scale = 0.0;
            for (int r = 0; r < 4; ++r)
                for (int c = 0; c < 4; ++c)
                    scale = std::fmax(scale, std::fabs(blocks.AA[r][c]));
            Real worst = 0.0;
            for (int c = 0; c < 4; ++c)
            {
                Real Ap[3], Am[3], Pp = sc.Psi, Pm = sc.Psi;
                for (int i = 0; i < 3; ++i)
                    Ap[i] = Am[i] = sc.Avec[i];
                const Real base = (c < 3) ? sc.Avec[c] : sc.Psi;
                const Real h    = HFD * std::fmax(1.0e-6, std::fabs(base));
                if (c < 3)
                {
                    Ap[c] += h;
                    Am[c] -= h;
                }
                else
                {
                    Pp += h;
                    Pm -= h;
                }
                Real Fp[4], Fm[4];
                gauge_flux(g, dir, Ap, Pp, Fp);
                gauge_flux(g, dir, Am, Pm, Fm);
                for (int r = 0; r < 4; ++r)
                {
                    const Real ref = (Fp[r] - Fm[r]) / (2.0 * h);
                    char nm[64];
                    std::snprintf(nm, sizeof(nm), "AA[%d][%d]", r, c);
                    check(nm, blocks.AA[r][c], ref, scale, 1.0e-6, worst);
                }
            }
            std::printf("block(4) 16 entries: worst rel %.3e (tol 1e-6)\n", worst);
            AMREX_ALWAYS_ASSERT(worst <= 1.0e-6);

            // Eigenvalues of [[AA[d][d], AA[d][3]],[AA[3][d], AA[3][3]]]
            const Real a = blocks.AA[dir][dir], b = blocks.AA[dir][3];
            const Real cc = blocks.AA[3][dir], d = blocks.AA[3][3];
            const Real tr = a + d;
            const Real disc = (a - d) * (a - d) + 4.0 * b * cc;
            AMREX_ALWAYS_ASSERT(disc >= 0.0);
            const Real l1 = 0.5 * (tr - std::sqrt(disc));
            const Real l2 = 0.5 * (tr + std::sqrt(disc));
            // expected: -beta^d +/- alpha sqrt(gamma^{dd})
            const Real det = g.gxx * (g.gyy * g.gzz - g.gyz * g.gyz) -
                             g.gxy * (g.gxy * g.gzz - g.gyz * g.gxz) +
                             g.gxz * (g.gxy * g.gyz - g.gyy * g.gxz);
            Real guu[3];
            guu[0] = (g.gyy * g.gzz - g.gyz * g.gyz) / det;
            guu[1] = (g.gxx * g.gzz - g.gxz * g.gxz) / det;
            guu[2] = (g.gxx * g.gyy - g.gxy * g.gxy) / det;
            const Real beta[3] = {g.betax, g.betay, g.betaz};
            const Real e1 = -beta[dir] - g.alpha * std::sqrt(guu[dir]);
            const Real e2 = -beta[dir] + g.alpha * std::sqrt(guu[dir]);
            const Real sc6 = std::fmax(std::fabs(e1), std::fabs(e2));
            Real w6 = 0.0;
            check("gauge eig-", l1, e1, sc6, 1.0e-10, w6);
            check("gauge eig+", l2, e2, sc6, 1.0e-10, w6);
            std::printf("gauge eigenvalues: %.12g / %.12g vs %.12g / %.12g "
                        "(worst rel %.3e)\n",
                        l1, l2, e1, e2, w6);
            AMREX_ALWAYS_ASSERT(w6 <= 1.0e-10);
        }

        // ===================================================================
        // dFH_dB (5x3 local factor of block 2) vs direct B perturbation at
        // fixed U_H, the check that the -N M^{-1} dU/dB term is present.
        // ===================================================================
        {
            Real scale = 0.0;
            for (int r = 0; r < 5; ++r)
                for (int c = 0; c < 3; ++c)
                    scale = std::fmax(scale, std::fabs(blocks.dFH_dB[r][c]));
            Real worst = 0.0;
            for (int c = 0; c < 3; ++c)
            {
                Real Bp[3], Bm[3];
                for (int i = 0; i < 3; ++i)
                    Bp[i] = Bm[i] = B0[i];
                const Real h = HFD * std::fmax(1.0e-6, std::fabs(B0[c]));
                Bp[c] += h;
                Bm[c] -= h;
                Real Pp[5], Pm[5];
                for (int i = 0; i < 5; ++i)
                    Pp[i] = Pm[i] = Pbase[i];
                AMREX_ALWAYS_ASSERT(con2prim_ref(U0, Bp, g, gamma, Pp));
                AMREX_ALWAYS_ASSERT(con2prim_ref(U0, Bm, g, gamma, Pm));
                const auto sp = SotonHLLE::state_and_flux(
                    make_prim(Pp[0], Pp[1], Pp[2], Pp[3], Pp[4], Bp, gamma), g,
                    dir, gamma);
                const auto sm = SotonHLLE::state_and_flux(
                    make_prim(Pm[0], Pm[1], Pm[2], Pm[3], Pm[4], Bm, gamma), g,
                    dir, gamma);
                for (int r = 0; r < 5; ++r)
                {
                    const Real ref = (sp.F[r] - sm.F[r]) / (2.0 * h);
                    char nm[64];
                    std::snprintf(nm, sizeof(nm), "dFH_dB[%d][%d]", r, c);
                    check(nm, blocks.dFH_dB[r][c], ref, scale, 1.0e-6, worst);
                }
            }
            std::printf("     dFH_dB 15 entries: worst rel %.3e (tol 1e-6)\n", worst);
            AMREX_ALWAYS_ASSERT(worst <= 1.0e-6);
        }

        // ===================================================================
        // block (2): all per-offset entries
        //       (curl_stencil_n x 3 matrices x 5 x 4; 600 since the curl
        //        moved to afd_deriv_o5's wider stencil, was 300),
        // each against an FD reference that perturbs A_k at that offset only
        // and recomputes B through the actual ComputeBFromA::curl.
        // Psi column exactly zero; eps^{ijk} (j == k) exactly zero.
        // ===================================================================
        {
            Real HA[J::curl_stencil_n][3][5][4]; // [m-lo][j][row][k]
            Real scale = 0.0;
            for (int m = J::curl_stencil_lo_offset; m <= J::curl_stencil_hi_offset; ++m)
                for (int j = 0; j < 3; ++j)
                {
                    Real tmp[5][4];
                    J::soton_afd_block_HA(m, j, blocks, g, sc.dx, tmp);
                    for (int r = 0; r < 5; ++r)
                        for (int k = 0; k < 4; ++k)
                        {
                            HA[m - J::curl_stencil_lo_offset][j][r][k] = tmp[r][k];
                            scale = std::fmax(scale, std::fabs(tmp[r][k]));
                        }
                }
            AMREX_ALWAYS_ASSERT(scale > 0.0); // vacuity: HA is not all zeros

            int n_checked = 0, n_zero_expected = 0;
            Real worst7 = 0.0;
            bool t8 = true, t9 = true;
            for (int m = J::curl_stencil_lo_offset; m <= J::curl_stencil_hi_offset; ++m)
                for (int j = 0; j < 3; ++j)
                {
                    for (int r = 0; r < 5; ++r)
                    {
                        t8 = t8 && (HA[m - J::curl_stencil_lo_offset][j][r][3] == 0.0);
                        t9 = t9 && (HA[m - J::curl_stencil_lo_offset][j][r][j] == 0.0);
                    }
                    for (int k = 0; k < 4; ++k)
                    {
                        Real ref[5];
                        if (k == 3)
                        {
                            // Psi is not an input to the curl at all: the FD
                            // reference is identically zero by construction.
                            for (int r = 0; r < 5; ++r)
                                ref[r] = 0.0;
                            ++n_zero_expected;
                        }
                        else
                        {
                            AStencil Sp = S0, Sm = S0;
                            const Real base = S0.a[j][k][m + ComputeBFromA::stencil_centre];
                            const Real h =
                                HFD * std::fmax(1.0e-6, std::fabs(base));
                            Sp.a[j][k][m + ComputeBFromA::stencil_centre] += h;
                            Sm.a[j][k][m + ComputeBFromA::stencil_centre] -= h;
                            Real Bp[3], Bm[3];
                            curl_of(Sp, sc.dx, Bp);
                            curl_of(Sm, sc.dx, Bm);
                            Real Pp[5], Pm[5];
                            for (int i = 0; i < 5; ++i)
                                Pp[i] = Pm[i] = Pbase[i];
                            AMREX_ALWAYS_ASSERT(
                                con2prim_ref(U0, Bp, g, gamma, Pp));
                            AMREX_ALWAYS_ASSERT(
                                con2prim_ref(U0, Bm, g, gamma, Pm));
                            const auto sp = SotonHLLE::state_and_flux(
                                make_prim(Pp[0], Pp[1], Pp[2], Pp[3], Pp[4], Bp,
                                          gamma),
                                g, dir, gamma);
                            const auto sm = SotonHLLE::state_and_flux(
                                make_prim(Pm[0], Pm[1], Pm[2], Pm[3], Pm[4], Bm,
                                          gamma),
                                g, dir, gamma);
                            for (int r = 0; r < 5; ++r)
                                ref[r] = (sp.F[r] - sm.F[r]) / (2.0 * h);
                        }
                        for (int r = 0; r < 5; ++r)
                        {
                            char nm[80];
                            std::snprintf(nm, sizeof(nm), "HA(m=%d,j=%d)[%d][%d]",
                                          m, j, r, k);
                            check(nm, HA[m - J::curl_stencil_lo_offset][j][r][k], ref[r], scale, 1.0e-6,
                                  worst7);
                            ++n_checked;
                        }
                    }
                }
            std::printf("block(2) %d per-offset entries: worst rel %.3e "
                        "(tol 1e-6)\n",
                        n_checked, worst7);
            // curl_stencil_n offsets x 3 directions x 5 rows x 4 columns.
            // The Psi column (k = 3) is the zero-expected one, so it accounts
            // for curl_stencil_n x 3 of the entries.
            AMREX_ALWAYS_ASSERT(n_checked == J::curl_stencil_n * 3 * 5 * 4);
            AMREX_ALWAYS_ASSERT(n_zero_expected == J::curl_stencil_n * 3);
            AMREX_ALWAYS_ASSERT(worst7 <= 1.0e-6);
            std::printf("Psi column exactly zero: %s\n", t8 ? "PASS" : "FAIL");
            std::printf("eps^{ijk} (j==k) exactly zero: %s\n",
                        t9 ? "PASS" : "FAIL");
            AMREX_ALWAYS_ASSERT(t8);
            AMREX_ALWAYS_ASSERT(t9);

            // =================================================================
            // Contraction identity:
            //     sum_{m,j} HA(m,j) d_i A[m,j]  ==  dFH_dB . d_i B
            // with d_i B the frozen-weight curl of d_i A.  This is what proves
            // the hot path equals the explicit banded construction.
            // The right-hand side uses the optimal stencil weights written out
            // literally here, not taken from SotonAFDJacobian.hpp.
            // =================================================================
            // The smooth-limit weights of AFDAO5::afd_deriv_o5, offsets
            // -5..+4, written out as exact rationals independently of
            // SotonAFDJacobian.hpp (see this block's header note).  Derived
            // from the three AO(5,3) stages; they satisfy sum w = 0 and
            // sum m*w = 1 exactly.
            const Real wref[J::curl_stencil_n] = {
                0.0,                 // m = -5
                17.0 / 69120.0,      // m = -4
                -43.0 / 1440.0,      // m = -3
                7733.0 / 34560.0,    // m = -2
                -16057.0 / 17280.0,  // m = -1
                15.0 / 64.0,         // m =  0
                4991.0 / 8640.0,     // m = +1
                -2873.0 / 34560.0,   // m = +2
                37.0 / 5760.0,       // m = +3
                -17.0 / 69120.0};    // m = +4
            // [j][m-lo][k] = (d_i A_k) at offset m along j
            Real diA[3][J::curl_stencil_n][3];
            for (int j = 0; j < 3; ++j)
                for (int m = 0; m < J::curl_stencil_n; ++m)
                    for (int k = 0; k < 3; ++k)
                        // Note: the m-slope must not be symmetric in (j,k),
                        // or eps^{ijk} annihilates it and d_i B comes out zero;
                        // the identity would then be 0 == 0 and vacuous.
                        diA[j][m][k] =
                            0.31 * (j + 1) + 0.43 * (k + 1) +
                            (m + J::curl_stencil_lo_offset) *
                                (0.17 + 0.29 * (j + 1) - 0.13 * (k + 1) +
                                 0.07 * (j + 1) * (k + 1));
            Real lhs[5] = {0, 0, 0, 0, 0};
            for (int m = 0; m < J::curl_stencil_n; ++m)
                for (int j = 0; j < 3; ++j)
                    for (int r = 0; r < 5; ++r)
                        for (int k = 0; k < 3; ++k)
                            lhs[r] += HA[m][j][r][k] * diA[j][m][k];
            // d_i B from the frozen-weight curl of d_i A
            Real diB[3] = {0, 0, 0};
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    for (int k = 0; k < 3; ++k)
                    {
                        Real e = 0.0;
                        if ((i == 0 && j == 1 && k == 2) ||
                            (i == 1 && j == 2 && k == 0) ||
                            (i == 2 && j == 0 && k == 1))
                            e = 1.0;
                        else if ((i == 0 && j == 2 && k == 1) ||
                                 (i == 1 && j == 0 && k == 2) ||
                                 (i == 2 && j == 1 && k == 0))
                            e = -1.0;
                        if (e == 0.0)
                            continue;
                        Real d = 0.0;
                        for (int m = 0; m < J::curl_stencil_n; ++m)
                            d += wref[m] * diA[j][m][k];
                        diB[i] += e * d / sc.dx;
                    }
            Real rhs[5];
            for (int r = 0; r < 5; ++r)
                rhs[r] = blocks.dFH_dB[r][0] * diB[0] +
                         blocks.dFH_dB[r][1] * diB[1] +
                         blocks.dFH_dB[r][2] * diB[2];
            Real scale10 = 0.0, worst10 = 0.0;
            for (int r = 0; r < 5; ++r)
                scale10 = std::fmax(scale10, std::fabs(rhs[r]));
            // vacuity: the identity must be checked on a genuinely
            // non-zero d_i B, not on cancellation noise.
            Real dBmag = std::fabs(diB[0]) + std::fabs(diB[1]) +
                         std::fabs(diB[2]);
            AMREX_ALWAYS_ASSERT(dBmag > 1.0e-3);
            AMREX_ALWAYS_ASSERT(scale10 > 1.0e-6);
            for (int r = 0; r < 5; ++r)
            {
                const Real rel = std::fabs(lhs[r] - rhs[r]) / scale10;
                if (rel > worst10)
                    worst10 = rel;
            }
            std::printf("contraction identity: worst rel %.3e (tol 1e-12)\n",
                        worst10);
            AMREX_ALWAYS_ASSERT(worst10 <= 1.0e-12);
        }

        // ===================================================================
        // Geometry term C_m, all 90 entries (9 rows x 10 metric
        // components), FD at fixed U (fixed U_H, fixed A/Psi, fixed B).
        // ===================================================================
        {
            Real scale = 0.0;
            for (int r = 0; r < 9; ++r)
                for (int c = 0; c < 10; ++c)
                    scale = std::fmax(scale, std::fabs(blocks.C[r][c]));
            Real worst = 0.0;
            int n = 0;
            for (int c = 0; c < 10; ++c)
            {
                GRMetricState gp = g, gm = g;
                Real *pp[10] = {&gp.alpha, &gp.betax, &gp.betay, &gp.betaz,
                                &gp.gxx,   &gp.gxy,   &gp.gxz,   &gp.gyy,
                                &gp.gyz,   &gp.gzz};
                Real *pm[10] = {&gm.alpha, &gm.betax, &gm.betay, &gm.betaz,
                                &gm.gxx,   &gm.gxy,   &gm.gxz,   &gm.gyy,
                                &gm.gyz,   &gm.gzz};
                const Real base = *pp[c];
                const Real h    = HFD * std::fmax(1.0e-3, std::fabs(base));
                *pp[c] += h;
                *pm[c] -= h;
                Real Pp[5], Pm[5];
                for (int i = 0; i < 5; ++i)
                    Pp[i] = Pm[i] = Pbase[i];
                AMREX_ALWAYS_ASSERT(con2prim_ref(U0, B0, gp, gamma, Pp));
                AMREX_ALWAYS_ASSERT(con2prim_ref(U0, B0, gm, gamma, Pm));
                const auto sp = SotonHLLE::state_and_flux(
                    make_prim(Pp[0], Pp[1], Pp[2], Pp[3], Pp[4], B0, gamma), gp,
                    dir, gamma);
                const auto sm = SotonHLLE::state_and_flux(
                    make_prim(Pm[0], Pm[1], Pm[2], Pm[3], Pm[4], B0, gamma), gm,
                    dir, gamma);
                Real FAp[4], FAm[4];
                gauge_flux(gp, dir, sc.Avec, sc.Psi, FAp);
                gauge_flux(gm, dir, sc.Avec, sc.Psi, FAm);
                for (int r = 0; r < 9; ++r)
                {
                    const Real ref = (r < 5) ? (sp.F[r] - sm.F[r]) / (2.0 * h)
                                             : (FAp[r - 5] - FAm[r - 5]) / (2.0 * h);
                    char nm[64];
                    std::snprintf(nm, sizeof(nm), "C[%d][%d]", r, c);
                    check(nm, blocks.C[r][c], ref, scale, 1.0e-6, worst);
                    ++n;
                }
            }
            std::printf("geometry term C_m %d entries: worst rel %.3e (tol 1e-6)\n", n, worst);
            AMREX_ALWAYS_ASSERT(n == 90);
            AMREX_ALWAYS_ASSERT(worst <= 1.0e-6);
        }

        // ===================================================================
        // Linearisation-gap refinement check: the size of the dw/dA terms that
        // block (2) omits (see SotonAFDJacobian.hpp), as dx is halved with the
        // analytic A profile held fixed.
        //
        //  (i) Affine stencil: tau == 0, so dw/dA == 0 and the gap is only the
        //      finite-difference noise at that dx.
        //  (ii) Non-affine (quadratic+cubic) stencil: the weights differ from
        //      the optimal ones and the gap is the size of the omitted terms.
        //
        // The fitted convergence exponent must exceed 3. Points where the
        // non-affine gap is at the noise level are left out of the fit.
        // ===================================================================
        {
            // Returns false if the reference could not be formed at this dx.
            auto measure_gap = [&](Real dxs, bool nonaffine, Real &gap_out) -> bool
            {
                // The `false` branch is the baseline on which the live
                // weights coincide with the optimal ones, so the gap it
                // measures is pure FD noise.  Affine data would not do:
                // it degenerates weno_bz_o5 (constant dq0 => every
                // smoothness indicator vanishes), which inflates the "noise
                // floor" by orders of magnitude and makes it dx-independent.
                // A quadratic A gives bz a linear input, so its tau is zero
                // exactly; see gently_curved_stencil.
                // The baseline's curvature is scaled as 1/dxs^2 so that the
                // variation of dq0 across the bz stencil, ~A''*dxs, stays
                // fixed as dxs shrinks.  Without that the FD perturbation
                // (which moves dq0 by ~h/dxs, i.e. grows under refinement)
                // overtakes the curvature signal and the bz weights swing,
                // which is what turns the noise floor into garbage at the
                // fine end.  Only the noise-floor branch needs this; the
                // measured branch keeps its fixed analytic profile.
                const Real base_amp =
                    optimal_baseline_quad_amp * (sc.dx * sc.dx) / (dxs * dxs);
                const AStencil Sx =
                    nonaffine ? curved_stencil(sc.a0, sc.c, dxs)
                              : gently_curved_stencil(sc.a0, sc.c, dxs,
                                                      base_amp);
                Real Bx[3];
                curl_of(Sx, dxs, Bx);
                GRMHDPrimState primx =
                    make_prim(sc.rho, sc.vx, sc.vy, sc.vz, sc.eps, Bx, gamma);
                const auto sfx = SotonHLLE::state_and_flux(primx, g, dir, gamma);
                Real Ux[5];
                for (int i = 0; i < 5; ++i)
                    Ux[i] = sfx.U[i];
                GRMHDConsState consx{Ux[0], Ux[1], Ux[2], Ux[3], Ux[4]};
                auto bx = J::soton_afd_jacobian_blocks(primx, consx, g, dir, gamma);
                if (!bx.lu_accepted)
                    return false;
                Real Px[5] = {primx.rho, primx.velx, primx.vely, primx.velz,
                              primx.eps};
                if (!con2prim_ref(Ux, Bx, g, gamma, Px))
                    return false;

                Real scale = 0.0, gap = 0.0;
                for (int m = J::curl_stencil_lo_offset; m <= J::curl_stencil_hi_offset; ++m)
                    for (int j = 0; j < 3; ++j)
                    {
                        Real HAx[5][4];
                        J::soton_afd_block_HA(m, j, bx, g, dxs, HAx);
                        for (int r = 0; r < 5; ++r)
                            for (int k = 0; k < 4; ++k)
                                scale = std::fmax(scale, std::fabs(HAx[r][k]));
                    }
                for (int m = J::curl_stencil_lo_offset; m <= J::curl_stencil_hi_offset; ++m)
                    for (int j = 0; j < 3; ++j)
                    {
                        Real HAx[5][4];
                        J::soton_afd_block_HA(m, j, bx, g, dxs, HAx);
                        for (int k = 0; k < 3; ++k)
                        {
                            AStencil Sp = Sx, Sm = Sx;
                            const Real base = Sx.a[j][k][m + ComputeBFromA::stencil_centre];
                            const Real h =
                                HFD * std::fmax(1.0e-6, std::fabs(base));
                            Sp.a[j][k][m + ComputeBFromA::stencil_centre] += h;
                            Sm.a[j][k][m + ComputeBFromA::stencil_centre] -= h;
                            Real Bp[3], Bm[3];
                            curl_of(Sp, dxs, Bp); // live (unfrozen) weights
                            curl_of(Sm, dxs, Bm);
                            Real Pp[5], Pm[5];
                            for (int i = 0; i < 5; ++i)
                                Pp[i] = Pm[i] = Px[i];
                            if (!con2prim_ref(Ux, Bp, g, gamma, Pp))
                                return false;
                            if (!con2prim_ref(Ux, Bm, g, gamma, Pm))
                                return false;
                            const auto sp = SotonHLLE::state_and_flux(
                                make_prim(Pp[0], Pp[1], Pp[2], Pp[3], Pp[4], Bp,
                                          gamma),
                                g, dir, gamma);
                            const auto sm = SotonHLLE::state_and_flux(
                                make_prim(Pm[0], Pm[1], Pm[2], Pm[3], Pm[4], Bm,
                                          gamma),
                                g, dir, gamma);
                            for (int r = 0; r < 5; ++r)
                            {
                                const Real ref = (sp.F[r] - sm.F[r]) / (2.0 * h);
                                gap = std::fmax(gap,
                                                std::fabs(HAx[r][k] - ref) /
                                                    (std::fabs(ref) + scale));
                            }
                        }
                    }
                gap_out = gap;
                return true;
            };

            const int NS          = 4;
            const Real frac[NS]   = {1.0, 0.5, 0.25, 0.125};
            Real gna[NS], gaf[NS];
            bool okq[NS];
            std::printf("linearisation gap (a)-vs-(b) refinement sweep (analytic A profile "
                        "held fixed, dx halved):\n");
            for (int q = 0; q < NS; ++q)
            {
                const Real dxs = sc.dx * frac[q];
                okq[q] = measure_gap(dxs, true, gna[q]) &&
                         measure_gap(dxs, false, gaf[q]);
                if (!okq[q])
                {
                    std::printf("     dx=%.5f (x%.4g): reference not formed\n",
                                dxs, frac[q]);
                    continue;
                }
                std::printf("     dx=%.5f (x%.4g): non-affine %.4e | affine "
                            "(noise floor) %.4e | ratio %.1f\n",
                            dxs, frac[q], gna[q], gaf[q],
                            gaf[q] > 0.0 ? gna[q] / gaf[q] : 0.0);
            }
            // Least-squares fit of log(gap) vs log(dx) over the clean points.
            int n = 0;
            Real sx = 0, sy = 0, sxx = 0, sxy = 0;
            for (int q = 0; q < NS; ++q)
            {
                if (!okq[q] || !(gna[q] > 5.0 * gaf[q]) || !(gna[q] > 0.0))
                    continue; // sunk into the FD noise floor: not a measurement
                const Real X = std::log(sc.dx * frac[q]);
                const Real Y = std::log(gna[q]);
                ++n;
                sx += X;
                sy += Y;
                sxx += X * X;
                sxy += X * Y;
            }
            AMREX_ALWAYS_ASSERT(n >= 3); // sweep must have a usable clean range
            const Real p16 = (n * sxy - sx * sy) / (n * sxx - sx * sx);
            std::printf("linearisation gap fitted exponent p = %.3f over %d clean points "
                        "(ENFORCED: p > 3).\n"
                        "     => residual left in the eq.(14) correction is "
                        "O(dx^2)*O(dx^%.1f) = O(dx^%.1f); definition (a) is "
                        "safe.\n",
                        p16, n, p16, p16 + 2.0);
            AMREX_ALWAYS_ASSERT(p16 > 3.0);
        }
    }
}

// ===========================================================================
int main()
{
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    std::printf("=== test_afd_jacobian ===\n");

    // -----------------------------------------------------------------------
    // Stencil-weight checks.
    //
    // (a) smoke test only.  On affine data the live weno_deriv_o5 returns the
    //     exact slope, but so would any consistent difference stencil;
    //     including a plain 2nd-order central difference.  This check
    //     therefore cannot distinguish 2nd- from 4th-order weights and is not
    //     the check that protects them: the block (2) check is (a 2nd-order-
    //     central mutation of curl_stencil_w produces 121 block (2) failures).  It is kept
    //     because it does verify that the header's constants and the live
    //     kernel agree on affine data, which is the premise the block (2) check relies on.
    // -----------------------------------------------------------------------
    {
        const Real dx = 0.25;
        constexpr int NQ = J::curl_stencil_n;
        constexpr int CQ = -J::curl_stencil_lo_offset;
        Real q[NQ];
        for (int m = J::curl_stencil_lo_offset;
             m <= J::curl_stencil_hi_offset; ++m)
            q[m + CQ] = 3.1 + 0.77 * (m * dx);
        const Real d = AFDAO5::afd_deriv_o5(&q[CQ], dx);
        Real dw = 0.0;
        for (int m = 0; m < NQ; ++m)
            dw += J::curl_stencil_w[m] * q[m] / dx;
        std::printf("stencil smoke test vs live afd_deriv_o5 (affine data, "
                    "NOT order-discriminating): %.17g vs %.17g (slope 0.77)\n",
                    dw, d);
        AMREX_ALWAYS_ASSERT(std::fabs(d - 0.77) < 1.0e-13);
        AMREX_ALWAYS_ASSERT(std::fabs(dw - d) < 1.0e-13);
    }

    // -----------------------------------------------------------------------
    // (b) ORDER-DISCRIMINATING check on curl_stencil_w itself: the AFD
    //     flux-difference combination is a 5th-order stencil and so
    //     differentiates a quartic exactly.  A 2nd-order central difference
    //     does not, so this check, unlike (a), fails on the
    //     textbook-weights mutation.  (It was a cubic while the curl used
    //     weno_deriv_o5, whose design order is 4.)
    // -----------------------------------------------------------------------
    {
        const Real dx = 0.25;
        const Real c0 = 1.7, c1 = 0.83, c2 = -1.31, c3 = 2.05, c4 = -0.91;
        constexpr int NQ = J::curl_stencil_n;
        constexpr int CQ = -J::curl_stencil_lo_offset;
        Real q[NQ];
        for (int m = J::curl_stencil_lo_offset;
             m <= J::curl_stencil_hi_offset; ++m)
        {
            const Real x = m * dx;
            q[m + CQ] = c0 + c1 * x + c2 * x * x + c3 * x * x * x +
                        c4 * x * x * x * x;
        }
        Real dw = 0.0;
        for (int m = 0; m < NQ; ++m)
            dw += J::curl_stencil_w[m] * q[m] / dx;
        // exact derivative at x = 0 is c1
        const Real err2nd =
            std::fabs((0.5 * (q[CQ + 1] - q[CQ - 1]) / dx) - c1) / c1;
        std::printf("stencil quartic-exactness (ORDER-DISCRIMINATING): %.17g vs "
                    "exact %.17g; a 2nd-order central stencil would err by "
                    "%.2f%%\n",
                    dw, c1, 100.0 * err2nd);
        AMREX_ALWAYS_ASSERT(std::fabs(dw - c1) < 1.0e-13);
        AMREX_ALWAYS_ASSERT(err2nd > 1.0e-2); // the check really does separate them
    }

    Scenario flat{};
    // The non-trivial-state guard demands |beta| != 0 and off-diagonal gamma_ij != 0, or the
    // off-sweep columns of blocks (2) and (4) are silently untested.  A
    // literally Minkowski background cannot satisfy that, so the "flat" case
    // is alpha = 1 with a near-identity 3-metric plus a small shift and small
    // off-diagonal terms; the curved case below is fully general.
    flat.name  = "NEAR-FLAT background (alpha=1, near-identity gamma_ij, "
                 "small shift)";
    flat.g     = GRMetricState{1.0,   0.09, -0.06,  0.04, 1.0,
                               0.02, -0.015, 1.0,   0.011, 1.0};
    flat.rho   = 1.3;
    flat.vx    = 0.17;
    flat.vy    = -0.23;
    flat.vz    = 0.11;
    flat.eps   = 0.85;
    flat.gamma = 5.0 / 3.0;
    flat.dx    = 0.4;
    flat.a0[0] = 0.31;
    flat.a0[1] = -0.22;
    flat.a0[2] = 0.47;
    // c[k][j] = d_j A_k; choose so that every B component is O(1).
    {
        const Real cc[3][3] = {{0.13, 0.61, -0.44},
                               {-0.52, 0.19, 0.73},
                               {0.66, -0.38, 0.27}};
        for (int k = 0; k < 3; ++k)
            for (int j = 0; j < 3; ++j)
                flat.c[k][j] = cc[k][j];
    }
    flat.Avec[0] = 0.31;
    flat.Avec[1] = -0.22;
    flat.Avec[2] = 0.47;
    flat.Psi     = 0.63;

    Scenario curved{};
    curved.name  = "CURVED background (general lapse/shift/3-metric)";
    curved.g     = GRMetricState{0.72,  0.18,  -0.11, 0.07, 1.42,
                                 0.21,  -0.13, 1.27,  0.16, 1.61};
    curved.rho   = 0.63;
    curved.vx    = -0.29;
    curved.vy    = 0.34;
    curved.vz    = 0.19;
    curved.eps   = 1.7;
    curved.gamma = 4.0 / 3.0;
    curved.dx    = 0.35;
    curved.a0[0] = -0.41;
    curved.a0[1] = 0.53;
    curved.a0[2] = 0.29;
    {
        const Real cc[3][3] = {{-0.24, 0.71, 0.36},
                               {0.58, -0.31, -0.62},
                               {-0.49, 0.44, 0.22}};
        for (int k = 0; k < 3; ++k)
            for (int j = 0; j < 3; ++j)
                curved.c[k][j] = cc[k][j];
    }
    curved.Avec[0] = -0.41;
    curved.Avec[1] = 0.53;
    curved.Avec[2] = 0.29;
    curved.Psi     = -0.37;

    run_scenario(flat);
    run_scenario(curved);

    // The LU-rejection drop counter.  Every run above asserted
    // lu_accepted, so no drop may have been recorded; a non-zero count here
    // would mean the counter or the flag disagree with each other.
    std::printf("\nsoton_afd_jacobian_lu_drops = %llu (expected 0: the LU was "
                "asserted accepted everywhere)\n",
                J::soton_afd_jacobian_lu_drops());
    AMREX_ALWAYS_ASSERT(J::soton_afd_jacobian_lu_drops() == 0ull);

    std::printf("\n=== %d failing comparisons ===\n", g_failures);
    AMREX_ALWAYS_ASSERT(g_failures == 0);
    std::printf("ALL CHECKS PASSED\n");
    return 0;
}

/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 *
 * reference_lower_T_asterx() below is transcribed from AsterX
 * (AsterX/src/tmunu.cxx, https://github.com/jaykalinani/AsterX), by
 * M. Chabanov, L. Ji, J. Kalinani, A. Wen and contributors, licensed under
 * the GNU Lesser General Public License, version 3. This file is
 * distributed under the LGPLv3 for that reason. See THIRD_PARTY.md in
 * GReTe's root directory.
 */

// Standalone correctness test for Source/GRMHD/SotonEMTensor.hpp; compiles
// with plain g++ against the minimal checked-in AMReX stand-ins in
// Tests/GRMHD/stub_amrex/ (no built AMReX required).
//
// The reference values are re-derived here from the two codes the header was
// ported from, SotonGRMHD/src/Soton_Tmunu.cc and AsterX's
// AsterX/src/tmunu.cxx, both of which build the lower-index T_{mu nu}, and
// from planning/spritz_equations.md sec. 2, not from SotonEMTensor.hpp
// itself. The point is to catch the header disagreeing with its own source
// material, in particular over the index placement it has to change.
//
// Build and run:  Tests/GRMHD/run_soton_emtensor_test.sh

#include <AMReX_REAL.H>

// The real GRMHDExternal.hpp pulls in CCZ4Geometry.hpp/Tensor.hpp, far
// beyond what Tests/GRMHD/stub_amrex/ stands in for. Define the plain-data
// structs here, matching Source/GRMHD/GRMHDExternal.hpp exactly; its own
// include guard then makes any #include of it a no-op. Same shim as
// Tests/GRMHD/test_soton_hlle.cpp.
#ifndef AMREX_GPU_HOST_DEVICE
#define AMREX_GPU_HOST_DEVICE
#endif
#ifndef AMREX_FORCE_INLINE
#define AMREX_FORCE_INLINE
#endif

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

// Minimal stand-ins for the two GRTeclyn types GRMHD_ComputeEMTensor's
// signature uses (GRTeclyn/Source/Grids/Tensor.hpp:303-304 and
// GRTeclyn/Source/CCZ4/CCZ4Geometry.hpp:17-23). Rank2 is indexed with
// operator()(i,j) there, so the stub must be too.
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

#include <cmath>
#include <cstdio>
#include <string>

using amrex::Real;

static int failures = 0;

static void check_close(const std::string &what, Real got, Real want,
                        Real tol = 1.0e-12)
{
    const Real scale = std::fmax(1.0, std::fmax(std::fabs(got),
                                                std::fabs(want)));
    if (!(std::fabs(got - want) <= tol * scale))
    {
        std::printf("  FAIL %-42s got %+.17g want %+.17g\n", what.c_str(),
                    got, want);
        ++failures;
    }
}

static void check_true(const std::string &what, bool ok)
{
    if (!ok)
    {
        std::printf("  FAIL %-42s\n", what.c_str());
        ++failures;
    }
}

//! An independent re-derivation of the lower-index T_{mu nu}, transcribed
//! from SotonGRMHD/src/Soton_Tmunu.cc's Tmunu_Compute body. Deliberately
//! written in that file's own variable names and order rather than reusing
//! anything from SotonEMTensor.hpp.
struct LowerT
{
    Real tt, tx, ty, tz, xx, xy, xz, yy, yz, zz;
};

static LowerT reference_lower_T(const GRMHDPrimState &p,
                                const GRMetricState &g)
{
    const Real rhoenthalpy = p.rho + p.rho * p.eps + p.press;

    const Real vx = p.velx, vy = p.vely, vz = p.velz;
    const Real velxlow = g.gxx * vx + g.gxy * vy + g.gxz * vz;
    const Real velylow = g.gxy * vx + g.gyy * vy + g.gyz * vz;
    const Real velzlow = g.gxz * vx + g.gyz * vy + g.gzz * vz;

    const Real betaxlow = g.gxx * g.betax + g.gxy * g.betay + g.gxz * g.betaz;
    const Real betaylow = g.gxy * g.betax + g.gyy * g.betay + g.gyz * g.betaz;
    const Real betazlow = g.gxz * g.betax + g.gyz * g.betay + g.gzz * g.betaz;
    const Real beta_squared =
        betaxlow * g.betax + betaylow * g.betay + betazlow * g.betaz;

    const Real gttlow = beta_squared - g.alpha * g.alpha;
    const Real gtxlow = betaxlow;
    const Real gtylow = betaylow;
    const Real gtzlow = betazlow;

    const Real v2 = velxlow * vx + velylow * vy + velzlow * vz;
    const Real W  = 1.0 / std::sqrt(1.0 - v2);

    const Real uxlow = W * velxlow;
    const Real uylow = W * velylow;
    const Real uzlow = W * velzlow;
    const Real utlow =
        W * (-g.alpha + betaxlow * vx + betaylow * vy + betazlow * vz);

    const Real Bxlow = g.gxx * p.Bx + g.gxy * p.By + g.gxz * p.Bz;
    const Real Bylow = g.gxy * p.Bx + g.gyy * p.By + g.gyz * p.Bz;
    const Real Bzlow = g.gxz * p.Bx + g.gyz * p.By + g.gzz * p.Bz;

    const Real B2 = p.Bx * Bxlow + p.By * Bylow + p.Bz * Bzlow;
    const Real Bv = p.Bx * velxlow + p.By * velylow + p.Bz * velzlow;
    const Real b2 = B2 / (W * W) + Bv * Bv;

    const Real btU = W * Bv / g.alpha;
    const Real bxU = p.Bx / W + W * Bv * (vx - g.betax / g.alpha);
    const Real byU = p.By / W + W * Bv * (vy - g.betay / g.alpha);
    const Real bzU = p.Bz / W + W * Bv * (vz - g.betaz / g.alpha);

    const Real btlow = gttlow * btU + gtxlow * bxU + gtylow * byU + gtzlow * bzU;
    const Real bxlow = gtxlow * btU + g.gxx * bxU + g.gxy * byU + g.gxz * bzU;
    const Real bylow = gtylow * btU + g.gxy * bxU + g.gyy * byU + g.gyz * bzU;
    const Real bzlow = gtzlow * btU + g.gxz * bxU + g.gyz * byU + g.gzz * bzU;

    const Real pstar         = p.press + 0.5 * b2;
    const Real rhoh_plus_b2  = rhoenthalpy + b2;

    LowerT T{};
    T.tt = rhoh_plus_b2 * utlow * utlow + pstar * gttlow - btlow * btlow;
    T.tx = rhoh_plus_b2 * utlow * uxlow + pstar * gtxlow - btlow * bxlow;
    T.ty = rhoh_plus_b2 * utlow * uylow + pstar * gtylow - btlow * bylow;
    T.tz = rhoh_plus_b2 * utlow * uzlow + pstar * gtzlow - btlow * bzlow;
    T.xx = rhoh_plus_b2 * uxlow * uxlow + pstar * g.gxx - bxlow * bxlow;
    T.xy = rhoh_plus_b2 * uxlow * uylow + pstar * g.gxy - bxlow * bylow;
    T.xz = rhoh_plus_b2 * uxlow * uzlow + pstar * g.gxz - bxlow * bzlow;
    T.yy = rhoh_plus_b2 * uylow * uylow + pstar * g.gyy - bylow * bylow;
    T.yz = rhoh_plus_b2 * uylow * uzlow + pstar * g.gyz - bylow * bzlow;
    T.zz = rhoh_plus_b2 * uzlow * uzlow + pstar * g.gzz - bzlow * bzlow;
    return T;
}

//! Lower the upper-index tensor the header returns, using the 3+1 covariant
//! 4-metric, so it can be compared against reference_lower_T above:
//!   T_{mu nu} = g_{mu a} g_{nu b} T^{ab}.
static LowerT lower_with_metric(const GRMHDStressTensor4D &U,
                                const GRMetricState &g)
{
    const Real betaxlow = g.gxx * g.betax + g.gxy * g.betay + g.gxz * g.betaz;
    const Real betaylow = g.gxy * g.betax + g.gyy * g.betay + g.gyz * g.betaz;
    const Real betazlow = g.gxz * g.betax + g.gyz * g.betay + g.gzz * g.betaz;
    const Real beta_squared =
        betaxlow * g.betax + betaylow * g.betay + betazlow * g.betaz;

    // Covariant 4-metric, indices 0..3 = t,x,y,z.
    Real gl[4][4];
    gl[0][0] = beta_squared - g.alpha * g.alpha;
    gl[0][1] = gl[1][0] = betaxlow;
    gl[0][2] = gl[2][0] = betaylow;
    gl[0][3] = gl[3][0] = betazlow;
    gl[1][1] = g.gxx; gl[1][2] = gl[2][1] = g.gxy; gl[1][3] = gl[3][1] = g.gxz;
    gl[2][2] = g.gyy; gl[2][3] = gl[3][2] = g.gyz;
    gl[3][3] = g.gzz;

    Real Tu[4][4];
    Tu[0][0] = U.T00;
    Tu[0][1] = Tu[1][0] = U.T0x;
    Tu[0][2] = Tu[2][0] = U.T0y;
    Tu[0][3] = Tu[3][0] = U.T0z;
    Tu[1][1] = U.Txx; Tu[1][2] = Tu[2][1] = U.Txy; Tu[1][3] = Tu[3][1] = U.Txz;
    Tu[2][2] = U.Tyy; Tu[2][3] = Tu[3][2] = U.Tyz;
    Tu[3][3] = U.Tzz;

    Real Tl[4][4] = {};
    for (int m = 0; m < 4; ++m)
        for (int n = 0; n < 4; ++n)
        {
            Real s = 0.0;
            for (int a = 0; a < 4; ++a)
                for (int b = 0; b < 4; ++b)
                    s += gl[m][a] * gl[n][b] * Tu[a][b];
            Tl[m][n] = s;
        }

    LowerT T{};
    T.tt = Tl[0][0]; T.tx = Tl[0][1]; T.ty = Tl[0][2]; T.tz = Tl[0][3];
    T.xx = Tl[1][1]; T.xy = Tl[1][2]; T.xz = Tl[1][3];
    T.yy = Tl[2][2]; T.yz = Tl[2][3]; T.zz = Tl[3][3];
    return T;
}

//! An independent re-derivation of the lower-index T_{mu nu}, transcribed
//! from AsterX's AsterX/src/tmunu.cxx (the t00/t0/t expressions). That code
//! groups the magnetic terms differently from Soton_Tmunu.cc: it keeps
//! rho*h*W^2 separate and writes the b^2 pieces as
//! (W^2 u_low u_low + g_low/2) b^2, so agreement between the two is a
//! real cross-check, not a transcription of the same algebra twice.
static LowerT reference_lower_T_asterx(const GRMHDPrimState &p,
                                       const GRMetricState &g)
{
    const Real vlow[3] = {g.gxx * p.velx + g.gxy * p.vely + g.gxz * p.velz,
                          g.gxy * p.velx + g.gyy * p.vely + g.gyz * p.velz,
                          g.gxz * p.velx + g.gyz * p.vely + g.gzz * p.velz};
    const Real vup[3]  = {p.velx, p.vely, p.velz};
    const Real w_lor =
        1.0 / std::sqrt(1.0 - (vlow[0] * vup[0] + vlow[1] * vup[1] +
                               vlow[2] * vup[2]));

    const Real beta_up[3] = {g.betax, g.betay, g.betaz};
    const Real beta_low[3] = {
        g.gxx * g.betax + g.gxy * g.betay + g.gxz * g.betaz,
        g.gxy * g.betax + g.gyy * g.betay + g.gyz * g.betaz,
        g.gxz * g.betax + g.gyz * g.betay + g.gzz * g.betaz};
    const Real beta_sq = beta_low[0] * beta_up[0] + beta_low[1] * beta_up[1] +
                         beta_low[2] * beta_up[2];

    const Real rhoenthalpyW2 =
        (p.rho * (1.0 + p.eps) + p.press) * w_lor * w_lor;

    const Real ut_low = -g.alpha + (beta_low[0] * vup[0] + beta_low[1] * vup[1] +
                                    beta_low[2] * vup[2]);
    const Real ui_low[3] = {vlow[0], vlow[1], vlow[2]};
    const Real ui_up[3]  = {vup[0] - beta_up[0] / g.alpha,
                            vup[1] - beta_up[1] / g.alpha,
                            vup[2] - beta_up[2] / g.alpha};

    const Real Bup[3] = {p.Bx, p.By, p.Bz};
    const Real bst_up =
        w_lor * (Bup[0] * vlow[0] + Bup[1] * vlow[1] + Bup[2] * vlow[2]) /
        g.alpha;
    const Real bsi_up[3] = {
        (Bup[0] + g.alpha * bst_up * w_lor * ui_up[0]) / w_lor,
        (Bup[1] + g.alpha * bst_up * w_lor * ui_up[1]) / w_lor,
        (Bup[2] + g.alpha * bst_up * w_lor * ui_up[2]) / w_lor};

    const Real glow[3][3] = {{g.gxx, g.gxy, g.gxz},
                             {g.gxy, g.gyy, g.gyz},
                             {g.gxz, g.gyz, g.gzz}};
    const Real bst_low =
        bst_up * (-g.alpha * g.alpha + beta_sq) +
        (bsi_up[0] * beta_low[0] + bsi_up[1] * beta_low[1] +
         bsi_up[2] * beta_low[2]);
    Real bsi_low[3];
    for (int i = 0; i < 3; ++i)
    {
        bsi_low[i] = bst_up * beta_low[i];
        for (int j = 0; j < 3; ++j)
            bsi_low[i] += glow[i][j] * bsi_up[j];
    }

    const Real bs2 = bst_up * bst_low + bsi_up[0] * bsi_low[0] +
                     bsi_up[1] * bsi_low[1] + bsi_up[2] * bsi_low[2];

    LowerT T{};
    T.tt = rhoenthalpyW2 * ut_low * ut_low +
           p.press * (-g.alpha * g.alpha + beta_sq) +
           (w_lor * w_lor * ut_low * ut_low +
            0.5 * (-g.alpha * g.alpha + beta_sq)) *
               bs2 -
           bst_low * bst_low;

    Real t0[3];
    for (int i = 0; i < 3; ++i)
        t0[i] = rhoenthalpyW2 * ut_low * ui_low[i] + p.press * beta_low[i] +
                (w_lor * w_lor * ut_low * ui_low[i] + 0.5 * beta_low[i]) * bs2 -
                bst_low * bsi_low[i];
    T.tx = t0[0]; T.ty = t0[1]; T.tz = t0[2];

    Real t[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            t[i][j] = rhoenthalpyW2 * ui_low[i] * ui_low[j] +
                      p.press * glow[i][j] +
                      (w_lor * w_lor * ui_low[i] * ui_low[j] +
                       0.5 * glow[i][j]) *
                          bs2 -
                      bsi_low[i] * bsi_low[j];
    T.xx = t[0][0]; T.xy = t[0][1]; T.xz = t[0][2];
    T.yy = t[1][1]; T.yz = t[1][2]; T.zz = t[2][2];
    return T;
}

static void compare_lower(const std::string &tag, const LowerT &got,
                          const LowerT &want, Real tol = 1.0e-11)
{
    check_close(tag + " T_tt", got.tt, want.tt, tol);
    check_close(tag + " T_tx", got.tx, want.tx, tol);
    check_close(tag + " T_ty", got.ty, want.ty, tol);
    check_close(tag + " T_tz", got.tz, want.tz, tol);
    check_close(tag + " T_xx", got.xx, want.xx, tol);
    check_close(tag + " T_xy", got.xy, want.xy, tol);
    check_close(tag + " T_xz", got.xz, want.xz, tol);
    check_close(tag + " T_yy", got.yy, want.yy, tol);
    check_close(tag + " T_yz", got.yz, want.yz, tol);
    check_close(tag + " T_zz", got.zz, want.zz, tol);
}

static GRMetricState flat_metric()
{
    GRMetricState g{};
    g.alpha = 1.0;
    g.betax = g.betay = g.betaz = 0.0;
    g.gxx = g.gyy = g.gzz = 1.0;
    g.gxy = g.gxz = g.gyz = 0.0;
    return g;
}

//! A deliberately generic curved metric with a non-zero shift and full
//! off-diagonal 3-metric, positive-definite by construction.
static GRMetricState curved_metric()
{
    GRMetricState g{};
    g.alpha = 0.7312;
    g.betax = 0.1234;
    g.betay = -0.0871;
    g.betaz = 0.0435;
    g.gxx = 1.3100; g.gxy = 0.1700; g.gxz = -0.0900;
    g.gyy = 1.1900; g.gyz = 0.0600;
    g.gzz = 0.9700;
    return g;
}

// T1: flat space, static, unmagnetised, the textbook dust/perfect-fluid
// limit, where every ADM projection is known in closed form.
static void test_static_perfect_fluid()
{
    std::printf("T1 static unmagnetised perfect fluid (flat space)\n");
    const GRMetricState g = flat_metric();
    GRMHDPrimState p{};
    p.rho = 1.2345;
    p.eps = 0.4567;
    p.press = 0.2222;

    Tensor::Rank2 h_UU{};
    h_UU(0, 0) = h_UU(1, 1) = h_UU(2, 2) = 1.0;
    const emtensor_t em = GRMHD_ComputeEMTensor(p, 1.0, h_UU, g);

    check_close("rho == rho(1+eps)", em.rho, p.rho * (1.0 + p.eps));
    check_close("j_x", em.j(0), 0.0);
    check_close("j_y", em.j(1), 0.0);
    check_close("j_z", em.j(2), 0.0);
    check_close("S_xx == p", em.S(0, 0), p.press);
    check_close("S_yy == p", em.S(1, 1), p.press);
    check_close("S_zz == p", em.S(2, 2), p.press);
    check_close("S_xy == 0", em.S(0, 1), 0.0);
    check_close("trS == 3p", em.trS, 3.0 * p.press);

    const GRMHDStressTensor4D U = GRMHD_ComputeStressTensor4D(p, g);
    check_close("T^00 == rho(1+eps)", U.T00, p.rho * (1.0 + p.eps));
    check_close("T^0x == 0", U.T0x, 0.0);
    check_close("T^xx == p", U.Txx, p.press);
    check_close("T^xy == 0", U.Txy, 0.0);
}

// T2: the header's upper-index tensor, lowered, must reproduce
// Soton_Tmunu.cc exactly, on a curved metric with shift, boosted flow and
// a full 3-D magnetic field. This is the test that the index raising is right.
static void test_upper_matches_soton_lower()
{
    std::printf("T2 T^{mu nu} lowered == Soton_Tmunu.cc T_{mu nu}\n");
    const GRMetricState g = curved_metric();
    GRMHDPrimState p{};
    p.rho = 0.8130; p.eps = 0.3310; p.press = 0.1790;
    p.velx = 0.2100; p.vely = -0.1300; p.velz = 0.0900;
    p.Bx = 0.3300; p.By = 0.1500; p.Bz = -0.2400;

    const GRMHDStressTensor4D U = GRMHD_ComputeStressTensor4D(p, g);
    compare_lower("soton", lower_with_metric(U, g), reference_lower_T(p, g));
}

// T3: the two independent reference codes must agree with the header too.
static void test_upper_matches_asterx_lower()
{
    std::printf("T3 T^{mu nu} lowered == AsterX tmunu.cxx T_{mu nu}\n");
    const GRMetricState g = curved_metric();
    GRMHDPrimState p{};
    p.rho = 0.8130; p.eps = 0.3310; p.press = 0.1790;
    p.velx = 0.2100; p.vely = -0.1300; p.velz = 0.0900;
    p.Bx = 0.3300; p.By = 0.1500; p.Bz = -0.2400;

    const GRMHDStressTensor4D U = GRMHD_ComputeStressTensor4D(p, g);
    compare_lower("asterx", lower_with_metric(U, g),
                  reference_lower_T_asterx(p, g));
}

// T4: the ADM projections must be the same tensor as the 4-D one:
//   rho  = T^{mu nu} n_mu n_nu   with n_mu = (-alpha, 0, 0, 0), so
//        = alpha^2 T^{00}
//   S_ij = gamma_i^mu gamma_j^nu T_{mu nu} = T_{ij}  (lower spatial block)
//   j_i  = -gamma_{i mu} n_nu T^{mu nu} = -T^mu_i n_mu = +alpha T^0_i
//        (with n_mu = (-alpha, 0, 0, 0) and T^0_i the spatially-lowered
//        component), i.e. the momentum density seen by the normal observer,
//        the same sign convention as ScalarField.impl.hpp:60.
// Each is derived here from the 4-D tensor, independently of however
// GRMHD_ComputeEMTensor chose to compute it.
static void test_adm_projections_consistent()
{
    std::printf("T4 ADM projections consistent with T^{mu nu}\n");
    const GRMetricState g = curved_metric();
    GRMHDPrimState p{};
    p.rho = 0.8130; p.eps = 0.3310; p.press = 0.1790;
    p.velx = 0.2100; p.vely = -0.1300; p.velz = 0.0900;
    p.Bx = 0.3300; p.By = 0.1500; p.Bz = -0.2400;

    const GRMHDStressTensor4D U = GRMHD_ComputeStressTensor4D(p, g);
    const LowerT Tl = lower_with_metric(U, g);

    // gamma^{ij}, supplied to the header the way CCZ4 does (chi * h_UU with
    // chi == 1 here, i.e. h_UU already the physical inverse 3-metric).
    const Real det = g.gxx * (g.gyy * g.gzz - g.gyz * g.gyz) -
                     g.gxy * (g.gxy * g.gzz - g.gyz * g.gxz) +
                     g.gxz * (g.gxy * g.gyz - g.gyy * g.gxz);
    Tensor::Rank2 h_UU{};
    h_UU(0, 0) = (g.gyy * g.gzz - g.gyz * g.gyz) / det;
    h_UU(1, 1) = (g.gxx * g.gzz - g.gxz * g.gxz) / det;
    h_UU(2, 2) = (g.gxx * g.gyy - g.gxy * g.gxy) / det;
    h_UU(0, 1) = h_UU(1, 0) = (g.gxz * g.gyz - g.gxy * g.gzz) / det;
    h_UU(0, 2) = h_UU(2, 0) = (g.gxy * g.gyz - g.gxz * g.gyy) / det;
    h_UU(1, 2) = h_UU(2, 1) = (g.gxy * g.gxz - g.gxx * g.gyz) / det;

    const emtensor_t em = GRMHD_ComputeEMTensor(p, 1.0, h_UU, g);

    check_close("rho == alpha^2 T^00", em.rho, g.alpha * g.alpha * U.T00,
                1.0e-11);

    check_close("S_xx == T_xx", em.S(0, 0), Tl.xx, 1.0e-11);
    check_close("S_xy == T_xy", em.S(0, 1), Tl.xy, 1.0e-11);
    check_close("S_xz == T_xz", em.S(0, 2), Tl.xz, 1.0e-11);
    check_close("S_yy == T_yy", em.S(1, 1), Tl.yy, 1.0e-11);
    check_close("S_yz == T_yz", em.S(1, 2), Tl.yz, 1.0e-11);
    check_close("S_zz == T_zz", em.S(2, 2), Tl.zz, 1.0e-11);
    check_close("S symmetric", em.S(1, 0), em.S(0, 1));

    // j_i = +alpha T^0_i = alpha (g_{i t} T^{00} + g_{i k} T^{0 k}), built
    // straight from the upper-index components.
    const Real beta_low[3] = {
        g.gxx * g.betax + g.gxy * g.betay + g.gxz * g.betaz,
        g.gxy * g.betax + g.gyy * g.betay + g.gyz * g.betaz,
        g.gxz * g.betax + g.gyz * g.betay + g.gzz * g.betaz};
    const Real glow[3][3] = {{g.gxx, g.gxy, g.gxz},
                             {g.gxy, g.gyy, g.gyz},
                             {g.gxz, g.gyz, g.gzz}};
    const Real T0up[3] = {U.T0x, U.T0y, U.T0z};
    for (int i = 0; i < 3; ++i)
    {
        Real T0_i = beta_low[i] * U.T00;
        for (int k = 0; k < 3; ++k)
            T0_i += glow[i][k] * T0up[k];
        check_close("j_" + std::string(1, char('x' + i)) + " == alpha T^0_i",
                    em.j(i), g.alpha * T0_i, 1.0e-11);
    }

    // trS = gamma^{ij} S_ij
    Real trS = 0.0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            trS += h_UU(i, j) * em.S(i, j);
    check_close("trS == gamma^ij S_ij", em.trS, trS, 1.0e-11);
}

// T5: pure magnetic field, no fluid. rho -> b^2/2 in the static case,
// which pins the sign of the -b^mu b^nu term against the +p* g^{mu nu} one.
static void test_pure_magnetic_limit()
{
    std::printf("T5 pure magnetic limit\n");
    const GRMetricState g = flat_metric();
    GRMHDPrimState p{};
    p.rho = 0.0; p.eps = 0.0; p.press = 0.0;
    p.velx = p.vely = p.velz = 0.0;
    p.Bx = 0.0; p.By = 0.0; p.Bz = 0.5;

    const Real b2 = 0.25; // flat, static: b^2 = B^2
    Tensor::Rank2 h_UU{};
    h_UU(0, 0) = h_UU(1, 1) = h_UU(2, 2) = 1.0;
    const emtensor_t em = GRMHD_ComputeEMTensor(p, 1.0, h_UU, g);

    check_close("rho == b^2/2", em.rho, 0.5 * b2);
    // Magnetic stress: tension -b_i b_j along the field, pressure b^2/2
    // isotropically. For B along z: S_zz = b^2/2 - b^2 = -b^2/2.
    check_close("S_xx == +b^2/2", em.S(0, 0), 0.5 * b2);
    check_close("S_yy == +b^2/2", em.S(1, 1), 0.5 * b2);
    check_close("S_zz == -b^2/2", em.S(2, 2), -0.5 * b2);
    check_close("trS == b^2/2", em.trS, 0.5 * b2);
    check_true("j == 0", em.j(0) == 0.0 && em.j(1) == 0.0 && em.j(2) == 0.0);
}

// T6: the actual Alfven wave state, flat metric, unit lapse, the
// transverse velocity/field perturbation of Examples/AlfvenWave. Everything
// must be finite and the magnetic energy positive.
static void test_alfven_wave_state()
{
    std::printf("T6 Alfven wave initial state\n");
    const GRMetricState g = flat_metric();
    GRMHDPrimState p{};
    p.rho = 1.0; p.press = 1.0; p.eps = 3.0; // Gamma = 4/3, p = (G-1) rho eps
    p.velx = 0.0; p.vely = 0.1; p.velz = 0.07;
    p.Bx = 1.0;  p.By = 0.1;  p.Bz = 0.07;

    const GRMHDStressTensor4D U = GRMHD_ComputeStressTensor4D(p, g);
    check_true("T^00 finite", std::isfinite(U.T00));
    check_true("T^00 > 0", U.T00 > 0.0);
    check_true("T^xx finite", std::isfinite(U.Txx));

    Tensor::Rank2 h_UU{};
    h_UU(0, 0) = h_UU(1, 1) = h_UU(2, 2) = 1.0;
    const emtensor_t em = GRMHD_ComputeEMTensor(p, 1.0, h_UU, g);
    check_true("rho finite and positive", std::isfinite(em.rho) && em.rho > 0.0);
    check_true("trS finite", std::isfinite(em.trS));
    compare_lower("alfven", lower_with_metric(U, g), reference_lower_T(p, g));
}

// T7: the chi convention. GRMHD_ComputeEMTensor is documented to take the
// physical gamma_ij in GRMetricState and CCZ4's conformal h_UU plus chi, so
// that gamma^{ij} = chi * h_UU. Feeding it a conformally rescaled pair that
// describes the same physical geometry must give the same answer.
static void test_chi_convention()
{
    std::printf("T7 chi convention (gamma^ij == chi * h_UU)\n");
    GRMHDPrimState p{};
    p.rho = 0.8130; p.eps = 0.3310; p.press = 0.1790;
    p.velx = 0.2100; p.vely = -0.1300; p.velz = 0.0900;
    p.Bx = 0.3300; p.By = 0.1500; p.Bz = -0.2400;

    const GRMetricState g = curved_metric(); // physical gamma_ij

    const Real det = g.gxx * (g.gyy * g.gzz - g.gyz * g.gyz) -
                     g.gxy * (g.gxy * g.gzz - g.gyz * g.gxz) +
                     g.gxz * (g.gxy * g.gyz - g.gyy * g.gxz);
    Real gup[3][3];
    gup[0][0] = (g.gyy * g.gzz - g.gyz * g.gyz) / det;
    gup[1][1] = (g.gxx * g.gzz - g.gxz * g.gxz) / det;
    gup[2][2] = (g.gxx * g.gyy - g.gxy * g.gxy) / det;
    gup[0][1] = gup[1][0] = (g.gxz * g.gyz - g.gxy * g.gzz) / det;
    gup[0][2] = gup[2][0] = (g.gxy * g.gyz - g.gxz * g.gyy) / det;
    gup[1][2] = gup[2][1] = (g.gxy * g.gxz - g.gxx * g.gyz) / det;

    // chi = det(gamma)^{-1/3} is CCZ4's choice; any chi works for this test
    // so long as h_UU is the matching conformal inverse.
    const Real chi = std::pow(det, -1.0 / 3.0);
    Tensor::Rank2 h_UU{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            h_UU(i, j) = gup[i][j] / chi; // gamma^{ij} = chi * h^{ij}

    const emtensor_t em = GRMHD_ComputeEMTensor(p, chi, h_UU, g);

    // trS computed directly with the physical inverse metric.
    const GRMHDStressTensor4D U = GRMHD_ComputeStressTensor4D(p, g);
    const LowerT Tl = lower_with_metric(U, g);
    const Real Slow[3][3] = {{Tl.xx, Tl.xy, Tl.xz},
                             {Tl.xy, Tl.yy, Tl.yz},
                             {Tl.xz, Tl.yz, Tl.zz}};
    Real trS = 0.0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            trS += gup[i][j] * Slow[i][j];

    check_close("trS uses chi * h_UU", em.trS, trS, 1.0e-11);
}

int main()
{
    std::printf("SotonEMTensor.hpp standalone test\n\n");
    test_static_perfect_fluid();
    test_upper_matches_soton_lower();
    test_upper_matches_asterx_lower();
    test_adm_projections_consistent();
    test_pure_magnetic_limit();
    test_alfven_wave_state();
    test_chi_convention();

    if (failures == 0)
    {
        std::printf("\nAll SotonEMTensor.hpp checks passed.\n");
        return 0;
    }
    std::printf("\n%d check(s) FAILED.\n", failures);
    return 1;
}

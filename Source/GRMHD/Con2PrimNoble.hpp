/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 *
 * This file is derived from the Einstein Toolkit thorn GRHydro
 * (src/GRHydro_Con2PrimM_pt.c, routine GRHydro_Con2PrimM_ptold, and its
 * epsnegative fallback src/GRHydro_Con2PrimM_polytype_pt.c, routine
 * GRHydro_Con2PrimM_Polytype_pt), which is
 * itself derived from PVS_GRMHD,
 * Copyright 2006 Scott C. Noble, Charles F. Gammie, Jonathan C. McKinney,
 * and Luca Del Zanna,
 * both licensed under the GNU General Public License, version 2 or (at
 * your option) any later version. This file is therefore distributed
 * under the same licence (GPLv2+), not under GReTe's own LICENSE.
 * Original: https://bitbucket.org/einsteintoolkit/einsteinevolve (GRHydro)
 * See THIRD_PARTY.md in GReTe's root directory.
 *
 * The original PVS_GRMHD notice, kept verbatim as the GPL requires:
 */

/***********************************************************************************
    Copyright 2006 Scott C. Noble, Charles F. Gammie, Jonathan C. McKinney, 
                   and Luca Del Zanna.

                        PVS_GRMHD

    This file was derived from PVS_GRMHD.  The authors of PVS_GRMHD include 
    Scott C. Noble, Charles F. Gammie, Jonathan C. McKinney, and Luca Del Zanna.
    PVS_GRMHD is available under the GPL from:
    http://rainman.astro.uiuc.edu/codelib/  

    You are morally obligated to cite the following  paper in his/her 
    scientific literature that results from use of this file:

    [1] Noble, S. C., Gammie, C. F., McKinney, J. C., \& Del Zanna, L. \ 2006, 
        Astrophysical Journal, 641, 626.

    PVS_GRMHD is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    PVS_GRMHD is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with PVS_GRMHD; if not, write to the Free Software
    Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA  02110-1301  USA

    If the user has any questions, please direct them to Scott C. Noble at 
    scn@astro.rit.edu  . 

***********************************************************************************/

#ifndef CON2PRIMNOBLE_HPP_
#define CON2PRIMNOBLE_HPP_

#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include "GRMHDExternal.hpp"

#include <cmath>

//! Con2prim with the 2D method of Noble et al. (2006), ApJ 641, 626:
//! a Newton-Raphson solve for (W, v^2), W = gamma^2 (rho0 + u + p), for a
//! Gamma-law (ideal-gas) EOS. Ported from GRHydro's
//! GRHydro_Con2PrimM_ptold: helper names, constants and the iteration
//! are kept as in GRHydro so the two can be compared line by line.
//! Changes for GReTe: no Cactus macros or debug output, device-callable,
//! the inverse metric and sqrt(det gamma) are computed here from
//! GRMetricState, and failure is a bool instead of GRHydro's retval.
//!
//! Conventions are GRHydro's (and GReTe's): dens = sqrt(gamma) W rho,
//! scon_i and tau densitized, Bcons = sqrt(gamma) B^i (Eulerian Bvec),
//! vel = Eulerian 3-velocity.
namespace Con2PrimNoble
{
using Real = amrex::Real;

struct Params
{
    Real gamma;        //!< adiabatic index
    Real rho_atmo;     //!< atmosphere rest-mass density
    Real rho_atmo_cut; //!< at/below this density: atmosphere outright
    Real w_lim;        //!< Lorentz-factor limit sqrt(1 + z_lim^2); applied
                       //!< by Con2PrimDispatch, not by recover() itself
};

[[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Params
make_params(Real gamma, Real rho_atmo, Real z_lim)
{
    Params p{};
    p.gamma        = gamma;
    p.rho_atmo     = rho_atmo;
    p.rho_atmo_cut = rho_atmo * (1.0 + 1.0e-3); // as Con2PrimIdealGas
    p.w_lim        = std::sqrt(1.0 + z_lim * z_lim);
    return p;
}

namespace detail
{
// GRHydro_Con2PrimM_pt.c constants, verbatim.
constexpr int MAX_NEWT_ITER   = 30;
constexpr Real NEWT_TOL       = 1.0e-10;
constexpr Real MIN_NEWT_TOL   = 1.0e-10;
constexpr int EXTRA_NEWT_ITER = 2;
constexpr Real W_TOO_BIG      = 1.e20;
constexpr Real FAIL_VAL       = 1.e30;

//! GRHydro's `struct LocGlob`.
struct LocGlob
{
    Real Bsq, QdotBsq, Qtsq, Qdotn, D, half_Bsq;
};

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
pressure_rho0_u([[maybe_unused]] Real rho0, Real u, Real gammaeos)
{
    return (gammaeos - 1.) * u;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
pressure_rho0_w(Real rho0, Real w, Real gammaeos)
{
    return (gammaeos - 1.) * (w - rho0) / gammaeos;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real vsq_calc(Real W,
                                                       const LocGlob &lg)
{
    const Real Wsq   = W * W;
    const Real Bsq_W = (lg.Bsq + W);
    const Real Xsq   = Bsq_W * Bsq_W;
    return ((Wsq * lg.Qtsq + lg.QdotBsq * (Bsq_W + W)) / (Wsq * Xsq));
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real x1_of_x0(Real x0,
                                                       const LocGlob &lg)
{
    const Real dv  = 1.e-15;
    const Real vsq = std::fabs(vsq_calc(x0, lg)); // guaranteed positive
    return ((vsq > 1.) ? (1.0 - dv) : vsq);
}

//! GRHydro's eos_info(): p and its derivatives for the Gamma-law EOS.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
eos_info(Real W, Real vsq, Real &dpdw, Real &dpdvsq, Real gammaeos,
         const LocGlob &lg)
{
    const Real ftmp         = 1. - vsq;
    const Real gtmp         = std::sqrt(ftmp);
    const Real gam_m1_o_gam = ((gammaeos - 1.) / gammaeos);
    dpdw                    = gam_m1_o_gam * ftmp;
    dpdvsq                  = gam_m1_o_gam * (0.5 * lg.D / gtmp - W);
    return (gam_m1_o_gam * (W * ftmp - lg.D * gtmp)); // p
}

//! GRHydro's func_vsq(): residuals and Newton step for x = (W, vsq).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
func_vsq(const Real x[2], Real dx[2], Real resid[2], Real jac[2][2], Real &f,
         Real &df, Real gammaeos, const LocGlob &lg)
{
    Real dPdvsq, dPdW;
    const Real W     = x[0];
    const Real vsq   = x[1];
    const Real p_tmp = eos_info(W, vsq, dPdW, dPdvsq, gammaeos, lg);

    const Real t2  = -lg.half_Bsq + dPdvsq;
    const Real t3  = lg.Bsq + W;
    const Real t4  = t3 * t3;
    const Real t23 = 1 / W;
    const Real t16 = lg.QdotBsq * t23 * t23;
    const Real t11 = lg.Qtsq - vsq * t4 + t16 * (lg.Bsq + W + W);
    const Real t18 = -lg.Qdotn - lg.half_Bsq * (1.0 + vsq) + 0.5 * t16 - W +
                     p_tmp;
    const Real t24 = t16 * t23;
    const Real t25 = -1.0 + dPdW - t24;
    const Real t35 =
        t25 * t3 + (lg.Bsq - 2.0 * dPdvsq) * (t16 + vsq * W) * t23;
    const Real t21 = 1 / (t3 * t35);
    dx[0]          = -(t2 * t11 + t4 * t18) * t21;
    const Real t40 = -2 * (vsq + t24) * t3;
    dx[1]          = -(-t25 * t11 + t40 * t18) * t21;
    jac[0][0]      = t40;
    jac[0][1]      = -t4;
    jac[1][0]      = t25;
    jac[1][1]      = t2;
    resid[0]       = t11;
    resid[1]       = t18;
    df             = -resid[0] * resid[0] - resid[1] * resid[1];
    f              = -0.5 * (df);
}

//! GRHydro's twod_newton_raphson() with func_vsq called directly.
//! Returns 0 (converged), 1 (not converged) or 2 (divergence).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE int
twod_newton_raphson(Real x[2], Real gammaeos, const LocGlob &lg)
{
    Real f, df, dx[2], x_old[2];
    Real resid[2], jac[2][2];
    Real errx;
    int n_iter, i_extra, doing_extra;
    const Real dv = (1. - 1.e-15);
    int keep_iterating;

    errx = 1.;
    df = f = 1.;
    i_extra = doing_extra = 0;
    x_old[0]              = x[0];
    x_old[1]              = x[1];
    n_iter                = 0;

    keep_iterating = 1;
    while (keep_iterating)
    {
        func_vsq(x, dx, resid, jac, f, df, gammaeos, lg);

        errx     = 0.;
        x_old[0] = x[0];
        x_old[1] = x[1];

        x[0] += dx[0];
        x[1] += dx[1];

        errx = (x[0] == 0.) ? std::fabs(dx[0]) : std::fabs(dx[0] / x[0]);

        if (x[0] < 0.)
        {
            x[0] = std::fabs(x[0]);
        }
        else
        {
            if (x[0] > W_TOO_BIG)
            {
                x[0] = x_old[0];
            }
        }
        if (x[1] < 0.)
        {
            x[1] = 0.;
        }
        else
        {
            if (x[1] > 1.)
            {
                x[1] = dv;
            }
        }

        if ((std::fabs(errx) <= NEWT_TOL) && (doing_extra == 0) &&
            (EXTRA_NEWT_ITER > 0))
        {
            doing_extra = 1;
        }
        if (doing_extra == 1)
            i_extra++;
        if (((std::fabs(errx) <= NEWT_TOL) && (doing_extra == 0)) ||
            (i_extra > EXTRA_NEWT_ITER) || (n_iter >= (MAX_NEWT_ITER - 1)))
        {
            keep_iterating = 0;
        }
        n_iter++;
    }

    if ((!std::isfinite(f)) || (!std::isfinite(df)))
    {
        return 2;
    }
    if (std::fabs(errx) <= NEWT_TOL)
    {
        return 0;
    }
    else if ((std::fabs(errx) <= MIN_NEWT_TOL) && (std::fabs(errx) > NEWT_TOL))
    {
        return 0;
    }
    return 1;
}

//! GRHydro_Con2PrimM_polytype_pt.c: con2prim for p = K rho^Gamma, used by
//! GRHydro when the Noble solve gives eps < 0 (epsnegative). GReTe calls
//! it with K = 0 (cold matter, p = eps = 0), the ideal-gas counterpart of
//! Con2PrimIdealGas's eps clamp. Structure, constants and iteration as in
//! GRHydro; `sc` is K * D with D undensitized (GRHydro passes the
//! densitized K * dens and undensitizes it for p but not for s100/s200;
//! the two agree only for sqrt(gamma) = 1, and not at all when K = 0).
namespace poly
{
constexpr Real NEWT_TOL2 = 1.0e-15;

struct LocGlobP
{
    Real Bsq, QdotBsq, Qtsq, D;
    Real W_for_gnr2, rho_for_gnr2, W_for_gnr2_old, rho_for_gnr2_old;
    Real t4, t7, t24, two_Bsq, t300, t400, s200, s100;
};

//! residual of W = (1 + Gamma K rho^(Gamma-1)/(Gamma-1)) D^2 / rho for rho
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
func_rho(const Real x[1], Real dx[1], Real &f, Real &df, Real gammaeos,
         const LocGlobP &lg)
{
    const Real gm1   = gammaeos - 1.;
    const Real rho   = x[0];
    const Real W     = lg.W_for_gnr2;
    const Real t40   = std::pow(rho, gm1);
    const Real resid = (rho * W + (-t40 * lg.s100 - lg.D) * lg.D);
    const Real t14   = t40 / rho; // rho^(g-2)
    const Real jac   = -t14 * lg.s200 + W;
    dx[0]            = -resid / jac;
    df               = -resid * resid;
    f                = -0.5 * df;
}

//! 1D Newton for rho given W (GRHydro's gnr2; its doing_extra is never
//! set, so no extra iterations are done)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE int gnr2(Real x[1], Real gammaeos,
                                                  const LocGlobP &lg)
{
    Real f = 1., df = 1., dx[1];
    Real errx           = 1.;
    int n_iter          = 0;
    bool keep_iterating = true;
    while (keep_iterating)
    {
        func_rho(x, dx, f, df, gammaeos, lg);
        x[0] += dx[0];
        errx = (x[0] == 0.) ? std::fabs(dx[0]) : std::fabs(dx[0] / x[0]);
        x[0] = std::fabs(x[0]);
        if ((std::fabs(errx) <= NEWT_TOL2) || (n_iter >= (MAX_NEWT_ITER - 1)))
            keep_iterating = false;
        n_iter++;
    }
    if ((!std::isfinite(f)) || (!std::isfinite(df)) || (!std::isfinite(x[0])))
        return 2;
    if (std::fabs(errx) <= MIN_NEWT_TOL)
        return 0;
    return 1;
}

//! rho for the current W, with GRHydro's x10 retry on a failed solve
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE int rho_of_W(Real gammaeos,
                                                      LocGlobP &lg)
{
    Real rho_g    = lg.rho_for_gnr2;
    Real x_rho[1] = {rho_g};
    int retval    = 0;
    int ntries    = 0;
    while ((retval = gnr2(x_rho, gammaeos, lg)) && (ntries++ < 10))
    {
        rho_g *= 10.;
        x_rho[0] = rho_g;
    }
    lg.rho_for_gnr2_old = lg.rho_for_gnr2;
    lg.rho_for_gnr2     = x_rho[0];
    return retval;
}

//! residual and Newton step of the W equation (GRHydro's func_W)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
func_W(const Real x[1], Real dx[1], Real &f, Real &df, Real gammaeos,
       LocGlobP &lg)
{
    const Real W      = x[0];
    lg.W_for_gnr2_old = lg.W_for_gnr2;
    lg.W_for_gnr2     = W;
    (void)rho_of_W(gammaeos, lg); // GRHydro ignores this retval too
    const Real rho     = lg.rho_for_gnr2;
    const Real gm1     = gammaeos - 1.;
    const Real rho_gm1 = std::pow(rho, gm1);
    const Real drho_dW = -rho * rho / (-rho_gm1 * lg.s200 + W * rho);
    const Real t15     = -(lg.D - rho) * (lg.D + rho);
    const Real t200    = W + lg.two_Bsq;
    const Real t1000   = rho * drho_dW;
    const Real resid =
        (lg.t300 +
         (lg.t4 + lg.t4 + (lg.t400 + t15 * (lg.t7 + t200 * W)) * W) * W) *
        lg.t24;
    const Real jac =
        2 *
        (lg.t4 + (lg.t400 + t15 * lg.t7 +
                  (3.0 * t15 * lg.Bsq + lg.t7 * t1000 +
                   (t15 + t15 + t1000 * t200) * W) *
                      W) *
                     W) *
        lg.t24;
    dx[0] = -resid / jac;
    df    = -resid * resid;
    f     = -0.5 * df;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE int
oned_newton_raphson(Real x[1], Real gammaeos, LocGlobP &lg)
{
    Real f = 1., df = 1., dx[1];
    Real errx           = 1.;
    int n_iter          = 0;
    int i_extra         = 0;
    int doing_extra     = 0;
    bool keep_iterating = true;
    while (keep_iterating)
    {
        func_W(x, dx, f, df, gammaeos, lg);
        x[0] += dx[0];
        errx = (x[0] == 0.) ? std::fabs(dx[0]) : std::fabs(dx[0] / x[0]);
        x[0] = std::fabs(x[0]);
        if ((std::fabs(errx) <= NEWT_TOL) && (doing_extra == 0) &&
            (EXTRA_NEWT_ITER > 0))
            doing_extra = 1;
        if (doing_extra == 1)
            i_extra++;
        if (((std::fabs(errx) <= NEWT_TOL) && (doing_extra == 0)) ||
            (i_extra > EXTRA_NEWT_ITER) || (n_iter >= (MAX_NEWT_ITER - 1)))
            keep_iterating = false;
        n_iter++;
    }
    if ((!std::isfinite(f)) || (!std::isfinite(df)) || (!std::isfinite(x[0])))
        return 2;
    if (std::fabs(errx) <= MIN_NEWT_TOL)
        return 0;
    return 1;
}

//! Polytype con2prim. Inputs are undensitized: D, S^i (upper), B^i, plus
//! Bsq = B.B, QdotB = S.B, Qtsq = S.S, the seed's v^2 and sc = K D. On
//! success fills rho, eps, press, vel; returns false where GRHydro sets
//! retval != 0 or epsnegative (here u < 0: u == 0 is the K = 0 solution,
//! not a failure).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool
recover(Real gammaeos, Real sc, Real D, Real usx, Real usy, Real usz, Real Bx,
        Real By, Real Bz, Real Bsq, Real QdotB, Real Qtsq, Real seed_vsq,
        GRMHDPrimState &prim_out)
{
    LocGlobP lg;
    lg.Bsq     = Bsq;
    lg.QdotBsq = QdotB * QdotB;
    lg.Qtsq    = Qtsq;
    lg.D       = D;

    const Real t2 = lg.D * lg.D;
    lg.t4         = lg.QdotBsq * t2;
    lg.t7         = lg.Bsq * lg.Bsq;
    lg.t24        = 1 / t2;
    lg.two_Bsq    = lg.Bsq + lg.Bsq;
    lg.t300       = lg.QdotBsq * lg.Bsq * t2;
    lg.t400       = lg.Qtsq * t2;

    lg.s200            = lg.D * gammaeos * sc;
    const Real g_o_gm1 = (gammaeos / (gammaeos - 1.));
    lg.s100            = g_o_gm1 * sc;

    /* calculate W from last timestep and use for guess */
    Real vsq = seed_vsq;
    if ((vsq < 0.) && (std::fabs(vsq) < 1.0e-13))
        vsq = std::fabs(vsq);
    if (!(vsq >= 0. && vsq < 1.)) // GRHydro: retval = 2; GReTe: v = 0 guess
        vsq = 0.;

    const Real gammasq = 1. / (1. - vsq);
    Real gamma         = std::sqrt(gammasq);
    Real rho0          = lg.D / gamma;
    const Real gm1     = gammaeos - 1.;
    Real rho_gm1       = std::pow(rho0, gm1);
    Real p             = sc * rho_gm1 / gamma;
    Real u             = p / gm1;
    const Real w       = rho0 + u + p;
    Real W_last        = w * gammasq;

    // Make sure that W is large enough so that v^2 < 1 :
    int i_increase = 0;
    while (((W_last * W_last * W_last * (W_last + 2. * lg.Bsq) -
             lg.QdotBsq * (2. * W_last + lg.Bsq)) <=
            W_last * W_last * (lg.Qtsq - lg.Bsq * lg.Bsq)) &&
           (i_increase < 10))
    {
        W_last *= 10.;
        i_increase++;
    }

    lg.W_for_gnr2 = lg.W_for_gnr2_old = W_last;
    lg.rho_for_gnr2 = lg.rho_for_gnr2_old = rho0;

    Real x_1d[1] = {W_last};
    if (oned_newton_raphson(x_1d, gammaeos, lg) != 0 || x_1d[0] == FAIL_VAL)
        return false;
    const Real W = x_1d[0];
    if (W <= 0. || W > W_TOO_BIG)
        return false;

    // GRHydro solves rho once more for the final W (lg holds it from the
    // last func_W call)
    if (rho_of_W(gammaeos, lg) != 0)
        return false;

    rho0                = lg.rho_for_gnr2;
    rho_gm1             = std::pow(rho0, gm1);
    const Real utsq     = (lg.D - rho0) * (lg.D + rho0) / (rho0 * rho0);
    const Real gamma_sq = 1. + utsq;
    gamma               = std::sqrt(gamma_sq);

    p = sc * rho_gm1 / gamma;
    u = p / gm1;
    if ((rho0 <= 0.) || (u < 0.))
        return false;

    const Real g_o_WBsq = 1. / (W + lg.Bsq);
    const Real QdB_o_W  = QdotB / W;

    prim_out.rho   = rho0;
    prim_out.eps   = u / rho0;
    prim_out.press = p;
    prim_out.velx  = g_o_WBsq * (usx + QdB_o_W * Bx);
    prim_out.vely  = g_o_WBsq * (usy + QdB_o_W * By);
    prim_out.velz  = g_o_WBsq * (usz + QdB_o_W * Bz);
    return std::isfinite(prim_out.rho) && std::isfinite(prim_out.velx) &&
           std::isfinite(prim_out.vely) && std::isfinite(prim_out.velz);
}
} // namespace poly

} // namespace detail

//! Recovers (rho, eps, press, vel, B) from (dens, scon, tau) and Bcons.
//! `seed` is the previous step's primitive state (rho, eps, vel are read),
//! as in GRHydro; if it is unusable, a fallback guess (v = 0,
//! eps = tau/dens) is used instead. Returns false on any failure (solver
//! not converged or diverged, W out of range, v^2 >= 1, rho <= 0 or
//! u <= 0, non-finite input); prim_out is then unspecified. Below
//! rho_atmo_cut the atmosphere is set and true is returned.
[[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool
recover(const Params &p, const GRMHDConsState &cons, const Real Bcons[3],
        const GRMetricState &metric, const GRMHDPrimState &seed,
        GRMHDPrimState &prim_out)
{
    using namespace detail;
    const Real gammaeos = p.gamma;

    const Real gxx = metric.gxx, gxy = metric.gxy, gxz = metric.gxz;
    const Real gyy = metric.gyy, gyz = metric.gyz, gzz = metric.gzz;
    const Real det = gxx * (gyy * gzz - gyz * gyz) -
                     gxy * (gxy * gzz - gyz * gxz) +
                     gxz * (gxy * gyz - gyy * gxz);
    if (!std::isfinite(det) || !(det > 0.0))
        return false;
    const Real sqrt_detg     = std::sqrt(det);
    const Real inv_sqrt_detg = 1. / sqrt_detg;
    const Real inv_det       = 1. / det;
    const Real uxx           = (gyy * gzz - gyz * gyz) * inv_det;
    const Real uxy           = (gxz * gyz - gxy * gzz) * inv_det;
    const Real uxz           = (gxy * gyz - gxz * gyy) * inv_det;
    const Real uyy           = (gxx * gzz - gxz * gxz) * inv_det;
    const Real uyz           = (gxy * gxz - gxx * gyz) * inv_det;
    const Real uzz           = (gxx * gyy - gxy * gxy) * inv_det;

    if (!(std::isfinite(cons.dens) && std::isfinite(cons.tau) &&
          std::isfinite(cons.sconx) && std::isfinite(cons.scony) &&
          std::isfinite(cons.sconz) && std::isfinite(Bcons[0]) &&
          std::isfinite(Bcons[1]) && std::isfinite(Bcons[2])))
        return false;

    /* First undensitize all conserved variables : */
    const Real sx   = cons.sconx * inv_sqrt_detg;
    const Real sy   = cons.scony * inv_sqrt_detg;
    const Real sz   = cons.sconz * inv_sqrt_detg;
    const Real tau  = cons.tau * inv_sqrt_detg;
    const Real dens = cons.dens * inv_sqrt_detg;

    const Real usx = uxx * sx + uxy * sy + uxz * sz;
    const Real usy = uxy * sx + uyy * sy + uyz * sz;
    const Real usz = uxz * sx + uyz * sy + uzz * sz;

    const Real Bx = Bcons[0] * inv_sqrt_detg;
    const Real By = Bcons[1] * inv_sqrt_detg;
    const Real Bz = Bcons[2] * inv_sqrt_detg;
    prim_out.Bx   = Bx;
    prim_out.By   = By;
    prim_out.Bz   = Bz;

    auto set_atmosphere = [&]()
    {
        prim_out.rho   = p.rho_atmo;
        prim_out.eps   = 0.0;
        prim_out.press = 0.0;
        prim_out.velx = prim_out.vely = prim_out.velz = 0.0;
    };
    if (dens <= p.rho_atmo_cut)
    {
        set_atmosphere();
        return true;
    }

    LocGlob lg;
    lg.Bsq = gxx * Bx * Bx + gyy * By * By + gzz * Bz * Bz +
             2 * (gxy * Bx * By + gxz * Bx * Bz + gyz * By * Bz);
    const Real QdotB = (sx * Bx + sy * By + sz * Bz);
    lg.QdotBsq       = QdotB * QdotB;
    lg.Qdotn         = -(tau + dens);
    lg.Qtsq          = (usx * sx + usy * sy + usz * sz);
    lg.D             = dens;
    lg.half_Bsq      = 0.5 * lg.Bsq;

    /* calculate W from last timestep and use for guess */
    Real velx = seed.velx, vely = seed.vely, velz = seed.velz;
    Real epsilon = seed.eps;
    Real vsq     = gxx * velx * velx + gyy * vely * vely + gzz * velz * velz +
               2 * (gxy * velx * vely + gxz * velx * velz + gyz * vely * velz);
    if ((vsq < 0.) && (std::fabs(vsq) < 1.0e-13))
    {
        vsq = std::fabs(vsq);
    }
    const bool seed_ok = std::isfinite(vsq) && std::isfinite(epsilon) &&
                         std::isfinite(seed.rho) && seed.rho > 0.0 &&
                         vsq >= 0. && vsq < 1.;
    if (!seed_ok)
    {
        // GReTe: fallback guess (GRHydro returns retval = 2 here)
        vsq     = 0.;
        epsilon = std::fmax(tau / dens, 0.);
    }

    const Real gammasq = 1. / (1. - vsq);
    const Real gamma   = std::sqrt(gammasq);
    Real rho0          = lg.D / gamma;
    Real u             = epsilon * rho0;
    Real pr            = pressure_rho0_u(rho0, u, gammaeos);
    Real w             = rho0 + u + pr;
    Real W_last        = w * gammasq;

    int i_increase = 0;
    while (((W_last * W_last * W_last * (W_last + 2. * lg.Bsq) -
             lg.QdotBsq * (2. * W_last + lg.Bsq)) <=
            W_last * W_last * (lg.Qtsq - lg.Bsq * lg.Bsq)) &&
           (i_increase < 10))
    {
        W_last *= 10.;
        i_increase++;
    }

    Real x_2d[2];
    x_2d[0] = std::fabs(W_last);
    x_2d[1] = x1_of_x0(W_last, lg);

    const int retval = twod_newton_raphson(x_2d, gammaeos, lg);
    const Real W     = x_2d[0];
    vsq              = x_2d[1];

    if ((retval != 0) || (W == FAIL_VAL))
        return false;
    if (W <= 0. || W > W_TOO_BIG)
        return false;
    if (vsq >= 1.)
        return false;

    // Recover the primitive variables from the scalars and conserved
    // variables:
    const Real gtmp = std::sqrt(1. - vsq);
    rho0            = lg.D * gtmp;
    w               = W * (1. - vsq);
    pr              = pressure_rho0_w(rho0, w, gammaeos);
    u               = w - (rho0 + pr);

    // GRHydro: rho0 <= 0 or u <= 0 sets epsnegative and the point is
    // recovered again with the polytropic con2prim. GReTe does the same
    // with K = 0 (cold: eps = press = 0). This also catches the spurious
    // root with collapsed enthalpy (h -> 0) that Newton can converge to
    // for very cold or superluminal-momentum states.
    if ((rho0 <= 0.) || (u <= 0.))
    {
        // the seed's v^2 (vsq now holds the Noble solution's)
        const Real seed_vsq =
            seed_ok ? gxx * seed.velx * seed.velx + gyy * seed.vely * seed.vely +
                          gzz * seed.velz * seed.velz +
                          2 * (gxy * seed.velx * seed.vely +
                               gxz * seed.velx * seed.velz +
                               gyz * seed.vely * seed.velz)
                    : 0.;
        if (!poly::recover(gammaeos, /*sc = K D with K =*/0.0, lg.D, usx, usy,
                           usz, Bx, By, Bz, lg.Bsq, QdotB, lg.Qtsq, seed_vsq,
                           prim_out))
            return false;
        if (prim_out.rho <= p.rho_atmo_cut)
            set_atmosphere();
        return true;
    }

    const Real g_o_WBsq = 1. / (W + lg.Bsq);
    const Real QdB_o_W  = QdotB / W;

    prim_out.rho   = rho0;
    prim_out.eps   = u / rho0;
    prim_out.press = pr;
    prim_out.velx  = g_o_WBsq * (usx + QdB_o_W * Bx);
    prim_out.vely  = g_o_WBsq * (usy + QdB_o_W * By);
    prim_out.velz  = g_o_WBsq * (usz + QdB_o_W * Bz);

    if (!(std::isfinite(prim_out.rho) && std::isfinite(prim_out.eps) &&
          std::isfinite(prim_out.velx) && std::isfinite(prim_out.vely) &&
          std::isfinite(prim_out.velz)))
        return false;

    // GRHydro: rho at/below the atmosphere threshold -> atmosphere
    if (prim_out.rho <= p.rho_atmo_cut)
        set_atmosphere();

    return true;
}

} // namespace Con2PrimNoble

#endif /* CON2PRIMNOBLE_HPP_ */

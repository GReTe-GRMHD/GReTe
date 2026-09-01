/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef SOTONEMTENSOR_HPP_
#define SOTONEMTENSOR_HPP_

#include <AMReX_BLassert.H>
#include <AMReX_REAL.H>
#include <cmath>

//! The ideal-MHD stress-energy tensor,
//!
//!   T^{mu nu} = (rho h + b^2) u^mu u^nu + (p + b^2/2) g^{mu nu}
//!               - b^mu b^nu,
//!
//! ported from RAKI, our own GRMHD thorn (Tmunu_Compute in Soton_Tmunu.cc;
//! SotonGRMHD is the earlier version of RAKI), and
//! checked against AsterX's src/tmunu.cxx. See planning/spritz_equations.md
//! sec. 2.
//!
//! Two forms are provided, built from one shared core (soton_em_core):
//!
//!   * GRMHD_ComputeStressTensor4D: upper-index T^{00}, T^{0i}, T^{ij}, for
//!     the geometric sources (GRMHDSources.hpp);
//!   * GRMHD_ComputeEMTensor: the ADM projections (rho, j_i, S_ij, trS), for
//!     CCZ4RHSWithMatter's matter_t interface.
//!
//! The upper-index form uses the analytic inverse 4-metric:
//!
//!   g^{00} = -1/alpha^2,  g^{0i} = beta^i/alpha^2,
//!   g^{ij} = gamma^{ij} - beta^i beta^j / alpha^2.
//!
//! GRMetricState::gxx..gzz are the physical spatial metric gamma_ij.
//! GRMHD_ComputeEMTensor also takes CCZ4's chi and conformal h_UU, with
//! gamma^{ij} = chi * h_UU(i,j).
namespace SotonEMTensor
{
using Real = amrex::Real;

//! Floors, as in SotonHLLE.hpp.
constexpr Real alpha_floor = 1.0e-14;
constexpr Real tiny_denom  = 1.0e-300;
//! v^2 is clamped just below 1 so W stays finite on a superluminal state
//! rather than returning NaN into the CCZ4 RHS.
constexpr Real v2_max = 1.0 - 1.0e-12;

//! Everything both public entry points need, in Soton_Tmunu.cc's own
//! variable names. Spatial indices are 0/1/2 = x/y/z throughout.
struct Core
{
    Real W;            //!< Lorentz factor
    Real vlow[3];      //!< v_i = gamma_ij v^j
    Real b2;           //!< b^mu b_mu
    Real pstar;        //!< p + b^2/2
    Real rhoh_plus_b2; //!< rho h + b^2
    Real btU;          //!< b^t
    Real biU[3];       //!< b^i
    Real btlow;        //!< b_t
    Real bilow[3];     //!< b_i
    Real alpha;        //!< lapse, floored
};

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
lower_vector(const GRMetricState &g, const Real vup[3], Real vlow[3])
{
    vlow[0] = g.gxx * vup[0] + g.gxy * vup[1] + g.gxz * vup[2];
    vlow[1] = g.gxy * vup[0] + g.gyy * vup[1] + g.gyz * vup[2];
    vlow[2] = g.gxz * vup[0] + g.gyz * vup[1] + g.gzz * vup[2];
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real dot3(const Real a[3],
                                                   const Real b[3])
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

//! The shared computation, as in Soton_Tmunu.cc plus the floors above.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Core
soton_em_core(const GRMHDPrimState &prim, const GRMetricState &metric)
{
    Core c{};

    c.alpha = metric.alpha > alpha_floor ? metric.alpha : alpha_floor;

    const Real vup[3]   = {prim.velx, prim.vely, prim.velz};
    const Real Bup[3]   = {prim.Bx, prim.By, prim.Bz};
    const Real beta[3]  = {metric.betax, metric.betay, metric.betaz};

    lower_vector(metric, vup, c.vlow);

    Real v2 = dot3(c.vlow, vup);
    if (!(v2 > 0.0)) { v2 = 0.0; } // also catches NaN
    if (v2 > v2_max) { v2 = v2_max; }
    c.W = 1.0 / std::sqrt(1.0 - v2);

    Real Blow[3];
    lower_vector(metric, Bup, Blow);
    const Real B2 = dot3(Bup, Blow);
    const Real Bv = dot3(Bup, c.vlow);

    // b^2 = B^2/W^2 + (B^i v_i)^2, with undensitized B^i and no
    // 1/sqrt(4 pi) factor.
    c.b2 = B2 / (c.W * c.W) + Bv * Bv;

    // b^mu, contravariant.
    c.btU = c.W * Bv / c.alpha;
    for (int i = 0; i < 3; ++i)
    {
        c.biU[i] = Bup[i] / c.W + c.W * Bv * (vup[i] - beta[i] / c.alpha);
    }

    // b_mu, contravariant -> covariant with the 3+1 covariant 4-metric
    //   g_tt = beta^2 - alpha^2,  g_ti = beta_i,  g_ij = gamma_ij.
    Real betalow[3];
    lower_vector(metric, beta, betalow);
    const Real beta_squared = dot3(betalow, beta);
    const Real gttlow       = beta_squared - c.alpha * c.alpha;

    c.btlow = gttlow * c.btU + dot3(betalow, c.biU);
    Real bilow_spatial[3];
    lower_vector(metric, c.biU, bilow_spatial);
    for (int i = 0; i < 3; ++i)
    {
        c.bilow[i] = betalow[i] * c.btU + bilow_spatial[i];
    }

    const Real h_rho = prim.rho + prim.rho * prim.eps + prim.press; // rho h
    c.pstar          = prim.press + 0.5 * c.b2;
    c.rhoh_plus_b2   = h_rho + c.b2;

    return c;
}

//! gamma^{ij} from GRMetricState alone, for the upper-index entry point
//! (which, unlike GRMHD_ComputeEMTensor, is not handed CCZ4's h_UU).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
inverse_spatial_metric(const GRMetricState &g, Real gup[3][3])
{
    const Real det_raw = g.gxx * (g.gyy * g.gzz - g.gyz * g.gyz) -
                         g.gxy * (g.gxy * g.gzz - g.gyz * g.gxz) +
                         g.gxz * (g.gxy * g.gyz - g.gyy * g.gxz);
    // Floored as in SotonHLLE::floored_determinant.
    const Real det = det_raw > tiny_denom ? det_raw : tiny_denom;

    gup[0][0] = (g.gyy * g.gzz - g.gyz * g.gyz) / det;
    gup[1][1] = (g.gxx * g.gzz - g.gxz * g.gxz) / det;
    gup[2][2] = (g.gxx * g.gyy - g.gxy * g.gxy) / det;
    gup[0][1] = gup[1][0] = (g.gxz * g.gyz - g.gxy * g.gzz) / det;
    gup[0][2] = gup[2][0] = (g.gxy * g.gyz - g.gxz * g.gyy) / det;
    gup[1][2] = gup[2][1] = (g.gxy * g.gxz - g.gxx * g.gyz) / det;
}

} // namespace SotonEMTensor

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE GRMHDStressTensor4D
GRMHD_ComputeStressTensor4D(const GRMHDPrimState &prim,
                            const GRMetricState &metric)
{
    using SotonEMTensor::Real;
    const SotonEMTensor::Core c = SotonEMTensor::soton_em_core(prim, metric);

    const Real alpha  = c.alpha;
    const Real inv_a2 = 1.0 / (alpha * alpha);
    const Real beta[3] = {metric.betax, metric.betay, metric.betaz};

    Real gup[3][3];
    SotonEMTensor::inverse_spatial_metric(metric, gup);

    // u^mu, contravariant: u^t = W/alpha, u^i = W (v^i - beta^i/alpha).
    const Real utU = c.W / alpha;
    const Real uiU[3] = {c.W * (prim.velx - beta[0] / alpha),
                         c.W * (prim.vely - beta[1] / alpha),
                         c.W * (prim.velz - beta[2] / alpha)};

    // Inverse 4-metric, 3+1 form (see the header comment above).
    const Real g00up = -inv_a2;
    const Real g0iup[3] = {beta[0] * inv_a2, beta[1] * inv_a2,
                           beta[2] * inv_a2};

    GRMHDStressTensor4D T{};
    T.T00 = c.rhoh_plus_b2 * utU * utU + c.pstar * g00up - c.btU * c.btU;
    T.T0x = c.rhoh_plus_b2 * utU * uiU[0] + c.pstar * g0iup[0] -
            c.btU * c.biU[0];
    T.T0y = c.rhoh_plus_b2 * utU * uiU[1] + c.pstar * g0iup[1] -
            c.btU * c.biU[1];
    T.T0z = c.rhoh_plus_b2 * utU * uiU[2] + c.pstar * g0iup[2] -
            c.btU * c.biU[2];

    Real Tij[3][3];
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            const Real gijup = gup[i][j] - beta[i] * beta[j] * inv_a2;
            Tij[i][j] = c.rhoh_plus_b2 * uiU[i] * uiU[j] + c.pstar * gijup -
                        c.biU[i] * c.biU[j];
        }
    }
    T.Txx = Tij[0][0];
    T.Txy = Tij[0][1];
    T.Txz = Tij[0][2];
    T.Tyy = Tij[1][1];
    T.Tyz = Tij[1][2];
    T.Tzz = Tij[2][2];

    return T;
}

//! The ADM projections against the normal n_mu = (-alpha, 0, 0, 0):
//!
//!   rho  = T_{mu nu} n^mu n^nu = (rho h + b^2) W^2 - p* - (alpha b^t)^2
//!   j_i  = -T_{mu nu} n^mu gamma^nu_i
//!        = (rho h + b^2) W^2 v_i - alpha b^t b_i
//!   S_ij = (rho h + b^2) W^2 v_i v_j + p* gamma_ij - b_i b_j
//!   trS  = gamma^{ij} S_ij
//!
//! (planning/spritz_equations.md sec. 2). b_i is the full covariant component
//! c.bilow, including the beta_i b^t term.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE emtensor_t
GRMHD_ComputeEMTensor(const GRMHDPrimState &prim, amrex::Real chi,
                      const Tensor::Rank2 &h_UU, const GRMetricState &metric)
{
    using SotonEMTensor::Real;
    const SotonEMTensor::Core c = SotonEMTensor::soton_em_core(prim, metric);

    const Real W2      = c.W * c.W;
    const Real rhohW2  = c.rhoh_plus_b2 * W2;
    const Real alpha_bt = c.alpha * c.btU;

    const Real glow[3][3] = {{metric.gxx, metric.gxy, metric.gxz},
                             {metric.gxy, metric.gyy, metric.gyz},
                             {metric.gxz, metric.gyz, metric.gzz}};

    emtensor_t out{};

    out.rho = rhohW2 - c.pstar - alpha_bt * alpha_bt;

    for (int i = 0; i < 3; ++i)
    {
        out.j(i) = rhohW2 * c.vlow[i] - alpha_bt * c.bilow[i];
    }

    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            out.S(i, j) = rhohW2 * c.vlow[i] * c.vlow[j] +
                          c.pstar * glow[i][j] - c.bilow[i] * c.bilow[j];
        }
    }

    // gamma^{ij} = chi * h^{ij}
    Real trS = 0.0;
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            trS += chi * h_UU(i, j) * out.S(i, j);
        }
    }
    out.trS = trS;

    return out;
}

#endif /* SOTONEMTENSOR_HPP_ */

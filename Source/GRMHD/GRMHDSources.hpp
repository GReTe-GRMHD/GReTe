/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef GRMHDSOURCES_HPP_
#define GRMHDSOURCES_HPP_

#include "GRMHDExternal.hpp"
#include <AMReX_REAL.H>

//! The momentum and energy geometric source terms, without time derivatives
//! of the metric, from planning/spritz_equations.md sec. 3 (itself
//! sourced from the GRHydro thornguide's own derivation, which Spritz's
//! papers cite but do not reproduce):
//!
//!   (S_{S_k})_j = alpha [ T^{00}(1/2 beta^l beta^m d_j gamma_lm - alpha d_j alpha)
//!                 + T^{0i} beta^l d_j gamma_il + T^0_i d_j beta^i
//!                 + 1/2 T^{lm} d_j gamma_lm ]
//!   S_tau = alpha [ T^{00}(beta^i beta^j K_ij - beta^i d_i alpha)
//!                   + T^{0i}(-d_i alpha + 2 beta^j K_ij) + T^{ij} K_ij ]
//!
//! The overall `alpha` in (S_{S_k})_j comes from sqrt(-g) = alpha*sqrt(gamma)
//! in the general conservative form. Tests/GRMHD/test_grmhd_sources.cpp
//! checks the sources against RAKI's (Raki_Sources.cc).
//!
//! Only spatial derivatives of alpha, beta^i and gamma_ij and the extrinsic
//! curvature K_ij are needed. The sources are added once per cell, not once
//! per sweep direction.
namespace GRMHDSources
{

struct SpatialMetricDerivs
{
    // d_j gamma_lm, indexed [j][l][m] (symmetric in l,m)
    amrex::Real dgamma[3][3][3];
    amrex::Real dalpha[3]; // d_j alpha
    amrex::Real dbeta[3][3]; // d_j beta^i, indexed [j][i]
};

//! Adds the momentum (rows 0..2) and energy (row 3) geometric source
//! terms to `rhs_out[0..3]` (sconx,scony,sconz,tau order, matching
//! GRMHDConsFlux's layout minus dens, which has no source term).
//!
//! The result is not densitized: the caller (GRMHDRHS.cpp) multiplies it by
//! sqrt(det gamma) before adding it to the RHS.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
add_geometric_sources(const GRMHDPrimState &prim, const GRMetricState &metric,
                      const amrex::Real K[3][3], const SpatialMetricDerivs &d,
                      amrex::Real rhs_out[4])
{
    const GRMHDStressTensor4D T = GRMHD_ComputeStressTensor4D(prim, metric);
    const amrex::Real T0i[3]    = {T.T0x, T.T0y, T.T0z};
    const amrex::Real Tij[3][3] = {{T.Txx, T.Txy, T.Txz},
                                   {T.Txy, T.Tyy, T.Tyz},
                                   {T.Txz, T.Tyz, T.Tzz}};
    const amrex::Real beta[3]   = {metric.betax, metric.betay, metric.betaz};

    // T^0_i = gamma_ij T^{0j}, for the T^0_i d_j beta^i term below.
    const amrex::Real gamma_lower[3][3] = {
        {metric.gxx, metric.gxy, metric.gxz},
        {metric.gxy, metric.gyy, metric.gyz},
        {metric.gxz, metric.gyz, metric.gzz}};
    amrex::Real T0_low[3] = {0.0, 0.0, 0.0};
    for (int i = 0; i < 3; ++i)
    {
        for (int l = 0; l < 3; ++l)
        {
            T0_low[i] += gamma_lower[i][l] * T0i[l];
        }
    }

    // Momentum source, one component per j = 0,1,2.
    for (int j = 0; j < 3; ++j)
    {
        amrex::Real s = 0.0;
        amrex::Real bb_dgamma = 0.0;
        amrex::Real b_dbeta = 0.0; // beta^l d_j(beta^l), lowered via gamma_lm
        for (int l = 0; l < 3; ++l)
        {
            for (int m = 0; m < 3; ++m)
            {
                bb_dgamma += beta[l] * beta[m] * d.dgamma[j][l][m];
            }
            amrex::Real beta_low_l = 0.0;
            for (int m = 0; m < 3; ++m)
            {
                beta_low_l += gamma_lower[l][m] * beta[m];
            }
            b_dbeta += beta_low_l * d.dbeta[j][l];
        }
        // d_j(g_00) = d_j(beta_l beta^l) - 2 alpha d_j(alpha), with
        // d_j(beta_l beta^l) = (d_j gamma_lm) beta^l beta^m + 2 beta_l d_j(beta^l).
        // The second piece is T00 * b_dbeta below.
        s += T.T00 * (0.5 * bb_dgamma + b_dbeta - metric.alpha * d.dalpha[j]);

        for (int i = 0; i < 3; ++i)
        {
            amrex::Real b_dgamma_i = 0.0;
            for (int l = 0; l < 3; ++l)
            {
                b_dgamma_i += beta[l] * d.dgamma[j][i][l];
            }
            s += T0i[i] * b_dgamma_i;
            s += T0_low[i] * d.dbeta[j][i]; // T^0_i d_j beta^i
        }

        amrex::Real Tlm_dgamma = 0.0;
        for (int l = 0; l < 3; ++l)
        {
            for (int m = 0; m < 3; ++m)
            {
                Tlm_dgamma += Tij[l][m] * d.dgamma[j][l][m];
            }
        }
        s += 0.5 * Tlm_dgamma;

        // The full source is (1/2) alpha sqrt(gamma) T^{mu nu} d_j g_{mu nu}
        // and `s` is the T^{mu nu} d_j g_{mu nu} bracket, so multiply by
        // alpha. The caller supplies sqrt(gamma).
        rhs_out[j] += metric.alpha * s;
    }

    // Energy source.
    amrex::Real bb_K = 0.0;
    amrex::Real b_dalpha = 0.0;
    for (int i = 0; i < 3; ++i)
    {
        b_dalpha += beta[i] * d.dalpha[i];
        for (int j = 0; j < 3; ++j)
        {
            bb_K += beta[i] * beta[j] * K[i][j];
        }
    }
    amrex::Real tau_s = T.T00 * (bb_K - b_dalpha);

    for (int i = 0; i < 3; ++i)
    {
        amrex::Real bK_i = 0.0;
        for (int j = 0; j < 3; ++j)
        {
            bK_i += beta[j] * K[i][j];
        }
        tau_s += T0i[i] * (-d.dalpha[i] + 2.0 * bK_i);
    }

    amrex::Real TK = 0.0;
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            TK += Tij[i][j] * K[i][j];
        }
    }
    tau_s += TK;

    rhs_out[3] += metric.alpha * tau_s;
}

} // namespace GRMHDSources

#endif /* GRMHDSOURCES_HPP_ */

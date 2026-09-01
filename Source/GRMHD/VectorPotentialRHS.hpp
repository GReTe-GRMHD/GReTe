/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#ifndef VECTORPOTENTIALRHS_HPP_
#define VECTORPOTENTIALRHS_HPP_

#include "AFDAO5.hpp"
#include "GRMHDExternal.hpp"
#include <AMReX_REAL.H>

//! RHS for the vector potential `Avec` and scalar potential `Psi`
//! (generalized-Lorenz-gauge induction, see planning/matter_variables.md
//! and planning/spritz_equations.md sec. 5):
//!
//!   d_t A_m = -E_m - d_m( alpha*Psi/sqrt(gamma) - beta^j A_j )
//!   d_t Psi = -d_j( alpha*sqrt(gamma)*A^j - beta^j*Psi ) - xi*alpha*Psi
//!
//! No Riemann solver is used here: the terms G_A and F_Psi are
//! differentiated pointwise with afd_deriv_o5
//! (planning/grete_grmhd_extension_plan.md sec. 5).
namespace VectorPotentialRHS
{

//! E_m from the ideal-MHD relation E = -v x B (Eulerian frame, GRHydro's
//! convention), evaluated pointwise from the primitive cache
//! (planning/grteclyn_echo_alfven_wave_plan.md sec. 2).
AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
electric_field(const GRMHDPrimState &prim, const GRMetricState &metric,
              amrex::Real E_out[3])
{
    // E_m with v lowered by the metric and the flat Levi-Civita symbol. This
    // is valid for diagonal or nearly diagonal metrics; a general metric
    // would need the densitized Levi-Civita tensor.
    const amrex::Real gxx = metric.gxx;
    const amrex::Real gyy = metric.gyy;
    const amrex::Real gzz = metric.gzz;
    const amrex::Real gxy = metric.gxy;
    const amrex::Real gxz = metric.gxz;
    const amrex::Real gyz = metric.gyz;

    const amrex::Real vlow_x = gxx * prim.velx + gxy * prim.vely + gxz * prim.velz;
    const amrex::Real vlow_y = gxy * prim.velx + gyy * prim.vely + gyz * prim.velz;
    const amrex::Real vlow_z = gxz * prim.velx + gyz * prim.vely + gzz * prim.velz;

    E_out[0] = -(vlow_y * prim.Bz - vlow_z * prim.By);
    E_out[1] = -(vlow_z * prim.Bx - vlow_x * prim.Bz);
    E_out[2] = -(vlow_x * prim.By - vlow_y * prim.Bx);
}

//! G_A(x) = alpha*Psi/sqrt(gamma) - beta^j A_j, evaluated pointwise.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE amrex::Real
G_A(amrex::Real alpha, amrex::Real sqrt_gamma, amrex::Real Psi,
   const amrex::Real beta[3], const amrex::Real Avec[3])
{
    amrex::Real beta_dot_A = 0.0;
    for (int j = 0; j < 3; ++j)
    {
        beta_dot_A += beta[j] * Avec[j];
    }
    return alpha * Psi / sqrt_gamma - beta_dot_A;
}

//! F_Psi^j(x) = alpha*sqrt(gamma)*A^j - beta^j*Psi, evaluated pointwise,
//! for a single component j.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE amrex::Real
F_Psi_component(amrex::Real alpha, amrex::Real sqrt_gamma, amrex::Real Psi,
               amrex::Real beta_j, amrex::Real Avec_j)
{
    return alpha * sqrt_gamma * Avec_j - beta_j * Psi;
}

//! Points each stencil must carry (the reach of AFDAO5::afd_deriv_o5), and the
//! index of its centre.
inline constexpr int stencil_size =
    AFDAO5::afd_deriv_reach_lo + AFDAO5::afd_deriv_reach_hi + 1;
inline constexpr int stencil_centre = AFDAO5::afd_deriv_reach_lo;

//! d_t A_m at the current cell. `G_A_stencil` must hold G_A evaluated at
//! offsets -afd_deriv_reach_lo..+afd_deriv_reach_hi along direction m (the
//! same component this RHS is for), centred at `stencil_centre`; `E_m` is
//! this cell's electric-field component along m.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE amrex::Real
dAm_dt(amrex::Real E_m, const amrex::Real G_A_stencil[stencil_size],
      amrex::Real dx)
{
    return -E_m - AFDAO5::afd_deriv_o5(&G_A_stencil[stencil_centre], dx);
}

//! d_t Psi at the current cell: -sum_j d_j F_Psi^j - xi*alpha*Psi.
//! `F_Psi_stencils[j]` must hold F_Psi^j over the same offset range as
//! dAm_dt's stencil, along direction j, for j = 0,1,2
//! (dimension-by-dimension sum, same rule as GRMHDFluxes.hpp).
AMREX_GPU_DEVICE AMREX_FORCE_INLINE amrex::Real
dPsi_dt(const amrex::Real F_Psi_stencils[3][stencil_size], amrex::Real dx,
       amrex::Real xi, amrex::Real alpha, amrex::Real Psi)
{
    amrex::Real div = 0.0;
    for (int j = 0; j < 3; ++j)
    {
        div += AFDAO5::afd_deriv_o5(&F_Psi_stencils[j][stencil_centre], dx);
    }
    return -div - xi * alpha * Psi;
}

} // namespace VectorPotentialRHS

#endif /* VECTORPOTENTIALRHS_HPP_ */

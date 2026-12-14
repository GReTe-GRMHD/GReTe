/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef COMPUTEBFROMA_HPP_
#define COMPUTEBFROMA_HPP_

#include <AMReX_ParmParse.H>
#include "AFDAO5.hpp"
#include <AMReX_BLassert.H>
#include <AMReX_REAL.H>

//! B^i = B^i_background + [ijk] d_j A_k / sqrt(det gamma_ij),
//!
//! computed once per RHS evaluation into the primitive cache
//! (GRHydroPrimVariables.hpp), which con2prim and the fluxes read. [ijk] is
//! the Levi-Civita symbol. The caller supplies `sqrt_det_gamma`; the uniform
//! background is a vector B^i and is added after the division.
//!
//! The kernel is `AFDAO5::afd_deriv_o5` (5th order). `weno_deriv_o5` is only
//! 4th order and would limit the whole evolution to 4th order, since B enters
//! con2prim, the fluxes and the stress-energy tensor
//! (Tests/GRMHD/test_afd_deriv_order.cpp).
namespace ComputeBFromA
{

//! A spatially uniform, time-independent magnetic field added on top of
//! curl(A).
//!
//! On a periodic domain a uniform field cannot be represented by a periodic
//! vector potential. By Stokes' theorem, for any periodic A,
//!
//!     \int B^x dy dz = \oint A . dl = 0,
//!
//! so the net flux through every coordinate plane vanishes. A test with a
//! uniform component, such as the ECHO circularly polarized Alfven wave,
//! carries that part here (Tests/GRMHD/test_bfroma_periodic.cpp).
//!
//! The background is constant, so it does not enter the Jacobian or the
//! induction equation.
struct BackgroundField
{
    amrex::Real Bx{0.0};
    amrex::Real By{0.0};
    amrex::Real Bz{0.0};
};

//! Each stencil must hold A_k evaluated at offsets
//! -AFDAO5::afd_deriv_reach_lo .. +AFDAO5::afd_deriv_reach_hi along
//! direction j, with the centre at index `stencil_centre`, for every (j,k)
//! pair actually needed: B^x needs d_y A_z, d_z A_y; B^y needs d_z A_x,
//! d_x A_z; B^z needs d_x A_y, d_y A_x.
//!
//! Callers must have that many valid ghost cells along each direction.

//! Number of points each stencil must carry, and the index of the centre.
inline constexpr int stencil_size =
    AFDAO5::afd_deriv_reach_lo + AFDAO5::afd_deriv_reach_hi + 1;
inline constexpr int stencil_centre = AFDAO5::afd_deriv_reach_lo;

//! Host-side: `grmhd.curl_centred` (default 1, as RAKI) selects the
//! symmetric centre derivative in curl() below.
inline bool centred_from_params()
{
    bool centred = true;
    amrex::ParmParse pp("grmhd");
    pp.query("curl_centred", centred);
    return centred;
}

AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
curl(const amrex::Real Az_along_y[stencil_size],
    const amrex::Real Ay_along_z[stencil_size],
    const amrex::Real Ax_along_z[stencil_size],
    const amrex::Real Az_along_x[stencil_size],
    const amrex::Real Ay_along_x[stencil_size],
    const amrex::Real Ax_along_y[stencil_size],
    amrex::Real dx, amrex::Real sqrt_det_gamma,
    const BackgroundField &background, amrex::Real B_out[3],
    bool centred = false)
{
#ifdef AMREX_DEBUG
    AMREX_ASSERT(sqrt_det_gamma > amrex::Real(0.0));
#endif
    constexpr int c = stencil_centre;
    // centred: the symmetric AO(5,3) centre derivative (reads +-2), which is
    // what RAKI's curl uses (raki_weno::derivative). afd_deriv_o5 reads
    // q[-5..+4] from left-edge WENO faces only, i.e. it is upwind-biased in
    // +x for every component, which is anti-dissipative for A transported
    // towards -x.
    auto D = [&](const amrex::Real *q)
    {
        return centred ? AFDAO5::weno_deriv_o5(q, dx)
                       : AFDAO5::afd_deriv_o5(q, dx);
    };
    const amrex::Real dAz_dy = D(&Az_along_y[c]);
    const amrex::Real dAy_dz = D(&Ay_along_z[c]);
    const amrex::Real dAx_dz = D(&Ax_along_z[c]);
    const amrex::Real dAz_dx = D(&Az_along_x[c]);
    const amrex::Real dAy_dx = D(&Ay_along_x[c]);
    const amrex::Real dAx_dy = D(&Ax_along_y[c]);

    // [ijk] d_j A_k / sqrt(gamma), then add the uniform background B^i.
    const amrex::Real inv_sqrt_gamma = amrex::Real(1.0) / sqrt_det_gamma;
    B_out[0] = background.Bx + (dAz_dy - dAy_dz) * inv_sqrt_gamma;
    B_out[1] = background.By + (dAx_dz - dAz_dx) * inv_sqrt_gamma;
    B_out[2] = background.Bz + (dAy_dx - dAx_dy) * inv_sqrt_gamma;
}

} // namespace ComputeBFromA

#endif /* COMPUTEBFROMA_HPP_ */

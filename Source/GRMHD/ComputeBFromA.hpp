/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef COMPUTEBFROMA_HPP_
#define COMPUTEBFROMA_HPP_

#include "AFDAO5.hpp"
#include <AMReX_REAL.H>

//! B^i = B^i_background + [ijk] d_j A_k / sqrt(det gamma_ij),
//!
//! computed once per RHS evaluation into the primitive cache
//! (GRHydroPrimVariables.hpp), which con2prim and the fluxes read. [ijk] is
//! the Levi-Civita symbol. The caller supplies `sqrt_det_gamma`; the uniform
//! background is a vector B^i and is added after the division.
//!
//! The kernel is `AFDAO5::afd_deriv_o5`, the flux-difference form, not
//! `weno_deriv_o5`. The latter returns the AO(5,3) centre derivative, whose
//! design order is 4; a 5-point centred stencil admits no 5th-order first
//! derivative. Because B feeds con2prim, the fluxes and the stress-energy
//! tensor alike, that 4th-order B capped the whole evolution at 4th order
//! even though the isolated fluid sweep is 5th, measured end to end, see
//! CHANGES.md and Tests/GRMHD/test_afd_deriv_order.cpp.
//!
//! Using the flat Levi-Civita symbol on components, valid for the
//! diagonal-metric cases this project currently targets (see the same
//! caveat in VectorPotentialRHS.hpp::electric_field); a fully general
//! curved/non-orthogonal-coordinate version needs sqrt(gamma) factors
//! from the densitized Levi-Civita tensor, not included here.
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

AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
curl(const amrex::Real Az_along_y[stencil_size],
    const amrex::Real Ay_along_z[stencil_size],
    const amrex::Real Ax_along_z[stencil_size],
    const amrex::Real Az_along_x[stencil_size],
    const amrex::Real Ay_along_x[stencil_size],
    const amrex::Real Ax_along_y[stencil_size],
    amrex::Real dx, const BackgroundField &background,
    amrex::Real B_out[3])
{
    constexpr int c = stencil_centre;
    const amrex::Real dAz_dy = AFDAO5::afd_deriv_o5(&Az_along_y[c], dx);
    const amrex::Real dAy_dz = AFDAO5::afd_deriv_o5(&Ay_along_z[c], dx);
    const amrex::Real dAx_dz = AFDAO5::afd_deriv_o5(&Ax_along_z[c], dx);
    const amrex::Real dAz_dx = AFDAO5::afd_deriv_o5(&Az_along_x[c], dx);
    const amrex::Real dAy_dx = AFDAO5::afd_deriv_o5(&Ay_along_x[c], dx);
    const amrex::Real dAx_dy = AFDAO5::afd_deriv_o5(&Ax_along_y[c], dx);

    B_out[0] = background.Bx + dAz_dy - dAy_dz;
    B_out[1] = background.By + dAx_dz - dAz_dx;
    B_out[2] = background.Bz + dAy_dx - dAx_dy;
}

} // namespace ComputeBFromA

#endif /* COMPUTEBFROMA_HPP_ */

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
//! Per planning/grete_grmhd_extension_plan.md sec. 6 ("possibly using AFD
//! again"): uses the same AFD AO(5,3) pointwise-derivative kernel
//! (weno_deriv_o5) rather than a plain 2nd-order central difference (as
//! e.g. AsterX's computeBfromA.cxx currently does; see
//! planning/matter_variables.md), so B's accuracy matches the rest of
//! the scheme instead of silently reverting to 2nd order at this one
//! step. As with VectorPotentialRHS.hpp, no Riemann solver is involved;
//! this is a smooth differential identity, not a conservation law.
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

//! `dAk_dxj_stencils[j][k]` must hold A_k evaluated at offsets -2..+2
//! along direction j, for every (j,k) pair actually needed:
//! B^x needs d_y A_z, d_z A_y; B^y needs d_z A_x, d_x A_z;
//! B^z needs d_x A_y, d_y A_x.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
curl(const amrex::Real Az_along_y[5], const amrex::Real Ay_along_z[5],
    const amrex::Real Ax_along_z[5], const amrex::Real Az_along_x[5],
    const amrex::Real Ay_along_x[5], const amrex::Real Ax_along_y[5],
    amrex::Real dx, const BackgroundField &background,
    amrex::Real B_out[3])
{
    const amrex::Real dAz_dy = AFDAO5::weno_deriv_o5(&Az_along_y[2], dx);
    const amrex::Real dAy_dz = AFDAO5::weno_deriv_o5(&Ay_along_z[2], dx);
    const amrex::Real dAx_dz = AFDAO5::weno_deriv_o5(&Ax_along_z[2], dx);
    const amrex::Real dAz_dx = AFDAO5::weno_deriv_o5(&Az_along_x[2], dx);
    const amrex::Real dAy_dx = AFDAO5::weno_deriv_o5(&Ay_along_x[2], dx);
    const amrex::Real dAx_dy = AFDAO5::weno_deriv_o5(&Ax_along_y[2], dx);

    B_out[0] = background.Bx + dAz_dy - dAy_dz;
    B_out[1] = background.By + dAx_dz - dAz_dx;
    B_out[2] = background.Bz + dAy_dx - dAx_dy;
}

} // namespace ComputeBFromA

#endif /* COMPUTEBFROMA_HPP_ */

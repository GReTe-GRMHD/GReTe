/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef GRHYDROD1VARS_HPP_
#define GRHYDROD1VARS_HPP_

#include "CCZ4D1Vars.hpp"
#include "FourthOrderDerivatives.hpp"

//! Deliberately empty beyond CCZ4D1Vars: unlike ScalarFieldD1Vars, this
//! project does not compute the GRMHD matter RHS from finite differences
//! of the conserved variables taken through CCZ4RHSWithMatter's per-cell
//! `add_matter_rhs` hook; that update is instead computed by the
//! dimension-by-dimension AFD sweep in GRMHDFluxes.hpp/VectorPotentialRHS.hpp,
//! scheduled as a separate step (see GRMHD.hpp and
//! planning/grete_grmhd_extension_plan.md sec. 4/8 for why: a Riemann-solver
//! -based conservation law needs neighbouring-cell flux information that a
//! local d1/d2-of-primitives interface cannot supply). What *does* still
//! need CCZ4's own first-derivative machinery is the CCZ4 sector itself
//! (chi, h, K, A, Theta, Gamma, lapse, shift), which CCZ4D1Vars already
//! provides.
class GRHydroD1Vars : public CCZ4D1Vars
{
  public:
    AMREX_GPU_DEVICE
    GRHydroD1Vars(int ix, int iy, int iz,
                 const amrex::Array4<const amrex::Real> &state,
                 const FourthOrderDerivatives &a_deriv)
        : CCZ4D1Vars(ix, iy, iz, state, a_deriv)
    {
    }
};

#endif /* GRHYDROD1VARS_HPP_ */

/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef GRHYDROADVECVARS_HPP_
#define GRHYDROADVECVARS_HPP_

#include "CCZ4AdvecVars.hpp"
#include "FourthOrderDerivatives.hpp"

//! Deliberately empty beyond CCZ4AdvecVars; see GRHydroD1Vars.hpp for
//! why: the GRMHD conserved variables are not advected via CCZ4RHSWithMatter's
//! generic upwind-advection machinery, they get their full RHS (including
//! any advective part) from the AFD sweep in GRMHDFluxes.hpp.
class GRHydroAdvecVars : public CCZ4AdvecVars
{
  public:
    AMREX_GPU_DEVICE
    GRHydroAdvecVars(int ix, int iy, int iz,
                     const amrex::Array4<const amrex::Real> &state,
                     const FourthOrderDerivatives &a_deriv)
        : CCZ4AdvecVars(ix, iy, iz, state, a_deriv)
    {
    }
};

#endif /* GRHYDROADVECVARS_HPP_ */

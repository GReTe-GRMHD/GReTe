/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef GRHYDROD2VARS_HPP_
#define GRHYDROD2VARS_HPP_

#include "CCZ4D2Vars.hpp"
#include "FourthOrderDerivatives.hpp"

//! Deliberately empty beyond CCZ4D2Vars; see GRHydroD1Vars.hpp for why.
class GRHydroD2Vars : public CCZ4D2Vars
{
  public:
    AMREX_GPU_DEVICE
    GRHydroD2Vars(int ix, int iy, int iz,
                 const amrex::Array4<const amrex::Real> &state,
                 const FourthOrderDerivatives &a_deriv)
        : CCZ4D2Vars(ix, iy, iz, state, a_deriv)
    {
    }
};

#endif /* GRHYDROD2VARS_HPP_ */

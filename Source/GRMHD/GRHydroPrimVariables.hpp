/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#ifndef GRHYDROPRIMVARIABLES_HPP_
#define GRHYDROPRIMVARIABLES_HPP_

#include <AMReX_Vector.H>
#include <string>

//! Component indices of the primitive-variable cache. The primitives are
//! recovered from the evolved state by con2prim (GRHydroCon2Prim.hpp) at each
//! RHS evaluation and are not integrated in time, so they live in their own
//! amrex::MultiFab, owned by GRMHDAmrLevel. Names follow GRHydro/HydroBase
//! (planning/matter_variables.md).
enum
{
    p_rho = 0, //!< rest-mass density rho
    p_press,   //!< pressure P
    p_eps,     //!< specific internal energy epsilon
    p_velx,    //!< Eulerian 3-velocity v^i, x-component
    p_vely,
    p_velz,
    p_Bvecx, //!< Eulerian magnetic field B^i, x-component (from curl(Avec),
             //!< see ComputeBFromA.hpp)
    p_Bvecy,
    p_Bvecz,

    NUM_GRMHD_PRIM_VARS
};

namespace GRHydroPrimVariables
{
static const amrex::Vector<std::string> names = {
    "rho",   "press", "eps",   "velx",  "vely",
    "velz",  "Bvecx", "Bvecy", "Bvecz"};
} // namespace GRHydroPrimVariables

#endif /* GRHYDROPRIMVARIABLES_HPP_ */

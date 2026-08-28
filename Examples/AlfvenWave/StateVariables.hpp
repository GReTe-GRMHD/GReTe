/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#ifndef STATEVARIABLES_HPP
#define STATEVARIABLES_HPP

#include "ArrayTools.hpp"
#include "CCZ4StateVariables.hpp"

//! The evolved GRMHD variables, appended after the CCZ4 variables: the
//! conserved fluid variables (dens, scon, tau, GRHydro naming) and the
//! vector/scalar potential (Avec, Psi).
//!
//! The primitives (rho, press, eps, vel, Bvec) are not evolved. They live in
//! their own amrex::MultiFab, recovered by con2prim at each RHS evaluation
//! (see Source/GRMHD/GRHydroPrimVariables.hpp).
enum
{
    c_dens = NUM_CCZ4_VARS, // first GRMHD var, right after all CCZ4 vars
    c_sconx,
    c_scony,
    c_sconz,
    c_tau,
    c_Avecx,
    c_Avecy,
    c_Avecz,
    c_Psi,

    NUM_VARS
};

namespace StateVariables
{
static const amrex::Vector<std::string> additional_names = {
    "dens", "sconx", "scony", "sconz", "tau", "Avecx", "Avecy", "Avecz", "Psi"};

static const amrex::Vector<std::string> names =
    ArrayTools::concatenate(CCZ4StateVariables::names, additional_names);
} // namespace StateVariables

#endif /* STATEVARIABLES_HPP */

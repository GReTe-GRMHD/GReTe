/* GReTe
 * Copyright 2026 GReTe.
 * Please refer to LICENSE in GReTe's root directory.
 */

#ifndef STATEVARIABLES_HPP
#define STATEVARIABLES_HPP

#include "ArrayTools.hpp"
#include "BCParity.hpp"
#include "CCZ4StateVariables.hpp"

//! The evolved (MoL/RK-integrated) GRMHD state, appended after the CCZ4
//! variables -- identical to Examples/OTVortex/StateVariables.hpp /
//! Examples/Balsara/StateVariables.hpp / Examples/AlfvenWave/StateVariables.hpp
//! (see any of those files' header comment for the full rationale): the
//! conserved fluid variables (dens, scon, tau) plus the vector/scalar
//! potential (Avec, Psi) this project evolves instead of GRHydro's own
//! directly evolved densitized B field.
//!
//! The *derived* primitives (rho, press, eps, vel, Bvec) deliberately do
//! *not* appear here -- they live in their own amrex::MultiFab, recovered
//! by con2prim each RHS evaluation. See
//! Source/GRMHD/GRHydroPrimVariables.hpp.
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

static constexpr int NUM_MATTER_VARS = NUM_VARS - NUM_CCZ4_VARS;
static const std::array<BCParity, NUM_MATTER_VARS> additional_parities = {
    BCParity::even,  BCParity::odd_x, BCParity::odd_y,
    BCParity::odd_z, BCParity::even,  BCParity::odd_x,
    BCParity::odd_y, BCParity::odd_z, BCParity::even};
static const std::array<BCParity, NUM_VARS> parities = ArrayTools::concatenate(
    CCZ4StateVariables::parities, additional_parities);

static const std::array<amrex::Real, NUM_MATTER_VARS>
    additional_asymptotic_values{};
static const std::array<amrex::Real, NUM_VARS> asymptotic_values =
    ArrayTools::concatenate(CCZ4StateVariables::asymptotic_values,
                            additional_asymptotic_values);
} // namespace StateVariables

#endif /* STATEVARIABLES_HPP */

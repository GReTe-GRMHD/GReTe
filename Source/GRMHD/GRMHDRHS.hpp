/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef GRMHDRHS_HPP_
#define GRMHDRHS_HPP_

#include "GRHydroCon2Prim.hpp"
#include <AMReX_MultiFab.H>

//! Fixed component layout `metric_mf`/`curv_mf` are expected to hold
//! (physical, non-conformal ADM quantities, which the caller extracts from
//! the CCZ4 conformal state at each RHS evaluation).
enum
{
    gm_alpha = 0,
    gm_betax,
    gm_betay,
    gm_betaz,
    gm_gxx,
    gm_gxy,
    gm_gxz,
    gm_gyy,
    gm_gyz,
    gm_gzz,
    NUM_GRMHD_METRIC_COMPS
};
enum
{
    gk_Kxx = 0,
    gk_Kxy,
    gk_Kxz,
    gk_Kyy,
    gk_Kyz,
    gk_Kzz,
    NUM_GRMHD_CURV_COMPS
};

//! Top-level driver tying together con2prim (GRHydroCon2Prim), curl(A)
//! (ComputeBFromA.hpp), the dimension-by-dimension AFD+HLLE fluid sweep
//! (GRMHDFluxes.hpp) plus geometric sources (GRMHDSources.hpp), and the
//! vector/scalar-potential RHS (VectorPotentialRHS.hpp). Called directly
//! from AlfvenWaveLevel::specificEvalRHS, *alongside* (not through)
//! CCZ4RHSWithMatter; see GRMHD.hpp for why.
//!
//! Passes, in order:
//!   1. B = curl(Avec) (ComputeBFromA.hpp) into `prim_mf`, then ghost fill;
//!   2. con2prim (GRHydroCon2Prim) into `prim_mf`;
//!   3. fluid sweep and geometric sources (GRMHDSources.hpp), added to
//!      dens/scon/tau in `rhs_mf`;
//!   4. vector/scalar-potential RHS, added to Avec/Psi in `rhs_mf`.
//!
//! `prim_mf` is the derived-primitives cache (GRHydroPrimVariables.hpp),
//! owned by the caller (see AlfvenWaveLevel.hpp), not part of the
//! MoL-integrated state, per planning/grete_grmhd_extension_plan.md
//! sec. 3.
void GRMHD_ComputeRHS(const amrex::MultiFab &state_mf,
                      amrex::MultiFab &prim_mf, amrex::MultiFab &rhs_mf,
                      const amrex::MultiFab &metric_mf,
                      const amrex::MultiFab &curv_mf,
                      const GRHydroCon2Prim &con2prim, amrex::Real dx,
                      amrex::Real xi_damping);

#endif /* GRMHDRHS_HPP_ */

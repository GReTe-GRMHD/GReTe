/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef GRMHDRHS_HPP_
#define GRMHDRHS_HPP_

#include "ComputeBFromA.hpp"
#include "GRHydroCon2Prim.hpp"
#include <AMReX_Geometry.H>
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
//! from AlfvenWaveLevel::specific_eval_rhs, *alongside* (not through)
//! CCZ4RHSWithMatter; see GRMHD.hpp for why.
//!
//! Passes, in order:
//!   1. B = curl(Avec) (ComputeBFromA.hpp) into `prim_mf`, then ghost fill;
//!   2. con2prim (GRHydroCon2Prim) into `prim_mf`;
//!   3. fluid sweep and geometric sources (GRMHDSources.hpp), added to
//!      dens/scon/tau in `rhs_mf`;
//!   4. vector/scalar-potential RHS, added to Avec/Psi in `rhs_mf`.
//!
//! `prim_mf` is the derived-primitives cache (GRHydroPrimVariables.hpp). It
//! is owned by the caller and is not part of the evolved state.
//!
//! `use_soton_afd` selects the fluid sweep: `true` for `SotonAFDFluid`,
//! `false` for the legacy `GRMHDSweepDirection` (GRMHDFluxes.hpp). The
//! parameter `grmhd.use_soton_afd` can also turn the AFD sweep on. It needs
//! 5 state ghost cells (`evolution.num_ghosts`) and 4 on the primitive and
//! metric caches, and aborts otherwise.
void GRMHD_ComputeRHS(const amrex::MultiFab &state_mf,
                      amrex::MultiFab &prim_mf, amrex::MultiFab &rhs_mf,
                      const amrex::MultiFab &metric_mf,
                      const amrex::MultiFab &curv_mf,
                      const amrex::Geometry &geom,
                      const GRHydroCon2Prim &con2prim, amrex::Real dx,
                      amrex::Real xi_damping,
                      amrex::Real adiabatic_gamma,
                      bool use_soton_afd = false);

//! `GRMHD_ComputeRHS`'s passes 1+1b+2 (curl(Avec) -> B, then con2prim),
//! factored out so a caller can re-derive `prim_mf` from `state_mf` alone,
//! with no dependence on whatever `prim_mf` previously held, outside
//! a full RHS evaluation. Needed by GRMHDAmrLevel::specific_post_regrid:
//! after a regrid, `state_mf` (the conserved state) is freshly
//! FillPatch'd/FillCoarsePatch'd by the framework, but `prim_mf` is not;
//! it is reallocated with whatever memory the arena recycles (see
//! planning/grete_dens_tagger_plan.md's regrid-seed investigation), and
//! con2prim's Newton seed AND its B-field input both come from `prim_mf`
//! directly. Calling this once after a regrid, before anything reads
//! `prim_mf`, replaces that recycled memory with a real recovery from
//! the current conserved state.
void GRMHD_RecoverPrimitives(const amrex::MultiFab &state_mf,
                             amrex::MultiFab &prim_mf,
                             const amrex::MultiFab &metric_mf,
                             const amrex::Geometry &geom,
                             const GRHydroCon2Prim &con2prim, amrex::Real dx,
                             bool use_soton_afd = false);

//! The uniform background magnetic field, read once from the parameter file
//! entry `grmhd.B_background` (three reals, default 0 0 0).  Added to
//! curl(Avec) wherever B is reconstructed; see
//! ComputeBFromA::BackgroundField for why a uniform field cannot be carried
//! by a periodic vector potential.  Exposed so that initial-data code
//! reconstructing B for its own cross-checks uses the same value as the RHS.
ComputeBFromA::BackgroundField GRMHD_BackgroundField();

//! Running totals of the AFD eq. (14) correction drops (LU rejected,
//! non-finite G) accumulated over every `GRMHD_ComputeRHS` call so far.
//! Reported because each drop lowers the local order of the scheme.
void GRMHD_AFDDropTotals(unsigned long long &lu_drops,
                         unsigned long long &nonfinite_drops);

#endif /* GRMHDRHS_HPP_ */

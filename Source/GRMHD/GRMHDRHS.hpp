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

//! Computes the GRMHD right-hand side. Called from each example's
//! specific_eval_rhs, next to CCZ4RHSWithMatter: the fluid sweep needs
//! neighbouring cells, which a per-cell matter hook cannot give.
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

//! Recovers `prim_mf` from `state_mf` alone (curl(Avec) and con2prim),
//! outside a full RHS evaluation. GRMHDAmrLevel::specific_post_regrid needs
//! this: after a regrid `state_mf` is filled by the framework, but `prim_mf`
//! is reallocated and holds arbitrary memory, which con2prim would otherwise
//! read as its initial guess and its magnetic field.
//!
//! Points con2prim resets to the atmosphere (see GRHydroCon2Prim::recover)
//! are counted and reported in one line per call. If `cons_reset_mf` is
//! given, the atmosphere's dens/scon/tau are also written into it at the
//! reset points of the valid boxes (it must share `state_mf`'s BoxArray
//! and component layout); GRMHDAmrLevel::specific_advance uses this to
//! put the reset into the evolved state.
void GRMHD_RecoverPrimitives(const amrex::MultiFab &state_mf,
                             amrex::MultiFab &prim_mf,
                             const amrex::MultiFab &metric_mf,
                             const amrex::Geometry &geom,
                             const GRHydroCon2Prim &con2prim, amrex::Real dx,
                             bool use_soton_afd = false,
                             amrex::MultiFab *cons_reset_mf = nullptr);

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

//! The full (forward-Euler) step of the level about to be advanced, for the
//! density positivity limiter (`grmhd.use_density_pplim`, GRMHDPPLim.hpp),
//! whose bound q = 2 * ndim * dt / dx needs it inside the RHS. Set by
//! GRMHDAmrLevel::advance before each level's RK step.
void GRMHD_SetPPLimTimestep(amrex::Real dt);

#endif /* GRMHDRHS_HPP_ */

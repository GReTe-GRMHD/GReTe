/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef GRHYDROCON2PRIM_HPP_
#define GRHYDROCON2PRIM_HPP_

#include "GRMHDExternal.hpp"

//! Conservative <-> primitive recovery via the RePrimAnd library, used as
//! the *primary* (not alternate/disabled) con2prim path for this project,
//! per planning/grete_grmhd_extension_plan.md sec. 7. Follows the calling
//! pattern documented in planning/asterx_reprimand_con2prim.md (based on
//! AsterX's `con2prim_rpa.cxx`), but wraps RePrimAnd's own C++ types
//! (`EOS_Toolkit::{prim_vars_mhd,cons_vars_mhd,con2prim_mhd,atmosphere,
//! sm_metric3}`, from `reprimand/con2prim_imhd.h`) behind the plain
//! GRMHDPrimState/GRMHDConsState/GRMetricState structs from
//! GRMHDExternal.hpp, so nothing else in this project needs to include
//! RePrimAnd's headers directly.
//!
//! The recovery object (`EOS_Toolkit::con2prim_mhd`) is constructed once,
//! from the run's EOS/atmosphere parameters, and reused across grid
//! points and timesteps, unlike `con2prim_rpa.cxx`, which (re)builds the
//! EOS/atmosphere/recovery object inside the per-level loop every call;
//! this project keeps one `GRHydroCon2Prim` instance per Level instead
//! (see AlfvenWaveLevel.hpp).
//!
//! Implementation (GRHydroCon2Prim.cpp) is a normal (non-GPU) host-side
//! translation unit, since RePrimAnd's public API (as used by AsterX) is
//! not annotated for device execution, con2prim is therefore run as a
//! host-side pass over the grid, not inside the same amrex::ParallelFor
//! kernels as the reconstruction/flux sweep. See
//! planning/grete_grmhd_extension_plan.md sec. 7/10 for this being an
//! open point (RePrimAnd's GPU-readiness was not established anywhere in
//! this planning directory).
class GRHydroCon2Prim
{
  public:
    struct Params
    {
        amrex::Real gamma_ideal = 4.0 / 3.0; //!< ideal-gas adiabatic index
        amrex::Real rho_atmo    = 1e-10;     //!< atmosphere rest-mass density
        amrex::Real rho_strict  = 1e-5; //!< RePrimAnd's `rho_strict` (density
                                        //!< above which corrections are
                                        //!< forbidden; see con2prim_imhd.h)
        amrex::Real z_lim       = 1e2;  //!< speed limit in terms of z = W*v
        amrex::Real b_lim       = 1e2;  //!< magnetization limit
        amrex::Real acc         = 1e-8; //!< required accuracy
        int max_iter            = 100;
    };

    explicit GRHydroCon2Prim(const Params &params);
    ~GRHydroCon2Prim();

    GRHydroCon2Prim(const GRHydroCon2Prim &)            = delete;
    GRHydroCon2Prim &operator=(const GRHydroCon2Prim &) = delete;

    //! Recovers primitives from (dens, scon, tau, Bcons). `Bcons` is the
    //! densitized field sqrt(gamma)*B^i, obtained from curl(Avec),
    //! see ComputeBFromA.hpp, since this project does not evolve Bcons
    //! directly. `prim_seed` is used as the Newton-iteration initial
    //! guess (typically the previous timestep's/substep's primitives at
    //! the same point).
    //!
    //! If RePrimAnd fails at a point with finite input and
    //! dens / sqrt(gamma) < rho_strict, the point is reset to the
    //! artificial atmosphere (rho_atmo, v = 0, B unchanged), `*atmo_reset`
    //! is set and the call returns true. Otherwise returns false on
    //! failure (primitives NaN), RePrimAnd's `report::failed()`.
    //!
    //! `cons_out`, if given, receives the conserved state matching
    //! `prim_out`: the input, RePrimAnd's corrected state, or the
    //! atmosphere's after a reset.
    [[nodiscard]] bool recover(const GRMHDConsState &cons,
                               const amrex::Real Bcons[3],
                               const GRMetricState &metric,
                               const GRMHDPrimState &prim_seed,
                               GRMHDPrimState &prim_out,
                               GRMHDConsState *cons_out = nullptr,
                               bool *atmo_reset = nullptr) const;

    //! The inverse map, for initial data and for re-deriving (dens, scon,
    //! tau) after `recover` has adjusted the primitives (e.g. atmosphere
    //! reset). `Bcons_out` receives sqrt(gamma)*B^i (from `prim.Bx..z`).
    void to_conserved(const GRMHDPrimState &prim, const GRMetricState &metric,
                      GRMHDConsState &cons_out, amrex::Real Bcons_out[3]) const;

  private:
    struct Impl; //!< hides RePrimAnd's types from this header
    Impl *m_impl;
};

#endif /* GRHYDROCON2PRIM_HPP_ */

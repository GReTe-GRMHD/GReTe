/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef GRHYDROCON2PRIM_HPP_
#define GRHYDROCON2PRIM_HPP_

#include "Con2PrimDispatch.hpp"
#include "GRMHDExternal.hpp"

//! Conservative <-> primitive recovery for an ideal-gas (Gamma-law) EOS.
//! The recovery is Noble et al. (2006) (Con2PrimNoble.hpp) with GReTe's
//! speed limit and atmosphere fallback (Con2PrimDispatch.hpp); the inverse
//! map is PrimToCons::to_conserved. This class is a thin host-side wrapper
//! holding the user-facing parameters. Device kernels (GRMHDRHS.cpp's
//! con2prim pass) take engine_params() once on the host and call
//! Con2PrimDispatch::recover_with_fallback per cell.
class GRHydroCon2Prim
{
  public:
    struct Params
    {
        amrex::Real gamma_ideal = 4.0 / 3.0; //!< ideal-gas adiabatic index
        amrex::Real rho_atmo    = 1e-10;     //!< atmosphere rest-mass density
        amrex::Real rho_strict  = 1e-5; //!< below this density a failure is
                                        //!< reset to the atmosphere; above
                                        //!< it the run stops
        amrex::Real z_lim       = 1e2;  //!< speed limit in terms of z = W*v
    };

    explicit GRHydroCon2Prim(const Params &params);

    //! Recovers primitives from (dens, scon, tau, Bcons). `Bcons` is the
    //! densitized field sqrt(gamma)*B^i, from curl(Avec)
    //! (ComputeBFromA.hpp). `prim_seed` (the previous primitives) is the initial
    //! guess. Returns false only for a genuine, unrecoverable failure at a
    //! dense point (or non-finite input). A failure at a low-density point
    //! (dens / sqrt(gamma) < rho_strict) is reset to the atmosphere and
    //! counts as success, with `*atmo_reset` set. `cons_out`, if given,
    //! receives the conserved state matching `prim_out`.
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

    //! The plain-data `Con2PrimDispatch::Params`, so a device kernel can
    //! fetch it once on the host and capture it by value into an
    //! `amrex::ParallelFor` lambda.
    [[nodiscard]] Con2PrimDispatch::Params engine_params() const;

  private:
    Params m_params;
};

#endif /* GRHYDROCON2PRIM_HPP_ */

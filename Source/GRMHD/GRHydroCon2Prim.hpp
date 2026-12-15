/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef GRHYDROCON2PRIM_HPP_
#define GRHYDROCON2PRIM_HPP_

#include "Con2PrimDispatch.hpp"
#include "Con2PrimIdealGas.hpp"
#include "GRMHDExternal.hpp"

//! Conservative <-> primitive recovery, in-house (Con2PrimIdealGas.hpp),
//! replacing the RePrimAnd-backed implementation this class used to
//! wrap; see planning/grete_reprimand_replacement_plan.md for the full
//! rationale and derivation. The public interface below is unchanged
//! from the RePrimAnd-backed version, so every caller (GRMHDRHS.cpp,
//! every Examples/*/GNUmakefile build, Tests/GRMHD/test_con2prim_roundtrip.cpp)
//! needed zero source changes for this swap.
//!
//! Unlike the RePrimAnd-backed version, the actual recovery/inverse-map
//! functions (`Con2PrimIdealGas::recover`/`to_conserved`) are plain,
//! stateless, `AMREX_GPU_HOST_DEVICE` free functions operating on POD
//! structs; no heap-allocated EOS/atmosphere object is needed (unlike
//! RePrimAnd's type-erased `eos_thermal`, which is why the old `Impl`
//! was heap-allocated). This class is now a thin host-side convenience
//! wrapper around those free functions, for call sites (this project's
//! `Tests/GRMHD/` harness in particular) that want the class-based
//! interface; device kernels (e.g. a future `amrex::ParallelFor`-based
//! rewrite of GRMHDRHS.cpp's con2prim pass) can call
//! `Con2PrimIdealGas::recover` directly instead; see the plan doc
//! sec. 6.
class GRHydroCon2Prim
{
  public:
    struct Params
    {
        amrex::Real gamma_ideal = 4.0 / 3.0; //!< ideal-gas adiabatic index
        amrex::Real rho_atmo    = 1e-10;     //!< atmosphere rest-mass density
        amrex::Real rho_strict  = 1e-5; //!< density above which range/speed
                                        //!< violations are hard failures
                                        //!< rather than silently clamped
        amrex::Real z_lim       = 1e2;  //!< speed limit in terms of z = W*v
        amrex::Real b_lim       = 1e2;  //!< magnetization limit
        amrex::Real acc         = 1e-8; //!< required accuracy
        int max_iter            = 100;
        //! con2prim method (`grmhd.con2prim_method`, see
        //! Con2PrimMethodParam.hpp). max_iter and acc apply to kastaun
        //! only; noble keeps GRHydro's own constants (Con2PrimNoble.hpp).
        Con2PrimMethod method = Con2PrimMethod::Kastaun;
    };

    explicit GRHydroCon2Prim(const Params &params);

    //! Recovers primitives from (dens, scon, tau, Bcons). `Bcons` is the
    //! densitized field sqrt(gamma)*B^i, obtained from curl(Avec),
    //! see ComputeBFromA.hpp, since this project does not evolve Bcons
    //! directly. Returns false (and sets the point to the artificial
    //! atmosphere) only for a genuine, unrecoverable failure, an
    //! atmosphere reset itself counts as success, matching RePrimAnd's
    //! own `report::failed()` convention (see Con2PrimIdealGas.hpp).
    //! `prim_seed` (the previous primitives) is the initial guess for the
    //! noble method; kastaun's bracketed root-find does not use it.
    //!
    //! A genuine failure at a low-density point (dens / sqrt(gamma) <
    //! rho_strict, finite input) is reset to the atmosphere instead and
    //! counts as success, with `*atmo_reset` set; see
    //! Con2PrimIdealGas::recover_with_fallback. `cons_out`, if given,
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

    //! Exposes the plain-data `Con2PrimDispatch::Params` this object
    //! wraps (method + both methods' parameters), so a device kernel
    //! (e.g. GRMHDRHS.cpp's con2prim pass) can fetch it ONCE on the host
    //! and capture it by value into an `amrex::ParallelFor` lambda,
    //! calling `Con2PrimDispatch::recover_with_fallback` directly per
    //! cell instead of going through this class's (host-only) `recover()`.
    [[nodiscard]] Con2PrimDispatch::Params engine_params() const;

  private:
    Params m_params;
};

#endif /* GRHYDROCON2PRIM_HPP_ */

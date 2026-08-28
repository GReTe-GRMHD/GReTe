/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef GRMHD_HPP_
#define GRMHD_HPP_

#include "CCZ4Geometry.hpp"
#include "GRHydroAdvecVars.hpp"
#include "GRHydroD1Vars.hpp"
#include "GRHydroD2Vars.hpp"
#include "GRHydroVars.hpp"
#include "GRMHDExternal.hpp"
#include "Tensor.hpp"

//! The `matter_t` for ideal GRMHD, satisfying the interface
//! CCZ4RHSWithMatter<matter_t> requires (see ScalarField.hpp for the
//! reference pattern, and planning/grete_grmhd_extension_plan.md sec. 8).
//!
//! Unlike ScalarField, this class's `add_matter_rhs` is *not* where the
//! GRMHD conserved variables actually get their evolution: that update
//! (dens/scon/tau via AFD+HLLE, Avec/Psi via AFD-as-derivative-operator)
//! needs neighbouring-cell information a local per-cell hook cannot
//! supply, and is instead computed by a separate scheduled step
//! (GRMHDRHS.cpp, called directly from AlfvenWaveLevel::specificEvalRHS,
//! *alongside*, not through, CCZ4RHSWithMatter). `add_matter_rhs` is
//! therefore a deliberate no-op here; `compute_emtensor` is still the
//! genuine integration point, since CCZ4's own metric RHS terms need it
//! regardless of how the matter sector itself is evolved. See
//! planning/grete_grmhd_extension_plan.md sec. 4/8 for the full
//! rationale (this mismatch between CCZ4RHSWithMatter's assumed matter
//! shape and a Riemann-solver-based conservation law was flagged there,
//! not resolved by construction).
class GRMHD
{
  public:
    GRMHD() = default;

    using Vars      = GRHydroVars;
    using D1Vars    = GRHydroD1Vars;
    using D2Vars    = GRHydroD2Vars;
    using AdvecVars = GRHydroAdvecVars;

    //! Delegates directly to the externally-supplied stress-energy
    //! tensor code (GRMHDExternal.hpp); see GRMHD.impl.hpp.
    [[nodiscard]]
    AMREX_GPU_DEVICE emtensor_t
    compute_emtensor(const Vars &vars, const D1Vars &d1,
                     const Tensor<2, amrex::Real> &h_UU,
                     const Tensor<3, amrex::Real> &chris_ULL) const;

    //! Deliberate no-op; see class comment above.
    AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
    add_matter_rhs(const amrex::CellData<amrex::Real> &rhs, const Vars &vars,
                   const D1Vars &d1, const D2Vars &d2,
                   const AdvecVars &advec) const;
};

#include "GRMHD.impl.hpp"

#endif /* GRMHD_HPP_ */

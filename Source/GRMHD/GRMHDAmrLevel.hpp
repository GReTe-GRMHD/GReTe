/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#ifndef GRMHDAMRLEVEL_HPP_
#define GRMHDAMRLEVEL_HPP_

#include "GRAmrLevel.hpp"
#include "GRHydroCon2Prim.hpp"
#include <memory>

//! Base class of every GReTe example's Level class. It holds the auxiliary
//! multifabs (primitives, ADM metric, extrinsic curvature) and rebuilds them
//! after a regrid or restart. The examples add initData(),
//! specific_eval_rhs(), tag_cells(), and so on.
class GRMHDAmrLevel : public GRAmrLevel
{
  public:
    using GRAmrLevel::GRAmrLevel;

    //! Registers the same state descriptor GRAmrLevel::state_variable_set_up()
    //! does (all BCs, ghost width, etc., calls it first, unchanged),
    //! then overrides the regrid/ghost-fill interpolater for just the
    //! matter-sector component range [NUM_CCZ4_VARS, NUM_VARS) from
    //! GRTeclyn's project-wide default (`cell_quartic_interp`, a plain
    //! 4th-order fit with no conservation or limiting) to
    //! `cell_cons_interp` (conservative, limited, 2nd order).
    //!
    //! Why: an A/B test on the KelvinHelmholtz example (see
    //! planning/grete_dens_tagger_plan.md) showed quartic
    //! coarse-to-fine prolongation of the conserved fluid state
    //! (dens/scon/tau) overshoots at the steep KH shear layer, exactly
    //! where DensTagger refines, producing values outside con2prim's
    //! recoverable region and causing ~172,000 con2prim failures over 3
    //! steps. Swapping to a conservative, limited interpolater for just
    //! that component range dropped that to zero, with CCZ4's geometry
    //! sector (chi, h_ij, K, A_ij, lapse, shift, Theta, Gamma) left on
    //! quartic, since it benefits from the higher-order smoothness and
    //! isn't the source of the problem.
    //!
    //! This hides the static GRAmrLevel function of the same name, so an
    //! example's variableSetUp() calls this version.
    static void state_variable_set_up();

    //! Recovers `m_prim_mf` from the regridded state (see
    //! GRMHD_RecoverPrimitives). A derived class overriding this must call
    //! it first.
    void specific_post_regrid(int a_lbase, int a_new_finest) override;

    //! Runs after each level step: re-recovers the primitives from the
    //! new state and writes the atmosphere into the conserved variables
    //! wherever con2prim had to reset a low-density point (see
    //! GRHydroCon2Prim::recover). Without the write-back the unphysical
    //! state stays in the evolved variables and keeps growing. A derived
    //! class that needs its own post-advance work should call this too.
    void specific_advance() override;

    //! GRAmrLevel::advance with a selectable Runge-Kutta order,
    //! `grmhd.rk_order` = 4 (default, classical RK4, GRAmrLevel's own
    //! choice, used unchanged) or 3 (AMReX's SSPRK3). Also hands the level's
    //! dt to the RHS for the density positivity limiter, which requires
    //! rk_order = 3: its bound holds per forward-Euler step, and only an
    //! SSP integrator is a convex combination of those.
    amrex::Real advance(amrex::Real time, amrex::Real dt, int iteration,
                        int ncycle) override;

  protected:
    std::unique_ptr<amrex::MultiFab> m_prim_mf;
    std::unique_ptr<amrex::MultiFab> m_metric_mf;
    std::unique_ptr<amrex::MultiFab> m_curv_mf;
    std::unique_ptr<GRHydroCon2Prim> m_con2prim;

    //! Allocates m_prim_mf/m_metric_mf/m_curv_mf to match state_new's
    //! BoxArray (no-op if they already do), and m_con2prim once. Called at
    //! the top of initData() and specific_eval_rhs().
    void ensure_aux_multifabs();

    //! Extracts the physical ADM lapse/shift/gamma_ij/K_ij from the CCZ4
    //! conformal state into m_metric_mf/m_curv_mf (component layout in
    //! GRMHDRHS.hpp). Called once per RHS evaluation.
    void extract_adm_metric(const amrex::MultiFab &state_mf);
};

#endif /* GRMHDAMRLEVEL_HPP_ */

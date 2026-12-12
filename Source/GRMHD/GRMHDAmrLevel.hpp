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

    //! Calls GRAmrLevel::state_variable_set_up(), then gives every
    //! component the interpolater `grmhd_state_interp`
    //! (GRMHDStateInterp.hpp): `cell_quartic_interp` for the CCZ4 variables
    //! and `cell_cons_interp` (conservative, limited, 2nd order) for the
    //! matter variables, selectable with grmhd.matter_interp.
    //!
    //! Quartic prolongation of dens/scon/tau overshoots at steep gradients
    //! and produces states con2prim cannot recover.
    //!
    //! This hides the static GRAmrLevel function of the same name, so an
    //! example's variableSetUp() calls this version.
    static void state_variable_set_up();

    //! Recovers `m_prim_mf` from the regridded state (see
    //! GRMHD_RecoverPrimitives). A derived class overriding this must call
    //! it first.
    void specific_post_regrid(int a_lbase, int a_new_finest) override;

    //! A checkpoint holds only the conserved state: rebuild the
    //! auxiliary MultiFabs and recover the primitives, as after a regrid.
    //! A derived class overriding this must call it first.
    void specific_post_restart() override;

    //! Runs after each level step: recovers the primitives from the new
    //! state and writes the atmosphere into the conserved variables where
    //! con2prim reset a low-density point (see GRHydroCon2Prim::recover).
    //! A derived class overriding this should call it too.
    void specific_advance() override;

    //! GRAmrLevel::post_timestep with one change: covered coarse cells of
    //! the matter variables are restored from the fine level by a volume
    //! average, which is conservative and creates no new extrema. CCZ4 keeps
    //! GRTeclyn's 4th-order operator.
    //! grmhd.matter_restrict = average (default) | fourth (= GRTeclyn).
    void post_timestep(int iteration) override;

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

    //! (Re)allocate the auxiliary MultiFabs and fill m_prim_mf by con2prim
    //! from a ghost-filled copy of state_new (post-regrid, post-restart).
    void recover_primitives_from_state();
};

#endif /* GRMHDAMRLEVEL_HPP_ */

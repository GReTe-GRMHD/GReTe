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

    //! Re-derives `m_prim_mf` from the just-regridded `state_new` right
    //! after a regrid, instead of leaving it to whatever
    //! `ensure_aux_multifabs()`'s reallocation finds lying in memory;
    //! see GRMHDRHS.hpp's GRMHD_RecoverPrimitives for the full story.
    //! A derived class that needs its own post-regrid work should call
    //! `GRMHDAmrLevel::specific_post_regrid(a_lbase, a_new_finest)`
    //! first, then add to it; this is deliberately left virtual
    //! (not final) for that.
    void specific_post_regrid(int a_lbase, int a_new_finest) override;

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

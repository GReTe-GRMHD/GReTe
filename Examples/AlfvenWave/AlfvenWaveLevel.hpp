/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#ifndef ALFVENWAVELEVEL_HPP_
#define ALFVENWAVELEVEL_HPP_

#include "DefaultLevelFactory.hpp"
#include "GRAMRLevel.hpp"
#include "GRHydroCon2Prim.hpp"
#include "GRHydroPrimVariables.hpp"
#include "GRMHDRHS.hpp"
#include <memory>

//! GRAMRLevel for the CP Alfven-wave GRMHD test
//! (planning/grteclyn_echo_alfven_wave_plan.md), wiring together
//! Source/GRMHD's pieces. See that file's Level-class pattern discussion
//! and planning/grete_grmhd_extension_plan.md sec. 3/9.
class AlfvenWaveLevel : public GRAMRLevel
{
    friend class DefaultLevelFactory<AlfvenWaveLevel>;
    using GRAMRLevel::GRAMRLevel;

  public:
    static void variableSetUp();

    void initData() override;

    void specificEvalRHS(amrex::MultiFab &a_soln, amrex::MultiFab &a_rhs,
                         const double a_time) override;

    void tag_cells(amrex::TagBoxArray &tags,
                   amrex::Real a_regrid_threshold) override;

  private:
    //! Derived-primitives cache; see
    //! planning/grete_grmhd_extension_plan.md sec. 3 and
    //! Source/GRMHD/GRHydroPrimVariables.hpp. Lazily (re)allocated to
    //! match the state MultiFab's BoxArray/DistributionMapping, since
    //! GRAMRLevel's constructor (inherited via `using GRAMRLevel::
    //! GRAMRLevel;` above) does not give this class a hook to allocate it
    //! up front the way GRTeclyn's own state descriptor machinery does
    //! for the MoL-integrated `NUM_VARS` array.
    void ensure_aux_multifabs();

    std::unique_ptr<amrex::MultiFab> m_prim_mf;
    std::unique_ptr<amrex::MultiFab> m_metric_mf;
    std::unique_ptr<amrex::MultiFab> m_curv_mf;
    std::unique_ptr<GRHydroCon2Prim> m_con2prim;

    //! Extracts physical (non-conformal) ADM lapse/shift/gamma_ij/K_ij
    //! from the CCZ4 conformal state into m_metric_mf/m_curv_mf (see
    //! Source/GRMHD/GRMHDRHS.hpp's component-layout enums). Needed once
    //! per specificEvalRHS call, since GRMHDRHS.cpp works with physical
    //! ADM quantities directly rather than CCZ4's own conformal
    //! decomposition.
    void extract_adm_metric(const amrex::MultiFab &state_mf);
};

#endif /* ALFVENWAVELEVEL_HPP_ */

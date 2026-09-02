/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#ifndef ALFVENWAVELEVEL_HPP_
#define ALFVENWAVELEVEL_HPP_

#include "DefaultLevelBld.hpp"
#include "GRMHDAmrLevel.hpp"

//! GRAmrLevel for the CP Alfven-wave GRMHD test
//! (planning/grteclyn_echo_alfven_wave_plan.md), wiring together
//! Source/GRMHD's pieces. See planning/grete_grmhd_extension_plan.md
//! sec. 3/9.
class AlfvenWaveLevel : public GRMHDAmrLevel
{
    friend class DefaultLevelBld<AlfvenWaveLevel>;
    using GRMHDAmrLevel::GRMHDAmrLevel;

  public:
    static void variableSetUp();

    void initData() override;

    void specific_eval_rhs(amrex::MultiFab &a_soln, amrex::MultiFab &a_rhs,
                         const double a_time) override;

    void tag_cells(amrex::TagBoxArray &tags,
                   amrex::Real a_regrid_threshold) override;
};

#endif /* ALFVENWAVELEVEL_HPP_ */

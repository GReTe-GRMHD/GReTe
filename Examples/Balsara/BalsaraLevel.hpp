/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#ifndef BALSARALEVEL_HPP_
#define BALSARALEVEL_HPP_

#include "DefaultLevelBld.hpp"
#include "GRMHDAmrLevel.hpp"

//! GRAmrLevel for the Balsara relativistic-MHD shock-tube tests,
//! wiring together Source/GRMHD's pieces exactly as
//! Examples/AlfvenWave/AlfvenWaveLevel.hpp does; the only difference
//! between the two Level classes is which initial-data functor
//! initData() constructs.
class BalsaraLevel : public GRMHDAmrLevel
{
    friend class DefaultLevelBld<BalsaraLevel>;
    using GRMHDAmrLevel::GRMHDAmrLevel;

  public:
    static void variableSetUp();

    void initData() override;

    void specific_eval_rhs(amrex::MultiFab &a_soln, amrex::MultiFab &a_rhs,
                         const double a_time) override;

    void tag_cells(amrex::TagBoxArray &tags,
                   amrex::Real a_regrid_threshold) override;
};

#endif /* BALSARALEVEL_HPP_ */

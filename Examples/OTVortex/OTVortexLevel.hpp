/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#ifndef OTVORTEXLEVEL_HPP_
#define OTVORTEXLEVEL_HPP_

#include "DefaultLevelBld.hpp"
#include "GRMHDAmrLevel.hpp"

//! GRAmrLevel for the special-relativistic Orszag-Tang vortex (see
//! OTVortexInitialData.hpp), wiring together Source/GRMHD's pieces
//! exactly as Examples/Balsara/BalsaraLevel.hpp /
//! Examples/AlfvenWave/AlfvenWaveLevel.hpp do; the only difference
//! between the three Level classes is which initial-data functor
//! initData() constructs.
class OTVortexLevel : public GRMHDAmrLevel
{
    friend class DefaultLevelBld<OTVortexLevel>;
    using GRMHDAmrLevel::GRMHDAmrLevel;

  public:
    static void variableSetUp();

    void initData() override;

    void specific_eval_rhs(amrex::MultiFab &a_soln, amrex::MultiFab &a_rhs,
                         const double a_time) override;

    void tag_cells(amrex::TagBoxArray &tags,
                   amrex::Real a_regrid_threshold) override;
};

#endif /* OTVORTEXLEVEL_HPP_ */

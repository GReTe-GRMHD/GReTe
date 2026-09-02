/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#ifndef TOVLEVEL_HPP_
#define TOVLEVEL_HPP_

#include "DefaultLevelBld.hpp"
#include "GRMHDAmrLevel.hpp"

//! GRAmrLevel for a single static TOV neutron star (see
//! TOVInitialData.hpp / TOVSolver.hpp), wiring together Source/GRMHD's
//! pieces exactly as Examples/Balsara/BalsaraLevel.hpp /
//! Examples/AlfvenWave/AlfvenWaveLevel.hpp do. The only structural
//! difference is initData(): the TOV initial-data functor is host-only
//! (its interpolation tables are std::vector, like the LORENE bridge in
//! Examples/BNS), so it is called from a plain nested loop rather than
//! amrex::ParallelFor.
class TOVLevel : public GRMHDAmrLevel
{
    friend class DefaultLevelBld<TOVLevel>;
    using GRMHDAmrLevel::GRMHDAmrLevel;

  public:
    static void variableSetUp();

    void initData() override;

    void specific_eval_rhs(amrex::MultiFab &a_soln, amrex::MultiFab &a_rhs,
                         const double a_time) override;

    void tag_cells(amrex::TagBoxArray &tags,
                   amrex::Real a_regrid_threshold) override;
};

#endif /* TOVLEVEL_HPP_ */

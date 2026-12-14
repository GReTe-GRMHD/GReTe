/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#ifndef BNSLEVEL_HPP_
#define BNSLEVEL_HPP_

#include "BNSInitialData.hpp"
#include "DefaultLevelBld.hpp"
#include "GRMHDAmrLevel.hpp"
#include "NSTracker.hpp"

#include <ostream>
#include <string>

//! GRAmrLevel for a binary neutron star with LORENE Meudon Bin_NS
//! initial data and a fully dynamical (CCZ4-evolved) spacetime; see
//! BNSInitialData.hpp / LoreneBinNSReader.hpp,
//! wiring together Source/GRMHD's pieces exactly as
//! Examples/Balsara/BalsaraLevel.hpp /
//! Examples/AlfvenWave/AlfvenWaveLevel.hpp do. The only structural
//! difference is initData(): the LORENE bridge is host-only (its
//! interpolation tables are std::vector), so the fill is driven from
//! plain nested loops rather than amrex::ParallelFor.
class BNSLevel : public GRMHDAmrLevel
{
    friend class DefaultLevelBld<BNSLevel>;
    using GRMHDAmrLevel::GRMHDAmrLevel;

  public:
    static void variableSetUp();

    void initData() override;

    void specific_eval_rhs(amrex::MultiFab &a_soln, amrex::MultiFab &a_rhs,
                         const double a_time) override;

    void tag_cells(amrex::TagBoxArray &tags,
                   amrex::Real a_regrid_threshold) override;

    //! On level 0 (i.e. once per coarse step, after every finer level has
    //! caught up and before the next regrid): measure the global density
    //! maximum and update the star tracker; see NSTracker.hpp.
    void specific_post_timestep() override;

    //! Save/restore the star tracker's state with the checkpoint.
    void specific_post_checkpoint(const std::string &a_dir,
                                  std::ostream &a_os) override;
    void specific_post_restart() override;

  private:
    //! One tracker for the whole hierarchy (every level's tag_cells()
    //! reads the same star positions), configured from the `nstracker.*`
    //! parameters on first use.
    static NSTracker &ns_tracker();
};

#endif /* BNSLEVEL_HPP_ */

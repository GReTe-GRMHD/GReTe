/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#ifndef TOVLEVEL_HPP_
#define TOVLEVEL_HPP_

#include "DefaultLevelFactory.hpp"
#include "GRAMRLevel.hpp"
#include "GRHydroCon2Prim.hpp"
#include "GRHydroPrimVariables.hpp"
#include "GRMHDRHS.hpp"
#include <memory>

//! GRAMRLevel for a single static TOV neutron star (see
//! TOVInitialData.hpp / TOVSolver.hpp), wiring together Source/GRMHD's
//! pieces exactly as Examples/Balsara/BalsaraLevel.hpp /
//! Examples/AlfvenWave/AlfvenWaveLevel.hpp do. The only structural
//! difference is initData(): the TOV initial-data functor is host-only
//! (its interpolation tables are std::vector, like the LORENE bridge in
//! Examples/BNS), so it is called from a plain nested loop rather than
//! amrex::ParallelFor.
class TOVLevel : public GRAMRLevel
{
    friend class DefaultLevelFactory<TOVLevel>;
    using GRAMRLevel::GRAMRLevel;

  public:
    static void variableSetUp();

    void initData() override;

    void specificEvalRHS(amrex::MultiFab &a_soln, amrex::MultiFab &a_rhs,
                         const double a_time) override;

    void tag_cells(amrex::TagBoxArray &tags,
                   amrex::Real a_regrid_threshold) override;

  private:
    void ensure_aux_multifabs();

    std::unique_ptr<amrex::MultiFab> m_prim_mf;
    std::unique_ptr<amrex::MultiFab> m_metric_mf;
    std::unique_ptr<amrex::MultiFab> m_curv_mf;
    std::unique_ptr<GRHydroCon2Prim> m_con2prim;

    //! Extracts physical (non-conformal) ADM lapse/shift/gamma_ij/K_ij
    //! from the CCZ4 conformal state, identical to
    //! AlfvenWaveLevel::extract_adm_metric.
    void extract_adm_metric(const amrex::MultiFab &state_mf);
};

#endif /* TOVLEVEL_HPP_ */

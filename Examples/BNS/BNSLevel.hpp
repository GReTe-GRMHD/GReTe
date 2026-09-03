/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#ifndef BNSLEVEL_HPP_
#define BNSLEVEL_HPP_

#include "BNSInitialData.hpp"
#include "DefaultLevelFactory.hpp"
#include "GRAMRLevel.hpp"
#include "GRHydroCon2Prim.hpp"
#include "GRHydroPrimVariables.hpp"
#include "GRMHDRHS.hpp"
#include <memory>

//! GRAMRLevel for a binary neutron star with LORENE Meudon Bin_NS
//! initial data and a fully dynamical (CCZ4-evolved) spacetime; see
//! BNSInitialData.hpp / LoreneBinNSReader.hpp,
//! wiring together Source/GRMHD's pieces exactly as
//! Examples/Balsara/BalsaraLevel.hpp /
//! Examples/AlfvenWave/AlfvenWaveLevel.hpp do. The only structural
//! difference is initData(): the LORENE bridge is host-only (its
//! interpolation tables are std::vector), so the fill is driven from
//! plain nested loops rather than amrex::ParallelFor.
class BNSLevel : public GRAMRLevel
{
    friend class DefaultLevelFactory<BNSLevel>;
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

#endif /* BNSLEVEL_HPP_ */

/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#ifndef BALSARALEVEL_HPP_
#define BALSARALEVEL_HPP_

#include "DefaultLevelBld.hpp"
#include "GRAmrLevel.hpp"
#include "GRHydroCon2Prim.hpp"
#include "GRHydroPrimVariables.hpp"
#include "GRMHDRHS.hpp"
#include <memory>

//! GRAmrLevel for the Balsara relativistic-MHD shock-tube tests,
//! wiring together Source/GRMHD's pieces exactly as
//! Examples/AlfvenWave/AlfvenWaveLevel.hpp does; the only difference
//! between the two Level classes is which initial-data functor
//! initData() constructs.
class BalsaraLevel : public GRAmrLevel
{
    friend class DefaultLevelBld<BalsaraLevel>;
    using GRAmrLevel::GRAmrLevel;

  public:
    static void variableSetUp();

    void initData() override;

    void specific_eval_rhs(amrex::MultiFab &a_soln, amrex::MultiFab &a_rhs,
                         const double a_time) override;

    void tag_cells(amrex::TagBoxArray &tags,
                   amrex::Real a_regrid_threshold) override;

  private:
    //! Derived-primitives cache; see AlfvenWaveLevel.hpp's identical
    //! member for the full rationale (Source/GRMHD/GRHydroPrimVariables.hpp).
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

#endif /* BALSARALEVEL_HPP_ */

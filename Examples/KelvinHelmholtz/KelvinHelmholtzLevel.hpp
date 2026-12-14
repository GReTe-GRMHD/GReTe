/* GReTe
 * Copyright 2026 GReTe.
 * Please refer to LICENSE in GReTe's root directory.
 */

#ifndef KELVINHELMHOLTZLEVEL_HPP_
#define KELVINHELMHOLTZLEVEL_HPP_

#include "DefaultLevelBld.hpp"
#include "GRMHDAmrLevel.hpp"

//! GRAmrLevel for the magnetized Kelvin-Helmholtz instability test (see
//! KelvinHelmholtzInitialData.hpp), wiring together Source/GRMHD's
//! pieces exactly as Examples/AlfvenWave/AlfvenWaveLevel.hpp does -- the
//! only difference between the Level classes is which initial-data
//! functor initData() constructs. Uses the real GRAmrLevel/DefaultLevelBld
//! API (snake_case hooks), not the GRAmrLevel/DefaultLevelBld API that
//! some other Examples/ subdirectories reference but that does not exist
//! anywhere in GRTeclyn/GReTe yet.
//!
//! The aux-multifab bookkeeping (m_prim_mf/m_metric_mf/m_curv_mf/
//! m_con2prim, ensure_aux_multifabs(), extract_adm_metric()) lives in
//! GRMHDAmrLevel.
class KelvinHelmholtzLevel : public GRMHDAmrLevel
{
    friend class DefaultLevelBld<KelvinHelmholtzLevel>;
    using GRMHDAmrLevel::GRMHDAmrLevel;

  public:
    static void variableSetUp();

    void initData() override;

    void specific_eval_rhs(amrex::MultiFab &a_soln, amrex::MultiFab &a_rhs,
                         const double a_time) override;

    //! Fills 2 ghost cells of c_dens before tag_cells() runs -- DensTagger's
    //! 4th-order d2_scalar needs the stencil, same as BinaryBHLevel's
    //! pre_tag_cells() does for c_chi/ChiTagger (see
    //! planning/grete_dens_tagger_plan.md).
    void pre_tag_cells() override;

    void tag_cells(amrex::TagBoxArray &tags,
                   amrex::Real a_regrid_threshold) override;
};

#endif /* KELVINHELMHOLTZLEVEL_HPP_ */

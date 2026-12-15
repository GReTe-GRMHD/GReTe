/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#include "GRMHDAmrLevel.hpp"

#include "Con2PrimMethodParam.hpp"
#include "GRMHDRHS.hpp"
#include "GRMHDStateInterp.hpp"
#include "SimulationParameters.hpp"
#include "StateTypes.hpp"
#include "StateVariables.hpp"
#include <AMReX_Interpolater.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_ParmParse.H>
#include <AMReX_StateDescriptor.H>

#include <string>

using namespace amrex;

void GRMHDAmrLevel::state_variable_set_up()
{
    // BCs, ghost width and names as in GRTeclyn.
    GRAmrLevel::state_variable_set_up();

    // One interpolater object for all components; see GRMHDStateInterp.hpp.
    //
    // grmhd.matter_interp = cons (default) | quartic | pc
    //   quartic reproduces plain GRTeclyn.
    std::string matter = "cons";
    {
        ParmParse pp("grmhd");
        pp.query("matter_interp", matter);
    }
    GRMHDStateInterp::MatterInterp mi{};
    if (matter == "cons" || matter == "conservative")
        mi = GRMHDStateInterp::MatterInterp::conservative;
    else if (matter == "quartic")
        mi = GRMHDStateInterp::MatterInterp::quartic;
    else if (matter == "pc")
        mi = GRMHDStateInterp::MatterInterp::pc;
    else
        amrex::Abort("grmhd.matter_interp must be cons, quartic or pc");
    grmhd_state_interp.define(NUM_CCZ4_VARS, NUM_VARS, mi);
    amrex::Print() << "GRMHDAmrLevel: CCZ4 sector [0," << NUM_CCZ4_VARS
                   << ") quartic, matter sector [" << NUM_CCZ4_VARS << ","
                   << NUM_VARS << ") " << matter << " interpolation\n";

    // desc_lst is a static protected member of amrex::AmrLevel.
    // StateDescriptor::setComponent() is a plain per-component overwrite.
    const StateDescriptor &desc = desc_lst[state_index];
    for (int icomp = 0; icomp < NUM_VARS; ++icomp)
    {
        desc_lst.setComponent(state_index, icomp, desc.name(icomp),
                              desc.getBC(icomp), desc.bndryFill(icomp),
                              &grmhd_state_interp);
    }
}

void GRMHDAmrLevel::ensure_aux_multifabs()
{
    MultiFab &state_new = get_new_data(state_index);
    const BoxArray &ba  = state_new.boxArray();
    const DistributionMapping &dm = state_new.DistributionMap();
    const int nghost = state_new.nGrow();

    if (!m_prim_mf || m_prim_mf->boxArray() != ba)
    {
        m_prim_mf = std::make_unique<MultiFab>(ba, dm, NUM_GRMHD_PRIM_VARS,
                                               nghost);
        // Zero: con2prim reads the previous primitives as its initial guess,
        // and rho = 0 makes it use its fallback guess.
        m_prim_mf->setVal(0.0);
        m_metric_mf =
            std::make_unique<MultiFab>(ba, dm, NUM_GRMHD_METRIC_COMPS, nghost);
        m_curv_mf =
            std::make_unique<MultiFab>(ba, dm, NUM_GRMHD_CURV_COMPS, nghost);
    }
    if (!m_con2prim)
    {
        GRHydroCon2Prim::Params c2p_params =
            SimulationParameters::con2prim_params();
        read_con2prim_method(c2p_params);
        m_con2prim = std::make_unique<GRHydroCon2Prim>(c2p_params);
    }
}

void GRMHDAmrLevel::extract_adm_metric(const amrex::MultiFab &state_mf)
{
    for (MFIter mfi(state_mf); mfi.isValid(); ++mfi)
    {
        const Box &bx                   = mfi.growntilebox(m_prim_mf->nGrow());
        const Array4<const Real> &state = state_mf.const_array(mfi);
        const Array4<Real> &metric_arr  = m_metric_mf->array(mfi);
        const Array4<Real> &curv_arr    = m_curv_mf->array(mfi);

        ParallelFor(
            bx, [=] AMREX_GPU_DEVICE(int ix, int iy, int iz) noexcept
            {
                const Real chi = state(ix, iy, iz, c_chi);
                const Real K   = state(ix, iy, iz, c_K);

                metric_arr(ix, iy, iz, gm_alpha) = state(ix, iy, iz, c_lapse);
                metric_arr(ix, iy, iz, gm_betax) = state(ix, iy, iz, c_shift1);
                metric_arr(ix, iy, iz, gm_betay) = state(ix, iy, iz, c_shift2);
                metric_arr(ix, iy, iz, gm_betaz) = state(ix, iy, iz, c_shift3);
                metric_arr(ix, iy, iz, gm_gxx)   = state(ix, iy, iz, c_h11) / chi;
                metric_arr(ix, iy, iz, gm_gxy)   = state(ix, iy, iz, c_h12) / chi;
                metric_arr(ix, iy, iz, gm_gxz)   = state(ix, iy, iz, c_h13) / chi;
                metric_arr(ix, iy, iz, gm_gyy)   = state(ix, iy, iz, c_h22) / chi;
                metric_arr(ix, iy, iz, gm_gyz)   = state(ix, iy, iz, c_h23) / chi;
                metric_arr(ix, iy, iz, gm_gzz)   = state(ix, iy, iz, c_h33) / chi;

                curv_arr(ix, iy, iz, gk_Kxx) =
                    (state(ix, iy, iz, c_A11) + (K / 3.0) * state(ix, iy, iz, c_h11)) /
                    chi;
                curv_arr(ix, iy, iz, gk_Kxy) =
                    (state(ix, iy, iz, c_A12) + (K / 3.0) * state(ix, iy, iz, c_h12)) /
                    chi;
                curv_arr(ix, iy, iz, gk_Kxz) =
                    (state(ix, iy, iz, c_A13) + (K / 3.0) * state(ix, iy, iz, c_h13)) /
                    chi;
                curv_arr(ix, iy, iz, gk_Kyy) =
                    (state(ix, iy, iz, c_A22) + (K / 3.0) * state(ix, iy, iz, c_h22)) /
                    chi;
                curv_arr(ix, iy, iz, gk_Kyz) =
                    (state(ix, iy, iz, c_A23) + (K / 3.0) * state(ix, iy, iz, c_h23)) /
                    chi;
                curv_arr(ix, iy, iz, gk_Kzz) =
                    (state(ix, iy, iz, c_A33) + (K / 3.0) * state(ix, iy, iz, c_h33)) /
                    chi;
            });
    }
}

void GRMHDAmrLevel::specific_post_regrid(int /*a_lbase*/, int /*a_new_finest*/)
{
    // The regrid fills state_new only. m_prim_mf is reallocated with
    // arbitrary memory, which con2prim would read as its initial guess and
    // its magnetic field, so recover the primitives first.
    recover_primitives_from_state();
}

void GRMHDAmrLevel::specific_post_restart()
{
    // A checkpoint stores only the conserved state. AMReX calls
    // post_restart() after all levels have been read, so the FillPatch below
    // can use the coarser levels.
    recover_primitives_from_state();
}

void GRMHDAmrLevel::recover_primitives_from_state()
{
    ensure_aux_multifabs();
    m_prim_mf->setVal(0.0);

    MultiFab &state_new = get_new_data(state_index);
    // state_new's ghosts are not filled (regrid/restart only set the valid
    // cells), yet GRMHD_RecoverPrimitives runs con2prim over the ghost
    // region too (zero metric -> invalid input). Recover from a
    // FillPatch'd copy instead.
    MultiFab state_filled(state_new.boxArray(), state_new.DistributionMap(),
                          state_new.nComp(), state_new.nGrow());
    FillPatch(*this, state_filled, state_filled.nGrow(),
              get_state_data(state_index).curTime(), state_index, 0,
              state_new.nComp());
    extract_adm_metric(state_filled);

    const Real dx = Geom().CellSize(0);
    GRMHD_RecoverPrimitives(state_filled, *m_prim_mf, *m_metric_mf, Geom(),
                            *m_con2prim, dx);
}

void GRMHDAmrLevel::post_timestep(int /*iteration*/)
{
    BL_PROFILE("GRMHDAmrLevel::post_timestep()");
    static const bool matter_average = []
    {
        std::string mode = "average";
        ParmParse pp("grmhd");
        pp.query("matter_restrict", mode);
        if (mode != "average" && mode != "fourth")
            amrex::Abort("grmhd.matter_restrict must be average or fourth");
        amrex::Print() << "GRMHDAmrLevel: matter fine->coarse restriction: "
                       << mode << "\n";
        return mode == "average";
    }();

    const int lev = Level();
    if (lev < parent->finestLevel())
    {
        auto &fine_level      = parent->getLevel(lev + 1);
        MultiFab &state_fine   = fine_level.get_new_data(state_index);
        MultiFab &state_coarse = get_new_data(state_index);
        const Real t           = get_state_data(state_index).curTime();

        const IntVect ratio = parent->refRatio(lev);
        AMREX_ASSERT(ratio == 2 || ratio == 4);
        if (ratio == 2)
        {
            // one ghost cell for the high-order interpolation below
            FillPatch(fine_level, state_fine, 1, t, state_index, 0,
                      state_fine.nComp());
        }

        const int ncomp_4th = matter_average ? NUM_CCZ4_VARS : NUM_VARS;
        FourthOrderInterpFromFineToCoarse(state_coarse, 0, ncomp_4th,
                                          state_fine, ratio);
        if (matter_average)
        {
            amrex::average_down(state_fine, state_coarse, NUM_CCZ4_VARS,
                                NUM_VARS - NUM_CCZ4_VARS, ratio);
        }
    }

    if (nan_check)
    {
        MultiFab &state_new = get_new_data(state_index);
        if (state_new.contains_nan(0, state_new.nComp(), IntVect(0), true))
        {
            amrex::Abort("NaN in GRMHDAmrLevel::post_timestep");
        }
    }

    specific_post_timestep();
}

void GRMHDAmrLevel::specific_advance()
{
    ensure_aux_multifabs();

    MultiFab &state_new = get_new_data(state_index);
    // con2prim also runs over the ghost region, so it needs filled ghosts
    // (see specific_post_regrid).
    MultiFab state_filled(state_new.boxArray(), state_new.DistributionMap(),
                          state_new.nComp(), state_new.nGrow());
    FillPatch(*this, state_filled, state_filled.nGrow(),
              get_state_data(state_index).curTime(), state_index, 0,
              state_new.nComp());
    extract_adm_metric(state_filled);

    const Real dx = Geom().CellSize(0);
    GRMHD_RecoverPrimitives(state_filled, *m_prim_mf, *m_metric_mf, Geom(),
                            *m_con2prim, dx, /*use_soton_afd=*/false,
                            &state_new);
}

namespace
{
//! `grmhd.rk_order`, validated once.
int grmhd_rk_order()
{
    static const int order = []
    {
        int rk_order     = 4;
        bool use_pplim   = false;
        amrex::ParmParse pp("grmhd");
        pp.query("rk_order", rk_order);
        pp.query("use_density_pplim", use_pplim);
        if (rk_order != 3 && rk_order != 4)
            amrex::Abort("grmhd.rk_order must be 3 (SSPRK3) or 4 (RK4)");
        if (use_pplim && rk_order != 3)
            amrex::Abort("grmhd.use_density_pplim requires grmhd.rk_order = "
                         "3: the limiter's bound holds per forward-Euler "
                         "step, which only an SSP integrator preserves");
        return rk_order;
    }();
    return order;
}
} // namespace

Real GRMHDAmrLevel::advance(Real time, Real dt, int iteration, int ncycle)
{
    GRMHD_SetPPLimTimestep(dt);

    const int rk_order = grmhd_rk_order();
    if (rk_order == 4)
        return GRAmrLevel::advance(time, dt, iteration, ncycle);

    // GRAmrLevel::advance (GRTeclyn), with the RK order as the only change.
    BL_PROFILE("GRMHDAmrLevel::advance()");
    if (get_gr_amr_ptr()->Verbose() > 0)
    {
        Real seconds_per_hour = 3600.;
        Real evolution_speed =
            (time - get_gr_amr_ptr()->get_restart_time()) * seconds_per_hour /
            get_gr_amr_ptr()->get_walltime_since_start();
        Print() << "[Level " << Level() << " step "
                << parent->levelSteps(Level()) + 1
                << "] average evolution speed = " << evolution_speed
                << " code units/h\n";
    }

    for (int k = 0; k < NUM_STATE_TYPE; k++)
    {
        state[k].allocOldData();
        state[k].swapTimeLevels(dt);
    }

    AmrLevel::RK(
        rk_order, state_index, time, dt, iteration, ncycle,
        [&](int /*stage*/, MultiFab &rhs, const MultiFab &soln, Real t,
            Real /*dtsub*/)
        {
            // NOLINTNEXTLINE(cppcoreguidelines-pro-type-const-cast)
            specific_eval_rhs(const_cast<MultiFab &>(soln), rhs, t);
            m_boundaries.apply_sommerfeld_boundaries(rhs, soln);
        },
        [&](int /*stage*/, MultiFab &soln) { specific_update_ode(soln); });

    specific_advance();

    return dt;
}

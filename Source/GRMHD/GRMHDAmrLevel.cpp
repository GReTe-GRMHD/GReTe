/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#include "GRMHDAmrLevel.hpp"

#include "GRMHDRHS.hpp"
#include "SimulationParameters.hpp"
#include "StateTypes.hpp"
#include "StateVariables.hpp"
#include <AMReX_Interpolater.H>
#include <AMReX_StateDescriptor.H>

using namespace amrex;

void GRMHDAmrLevel::state_variable_set_up()
{
    // Unchanged: BCs, ghost width, names, and the project-wide default
    // interpolater (cell_quartic_interp) for every component; see
    // this function's declaration in GRMHDAmrLevel.hpp for why the rest
    // of this function then overrides part of that.
    GRAmrLevel::state_variable_set_up();

    // desc_lst is a *static* protected member of amrex::AmrLevel (see
    // AMReX_AmrLevel.H), inherited all the way down to here, GRAmrLevel
    // already writes to it directly the same way, no GRTeclyn changes
    // needed for this to work.
    const StateDescriptor &desc = desc_lst[state_index];

    // Re-register the matter-sector component range with the same
    // name/BC/boundary-fill GRAmrLevel::state_variable_set_up() just set
    // (read back via the accessors below), but with an explicit
    // interpolater override. StateDescriptor::setComponent() is a plain
    // per-component overwrite (see AMReX_StateDescriptor.cpp), safe to
    // call again for components already configured by the line above.
    for (int icomp = NUM_CCZ4_VARS; icomp < NUM_VARS; ++icomp)
    {
        desc_lst.setComponent(state_index, icomp, desc.name(icomp),
                              desc.getBC(icomp), desc.bndryFill(icomp),
                              &cell_cons_interp);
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
        m_metric_mf =
            std::make_unique<MultiFab>(ba, dm, NUM_GRMHD_METRIC_COMPS, nghost);
        m_curv_mf =
            std::make_unique<MultiFab>(ba, dm, NUM_GRMHD_CURV_COMPS, nghost);
    }
    if (!m_con2prim)
    {
        m_con2prim =
            std::make_unique<GRHydroCon2Prim>(SimulationParameters::con2prim_params());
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
    // After a regrid, state_new has just been FillPatch'd/
    // FillCoarsePatch'd by the framework (GRAmrLevel::init), so it's a
    // valid conserved state. m_prim_mf has not been touched by any of
    // that, ensure_aux_multifabs() below will reallocate it (since its
    // BoxArray no longer matches) with whatever memory the arena
    // recycles, not zeroed or interpolated from anything. That memory
    // then gets used directly as con2prim's Newton seed AND as the
    // source of the B field it treats as physical input (see
    // GRMHDRHS.hpp's GRMHD_RecoverPrimitives), so a stale/garbage value
    // there is not just a bad guess; it can make the recovery problem
    // itself ill-posed. Zero it and recover for real before anything
    // else gets a chance to read it.
    ensure_aux_multifabs();
    m_prim_mf->setVal(0.0);

    MultiFab &state_new = get_new_data(state_index);
    // The regrid only fills state_new's valid cells; its ghosts are left
    // uninitialised, yet GRMHD_RecoverPrimitives runs con2prim over the
    // ghost region too (zero metric -> RePrimAnd throws). Recover from a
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

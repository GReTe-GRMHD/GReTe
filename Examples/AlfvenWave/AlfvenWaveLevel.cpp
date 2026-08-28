/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#include "AlfvenWaveLevel.hpp"
#include "AlfvenWaveInitialData.hpp"
#include "CCZ4RHSWithMatter.hpp"
#include "ComputeBFromA.hpp"
#include "FixedGridsTaggingCriterion.hpp"
#include "GRMHD.hpp"
#include "StateVariables.hpp"
#include <AMReX_ParallelFor.H>
#include <AMReX_ParmParse.H>

using namespace amrex;

void AlfvenWaveLevel::variableSetUp() { stateVariableSetUp(); }

void AlfvenWaveLevel::ensure_aux_multifabs()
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
            std::make_unique<GRHydroCon2Prim>(simParams().con2prim_params);
    }
}

void AlfvenWaveLevel::extract_adm_metric(const amrex::MultiFab &state_mf)
{
    // Converts CCZ4's conformal decomposition (chi, h_ij, K, A_ij) into
    // the physical ADM quantities Source/GRMHD/GRMHDRHS.hpp works with
    // directly: gamma_ij = h_ij/chi, K_ij = (A_ij + (1/3) K h_ij)/chi
    // (standard CCZ4/BSSN reconstruction). Lapse/shift are not
    // conformally rescaled and are copied through unchanged.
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

void AlfvenWaveLevel::initData()
{
    BL_PROFILE("AlfvenWaveLevel::initData");

    ensure_aux_multifabs();

    MultiFab &state_new = get_new_data(state_index);
    state_new.setVal(0.0);
    m_prim_mf->setVal(0.0);

    const Real dx = Geom().CellSize(0);
    const AlfvenWaveInitialData initial_data(simParams().initial_params, dx);

    static_assert(std::is_trivially_copyable_v<AlfvenWaveInitialData>,
                 "AlfvenWaveInitialData needs to be device copyable");

    for (MFIter mfi(state_new); mfi.isValid(); ++mfi)
    {
        const Box &bx                  = mfi.growntilebox(state_new.nGrow());
        const Array4<Real> &state_arr  = state_new.array(mfi);
        const Array4<Real> &prim_arr   = m_prim_mf->array(mfi);

        ParallelFor(bx,
                   [=] AMREX_GPU_DEVICE(int ix, int iy, int iz) noexcept
                   { initial_data(ix, iy, iz, state_arr, prim_arr); });
    }
    Gpu::streamSynchronize();

    // curl(Avec) -> prim_mf's Bvec (should already match the analytic
    // Bvec AlfvenWaveInitialData also wrote directly; not cross-checked
    // here; see the note in GRMHDRHS.cpp's own curl pass).
    for (MFIter mfi(state_new); mfi.isValid(); ++mfi)
    {
        const Box &bx                 = mfi.growntilebox(2);
        const Array4<const Real> &state = state_new.const_array(mfi);
        const Array4<Real> &prim      = m_prim_mf->array(mfi);
        ParallelFor(bx,
                   [=] AMREX_GPU_DEVICE(int ix, int iy, int iz) noexcept
                   {
                       Real Az_along_y[5];
                       Real Ay_along_z[5];
                       Real Ax_along_z[5];
                       Real Az_along_x[5];
                       Real Ay_along_x[5];
                       Real Ax_along_y[5];
                       for (int o = -2; o <= 2; ++o)
                       {
                           Az_along_y[o + 2] = state(ix, iy + o, iz, c_Avecz);
                           Ay_along_z[o + 2] = state(ix, iy, iz + o, c_Avecy);
                           Ax_along_z[o + 2] = state(ix, iy, iz + o, c_Avecx);
                           Az_along_x[o + 2] = state(ix + o, iy, iz, c_Avecz);
                           Ay_along_x[o + 2] = state(ix + o, iy, iz, c_Avecy);
                           Ax_along_y[o + 2] = state(ix, iy + o, iz, c_Avecx);
                       }
                       Real B_out[3];
                       ComputeBFromA::curl(Az_along_y, Ay_along_z, Ax_along_z,
                                          Az_along_x, Ay_along_x, Ax_along_y,
                                          dx, B_out);
                       prim(ix, iy, iz, p_Bvecx) = B_out[0];
                       prim(ix, iy, iz, p_Bvecy) = B_out[1];
                       prim(ix, iy, iz, p_Bvecz) = B_out[2];
                   });
    }
    Gpu::streamSynchronize();

    // Host-side prim2con: fill dens/scon/tau from the primitives just
    // set (RePrimAnd's prim2con is not GPU-annotated; see
    // Source/GRMHD/GRHydroCon2Prim.hpp).
    extract_adm_metric(state_new);
    for (MFIter mfi(state_new); mfi.isValid(); ++mfi)
    {
        const Box &bx                 = mfi.tilebox();
        const Array4<Real> &state_arr = state_new.array(mfi);
        const Array4<const Real> &prim = m_prim_mf->const_array(mfi);
        const Array4<const Real> &metric_arr = m_metric_mf->const_array(mfi);

        const auto lo = bx.smallEnd();
        const auto hi = bx.bigEnd();
        for (int iz = lo.z; iz <= hi.z; ++iz)
        {
            for (int iy = lo.y; iy <= hi.y; ++iy)
            {
                for (int ix = lo.x; ix <= hi.x; ++ix)
                {
                    GRMHDPrimState p{};
                    p.rho   = prim(ix, iy, iz, p_rho);
                    p.press = prim(ix, iy, iz, p_press);
                    p.eps   = prim(ix, iy, iz, p_eps);
                    p.velx  = prim(ix, iy, iz, p_velx);
                    p.vely  = prim(ix, iy, iz, p_vely);
                    p.velz  = prim(ix, iy, iz, p_velz);
                    p.Bx    = prim(ix, iy, iz, p_Bvecx);
                    p.By    = prim(ix, iy, iz, p_Bvecy);
                    p.Bz    = prim(ix, iy, iz, p_Bvecz);

                    GRMetricState g{};
                    g.alpha = metric_arr(ix, iy, iz, gm_alpha);
                    g.betax = metric_arr(ix, iy, iz, gm_betax);
                    g.betay = metric_arr(ix, iy, iz, gm_betay);
                    g.betaz = metric_arr(ix, iy, iz, gm_betaz);
                    g.gxx   = metric_arr(ix, iy, iz, gm_gxx);
                    g.gxy   = metric_arr(ix, iy, iz, gm_gxy);
                    g.gxz   = metric_arr(ix, iy, iz, gm_gxz);
                    g.gyy   = metric_arr(ix, iy, iz, gm_gyy);
                    g.gyz   = metric_arr(ix, iy, iz, gm_gyz);
                    g.gzz   = metric_arr(ix, iy, iz, gm_gzz);

                    GRMHDConsState cons{};
                    Real Bcons[3];
                    m_con2prim->to_conserved(p, g, cons, Bcons);

                    state_arr(ix, iy, iz, c_dens)  = cons.dens;
                    state_arr(ix, iy, iz, c_sconx) = cons.sconx;
                    state_arr(ix, iy, iz, c_scony) = cons.scony;
                    state_arr(ix, iy, iz, c_sconz) = cons.sconz;
                    state_arr(ix, iy, iz, c_tau)   = cons.tau;
                }
            }
        }
    }
}

void AlfvenWaveLevel::specificEvalRHS(amrex::MultiFab &a_soln,
                                      amrex::MultiFab &a_rhs,
                                      const double /*a_time*/)
{
    BL_PROFILE("AlfvenWaveLevel::specificEvalRHS");

    ensure_aux_multifabs();
    extract_adm_metric(a_soln);

    // --- CCZ4 sector RHS (chi, h_ij, K, A_ij, Theta, Gamma, lapse,
    // shift), via the generic CCZ4RHSWithMatter<GRMHD> machinery;
    // this also calls GRMHD::compute_emtensor internally (the genuine
    // matter/CCZ4 coupling point) but its add_matter_rhs is a
    // documented no-op (see Source/GRMHD/GRMHD.hpp). ---
    const Real dx = Geom().CellSize(0);
    CCZ4RHSWithMatter<GRMHD> ccz4_matter(GRMHD{}, simParams().ccz4_params, dx,
                                        simParams().sigma,
                                        simParams().formulation,
                                        /*G_Newton=*/1.0);

    const auto &soln_arrays = a_soln.const_arrays();
    const auto &rhs_arrays  = a_rhs.arrays();
    ParallelFor(a_soln,
               [=] AMREX_GPU_DEVICE(int box_no, int ix, int iy, int iz) noexcept
               {
                   ccz4_matter(ix, iy, iz, rhs_arrays[box_no],
                              soln_arrays[box_no]);
               });
    Gpu::streamSynchronize();

    // --- GRMHD sector RHS: dens/scon/tau (AFD+HLLE+sources) and
    // Avec/Psi (AFD-as-derivative-operator), overwriting whatever
    // CCZ4RHSWithMatter's (no-op) add_matter_rhs left in those
    // components. ---
    GRMHD_ComputeRHS(a_soln, *m_prim_mf, a_rhs, *m_metric_mf, *m_curv_mf,
                     *m_con2prim, dx, simParams().xi_damping);
}

void AlfvenWaveLevel::tag_cells(amrex::TagBoxArray &tags,
                                amrex::Real /*a_regrid_threshold*/)
{
    // Fixed grids are sufficient for this test (uniform periodic
    // domain, per planning/grteclyn_echo_alfven_wave_plan.md sec. 5);
    // no refinement is used.
    amrex::ignore_unused(tags);
}

/* GReTe
 * Copyright 2026 GReTe.
 * Please refer to LICENSE in GReTe's root directory.
 */

#include "KelvinHelmholtzLevel.hpp"
#include "CCZ4Geometry.hpp"
#include "CCZ4RHS.hpp"
#include "CCZ4Vars.hpp"
#include "ComputeBFromA.hpp"
#include "DensTagger.hpp"
#include "GRMHDExternal.hpp"
#include "IntegratedMovingPunctureGauge.hpp"
#include "KelvinHelmholtzInitialData.hpp"
#include "SimulationParameters.hpp"
#include "StateTypes.hpp"
#include "StateVariables.hpp"
#include "TensorAlgebra.hpp"
#include <AMReX_ParmParse.H>
#include <AMReX_TagBox.H>

using namespace amrex;

void KelvinHelmholtzLevel::variableSetUp() { state_variable_set_up(); }

void KelvinHelmholtzLevel::ensure_aux_multifabs()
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

void KelvinHelmholtzLevel::extract_adm_metric(const amrex::MultiFab &state_mf)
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

void KelvinHelmholtzLevel::initData()
{
    BL_PROFILE("KelvinHelmholtzLevel::initData");

    ensure_aux_multifabs();

    MultiFab &state_new = get_new_data(state_index);
    state_new.setVal(0.0);
    m_prim_mf->setVal(0.0);

    const Real dx = Geom().CellSize(0);
    const KelvinHelmholtzInitialData initial_data(
        SimulationParameters::initial_params(), dx);

    static_assert(std::is_trivially_copyable_v<KelvinHelmholtzInitialData>,
                 "KelvinHelmholtzInitialData needs to be device copyable");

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

    // background + curl(Avec) -> prim_mf's Bvec, overwriting the analytic
    // Bvec KelvinHelmholtzInitialData wrote directly -- identical to
    // AlfvenWaveLevel::initData()'s / OTVortexLevel::initData()'s pass.
    // Avec is identically zero here (see KelvinHelmholtzInitialData.hpp),
    // so this reduces to broadcasting grmhd.B_background = (Bx0, 0, 0)
    // set by params_2d.txt/params_3d.txt.
    // Valid box only: ComputeBFromA::curl's stencil reaches
    // -AFDAO5::afd_deriv_reach_lo..+AFDAO5::afd_deriv_reach_hi (5,4), so
    // any grown box would read past the evolution.num_ghosts=5 ghost
    // cells. The prim2con pass below reads only the valid box, and
    // GRMHD_RecoverPrimitives recomputes B on every RHS evaluation (see
    // GRMHDRHS.cpp), so nothing downstream needs B outside it.
    const ComputeBFromA::BackgroundField background = GRMHD_BackgroundField();
    for (MFIter mfi(state_new); mfi.isValid(); ++mfi)
    {
        const Box &bx                 = mfi.tilebox();
        const Array4<const Real> &state = state_new.const_array(mfi);
        const Array4<Real> &prim      = m_prim_mf->array(mfi);
        ParallelFor(bx,
                   [=] AMREX_GPU_DEVICE(int ix, int iy, int iz) noexcept
                   {
                       constexpr int nS = ComputeBFromA::stencil_size;
                       constexpr int cS = ComputeBFromA::stencil_centre;
                       Real Az_along_y[nS];
                       Real Ay_along_z[nS];
                       Real Ax_along_z[nS];
                       Real Az_along_x[nS];
                       Real Ay_along_x[nS];
                       Real Ax_along_y[nS];
                       for (int o = -cS; o < nS - cS; ++o)
                       {
                           Az_along_y[o + cS] = state(ix, iy + o, iz, c_Avecz);
                           Ay_along_z[o + cS] = state(ix, iy, iz + o, c_Avecy);
                           Ax_along_z[o + cS] = state(ix, iy, iz + o, c_Avecx);
                           Az_along_x[o + cS] = state(ix + o, iy, iz, c_Avecz);
                           Ay_along_x[o + cS] = state(ix + o, iy, iz, c_Avecy);
                           Ax_along_y[o + cS] = state(ix, iy + o, iz, c_Avecx);
                       }
                       Real B_out[3];
                       // sqrt(det gamma) = chi^{-3/2} for CCZ4's unit-det
                       // conformal metric; = 1 on this flat test, but pass
                       // it so curl() yields the physical B^i on any metric
                       // -- identical to AlfvenWaveLevel::initData().
                       const Real chi = state(ix, iy, iz, c_chi);
                       const Real sqrt_det_gamma = 1.0 / (chi * std::sqrt(chi));
                       ComputeBFromA::curl(Az_along_y, Ay_along_z, Ax_along_z,
                                          Az_along_x, Ay_along_x, Ax_along_y,
                                          dx, sqrt_det_gamma, background, B_out);
                       prim(ix, iy, iz, p_Bvecx) = B_out[0];
                       prim(ix, iy, iz, p_Bvecy) = B_out[1];
                       prim(ix, iy, iz, p_Bvecz) = B_out[2];
                   });
    }
    Gpu::streamSynchronize();

    // Host-side prim2con -- identical to AlfvenWaveLevel::initData() /
    // OTVortexLevel::initData() / BalsaraLevel::initData().
    extract_adm_metric(state_new);
    for (MFIter mfi(state_new); mfi.isValid(); ++mfi)
    {
        const Box &bx                 = mfi.tilebox();
        const Array4<Real> &state_arr = state_new.array(mfi);
        const Array4<const Real> &prim = m_prim_mf->const_array(mfi);
        const Array4<const Real> &metric_arr = m_metric_mf->const_array(mfi);

        const auto lo = bx.smallEnd();
        const auto hi = bx.bigEnd();
        for (int iz = lo[2]; iz <= hi[2]; ++iz)
        {
            for (int iy = lo[1]; iy <= hi[1]; ++iy)
            {
                for (int ix = lo[0]; ix <= hi[0]; ++ix)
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

void KelvinHelmholtzLevel::specific_eval_rhs(amrex::MultiFab &a_soln,
                                           amrex::MultiFab &a_rhs,
                                           const double /*a_time*/)
{
    BL_PROFILE("KelvinHelmholtzLevel::specific_eval_rhs");

    ensure_aux_multifabs();
    extract_adm_metric(a_soln);

    const bool fixed_spacetime = SimulationParameters::fixed_spacetime();

    const Real dx = Geom().CellSize(0);
    CCZ4RHS<> ccz4_rhs(dx);
    CCZ4_params_t ccz4_params;
    ccz4_params.fill_params();
    IntegratedMovingPunctureGauge<FourthOrderDerivatives> gauge_rhs(dx);

    const auto &soln_arrays = a_soln.const_arrays();
    const auto &rhs_arrays  = a_rhs.arrays();
    if (fixed_spacetime)
    {
        ParallelFor(
            a_soln,
            [=] AMREX_GPU_DEVICE(int box_no, int ix, int iy, int iz) noexcept
            {
                auto rhs_cell = rhs_arrays[box_no].cellData(ix, iy, iz);
                for (int comp = 0; comp < NUM_CCZ4_VARS; ++comp)
                {
                    rhs_cell[comp] = 0.0;
                }
            });
    }
    else
    {
    ParallelFor(a_soln,
               [=] AMREX_GPU_DEVICE(int box_no, int ix, int iy, int iz) noexcept
               {
                   ccz4_rhs.compute_chi_and_h_ij(
                       ix, iy, iz, rhs_arrays[box_no], soln_arrays[box_no]);
                   ccz4_rhs.compute_A_ij_and_Theta_and_Gamma(
                       ix, iy, iz, rhs_arrays[box_no], soln_arrays[box_no]);
                   gauge_rhs.calculate_rhs(
                       ix, iy, iz, rhs_arrays[box_no], soln_arrays[box_no]);
                   ccz4_rhs.apply_dissipation(
                       ix, iy, iz, rhs_arrays[box_no], soln_arrays[box_no]);
               });
    }
    Gpu::streamSynchronize();

    GRMHD_ComputeRHS(a_soln, *m_prim_mf, a_rhs, *m_metric_mf, *m_curv_mf, Geom(),
                     *m_con2prim, dx, SimulationParameters::xi_damping(),
                     SimulationParameters::initial_params().adiab_gamma);

    if (fixed_spacetime)
    {
        return;
    }

    const auto &prim_arrays = m_prim_mf->const_arrays();
    ParallelFor(a_rhs,
               [=] AMREX_GPU_DEVICE(int box_no, int ix, int iy, int iz) noexcept
               {
                   const auto state_cell =
                       soln_arrays[box_no].cellData(ix, iy, iz);
                   const auto prim = prim_arrays[box_no];
                   const CCZ4Vars vars(state_cell);
                   const auto h_UU = CCZ4Geometry::compute_inverse_metric(vars);

                   GRMHDPrimState primitive{};
                   primitive.rho   = prim(ix, iy, iz, p_rho);
                   primitive.press = prim(ix, iy, iz, p_press);
                   primitive.eps   = prim(ix, iy, iz, p_eps);
                   primitive.velx  = prim(ix, iy, iz, p_velx);
                   primitive.vely  = prim(ix, iy, iz, p_vely);
                   primitive.velz  = prim(ix, iy, iz, p_velz);
                   primitive.Bx    = prim(ix, iy, iz, p_Bvecx);
                   primitive.By    = prim(ix, iy, iz, p_Bvecy);
                   primitive.Bz    = prim(ix, iy, iz, p_Bvecz);

                   GRMetricState metric{};
                   metric.alpha = vars.lapse();
                   metric.betax = vars.shift(0);
                   metric.betay = vars.shift(1);
                   metric.betaz = vars.shift(2);
                   metric.gxx   = vars.h(0, 0) / vars.chi();
                   metric.gxy   = vars.h(0, 1) / vars.chi();
                   metric.gxz   = vars.h(0, 2) / vars.chi();
                   metric.gyy   = vars.h(1, 1) / vars.chi();
                   metric.gyz   = vars.h(1, 2) / vars.chi();
                   metric.gzz   = vars.h(2, 2) / vars.chi();

                   const emtensor_t em = GRMHD_ComputeEMTensor(
                       primitive, vars.chi(), h_UU, metric);
                   constexpr Real coupling = 8.0 * M_PI;
                   const Real rho = coupling * em.rho;
                   const Real trS = coupling * em.trS;
                   const Real ccz4_coeff = 1.0 - ccz4_params.bssn_coeff;
                   auto rhs_cell = rhs_arrays[box_no].cellData(ix, iy, iz);

                   rhs_cell[c_K] += 0.5 * vars.lapse() *
                       (ccz4_coeff * (trS - 3.0 * rho) +
                        ccz4_params.bssn_coeff * (trS + rho));
                   rhs_cell[c_Theta] = ccz4_coeff *
                       (rhs_cell[c_Theta] - vars.lapse() * rho);

                   Tensor::Rank2 S_TF = em.S;
                   FOR (i, j) { S_TF(i, j) *= coupling; }
                   CCZ4Geometry::make_trace_free(S_TF, vars, h_UU);
                   FOR2_SYM(i, j)
                   {
                       rhs_cell[sym_var_idx(c_A11, i, j)] -=
                           vars.chi() * vars.lapse() * S_TF(i, j);
                   }
                   FOR (i)
                   {
                       Real gamma_source = 0.0;
                       FOR (j)
                       {
                           gamma_source -= 2.0 * vars.lapse() * h_UU(i, j) *
                                           coupling * em.j(j);
                       }
                       rhs_cell[c_Gamma1 + i] += gamma_source;
                   }
               });
    Gpu::streamSynchronize();
}

void KelvinHelmholtzLevel::pre_tag_cells()
{
    MultiFab &state_new      = get_new_data(state_index);
    const auto current_time  = get_state_data(state_index).curTime();

    // 4th-order d2 (DensTagger) needs 2 ghost cells -- identical in shape
    // to BinaryBHLevel::pre_tag_cells()'s c_chi fill.
    const int num_ghosts = 2;
    const int num_comps  = 1;

    FillPatch(*this, state_new, num_ghosts, current_time, state_index,
              c_dens, num_comps);

    // The first time tag_cells runs (building the initial grid
    // hierarchy), FillPatch leaves the low-index periodic ghosts of dens
    // at 0, so the 4th-order stencil sees a jump at every boundary row
    // and DensTagger would tag almost the whole domain (see
    // planning/grete_dens_tagger_plan.md's Implementation notes). A
    // same-level periodic FillBoundary fills them; it does nothing where
    // FillPatch already did.
    state_new.FillBoundary(0, NUM_VARS, Geom().periodicity());
}

void KelvinHelmholtzLevel::tag_cells(amrex::TagBoxArray &tags,
                                    amrex::Real a_regrid_threshold)
{
    // The KH shear layer is exactly the density-gradient feature
    // DensTagger.hpp was designed for (see
    // planning/grete_dens_tagger_plan.md): the billows grow along a sharp
    // density interface, unlike OTVortex's turbulence, which fills the
    // whole domain with no localized feature to track.
    MultiFab &state_new = get_new_data(state_index);

    const auto &tag_arrays         = tags.arrays();
    const auto &state_const_arrays = state_new.const_arrays();

    DensTagger dens_tagger(Geom().CellSize(0), a_regrid_threshold);

    ParallelFor(tags,
               [=] AMREX_GPU_DEVICE(int box_no, int ix, int iy, int iz) noexcept
               {
                   dens_tagger(ix, iy, iz, tag_arrays[box_no],
                              state_const_arrays[box_no]);
               });
    Gpu::streamSynchronize();
}

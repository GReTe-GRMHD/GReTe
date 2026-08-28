/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#include "GRMHDRHS.hpp"

#include "ComputeBFromA.hpp"
#include "GRHydroPrimVariables.hpp"
#include "GRMHDFluxes.hpp"
#include "GRMHDSources.hpp"
#include "StateVariables.hpp"
#include "VectorPotentialRHS.hpp"
#include <AMReX.H>
#include <AMReX_ParallelFor.H>

using namespace amrex;

namespace
{
AMREX_GPU_DEVICE AMREX_FORCE_INLINE GRMHDPrimState
prim_at_point(const Array4<const Real> &prim, int ix, int iy, int iz)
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
    return p;
}

AMREX_GPU_DEVICE AMREX_FORCE_INLINE GRMetricState
metric_at_cell(const Array4<const Real> &metric_arr, int ix, int iy, int iz)
{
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
    return g;
}

AMREX_GPU_DEVICE AMREX_FORCE_INLINE Real
sqrt_det_gamma(const GRMetricState &g)
{
    // det(gamma_ij) for a general symmetric 3x3 matrix.
    const Real det = g.gxx * (g.gyy * g.gzz - g.gyz * g.gyz) -
                    g.gxy * (g.gxy * g.gzz - g.gyz * g.gxz) +
                    g.gxz * (g.gxy * g.gyz - g.gyy * g.gxz);
    return std::sqrt(det);
}
} // namespace

void GRMHD_ComputeRHS(const amrex::MultiFab &state_mf, amrex::MultiFab &prim_mf,
                      amrex::MultiFab &rhs_mf, const amrex::MultiFab &metric_mf,
                      const amrex::MultiFab &curv_mf,
                      const GRHydroCon2Prim &con2prim, amrex::Real dx,
                      amrex::Real xi_damping)
{
    // --- Pass 1 (device): B^i = curl(Avec) into prim_mf's Bvec slots. ---
    for (MFIter mfi(state_mf); mfi.isValid(); ++mfi)
    {
        const Box &bx                    = mfi.growntilebox(2);
        const Array4<const Real> &state  = state_mf.const_array(mfi);
        const Array4<Real> &prim         = prim_mf.array(mfi);

        ParallelFor(bx,
                   [=] AMREX_GPU_DEVICE(int ix, int iy, int iz) noexcept
                   {
                       auto Acomp = [&](int comp, int dir, int off) -> Real
                       {
                           const int di = (dir == 0) ? off : 0;
                           const int dj = (dir == 1) ? off : 0;
                           const int dk = (dir == 2) ? off : 0;
                           return state(ix + di, iy + dj, iz + dk, comp);
                       };
                       Real Az_along_y[5];
                       Real Ay_along_z[5];
                       Real Ax_along_z[5];
                       Real Az_along_x[5];
                       Real Ay_along_x[5];
                       Real Ax_along_y[5];
                       for (int o = -2; o <= 2; ++o)
                       {
                           Az_along_y[o + 2] = Acomp(c_Avecz, 1, o);
                           Ay_along_z[o + 2] = Acomp(c_Avecy, 2, o);
                           Ax_along_z[o + 2] = Acomp(c_Avecx, 2, o);
                           Az_along_x[o + 2] = Acomp(c_Avecz, 0, o);
                           Ay_along_x[o + 2] = Acomp(c_Avecy, 0, o);
                           Ax_along_y[o + 2] = Acomp(c_Avecx, 1, o);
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

    // --- Pass 2 (host only: RePrimAnd is not GPU-annotated, see
    // GRHydroCon2Prim.hpp): con2prim, filling in prim_mf's
    // rho/press/eps/vel from state_mf's dens/scon/tau and the B just
    // computed. ---
    for (MFIter mfi(state_mf); mfi.isValid(); ++mfi)
    {
        const Box &bx                   = mfi.growntilebox(2);
        const Array4<const Real> &state = state_mf.const_array(mfi);
        const Array4<Real> &prim        = prim_mf.array(mfi);
        const Array4<const Real> &metric_arr = metric_mf.const_array(mfi);

        // Host-only triple loop (not amrex::ParallelFor): RePrimAnd's
        // con2prim API is not annotated for device execution; see
        // planning/grete_grmhd_extension_plan.md sec. 7/10.
        const auto lo = bx.smallEnd();
        const auto hi = bx.bigEnd();
        for (int iz = lo.z; iz <= hi.z; ++iz)
        {
            for (int iy = lo.y; iy <= hi.y; ++iy)
            {
                for (int ix = lo.x; ix <= hi.x; ++ix)
            {
                GRMHDConsState cons{};
                cons.dens  = state(ix, iy, iz, c_dens);
                cons.sconx = state(ix, iy, iz, c_sconx);
                cons.scony = state(ix, iy, iz, c_scony);
                cons.sconz = state(ix, iy, iz, c_sconz);
                cons.tau   = state(ix, iy, iz, c_tau);

                const Real Bcons[3] = {
                    prim(ix, iy, iz, p_Bvecx) *
                        sqrt_det_gamma(metric_at_cell(metric_arr, ix, iy, iz)),
                    prim(ix, iy, iz, p_Bvecy) *
                        sqrt_det_gamma(metric_at_cell(metric_arr, ix, iy, iz)),
                    prim(ix, iy, iz, p_Bvecz) *
                        sqrt_det_gamma(metric_at_cell(metric_arr, ix, iy, iz))};

                GRMHDPrimState seed{};
                seed.rho   = prim(ix, iy, iz, p_rho);
                seed.press = prim(ix, iy, iz, p_press);
                seed.eps   = prim(ix, iy, iz, p_eps);
                seed.velx  = prim(ix, iy, iz, p_velx);
                seed.vely  = prim(ix, iy, iz, p_vely);
                seed.velz  = prim(ix, iy, iz, p_velz);
                seed.Bx    = prim(ix, iy, iz, p_Bvecx);
                seed.By    = prim(ix, iy, iz, p_Bvecy);
                seed.Bz    = prim(ix, iy, iz, p_Bvecz);

                const GRMetricState g = metric_at_cell(metric_arr, ix, iy, iz);

                GRMHDPrimState result{};
                const bool ok = con2prim.recover(cons, Bcons, g, seed, result);
                if (!ok)
                {
                    amrex::Warning(
                        "GRMHD_ComputeRHS: con2prim failed and could not be "
                        "corrected at a grid point (atmosphere applied by "
                        "RePrimAnd internally).");
                }

                prim(ix, iy, iz, p_rho)   = result.rho;
                prim(ix, iy, iz, p_press) = result.press;
                prim(ix, iy, iz, p_eps)   = result.eps;
                prim(ix, iy, iz, p_velx)  = result.velx;
                prim(ix, iy, iz, p_vely)  = result.vely;
                prim(ix, iy, iz, p_velz)  = result.velz;
                // Bx,By,Bz left as the curl(Avec) value from pass 1,
                // con2prim's own returned B (from the densitized bcons it
                // was handed) should agree with it up to the con2prim
                // tolerance; not cross-checked here.
                }
            }
        }
    }

    // --- Pass 3 (device): dimension-by-dimension AFD+HLLE fluid sweep,
    // plus geometric sources, into rhs_mf's dens/scon/tau. ---
    for (MFIter mfi(state_mf); mfi.isValid(); ++mfi)
    {
        const Box &bx                        = mfi.tilebox();
        const Array4<const Real> &prim        = prim_mf.const_array(mfi);
        const Array4<const Real> &metric_arr  = metric_mf.const_array(mfi);
        const Array4<const Real> &curv_arr    = curv_mf.const_array(mfi);
        const Array4<Real> &rhs               = rhs_mf.array(mfi);

        ParallelFor(
            bx, [=] AMREX_GPU_DEVICE(int ix, int iy, int iz) noexcept
            {
                Real rhs_fluid[5] = {0.0, 0.0, 0.0, 0.0, 0.0};

                for (int direction = 0; direction < 3; ++direction)
                {
                    auto prim_at = [&](int off) -> GRMHDPrimState
                    {
                        const int di = (direction == 0) ? off : 0;
                        const int dj = (direction == 1) ? off : 0;
                        const int dk = (direction == 2) ? off : 0;
                        GRMHDPrimState p{};
                        p.rho   = prim(ix + di, iy + dj, iz + dk, p_rho);
                        p.press = prim(ix + di, iy + dj, iz + dk, p_press);
                        p.eps   = prim(ix + di, iy + dj, iz + dk, p_eps);
                        p.velx  = prim(ix + di, iy + dj, iz + dk, p_velx);
                        p.vely  = prim(ix + di, iy + dj, iz + dk, p_vely);
                        p.velz  = prim(ix + di, iy + dj, iz + dk, p_velz);
                        p.Bx    = prim(ix + di, iy + dj, iz + dk, p_Bvecx);
                        p.By    = prim(ix + di, iy + dj, iz + dk, p_Bvecy);
                        p.Bz    = prim(ix + di, iy + dj, iz + dk, p_Bvecz);
                        return p;
                    };
                    // Simplification: uses the cell-centred metric for
                    // both faces rather than a proper face interpolation,
                    // flagged in GRMHDFluxes.hpp's own documentation
                    // as an open point, not resolved here.
                    auto metric_at = [&](int /*face*/) -> GRMetricState
                    { return metric_at_cell(metric_arr, ix, iy, iz); };

                    GRMHDSweepDirection::add_flux_divergence(
                        direction, dx, prim_at, metric_at, rhs_fluid);
                }

                const GRMHDPrimState prim0 = prim_at_point(prim, ix, iy, iz);
                const GRMetricState g0 = metric_at_cell(metric_arr, ix, iy, iz);
                Real K[3][3] = {
                    {curv_arr(ix, iy, iz, gk_Kxx), curv_arr(ix, iy, iz, gk_Kxy),
                     curv_arr(ix, iy, iz, gk_Kxz)},
                    {curv_arr(ix, iy, iz, gk_Kxy), curv_arr(ix, iy, iz, gk_Kyy),
                     curv_arr(ix, iy, iz, gk_Kyz)},
                    {curv_arr(ix, iy, iz, gk_Kxz), curv_arr(ix, iy, iz, gk_Kyz),
                     curv_arr(ix, iy, iz, gk_Kzz)}};

                GRMHDSources::SpatialMetricDerivs d{};
                for (int j = 0; j < 3; ++j)
                {
                    const int di = (j == 0) ? 1 : 0;
                    const int dj = (j == 1) ? 1 : 0;
                    const int dk = (j == 2) ? 1 : 0;
                    const GRMetricState gp =
                        metric_at_cell(metric_arr, ix + di, iy + dj, iz + dk);
                    const GRMetricState gm =
                        metric_at_cell(metric_arr, ix - di, iy - dj, iz - dk);
                    d.dalpha[j]    = (gp.alpha - gm.alpha) / (2.0 * dx);
                    d.dbeta[j][0]  = (gp.betax - gm.betax) / (2.0 * dx);
                    d.dbeta[j][1]  = (gp.betay - gm.betay) / (2.0 * dx);
                    d.dbeta[j][2]  = (gp.betaz - gm.betaz) / (2.0 * dx);
                    d.dgamma[j][0][0] = (gp.gxx - gm.gxx) / (2.0 * dx);
                    d.dgamma[j][0][1] = (gp.gxy - gm.gxy) / (2.0 * dx);
                    d.dgamma[j][1][0] = d.dgamma[j][0][1];
                    d.dgamma[j][0][2] = (gp.gxz - gm.gxz) / (2.0 * dx);
                    d.dgamma[j][2][0] = d.dgamma[j][0][2];
                    d.dgamma[j][1][1] = (gp.gyy - gm.gyy) / (2.0 * dx);
                    d.dgamma[j][1][2] = (gp.gyz - gm.gyz) / (2.0 * dx);
                    d.dgamma[j][2][1] = d.dgamma[j][1][2];
                    d.dgamma[j][2][2] = (gp.gzz - gm.gzz) / (2.0 * dx);
                }

                Real rhs_sources[4] = {0.0, 0.0, 0.0, 0.0};
                GRMHDSources::add_geometric_sources(prim0, g0, K, d,
                                                   rhs_sources);

                rhs(ix, iy, iz, c_dens)  = rhs_fluid[0];
                rhs(ix, iy, iz, c_sconx) = rhs_fluid[1] + rhs_sources[0];
                rhs(ix, iy, iz, c_scony) = rhs_fluid[2] + rhs_sources[1];
                rhs(ix, iy, iz, c_sconz) = rhs_fluid[3] + rhs_sources[2];
                rhs(ix, iy, iz, c_tau)   = rhs_fluid[4] + rhs_sources[3];
            });
    }

    // --- Pass 4 (device): vector/scalar-potential RHS. ---
    for (MFIter mfi(state_mf); mfi.isValid(); ++mfi)
    {
        const Box &bx                       = mfi.tilebox();
        const Array4<const Real> &state     = state_mf.const_array(mfi);
        const Array4<const Real> &prim      = prim_mf.const_array(mfi);
        const Array4<const Real> &metric_arr = metric_mf.const_array(mfi);
        const Array4<Real> &rhs             = rhs_mf.array(mfi);

        ParallelFor(
            bx, [=] AMREX_GPU_DEVICE(int ix, int iy, int iz) noexcept
            {
                const GRMetricState g = metric_at_cell(metric_arr, ix, iy, iz);
                const Real sqrtg       = sqrt_det_gamma(g);
                const Real beta[3]     = {g.betax, g.betay, g.betaz};
                const Real Psi_here    = state(ix, iy, iz, c_Psi);

                GRMHDPrimState prim0 = prim_at_point(prim, ix, iy, iz);
                Real E[3];
                VectorPotentialRHS::electric_field(prim0, g, E);

                const int c_Avec[3] = {c_Avecx, c_Avecy, c_Avecz};
                for (int m = 0; m < 3; ++m)
                {
                    Real G_A_stencil[5];
                    for (int o = -2; o <= 2; ++o)
                    {
                        const int di = (m == 0) ? o : 0;
                        const int dj = (m == 1) ? o : 0;
                        const int dk = (m == 2) ? o : 0;
                        const GRMetricState g_o =
                            metric_at_cell(metric_arr, ix + di, iy + dj, iz + dk);
                        const Real Avec_o[3] = {
                            state(ix + di, iy + dj, iz + dk, c_Avecx),
                            state(ix + di, iy + dj, iz + dk, c_Avecy),
                            state(ix + di, iy + dj, iz + dk, c_Avecz)};
                        const Real beta_o[3] = {g_o.betax, g_o.betay, g_o.betaz};
                        G_A_stencil[o + 2] = VectorPotentialRHS::G_A(
                            g_o.alpha, sqrt_det_gamma(g_o),
                            state(ix + di, iy + dj, iz + dk, c_Psi), beta_o,
                            Avec_o);
                    }
                    rhs(ix, iy, iz, c_Avec[m]) =
                        VectorPotentialRHS::dAm_dt(E[m], G_A_stencil, dx);
                }

                Real F_Psi_stencils[3][5];
                for (int j = 0; j < 3; ++j)
                {
                    for (int o = -2; o <= 2; ++o)
                    {
                        const int di = (j == 0) ? o : 0;
                        const int dj = (j == 1) ? o : 0;
                        const int dk = (j == 2) ? o : 0;
                        const GRMetricState g_o =
                            metric_at_cell(metric_arr, ix + di, iy + dj, iz + dk);
                        const Real Avec_j =
                            state(ix + di, iy + dj, iz + dk, c_Avec[j]);
                        const Real beta_j =
                            (j == 0) ? g_o.betax : (j == 1) ? g_o.betay : g_o.betaz;
                        F_Psi_stencils[j][o + 2] = VectorPotentialRHS::F_Psi_component(
                            g_o.alpha, sqrt_det_gamma(g_o),
                            state(ix + di, iy + dj, iz + dk, c_Psi), beta_j,
                            Avec_j);
                    }
                }
                rhs(ix, iy, iz, c_Psi) = VectorPotentialRHS::dPsi_dt(
                    F_Psi_stencils, dx, xi_damping, g.alpha, Psi_here);
            });
    }
}

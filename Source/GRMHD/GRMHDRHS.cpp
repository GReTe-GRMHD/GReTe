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
#include "SotonAFDFluid.hpp"
#include "StateVariables.hpp"
#include "VectorPotentialRHS.hpp"
#include <AMReX.H>
#include <AMReX_Arena.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_ParmParse.H>
#include <algorithm>
#include <string>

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

AMREX_GPU_DEVICE AMREX_FORCE_INLINE GRMHDConsState
cons_at_point(const Array4<const Real> &state, int ix, int iy, int iz)
{
    GRMHDConsState u{};
    u.dens  = state(ix, iy, iz, c_dens);
    u.sconx = state(ix, iy, iz, c_sconx);
    u.scony = state(ix, iy, iz, c_scony);
    u.sconz = state(ix, iy, iz, c_sconz);
    u.tau   = state(ix, iy, iz, c_tau);
    return u;
}

AMREX_GPU_DEVICE AMREX_FORCE_INLINE SotonAFDTotalFlux::SotonAFDVecPotState
pot_at_point(const Array4<const Real> &state, int ix, int iy, int iz)
{
    SotonAFDTotalFlux::SotonAFDVecPotState u{};
    u.A[0] = state(ix, iy, iz, c_Avecx);
    u.A[1] = state(ix, iy, iz, c_Avecy);
    u.A[2] = state(ix, iy, iz, c_Avecz);
    u.Psi  = state(ix, iy, iz, c_Psi);
    return u;
}

//! Stencil reach of SotonAFDFluid::add_flux_divergence along the swept
//! direction, from that header's "STENCIL WIDTH" note plus the
//! face-metric widening: Avec/Psi +-6, conserved state +-4, cell-centred
//! metric +-3, primitives +-3.  These are the numbers the ghost-width check
//! below enforces; they are not free parameters.
//! Along the swept direction the AFD sweep reads Avec/Psi at
//! slot(+-2) + d_iA stencil(+-2) + curl offset, the last of which is
//! SotonAFDJacobian::curl_stencil_{lo,hi}_offset.  It was 6 while the curl
//! used weno_deriv_o5's +-2 stencil.
constexpr int afd_reach_potential =
    2 + 2 + (-SotonAFDJacobian::curl_stencil_lo_offset);
constexpr int afd_reach_conserved = 4;
constexpr int afd_reach_primitive = 3;

//! Stencil reach of ComputeBFromA::curl along each differentiated direction.
//! Set by AFDAO5::afd_deriv_o5, which reads q[-5..+4]; it was +-2 while that
//! curl used the design-order-4 weno_deriv_o5.  The curl pass runs over
//! growntilebox(afd_reach_primitive), so the state ghost requirement it
//! imposes is afd_reach_primitive + afd_reach_curl.
constexpr int afd_reach_curl = AFDAO5::afd_deriv_reach_lo;

//! Running totals of the AFD correction drops (LU rejected, non-finite G).
//! Reported by GRMHD_ComputeRHS whenever they move, and readable by a driver
//! that wants a per-step line of its own.
unsigned long long g_afd_lu_drops_total        = 0;
unsigned long long g_afd_nonfinite_drops_total = 0;

//! `grmhd.use_soton_afd` from the parameter file, read once. The AFD path is
//! used if either this or the call-site argument is true.
bool soton_afd_selected_by_params()
{
    static const bool selected = []
    {
        int flag = 0;
        amrex::ParmParse pp("grmhd");
        pp.query("use_soton_afd", flag);
        return flag != 0;
    }();
    return selected;
}
} // namespace

ComputeBFromA::BackgroundField GRMHD_BackgroundField()
{
    static const ComputeBFromA::BackgroundField field = []
    {
        amrex::Vector<amrex::Real> b{0.0, 0.0, 0.0};
        amrex::ParmParse pp("grmhd");
        pp.queryarr("B_background", b, 0, 3);
        return ComputeBFromA::BackgroundField{b[0], b[1], b[2]};
    }();
    return field;
}

void GRMHD_AFDDropTotals(unsigned long long &lu_drops,
                         unsigned long long &nonfinite_drops)
{
    lu_drops        = g_afd_lu_drops_total;
    nonfinite_drops = g_afd_nonfinite_drops_total;
}

void GRMHD_ComputeRHS(const amrex::MultiFab &state_mf, amrex::MultiFab &prim_mf,
                      amrex::MultiFab &rhs_mf, const amrex::MultiFab &metric_mf,
                      const amrex::MultiFab &curv_mf,
                      const GRHydroCon2Prim &con2prim, amrex::Real dx,
                      amrex::Real xi_damping, amrex::Real adiabatic_gamma,
                      bool use_soton_afd)
{
    // Fluid scheme: true for SotonAFDFluid, false for the legacy
    // GRMHDSweepDirection.
    const bool use_afd = use_soton_afd || soton_afd_selected_by_params();

    // Ghost-width precondition for the AFD path.  This is a genuine
    // precondition on the caller's grid setup, not a placeholder: the sweep
    // reads Avec/Psi out to +-6 cells along the swept direction, and reading
    // past the filled ghost region would silently corrupt the RHS rather than
    // fail.  The numbers come from SotonAFDFluid.hpp's stencil-width note.
    if (use_afd)
    {
        const int ng_state = state_mf.nGrow();
        const int ng_prim  = prim_mf.nGrow();
        const int ng_metric = metric_mf.nGrow();
        const int ng_state_needed =
            std::max({afd_reach_potential, afd_reach_conserved,
                      afd_reach_primitive + afd_reach_curl});
        if (ng_state < ng_state_needed ||
            ng_prim < afd_reach_primitive || ng_metric < afd_reach_primitive)
        {
            amrex::Abort(
                "GRMHD_ComputeRHS: the Soton AFD fluid path needs at least " +
                std::to_string(ng_state_needed) +
                " state ghost cells (evolution.num_ghosts): +-" +
                std::to_string(afd_reach_potential) +
                " for Avec/Psi in the sweep, +-" +
                std::to_string(afd_reach_conserved) +
                " for the conserved state, and " +
                std::to_string(afd_reach_primitive + afd_reach_curl) +
                " for the curl(A) pass filling the primitive halo; "
                "and at least " +
                std::to_string(afd_reach_primitive) +
                " ghost cells on the primitive and metric caches; got " +
                std::to_string(ng_state) + ", " + std::to_string(ng_prim) +
                ", " + std::to_string(ng_metric) +
                ".  Widen evolution.num_ghosts (and, with it, "
                "amr.blocking_factor / amr.n_proper, which AMReX and "
                "GRTeclyn's BaseParameterChecker constrain against it) or "
                "leave grmhd.use_soton_afd = 0.");
        }
    }

    // Passes 1-2 must fill the primitive cache over the halo the fluid sweep
    // reads.  The pre-existing path reads primitives at +-2; the AFD path at
    // +-3 (SotonAFDFluid.hpp).  Nothing else about those passes changes.
    const int ng_fill = use_afd ? afd_reach_primitive : 2;

    // Correction-drop counters, in memory the kernel can reach on either
    // backend; zeroed here and read back at the end of this call.
    SotonAFDTotalFlux::SotonAFDDropCounters *afd_counters = nullptr;
    if (use_afd)
    {
        afd_counters =
            static_cast<SotonAFDTotalFlux::SotonAFDDropCounters *>(
                amrex::The_Managed_Arena()->alloc(
                    sizeof(SotonAFDTotalFlux::SotonAFDDropCounters)));
        afd_counters->lu_drops        = 0;
        afd_counters->nonfinite_drops = 0;
    }

    // --- Pass 1 (device): B^i = background + curl(Avec) into prim_mf's
    // Bvec slots.  The uniform background cannot live in Avec on a periodic
    // domain; see ComputeBFromA::BackgroundField. ---
    const ComputeBFromA::BackgroundField background = GRMHD_BackgroundField();
    for (MFIter mfi(state_mf); mfi.isValid(); ++mfi)
    {
        const Box &bx                    = mfi.growntilebox(ng_fill);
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
                           Az_along_y[o + cS] = Acomp(c_Avecz, 1, o);
                           Ay_along_z[o + cS] = Acomp(c_Avecy, 2, o);
                           Ax_along_z[o + cS] = Acomp(c_Avecx, 2, o);
                           Az_along_x[o + cS] = Acomp(c_Avecz, 0, o);
                           Ay_along_x[o + cS] = Acomp(c_Avecy, 0, o);
                           Ax_along_y[o + cS] = Acomp(c_Avecx, 1, o);
                       }
                       Real B_out[3];
                       ComputeBFromA::curl(Az_along_y, Ay_along_z, Ax_along_z,
                                          Az_along_x, Ay_along_x, Ax_along_y,
                                          dx, background, B_out);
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
        const Box &bx                   = mfi.growntilebox(ng_fill);
        const Array4<const Real> &state = state_mf.const_array(mfi);
        const Array4<Real> &prim        = prim_mf.array(mfi);
        const Array4<const Real> &metric_arr = metric_mf.const_array(mfi);

        // Host-only triple loop (not amrex::ParallelFor): RePrimAnd's
        // con2prim API is not annotated for device execution; see
        // planning/grete_grmhd_extension_plan.md sec. 7/10.
        const auto lo = bx.smallEnd();
        const auto hi = bx.bigEnd();
        for (int iz = lo[2]; iz <= hi[2]; ++iz)
        {
            for (int iy = lo[1]; iy <= hi[1]; ++iy)
            {
                for (int ix = lo[0]; ix <= hi[0]; ++ix)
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
        const Array4<const Real> &state       = state_mf.const_array(mfi);
        const Array4<const Real> &prim        = prim_mf.const_array(mfi);
        const Array4<const Real> &metric_arr  = metric_mf.const_array(mfi);
        const Array4<const Real> &curv_arr    = curv_mf.const_array(mfi);
        const Array4<Real> &rhs               = rhs_mf.array(mfi);
        const bool afd                        = use_afd;
        SotonAFDTotalFlux::SotonAFDDropCounters *const counters = afd_counters;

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
                    if (afd)
                    {
                        // `metric_at` takes a cell offset. The sweep interpolates
                        // the metric to the faces itself.
                        auto cons_at = [&](int off) -> GRMHDConsState
                        {
                            const int di = (direction == 0) ? off : 0;
                            const int dj = (direction == 1) ? off : 0;
                            const int dk = (direction == 2) ? off : 0;
                            return cons_at_point(state, ix + di, iy + dj,
                                                 iz + dk);
                        };
                        auto pot_at =
                            [&](int off, int j,
                                int off_j) -> SotonAFDTotalFlux::
                                                  SotonAFDVecPotState
                        {
                            int d[3] = {0, 0, 0};
                            d[direction] += off;
                            d[j] += off_j;
                            return pot_at_point(state, ix + d[0], iy + d[1],
                                                iz + d[2]);
                        };
                        auto metric_off_at = [&](int off) -> GRMetricState
                        {
                            const int di = (direction == 0) ? off : 0;
                            const int dj = (direction == 1) ? off : 0;
                            const int dk = (direction == 2) ? off : 0;
                            return metric_at_cell(metric_arr, ix + di, iy + dj,
                                                  iz + dk);
                        };
                        const Real dxv[3] = {dx, dx, dx};
                        SotonAFDFluid::add_flux_divergence(
                            direction, dxv, prim_at, cons_at, pot_at,
                            metric_off_at, adiabatic_gamma, rhs_fluid,
                            counters);
                    }
                    else
                    {
                        // The legacy sweep uses the cell-centred metric for both
                        // faces.
                        auto metric_at = [&](int /*face*/) -> GRMetricState
                        { return metric_at_cell(metric_arr, ix, iy, iz); };

                        GRMHDSweepDirection::add_flux_divergence(
                            direction, dx, prim_at, metric_at, adiabatic_gamma,
                            rhs_fluid);
                    }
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
                    Real G_A_stencil[VectorPotentialRHS::stencil_size];
                    for (int o = -VectorPotentialRHS::stencil_centre;
                         o < VectorPotentialRHS::stencil_size -
                                 VectorPotentialRHS::stencil_centre;
                         ++o)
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
                        G_A_stencil[o + VectorPotentialRHS::stencil_centre] =
                            VectorPotentialRHS::G_A(
                            g_o.alpha, sqrt_det_gamma(g_o),
                            state(ix + di, iy + dj, iz + dk, c_Psi), beta_o,
                            Avec_o);
                    }
                    rhs(ix, iy, iz, c_Avec[m]) =
                        VectorPotentialRHS::dAm_dt(E[m], G_A_stencil, dx);
                }

                Real F_Psi_stencils[3][VectorPotentialRHS::stencil_size];
                for (int j = 0; j < 3; ++j)
                {
                    for (int o = -VectorPotentialRHS::stencil_centre;
                         o < VectorPotentialRHS::stencil_size -
                                 VectorPotentialRHS::stencil_centre;
                         ++o)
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
                        F_Psi_stencils[j][o + VectorPotentialRHS::stencil_centre] =
                            VectorPotentialRHS::F_Psi_component(
                            g_o.alpha, sqrt_det_gamma(g_o),
                            state(ix + di, iy + dj, iz + dk, c_Psi), beta_j,
                            Avec_j);
                    }
                }
                rhs(ix, iy, iz, c_Psi) = VectorPotentialRHS::dPsi_dt(
                    F_Psi_stencils, dx, xi_damping, g.alpha, Psi_here);
            });
    }

    // --- Correction-drop counters, per RHS evaluation.
    // A silently non-zero drop count is how an order loss hides, so it is
    // printed whenever it moves; the running totals stay available through
    // GRMHD_AFDDropTotals for a driver that prints its own per-step line. ---
    if (afd_counters != nullptr)
    {
        amrex::Gpu::streamSynchronize();
        const unsigned long long lu = afd_counters->lu_drops;
        const unsigned long long nf = afd_counters->nonfinite_drops;
        amrex::The_Managed_Arena()->free(afd_counters);
        g_afd_lu_drops_total += lu;
        g_afd_nonfinite_drops_total += nf;
        if (lu != 0 || nf != 0)
        {
            amrex::Print()
                << "GRMHD_ComputeRHS: Soton AFD dropped the eq. (14) "
                   "correction this RHS evaluation -- LU-rejected: "
                << lu << ", non-finite G: " << nf
                << "; running totals " << g_afd_lu_drops_total << " / "
                << g_afd_nonfinite_drops_total << "\n";
        }
    }
}

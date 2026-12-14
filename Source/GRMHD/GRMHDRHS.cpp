/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#include "GRMHDRHS.hpp"

#include "ComputeBFromA.hpp"
#include "Con2PrimIdealGas.hpp"
#include "GRHydroPrimVariables.hpp"
#include "GRMHDPPLim.hpp"
#include "GRMHDFluxes.hpp"
#include "GRMHDSources.hpp"
#include "SotonAFDFluid.hpp"
#include "StateVariables.hpp"
#include "VectorPotentialRHS.hpp"
#include <AMReX.H>
#include <AMReX_Arena.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>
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

//! Stencil reaches of SotonAFDFluid::add_flux_divergence along the swept
//! direction (see that header): conserved state, cached B, metric and
//! Avec/Psi +-4, primitives +-3. The ghost-width check below enforces them.
constexpr int afd_reach_conserved = 4;
constexpr int afd_reach_primitive = 4;

//! Stencil reach of ComputeBFromA::curl (AFDAO5::afd_deriv_o5 reads
//! q[-5..+4]). Pass 1 evaluates the curl on the valid box and then fills the
//! ghosts, so the state needs the max of the two reaches, not their sum.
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

namespace
{
amrex::Real g_pplim_dt = 0.0;
} // namespace

void GRMHD_SetPPLimTimestep(amrex::Real dt) { g_pplim_dt = dt; }

void GRMHD_AFDDropTotals(unsigned long long &lu_drops,
                         unsigned long long &nonfinite_drops)
{
    lu_drops        = g_afd_lu_drops_total;
    nonfinite_drops = g_afd_nonfinite_drops_total;
}

void GRMHD_RecoverPrimitives(const amrex::MultiFab &state_mf,
                             amrex::MultiFab &prim_mf,
                             const amrex::MultiFab &metric_mf,
                             const amrex::Geometry &geom,
                             const GRHydroCon2Prim &con2prim, amrex::Real dx,
                             bool use_soton_afd,
                             amrex::MultiFab *cons_reset_mf)
{
    // Fluid scheme: true for SotonAFDFluid, false for the legacy
    // GRMHDSweepDirection.
    const bool use_afd = use_soton_afd || soton_afd_selected_by_params();

    // Ghost cells the AFD path needs. Reading past the filled region would
    // corrupt the RHS without an error, so abort instead.
    if (use_afd)
    {
        const int ng_state = state_mf.nGrow();
        const int ng_prim  = prim_mf.nGrow();
        const int ng_metric = metric_mf.nGrow();
        const int ng_state_needed = std::max(afd_reach_curl, afd_reach_conserved);
        if (ng_state < ng_state_needed ||
            ng_prim < afd_reach_primitive || ng_metric < afd_reach_primitive)
        {
            amrex::Abort(
                "GRMHD_ComputeRHS: the Soton AFD fluid path needs at least " +
                std::to_string(ng_state_needed) +
                " state ghost cells (evolution.num_ghosts) = max(+-" +
                std::to_string(afd_reach_curl) +
                " for ComputeBFromA::curl in pass 1, +-" +
                std::to_string(afd_reach_conserved) +
                " for the pass-3 sweep); and at least " +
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

    // Pass 2 (con2prim) fills the primitive cache over the ghost cells the
    // sweep reads (+-4 for AFD). The AFD path's B is computed on the valid box
    // in pass 1 and its ghosts are filled below.
    const int ng_fill = use_afd ? afd_reach_conserved : 2;

    // --- Pass 1 (device): B^i = background + curl(Avec) into prim_mf's
    // Bvec slots (see ComputeBFromA::BackgroundField). On the AFD path the
    // curl stencil needs all num_ghosts cells, so it is evaluated on the valid
    // box only; the legacy path grows to ng_fill. ---
    const ComputeBFromA::BackgroundField background = GRMHD_BackgroundField();
    // grmhd.curl_centred (default 1, as RAKI): symmetric curl(A).
    bool curl_centred = true;
    {
        amrex::ParmParse pp("grmhd");
        pp.query("curl_centred", curl_centred);
    }

    // `grmhd.b_ghost_fill = 1` (AFD path): first fill the whole +-ng_fill
    // halo with a second-order central curl of the FillPatched A (reach 1,
    // inside num_ghosts), so ghosts that neither FillBoundary nor the
    // physical-edge extrapolation reach (the coarse/fine ghosts) hold a
    // B consistent with A instead of whatever a previous call left there.
    // The high-order valid-box curl, FillBoundary and the physical-edge
    // extrapolation below then overwrite every ghost they do reach.
    // `grmhd.b_nan_check = 1`: report non-finite B per call (valid/ghost).
    int b_ghost_fill = 0;
    int b_nan_check  = 0;
    {
        amrex::ParmParse pp("grmhd");
        pp.query("b_ghost_fill", b_ghost_fill);
        pp.query("b_nan_check", b_nan_check);
    }
    if (use_afd && b_ghost_fill)
    {
        for (MFIter mfi(state_mf); mfi.isValid(); ++mfi)
        {
            const Box gbx = mfi.growntilebox(ng_fill);
            const Array4<const Real> &state      = state_mf.const_array(mfi);
            const Array4<Real> &prim             = prim_mf.array(mfi);
            const Array4<const Real> &metric_arr = metric_mf.const_array(mfi);
            const Real inv2dx                    = 0.5 / dx;
            ParallelFor(gbx,
                        [=] AMREX_GPU_DEVICE(int ix, int iy, int iz) noexcept
                        {
                            auto d = [&](int comp, int dir) -> Real
                            {
                                const int di = (dir == 0) ? 1 : 0;
                                const int dj = (dir == 1) ? 1 : 0;
                                const int dk = (dir == 2) ? 1 : 0;
                                return (state(ix + di, iy + dj, iz + dk, comp) -
                                        state(ix - di, iy - dj, iz - dk, comp)) *
                                       inv2dx;
                            };
                            const Real sg = sqrt_det_gamma(
                                metric_at_cell(metric_arr, ix, iy, iz));
                            const Real isg = 1.0 / sg;
                            prim(ix, iy, iz, p_Bvecx) =
                                background.Bx +
                                (d(c_Avecz, 1) - d(c_Avecy, 2)) * isg;
                            prim(ix, iy, iz, p_Bvecy) =
                                background.By +
                                (d(c_Avecx, 2) - d(c_Avecz, 0)) * isg;
                            prim(ix, iy, iz, p_Bvecz) =
                                background.Bz +
                                (d(c_Avecy, 0) - d(c_Avecx, 1)) * isg;
                        });
        }
    }

    for (MFIter mfi(state_mf); mfi.isValid(); ++mfi)
    {
        const Box &bx = use_afd ? mfi.tilebox() : mfi.growntilebox(ng_fill);
        const Array4<const Real> &state  = state_mf.const_array(mfi);
        const Array4<Real> &prim         = prim_mf.array(mfi);
        const Array4<const Real> &metric_arr = metric_mf.const_array(mfi);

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
                       // The physical (undensitized) B^i. Pass 2 multiplies by
                       // sqrt_det_gamma when it builds Bcons.
                       const Real sg = sqrt_det_gamma(
                           metric_at_cell(metric_arr, ix, iy, iz));
                       ComputeBFromA::curl(Az_along_y, Ay_along_z, Ax_along_z,
                                          Az_along_x, Ay_along_x, Ax_along_y,
                                          dx, sg, background, B_out,
                                          curl_centred);
                       prim(ix, iy, iz, p_Bvecx) = B_out[0];
                       prim(ix, iy, iz, p_Bvecy) = B_out[1];
                       prim(ix, iy, iz, p_Bvecz) = B_out[2];
                   });
    }

    // --- Pass 1b (AFD path only): fill the ghosts of B for the sweep.
    // FillBoundary handles the periodic and inter-box ghosts; those outside a
    // non-periodic boundary copy the nearest valid B, as
    // FIRST_ORDER_EXTRAPOLATION_BC does for Avec (see
    // Examples/Balsara/README.md for the resulting error). ---
    if (use_afd)
    {
        prim_mf.FillBoundary(geom.periodicity());

        const amrex::Box domain = geom.Domain();
        const amrex::GpuArray<int, 3> is_per{geom.isPeriodic(0),
                                             geom.isPeriodic(1),
                                             geom.isPeriodic(2)};
        const auto dom_lo = domain.smallEnd();
        const auto dom_hi = domain.bigEnd();
        for (MFIter mfi(prim_mf); mfi.isValid(); ++mfi)
        {
            const Box &gbx           = mfi.growntilebox(afd_reach_conserved);
            const Array4<Real> &prim = prim_mf.array(mfi);
            ParallelFor(gbx,
                        [=] AMREX_GPU_DEVICE(int ix, int iy, int iz) noexcept
                        {
                            int sx = ix;
                            int sy = iy;
                            int sz = iz;
                            bool ghost = false;
                            if (!is_per[0])
                            {
                                if (ix < dom_lo[0]) { sx = dom_lo[0]; ghost = true; }
                                else if (ix > dom_hi[0]) { sx = dom_hi[0]; ghost = true; }
                            }
                            if (!is_per[1])
                            {
                                if (iy < dom_lo[1]) { sy = dom_lo[1]; ghost = true; }
                                else if (iy > dom_hi[1]) { sy = dom_hi[1]; ghost = true; }
                            }
                            if (!is_per[2])
                            {
                                if (iz < dom_lo[2]) { sz = dom_lo[2]; ghost = true; }
                                else if (iz > dom_hi[2]) { sz = dom_hi[2]; ghost = true; }
                            }
                            if (ghost)
                            {
                                prim(ix, iy, iz, p_Bvecx) = prim(sx, sy, sz, p_Bvecx);
                                prim(ix, iy, iz, p_Bvecy) = prim(sx, sy, sz, p_Bvecy);
                                prim(ix, iy, iz, p_Bvecz) = prim(sx, sy, sz, p_Bvecz);
                            }
                        });
        }
    }

    if (b_nan_check)
    {
        auto *const nb = static_cast<unsigned long long *>(
            amrex::The_Managed_Arena()->alloc(2 * sizeof(unsigned long long)));
        nb[0] = 0;
        nb[1] = 0;
        for (MFIter mfi(prim_mf); mfi.isValid(); ++mfi)
        {
            const Box gbx            = mfi.growntilebox(ng_fill);
            const Box vbx            = mfi.validbox();
            const Array4<Real> &prim = prim_mf.array(mfi);
            ParallelFor(gbx,
                        [=] AMREX_GPU_DEVICE(int ix, int iy, int iz) noexcept
                        {
                            if (!std::isfinite(prim(ix, iy, iz, p_Bvecx)) ||
                                !std::isfinite(prim(ix, iy, iz, p_Bvecy)) ||
                                !std::isfinite(prim(ix, iy, iz, p_Bvecz)))
                            {
                                amrex::Gpu::Atomic::Add(
                                    nb + (vbx.contains(ix, iy, iz) ? 0 : 1),
                                    1ULL);
                            }
                        });
        }
        Gpu::streamSynchronize();
        amrex::Long c[2] = {static_cast<amrex::Long>(nb[0]),
                            static_cast<amrex::Long>(nb[1])};
        amrex::ParallelDescriptor::ReduceLongSum(c, 2);
        if (c[0] + c[1] > 0)
        {
            amrex::Print() << "b_nan_check dx=" << dx
                           << ": non-finite B in " << c[0]
                           << " valid and " << c[1] << " ghost cells\n";
        }
        amrex::The_Managed_Arena()->free(nb);
    }

    // `grmhd.b_growth_check = 1` (diagnostic): per call, the largest |B| in
    // valid cells with dens/sqrt(gamma) below 1e-6 (surface + atmosphere)
    // and overall, with the location of the former.
    int b_growth_check = 0;
    {
        amrex::ParmParse pp("grmhd");
        pp.query("b_growth_check", b_growth_check);
    }
    if (b_growth_check)
    {
        amrex::ReduceOps<amrex::ReduceOpMax, amrex::ReduceOpMax> rop;
        amrex::ReduceData<Real, Real> rdata(rop);
        for (MFIter mfi(prim_mf); mfi.isValid(); ++mfi)
        {
            const Box vbx                         = mfi.validbox();
            const Array4<const Real> &prim        = prim_mf.const_array(mfi);
            const Array4<const Real> &state       = state_mf.const_array(mfi);
            const Array4<const Real> &metric_arr  = metric_mf.const_array(mfi);
            rop.eval(vbx, rdata,
                     [=] AMREX_GPU_DEVICE(int ix, int iy, int iz)
                         -> amrex::GpuTuple<Real, Real>
                     {
                         const Real b2 = prim(ix, iy, iz, p_Bvecx) * prim(ix, iy, iz, p_Bvecx) +
                                         prim(ix, iy, iz, p_Bvecy) * prim(ix, iy, iz, p_Bvecy) +
                                         prim(ix, iy, iz, p_Bvecz) * prim(ix, iy, iz, p_Bvecz);
                         const Real sg = sqrt_det_gamma(metric_at_cell(metric_arr, ix, iy, iz));
                         const bool low = state(ix, iy, iz, c_dens) / sg < 1.0e-6;
                         return {low ? b2 : Real(0), b2};
                     });
        }
        auto r = rdata.value();
        Real v[2] = {std::sqrt(amrex::get<0>(r)), std::sqrt(amrex::get<1>(r))};
        amrex::ParallelDescriptor::ReduceRealMax(v, 2);
        // location of the low-density maximum (any one cell within 1e-12)
        auto *const lc = static_cast<unsigned long long *>(
            amrex::The_Managed_Arena()->alloc(sizeof(unsigned long long)));
        *lc = 0;
        const Real target2 = v[0] * v[0];
        const auto plo = geom.ProbLoArray();
        const auto phi = geom.ProbHiArray();
        for (MFIter mfi(prim_mf); mfi.isValid(); ++mfi)
        {
            const Box vbx                         = mfi.validbox();
            const Array4<const Real> &prim        = prim_mf.const_array(mfi);
            const Array4<const Real> &state       = state_mf.const_array(mfi);
            const Array4<const Real> &metric_arr  = metric_mf.const_array(mfi);
            ParallelFor(vbx, [=] AMREX_GPU_DEVICE(int ix, int iy, int iz) noexcept
            {
                const Real b2 = prim(ix, iy, iz, p_Bvecx) * prim(ix, iy, iz, p_Bvecx) +
                                prim(ix, iy, iz, p_Bvecy) * prim(ix, iy, iz, p_Bvecy) +
                                prim(ix, iy, iz, p_Bvecz) * prim(ix, iy, iz, p_Bvecz);
                const Real sg = sqrt_det_gamma(metric_at_cell(metric_arr, ix, iy, iz));
                const Real dd = state(ix, iy, iz, c_dens) / sg;
                if (target2 > 0 && dd < 1.0e-6 && b2 >= target2 * (1 - 1e-12) &&
                    amrex::Gpu::Atomic::Add(lc, 1ULL) == 0ULL)
                {
                    AMREX_DEVICE_PRINTF(
                        "bgrow_loc dx=%g x=(%g,%g,%g) |B|=%.4e D/sg=%.4e Psi=%.4e "
                        "rho=%.3e p=%.3e v=(%.3e,%.3e,%.3e)\n",
                        dx, (ix + 0.5) * dx - 0.5 * (plo[0] + phi[0]),
                        (iy + 0.5) * dx - 0.5 * (plo[1] + phi[1]),
                        (iz + 0.5) * dx - 0.5 * (plo[2] + phi[2]),
                        std::sqrt(b2), dd, state(ix, iy, iz, c_Psi),
                        prim(ix, iy, iz, p_rho), prim(ix, iy, iz, p_press),
                        prim(ix, iy, iz, p_velx), prim(ix, iy, iz, p_vely),
                        prim(ix, iy, iz, p_velz));
                }
            });
        }
        Gpu::streamSynchronize();
        amrex::The_Managed_Arena()->free(lc);
        amrex::Print() << "bgrow dx=" << dx << " max|B|(D/sg<1e-6)=" << v[0]
                       << " max|B|=" << v[1] << "\n";
    }

    // --- Pass 2 (device): con2prim, filling in prim_mf's
    // rho/press/eps/vel from state_mf's dens/scon/tau and the B just
    // computed. Now a real device kernel: Con2PrimIdealGas::recover
    // (unlike the RePrimAnd-backed engine this replaced) is
    // AMREX_GPU_HOST_DEVICE, so the plain-data Params are fetched ONCE
    // here on the host and captured by value into the ParallelFor lambda
    // below, calling the engine directly rather than through
    // GRHydroCon2Prim's own (host-only) recover(); see
    // planning/grete_reprimand_replacement_plan.md sec. 6/7. No seed is
    // built/passed: the bracketed root-find this engine wraps needs
    // none (see GRHydroCon2Prim.hpp). ---
    const Con2PrimIdealGas::Params c2p_params = con2prim.engine_params();

    // Counts, per call, genuine con2prim failures ([0]) and low-density
    // failures reset to the atmosphere in the valid boxes ([1]); see
    // Con2PrimIdealGas::recover_with_fallback. Same device-safe-counter
    // pattern as the AFD drop counters: a device lambda cannot call
    // amrex::Warning (host-only), so both are tallied atomically and
    // reported once, after the loop, instead of per-point.
    auto *const con2prim_counts = static_cast<unsigned long long *>(
        amrex::The_Managed_Arena()->alloc(3 * sizeof(unsigned long long)));
    con2prim_counts[0] = 0;
    con2prim_counts[1] = 0;
    con2prim_counts[2] = 0; // [2]: projected by grmhd.apply_cons_floors

    // `grmhd.apply_cons_floors`: project (dens, scon, tau) onto the
    // admissible cone (S^2 <= (dens + tau)^2, tau >= sqrt(gamma) B^2 / 2)
    // before con2prim (GRMHDPPLim::project_cons_admissible, after RAKI).
    bool apply_cons_floors = false;
    // `grmhd.c2p_debug = N`: print the first N genuine (dense / non-finite)
    // failures of each call with their position and state. Diagnostic.
    int c2p_debug = 0;
    {
        amrex::ParmParse pp("grmhd");
        pp.query("apply_cons_floors", apply_cons_floors);
        pp.query("c2p_debug", c2p_debug);
    }
    auto *const dbg_counter = static_cast<unsigned long long *>(
        amrex::The_Managed_Arena()->alloc(sizeof(unsigned long long)));
    *dbg_counter = 0;
    const auto prob_lo = geom.ProbLoArray();
    const auto prob_hi = geom.ProbHiArray();

    for (MFIter mfi(state_mf); mfi.isValid(); ++mfi)
    {
        const Box &bx                   = mfi.growntilebox(ng_fill);
        const Array4<const Real> &state = state_mf.const_array(mfi);
        const Array4<Real> &prim        = prim_mf.array(mfi);
        const Array4<const Real> &metric_arr = metric_mf.const_array(mfi);
        const Box valid_bx                     = mfi.validbox();
        const bool write_reset                 = cons_reset_mf != nullptr;
        const Array4<Real> cons_reset =
            write_reset ? cons_reset_mf->array(mfi) : Array4<Real>{};
        unsigned long long *const fail_counter  = con2prim_counts;
        unsigned long long *const reset_counter = con2prim_counts + 1;
        unsigned long long *const proj_counter  = con2prim_counts + 2;
        const bool floors                       = apply_cons_floors;
        const int dbg_max                       = c2p_debug;
        unsigned long long *const dbg_ctr       = dbg_counter;

        ParallelFor(
            bx, [=] AMREX_GPU_DEVICE(int ix, int iy, int iz) noexcept
            {
                const GRMHDConsState cons = cons_at_point(state, ix, iy, iz);
                const GRMetricState g = metric_at_cell(metric_arr, ix, iy, iz);
                const Real sg          = sqrt_det_gamma(g);

                const Real Bcons[3] = {prim(ix, iy, iz, p_Bvecx) * sg,
                                       prim(ix, iy, iz, p_Bvecy) * sg,
                                       prim(ix, iy, iz, p_Bvecz) * sg};

                GRMHDConsState cons_in = cons;
                const bool projected =
                    floors &&
                    GRMHDPPLim::project_cons_admissible(cons_in, Bcons, g);

                GRMHDPrimState result{};
                GRMHDConsState cons_atmo{};
                bool atmo_reset = false;
                const bool ok = Con2PrimIdealGas::recover_with_fallback(
                    c2p_params, cons_in, Bcons, g, result, cons_atmo,
                    atmo_reset);
                const bool in_valid = valid_bx.contains(ix, iy, iz);
                if (!ok)
                {
                    SotonAFDTotalFlux::soton_afd_bump(fail_counter);
                    if (dbg_max > 0 &&
                        amrex::Gpu::Atomic::Add(dbg_ctr, 1ULL) <
                            static_cast<unsigned long long>(dbg_max))
                    {
                        // domain-centre-relative coordinates
                        const Real x = (ix + 0.5) * dx -
                                       0.5 * (prob_lo[0] + prob_hi[0]);
                        const Real y = (iy + 0.5) * dx -
                                       0.5 * (prob_lo[1] + prob_hi[1]);
                        const Real z = (iz + 0.5) * dx -
                                       0.5 * (prob_lo[2] + prob_hi[2]);
                        AMREX_DEVICE_PRINTF(
                            "c2p_debug dx=%g x=(%g,%g,%g) valid=%d "
                            "D=%.6e tau=%.6e S=(%.4e,%.4e,%.4e) sg=%.6e "
                            "alpha=%.6e B=(%.3e,%.3e,%.3e) D/sg=%.6e\n",
                            dx, x, y, z, int(in_valid), cons.dens, cons.tau,
                            cons.sconx, cons.scony, cons.sconz, sg, g.alpha,
                            Bcons[0], Bcons[1], Bcons[2], cons.dens / sg);
                    }
                }
                if (projected && in_valid)
                    SotonAFDTotalFlux::soton_afd_bump(proj_counter);
                if (atmo_reset && in_valid)
                    SotonAFDTotalFlux::soton_afd_bump(reset_counter);
                // cons_atmo is the projected state, or the atmosphere's
                // after a reset.
                if ((atmo_reset || projected) && in_valid)
                {
                    if (write_reset)
                    {
                        cons_reset(ix, iy, iz, c_dens)  = cons_atmo.dens;
                        cons_reset(ix, iy, iz, c_sconx) = cons_atmo.sconx;
                        cons_reset(ix, iy, iz, c_scony) = cons_atmo.scony;
                        cons_reset(ix, iy, iz, c_sconz) = cons_atmo.sconz;
                        cons_reset(ix, iy, iz, c_tau)   = cons_atmo.tau;
                    }
                }

                prim(ix, iy, iz, p_rho)   = result.rho;
                prim(ix, iy, iz, p_press) = result.press;
                prim(ix, iy, iz, p_eps)   = result.eps;
                prim(ix, iy, iz, p_velx)  = result.velx;
                prim(ix, iy, iz, p_vely)  = result.vely;
                prim(ix, iy, iz, p_velz)  = result.velz;
                // Bx,By,Bz keep the values from pass 1.
            });
    }

    amrex::Gpu::streamSynchronize();
    long counts[3] = {static_cast<long>(con2prim_counts[0]),
                      static_cast<long>(con2prim_counts[1]),
                      static_cast<long>(con2prim_counts[2])};
    amrex::The_Managed_Arena()->free(con2prim_counts);
    amrex::The_Managed_Arena()->free(dbg_counter);
    amrex::ParallelDescriptor::ReduceLongSum(counts, 3);
    if (counts[2] != 0)
    {
        amrex::Print() << "GRMHD_RecoverPrimitives: projected " << counts[2]
                       << " point(s) onto the admissible cone "
                          "(grmhd.apply_cons_floors)\n";
    }
    if (counts[0] != 0)
    {
        amrex::Print() << "GRMHD_RecoverPrimitives: con2prim failed and could "
                          "not be corrected at "
                       << counts[0]
                       << " grid point(s) (dense or non-finite state).\n";
    }
    if (counts[1] != 0)
    {
        amrex::Print() << "GRMHD_RecoverPrimitives: con2prim failed at "
                       << counts[1]
                       << " low-density point(s); reset to atmosphere\n";
    }
}

void GRMHD_ComputeRHS(const amrex::MultiFab &state_mf, amrex::MultiFab &prim_mf,
                      amrex::MultiFab &rhs_mf, const amrex::MultiFab &metric_mf,
                      const amrex::MultiFab &curv_mf, const amrex::Geometry &geom,
                      const GRHydroCon2Prim &con2prim, amrex::Real dx,
                      amrex::Real xi_damping, amrex::Real adiabatic_gamma,
                      bool use_soton_afd)
{
    // Fluid scheme: true for SotonAFDFluid, false for the legacy
    // GRMHDSweepDirection.
    const bool use_afd = use_soton_afd || soton_afd_selected_by_params();

    // `grmhd.afd_force_minmod`: forces the AFD sweep to a 1st-order TVD
    // MINMOD reconstruction instead of WENO(5,3), for diagnosing/bypassing
    // AFD-specific instabilities. Read once here so it is in scope for, and
    // captured by, the Pass 3 ParallelFor's [=] lambda.
    bool force_minmod = false;
    {
        amrex::ParmParse pp("grmhd");
        pp.query("afd_force_minmod", force_minmod);
    }

    // `grmhd.A_scheme`: "raki" (default) evolves Avec/Psi as RAKI does,
    // gauge HLLE + AFD correction inside the AFD sweep, B_jump upwind
    // dissipation of the transverse A transport, and the induction source
    // (alpha v - beta) x (sqrt(gamma) B). "central" uses central AFD
    // derivatives of the gauge terms and E = -v_low x B without dissipation;
    // grid-scale A modes then grow at a stellar surface.
    bool A_raki = true;
    {
        amrex::ParmParse pp("grmhd");
        std::string A_scheme = "raki";
        pp.query("A_scheme", A_scheme);
        if (A_scheme == "central") A_raki = false;
        else if (A_scheme != "raki")
            amrex::Abort("grmhd.A_scheme must be raki or central");
        if (A_raki && !use_afd)
            amrex::Abort("grmhd.A_scheme=raki needs the AFD sweep");
    }

    // AFD correction-drop counters, in memory the kernel can reach on either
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

    // `grmhd.use_density_pplim`: density positivity limiter on the AFD
    // fluxes (GRMHDPPLim.hpp, after RAKI). Needs the level's full step
    // (GRMHD_SetPPLimTimestep) and an SSP integrator, which
    // GRMHDAmrLevel::advance enforces (grmhd.rk_order = 3).
    GRMHDPPLim::Options pplim{};
    {
        amrex::ParmParse pp("grmhd");
        pp.query("use_density_pplim", pplim.enabled);
        pp.query("pplim_density_floor", pplim.floor);
        pplim.dimensions = AMREX_SPACEDIM;
        pp.query("pplim_dimensions", pplim.dimensions);
    }
    GRMHDPPLim::Counters *pp_counters = nullptr;
    if (pplim.enabled)
    {
        if (!use_afd)
            amrex::Abort("grmhd.use_density_pplim needs the Soton AFD fluid "
                         "path (grmhd.use_soton_afd = 1)");
        if (!(g_pplim_dt > 0.0))
            amrex::Abort("grmhd.use_density_pplim: no timestep set -- the "
                         "level class must call GRMHD_SetPPLimTimestep "
                         "(GRMHDAmrLevel::advance does)");
        pplim.dt    = g_pplim_dt;
        pp_counters = static_cast<GRMHDPPLim::Counters *>(
            amrex::The_Managed_Arena()->alloc(sizeof(GRMHDPPLim::Counters)));
        *pp_counters = GRMHDPPLim::Counters{};
    }

    // Passes 1, 1b and 2.
    GRMHD_RecoverPrimitives(state_mf, prim_mf, metric_mf, geom, con2prim, dx,
                            use_soton_afd);


    // `grmhd.probe_rate = r` (diagnostic): print, per call, up to 6 valid
    // cells above the atmosphere (D/sqrt(gamma) > 1e-7) whose tau changes
    // faster than r*(D+tau) per unit time, with the flux and source parts.
    Real probe_rate = 0.0;
    {
        amrex::ParmParse pp("grmhd");
        pp.query("probe_rate", probe_rate);
    }
    auto *const probe_ctr = static_cast<unsigned long long *>(
        amrex::The_Managed_Arena()->alloc(sizeof(unsigned long long)));
    *probe_ctr = 0;
    const auto probe_lo = geom.ProbLoArray();
    const auto probe_hi = geom.ProbHiArray();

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
        const Real prate                     = probe_rate;
        unsigned long long *const pctr       = probe_ctr;
        const auto plo                       = probe_lo;
        const auto phi                       = probe_hi;
        GRMHDPPLim::Counters *const pp_ctr = pp_counters;

        ParallelFor(
            bx, [=] AMREX_GPU_DEVICE(int ix, int iy, int iz) noexcept
            {
                Real rhs_fluid[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
                Real rhs_pot[4]   = {0.0, 0.0, 0.0, 0.0};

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
                        // Cell-centred B^i from passes 1 and 1b.
                        auto bcached_at =
                            [&](int off) -> SotonAFDTotalFlux::SotonAFDBField
                        {
                            const int di = (direction == 0) ? off : 0;
                            const int dj = (direction == 1) ? off : 0;
                            const int dk = (direction == 2) ? off : 0;
                            SotonAFDTotalFlux::SotonAFDBField b{};
                            b.B[0] = prim(ix + di, iy + dj, iz + dk, p_Bvecx);
                            b.B[1] = prim(ix + di, iy + dj, iz + dk, p_Bvecy);
                            b.B[2] = prim(ix + di, iy + dj, iz + dk, p_Bvecz);
                            return b;
                        };
                        const Real dxv[3] = {dx, dx, dx};
                        SotonAFDFluid::add_flux_divergence(
                            direction, dxv, prim_at, cons_at, pot_at,
                            bcached_at, metric_off_at, adiabatic_gamma,
                            force_minmod, rhs_fluid, counters, pplim,
                            pp_ctr, A_raki ? rhs_pot : nullptr);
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

                // add_geometric_sources returns the undensitized sources;
                // the conserved variables are densitized, so multiply by
                // sqrt(gamma).
                const Real sqrtg0 = sqrt_det_gamma(g0);

                if (A_raki)
                {
                    // Induction source (V x Btilde)_i, V = alpha v - beta
                    // (raki_induction::ideal_mhd_source), and Psi damping.
                    const Real Vv[3] = {g0.alpha * prim0.velx - g0.betax,
                                        g0.alpha * prim0.vely - g0.betay,
                                        g0.alpha * prim0.velz - g0.betaz};
                    const Real sg  = sqrt_det_gamma(g0);
                    const Real Bt[3] = {sg * prim0.Bx, sg * prim0.By, sg * prim0.Bz};
                    rhs(ix, iy, iz, c_Avecx) = rhs_pot[0] + Vv[1] * Bt[2] - Vv[2] * Bt[1];
                    rhs(ix, iy, iz, c_Avecy) = rhs_pot[1] + Vv[2] * Bt[0] - Vv[0] * Bt[2];
                    rhs(ix, iy, iz, c_Avecz) = rhs_pot[2] + Vv[0] * Bt[1] - Vv[1] * Bt[0];
                    rhs(ix, iy, iz, c_Psi) =
                        rhs_pot[3] - xi_damping * g0.alpha * state(ix, iy, iz, c_Psi);
                }
                rhs(ix, iy, iz, c_dens)  = rhs_fluid[0];
                rhs(ix, iy, iz, c_sconx) = rhs_fluid[1] + sqrtg0 * rhs_sources[0];
                rhs(ix, iy, iz, c_scony) = rhs_fluid[2] + sqrtg0 * rhs_sources[1];
                rhs(ix, iy, iz, c_sconz) = rhs_fluid[3] + sqrtg0 * rhs_sources[2];
                rhs(ix, iy, iz, c_tau)   = rhs_fluid[4] + sqrtg0 * rhs_sources[3];
                if (prate > 0.0)
                {
                    const Real Dc = state(ix, iy, iz, c_dens);
                    const Real tc = state(ix, iy, iz, c_tau);
                    const Real rt = rhs(ix, iy, iz, c_tau);
                    if (Dc / sqrtg0 > 1.0e-7 &&
                        amrex::Math::abs(rt) > prate * (Dc + amrex::Math::abs(tc)) &&
                        amrex::Gpu::Atomic::Add(pctr, 1ULL) < 6ULL)
                    {
                        const Real x = (ix + 0.5) * dx - 0.5 * (plo[0] + phi[0]);
                        const Real y = (iy + 0.5) * dx - 0.5 * (plo[1] + phi[1]);
                        const Real z = (iz + 0.5) * dx - 0.5 * (plo[2] + phi[2]);
                        AMREX_DEVICE_PRINTF(
                            "probe dx=%g x=(%g,%g,%g) D=%.4e tau=%.4e "
                            "rhs_tau=%.4e flux=%.4e src=%.4e rhs_D=%.4e "
                            "rho=%.4e p=%.4e v=(%.3e,%.3e,%.3e) "
                            "B=(%.3e,%.3e,%.3e)\n",
                            dx, x, y, z, Dc, tc, rt, rhs_fluid[4],
                            sqrtg0 * rhs_sources[3], rhs(ix, iy, iz, c_dens),
                            prim0.rho, prim0.press, prim0.velx, prim0.vely,
                            prim0.velz, prim0.Bx, prim0.By, prim0.Bz);
                    }
                }
            });
    }

    // --- Pass 4 (device): vector/scalar-potential RHS (A_scheme=central). ---
    for (MFIter mfi(state_mf); !A_raki && mfi.isValid(); ++mfi)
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

    // `grmhd.A_ko_sigma = s` (default 0 = off): 6th-order Kreiss-Oliger
    // dissipation on Avec and Psi, rhs += s/(64 dx) * sum_dir D^6 f. The
    // cell-centred A/Psi system with a pointwise E has no other damping of
    // grid-scale modes. Stencil +-3 (inside num_ghosts).
    Real A_ko_sigma = 0.0;
    {
        amrex::ParmParse pp("grmhd");
        pp.query("A_ko_sigma", A_ko_sigma);
    }
    if (A_ko_sigma > 0.0)
    {
        const Real fac = A_ko_sigma / (64.0 * dx);
        for (MFIter mfi(state_mf); mfi.isValid(); ++mfi)
        {
            const Box &bx                   = mfi.tilebox();
            const Array4<const Real> &state = state_mf.const_array(mfi);
            const Array4<Real> &rhs         = rhs_mf.array(mfi);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE(int ix, int iy, int iz) noexcept
            {
                const int comps[4] = {c_Avecx, c_Avecy, c_Avecz, c_Psi};
                for (int c : comps)
                {
                    Real d = 0.0;
                    for (int dir = 0; dir < 3; ++dir)
                    {
                        const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
                        auto f = [&](int o)
                        { return state(ix + o * di, iy + o * dj, iz + o * dk, c); };
                        d += (f(-3) + f(3)) - 6.0 * (f(-2) + f(2)) +
                             15.0 * (f(-1) + f(1)) - 20.0 * f(0);
                    }
                    rhs(ix, iy, iz, c) += fac * d;
                }
            });
        }
    }

    if (pp_counters != nullptr)
    {
        amrex::Gpu::streamSynchronize();
        long c[3] = {static_cast<long>(pp_counters->limited_faces),
                     static_cast<long>(pp_counters->cfl_failures),
                     static_cast<long>(pp_counters->other_failures)};
        amrex::The_Managed_Arena()->free(pp_counters);
        amrex::ParallelDescriptor::ReduceLongSum(c, 3);
        if (c[1] != 0)
            amrex::Abort("grmhd.use_density_pplim: q * a > 1 at " +
                         std::to_string(c[1]) +
                         " face(s), q = 2 * ndim * dt / dx. Reduce "
                         "evolution.dt_multiplier to <= 1 / (2 * ndim)");
        if (c[2] != 0)
            amrex::Abort("grmhd.use_density_pplim: no admissible flux blend "
                         "at " +
                         std::to_string(c[2]) +
                         " face(s) (the first-order update itself leaves "
                         "dens below grmhd.pplim_density_floor, or the "
                         "input is not finite)");
        if (c[0] != 0)
            amrex::Print() << "GRMHD_ComputeRHS: density PP limiter blended "
                           << c[0] << " face(s)\n";
    }

    // --- AFD correction-drop counters: printed whenever they are non-zero,
    // since each drop lowers the local order. ---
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

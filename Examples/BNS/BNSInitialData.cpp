/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#include "BNSInitialData.hpp"

#include "BNSDecomposition.hpp"
#include "ColdPolytropeEOS.hpp"
#include "ComputeBFromA.hpp"
#include "GammaCalculator.hpp"
#include "GRHydroPrimVariables.hpp"
#include "GRMHDExternal.hpp"
#include "GRMHDRHS.hpp" // gm_*, gk_*, GRMHD_BackgroundField()
#include "LoreneBinNSReader.hpp"
#include "LoreneUnits.hpp"
#include "StateVariables.hpp" // c_* (CCZ4 + matter), p_*

#include <AMReX.H>
#include <AMReX_MFIter.H>

#include <cmath>
#include <vector>

using namespace amrex;

//! See BNSInitialData.hpp for the data-flow overview.  Eight steps:
//!   1. per-box LORENE Bin_NS spectral interpolation over the grown tile
//!   2. ADM -> CCZ4 conformal decomposition (bns::ccz4_from_adm)
//!   3. write CCZ4 evolved state + primitive rho/press/eps/vel
//!   4. seed poloidal vector potential Avec (bns::seed_vector_potential)
//!   5. FillBoundary(h_ij ghosts) then Gamma^i by finite difference
//!      (GRTeclyn GammaCalculator)
//!   6. B^i = background + curl(Avec)/sqrt(det gamma)  (ComputeBFromA::curl)
//!   7. extract physical ADM metric/curvature for con2prim
//!   8. host prim2con (GRHydroCon2Prim::to_conserved) -> dens/scon/tau
void BNSInitialData::fill_level(const params_t &pp,
                                const bns::SeedFieldParams &seed,
                                MultiFab &state, MultiFab &prim,
                                MultiFab &metric, MultiFab &curv,
                                const Geometry &geom, GRHydroCon2Prim &c2p)
{
    const Real dx = geom.CellSize(0);
    const double cu = bns::LoreneUnits::coord_unit; // code length -> km
    const bns::ColdPolytropeEOS eos{pp.eos_k, pp.eos_gamma};
    const std::array<Real, 3> centre = pp.centre;

    // ---------------------------------------------------------------
    // Resolve P_cut against the LORENE central pressure once, if the
    // params gave a fraction rather than an absolute cutoff.
    // ---------------------------------------------------------------
    bns::SeedFieldParams sf = seed;
    if (sf.P_cut_is_frac)
    {
        double xc[1] = {sf.two_NS_along_x ? sf.x_c1 * cu : 0.0};
        double yc[1] = {0.0};
        double zc[1] = {0.0};
        const bns::LoreneBinNSData rc =
            bns::read_lorene_bin_ns(1, xc, yc, zc, pp.id_file.c_str());
        const double rho_c = rc.nbar[0] / bns::LoreneUnits::rho_unit;
        sf.P_cut         = sf.P_cut * eos.press(rho_c);
        sf.P_cut_is_frac = false;
    }

    // If the BNS star centres were not overridden, derive them from the
    // file's separation (dist_mass is in km).
    if (sf.two_NS_along_x && sf.x_c1 == 0.0 && sf.x_c2 == 0.0)
    {
        double x0[1] = {0.0};
        double y0[1] = {0.0};
        double z0[1] = {0.0};
        const bns::LoreneBinNSData r0 =
            bns::read_lorene_bin_ns(1, x0, y0, z0, pp.id_file.c_str());
        const double half = 0.5 * r0.dist_mass / cu; // km -> code units
        sf.x_c1 = -half;
        sf.x_c2 = half;
    }

    // ---------------------------------------------------------------
    // One-shot diagnostic (first fill_level call only, rank 0): echo the
    // system-level metadata LORENE hands back when the Bin_NS file is
    // read (orbital frequency, separation, masses, per-star radii and
    // the resulting star centres in this run's grid), so the initial
    // data can be sanity-checked once. Never printed again after the
    // first call, and no per-point field table.
    // ---------------------------------------------------------------
    static std::once_flag s_bns_id_probe_once;
    std::call_once(s_bns_id_probe_once,
                   [&]
                   {
                       if (amrex::ParallelDescriptor::MyProc() != 0)
                           return;

                       double o[1] = {0.0};
                       const bns::LoreneBinNSData m0 = bns::read_lorene_bin_ns(
                           1, o, o, o, pp.id_file.c_str());
                       const double half = 0.5 * m0.dist_mass / cu; // code units
                       const double r1 = std::max({m0.rad1_x_comp, m0.rad1_y,
                                                   m0.rad1_z, m0.rad1_x_opp}) /
                                         cu;
                       const double r2 = std::max({m0.rad2_x_comp, m0.rad2_y,
                                                   m0.rad2_z, m0.rad2_x_opp}) /
                                         cu;

                       amrex::Print()
                           << "\n==== BNS LORENE initial data (one-shot probe) ===="
                           << "\n  id_file        : " << pp.id_file
                           << "\n  omega          : " << m0.omega
                           << " rad/s        (orbital angular frequency)"
                           << "\n  dist / dist_m  : " << m0.dist << " / "
                           << m0.dist_mass << " km"
                           << "\n  half-sep       : " << half
                           << " code length  (" << 0.5 * m0.dist_mass << " km)"
                           << "\n  M_b (1 / 2)    : " << m0.mass1_b << " / "
                           << m0.mass2_b << " Msun"
                           << "\n  M_ADM / J      : " << m0.mass_adm << " Msun  / "
                           << m0.angu_mom
                           << "\n  R_star (1 / 2) : " << r1 << " / " << r2
                           << " code length"
                           << "\n  poly 1 (G,K)   : " << m0.gamma_poly1 << " / "
                           << m0.kappa_poly1
                           << "\n  poly 2 (G,K)   : " << m0.gamma_poly2 << " / "
                           << m0.kappa_poly2
                           << "\n  eos used here  : gamma=" << pp.eos_gamma
                           << "  k=" << pp.eos_k << "  rho_atmo=" << pp.rho_atmo
                           << "\n  star 1 centre  : (" << sf.x_c1 << ", 0, 0)"
                           << " code  (" << sf.x_c1 * cu << " km)"
                           << "\n  star 2 centre  : (" << sf.x_c2 << ", 0, 0)"
                           << " code  (" << sf.x_c2 * cu << " km)"
                           << "\n==== end BNS LORENE probe ====\n\n";
                   });

    // ---------------------------------------------------------------
    // Box loop 1: LORENE read + ADM->CCZ4 + primitives + seed Avec.
    // Host-only: the LORENE bridge returns std::vector, so a plain
    // nested loop (as in TOVLevel::initData), not amrex::ParallelFor.
    // ---------------------------------------------------------------
    for (MFIter mfi(state); mfi.isValid(); ++mfi)
    {
        const Box &bx = mfi.growntilebox(state.nGrow());
        const auto lo = bx.smallEnd();
        const auto hi = bx.bigEnd();
        const int np  = static_cast<int>(bx.numPts());

        std::vector<double> xx(np), yy(np), zz(np);
        int q = 0;
        for (int iz = lo[2]; iz <= hi[2]; ++iz)
            for (int iy = lo[1]; iy <= hi[1]; ++iy)
                for (int ix = lo[0]; ix <= hi[0]; ++ix, ++q)
                {
                    xx[q] = ((ix + 0.5) * dx + geom.ProbLo(0) - centre[0]) * cu;
                    yy[q] = ((iy + 0.5) * dx + geom.ProbLo(1) - centre[1]) * cu;
                    zz[q] = ((iz + 0.5) * dx + geom.ProbLo(2) - centre[2]) * cu;
                }

        const bns::LoreneBinNSData d = bns::read_lorene_bin_ns(
            np, xx.data(), yy.data(), zz.data(), pp.id_file.c_str());
        AMREX_ALWAYS_ASSERT(d.np == np);

        const Array4<Real> &s  = state.array(mfi);
        const Array4<Real> &pr = prim.array(mfi);

        q = 0;
        for (int iz = lo[2]; iz <= hi[2]; ++iz)
            for (int iy = lo[1]; iy <= hi[1]; ++iy)
                for (int ix = lo[0]; ix <= hi[0]; ++ix, ++q)
                {
                    const bns::ADMPoint adm = bns::adm_from_lorene(d, q);
                    const bns::CCZ4Point c  = bns::ccz4_from_adm(adm);
                    const bns::PrimPoint pm =
                        bns::prim_from_lorene(d, q, eos, pp.rho_atmo);

                    s(ix, iy, iz, c_chi)    = c.chi;
                    s(ix, iy, iz, c_h11)    = c.h.xx;
                    s(ix, iy, iz, c_h12)    = c.h.xy;
                    s(ix, iy, iz, c_h13)    = c.h.xz;
                    s(ix, iy, iz, c_h22)    = c.h.yy;
                    s(ix, iy, iz, c_h23)    = c.h.yz;
                    s(ix, iy, iz, c_h33)    = c.h.zz;
                    s(ix, iy, iz, c_lapse)  = c.lapse;
                    s(ix, iy, iz, c_shift1) = c.shift1;
                    s(ix, iy, iz, c_shift2) = c.shift2;
                    s(ix, iy, iz, c_shift3) = c.shift3;
                    s(ix, iy, iz, c_K)      = c.Ktrace;
                    s(ix, iy, iz, c_A11)    = c.A.xx;
                    s(ix, iy, iz, c_A12)    = c.A.xy;
                    s(ix, iy, iz, c_A13)    = c.A.xz;
                    s(ix, iy, iz, c_A22)    = c.A.yy;
                    s(ix, iy, iz, c_A23)    = c.A.yz;
                    s(ix, iy, iz, c_A33)    = c.A.zz;
                    s(ix, iy, iz, c_Theta)  = 0.0;
                    s(ix, iy, iz, c_Gamma1) = 0.0; // provisional; step 5
                    s(ix, iy, iz, c_Gamma2) = 0.0;
                    s(ix, iy, iz, c_Gamma3) = 0.0;

                    pr(ix, iy, iz, p_rho)   = pm.rho;
                    pr(ix, iy, iz, p_press) = pm.press;
                    pr(ix, iy, iz, p_eps)   = pm.eps;
                    pr(ix, iy, iz, p_velx)  = pm.velx;
                    pr(ix, iy, iz, p_vely)  = pm.vely;
                    pr(ix, iy, iz, p_velz)  = pm.velz;
                    pr(ix, iy, iz, p_Bvecx) = 0.0;
                    pr(ix, iy, iz, p_Bvecy) = 0.0;
                    pr(ix, iy, iz, p_Bvecz) = 0.0;

                    // Seed vector potential: coords measured from the
                    // domain centre, in code units (not km).
                    const double xc =
                        (ix + 0.5) * dx + geom.ProbLo(0) - centre[0];
                    const double yc =
                        (iy + 0.5) * dx + geom.ProbLo(1) - centre[1];
                    const double zc =
                        (iz + 0.5) * dx + geom.ProbLo(2) - centre[2];
                    double ax = 0.0;
                    double ay = 0.0;
                    double az = 0.0;
                    bns::seed_vector_potential(sf, xc, yc, zc, pm.press, pm.rho,
                                               ax, ay, az);
                    s(ix, iy, iz, c_Avecx) = ax;
                    s(ix, iy, iz, c_Avecy) = ay;
                    s(ix, iy, iz, c_Avecz) = az;
                    s(ix, iy, iz, c_Psi)   = 0.0;
                }
    }

    // ---------------------------------------------------------------
    // Step 5: h_ij ghosts for the Gamma^i finite difference and the
    // curl stencil, then Gamma^i = chris^i via GRTeclyn's
    // GammaCalculator (operator()(ix,iy,iz,state)).
    // ---------------------------------------------------------------
    state.FillBoundary(geom.periodicity());
    {
        const GammaCalculator<FourthOrderDerivatives> gamma_calc(dx);
        for (MFIter mfi(state); mfi.isValid(); ++mfi)
        {
            const Box &bx           = mfi.tilebox();
            const Array4<Real> s_arr = state.array(mfi);
            ParallelFor(bx,
                        [=] AMREX_GPU_DEVICE(int ix, int iy, int iz) noexcept
                        { gamma_calc(ix, iy, iz, s_arr); });
        }
        Gpu::streamSynchronize();
        state.FillBoundary(geom.periodicity());
    }

    // ---------------------------------------------------------------
    // Step 6: B^i = background + [ijk] d_j A_k / sqrt(det gamma).
    // sqrt(det gamma) = 1/(chi*sqrt(chi)) for the CCZ4 conformal
    // decomposition (det h = 1).  Identical call pattern to
    // TOVLevel::initData / OTVortexLevel::initData.
    // ---------------------------------------------------------------
    const ComputeBFromA::BackgroundField background = GRMHD_BackgroundField();
    const bool curl_c = ComputeBFromA::centred_from_params();
    for (MFIter mfi(state); mfi.isValid(); ++mfi)
    {
        const Box &bx               = mfi.growntilebox(2);
        const Array4<const Real> &s = state.const_array(mfi);
        const Array4<Real> &pr      = prim.array(mfi);
        ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int ix, int iy, int iz) noexcept
            {
                constexpr int nS = ComputeBFromA::stencil_size;
                constexpr int cS = ComputeBFromA::stencil_centre;
                Real Az_y[nS];
                Real Ay_z[nS];
                Real Ax_z[nS];
                Real Az_x[nS];
                Real Ay_x[nS];
                Real Ax_y[nS];
                for (int o = -cS; o < nS - cS; ++o)
                {
                    Az_y[o + cS] = s(ix, iy + o, iz, c_Avecz);
                    Ay_z[o + cS] = s(ix, iy, iz + o, c_Avecy);
                    Ax_z[o + cS] = s(ix, iy, iz + o, c_Avecx);
                    Az_x[o + cS] = s(ix + o, iy, iz, c_Avecz);
                    Ay_x[o + cS] = s(ix + o, iy, iz, c_Avecy);
                    Ax_y[o + cS] = s(ix, iy + o, iz, c_Avecx);
                }
                const Real chi            = s(ix, iy, iz, c_chi);
                const Real sqrt_det_gamma = Real(1.0) / (chi * std::sqrt(chi));
                Real B_out[3];
                ComputeBFromA::curl(Az_y, Ay_z, Ax_z, Az_x, Ay_x, Ax_y, dx,
                                    sqrt_det_gamma, background, B_out,
                                    curl_c);
                pr(ix, iy, iz, p_Bvecx) = B_out[0];
                pr(ix, iy, iz, p_Bvecy) = B_out[1];
                pr(ix, iy, iz, p_Bvecz) = B_out[2];
            });
    }
    Gpu::streamSynchronize();

    // ---------------------------------------------------------------
    // Step 7: physical (non-conformal) ADM metric + extrinsic curvature
    // for con2prim, the exact algebra of
    // TOVLevel::extract_adm_metric (lines 47-92).
    // ---------------------------------------------------------------
    for (MFIter mfi(state); mfi.isValid(); ++mfi)
    {
        const Box &bx               = mfi.growntilebox(prim.nGrow());
        const Array4<const Real> &s = state.const_array(mfi);
        const Array4<Real> &m       = metric.array(mfi);
        const Array4<Real> &k       = curv.array(mfi);
        ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int ix, int iy, int iz) noexcept
            {
                const Real chi = s(ix, iy, iz, c_chi);
                const Real K   = s(ix, iy, iz, c_K);

                m(ix, iy, iz, gm_alpha) = s(ix, iy, iz, c_lapse);
                m(ix, iy, iz, gm_betax) = s(ix, iy, iz, c_shift1);
                m(ix, iy, iz, gm_betay) = s(ix, iy, iz, c_shift2);
                m(ix, iy, iz, gm_betaz) = s(ix, iy, iz, c_shift3);
                m(ix, iy, iz, gm_gxx)   = s(ix, iy, iz, c_h11) / chi;
                m(ix, iy, iz, gm_gxy)   = s(ix, iy, iz, c_h12) / chi;
                m(ix, iy, iz, gm_gxz)   = s(ix, iy, iz, c_h13) / chi;
                m(ix, iy, iz, gm_gyy)   = s(ix, iy, iz, c_h22) / chi;
                m(ix, iy, iz, gm_gyz)   = s(ix, iy, iz, c_h23) / chi;
                m(ix, iy, iz, gm_gzz)   = s(ix, iy, iz, c_h33) / chi;

                k(ix, iy, iz, gk_Kxx) =
                    (s(ix, iy, iz, c_A11) + (K / 3.0) * s(ix, iy, iz, c_h11)) /
                    chi;
                k(ix, iy, iz, gk_Kxy) =
                    (s(ix, iy, iz, c_A12) + (K / 3.0) * s(ix, iy, iz, c_h12)) /
                    chi;
                k(ix, iy, iz, gk_Kxz) =
                    (s(ix, iy, iz, c_A13) + (K / 3.0) * s(ix, iy, iz, c_h13)) /
                    chi;
                k(ix, iy, iz, gk_Kyy) =
                    (s(ix, iy, iz, c_A22) + (K / 3.0) * s(ix, iy, iz, c_h22)) /
                    chi;
                k(ix, iy, iz, gk_Kyz) =
                    (s(ix, iy, iz, c_A23) + (K / 3.0) * s(ix, iy, iz, c_h23)) /
                    chi;
                k(ix, iy, iz, gk_Kzz) =
                    (s(ix, iy, iz, c_A33) + (K / 3.0) * s(ix, iy, iz, c_h33)) /
                    chi;
            });
    }
    Gpu::streamSynchronize();

    // ---------------------------------------------------------------
    // Step 8: host prim2con, identical to
    // TOVLevel::initData lines 189-239.
    // ---------------------------------------------------------------
    for (MFIter mfi(state); mfi.isValid(); ++mfi)
    {
        const Box &bx = mfi.tilebox();
        const auto lo = bx.smallEnd();
        const auto hi = bx.bigEnd();
        const Array4<Real> &s        = state.array(mfi);
        const Array4<const Real> &pr = prim.const_array(mfi);
        const Array4<const Real> &m  = metric.const_array(mfi);
        for (int iz = lo[2]; iz <= hi[2]; ++iz)
            for (int iy = lo[1]; iy <= hi[1]; ++iy)
                for (int ix = lo[0]; ix <= hi[0]; ++ix)
                {
                    GRMHDPrimState pv{};
                    pv.rho   = pr(ix, iy, iz, p_rho);
                    pv.press = pr(ix, iy, iz, p_press);
                    pv.eps   = pr(ix, iy, iz, p_eps);
                    pv.velx  = pr(ix, iy, iz, p_velx);
                    pv.vely  = pr(ix, iy, iz, p_vely);
                    pv.velz  = pr(ix, iy, iz, p_velz);
                    pv.Bx    = pr(ix, iy, iz, p_Bvecx);
                    pv.By    = pr(ix, iy, iz, p_Bvecy);
                    pv.Bz    = pr(ix, iy, iz, p_Bvecz);

                    GRMetricState g{};
                    g.alpha = m(ix, iy, iz, gm_alpha);
                    g.betax = m(ix, iy, iz, gm_betax);
                    g.betay = m(ix, iy, iz, gm_betay);
                    g.betaz = m(ix, iy, iz, gm_betaz);
                    g.gxx   = m(ix, iy, iz, gm_gxx);
                    g.gxy   = m(ix, iy, iz, gm_gxy);
                    g.gxz   = m(ix, iy, iz, gm_gxz);
                    g.gyy   = m(ix, iy, iz, gm_gyy);
                    g.gyz   = m(ix, iy, iz, gm_gyz);
                    g.gzz   = m(ix, iy, iz, gm_gzz);

                    GRMHDConsState cons{};
                    Real Bcons[3];
                    c2p.to_conserved(pv, g, cons, Bcons);

                    s(ix, iy, iz, c_dens)  = cons.dens;
                    s(ix, iy, iz, c_sconx) = cons.sconx;
                    s(ix, iy, iz, c_scony) = cons.scony;
                    s(ix, iy, iz, c_sconz) = cons.sconz;
                    s(ix, iy, iz, c_tau)   = cons.tau;
                }
    }
}

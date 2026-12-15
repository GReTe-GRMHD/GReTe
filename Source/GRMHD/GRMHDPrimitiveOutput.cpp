/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#include "GRMHDPrimitiveOutput.hpp"

#include "ComputeBFromA.hpp"
#include "Con2PrimMethodParam.hpp"
#include "GRHydroCon2Prim.hpp"
#include "GRHydroPrimVariables.hpp"
#include "GRMHDRHS.hpp"
#include "GRParmParse.hpp"
#include "StateVariables.hpp"

#include <AMReX_AmrLevel.H>
#include <AMReX_Derive.H>
#include <AMReX_Gpu.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>
#include <AMReX_StateDescriptor.H>

#include <algorithm>
#include <cmath>
#include <limits>

using namespace amrex;

namespace
{
GRHydroCon2Prim::Params output_con2prim_params()
{
    GRParmParse pp;
    GRHydroCon2Prim::Params params;
    pp.get("con2prim_gamma_ideal", params.gamma_ideal);
    pp.get("con2prim_rho_atmo", params.rho_atmo);
    pp.get("con2prim_rho_strict", params.rho_strict);
    pp.get("con2prim_z_lim", params.z_lim);
    pp.get("con2prim_b_lim", params.b_lim);
    pp.get("con2prim_acc", params.acc);
    pp.get("con2prim_max_iter", params.max_iter);
    read_con2prim_method(params);
    return params;
}

Real determinant(const GRMetricState &g)
{
    return g.gxx * (g.gyy * g.gzz - g.gyz * g.gyz) -
           g.gxy * (g.gxy * g.gzz - g.gyz * g.gxz) +
           g.gxz * (g.gxy * g.gyz - g.gyy * g.gxz);
}
} // namespace

void GRMHDPrimitiveOutput::set_up(int state_index)
{
    auto &derive_lst     = AmrLevel::get_derive_lst();
    const auto &desc_lst = AmrLevel::get_desc_lst();
    constexpr int num_ghosts = ComputeBFromA::stencil_centre;

    for (const Field &field : fields())
    {
        const int primitive_component = field.primitive_component;
        const Vector<std::string> component_names = {field.component_name};
        derive_lst.add(
            field.derive_name, IndexType::TheCellType(), 1, component_names,
            [primitive_component](MultiFab &out_mf, int dcomp, int ncomp,
                                  const MultiFab &state_mf,
                                  const Geometry &geomdata, Real time,
                                  const int *bcrec, int level)
            {
                compute_field(out_mf, dcomp, ncomp, state_mf, geomdata, time,
                              bcrec, level, primitive_component);
            },
            [](const Box &box) { return amrex::grow(box, num_ghosts); },
            &cell_quartic_interp);
        derive_lst.addComponent(field.derive_name, desc_lst, state_index, 0,
                                NUM_VARS);
    }
}

void GRMHDPrimitiveOutput::compute_field(
    MultiFab &out_mf, int dcomp, int ncomp, const MultiFab &state_mf,
    const Geometry &geomdata, Real /*time*/, const int * /*bcrec*/, int level,
    int primitive_component)
{
    AMREX_ALWAYS_ASSERT(ncomp == 1);
    AMREX_ALWAYS_ASSERT(primitive_component >= 0 &&
                        primitive_component < NUM_GRMHD_PRIM_VARS);

    MultiFab B_mf(out_mf.boxArray(), out_mf.DistributionMap(), 3, 0);
    const auto &state_arrays = state_mf.const_arrays();
    const auto &B_arrays     = B_mf.arrays();
    const Real dx            = geomdata.CellSize(0);
    const ComputeBFromA::BackgroundField background = GRMHD_BackgroundField();
    const bool curl_c = ComputeBFromA::centred_from_params();

    ParallelFor(
        B_mf, [=] AMREX_GPU_DEVICE(int box_no, int ix, int iy, int iz) noexcept
        {
            const auto &state = state_arrays[box_no];
            const Real chi    = state(ix, iy, iz, c_chi);
            GRMetricState g{};
            g.gxx = state(ix, iy, iz, c_h11) / chi;
            g.gxy = state(ix, iy, iz, c_h12) / chi;
            g.gxz = state(ix, iy, iz, c_h13) / chi;
            g.gyy = state(ix, iy, iz, c_h22) / chi;
            g.gyz = state(ix, iy, iz, c_h23) / chi;
            g.gzz = state(ix, iy, iz, c_h33) / chi;
            const Real det = g.gxx * (g.gyy * g.gzz - g.gyz * g.gyz) -
                             g.gxy * (g.gxy * g.gzz - g.gyz * g.gxz) +
                             g.gxz * (g.gxy * g.gyz - g.gyy * g.gxz);
            if (!(chi > 0.0) || !(det > 0.0))
            {
                const Real nan = std::numeric_limits<Real>::quiet_NaN();
                B_arrays[box_no](ix, iy, iz, 0) = nan;
                B_arrays[box_no](ix, iy, iz, 1) = nan;
                B_arrays[box_no](ix, iy, iz, 2) = nan;
                return;
            }

            auto Avec = [&](int comp, int dir, int off) -> Real
            {
                const int di = dir == 0 ? off : 0;
                const int dj = dir == 1 ? off : 0;
                const int dk = dir == 2 ? off : 0;
                return state(ix + di, iy + dj, iz + dk, comp);
            };
            constexpr int n = ComputeBFromA::stencil_size;
            constexpr int c = ComputeBFromA::stencil_centre;
            Real Az_y[n], Ay_z[n], Ax_z[n], Az_x[n], Ay_x[n], Ax_y[n];
            for (int off = -c; off < n - c; ++off)
            {
                Az_y[off + c] = Avec(c_Avecz, 1, off);
                Ay_z[off + c] = Avec(c_Avecy, 2, off);
                Ax_z[off + c] = Avec(c_Avecx, 2, off);
                Az_x[off + c] = Avec(c_Avecz, 0, off);
                Ay_x[off + c] = Avec(c_Avecy, 0, off);
                Ax_y[off + c] = Avec(c_Avecx, 1, off);
            }
            Real B[3];
            ComputeBFromA::curl(Az_y, Ay_z, Ax_z, Az_x, Ay_x, Ax_y, dx,
                                std::sqrt(det), background, B, curl_c);
            B_arrays[box_no](ix, iy, iz, 0) = B[0];
            B_arrays[box_no](ix, iy, iz, 1) = B[1];
            B_arrays[box_no](ix, iy, iz, 2) = B[2];
        });
    Gpu::streamSynchronize();

    static const GRHydroCon2Prim con2prim(output_con2prim_params());
    const auto params = output_con2prim_params();
    long failures = 0;

    for (MFIter mfi(out_mf); mfi.isValid(); ++mfi)
    {
        const Box &box = mfi.validbox();
        const auto state = state_mf.const_array(mfi);
        const auto B     = B_mf.const_array(mfi);
        const auto out   = out_mf.array(mfi);
        const auto lo = box.smallEnd();
        const auto hi = box.bigEnd();

        for (int iz = lo[2]; iz <= hi[2]; ++iz)
            for (int iy = lo[1]; iy <= hi[1]; ++iy)
                for (int ix = lo[0]; ix <= hi[0]; ++ix)
                {
                    const Real chi = state(ix, iy, iz, c_chi);
                    GRMetricState g{};
                    g.alpha = state(ix, iy, iz, c_lapse);
                    g.betax = state(ix, iy, iz, c_shift1);
                    g.betay = state(ix, iy, iz, c_shift2);
                    g.betaz = state(ix, iy, iz, c_shift3);
                    g.gxx = state(ix, iy, iz, c_h11) / chi;
                    g.gxy = state(ix, iy, iz, c_h12) / chi;
                    g.gxz = state(ix, iy, iz, c_h13) / chi;
                    g.gyy = state(ix, iy, iz, c_h22) / chi;
                    g.gyz = state(ix, iy, iz, c_h23) / chi;
                    g.gzz = state(ix, iy, iz, c_h33) / chi;
                    const Real det = determinant(g);

                    const Real Bphys[3] = {B(ix, iy, iz, 0),
                                           B(ix, iy, iz, 1),
                                           B(ix, iy, iz, 2)};
                    bool valid = chi > 0.0 && det > 0.0 &&
                                 std::isfinite(chi) && std::isfinite(det) &&
                                 std::isfinite(Bphys[0]) &&
                                 std::isfinite(Bphys[1]) &&
                                 std::isfinite(Bphys[2]);

                    GRMHDPrimState primitive{};
                    if (valid)
                    {
                        GRMHDConsState cons{};
                        cons.dens  = state(ix, iy, iz, c_dens);
                        cons.sconx = state(ix, iy, iz, c_sconx);
                        cons.scony = state(ix, iy, iz, c_scony);
                        cons.sconz = state(ix, iy, iz, c_sconz);
                        cons.tau   = state(ix, iy, iz, c_tau);
                        const Real sqrtg = std::sqrt(det);
                        const Real Bcons[3] = {sqrtg * Bphys[0],
                                               sqrtg * Bphys[1],
                                               sqrtg * Bphys[2]};
                        GRMHDPrimState seed{};
                        seed.rho = std::max(params.rho_atmo,
                                            cons.dens / sqrtg);
                        seed.eps = cons.dens > 0.0
                                       ? std::max(Real(0.0),
                                                  cons.tau / cons.dens)
                                       : Real(0.0);
                        seed.press = (params.gamma_ideal - 1.0) * seed.rho *
                                     seed.eps;
                        seed.Bx = Bphys[0];
                        seed.By = Bphys[1];
                        seed.Bz = Bphys[2];
                        valid = con2prim.recover(cons, Bcons, g, seed,
                                                 primitive);
                    }

                    const Real values[NUM_GRMHD_PRIM_VARS] = {
                        primitive.rho, primitive.press, primitive.eps,
                        primitive.velx, primitive.vely, primitive.velz,
                        Bphys[0], Bphys[1], Bphys[2]};
                    const Real value = values[primitive_component];
                    if (!valid || !std::isfinite(value))
                    {
                        out(ix, iy, iz, dcomp) =
                            std::numeric_limits<Real>::quiet_NaN();
                        ++failures;
                    }
                    else
                    {
                        out(ix, iy, iz, dcomp) = value;
                    }
                }
    }

    ParallelDescriptor::ReduceLongSum(failures);
    if (failures > 0 && ParallelDescriptor::IOProcessor())
    {
        Print() << "WARNING: primitive plot recovery for '"
                << fields()[primitive_component].derive_name << "' had "
                << failures << " failed/non-finite cell(s) on level " << level
                << "\n";
    }
}

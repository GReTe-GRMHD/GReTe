/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#include "BNSLevel.hpp"
#include "BNSInitialData.hpp"
#include "CCZ4Geometry.hpp"
#include "CCZ4RHS.hpp"
#include "CCZ4Vars.hpp"
#include "ComputeBFromA.hpp"
#include "Coordinates.hpp"
#include "GRHydroPrimVariables.hpp"
#include "GRMHDExternal.hpp"
#include "GRMHDPrimitiveOutput.hpp"
#include "GRMHDRHS.hpp"
#include "IntegratedMovingPunctureGauge.hpp"
#include "BNSIdMeta.hpp"
#include "LoreneBinNSReader.hpp"
#include "LoreneUnits.hpp"
#include "SimulationParameters.hpp"
#include "StateTypes.hpp"
#include "StateVariables.hpp"
#include "TensorAlgebra.hpp"
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <AMReX_TagBox.H>
#include <AMReX_Utility.H>

#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <mutex>
#include <sstream>
#include <string>

using namespace amrex;

namespace
{
//! One-shot Einstein-Toolkit-style 2D slice dump of the initial data on
//! the z = 0 plane (through the domain centre).  Called from
//! BNSLevel::initData() right after fill_level(), i.e. before the
//! initial regrid ladder, so a coarse slice always survives even if
//! the AMR set-up later stalls.  Each level appends its own rows (Carpet
//! .xy.asc style, with a `level` column); level 0 truncates the file and
//! writes the header first.
//!
//! Columns (all code units, c = G = Msun = 1; x,y * coord_unit = km):
//!   x y level rho press eps velx vely velz
//!   alp betax betay betaz gxx gxy gxz gyy gyz gzz
//!   Kxx Kxy Kxz Kyy Kyz Kzz chi
void write_z0_slice(int level, const amrex::Geometry &geom,
                    const amrex::MultiFab &state_mf, int chi_comp,
                    const amrex::MultiFab &prim_mf,
                    const amrex::MultiFab &metric_mf,
                    const amrex::MultiFab &curv_mf, const std::string &fname)
{
    const amrex::Real *problo = geom.ProbLo();
    const amrex::Real *probhi = geom.ProbHi();
    const amrex::Real dx      = geom.CellSize(0);
    const amrex::Real dy      = geom.CellSize(1);
    const amrex::Real dz      = geom.CellSize(2);

    const amrex::Real cx = 0.5 * (problo[0] + probhi[0]);
    const amrex::Real cy = 0.5 * (problo[1] + probhi[1]);
    const amrex::Real cz = 0.5 * (problo[2] + probhi[2]);

    // Global k index of the cell centre nearest z = cz.
    const int k0 = static_cast<int>(std::floor((cz - problo[2]) / dz));

    std::ostringstream buf;
    buf << std::setprecision(10) << std::scientific;

    for (amrex::MFIter mfi(prim_mf); mfi.isValid(); ++mfi)
    {
        const amrex::Box &bx = mfi.validbox();
        if (k0 < bx.smallEnd(2) || k0 > bx.bigEnd(2))
            continue;

        const auto &prim   = prim_mf.const_array(mfi);
        const auto &metric = metric_mf.const_array(mfi);
        const auto &curv   = curv_mf.const_array(mfi);
        const auto &state  = state_mf.const_array(mfi);

        for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j)
        {
            const amrex::Real y = problo[1] + (j + 0.5) * dy - cy;
            for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i)
            {
                const amrex::Real x = problo[0] + (i + 0.5) * dx - cx;
                buf << x << ' ' << y << ' ' << level << ' '
                    << prim(i, j, k0, p_rho) << ' '
                    << prim(i, j, k0, p_press) << ' '
                    << prim(i, j, k0, p_eps) << ' '
                    << prim(i, j, k0, p_velx) << ' '
                    << prim(i, j, k0, p_vely) << ' '
                    << prim(i, j, k0, p_velz) << ' '
                    << metric(i, j, k0, gm_alpha) << ' '
                    << metric(i, j, k0, gm_betax) << ' '
                    << metric(i, j, k0, gm_betay) << ' '
                    << metric(i, j, k0, gm_betaz) << ' '
                    << metric(i, j, k0, gm_gxx) << ' '
                    << metric(i, j, k0, gm_gxy) << ' '
                    << metric(i, j, k0, gm_gxz) << ' '
                    << metric(i, j, k0, gm_gyy) << ' '
                    << metric(i, j, k0, gm_gyz) << ' '
                    << metric(i, j, k0, gm_gzz) << ' '
                    << curv(i, j, k0, gk_Kxx) << ' '
                    << curv(i, j, k0, gk_Kxy) << ' '
                    << curv(i, j, k0, gk_Kxz) << ' '
                    << curv(i, j, k0, gk_Kyy) << ' '
                    << curv(i, j, k0, gk_Kyz) << ' '
                    << curv(i, j, k0, gk_Kzz) << ' '
                    << state(i, j, k0, chi_comp) << '\n';
            }
        }
    }

    const std::string my_rows = buf.str();
    const int nprocs          = amrex::ParallelDescriptor::NProcs();
    const int myproc          = amrex::ParallelDescriptor::MyProc();
    const int ioproc          = amrex::ParallelDescriptor::IOProcessorNumber();

    if (level == 0 && myproc == ioproc)
    {
        std::ofstream ofs(fname, std::ios::trunc);
        ofs << "# BNS LORENE initial data, z = 0 slice (one-shot, t = 0)\n"
               "# code units: c = G = Msun = 1; x,y * "
            << bns::LoreneUnits::coord_unit << " = km\n"
               "# 1:x 2:y 3:level 4:rho 5:press 6:eps 7:velx 8:vely 9:velz "
               "10:alp 11:betax 12:betay 13:betaz "
               "14:gxx 15:gxy 16:gxz 17:gyy 18:gyz 19:gzz "
               "20:Kxx 21:Kxy 22:Kxz 23:Kyy 24:Kyz 25:Kzz 26:chi\n";
    }
    amrex::ParallelDescriptor::Barrier();

    // Every rank appends its own rows in rank order (shared filesystem;
    // the barrier serialises the writers).
    for (int r = 0; r < nprocs; ++r)
    {
        if (r == myproc && !my_rows.empty())
        {
            std::ofstream ofs(fname, std::ios::app);
            ofs << my_rows;
        }
        amrex::ParallelDescriptor::Barrier();
    }

    if (myproc == ioproc)
        amrex::Print() << "  [BNS] z=0 initial-data slice (level " << level
                       << ") -> " << fname << '\n';
}
} // namespace

void BNSLevel::variableSetUp()
{
    state_variable_set_up();
    GRMHDPrimitiveOutput::set_up(state_index);
}

void BNSLevel::initData()
{
    BL_PROFILE("BNSLevel::initData");
#ifndef HAVE_LORENE
    amrex::Abort("BNS: this build has no LORENE, so it cannot evaluate the "
                 "initial data. Run Tools/LoreneToAMReX once to write an "
                 "initial-data checkpoint, then start from it with "
                 "amr.restart = <chk dir>.");
#endif
    ensure_aux_multifabs();
    MultiFab &state_new = get_new_data(state_index);
    state_new.setVal(0.0);
    m_prim_mf->setVal(0.0);

    BNSInitialData::params_t params = SimulationParameters::initial_params();
    for (int d = 0; d < AMREX_SPACEDIM; ++d)
        params.centre[d] = 0.5 * (Geom().ProbLo(d) + Geom().ProbHi(d));

    const bns::SeedFieldParams seed = SimulationParameters::seed_field_params();

    BNSInitialData::fill_level(params, seed, state_new, *m_prim_mf,
                               *m_metric_mf, *m_curv_mf, Geom(), *m_con2prim);

    // One-shot Einstein-Toolkit-style z=0 slice of the freshly filled
    // initial data, emitted here (before the initial regrid ladder) so a
    // coarse slice always survives even if the AMR set-up later stalls.
    // Each level appends once; enabled by default, silence with
    // `bns.id_slice_output = 0`.
    int id_slice_output = 1;
    std::string id_slice_file = "bns_id_slice_z0.asc";
    {
        amrex::ParmParse pp("bns");
        pp.query("id_slice_output", id_slice_output);
        pp.query("id_slice_file", id_slice_file);
    }
    if (id_slice_output != 0)
    {
        const int lev = Level();
        static std::array<std::once_flag, 32> s_slice_once;
        if (lev >= 0 && lev < static_cast<int>(s_slice_once.size()))
            std::call_once(s_slice_once[lev],
                           [&]
                           {
                               write_z0_slice(lev, Geom(), state_new, c_chi,
                                              *m_prim_mf, *m_metric_mf,
                                              *m_curv_mf, id_slice_file);
                           });
    }
}

void BNSLevel::specific_eval_rhs(amrex::MultiFab &a_soln, amrex::MultiFab &a_rhs,
                               const double /*a_time*/)
{
    BL_PROFILE("BNSLevel::specific_eval_rhs");

    ensure_aux_multifabs();
    extract_adm_metric(a_soln);

    const Real dx = Geom().CellSize(0);
    CCZ4RHS<> ccz4_rhs(dx);
    CCZ4_params_t ccz4_params;
    ccz4_params.fill_params();
    IntegratedMovingPunctureGauge<FourthOrderDerivatives> gauge_rhs(dx);

    const auto &soln_arrays = a_soln.const_arrays();
    const auto &rhs_arrays  = a_rhs.arrays();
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
    Gpu::streamSynchronize();

    GRMHD_ComputeRHS(a_soln, *m_prim_mf, a_rhs, *m_metric_mf, *m_curv_mf, Geom(),
                     *m_con2prim, dx, SimulationParameters::xi_damping(),
                     SimulationParameters::initial_params().eos_gamma);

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

void BNSLevel::tag_cells(amrex::TagBoxArray &tags,
                         amrex::Real /*a_regrid_threshold*/)
{
    BL_PROFILE("BNSLevel::tag_cells");

    // Radial refinement around both stars: tag every cell inside a sphere
    // centred on each stellar centre. Same spirit as
    // TOVLevel::tag_cells, but two spheres. The base radius shrinks with
    // level yet is floored at ~1.3 R_star so every level from 2 upward
    // still covers the whole star (the surface, where con2prim is most
    // fragile, then sits well inside the finest patch), while the
    // coarsest levels keep a generous margin for the orbital motion.
    std::array<amrex::Real, AMREX_SPACEDIM> centre{};
    for (int d = 0; d < AMREX_SPACEDIM; ++d)
        centre[d] = 0.5 * (Geom().ProbLo(d) + Geom().ProbHi(d));

    // Separation and stellar radius: from the converted checkpoint's
    // BNSIdMeta record, or from the LORENE file in a converter build
    // (BNSIdMeta::get() resolves and caches it once).
    struct StarGeometry
    {
        amrex::Real half;   //!< half the separation, code length
        amrex::Real r_star; //!< stellar radius, code length
    };
    static const StarGeometry geometry = []
    {
        const bns::BNSIdMeta &meta = bns::BNSIdMeta::get();
        return StarGeometry{meta.half_sep, meta.r_star};
    }();
    const amrex::Real half   = geometry.half;
    const amrex::Real r_star = geometry.r_star;

    // Star centres in the domain-centre-relative frame that
    // Coordinates::compute_coord() returns below (out = (i+0.5)*dx -
    // centre): the two stars sit at (+-half, 0, 0) in that frame, not at
    // absolute box coordinates. The previous (centre[0] +- half, centre[1],
    // centre[2]) form compared a centred coordinate against an absolute
    // one, so only cells in the far +x+y+z corner were ever tagged and the
    // stars stayed on the coarsest level.
    //
    // With star tracking on (nstracker.enabled = 1), those LORENE
    // positions only seed the tracker; after every coarse step
    // specific_post_timestep() moves them to where the density maximum
    // actually is, so the spheres follow the stars along the orbit.
    NSTracker &tracker = ns_tracker();
    if (tracker.enabled() && !tracker.valid())
        tracker.set_initial({-half, 0.0, 0.0});

    NSTracker::vec3 star1{-half, 0.0, 0.0};
    NSTracker::vec3 star2{half, 0.0, 0.0};
    if (tracker.enabled())
    {
        star1 = tracker.star1();
        star2 = tracker.star2();
    }
    const amrex::Real cx1 = star1[0];
    const amrex::Real cy1 = star1[1];
    const amrex::Real cz1 = star1[2];
    const amrex::Real cx2 = star2[0];
    const amrex::Real cy2 = star2[1];
    const amrex::Real cz2 = star2[2];

    const amrex::Real dx = Geom().CellSize(0);
    const int level      = Level();

    // Refinement radius for this level's tag pass (tag_cells on level L
    // marks the footprint of level L+1). Driven entirely from the param
    // file so the grid ladder lives in the .txt, not here:
    //
    //   bns.refine_radius = r0 r1 r2 ...   # code length, one per level
    //
    // where entry i is the sphere radius around each star that becomes
    // level i+1. Levels past the end of the list reuse the last entry.
    // The Einstein Toolkit "Meudon BNS" gallery ladder is
    //   bns.refine_radius = 240 120 60 26.125 17.875 13
    // If the param is absent we fall back to a shrinking sphere floored
    // at 1.3 R_star.
    amrex::Real refine_radius;
    {
        amrex::ParmParse pp("bns");
        amrex::Vector<amrex::Real> radii;
        pp.queryarr("refine_radius", radii);
        if (!radii.empty())
        {
            const int idx = std::min(level, static_cast<int>(radii.size()) - 1);
            refine_radius  = radii[idx];
        }
        else
        {
            refine_radius =
                r_star * std::max(amrex::Real(1.3),
                                  amrex::Real(3.0) *
                                      std::pow(amrex::Real(0.5), level));
        }
    }
    const amrex::Real rr2 = refine_radius * refine_radius;

    const auto &tag_arrays = tags.arrays();
    ParallelFor(
        tags,
        [=] AMREX_GPU_DEVICE(int box_no, int ix, int iy, int iz) noexcept
        {
            amrex::Real x{}, y{}, z{};
            Coordinates::compute_coord(x, ix, dx, centre[0]);
            Coordinates::compute_coord(y, iy, dx, centre[1]);
            Coordinates::compute_coord(z, iz, dx, centre[2]);
            const amrex::Real d1 = (x - cx1) * (x - cx1) +
                                   (y - cy1) * (y - cy1) +
                                   (z - cz1) * (z - cz1);
            const amrex::Real d2 = (x - cx2) * (x - cx2) +
                                   (y - cy2) * (y - cy2) +
                                   (z - cz2) * (z - cz2);
            if (d1 < rr2 || d2 < rr2)
                tag_arrays[box_no](ix, iy, iz) = amrex::TagBox::SET;
        });
    Gpu::streamSynchronize();
}

NSTracker &BNSLevel::ns_tracker()
{
    // Function-local static: one tracker for the whole hierarchy,
    // configured on first use (after ParmParse has been initialised).
    static NSTracker tracker = []
    {
        amrex::ParmParse pp("nstracker");
        NSTracker::params_t p;
        int enabled = 0;
        int verbose = 0;
        pp.query("enabled", enabled);
        pp.query("max_distance", p.max_distance);
        pp.query("stop_time", p.stop_time);
        pp.query("verbose", verbose);
        p.enabled = (enabled != 0);
        p.verbose = (verbose != 0);
        return NSTracker(p);
    }();
    return tracker;
}

void BNSLevel::specific_post_timestep()
{
    // Level 0's post_timestep runs once per coarse step, after every finer
    // level has advanced to the same time and been averaged down, and
    // before the next regrid, the right moment to move the refinement
    // spheres (cf. BinaryBHLevel's puncture tracking, also done here).
    NSTracker &tracker = ns_tracker();
    if (!tracker.enabled() || Level() != 0)
        return;

    BL_PROFILE("BNSLevel::NSTracker");

    // Location of the global density maximum (the ET thorn reads
    // Hydro_Analysis_rho_max_loc). Uses the conserved `dens` rather than
    // the primitive rho: it is always current and averaged down, whereas
    // the primitives cache is only refreshed inside the RHS. Inside a
    // star sqrt(gamma) W varies slowly, so the location of the maximum is
    // the same to within a cell. Covered coarse cells hold the average of
    // the fine cells below them, so they can never exceed the fine
    // maximum; scanning coarse -> fine with >= therefore picks the finest
    // level's location.
    amrex::Real max_value = -1.0;
    NSTracker::vec3 max_loc{};
    const int finest = parent->finestLevel();
    for (int lev = 0; lev <= finest; ++lev)
    {
        const MultiFab &dens_mf =
            parent->getLevel(lev).get_new_data(state_index);
        const amrex::Real v = dens_mf.max(c_dens);
        const IntVect iv    = dens_mf.maxIndex(c_dens);
        if (v >= max_value)
        {
            // Same domain-centre-relative frame as tag_cells().
            const amrex::Geometry &geom = parent->Geom(lev);
            const amrex::Real dx        = geom.CellSize(0);
            for (int d = 0; d < AMREX_SPACEDIM; ++d)
            {
                const amrex::Real centre_d =
                    0.5 * (geom.ProbLo(d) + geom.ProbHi(d));
                amrex::Real x{};
                Coordinates::compute_coord(x, iv[d], dx, centre_d);
                max_loc[d] = x;
            }
            max_value = v;
        }
    }

    const amrex::Real time = get_state_data(state_index).curTime();
    const NSTracker::vec3 old_star1 = tracker.star1();
    const NSTracker::Result result  = tracker.update(max_loc, max_value, time);

    if (tracker.params().verbose)
    {
        const auto &s1 = tracker.star1();
        const auto s2  = tracker.star2();
        switch (result)
        {
        case NSTracker::Result::updated:
            amrex::Print() << "NSTracker: t = " << time << ", stars at ("
                           << s1[0] << ", " << s1[1] << ", " << s1[2]
                           << ") and (" << s2[0] << ", " << s2[1] << ", "
                           << s2[2] << "), max dens = " << max_value << '\n';
            break;
        case NSTracker::Result::jump_rejected:
            amrex::Print() << "NSTracker: t = " << time
                           << ", new location (" << max_loc[0] << ", "
                           << max_loc[1] << ", " << max_loc[2]
                           << ") not set because too far from old ("
                           << old_star1[0] << ", " << old_star1[1] << ", "
                           << old_star1[2] << ")\n";
            break;
        case NSTracker::Result::stopped:
            amrex::Print() << "NSTracker: t = " << time
                           << ", star location not updated anymore "
                              "(nstracker.stop_time reached)\n";
            break;
        case NSTracker::Result::no_density:
            amrex::Print() << "NSTracker: t = " << time
                           << ", star location not set (max dens <= 0)\n";
            break;
        case NSTracker::Result::disabled:
            break;
        }
    }
}

void BNSLevel::specific_post_checkpoint(const std::string &a_dir,
                                        std::ostream & /*a_os*/)
{
    if (Level() != 0 || !amrex::ParallelDescriptor::IOProcessor())
        return;

    // Every checkpoint carries the initial-data metadata, so any of them
    // (in particular the t = 0 one from Tools/LoreneToAMReX) can start a
    // run without LORENE.
    {
        std::ofstream ofs(bns::BNSIdMeta::file_in(a_dir));
        bns::BNSIdMeta::get().write(ofs);
    }

    NSTracker &tracker = ns_tracker();
    if (tracker.enabled())
    {
        std::ofstream ofs(a_dir + "/NSTracker");
        tracker.write(ofs);
    }
}

void BNSLevel::specific_post_restart()
{
    // Rebuild the auxiliary MultiFabs and recover the primitives first.
    GRMHDAmrLevel::specific_post_restart();

    NSTracker &tracker = ns_tracker();
    if (!tracker.enabled() || Level() != 0)
        return;

    const std::string file = parent->theRestartFile() + "/NSTracker";
    if (!amrex::FileExists(file))
    {
        // Checkpoint written before tracking existed (or with it off):
        // tag_cells() will reseed from the initial-data positions
        // (BNSIdMeta).
        amrex::Print() << "NSTracker: no " << file
                       << ", reseeding from the initial data\n";
        return;
    }
    amrex::Vector<char> buf;
    amrex::ParallelDescriptor::ReadAndBcastFile(file, buf);
    std::istringstream iss(std::string(buf.dataPtr(), buf.size()));
    if (!tracker.read(iss))
        amrex::Abort("NSTracker: could not parse " + file);
}

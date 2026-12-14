/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef GRMHDSTATEINTERP_HPP_
#define GRMHDSTATEINTERP_HPP_

#include <AMReX_Interpolater.H>

//! One amrex::Interpolater for the whole CCZ4 + GRMHD state. The spacetime
//! components [0, first_matter) use GRTeclyn's `cell_quartic_interp`; the
//! matter components [first_matter, ncomp_total) use a selectable
//! interpolater, by default `cell_cons_interp` (conservative, limited, 2nd
//! order), which does not overshoot at stellar surfaces or shear layers.
//!
//! A single object is needed because AMReX's RK coarse/fine ghost fill
//! (AmrLevel::FillPatcherFill) supports one interpolater per state type:
//! AMReX <= 26.09 applies component 0's interpolater to every component, and
//! newer versions abort if the components differ.
//!
//! Component identification: AMReX does not pass the global component
//! index reliably to Interpolater::interp (FillPatchInterp passes a dummy
//! actual_comp). The global index is therefore taken from whichever fab
//! carries the full state (nComp() == ncomp_total): fine first, then
//! crse; otherwise actual_comp (AmrLevel::FillCoarsePatch passes the real
//! scomp there).
class GRMHDStateInterp : public amrex::Interpolater
{
  public:
    enum class MatterInterp
    {
        quartic,      //!< same as plain GRTeclyn (A/B reference)
        conservative, //!< cell_cons_interp (default)
        pc            //!< piecewise constant (diagnostic only)
    };

    void define(int a_first_matter, int a_ncomp_total, MatterInterp a_matter);

    [[nodiscard]] MatterInterp matter_interp() const { return m_matter; }

    amrex::Box CoarseBox(const amrex::Box &fine, int ratio) override;
    amrex::Box CoarseBox(const amrex::Box &fine,
                         const amrex::IntVect &ratio) override;

    void interp(const amrex::FArrayBox &crse, int crse_comp,
                amrex::FArrayBox &fine, int fine_comp, int ncomp,
                const amrex::Box &fine_region, const amrex::IntVect &ratio,
                const amrex::Geometry &crse_geom,
                const amrex::Geometry &fine_geom,
                amrex::Vector<amrex::BCRec> const &bcr, int actual_comp,
                int actual_state, amrex::RunOn runon) override;

  private:
    int m_first_matter  = 0;
    int m_ncomp_total   = 0;
    MatterInterp m_matter = MatterInterp::conservative;

    amrex::Interpolater *matter_mapper() const;
};

//! The single project-wide instance registered for the state descriptor.
extern GRMHDStateInterp grmhd_state_interp;

#endif /* GRMHDSTATEINTERP_HPP_ */

/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#include "GRMHDStateInterp.hpp"

#include <AMReX.H>
#include <AMReX_Box.H>
#include <AMReX_FArrayBox.H>

#include <algorithm>

using namespace amrex;

GRMHDStateInterp grmhd_state_interp;

void GRMHDStateInterp::define(int a_first_matter, int a_ncomp_total,
                              MatterInterp a_matter)
{
    AMREX_ALWAYS_ASSERT(0 <= a_first_matter && a_first_matter <= a_ncomp_total);
    m_first_matter = a_first_matter;
    m_ncomp_total  = a_ncomp_total;
    m_matter       = a_matter;
}

Interpolater *GRMHDStateInterp::matter_mapper() const
{
    switch (m_matter)
    {
    case MatterInterp::quartic:
        return &cell_quartic_interp;
    case MatterInterp::pc:
        return &pc_interp;
    case MatterInterp::conservative:
    default:
        return &cell_cons_interp;
    }
}

// The coarse region must satisfy both sub-interpolaters' stencils.
Box GRMHDStateInterp::CoarseBox(const Box &fine, int ratio)
{
    return CoarseBox(fine, IntVect(ratio));
}

Box GRMHDStateInterp::CoarseBox(const Box &fine, const IntVect &ratio)
{
    Box b = cell_quartic_interp.CoarseBox(fine, ratio);
    b.minBox(matter_mapper()->CoarseBox(fine, ratio));
    return b;
}

void GRMHDStateInterp::interp(const FArrayBox &crse, int crse_comp,
                              FArrayBox &fine, int fine_comp, int ncomp,
                              const Box &fine_region, const IntVect &ratio,
                              const Geometry &crse_geom,
                              const Geometry &fine_geom,
                              Vector<BCRec> const &bcr, int actual_comp,
                              int actual_state, RunOn runon)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        m_ncomp_total > 0, "GRMHDStateInterp used before define()");

    // Global (state-descriptor) index of local component 0 of this call.
    int global0 = actual_comp;
    if (fine.nComp() == m_ncomp_total)
        global0 = fine_comp;
    else if (crse.nComp() == m_ncomp_total)
        global0 = crse_comp;

    // Split [global0, global0 + ncomp) at m_first_matter and forward each
    // piece, with its slice of bcr, to the right interpolater.
    const int split = std::clamp(m_first_matter - global0, 0, ncomp);

    auto forward = [&](Interpolater *mapper, int off, int n)
    {
        if (n <= 0)
            return;
        Vector<BCRec> bcr_sub(bcr.begin() + off, bcr.begin() + off + n);
        mapper->interp(crse, crse_comp + off, fine, fine_comp + off, n,
                       fine_region, ratio, crse_geom, fine_geom, bcr_sub,
                       actual_comp + off, actual_state, runon);
    };

    forward(&cell_quartic_interp, 0, split);
    forward(matter_mapper(), split, ncomp - split);
}

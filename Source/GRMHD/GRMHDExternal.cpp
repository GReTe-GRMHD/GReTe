/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// Stub for GRMHD_FluxJacobian. Only the legacy GRMHDSweepDirection path
// (grmhd.use_soton_afd = 0) calls it; SotonAFDFluid uses SotonAFDJacobian.hpp.

#include "GRMHDExternal.hpp"
#include <AMReX.H>

void GRMHD_FluxJacobian(const GRMHDConsState & /*cons*/,
                        const GRMHDPrimState & /*prim*/,
                        const GRMetricState & /*metric*/, int /*direction*/,
                        amrex::Real /*A_out*/[5][5])
{
    amrex::Abort("GRMHD_FluxJacobian: not implemented. Only the legacy "
                 "sweep (grmhd.use_soton_afd = 0) needs it; set "
                 "grmhd.use_soton_afd = 1.");
}

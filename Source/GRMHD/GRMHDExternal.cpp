/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// Placeholder definitions for the three externally-supplied pieces
// declared in GRMHDExternal.hpp. Replace this file (or exclude it from
// Make.package and supply a real implementation) once the HLLE solver,
// flux Jacobian, and stress-energy tensor code are available; see
// planning/grete_grmhd_extension_plan.md sec. 8.

#include "GRMHDExternal.hpp"
#include <AMReX.H>

void GRMHD_HLLE(const GRMHDPrimState & /*prim_L*/,
                const GRMHDPrimState & /*prim_R*/,
                const GRMetricState & /*metric*/, int /*direction*/,
                GRMHDConsFlux & /*flux_star*/)
{
    amrex::Abort("GRMHD_HLLE: not yet implemented -- see "
                 "planning/grete_grmhd_extension_plan.md sec. 8. The HLLE "
                 "Riemann solver is to be supplied separately.");
}

void GRMHD_FluxJacobian(const GRMHDConsState & /*cons*/,
                        const GRMHDPrimState & /*prim*/,
                        const GRMetricState & /*metric*/, int /*direction*/,
                        amrex::Real /*A_out*/[5][5])
{
    amrex::Abort("GRMHD_FluxJacobian: not implemented. Only the legacy "
                 "sweep (grmhd.use_soton_afd = 0) needs it; set "
                 "grmhd.use_soton_afd = 1.");
}

emtensor_t GRMHD_ComputeEMTensor(const GRMHDPrimState & /*prim*/,
                                 amrex::Real /*chi*/,
                                 const Tensor<2, amrex::Real> & /*h_UU*/,
                                 const GRMetricState & /*metric*/)
{
    amrex::Abort("GRMHD_ComputeEMTensor: not yet implemented -- see "
                 "planning/grete_grmhd_extension_plan.md sec. 8. The "
                 "ideal-MHD stress-energy tensor code is to be supplied "
                 "separately.");
    return emtensor_t{};
}

GRMHDStressTensor4D
GRMHD_ComputeStressTensor4D(const GRMHDPrimState & /*prim*/,
                            const GRMetricState & /*metric*/)
{
    amrex::Abort("GRMHD_ComputeStressTensor4D: not yet implemented -- see "
                 "planning/grete_grmhd_extension_plan.md sec. 8. The "
                 "ideal-MHD stress-energy tensor code is to be supplied "
                 "separately.");
    return GRMHDStressTensor4D{};
}

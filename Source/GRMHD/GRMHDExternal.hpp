/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef GRMHDEXTERNAL_HPP_
#define GRMHDEXTERNAL_HPP_

#include "CCZ4Geometry.hpp" // for emtensor_t
#include "Tensor.hpp"
#include <AMReX_REAL.H>
#include <AMReX_GpuQualifiers.H>

//! Plain-data state types, and declarations of the HLLE Riemann solver
//! (SotonHLLE.hpp), the ideal-MHD stress-energy tensor (SotonEMTensor.hpp),
//! both included at the end of this file, and the GRMHD flux Jacobian.
//! Variable names follow GRHydro (planning/matter_variables.md).
//!
//! GRMHD_FluxJacobian is a stub that aborts. Only the legacy sweep
//! (grmhd.use_soton_afd = 0) calls it, so that sweep cannot run.

//! Primitive state at a point, GRHydro naming (planning/matter_variables.md).
struct GRMHDPrimState
{
    amrex::Real rho, press, eps;
    amrex::Real velx, vely, velz;
    amrex::Real Bx, By, Bz; //!< Eulerian-frame B^i (GRHydro's `Bvec`)
};

//! The conserved variables evolved with fluxes: dens, scon, tau. The magnetic
//! field is evolved through the vector potential instead
//! (planning/grete_grmhd_extension_plan.md sec. 5).
struct GRMHDConsState
{
    amrex::Real dens;
    amrex::Real sconx, scony, sconz;
    amrex::Real tau;
};

//! Numerical flux for the same 5 components.
using GRMHDConsFlux = GRMHDConsState;

//! Local ADM metric quantities, as needed by the Riemann solver and the
//! Jacobian. `alpha`/`betax..z` are the lapse/shift; `gxx..gzz` the
//! spatial 3-metric components (lower indices).
struct GRMetricState
{
    amrex::Real alpha;
    amrex::Real betax, betay, betaz;
    amrex::Real gxx, gxy, gxz, gyy, gyz, gzz;
};

//! HLLE Riemann solver: numerical flux for dens/scon/tau from the two
//! primitive states at a face and the metric there. `direction` is 0/1/2 for
//! x/y/z.
AMREX_GPU_HOST_DEVICE void
GRMHD_HLLE(const GRMHDPrimState &prim_L, const GRMHDPrimState &prim_R,
           const GRMetricState &metric, int direction,
           amrex::Real adiabatic_gamma, GRMHDConsFlux &flux_star,
           amrex::Real cs2_L, amrex::Real cs2_R);

//! Flux Jacobian dF^direction/dQ for the 5x5 (dens,sconx,scony,sconz,tau)
//! subsystem, evaluated at a cell centre. B^i enters as a fixed parameter
//! (from the primitive cache), not as one of the 5 unknowns this Jacobian
//! acts on (see planning/grete_grmhd_extension_plan.md sec. 8).
//! `A_out[row][col]` on return.
void GRMHD_FluxJacobian(const GRMHDConsState &cons,
                        const GRMHDPrimState &prim,
                        const GRMetricState &metric, int direction,
                        amrex::Real A_out[5][5]);

//! ADM projections (rho, S_i, S_ij, S) of the ideal-MHD stress-energy tensor,
//! as CCZ4RHSWithMatter's matter_t interface expects
//! (planning/spritz_equations.md sec. 2).
//!
//! `metric`'s gxx..gzz are the physical spatial metric gamma_ij; `chi` and
//! `h_UU` are CCZ4's conformal factor and conformal inverse metric, so that
//! gamma^{ij} = chi * h_UU(i,j).
AMREX_GPU_HOST_DEVICE emtensor_t
GRMHD_ComputeEMTensor(const GRMHDPrimState &prim, amrex::Real chi,
                      const Tensor::Rank2 &h_UU, const GRMetricState &metric);

//! The upper-index components T^{00}, T^{0i}, T^{ij}, used by the geometric
//! sources (GRMHDSources.hpp). GRMHD_ComputeEMTensor and this share one core
//! in SotonEMTensor.hpp; Tests/GRMHD/test_soton_emtensor.cpp checks that they
//! agree.
struct GRMHDStressTensor4D
{
    amrex::Real T00;
    amrex::Real T0x, T0y, T0z;
    amrex::Real Txx, Txy, Txz, Tyy, Tyz, Tzz;
};

//! Defined in SotonEMTensor.hpp.
AMREX_GPU_HOST_DEVICE GRMHDStressTensor4D
GRMHD_ComputeStressTensor4D(const GRMHDPrimState &prim,
                            const GRMetricState &metric);

#include "SotonEMTensor.hpp"
#include "SotonHLLE.hpp"

#endif /* GRMHDEXTERNAL_HPP_ */

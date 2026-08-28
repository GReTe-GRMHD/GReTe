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

//! Declares the three pieces this project's design
//! (planning/grete_grmhd_extension_plan.md sec. 8) deliberately leaves for
//! someone else to supply: the HLLE Riemann solver, the GRMHD flux
//! Jacobian, and the ideal-MHD stress-energy tensor. Everything in
//! GRMHDFluxes.hpp, GRMHDSources.hpp, and GRMHD.hpp calls these through the
//! plain-data types below rather than through the CellData-backed
//! GRHydroVars accessors, so an external implementation doesn't need to
//! know anything about GRTeclyn's grid-function machinery, just the
//! GRHydro variable names (planning/matter_variables.md) and the local ADM
//! metric.
//!
//! No definitions are provided in this header or in
//! GRMHDExternal.cpp. Linking any executable that actually calls these
//! functions requires supplying that .cpp separately. The stub
//! definitions currently in GRMHDExternal.cpp all amrex::Abort().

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

//! HLLE Riemann solver: given the two AFD-reconstructed primitive
//! boundary states at an interface (see GRMHDFluxes.hpp step 2-3) and the
//! local metric, return the numerical flux for dens/scon/tau.
//! `direction` is 0/1/2 for x/y/z (the swept direction, see
//! GRMHDFluxes.hpp's dimension-by-dimension sweep).
void GRMHD_HLLE(const GRMHDPrimState &prim_L, const GRMHDPrimState &prim_R,
                const GRMetricState &metric, int direction,
                GRMHDConsFlux &flux_star);

//! Flux Jacobian dF^direction/dQ for the 5x5 (dens,sconx,scony,sconz,tau)
//! subsystem, evaluated at a cell centre. B^i enters as a fixed parameter
//! (from the primitive cache), not as one of the 5 unknowns this Jacobian
//! acts on (see planning/grete_grmhd_extension_plan.md sec. 8).
//! `A_out[row][col]` on return.
void GRMHD_FluxJacobian(const GRMHDConsState &cons,
                        const GRMHDPrimState &prim,
                        const GRMetricState &metric, int direction,
                        amrex::Real A_out[5][5]);

//! Ideal-MHD stress-energy tensor T^{munu}, decomposed into the
//! CCZ4/ADM-projected quantities CCZ4RHSWithMatter's matter_t interface
//! expects (planning/grete_grmhd_extension_plan.md sec. 8; formula in
//! planning/spritz_equations.md sec. 2: T^{munu} = (rho h + b^2) u^mu u^nu
//! + (p_gas + p_mag) g^{munu} - b^mu b^nu). `chi` and `h_UU` are CCZ4's
//! conformal factor and conformal inverse spatial metric (i.e. the same
//! quantities ScalarField::compute_emtensor uses, see GRMHD.impl.hpp),
//! responsibility for any chi-rescaling of the output is on this
//! function's implementation, matching ScalarField's own convention.
emtensor_t GRMHD_ComputeEMTensor(const GRMHDPrimState &prim,
                                 amrex::Real chi,
                                 const Tensor<2, amrex::Real> &h_UU,
                                 const GRMetricState &metric);

//! The raw (upper-index, 4-D) stress-energy tensor components T^{00},
//! T^{0i}, T^{ij}, needed directly by GRMHDSources.hpp's metric-
//! derivative-free geometric source terms (planning/spritz_equations.md
//! sec. 3, S_{S_k}/S_tau); a different projection of the same physics
//! as GRMHD_ComputeEMTensor's ADM-projected (rho, S_i, S_ij) output
//! (which instead feeds CCZ4RHSWithMatter's own metric-coupling terms).
//! Exposed as a second stub, alongside GRMHD_ComputeEMTensor, rather than
//! reconstructing one from the other here, to avoid this project
//! second-guessing the externally-supplied stress-energy tensor code's
//! own internal conventions (see planning/grete_grmhd_extension_plan.md
//! sec. 8).
struct GRMHDStressTensor4D
{
    amrex::Real T00;
    amrex::Real T0x, T0y, T0z;
    amrex::Real Txx, Txy, Txz, Tyy, Tyz, Tzz;
};

GRMHDStressTensor4D
GRMHD_ComputeStressTensor4D(const GRMHDPrimState &prim,
                            const GRMetricState &metric);

#endif /* GRMHDEXTERNAL_HPP_ */

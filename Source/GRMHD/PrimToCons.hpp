/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef PRIMTOCONS_HPP_
#define PRIMTOCONS_HPP_

#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include "GRMHDExternal.hpp"
#include "SotonEMTensor.hpp"

#include <cmath>

//! Primitive -> conserved map for GRMHD (the inverse of con2prim), used for
//! initial data, after an atmosphere reset and by the con2prim tests.
//! Device-callable. Built on SotonEMTensor::soton_em_core, so it uses the
//! same b^mu, W and v_i as the stress tensor and the fluxes.
namespace PrimToCons
{
using Real = amrex::Real;

//! sqrt(det gamma_ij) of the spatial metric.
[[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
sqrt_det_gamma(const GRMetricState &g)
{
    const Real det = g.gxx * (g.gyy * g.gzz - g.gyz * g.gyz) -
                     g.gxy * (g.gxy * g.gzz - g.gyz * g.gxz) +
                     g.gxz * (g.gxy * g.gyz - g.gyy * g.gxz);
    return std::sqrt(det);
}

//! Conserved variables of a primitive state (Valencia formulation, B the
//! Eulerian field, b^mu the comoving field, b^2 = b^mu b_mu):
//!   dens    = sqrt(gamma) * W * rho
//!   scon_i  = sqrt(gamma) * [ (rho*h + b^2)*W^2*v_i - alpha*b^t*b_i ]
//!   tau     = sqrt(gamma) * [ (rho*h + b^2)*W^2 - (press + b^2/2)
//!                             - (alpha*b^t)^2 ] - dens
//!   Bcons^i = sqrt(gamma) * B^i
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
to_conserved(const GRMHDPrimState &prim, const GRMetricState &metric,
             GRMHDConsState &cons_out, Real Bcons_out[3])
{
    const Real vol_elem = sqrt_det_gamma(metric);
    const SotonEMTensor::Core c = SotonEMTensor::soton_em_core(prim, metric);

    const Real w2  = c.W * c.W;
    const Real abt = c.alpha * c.btU;

    cons_out.dens = vol_elem * c.W * prim.rho;
    cons_out.sconx =
        vol_elem * (c.rhoh_plus_b2 * w2 * c.vlow[0] - abt * c.bilow[0]);
    cons_out.scony =
        vol_elem * (c.rhoh_plus_b2 * w2 * c.vlow[1] - abt * c.bilow[1]);
    cons_out.sconz =
        vol_elem * (c.rhoh_plus_b2 * w2 * c.vlow[2] - abt * c.bilow[2]);
    cons_out.tau = vol_elem * (c.rhoh_plus_b2 * w2 - c.pstar - abt * abt) -
                   cons_out.dens;

    Bcons_out[0] = vol_elem * prim.Bx;
    Bcons_out[1] = vol_elem * prim.By;
    Bcons_out[2] = vol_elem * prim.Bz;
}

} // namespace PrimToCons

#endif /* PRIMTOCONS_HPP_ */

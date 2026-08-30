/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef SOTONAFDFACEGEOMETRY_HPP_
#define SOTONAFDFACEGEOMETRY_HPP_

#include "GRMHDExternal.hpp" // for GRMetricState
#include <AMReX_BLassert.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>
#include <cmath>

//! Interpolation of the ADM metric (alpha, beta^i, gamma_ij) to a cell face,
//! for the AFD sweep. The metric grid functions are point values, so these
//! are pointwise midpoint interpolants, not cell-average ones (the
//! "(-1,7,7,-1)/12" operator is only 2nd order on point values).
//!
//! sqrt(gamma) is computed from the interpolated gamma_ij, never interpolated
//! itself, so it is consistent with the returned metric.
//!
//! The sweep uses the 6th-order `face_metric_o6`, through the alias
//! `face_metric`. The 4th-order `face_metric_o4` would limit the sweep to 4th
//! order where the metric varies; it is kept for the comparison in
//! Tests/GRMHD/run_afd_kernel_order_test.sh.
//!
//! With the 6-point stencil, the two faces of a cell together read the metric
//! at offsets -3..+3 along the swept direction.
namespace SotonAFDFaceGeometry
{
using Real = amrex::Real;

//! The 4th-order pointwise midpoint interpolant, applied componentwise.
//! Used only by the order-4/order-6 contrast test, not by the sweep.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE Real
midpoint_interp_o4(Real fm1, Real f0, Real fp1, Real fp2)
{
    return (-fm1 + 9.0 * f0 + 9.0 * fp1 - fp2) / 16.0;
}

//! The 6th-order pointwise midpoint interpolant, applied componentwise.
//! Six equally-spaced samples at offsets -5h/2, -3h/2, -h/2, +h/2, +3h/2,
//! +5h/2 relative to the target face, i.e. (fm2, fm1, f0, fp1, fp2, fp3) =
//! cell offsets (-2, -1, 0, +1, +2, +3):
//!
//!     f_face = ( 3 f[-2] - 25 f[-1] + 150 f[0] + 150 f[+1]
//!                - 25 f[+2] + 3 f[+3] ) / 256
//!
//! These are the weights of the degree-5 polynomial through the six points,
//! evaluated at the midpoint: exact through degree 5, so 6th-order accurate.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE Real
midpoint_interp_o6(Real fm2, Real fm1, Real f0, Real fp1, Real fp2, Real fp3)
{
    return (3.0 * fm2 - 25.0 * fm1 + 150.0 * f0 + 150.0 * fp1 -
            25.0 * fp2 + 3.0 * fp3) /
           256.0;
}

AMREX_GPU_DEVICE AMREX_FORCE_INLINE Real
determinant(const GRMetricState &g)
{
    return g.gxx * (g.gyy * g.gzz - g.gyz * g.gyz) -
           g.gxy * (g.gxy * g.gzz - g.gyz * g.gxz) +
           g.gxz * (g.gxy * g.gyz - g.gyy * g.gxz);
}

//! Interpolate alpha, beta^i, gamma_ij (and hence sqrt(gamma)) to the face
//! between cells `c` (index 0, i.e. `g0`) and `c+1` (index +1, i.e. `gp1`)
//! along the swept direction, from the 4-point pointwise stencil
//! (gm1, g0, gp1, gp2) = (c-1, c, c+1, c+2). Used only by the order-4/order-6
//! contrast check; the sweep uses `face_metric_o6`.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE GRMetricState
face_metric_o4(const GRMetricState &gm1, const GRMetricState &g0,
               const GRMetricState &gp1, const GRMetricState &gp2)
{
    GRMetricState face;

    face.alpha = midpoint_interp_o4(gm1.alpha, g0.alpha, gp1.alpha, gp2.alpha);
    face.betax = midpoint_interp_o4(gm1.betax, g0.betax, gp1.betax, gp2.betax);
    face.betay = midpoint_interp_o4(gm1.betay, g0.betay, gp1.betay, gp2.betay);
    face.betaz = midpoint_interp_o4(gm1.betaz, g0.betaz, gp1.betaz, gp2.betaz);

    face.gxx = midpoint_interp_o4(gm1.gxx, g0.gxx, gp1.gxx, gp2.gxx);
    face.gxy = midpoint_interp_o4(gm1.gxy, g0.gxy, gp1.gxy, gp2.gxy);
    face.gxz = midpoint_interp_o4(gm1.gxz, g0.gxz, gp1.gxz, gp2.gxz);
    face.gyy = midpoint_interp_o4(gm1.gyy, g0.gyy, gp1.gyy, gp2.gyy);
    face.gyz = midpoint_interp_o4(gm1.gyz, g0.gyz, gp1.gyz, gp2.gyz);
    face.gzz = midpoint_interp_o4(gm1.gzz, g0.gzz, gp1.gzz, gp2.gzz);

    AMREX_ASSERT(face.alpha > 0.0);
    AMREX_ASSERT(determinant(face) > 0.0);

    return face;
}

//! Interpolate alpha, beta^i, gamma_ij (and hence sqrt(gamma)) to the face
//! between cells `c` (index 0, i.e. `g0`) and `c+1` (index +1, i.e. `gp1`)
//! along the swept direction, from the 6-point pointwise stencil
//! (gm2, gm1, g0, gp1, gp2, gp3) = (c-2, c-1, c, c+1, c+2, c+3). This is the
//! default face metric for the AFD sweep.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE GRMetricState
face_metric_o6(const GRMetricState &gm2, const GRMetricState &gm1,
               const GRMetricState &g0, const GRMetricState &gp1,
               const GRMetricState &gp2, const GRMetricState &gp3)
{
    GRMetricState face;

    face.alpha = midpoint_interp_o6(gm2.alpha, gm1.alpha, g0.alpha, gp1.alpha,
                                     gp2.alpha, gp3.alpha);
    face.betax = midpoint_interp_o6(gm2.betax, gm1.betax, g0.betax, gp1.betax,
                                     gp2.betax, gp3.betax);
    face.betay = midpoint_interp_o6(gm2.betay, gm1.betay, g0.betay, gp1.betay,
                                     gp2.betay, gp3.betay);
    face.betaz = midpoint_interp_o6(gm2.betaz, gm1.betaz, g0.betaz, gp1.betaz,
                                     gp2.betaz, gp3.betaz);

    face.gxx = midpoint_interp_o6(gm2.gxx, gm1.gxx, g0.gxx, gp1.gxx, gp2.gxx,
                                   gp3.gxx);
    face.gxy = midpoint_interp_o6(gm2.gxy, gm1.gxy, g0.gxy, gp1.gxy, gp2.gxy,
                                   gp3.gxy);
    face.gxz = midpoint_interp_o6(gm2.gxz, gm1.gxz, g0.gxz, gp1.gxz, gp2.gxz,
                                   gp3.gxz);
    face.gyy = midpoint_interp_o6(gm2.gyy, gm1.gyy, g0.gyy, gp1.gyy, gp2.gyy,
                                   gp3.gyy);
    face.gyz = midpoint_interp_o6(gm2.gyz, gm1.gyz, g0.gyz, gp1.gyz, gp2.gyz,
                                   gp3.gyz);
    face.gzz = midpoint_interp_o6(gm2.gzz, gm1.gzz, g0.gzz, gp1.gzz, gp2.gzz,
                                   gp3.gzz);

    AMREX_ASSERT(face.alpha > 0.0);
    AMREX_ASSERT(determinant(face) > 0.0);

    return face;
}

//! The face metric the sweep uses (`face_metric_o6`).
AMREX_GPU_DEVICE AMREX_FORCE_INLINE GRMetricState
face_metric(const GRMetricState &gm2, const GRMetricState &gm1,
            const GRMetricState &g0, const GRMetricState &gp1,
            const GRMetricState &gp2, const GRMetricState &gp3)
{
    return face_metric_o6(gm2, gm1, g0, gp1, gp2, gp3);
}

//! sqrt(gamma) at the face, from the interpolated gamma_ij.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE Real
face_sqrt_gamma(const GRMetricState &face)
{
    const Real det = determinant(face);
    AMREX_ASSERT(det > 0.0);
    return std::sqrt(det);
}

} // namespace SotonAFDFaceGeometry

#endif // SOTONAFDFACEGEOMETRY_HPP_

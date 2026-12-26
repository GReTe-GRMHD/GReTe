/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// Independent reference for the cold (eps = press = 0) solution of the
// ideal-MHD con2prim in flat space, used to check Con2PrimNoble's cold
// (epsnegative) path. A one-unknown formulation, unrelated to Noble's
// (W, v^2) Newton solve:
//   Z = rho h W^2 = rho W^2 = D W            (h = 1 for cold matter)
//   S_i = (Z + B^2) v_i - (B.v) B_i     =>   B.S = Z (B.v),
//   v_i = (S_i + (B.S / Z) B_i) / (Z + B^2),
// and Z solves f(Z) = Z - D / sqrt(1 - v(Z)^2) = 0 on Z >= D. f is
// increasing (v^2 falls with Z), negative where v(Z) >= 1, and positive
// for large Z, so plain bisection finds the unique root. tau is not used.

#ifndef COLD_MHD_REFERENCE_HPP_
#define COLD_MHD_REFERENCE_HPP_

#include <AMReX_REAL.H>

#include "GRMHDExternal.hpp"

#include <cmath>

//! Flat metric only (gamma_ij = delta_ij, so cons and Bcons are not
//! densitized). Returns false if the metric is not flat.
inline bool cold_mhd_reference(const GRMHDConsState &c, const amrex::Real Bcons[3],
                               const GRMetricState &g, GRMHDPrimState &out)
{
    using amrex::Real;
    if (g.gxx != 1.0 || g.gyy != 1.0 || g.gzz != 1.0 || g.gxy != 0.0 ||
        g.gxz != 0.0 || g.gyz != 0.0)
        return false;
    const Real D    = c.dens;
    const Real S[3] = {c.sconx, c.scony, c.sconz};
    const Real *B   = Bcons;
    const Real B2   = B[0] * B[0] + B[1] * B[1] + B[2] * B[2];
    const Real BS   = B[0] * S[0] + B[1] * S[1] + B[2] * S[2];

    auto velocity = [&](Real Z, Real v[3]) {
        for (int i = 0; i < 3; ++i)
            v[i] = (S[i] + (BS / Z) * B[i]) / (Z + B2);
        return v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    };
    auto f = [&](Real Z) {
        Real v[3];
        const Real v2 = velocity(Z, v);
        if (!(v2 < 1.0))
            return -1.0; // Z too small: superluminal
        return Z - D / std::sqrt(1.0 - v2);
    };

    Real lo = D;
    Real hi = 2.0 * (D + std::sqrt(S[0] * S[0] + S[1] * S[1] + S[2] * S[2]) + B2);
    while (f(hi) <= 0.0)
        hi *= 2.0;
    for (int it = 0; it < 400 && hi - lo > 1e-17 * hi; ++it)
    {
        const Real mid = 0.5 * (lo + hi);
        (f(mid) > 0.0 ? hi : lo) = mid;
    }
    const Real Z = 0.5 * (lo + hi);
    Real v[3];
    const Real v2 = velocity(Z, v);
    const Real W  = 1.0 / std::sqrt(1.0 - v2);
    out       = GRMHDPrimState{};
    out.rho   = D / W;
    out.eps   = 0.0;
    out.press = 0.0;
    out.velx  = v[0];
    out.vely  = v[1];
    out.velz  = v[2];
    out.Bx    = B[0];
    out.By    = B[1];
    out.Bz    = B[2];
    return true;
}

#endif /* COLD_MHD_REFERENCE_HPP_ */

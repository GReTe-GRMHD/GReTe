/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#if !defined(GRMHD_HPP_)
#error "This file should only be included through GRMHD.hpp"
#endif

#ifndef GRMHD_IMPL_HPP_
#define GRMHD_IMPL_HPP_

AMREX_GPU_DEVICE emtensor_t
GRMHD::compute_emtensor(const Vars &vars, const D1Vars & /*d1*/,
                        const Tensor<2, amrex::Real> &h_UU,
                        const Tensor<3, amrex::Real> & /*chris_ULL*/) const
{
    GRMHDPrimState prim{};
    prim.rho   = vars.rho();
    prim.press = vars.press();
    prim.eps   = vars.eps();
    prim.velx  = vars.vel(0);
    prim.vely  = vars.vel(1);
    prim.velz  = vars.vel(2);
    prim.Bx    = vars.Bvec(0);
    prim.By    = vars.Bvec(1);
    prim.Bz    = vars.Bvec(2);

    // Physical (non-conformal) metric components, reconstructed from
    // CCZ4's conformal h_UU and chi, CCZ4Vars stores the conformal
    // metric h_ij (vars.h(i,j)) with gamma_ij = h_ij / chi, so the
    // physical inverse is gamma^{ij} = chi * h^{ij} = chi * h_UU[i][j].
    // GRMHDExternal's stub only needs the *lower*-index physical metric
    // for its own internal use, so this passes the conformal pieces
    // through unmodified and leaves any chi-rescaling responsibility on
    // the stub's implementation, matching ScalarField::compute_emtensor's
    // own convention of dividing by vars.chi() itself rather than
    // pre-dividing here.
    GRMetricState metric{};
    metric.alpha = vars.lapse();
    metric.betax = vars.shift(0);
    metric.betay = vars.shift(1);
    metric.betaz = vars.shift(2);
    metric.gxx   = vars.h(0, 0);
    metric.gxy   = vars.h(0, 1);
    metric.gxz   = vars.h(0, 2);
    metric.gyy   = vars.h(1, 1);
    metric.gyz   = vars.h(1, 2);
    metric.gzz   = vars.h(2, 2);

    return GRMHD_ComputeEMTensor(prim, vars.chi(), h_UU, metric);
}

AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
GRMHD::add_matter_rhs(const amrex::CellData<amrex::Real> & /*rhs*/,
                      const Vars & /*vars*/, const D1Vars & /*d1*/,
                      const D2Vars & /*d2*/,
                      const AdvecVars & /*advec*/) const
{
    // Deliberately empty; see the class comment in GRMHD.hpp. The GRMHD
    // conserved variables' RHS is added by GRMHDRHS.cpp, scheduled
    // separately from CCZ4RHSWithMatter's per-cell operator().
}

#endif /* GRMHD_IMPL_HPP_ */

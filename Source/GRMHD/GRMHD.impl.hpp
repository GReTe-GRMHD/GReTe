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
                        const Tensor::Rank2 &h_UU,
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

    // Physical (non-conformal) spatial metric gamma_ij = h_ij / chi.
    // CCZ4Vars stores the conformal h_ij (vars.h(i,j)); GRMetricState is
    // documented (GRMHDExternal.hpp) to carry the physical gamma_ij, the
    // same convention GRMHD_HLLE and AlfvenWaveLevel.cpp:292 already use,
    // so the division by chi happens here rather than being deferred to
    // the implementation.  The conformal pair (chi, h_UU) is still passed
    // through separately, since gamma^{ij} = chi * h_UU is how
    // GRMHD_ComputeEMTensor forms the inverse for trS.
    const amrex::Real inv_chi = 1.0 / vars.chi();
    GRMetricState metric{};
    metric.alpha = vars.lapse();
    metric.betax = vars.shift(0);
    metric.betay = vars.shift(1);
    metric.betaz = vars.shift(2);
    metric.gxx   = vars.h(0, 0) * inv_chi;
    metric.gxy   = vars.h(0, 1) * inv_chi;
    metric.gxz   = vars.h(0, 2) * inv_chi;
    metric.gyy   = vars.h(1, 1) * inv_chi;
    metric.gyz   = vars.h(1, 2) * inv_chi;
    metric.gzz   = vars.h(2, 2) * inv_chi;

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

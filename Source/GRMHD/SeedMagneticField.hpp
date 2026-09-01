/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 *
 * Parts of this file are ported from the Einstein Toolkit thorn
 * Seed_Magnetic_Fields (WVUThorns,
 * https://bitbucket.org/zach_etienne/wvuthorns), which carries this notice:
 *
 * Copyright (c) 2015, Zachariah B. Etienne
 * All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice,
 *    this list of conditions and the following disclaimer.
 * 2. Redistributions in binary form must reproduce the above copyright
 *    notice, this list of conditions and the following disclaimer in the
 *    documentation and/or other materials provided with the distribution.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE
 * LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
 * CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
 * SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
 * INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
 * CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
 * ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
 * POSSIBILITY OF SUCH DAMAGE.
 */

#ifndef SEEDMAGNETICFIELD_HPP_
#define SEEDMAGNETICFIELD_HPP_

// Port of the Einstein Toolkit thorn Seed_Magnetic_Fields
// (et_thorns/Seed_Magnetic_Fields/src/Seed_Magnetic_Fields_{TOV,BNS}.C),
// non-staggered branches only; GReTe evolves a vertex-centred Avec and
// recovers B from ComputeBFromA::curl.
//
// The math is a pure free function so it can be unit-tested without
// AMReX (Tests/GRMHD/test_seed_magnetic_field.cpp).  A thin device
// functor wraps it for use from an initial-data pass.

#include <cmath>

#ifndef AMREX_GPU_DEVICE
#define SEEDFIELD_DEFINED_GPU_MACROS
#define AMREX_GPU_DEVICE
#define AMREX_FORCE_INLINE inline
#endif

#ifdef AMREX_REAL_H_ // only when compiled inside the real AMReX build
// File-scope includes for the device functor below; must not be nested
// inside namespace bns.
#include "Coordinates.hpp"
#include "GRHydroPrimVariables.hpp"
#include "StateVariables.hpp"
#endif

namespace bns
{

enum class SeedFieldType
{
    tov_pressure,           // A_phi ∝ (P - P_cut)^n_s
    tov_density,            // A_phi ∝ (rho - rho_cut)
    bns_poloidal_interior,  // (P - P_cut)^n_s, star-centred lever arms
    bns_dipolar_everywhere  // Paschalidis et al. PRD 88 021504(R) 2013 Eq.(2)
};

struct SeedFieldParams
{
    SeedFieldType type = SeedFieldType::tov_pressure;
    double A_b   = 0.0;
    double P_cut = 0.0;
    double n_s   = 2.0;
    double rho_cut = 0.0;
    bool enable_varpi2  = true;
    // Read only by the BNS driver (Examples/BNS/BNSInitialData.cpp), never
    // by seed_vector_potential.
    bool P_cut_is_frac = false;
    bool two_NS_along_x = false;
    double x_c1 = 0.0, x_c2 = 0.0;
    double r_NS1 = 0.0, r_NS2 = 0.0;
    double r_zero_NS1 = 1.0, r_zero_NS2 = 1.0;
    double I_zero_NS1 = 0.0, I_zero_NS2 = 0.0;
};

//! Vector potential (lower-index Cartesian components) at one point.
//! `press` is required for all pressure prescriptions; `rho` only for
//! tov_density.  All four types set A_z = 0.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
seed_vector_potential(const SeedFieldParams &p, double x, double y, double z,
                      double press, double rho,
                      double &Ax, double &Ay, double &Az)
{
    Az = 0.0;
    const double zero = 0.0;

    switch (p.type)
    {
    case SeedFieldType::tov_pressure:
    {
        const double d = press - p.P_cut;
        const double f = p.A_b * std::pow(d > zero ? d : zero, p.n_s);
        Ax = -y * f;
        Ay =  x * f;
        if (!p.enable_varpi2)
        {
            const double varpi2 = x * x + y * y;
            Ax /= varpi2;
            Ay /= varpi2;
        }
        return;
    }
    case SeedFieldType::tov_density:
    {
        const double d = rho - p.rho_cut;
        const double f = p.A_b * (d > zero ? d : zero);
        Ax = -y * f;
        Ay =  x * f;
        if (!p.enable_varpi2)
        {
            const double varpi2 = x * x + y * y;
            Ax /= varpi2;
            Ay /= varpi2;
        }
        return;
    }
    case SeedFieldType::bns_poloidal_interior:
    {
        const double d = press - p.P_cut;
        const double f = p.A_b * std::pow(d > zero ? d : zero, p.n_s);
        Ax = -y * f;
        if (!p.two_NS_along_x)
        {
            Ay = x * f;
            return;
        }
        const double x1 = x - p.x_c1;
        const double x2 = x - p.x_c2;
        const double r1 = std::sqrt(x1 * x1 + y * y + z * z);
        const double r2 = std::sqrt(x2 * x2 + y * y + z * z);
        Ay = 0.0;
        if (r1 <= p.r_NS1) Ay = x1 * f;
        if (r2 <= p.r_NS2) Ay = x2 * f;
        return;
    }
    case SeedFieldType::bns_dipolar_everywhere:
    {
        const double pi = 3.141592653589793;
        const double x1 = x - p.x_c1;
        const double x2 = x - p.x_c2;
        const double r1 = std::sqrt(x1 * x1 + y * y + z * z);
        const double r2 = std::sqrt(x2 * x2 + y * y + z * z);
        const double varpi1_2 = x1 * x1 + y * y;
        const double varpi2_2 = x2 * x2 + y * y;
        const double r01 = p.r_zero_NS1 * p.r_NS1;
        const double r02 = p.r_zero_NS2 * p.r_NS2;
        const double Ap1 = pi * r01 * r01 * p.I_zero_NS1
            * std::pow(r01 * r01 + r1 * r1, -1.5)
            * (1.0 + 1.875 * r01 * r01 * (r01 * r01 + varpi1_2)
                   * std::pow(r01 * r01 + r1 * r1, -2.0));
        const double Ap2 = pi * r02 * r02 * p.I_zero_NS2
            * std::pow(r02 * r02 + r2 * r2, -1.5)
            * (1.0 + 1.875 * r02 * r02 * (r02 * r02 + varpi2_2)
                   * std::pow(r02 * r02 + r2 * r2, -2.0));
        Ax = -y * (Ap1 + Ap2);
        Ay = x1 * Ap1 + x2 * Ap2;
        return;
    }
    }
}

#ifdef AMREX_REAL_H_ // only when compiled inside the real AMReX build
//! Device functor: reads press (and rho for tov_density) from `prim`,
//! writes c_Avecx..c_Avecz and c_Psi=0 into `state`.  Coordinates are
//! measured from `centre` (code units).
struct SeedMagneticFieldFunctor
{
    SeedFieldParams params;
    amrex::GpuArray<amrex::Real, 3> centre{0.0, 0.0, 0.0};

    template <class PrimA4, class StateA4>
    AMREX_GPU_DEVICE void operator()(int ix, int iy, int iz, amrex::Real dx,
                                     const PrimA4 &prim,
                                     const StateA4 &state) const
    {
        const Coordinates coords(amrex::IntVect(ix, iy, iz), dx,
                                 {centre[0], centre[1], centre[2]});
        const double press = prim(ix, iy, iz, p_press);
        // p_rho is read for tov_density only; other types get 0.0 so we
        // never touch a component that may be out of range.
        const double rho   = (params.type == SeedFieldType::tov_density)
                                 ? static_cast<double>(prim(ix, iy, iz, p_rho))
                                 : 0.0;
        double Ax = 0.0, Ay = 0.0, Az = 0.0;
        seed_vector_potential(params, coords.x, coords.y, coords.z, press, rho,
                              Ax, Ay, Az);
        state(ix, iy, iz, c_Avecx) = Ax;
        state(ix, iy, iz, c_Avecy) = Ay;
        state(ix, iy, iz, c_Avecz) = Az;
        state(ix, iy, iz, c_Psi)   = 0.0;
    }
};
#endif

} // namespace bns

#ifdef SEEDFIELD_DEFINED_GPU_MACROS
#undef AMREX_GPU_DEVICE
#undef AMREX_FORCE_INLINE
#undef SEEDFIELD_DEFINED_GPU_MACROS
#endif

#endif /* SEEDMAGNETICFIELD_HPP_ */

/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#ifndef OTVORTEXINITIALDATA_HPP_
#define OTVORTEXINITIALDATA_HPP_

#include "Coordinates.hpp"
#include "GRHydroPrimVariables.hpp"
#include "StateVariables.hpp"
#include <AMReX_Array4.H>
#include <AMReX_REAL.H>
#include <cmath>

//! The special-relativistic Orszag-Tang vortex (Orszag & Tang 1979; Mignone &
//! Bodo 2006; Del Zanna et al. 2007, sec. 4.3; Beckwith & Stone 2011,
//! sec. 4.8): a doubly periodic, smooth 2-D initial state that develops
//! shocks and turbulence. There is no exact solution at late times; results
//! are compared with published runs of the same setup.
//!
//! Sets the CCZ4 variables to flat Minkowski, the GRMHD primitives (rho,
//! press, eps, vel, Bvec) to the profile below, Avec to a closed-form vector
//! potential with curl(Avec) = B (checked in
//! Tests/GRMHD/test_ot_vortex_vecpot.cpp), and Psi = 0.
//!
//! Profile, for x,y in [0, 2*pi), with B0 = 1 and no 4*pi factor:
//!     rho   = rho0 = 25 / (36*pi)
//!     press = p0   = 5  / (12*pi)
//!     v_x   = -0.5 * sin(y)
//!     v_y   =  0.5 * sin(x)
//!     v_z   =  0
//!     B_x   = -sin(y)
//!     B_y   =  sin(2*x)
//!     B_z   =  0
//!
//! Both field components have zero mean over a period, so a periodic vector
//! potential exists and no ComputeBFromA::BackgroundField is needed:
//!     A_z(x, y) = cos(y) + 0.5*cos(2*x),   A_x = A_y = 0
//! gives  d(A_z)/dy = -sin(y) = B_x  and  -d(A_z)/dx = sin(2*x) = B_y.
class OTVortexInitialData
{
  public:
    struct params_t
    {
        amrex::Real rho0        = 25.0 / (36.0 * M_PI);
        amrex::Real p0          = 5.0 / (12.0 * M_PI);
        amrex::Real v0          = 0.5;
        amrex::Real B0          = 1.0;
        amrex::Real adiab_gamma = 5.0 / 3.0;
    };

    AMREX_FORCE_INLINE
    OTVortexInitialData(params_t a_params, amrex::Real a_dx)
        : m_params(a_params), m_dx(a_dx)
    {
    }

    AMREX_GPU_DEVICE void
    operator()(int ix, int iy, int iz, const amrex::Array4<amrex::Real> &state,
               const amrex::Array4<amrex::Real> &prim) const
    {
        Coordinates coords(amrex::IntVect(ix, iy, iz), m_dx);
        const amrex::Real x = coords.x;
        const amrex::Real y = coords.y;

        const amrex::CellData<amrex::Real> &cell = state.cellData(ix, iy, iz);

        // --- CCZ4 sector: flat Minkowski ---
        cell[c_chi]   = 1.0;
        cell[c_h11]   = 1.0;
        cell[c_h22]   = 1.0;
        cell[c_h33]   = 1.0;
        cell[c_lapse] = 1.0;
        // c_K, c_A11.., c_Theta, c_Gamma1.., c_shift1.., off-diagonal
        // c_h12/h13/h23 are left at zero, matching the caller's
        // pre-zeroed state.

        // --- GRMHD primitives ---
        prim(ix, iy, iz, p_rho)   = m_params.rho0;
        prim(ix, iy, iz, p_press) = m_params.p0;
        prim(ix, iy, iz, p_eps) =
            m_params.p0 / (m_params.rho0 * (m_params.adiab_gamma - 1.0));
        prim(ix, iy, iz, p_velx) = -m_params.v0 * std::sin(y);
        prim(ix, iy, iz, p_vely) = m_params.v0 * std::sin(x);
        prim(ix, iy, iz, p_velz) = 0.0;
        prim(ix, iy, iz, p_Bvecx) = -m_params.B0 * std::sin(y);
        prim(ix, iy, iz, p_Bvecy) = m_params.B0 * std::sin(2.0 * x);
        prim(ix, iy, iz, p_Bvecz) = 0.0;

        // --- Vector potential: see the class header derivation. Only
        // A_z is nonzero; no background field is needed (both B
        // components have zero mean over the periodic domain).
        cell[c_Avecx] = 0.0;
        cell[c_Avecy] = 0.0;
        cell[c_Avecz] =
            m_params.B0 * (std::cos(y) + 0.5 * std::cos(2.0 * x));
        cell[c_Psi] = 0.0;

        // dens/scon/tau are left at zero here; OTVortexLevel::initData()
        // runs a host-side prim2con pass immediately after this functor,
        // matching AlfvenWaveInitialData's/BalsaraInitialData's own
        // convention.
    }

  protected:
    params_t m_params;
    amrex::Real m_dx;
};

#endif /* OTVORTEXINITIALDATA_HPP_ */

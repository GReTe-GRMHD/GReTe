/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef BALSARAINITIALDATA_HPP_
#define BALSARAINITIALDATA_HPP_

#include "Coordinates.hpp"
#include "GRHydroPrimVariables.hpp"
#include "StateVariables.hpp"
#include <AMReX_Array4.H>
#include <AMReX_REAL.H>

//! The five Balsara (1999, ApJS 132:83) relativistic-MHD shock-tube
//! tests, as a generic 1-D-along-x Riemann-problem initial-data functor.
//! The reference initial states are listed in params_balsara{1..5}.txt.
//! Sets:
//!  - the CCZ4 sector to flat Minkowski (all five tests are posed in
//!    static Minkowski spacetime);
//!  - the GRMHD primitives (rho, press, eps, vel, Bvec) to the left or
//!    right constant state, selected by x < x0;
//!  - Avec, from a piecewise-linear vector potential whose curl
//!    reproduces the perpendicular field components By(x)/Bz(x) exactly
//!    (see the operator() comment below and design spec sec. 4). The
//!    shared Bx (identical left and right in every Balsara test) is
//!    carried outside Avec, via grmhd.B_background, the same
//!    convention AlfvenWaveInitialData uses for its uniform field;
//!  - Psi = 0.
class BalsaraInitialData
{
  public:
    struct params_t
    {
        amrex::Real rho_L = 1.0;
        amrex::Real rho_R = 1.0;
        amrex::Real press_L = 1.0;
        amrex::Real press_R = 1.0;
        amrex::Real velx_L = 0.0;
        amrex::Real velx_R = 0.0;
        amrex::Real vely_L = 0.0;
        amrex::Real vely_R = 0.0;
        amrex::Real velz_L = 0.0;
        amrex::Real velz_R = 0.0;
        amrex::Real Bx     = 0.0; // shared: Bx_L == Bx_R in every Balsara test
        amrex::Real By_L   = 0.0;
        amrex::Real By_R   = 0.0;
        amrex::Real Bz_L   = 0.0;
        amrex::Real Bz_R   = 0.0;
        amrex::Real x0           = 0.5;
        amrex::Real adiab_gamma  = 5.0 / 3.0;
    };

    AMREX_FORCE_INLINE
    BalsaraInitialData(params_t a_params, amrex::Real a_dx)
        : m_params(a_params), m_dx(a_dx)
    {
    }

    AMREX_GPU_DEVICE void
    operator()(int ix, int iy, int iz, const amrex::Array4<amrex::Real> &state,
               const amrex::Array4<amrex::Real> &prim) const
    {
        Coordinates coords(amrex::IntVect(ix, iy, iz), m_dx);
        const amrex::Real x    = coords.x;
        const bool left = x < m_params.x0;

        const amrex::Real rho   = left ? m_params.rho_L : m_params.rho_R;
        const amrex::Real press = left ? m_params.press_L : m_params.press_R;
        const amrex::Real velx  = left ? m_params.velx_L : m_params.velx_R;
        const amrex::Real vely  = left ? m_params.vely_L : m_params.vely_R;
        const amrex::Real velz  = left ? m_params.velz_L : m_params.velz_R;
        const amrex::Real By    = left ? m_params.By_L : m_params.By_R;
        const amrex::Real Bz    = left ? m_params.Bz_L : m_params.Bz_R;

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
        prim(ix, iy, iz, p_rho)   = rho;
        prim(ix, iy, iz, p_press) = press;
        prim(ix, iy, iz, p_eps) =
            press / (rho * (m_params.adiab_gamma - 1.0));
        prim(ix, iy, iz, p_velx)  = velx;
        prim(ix, iy, iz, p_vely)  = vely;
        prim(ix, iy, iz, p_velz)  = velz;
        prim(ix, iy, iz, p_Bvecx) = m_params.Bx;
        prim(ix, iy, iz, p_Bvecy) = By;
        prim(ix, iy, iz, p_Bvecz) = Bz;

        // --- Vector potential for the perpendicular field only (Bx is
        // carried by grmhd.B_background; see the class header comment):
        // a piecewise-linear ramp whose slope is constant on each side of
        // x0, so that d(Az)/dx = -By(x) and d(Ay)/dx = Bz(x) away from
        // the single kink at x0, reproducing the step-function By/Bz
        // exactly. Unlike the Alfven wave's periodic domain, this domain
        // uses outflow BCs in x, so there is no topological obstruction
        // (Stokes' theorem) to a vector potential whose derivative is a
        // step function.
        const amrex::Real dx_from_x0 = x - m_params.x0;
        cell[c_Avecx] = 0.0;
        cell[c_Avecy] = Bz * dx_from_x0;
        cell[c_Avecz] = -By * dx_from_x0;
        cell[c_Psi]   = 0.0;

        // dens/scon/tau are left at zero here; BalsaraLevel::initData()
        // runs a host-side prim2con pass immediately after this functor,
        // matching AlfvenWaveInitialData's own convention.
    }

  protected:
    params_t m_params;
    amrex::Real m_dx;
};

#endif /* BALSARAINITIALDATA_HPP_ */

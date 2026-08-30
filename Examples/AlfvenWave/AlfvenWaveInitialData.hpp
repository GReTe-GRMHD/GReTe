/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef ALFVENWAVEINITIALDATA_HPP_
#define ALFVENWAVEINITIALDATA_HPP_

#include "Coordinates.hpp"
#include "GRHydroPrimVariables.hpp"
#include "StateVariables.hpp"
#include <AMReX_Array4.H>
#include <AMReX_REAL.H>
#include <cmath>

//! The large-amplitude circularly-polarized Alfven wave initial data from
//! del Zanna et al. (2007) (the ECHO paper), sec. 4.1; see
//! planning/grteclyn_echo_alfven_wave_plan.md. Sets:
//!  - the CCZ4 sector to flat Minkowski (the test is explicitly "in flat
//!    space-time");
//!  - the GRMHD primitives (rho, press, eps, vel, Bvec) to the exact CP
//!    wave solution;
//!  - Avec directly, from a closed-form vector potential whose curl
//!    reproduces the wave's perturbation field; the uniform B^x = B0 is
//!    carried by grmhd.B_background (see ComputeBFromA::BackgroundField);
//!  - Psi = 0.
//!
//! Only the 1-D-along-x case is implemented with a closed-form vector
//! potential. The 2-D-diagonal case is not implemented: `diagonal_2d` is
//! accepted as a parameter but amrex::Abort()s if set, rather than
//! silently producing a wrong vector potential.
class AlfvenWaveInitialData
{
  public:
    struct params_t
    {
        amrex::Real rho0 = 1.0;
        amrex::Real p0   = 1.0;
        amrex::Real B0   = 1.0;
        amrex::Real eta  = 1.0;
        amrex::Real adiab_gamma = 4.0 / 3.0;
        int k                  = 1;
        bool diagonal_2d       = false;
    };

    AMREX_FORCE_INLINE
    AlfvenWaveInitialData(params_t a_params, amrex::Real a_dx)
        : m_params(a_params), m_dx(a_dx)
    {
        // Solve the quadratic for v_A^2 once (constant over the grid),
        // following planning/grteclyn_echo_alfven_wave_plan.md sec. 1
        // (itself Eq. (eq:v_A) of the ECHO paper).
        const amrex::Real h =
            1.0 + a_params.adiab_gamma / (a_params.adiab_gamma - 1.0) *
                     a_params.p0 / a_params.rho0;
        const amrex::Real rhoh  = a_params.rho0 * h;
        const amrex::Real denom = rhoh + a_params.B0 * a_params.B0 *
                                            (1.0 + a_params.eta * a_params.eta);
        const amrex::Real ratio = 2.0 * a_params.eta * a_params.B0 * a_params.B0 / denom;
        const amrex::Real disc  = 1.0 - ratio * ratio;
        m_vA2 = (a_params.B0 * a_params.B0 / denom) / (0.5 * (1.0 + std::sqrt(disc)));
    }

    //! Sets the CCZ4 sector (via `state`) to flat Minkowski, and the
    //! GRMHD sector: Avec/Psi via `state`, primitives via `prim`. Caller
    //! is expected to have zeroed `state` first (e.g.
    //! `state_new.setVal(0.0)`), matching BinaryBHLevel::initData()'s
    //! "zero, then set" convention.
    AMREX_GPU_DEVICE void
    operator()(int ix, int iy, int iz, const amrex::Array4<amrex::Real> &state,
               const amrex::Array4<amrex::Real> &prim) const
    {
        if (m_params.diagonal_2d)
        {
            amrex::Abort("AlfvenWaveInitialData: the 2-D diagonal case is "
                         "not implemented -- see "
                         "planning/grteclyn_echo_alfven_wave_plan.md sec. "
                         "4b.");
        }

        Coordinates coords(amrex::IntVect(ix, iy, iz), m_dx);
        const amrex::Real x = coords.x;

        const amrex::Real vA   = std::sqrt(m_vA2);
        const amrex::Real kx   = m_params.k * x;
        const amrex::Real Bx   = m_params.B0;
        const amrex::Real By   = m_params.eta * m_params.B0 * std::cos(kx);
        const amrex::Real Bz   = m_params.eta * m_params.B0 * std::sin(kx);
        const amrex::Real vely = -vA * By / m_params.B0;
        const amrex::Real velz = -vA * Bz / m_params.B0;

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
        prim(ix, iy, iz, p_velx)  = 0.0;
        prim(ix, iy, iz, p_vely)  = vely;
        prim(ix, iy, iz, p_velz)  = velz;
        prim(ix, iy, iz, p_Bvecx) = Bx;
        prim(ix, iy, iz, p_Bvecy) = By;
        prim(ix, iy, iz, p_Bvecz) = Bz;

        // --- Vector potential for the perturbation only (closed form,
        // derived in this file's header comment): A_x = 0,
        // A_y(x) = -(eta*B0/k) cos(kx),
        // A_z(x) = -(eta*B0/k) sin(kx),
        // so that curl(A) = (0, eta*B0*cos(kx), eta*B0*sin(kx)).
        //
        // The uniform B^x = B0 cannot come from a periodic Avec (see
        // ComputeBFromA::BackgroundField); params.txt sets it through
        // grmhd.B_background. Checked by
        // Tests/GRMHD/test_bfroma_periodic.cpp. ---
        cell[c_Avecx] = 0.0;
        cell[c_Avecy] = -(m_params.eta * m_params.B0 / m_params.k) * std::cos(kx);
        cell[c_Avecz] =
            -(m_params.eta * m_params.B0 / m_params.k) * std::sin(kx);
        cell[c_Psi] = 0.0;

        // dens/scon/tau are left at zero here; AlfvenWaveLevel::initData()
        // runs a host-side prim2con pass immediately after this functor
        // (GRHydroCon2Prim::to_conserved), matching GRMHDRHS.cpp's own
        // pass structure.
    }

  protected:
    params_t m_params;
    amrex::Real m_dx;
    amrex::Real m_vA2;
};

#endif /* ALFVENWAVEINITIALDATA_HPP_ */

/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef TOVINITIALDATA_HPP_
#define TOVINITIALDATA_HPP_

#include "Coordinates.hpp"
#include "GRHydroPrimVariables.hpp"
#include "StateVariables.hpp"
#include "TOVSolver.hpp"
#include <AMReX_Array4.H>
#include <AMReX_REAL.H>
#include <array>
#include <cmath>

//! A static (non-rotating) neutron star: the Tolman-Oppenheimer-Volkoff
//! (TOV) solution for a cold polytrope, mapped onto the Cartesian grid in
//! isotropic coordinates (see TOVSolver.hpp for the equations). Host only,
//! since the interpolation tables are std::vector.
//!
//! The metric is conformally flat (gamma_ij = psi4 * delta_ij), so
//! h_ij = delta_ij, chi = 1/psi4 and Gamma^i = 0. The solution is static and
//! time-symmetric, so K_ij = 0 and the shift is zero.
class TOVInitialData
{
  public:
    struct params_t
    {
        double rho_center = 1.28e-3;
        double K           = 100.0;
        double Gamma        = 2.0;
        double rho_atmo      = 1.0e-13;
        // Star centre in domain (code-unit) coordinates; default filled
        // in from the domain centre by SimulationParameters.
        std::array<amrex::Real, 3> centre{0.0, 0.0, 0.0};
    };

    explicit TOVInitialData(const params_t &a_params)
        : m_params(a_params),
          m_solver([&]
                   {
                       tov::params_t sp;
                       sp.rho_center = a_params.rho_center;
                       sp.K          = a_params.K;
                       sp.Gamma      = a_params.Gamma;
                       sp.rho_atmo   = a_params.rho_atmo;
                       return sp;
                   }())
    {
    }

    double gravitational_mass() const { return m_solver.gravitational_mass(); }
    double areal_radius() const { return m_solver.areal_radius(); }
    double isotropic_radius() const { return m_solver.isotropic_radius(); }

    void operator()(int ix, int iy, int iz, amrex::Real dx,
                    const amrex::Array4<amrex::Real> &state,
                    const amrex::Array4<amrex::Real> &prim) const
    {
        const Coordinates coords(amrex::IntVect(ix, iy, iz), dx, m_params.centre);
        const double rbar = std::sqrt(coords.x * coords.x + coords.y * coords.y +
                                      coords.z * coords.z);
        const tov::TOVPoint p = m_solver.evaluate(rbar);

        const amrex::CellData<amrex::Real> &cell = state.cellData(ix, iy, iz);

        // --- CCZ4 sector: exactly conformally flat, static, time-symmetric ---
        cell[c_chi]   = 1.0 / p.psi4;
        cell[c_h11]   = 1.0;
        cell[c_h22]   = 1.0;
        cell[c_h33]   = 1.0;
        cell[c_lapse] = p.alpha;
        // c_K, c_A11.., c_Theta, c_Gamma1.., c_shift1.., off-diagonal
        // c_h12/h13/h23 are left at zero, matching the caller's
        // pre-zeroed state, all exactly correct for this solution
        // (K=0, A_ij=0, shift=0, Gamma^i=0 as the class comment derives).

        // --- GRMHD primitives: static fluid, unmagnetised ---
        prim(ix, iy, iz, p_rho)   = p.rho;
        prim(ix, iy, iz, p_press) = p.press;
        prim(ix, iy, iz, p_eps)   = p.eps;
        prim(ix, iy, iz, p_velx)  = 0.0;
        prim(ix, iy, iz, p_vely)  = 0.0;
        prim(ix, iy, iz, p_velz)  = 0.0;
        prim(ix, iy, iz, p_Bvecx) = 0.0;
        prim(ix, iy, iz, p_Bvecy) = 0.0;
        prim(ix, iy, iz, p_Bvecz) = 0.0;

        cell[c_Avecx] = 0.0;
        cell[c_Avecy] = 0.0;
        cell[c_Avecz] = 0.0;
        cell[c_Psi]   = 0.0;

        // dens/scon/tau are left at zero here; TOVLevel::initData()
        // runs a host-side prim2con pass immediately after this functor,
        // matching every other Example's convention.
    }

  private:
    params_t m_params;
    tov::TOVSolver m_solver;
};

#endif /* TOVINITIALDATA_HPP_ */

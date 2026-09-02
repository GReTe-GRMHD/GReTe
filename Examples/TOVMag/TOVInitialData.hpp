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
#include "SeedMagneticField.hpp"
#include "TOVSolver.hpp"
#include <AMReX_Array4.H>
#include <AMReX_REAL.H>
#include <array>
#include <cmath>

//! A static TOV neutron star (see ../TOV/TOVInitialData.hpp) plus a poloidal
//! seed magnetic field, added without changing the fluid or the metric.
//!
//! Seed field: the "single loop" poloidal prescription (Ciolfi et al. 2017;
//! also AsterX's AsterSeeds/src/magTOV.cxx, with the same defaults
//! press_cut=0.04, Avec_kappa=2.0). With P_max the central pressure,
//!
//!   P_cut  = press_cut * P_max
//!   f(P)   = max(P(rbar) - P_cut, 0)^Avec_kappa
//!   A_phi  = A_b * varpi^2 * f(P),   varpi^2 = x^2 + y^2
//!
//! where A_phi is the coordinate azimuthal component about the z-axis. With
//! dphi = (x dy - y dx)/varpi^2 the Cartesian components are
//!
//!   A_x = -y * A_b * f(P),   A_y = x * A_b * f(P),   A_z = 0.
//!
//! The field is confined to the interior, and for Avec_kappa = 2 f and its
//! first derivative vanish at P = P_cut, so there is no current sheet there.
class TOVInitialData
{
  public:
    struct params_t
    {
        double rho_center = 1.28e-3;
        double K           = 100.0;
        double Gamma        = 2.0;
        double rho_atmo      = 1.0e-7;
        std::array<amrex::Real, 3> centre{0.0, 0.0, 0.0};
        // --- seed poloidal field (Ciolfi+2017 / AsterX magTOV defaults) ---
        double Ab           = 0.0;  // field-strength normalisation, code units
        double press_cut     = 0.04; // fraction of central pressure
        double Avec_kappa   = 2.0;  // confinement exponent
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
                   }()),
          m_press_max(m_solver.evaluate(0.0).press)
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

        // --- CCZ4 sector: exactly conformally flat, static, time-symmetric
        // (unchanged by the seed field; see ../TOV/TOVInitialData.hpp) ---
        cell[c_chi]   = 1.0 / p.psi4;
        cell[c_h11]   = 1.0;
        cell[c_h22]   = 1.0;
        cell[c_h33]   = 1.0;
        cell[c_lapse] = p.alpha;

        // --- GRMHD primitives: static fluid (B is recomputed from curl(Avec)
        // by TOVLevel::initData() right after this functor, so p_Bvec* here
        // is only a placeholder that pass gets overwritten) ---
        prim(ix, iy, iz, p_rho)   = p.rho;
        prim(ix, iy, iz, p_press) = p.press;
        prim(ix, iy, iz, p_eps)   = p.eps;
        prim(ix, iy, iz, p_velx)  = 0.0;
        prim(ix, iy, iz, p_vely)  = 0.0;
        prim(ix, iy, iz, p_velz)  = 0.0;
        prim(ix, iy, iz, p_Bvecx) = 0.0;
        prim(ix, iy, iz, p_Bvecy) = 0.0;
        prim(ix, iy, iz, p_Bvecz) = 0.0;

        // --- Poloidal seed vector potential, via the shared port of ET's
        // Seed_Magnetic_Fields (tov_pressure prescription).  Algebraically
        // identical to the previous inline form:
        //   f = A_b (P - press_cut*P_max)^n_s ; A_x = -y f, A_y = x f.
        bns::SeedFieldParams sfp{};
        sfp.type          = bns::SeedFieldType::tov_pressure;
        sfp.A_b           = m_params.Ab;
        sfp.P_cut         = m_params.press_cut * m_press_max;
        sfp.n_s           = m_params.Avec_kappa;
        sfp.enable_varpi2 = true;
        double a_x = 0.0, a_y = 0.0, a_z = 0.0;
        bns::seed_vector_potential(sfp, coords.x, coords.y, coords.z, p.press,
                                   p.rho, a_x, a_y, a_z);
        cell[c_Avecx] = a_x;
        cell[c_Avecy] = a_y;
        cell[c_Avecz] = a_z;
        cell[c_Psi]   = 0.0;

        // dens/scon/tau are left at zero here; TOVLevel::initData()
        // runs a host-side prim2con pass after the curl(Avec) pass.
    }

  private:
    params_t m_params;
    tov::TOVSolver m_solver;
    double m_press_max;
};

#endif /* TOVINITIALDATA_HPP_ */

/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef BNS_BNSINITIALDATA_HPP_
#define BNS_BNSINITIALDATA_HPP_

#include <array>
#include <string>

#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include "GRHydroCon2Prim.hpp"
#include "SeedMagneticField.hpp"

//! Loads LORENE Meudon Bin_NS initial data for a binary neutron star and
//! (optionally) seeds a poloidal magnetic vector potential.  Only the
//! LORENE-linked converter (Tools/LoreneToAMReX) calls this; the
//! evolution build starts from the checkpoint the converter writes.
class BNSInitialData
{
  public:
    struct params_t
    {
        std::string id_file;
        //! Filled from the LORENE file by
        //! SimulationParameters::initial_params (K in code units).
        double eos_gamma = 0.0;
        double eos_k     = 0.0;
        double rho_atmo  = 1.0e-13;
        std::array<amrex::Real, 3> centre{0.0, 0.0, 0.0};
    };

    //! Fill the evolved state / primitive / metric / curvature MultiFabs
    //! on one level from the LORENE data plus the seed field.
    static void fill_level(const params_t &p, const bns::SeedFieldParams &seed,
                           amrex::MultiFab &state, amrex::MultiFab &prim,
                           amrex::MultiFab &metric, amrex::MultiFab &curv,
                           const amrex::Geometry &geom, GRHydroCon2Prim &c2p);
};

#endif /* BNS_BNSINITIALDATA_HPP_ */

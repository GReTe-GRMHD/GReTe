/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#ifndef SIMULATIONPARAMETERS_HPP_
#define SIMULATIONPARAMETERS_HPP_

#include "BaseParameterChecker.hpp"
#include "CCZ4RHS.hpp"
#include "GRHydroCon2Prim.hpp"
#include "GRParmParse.hpp"
#include "MovingPunctureGauge.hpp"
#include "OTVortexInitialData.hpp"

class SimulationParameters
{
  public:
    SimulationParameters() = delete;

    static void check_params()
    {
        BaseParameterChecker::check_params();
        CCZ4_params_t::check_params();
        MovingPunctureGauge<FourthOrderDerivatives>::params_t::check_params();

        GRParmParse pp;
        OTVortexInitialData::params_t initial_params;
        pp.queryAdd("otvortex_rho0", initial_params.rho0);
        pp.queryAdd("otvortex_p0", initial_params.p0);
        pp.queryAdd("otvortex_v0", initial_params.v0);
        pp.queryAdd("otvortex_B0", initial_params.B0);
        pp.queryAdd("otvortex_adiab_gamma", initial_params.adiab_gamma);

        if (initial_params.rho0 <= 0.0)
            pp.error("otvortex_rho0", "must be positive");
        if (initial_params.p0 <= 0.0)
            pp.error("otvortex_p0", "must be positive");
        if (initial_params.adiab_gamma <= 1.0)
            pp.error("otvortex_adiab_gamma", "must be greater than one");

        GRHydroCon2Prim::Params con2prim_params;
        pp.queryAdd("con2prim_gamma_ideal", con2prim_params.gamma_ideal);
        pp.queryAdd("con2prim_rho_atmo", con2prim_params.rho_atmo);
        pp.queryAdd("con2prim_rho_strict", con2prim_params.rho_strict);
        pp.queryAdd("con2prim_z_lim", con2prim_params.z_lim);
        pp.queryAdd("con2prim_b_lim", con2prim_params.b_lim);
        pp.queryAdd("con2prim_acc", con2prim_params.acc);
        pp.queryAdd("con2prim_max_iter", con2prim_params.max_iter);

        amrex::Real xi_damping = 1.5;
        pp.queryAdd("xi_damping", xi_damping);

        int fixed_spacetime = 1;
        pp.queryAdd("fixed_spacetime", fixed_spacetime);
    }

    static OTVortexInitialData::params_t initial_params()
    {
        GRParmParse pp;
        OTVortexInitialData::params_t params;
        pp.get("otvortex_rho0", params.rho0);
        pp.get("otvortex_p0", params.p0);
        pp.get("otvortex_v0", params.v0);
        pp.get("otvortex_B0", params.B0);
        pp.get("otvortex_adiab_gamma", params.adiab_gamma);
        return params;
    }

    static GRHydroCon2Prim::Params con2prim_params()
    {
        GRParmParse pp;
        GRHydroCon2Prim::Params params;
        params.gamma_ideal = initial_params().adiab_gamma;
        pp.get("con2prim_gamma_ideal", params.gamma_ideal);
        pp.get("con2prim_rho_atmo", params.rho_atmo);
        pp.get("con2prim_rho_strict", params.rho_strict);
        pp.get("con2prim_z_lim", params.z_lim);
        pp.get("con2prim_b_lim", params.b_lim);
        pp.get("con2prim_acc", params.acc);
        pp.get("con2prim_max_iter", params.max_iter);
        return params;
    }

    //! Whether to hold the spacetime fixed (the Cowling approximation).
    //! Default true: OT vortex is a special-relativistic test, posed on
    //! a fixed Minkowski background (see AlfvenWave/Balsara
    //! SimulationParameters.hpp for the identical rationale).
    static bool fixed_spacetime()
    {
        int value = 1;
        amrex::ParmParse pp;
        pp.query("fixed_spacetime", value);
        return value != 0;
    }

    static amrex::Real xi_damping()
    {
        GRParmParse pp;
        amrex::Real value{};
        pp.get("xi_damping", value);
        return value;
    }
};

#endif /* SIMULATIONPARAMETERS_HPP_ */

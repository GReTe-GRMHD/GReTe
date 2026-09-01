/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#ifndef SIMULATIONPARAMETERS_HPP_
#define SIMULATIONPARAMETERS_HPP_

#include "BalsaraInitialData.hpp"
#include "BaseParameterChecker.hpp"
#include "CCZ4RHS.hpp"
#include "GRHydroCon2Prim.hpp"
#include "GRParmParse.hpp"
#include "MovingPunctureGauge.hpp"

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
        BalsaraInitialData::params_t initial_params;
        pp.queryAdd("balsara_rho_L", initial_params.rho_L);
        pp.queryAdd("balsara_rho_R", initial_params.rho_R);
        pp.queryAdd("balsara_press_L", initial_params.press_L);
        pp.queryAdd("balsara_press_R", initial_params.press_R);
        pp.queryAdd("balsara_velx_L", initial_params.velx_L);
        pp.queryAdd("balsara_velx_R", initial_params.velx_R);
        pp.queryAdd("balsara_vely_L", initial_params.vely_L);
        pp.queryAdd("balsara_vely_R", initial_params.vely_R);
        pp.queryAdd("balsara_velz_L", initial_params.velz_L);
        pp.queryAdd("balsara_velz_R", initial_params.velz_R);
        pp.queryAdd("balsara_Bx", initial_params.Bx);
        pp.queryAdd("balsara_By_L", initial_params.By_L);
        pp.queryAdd("balsara_By_R", initial_params.By_R);
        pp.queryAdd("balsara_Bz_L", initial_params.Bz_L);
        pp.queryAdd("balsara_Bz_R", initial_params.Bz_R);
        pp.queryAdd("balsara_x0", initial_params.x0);
        pp.queryAdd("balsara_adiab_gamma", initial_params.adiab_gamma);

        if (initial_params.rho_L <= 0.0)
            pp.error("balsara_rho_L", "must be positive");
        if (initial_params.rho_R <= 0.0)
            pp.error("balsara_rho_R", "must be positive");
        if (initial_params.press_L <= 0.0)
            pp.error("balsara_press_L", "must be positive");
        if (initial_params.press_R <= 0.0)
            pp.error("balsara_press_R", "must be positive");
        if (initial_params.adiab_gamma <= 1.0)
            pp.error("balsara_adiab_gamma", "must be greater than one");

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

    static BalsaraInitialData::params_t initial_params()
    {
        GRParmParse pp;
        BalsaraInitialData::params_t params;
        pp.get("balsara_rho_L", params.rho_L);
        pp.get("balsara_rho_R", params.rho_R);
        pp.get("balsara_press_L", params.press_L);
        pp.get("balsara_press_R", params.press_R);
        pp.get("balsara_velx_L", params.velx_L);
        pp.get("balsara_velx_R", params.velx_R);
        pp.get("balsara_vely_L", params.vely_L);
        pp.get("balsara_vely_R", params.vely_R);
        pp.get("balsara_velz_L", params.velz_L);
        pp.get("balsara_velz_R", params.velz_R);
        pp.get("balsara_Bx", params.Bx);
        pp.get("balsara_By_L", params.By_L);
        pp.get("balsara_By_R", params.By_R);
        pp.get("balsara_Bz_L", params.Bz_L);
        pp.get("balsara_Bz_R", params.Bz_R);
        pp.get("balsara_x0", params.x0);
        pp.get("balsara_adiab_gamma", params.adiab_gamma);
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
    //! Default true: every Balsara test's exact solution is derived on a
    //! fixed Minkowski background (see AlfvenWave/SimulationParameters.hpp
    //! for the identical rationale in that example).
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

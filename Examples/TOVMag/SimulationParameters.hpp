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
#include "TOVInitialData.hpp"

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
        TOVInitialData::params_t initial_params;
        pp.queryAdd("tov_rho_center", initial_params.rho_center);
        pp.queryAdd("tov_K", initial_params.K);
        pp.queryAdd("tov_Gamma", initial_params.Gamma);
        pp.queryAdd("tov_rho_atmo", initial_params.rho_atmo);
        pp.queryAdd("seed_field.A_b", initial_params.Ab);
        pp.queryAdd("seed_field.P_cut_frac", initial_params.press_cut);
        pp.queryAdd("seed_field.n_s", initial_params.Avec_kappa);

        if (initial_params.rho_center <= 0.0)
            pp.error("tov_rho_center", "must be positive");
        if (initial_params.K <= 0.0)
            pp.error("tov_K", "must be positive");
        if (initial_params.Gamma <= 1.0)
            pp.error("tov_Gamma", "must be greater than one");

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

    static TOVInitialData::params_t initial_params()
    {
        GRParmParse pp;
        TOVInitialData::params_t params;
        pp.get("tov_rho_center", params.rho_center);
        pp.get("tov_K", params.K);
        pp.get("tov_Gamma", params.Gamma);
        pp.get("tov_rho_atmo", params.rho_atmo);
        pp.get("seed_field.A_b", params.Ab);
        pp.get("seed_field.P_cut_frac", params.press_cut);
        pp.get("seed_field.n_s", params.Avec_kappa);
        return params;
    }

    static GRHydroCon2Prim::Params con2prim_params()
    {
        GRParmParse pp;
        GRHydroCon2Prim::Params params;
        params.gamma_ideal = initial_params().Gamma;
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
    //! Default true: the star is evolved on its own exact static
    //! background, which isolates the fluid scheme (AFD-WENO+HLLE+con2prim)
    //! from the spacetime evolution. Set to 0 to evolve CCZ4 as well; the
    //! star should then stay in equilibrium, the standard test of a
    //! coupled matter+CCZ4 evolution.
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

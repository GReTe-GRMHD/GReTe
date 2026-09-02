/* GReTe
 * Copyright 2026 GReTe.
 * Please refer to LICENSE in GReTe's root directory.
 */

#ifndef SIMULATIONPARAMETERS_HPP_
#define SIMULATIONPARAMETERS_HPP_

#include "BaseParameterChecker.hpp"
#include "CCZ4RHS.hpp"
#include "GRHydroCon2Prim.hpp"
#include "GRParmParse.hpp"
#include "KelvinHelmholtzInitialData.hpp"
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
        KelvinHelmholtzInitialData::params_t initial_params;
        pp.queryAdd("kh_rho1", initial_params.rho1);
        pp.queryAdd("kh_rho2", initial_params.rho2);
        pp.queryAdd("kh_U1", initial_params.U1);
        pp.queryAdd("kh_U2", initial_params.U2);
        pp.queryAdd("kh_press0", initial_params.press0);
        pp.queryAdd("kh_smoothing_L", initial_params.smoothing_L);
        pp.queryAdd("kh_vy_amplitude", initial_params.vy_amplitude);
        pp.queryAdd("kh_xi_rnd", initial_params.xi_rnd);
        pp.queryAdd("kh_mode", initial_params.mode);
        pp.queryAdd("kh_Bx0", initial_params.Bx0);
        pp.queryAdd("kh_adiab_gamma", initial_params.adiab_gamma);

        if (initial_params.rho1 <= 0.0)
            pp.error("kh_rho1", "must be positive");
        if (initial_params.rho2 <= 0.0)
            pp.error("kh_rho2", "must be positive");
        if (initial_params.press0 <= 0.0)
            pp.error("kh_press0", "must be positive");
        if (initial_params.smoothing_L <= 0.0)
            pp.error("kh_smoothing_L", "must be positive");
        if (initial_params.xi_rnd < 0.0)
            pp.error("kh_xi_rnd", "must be non-negative");
        if (initial_params.adiab_gamma <= 1.0)
            pp.error("kh_adiab_gamma", "must be greater than one");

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

    static KelvinHelmholtzInitialData::params_t initial_params()
    {
        GRParmParse pp;
        KelvinHelmholtzInitialData::params_t params;
        pp.get("kh_rho1", params.rho1);
        pp.get("kh_rho2", params.rho2);
        pp.get("kh_U1", params.U1);
        pp.get("kh_U2", params.U2);
        pp.get("kh_press0", params.press0);
        pp.get("kh_smoothing_L", params.smoothing_L);
        pp.get("kh_vy_amplitude", params.vy_amplitude);
        pp.get("kh_xi_rnd", params.xi_rnd);
        pp.get("kh_mode", params.mode);
        pp.get("kh_Bx0", params.Bx0);
        pp.get("kh_adiab_gamma", params.adiab_gamma);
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
    //! Default TRUE: the Kelvin-Helmholtz test is posed as a
    //! SPECIAL-relativistic problem on a fixed Minkowski background (see
    //! Examples/OTVortex/Examples/AlfvenWave/Examples/Balsara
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

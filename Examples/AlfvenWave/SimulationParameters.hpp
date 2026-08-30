/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#ifndef SIMULATIONPARAMETERS_HPP_
#define SIMULATIONPARAMETERS_HPP_

#include "AlfvenWaveInitialData.hpp"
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
        AlfvenWaveInitialData::params_t initial_params;
        pp.queryAdd("alfven_eta", initial_params.eta);
        pp.queryAdd("alfven_B0", initial_params.B0);
        pp.queryAdd("alfven_rho0", initial_params.rho0);
        pp.queryAdd("alfven_p0", initial_params.p0);
        pp.queryAdd("alfven_adiab_gamma", initial_params.adiab_gamma);
        pp.queryAdd("alfven_k", initial_params.k);
        pp.queryAdd("alfven_diagonal_2d", initial_params.diagonal_2d);

        if (initial_params.rho0 <= 0.0)
            pp.error("alfven_rho0", "must be positive");
        if (initial_params.p0 <= 0.0)
            pp.error("alfven_p0", "must be positive");
        if (initial_params.B0 == 0.0)
            pp.error("alfven_B0", "must be non-zero");
        if (initial_params.adiab_gamma <= 1.0)
            pp.error("alfven_adiab_gamma", "must be greater than one");
        if (initial_params.k <= 0)
            pp.error("alfven_k", "must be positive");
        if (initial_params.diagonal_2d)
            pp.error("alfven_diagonal_2d", "the 2-D case is not implemented");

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

    static AlfvenWaveInitialData::params_t initial_params()
    {
        GRParmParse pp;
        AlfvenWaveInitialData::params_t params;
        pp.get("alfven_eta", params.eta);
        pp.get("alfven_B0", params.B0);
        pp.get("alfven_rho0", params.rho0);
        pp.get("alfven_p0", params.p0);
        pp.get("alfven_adiab_gamma", params.adiab_gamma);
        pp.get("alfven_k", params.k);
        pp.get("alfven_diagonal_2d", params.diagonal_2d);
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

    //! Whether to hold the spacetime fixed (the Cowling approximation):
    //! the CCZ4 sector is not evolved and the matter does not back-react.
    //!
    //! Default true, because the ECHO circularly-polarized Alfven wave is a
    //! special-relativistic test; its reference solution is derived on a
    //! fixed Minkowski background.  Flat space filled with uniform-density
    //! matter is not a solution of Einstein's equations, so evolving CCZ4
    //! with back-reaction drives the metric away from flat immediately
    //! (measurably within three RHS evaluations: alpha 1 -> 0.84), and the
    //! wave being tested is then no longer the wave whose analytic solution
    //! we are comparing against.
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

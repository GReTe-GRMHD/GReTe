/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#ifndef SIMULATIONPARAMETERS_HPP_
#define SIMULATIONPARAMETERS_HPP_

#include "AlfvenWaveInitialData.hpp"
#include "GRHydroCon2Prim.hpp"
#include "GRParmParse.hpp"
#include "SimulationParametersBase.hpp"

class SimulationParameters : public SimulationParametersBase
{
  public:
    SimulationParameters(GRParmParse &pp) : SimulationParametersBase(pp)
    {
        read_params(pp);
    }

    AlfvenWaveInitialData::params_t initial_params;
    GRHydroCon2Prim::Params con2prim_params;
    amrex::Real xi_damping = 1.5; //!< generalized-Lorenz-gauge damping
                                  //!< factor; per
                                  //!< planning/spritz_equations.md sec. 5,
                                  //!< typically set to 1.5/dt_max at
                                  //!< runtime rather than fixed here, left
                                  //!< as a plain parameter for now.

  private:
    void read_params(GRParmParse &pp)
    {
        pp.load("alfven_eta", initial_params.eta, 1.0);
        pp.load("alfven_B0", initial_params.B0, 1.0);
        pp.load("alfven_rho0", initial_params.rho0, 1.0);
        pp.load("alfven_p0", initial_params.p0, 1.0);
        pp.load("alfven_adiab_gamma", initial_params.adiab_gamma,
               4.0 / 3.0);
        pp.load("alfven_k", initial_params.k, 1);
        pp.load("alfven_diagonal_2d", initial_params.diagonal_2d, false);

        pp.load("con2prim_gamma_ideal", con2prim_params.gamma_ideal,
               initial_params.adiab_gamma);
        pp.load("con2prim_rho_atmo", con2prim_params.rho_atmo, 1e-10);
        pp.load("con2prim_rho_strict", con2prim_params.rho_strict, 1e-5);
        pp.load("con2prim_z_lim", con2prim_params.z_lim, 1e2);
        pp.load("con2prim_b_lim", con2prim_params.b_lim, 1e2);
        pp.load("con2prim_acc", con2prim_params.acc, 1e-8);
        pp.load("con2prim_max_iter", con2prim_params.max_iter, 100);

        pp.load("xi_damping", xi_damping, 1.5);
    }
};

#endif /* SIMULATIONPARAMETERS_HPP_ */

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

#include "BNSInitialData.hpp"
#include "LoreneBinNSReader.hpp"
#include "LoreneUnits.hpp"
#include "SeedMagneticField.hpp"

#include <cmath>
#include <string>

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
        BNSInitialData::params_t ip;
        pp.get("bns.id_file", ip.id_file);
        // bns.eos_gamma / bns.eos_k are optional and come from the
        // LORENE file by default (see initial_params); plain query, not
        // queryAdd, so that "not given" stays distinguishable.
        pp.query("bns.eos_gamma", ip.eos_gamma);
        pp.query("bns.eos_k", ip.eos_k);
        pp.queryAdd("bns.rho_atmo", ip.rho_atmo);

        // seed field
        std::string sft = "bns_poloidal_interior";
        pp.queryAdd("seed_field.type", sft);
        // (validated -> enum in seed_field_params())
        double dummy = 0.0;
        pp.queryAdd("seed_field.A_b", dummy);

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
    }

    //! Read once and cached: this is also called from every RHS
    //! evaluation, and the EOS comes from the LORENE file.
    static BNSInitialData::params_t initial_params()
    {
        static const BNSInitialData::params_t p = read_initial_params();
        return p;
    }

    //! The ideal-gas EOS the evolution uses must be the one LORENE built
    //! the stars with: Gamma = gamma_poly1, and K = kappa_poly1 converted
    //! from LORENE's units (rho_nuc c^2 / n_nuc^Gamma) to code units
    //! (G = c = M_sun = 1). Using kappa_poly1 as-is (0.0332278 for the
    //! gallery file) under-pressures the stars ~3700x; the code-unit
    //! value is ~123.6. bns.eos_gamma / bns.eos_k may still be given, but
    //! must agree with the file.
    static BNSInitialData::params_t read_initial_params()
    {
        GRParmParse pp;
        BNSInitialData::params_t p;
        pp.get("bns.id_file", p.id_file);
        pp.get("bns.rho_atmo", p.rho_atmo);

        const double origin[1] = {0.0};
        const bns::LoreneBinNSData d =
            bns::read_lorene_bin_ns(1, origin, origin, origin, p.id_file.c_str());
        if (d.gamma_poly2 != d.gamma_poly1 || d.kappa_poly2 != d.kappa_poly1)
        {
            amrex::Abort("bns: the two stars in " + p.id_file +
                         " have different polytropes; only a single "
                         "EOS is supported");
        }
        p.eos_gamma = d.gamma_poly1;
        p.eos_k = bns::LoreneUnits::kappa_si_to_code(d.kappa_poly1,
                                                     d.gamma_poly1);

        const auto check_override = [&](const char *key, double from_file)
        {
            double given = 0.0;
            if (pp.query(key, given) &&
                std::abs(given - from_file) > 1e-6 * std::abs(from_file))
            {
                amrex::Abort(std::string(key) + " = " + std::to_string(given) +
                             " disagrees with the LORENE file (" +
                             std::to_string(from_file) +
                             " in code units); drop it to use the file's "
                             "value");
            }
        };
        check_override("bns.eos_gamma", p.eos_gamma);
        check_override("bns.eos_k", p.eos_k);
        return p;
    }

    static bns::SeedFieldParams seed_field_params()
    {
        GRParmParse pp;
        std::string t = "bns_poloidal_interior";
        pp.get("seed_field.type", t);
        bns::SeedFieldParams s{};
        if (t == "tov_pressure")
            s.type = bns::SeedFieldType::tov_pressure;
        else if (t == "tov_density")
            s.type = bns::SeedFieldType::tov_density;
        else if (t == "bns_poloidal_interior")
            s.type = bns::SeedFieldType::bns_poloidal_interior;
        else if (t == "bns_dipolar_everywhere")
            s.type = bns::SeedFieldType::bns_dipolar_everywhere;
        else
            amrex::Abort("seed_field.type: unknown value '" + t + "'");

        pp.get("seed_field.A_b", s.A_b);

        // Pressure cutoff: `seed_field.P_cut` is an absolute pressure;
        // `seed_field.P_cut_frac` is a fraction of the LORENE central
        // pressure (the Task-5 driver does the multiplication when
        // P_cut_is_frac is true).  If both are given, the absolute value
        // wins.
        const bool have_abs  = pp.contains("seed_field.P_cut");
        const bool have_frac = pp.contains("seed_field.P_cut_frac");
        if (have_abs)
        {
            pp.get("seed_field.P_cut", s.P_cut);
            s.P_cut_is_frac = false;
        }
        else if (have_frac)
        {
            pp.get("seed_field.P_cut_frac", s.P_cut);
            s.P_cut_is_frac = true;
        }

        pp.queryAdd("seed_field.n_s", s.n_s);
        pp.queryAdd("seed_field.rho_cut", s.rho_cut);

        int varpi2 = 1;
        int two    = 0;
        pp.queryAdd("seed_field.enable_varpi2", varpi2);
        pp.queryAdd("seed_field.two_NS_along_x", two);
        s.enable_varpi2  = varpi2 != 0;
        s.two_NS_along_x = two != 0;

        pp.queryAdd("seed_field.x_c1", s.x_c1);
        pp.queryAdd("seed_field.x_c2", s.x_c2);
        pp.queryAdd("seed_field.r_NS1", s.r_NS1);
        pp.queryAdd("seed_field.r_NS2", s.r_NS2);
        pp.queryAdd("seed_field.r_zero_NS1", s.r_zero_NS1);
        pp.queryAdd("seed_field.r_zero_NS2", s.r_zero_NS2);
        pp.queryAdd("seed_field.I_zero_NS1", s.I_zero_NS1);
        pp.queryAdd("seed_field.I_zero_NS2", s.I_zero_NS2);
        return s;
    }

    static GRHydroCon2Prim::Params con2prim_params()
    {
        GRParmParse pp;
        GRHydroCon2Prim::Params params;
        pp.get("con2prim_gamma_ideal", params.gamma_ideal);
        pp.get("con2prim_rho_atmo", params.rho_atmo);
        pp.get("con2prim_rho_strict", params.rho_strict);
        pp.get("con2prim_z_lim", params.z_lim);
        pp.get("con2prim_b_lim", params.b_lim);
        pp.get("con2prim_acc", params.acc);
        pp.get("con2prim_max_iter", params.max_iter);
        return params;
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

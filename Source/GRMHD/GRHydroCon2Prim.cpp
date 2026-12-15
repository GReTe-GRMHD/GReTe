/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#include "GRHydroCon2Prim.hpp"

#include "Con2PrimDispatch.hpp"
#include "Con2PrimIdealGas.hpp"
#include "Con2PrimNoble.hpp"
#include "EOSIdealGas.hpp"

namespace
{
Con2PrimDispatch::Params
to_engine_params(const GRHydroCon2Prim::Params &params)
{
    const EOSIdealGas eos = make_eos_idealgas(
        params.gamma_ideal, /*max_eps=*/1e6, /*max_rho=*/1e6);
    Con2PrimDispatch::Params p{};
    p.method  = params.method;
    p.kastaun = Con2PrimIdealGas::make_params(eos, params.rho_atmo,
                                              params.rho_strict, params.z_lim,
                                              params.b_lim, params.acc,
                                              params.max_iter);
    p.noble   = Con2PrimNoble::make_params(params.gamma_ideal,
                                           params.rho_atmo, params.z_lim);
    p.rho_strict = params.rho_strict;
    return p;
}
} // namespace

GRHydroCon2Prim::GRHydroCon2Prim(const Params &params) : m_params(params) {}

bool GRHydroCon2Prim::recover(const GRMHDConsState &cons,
                              const amrex::Real Bcons[3],
                              const GRMetricState &metric,
                              const GRMHDPrimState &prim_seed,
                              GRMHDPrimState &prim_out,
                              GRMHDConsState *cons_out,
                              bool *atmo_reset) const
{
    GRMHDConsState cons_fixed{};
    bool reset = false;
    const bool ok = Con2PrimDispatch::recover_with_fallback(
        engine_params(), cons, Bcons, metric, prim_seed, prim_out, cons_fixed,
        reset);
    if (cons_out != nullptr)
        *cons_out = cons_fixed;
    if (atmo_reset != nullptr)
        *atmo_reset = reset;
    return ok;
}

void GRHydroCon2Prim::to_conserved(const GRMHDPrimState &prim,
                                   const GRMetricState &metric,
                                   GRMHDConsState &cons_out,
                                   amrex::Real Bcons_out[3]) const
{
    Con2PrimIdealGas::to_conserved(prim, metric, cons_out, Bcons_out);
}

Con2PrimDispatch::Params GRHydroCon2Prim::engine_params() const
{
    return to_engine_params(m_params);
}

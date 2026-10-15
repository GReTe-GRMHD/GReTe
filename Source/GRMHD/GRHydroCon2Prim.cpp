/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#include "GRHydroCon2Prim.hpp"

#include "Con2PrimIdealGas.hpp"
#include "EOSIdealGas.hpp"

namespace
{
Con2PrimIdealGas::Params
to_engine_params(const GRHydroCon2Prim::Params &params)
{
    const EOSIdealGas eos = make_eos_idealgas(
        params.gamma_ideal, /*max_eps=*/1e6, /*max_rho=*/1e6);
    return Con2PrimIdealGas::make_params(eos, params.rho_atmo,
                                         params.rho_strict, params.z_lim,
                                         params.b_lim, params.acc,
                                         params.max_iter);
}
} // namespace

GRHydroCon2Prim::GRHydroCon2Prim(const Params &params) : m_params(params) {}

bool GRHydroCon2Prim::recover(const GRMHDConsState &cons,
                              const amrex::Real Bcons[3],
                              const GRMetricState &metric,
                              const GRMHDPrimState & /*prim_seed*/,
                              GRMHDPrimState &prim_out) const
{
    return Con2PrimIdealGas::recover(engine_params(), cons, Bcons, metric,
                                     prim_out);
}

void GRHydroCon2Prim::to_conserved(const GRMHDPrimState &prim,
                                   const GRMetricState &metric,
                                   GRMHDConsState &cons_out,
                                   amrex::Real Bcons_out[3]) const
{
    Con2PrimIdealGas::to_conserved(prim, metric, cons_out, Bcons_out);
}

Con2PrimIdealGas::Params GRHydroCon2Prim::engine_params() const
{
    return to_engine_params(m_params);
}

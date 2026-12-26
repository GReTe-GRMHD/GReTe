/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#include "GRHydroCon2Prim.hpp"

#include "Con2PrimDispatch.hpp"
#include "PrimToCons.hpp"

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
    PrimToCons::to_conserved(prim, metric, cons_out, Bcons_out);
}

Con2PrimDispatch::Params GRHydroCon2Prim::engine_params() const
{
    return Con2PrimDispatch::make_params(m_params.gamma_ideal,
                                         m_params.rho_atmo,
                                         m_params.rho_strict, m_params.z_lim);
}

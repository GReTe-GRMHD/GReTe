#ifndef SOTONHLLE_HPP_
#define SOTONHLLE_HPP_

#include <AMReX_BLassert.H>
#include <AMReX_REAL.H>
#include <cmath>

//! HLLE Riemann solver ported from RAKI, our own GRMHD thorn
//! (Soton_HLLE2.cc; SotonGRMHD is the earlier version of RAKI).
namespace SotonHLLE
{
using Real = amrex::Real;

//! Floors, with the values of Soton_HLLE2.cc. They are applied at run time,
//! not asserted, since the atmosphere can produce such states (rho -> 0,
//! p -> 0, alpha -> 0 inside a horizon).
constexpr Real rho_floor = 1.0e-18;
constexpr Real p_floor = 1.0e-18;
constexpr Real alpha_floor = 1.0e-14;
constexpr Real tiny_denom = 1.0e-300;

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real clamp01(Real value)
{
    return value < 0.0 ? 0.0 : (value > 1.0 - 1.0e-12 ? 1.0 - 1.0e-12 : value);
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
determinant(const GRMetricState &g)
{
    return g.gxx * (g.gyy * g.gzz - g.gyz * g.gyz) -
           g.gxy * (g.gxy * g.gzz - g.gyz * g.gxz) +
           g.gxz * (g.gxy * g.gyz - g.gyy * g.gxz);
}

//! determinant(), floored at tiny_denom. Use it for both sqrt(det gamma) and
//! the inverse-metric diagonal: a reconstructed face metric can lose positive
//! definiteness at low density.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
floored_determinant(const GRMetricState &g)
{
    const Real det_raw = determinant(g);
    return det_raw > tiny_denom ? det_raw : tiny_denom;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
inverse_diagonal(const GRMetricState &g, Real det, Real inverse[3])
{
    inverse[0] = (g.gyy * g.gzz - g.gyz * g.gyz) / det;
    inverse[1] = (g.gxx * g.gzz - g.gxz * g.gxz) / det;
    inverse[2] = (g.gxx * g.gyy - g.gxy * g.gxy) / det;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
spatial_dot(Real ax, Real ay, Real az, Real bx, Real by, Real bz,
            const GRMetricState &g)
{
    return ax * (g.gxx * bx + g.gxy * by + g.gxz * bz) +
           ay * (g.gxy * bx + g.gyy * by + g.gyz * bz) +
           az * (g.gxz * bx + g.gyz * by + g.gzz * bz);
}

struct StateAndFlux
{
    Real U[5];
    Real F[5];
    Real lambda_minus;
    Real lambda_plus;
};

//! \param gamma   adiabatic index, used only when `cs2_in` is negative
//! \param cs2_in  the EOS sound speed squared at this state.  Negative
//!                means "derive it from the ideal-gas relation
//!                cs^2 = gamma p / (rho h)".  Soton_HLLE2.cc takes this
//!                from the caller (cs_l/cs_r) rather than assuming a
//!                gamma law; this parameter is that interface.  Wiring
//!                RePrimAnd's EOS through to it is still open; see
//!                Source/GRMHD/README.md.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE StateAndFlux
state_and_flux(GRMHDPrimState p, const GRMetricState &g, int dir, Real gamma,
               Real cs2_in = -1.0)
{
    AMREX_ASSERT(dir >= 0 && dir < 3);
    AMREX_ASSERT(gamma > 1.0);

    // Apply the floors above.
    const Real rho = p.rho > rho_floor ? p.rho : rho_floor;
    const Real press = p.press > p_floor ? p.press : p_floor;
    const Real alpha = g.alpha > alpha_floor ? g.alpha : alpha_floor;

    const Real v[3] = {p.velx, p.vely, p.velz};
    const Real B[3] = {p.Bx, p.By, p.Bz};
    const Real vlow[3] = {
        g.gxx * v[0] + g.gxy * v[1] + g.gxz * v[2],
        g.gxy * v[0] + g.gyy * v[1] + g.gyz * v[2],
        g.gxz * v[0] + g.gyz * v[1] + g.gzz * v[2]};
    const Real Blow[3] = {
        g.gxx * B[0] + g.gxy * B[1] + g.gxz * B[2],
        g.gxy * B[0] + g.gyy * B[1] + g.gyz * B[2],
        g.gxz * B[0] + g.gyz * B[1] + g.gzz * B[2]};

    const Real v2 = clamp01(spatial_dot(v[0], v[1], v[2], v[0], v[1], v[2], g));
    const Real W = 1.0 / std::sqrt(1.0 - v2);
    //! h is not floored here.
    const Real h = 1.0 + p.eps + press / rho;
    const Real B2 = spatial_dot(B[0], B[1], B[2], B[0], B[1], B[2], g);
    const Real Bv = B[0] * vlow[0] + B[1] * vlow[1] + B[2] * vlow[2];
    const Real b2 = B2 / (W * W) + Bv * Bv;
    const Real pstar = press + 0.5 * b2;
    const Real Q = rho * h * W * W + B2;
    const Real det = floored_determinant(g);
    const Real sqrtg = std::sqrt(det);
    const Real D = sqrtg * rho * W;
    const Real S[3] = {sqrtg * (Q * vlow[0] - Bv * Blow[0]),
                       sqrtg * (Q * vlow[1] - Bv * Blow[1]),
                       sqrtg * (Q * vlow[2] - Bv * Blow[2])};
    //! tau = (rho h + b^2) W^2 - (p_gas + p_mag) - alpha^2 (b^0)^2 - D
    //! (planning/spritz_equations.md). Since alpha^2 (b^0)^2 = W^2 Bv^2 and
    //! b^2 W^2 = B2 + W^2 Bv^2, this is rho h W^2 + B2 - pstar - D.
    const Real tau = sqrtg * (rho * h * W * W + B2 - pstar) - D;

    const Real beta[3] = {g.betax, g.betay, g.betaz};
    const Real vhat = alpha * v[dir] - beta[dir];
    const Real b0 = W * Bv / alpha;
    const Real bcov[3] = {Blow[0] / W + W * Bv * vlow[0],
                          Blow[1] / W + W * Bv * vlow[1],
                          Blow[2] / W + W * Bv * vlow[2]};
    const Real Bdir_over_W = B[dir] / W;

    StateAndFlux out{};
    out.U[0] = D;
    out.U[1] = S[0]; out.U[2] = S[1]; out.U[3] = S[2];
    out.U[4] = tau;
    out.F[0] = D * vhat;
    for (int m = 0; m < 3; ++m)
    {
        out.F[m + 1] = S[m] * vhat - sqrtg * alpha * Bdir_over_W * bcov[m];
        if (m == dir) out.F[m + 1] += sqrtg * alpha * pstar;
    }
    out.F[4] = tau * vhat + sqrtg * alpha * pstar * v[dir] -
               sqrtg * alpha * alpha * b0 * Bdir_over_W;

    //! Soton_HLLE2.cc's wave-speed routines floor h at 1.0
    //! (`const double h = std::max(1.0 + eps + press/rho, 1.0);`); the
    //! flux/conserved-variable routine above does not. Ported here for the
    //! wave-speed quantities (cs2 gamma-law fallback, va2) only; only
    //! bites for unphysical states with 1 + eps + p/rho < 1.
    const Real h_ws = h > 1.0 ? h : 1.0;
    const Real cs2 =
        clamp01(cs2_in >= 0.0 ? cs2_in : gamma * press / (rho * h_ws));
    const Real va2 = b2 / (rho * h_ws + b2);
    const Real u2 = clamp01(va2 + cs2 * (1.0 - va2));
    Real guu[3]; inverse_diagonal(g, det, guu);
    const Real denom = 1.0 - v2 * u2;
    if (!(denom > tiny_denom))
    {
        // Degenerate denominator: use the advection speed.
        out.lambda_minus = alpha * v[dir] - beta[dir];
        out.lambda_plus = out.lambda_minus;
        return out;
    }
    Real rad = u2 * (1.0 - v2) *
               (guu[dir] * (1.0 - v2 * u2) - v[dir] * v[dir] * (1.0 - u2));
    if (rad < 0.0) rad = 0.0;
    const Real root = std::sqrt(rad);
    out.lambda_minus = alpha * (v[dir] * (1.0 - u2) - root) / denom - beta[dir];
    out.lambda_plus  = alpha * (v[dir] * (1.0 - u2) + root) / denom - beta[dir];
    return out;
}
} // namespace SotonHLLE

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
GRMHD_HLLE(const GRMHDPrimState &prim_L, const GRMHDPrimState &prim_R,
           const GRMetricState &metric, int direction,
           amrex::Real adiabatic_gamma, GRMHDConsFlux &flux_star,
           amrex::Real cs2_L = -1.0, amrex::Real cs2_R = -1.0)
{
    GRMHDPrimState left = prim_L;
    GRMHDPrimState right = prim_R;
    amrex::Real *BL = &left.Bx;
    amrex::Real *BR = &right.Bx;
    const amrex::Real normal_B = 0.5 * (BL[direction] + BR[direction]);
    BL[direction] = normal_B;
    BR[direction] = normal_B;

    const auto L = SotonHLLE::state_and_flux(left, metric, direction,
                                             adiabatic_gamma, cs2_L);
    const auto R = SotonHLLE::state_and_flux(right, metric, direction,
                                             adiabatic_gamma, cs2_R);
    const amrex::Real sL = L.lambda_minus < R.lambda_minus ?
                               (L.lambda_minus < 0.0 ? L.lambda_minus : 0.0) :
                               (R.lambda_minus < 0.0 ? R.lambda_minus : 0.0);
    const amrex::Real sR = L.lambda_plus > R.lambda_plus ?
                               (L.lambda_plus > 0.0 ? L.lambda_plus : 0.0) :
                               (R.lambda_plus > 0.0 ? R.lambda_plus : 0.0);
    amrex::Real *out = reinterpret_cast<amrex::Real *>(&flux_star);
    for (int n = 0; n < 5; ++n)
    {
        if (sL >= 0.0) out[n] = L.F[n];
        else if (sR <= 0.0) out[n] = R.F[n];
        else
        {
            AMREX_ASSERT(sR > sL);
            out[n] = (sR * L.F[n] - sL * R.F[n] +
                      sL * sR * (R.U[n] - L.U[n])) / (sR - sL);
        }
    }
}

#endif

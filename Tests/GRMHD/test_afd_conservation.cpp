/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// ===========================================================================
//  Two checks for SotonAFDFluid::add_flux_divergence:
//
//  Shared-face flux agreement: the numerical flux at face i+1/2 computed by
//  cell i (its high face) must be bit-for-bit identical to the same face
//  computed by cell i+1 (its low face). Compared with memcmp.
//
//  Discrete conservation: on a periodic state, without the geometric sources,
//       |sum_cells dU/dt| / sum_cells |dU/dt| < 1e-13
//  for each of dens, scon_x, scon_y, scon_z, tau.
//
//  `add_flux_divergence` returns only the flux difference. To see the two
//  face fluxes, `replica_face_fluxes` repeats its body and returns `Fnum_lo`
//  and `Fnum_hi`. The test first checks, at every cell and direction, that
//
//      -(Fnum_hi - Fnum_lo)/h  ==  add_flux_divergence's rhs   (memcmp),
//
//  so the replica's faces are those of the sweep. If this fails, the
//  shared-face result is reported as invalid.
//
//  The test also checks that it is not trivial: sum|dU/dt| is non-zero, the
//  state is non-uniform with B != 0, v != 0 and a varying metric, and no
//  eq. (14) correction was dropped (LU rejected, non-finite G).
//
//  No AMReX build is needed: the grid is a plain periodic array and
//  Tests/GRMHD/stub_amrex/ provides the few AMReX names used.
// ===========================================================================

#include <AMReX_REAL.H>

// The real GRMHDExternal.hpp pulls in CCZ4Geometry.hpp/Tensor.hpp, far beyond
// what Tests/GRMHD/stub_amrex/ stands in for.  Define the plain-data structs
// here, matching Source/GRMHD/GRMHDExternal.hpp:31-60 exactly; its own include
// guard then makes the #include in the AFD headers a no-op.  Same shim as
// Tests/GRMHD/test_afd_kernel_order.cpp.
#ifndef GRMHDEXTERNAL_HPP_
#define GRMHDEXTERNAL_HPP_
struct GRMHDPrimState
{
    amrex::Real rho, press, eps;
    amrex::Real velx, vely, velz;
    amrex::Real Bx, By, Bz;
};
struct GRMHDConsState
{
    amrex::Real dens;
    amrex::Real sconx, scony, sconz;
    amrex::Real tau;
};
using GRMHDConsFlux = GRMHDConsState;
struct GRMetricState
{
    amrex::Real alpha;
    amrex::Real betax, betay, betaz;
    amrex::Real gxx, gxy, gxz, gyy, gyz, gzz;
};
#endif

#ifndef AMREX_GPU_HOST_DEVICE
#define AMREX_GPU_HOST_DEVICE
#endif

#include "AFDAO5.hpp"
// SotonHLLE.hpp first: in a real build GRMHDExternal.hpp includes it at its
// end, but this file short-circuits that header, so GRMHD_HLLE must be
// declared before SotonAFDFluid.hpp's non-dependent call to it.
#include "SotonHLLE.hpp"
#include "SotonAFDFluid.hpp"
#include "SotonAFDTotalFlux.hpp"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

using amrex::Real;
namespace TF = SotonAFDTotalFlux;

static int g_failures = 0;

static void check(bool ok, const char *what)
{
    std::printf("  [%s] %s\n", ok ? "PASS" : "FAIL", what);
    if (!ok)
        ++g_failures;
}

// ===========================================================================
//  The manufactured periodic state
// ===========================================================================
namespace Manufactured
{
constexpr Real two_pi = 6.283185307179586;
constexpr Real gamma_law = 5.0 / 3.0;

//! Vector potential: every component is 2*pi-periodic in all three
//! coordinates, so the state wraps exactly on the test grid.
static void Avec(Real x, Real y, Real z, Real A[3])
{
    A[0] = 0.10 * std::sin(y) + 0.05 * std::cos(z);
    A[1] = 0.12 * std::sin(z) + 0.06 * std::cos(x);
    A[2] = 0.09 * std::sin(x) + 0.07 * std::cos(y);
}

static Real Psi(Real x, Real y, Real z)
{
    return 0.03 * std::sin(x) * std::cos(y) + 0.02 * std::sin(z);
}

//! B = curl(A), analytically, so the magnetic field is genuinely non-zero and
//! consistent in the continuum with the A that drives the block-(2) coupling.
//! (Exact consistency with the discrete curl is not required by either check;
//! neither check depends on the state solving anything, but a B unrelated to
//! A would make the vacuity guard weaker than it looks.)
static void Bvec(Real x, Real y, Real z, Real B[3])
{
    B[0] = -0.07 * std::sin(y) - 0.12 * std::cos(z);
    B[1] = -0.05 * std::sin(z) - 0.09 * std::cos(x);
    B[2] = -0.06 * std::sin(x) - 0.10 * std::cos(y);
}

static GRMHDPrimState prim(Real x, Real y, Real z)
{
    GRMHDPrimState p{};
    p.rho   = 1.0 + 0.20 * std::sin(x) + 0.10 * std::cos(y);
    p.eps   = 0.80 + 0.15 * std::cos(z) + 0.05 * std::sin(x);
    p.press = (gamma_law - 1.0) * p.rho * p.eps;
    p.velx  = 0.15 * std::sin(x) + 0.05 * std::cos(y);
    p.vely  = 0.10 * std::cos(y) - 0.04 * std::sin(z);
    p.velz  = -0.08 * std::sin(z) + 0.03 * std::cos(x);
    Real B[3];
    Bvec(x, y, z, B);
    p.Bx = B[0];
    p.By = B[1];
    p.Bz = B[2];
    return p;
}

//! A genuinely varying, non-diagonal, positive-definite 3-metric with a
//! non-zero shift, the face-metric interpolation and the C_m geometry term
//! are dead weight on a constant background.
static GRMetricState metric(Real x, Real y, Real z)
{
    GRMetricState g{};
    g.alpha = 1.00 + 0.05 * std::sin(x) + 0.03 * std::cos(y);
    g.betax = 0.04 * std::cos(x);
    g.betay = -0.03 * std::sin(y);
    g.betaz = 0.02 * std::cos(z);
    g.gxx   = 1.0 + 0.06 * std::sin(x) + 0.02 * std::cos(y);
    g.gyy   = 1.0 + 0.05 * std::cos(y) + 0.02 * std::sin(z);
    g.gzz   = 1.0 + 0.04 * std::sin(z) + 0.02 * std::cos(x);
    g.gxy   = 0.03 * std::sin(x + y);
    g.gxz   = 0.02 * std::cos(x + z);
    g.gyz   = 0.025 * std::sin(y + z);
    return g;
}

static GRMHDConsState cons(Real x, Real y, Real z)
{
    const auto sf =
        SotonHLLE::state_and_flux(prim(x, y, z), metric(x, y, z), 0, gamma_law);
    GRMHDConsState c{};
    Real *const out = reinterpret_cast<Real *>(&c);
    for (int n = 0; n < 5; ++n)
        out[n] = sf.U[n];
    return c;
}
} // namespace Manufactured

// ===========================================================================
//  The periodic test grid: the state is tabulated once, so both the sweep and
//  the replica read bit-identical inputs, and so cell i's stencil sample at a
//  wrapped index is literally the same double as cell i+1's.
// ===========================================================================
namespace Grid
{
constexpr int N = 16;
constexpr Real h = Manufactured::two_pi / N;

static std::vector<Real> s_prim;   // [cell][9]
static std::vector<Real> s_cons;   // [cell][5]
static std::vector<Real> s_metric; // [cell][10]
static std::vector<Real> s_pot;    // [cell][4]

static inline int wrap(int i) { return ((i % N) + N) % N; }
static inline int cell(int i, int j, int k)
{
    return (wrap(k) * N + wrap(j)) * N + wrap(i);
}

static void build()
{
    s_prim.assign(static_cast<size_t>(N) * N * N * 9, 0.0);
    s_cons.assign(static_cast<size_t>(N) * N * N * 5, 0.0);
    s_metric.assign(static_cast<size_t>(N) * N * N * 10, 0.0);
    s_pot.assign(static_cast<size_t>(N) * N * N * 4, 0.0);

    for (int k = 0; k < N; ++k)
        for (int j = 0; j < N; ++j)
            for (int i = 0; i < N; ++i)
            {
                const Real x = (i + 0.5) * h;
                const Real y = (j + 0.5) * h;
                const Real z = (k + 0.5) * h;
                const int c  = cell(i, j, k);

                const GRMHDPrimState p = Manufactured::prim(x, y, z);
                std::memcpy(&s_prim[9 * static_cast<size_t>(c)], &p,
                            9 * sizeof(Real));
                const GRMHDConsState u = Manufactured::cons(x, y, z);
                std::memcpy(&s_cons[5 * static_cast<size_t>(c)], &u,
                            5 * sizeof(Real));
                const GRMetricState g = Manufactured::metric(x, y, z);
                std::memcpy(&s_metric[10 * static_cast<size_t>(c)], &g,
                            10 * sizeof(Real));
                Real A[3];
                Manufactured::Avec(x, y, z, A);
                s_pot[4 * static_cast<size_t>(c) + 0] = A[0];
                s_pot[4 * static_cast<size_t>(c) + 1] = A[1];
                s_pot[4 * static_cast<size_t>(c) + 2] = A[2];
                s_pot[4 * static_cast<size_t>(c) + 3] =
                    Manufactured::Psi(x, y, z);
            }
}

static inline GRMHDPrimState prim_at(int i, int j, int k)
{
    GRMHDPrimState p{};
    std::memcpy(&p, &s_prim[9 * static_cast<size_t>(cell(i, j, k))],
                9 * sizeof(Real));
    return p;
}
static inline GRMHDConsState cons_at(int i, int j, int k)
{
    GRMHDConsState u{};
    std::memcpy(&u, &s_cons[5 * static_cast<size_t>(cell(i, j, k))],
                5 * sizeof(Real));
    return u;
}
static inline GRMetricState metric_at(int i, int j, int k)
{
    GRMetricState g{};
    std::memcpy(&g, &s_metric[10 * static_cast<size_t>(cell(i, j, k))],
                10 * sizeof(Real));
    return g;
}
static inline TF::SotonAFDVecPotState pot_at(int i, int j, int k)
{
    TF::SotonAFDVecPotState u{};
    const size_t b = 4 * static_cast<size_t>(cell(i, j, k));
    u.A[0]         = s_pot[b + 0];
    u.A[1]         = s_pot[b + 1];
    u.A[2]         = s_pot[b + 2];
    u.Psi          = s_pot[b + 3];
    return u;
}
// The materialised cached B the sweep differences for d_i B: this test carries
// B^i in the primitive state itself, exactly as GRMHDRHS.cpp Pass 1 writes it
// into the primitive cache.
static inline TF::SotonAFDBField bcached_at(int i, int j, int k)
{
    const GRMHDPrimState p = prim_at(i, j, k);
    TF::SotonAFDBField b{};
    b.B[0] = p.Bx;
    b.B[1] = p.By;
    b.B[2] = p.Bz;
    return b;
}
} // namespace Grid

#define MAKE_ACCESSORS(I, J, K, DIR)                                           \
    auto acc_prim = [&](int off) {                                             \
        int d[3] = {0, 0, 0};                                                  \
        d[DIR] += off;                                                         \
        return Grid::prim_at((I) + d[0], (J) + d[1], (K) + d[2]);              \
    };                                                                         \
    auto acc_cons = [&](int off) {                                             \
        int d[3] = {0, 0, 0};                                                  \
        d[DIR] += off;                                                         \
        return Grid::cons_at((I) + d[0], (J) + d[1], (K) + d[2]);              \
    };                                                                         \
    auto acc_metric = [&](int off) {                                           \
        int d[3] = {0, 0, 0};                                                  \
        d[DIR] += off;                                                         \
        return Grid::metric_at((I) + d[0], (J) + d[1], (K) + d[2]);            \
    };                                                                         \
    auto acc_pot = [&](int off, int jj, int off_j) {                           \
        int d[3] = {0, 0, 0};                                                  \
        d[DIR] += off;                                                         \
        d[jj] += off_j;                                                        \
        return Grid::pot_at((I) + d[0], (J) + d[1], (K) + d[2]);               \
    };                                                                         \
    auto acc_bcached = [&](int off) {                                          \
        int d[3] = {0, 0, 0};                                                  \
        d[DIR] += off;                                                         \
        return Grid::bcached_at((I) + d[0], (J) + d[1], (K) + d[2]);           \
    }

// ===========================================================================
//  The replica: a transcription of SotonAFDFluid::add_flux_divergence that
//  stops one step earlier and hands back the two FACE fluxes.  Every
//  expression, and the order of every operation, is copied verbatim from that
//  routine; the only deletion is the final
//      rhs_out[row] += -(Fnum_hi - Fnum_lo) / h;
//  which is what the equivalence lemma re-applies outside.  Keep the two in
//  step: the lemma fails loudly (and the shared-face check is reported invalid) if they drift.
// ===========================================================================
template <class PrimAccessor, class ConsAccessor, class PotAccessor,
          class BCachedAccessor, class MetricAccessor>
static void
replica_face_fluxes(int direction, const Real dx[3], PrimAccessor prim_at,
                    ConsAccessor cons_at, PotAccessor pot_at,
                    BCachedAccessor bcached_at, MetricAccessor metric_at,
                    Real adiabatic_gamma, bool force_minmod,
                    Real Fnum_lo_out[5], Real Fnum_hi_out[5],
                    TF::SotonAFDDropCounters *counters)
{
    constexpr int n_prim   = SotonAFDFluid::n_prim;
    constexpr int n_metric = SotonAFDFluid::n_metric;
    const Real h           = dx[direction];

    Real qL[3][n_prim];
    Real qR[3][n_prim];
    for (int grp = 0; grp < 3; ++grp)
    {
        const int base = grp - 1;
        Real stencil[n_prim][5];
        for (int t = -2; t <= 2; ++t)
        {
            const GRMHDPrimState p     = prim_at(base + t);
            const Real *const as_array = reinterpret_cast<const Real *>(&p);
            for (int comp = 0; comp < n_prim; ++comp)
                stencil[comp][t + 2] = as_array[comp];
        }
        for (int comp = 0; comp < n_prim; ++comp)
        {
            Real dq0_unused = 0.0;
            if (force_minmod)
                AFDAO5::minmod_recon_o2(&stencil[comp][2], h, &qL[grp][comp],
                                        &qR[grp][comp], &dq0_unused);
            else
                AFDAO5::weno_recon_o5(&stencil[comp][2], h, &qL[grp][comp],
                                      &qR[grp][comp], &dq0_unused);
        }
    }

    GRMHDPrimState primL_lo{}, primR_lo{}, primL_hi{}, primR_hi{};
    {
        Real *const pLlo = reinterpret_cast<Real *>(&primL_lo);
        Real *const pRlo = reinterpret_cast<Real *>(&primR_lo);
        Real *const pLhi = reinterpret_cast<Real *>(&primL_hi);
        Real *const pRhi = reinterpret_cast<Real *>(&primR_hi);
        for (int comp = 0; comp < n_prim; ++comp)
        {
            pLlo[comp] = qR[0][comp];
            pRlo[comp] = qL[1][comp];
            pLhi[comp] = qR[1][comp];
            pRhi[comp] = qL[2][comp];
        }
    }

    const GRMetricState gm3 = metric_at(-3);
    const GRMetricState gm2 = metric_at(-2);
    const GRMetricState gm1 = metric_at(-1);
    const GRMetricState g0  = metric_at(0);
    const GRMetricState gp1 = metric_at(1);
    const GRMetricState gp2 = metric_at(2);
    const GRMetricState gp3 = metric_at(3);
    const GRMetricState g_face_lo =
        SotonAFDFaceGeometry::face_metric(gm3, gm2, gm1, g0, gp1, gp2);
    const GRMetricState g_face_hi =
        SotonAFDFaceGeometry::face_metric(gm2, gm1, g0, gp1, gp2, gp3);

    GRMHDConsFlux Fstar_lo{}, Fstar_hi{};
    GRMHD_HLLE(primL_lo, primR_lo, g_face_lo, direction, adiabatic_gamma,
               Fstar_lo);
    GRMHD_HLLE(primL_hi, primR_hi, g_face_hi, direction, adiabatic_gamma,
               Fstar_hi);

    Real Gmesh[5][5];
    for (int s = -2; s <= 2; ++s)
    {
        TF::SotonAFDDerivatives d{};

        {
            Real stencil[5][5];
            for (int t = -2; t <= 2; ++t)
            {
                const GRMHDConsState u     = cons_at(s + t);
                const Real *const as_array = reinterpret_cast<const Real *>(&u);
                for (int comp = 0; comp < 5; ++comp)
                    stencil[comp][t + 2] = as_array[comp];
            }
            for (int comp = 0; comp < 5; ++comp)
            {
                Real a = 0.0, b = 0.0;
                if (force_minmod)
                    AFDAO5::minmod_recon_o2(&stencil[comp][2], h, &a, &b,
                                            &d.dU_H[comp]);
                else
                    AFDAO5::weno_recon_o5(&stencil[comp][2], h, &a, &b,
                                          &d.dU_H[comp]);
            }
        }

        {
            Real stencil[4][5];
            for (int t = -2; t <= 2; ++t)
            {
                const TF::SotonAFDVecPotState u = pot_at(s + t, direction, 0);
                stencil[0][t + 2]               = u.A[0];
                stencil[1][t + 2]               = u.A[1];
                stencil[2][t + 2]               = u.A[2];
                stencil[3][t + 2]               = u.Psi;
            }
            for (int comp = 0; comp < 4; ++comp)
            {
                Real a = 0.0, b = 0.0;
                if (force_minmod)
                    AFDAO5::minmod_recon_o2(&stencil[comp][2], h, &a, &b,
                                            &d.dU_A[comp]);
                else
                    AFDAO5::weno_recon_o5(&stencil[comp][2], h, &a, &b,
                                          &d.dU_A[comp]);
            }
        }

        {
            Real stencil[3][5];
            for (int t = -2; t <= 2; ++t)
            {
                const TF::SotonAFDBField b = bcached_at(s + t);
                for (int k = 0; k < 3; ++k)
                    stencil[k][t + 2] = b.B[k];
            }
            for (int k = 0; k < 3; ++k)
            {
                Real a = 0.0, bb = 0.0;
                if (force_minmod)
                    AFDAO5::minmod_recon_o2(&stencil[k][2], h, &a, &bb,
                                            &d.dB[k]);
                else
                    AFDAO5::weno_recon_o5(&stencil[k][2], h, &a, &bb,
                                          &d.dB[k]);
            }
        }

        const GRMetricState g_slot = metric_at(s);

        {
            Real stencil[n_metric][5];
            for (int t = -2; t <= 2; ++t)
            {
                const GRMetricState g      = metric_at(s + t);
                const Real *const as_array = reinterpret_cast<const Real *>(&g);
                for (int comp = 0; comp < n_metric; ++comp)
                    stencil[comp][t + 2] = as_array[comp];
            }
            for (int comp = 0; comp < n_metric; ++comp)
            {
                Real a = 0.0, b = 0.0;
                if (force_minmod)
                    AFDAO5::minmod_recon_o2(&stencil[comp][2], h, &a, &b,
                                            &d.dg[comp]);
                else
                    AFDAO5::weno_recon_o5(&stencil[comp][2], h, &a, &b,
                                          &d.dg[comp]);
            }
        }

        Real G[9];
        TF::soton_afd_total_flux_derivative(prim_at(s), cons_at(s), g_slot,
                                            pot_at(s, direction, 0), direction,
                                            adiabatic_gamma, d, G, counters);
        for (int row = 0; row < 5; ++row)
            Gmesh[row][s + 2] = G[row];
    }

    const Real h2      = h * h;
    const Real h4      = h2 * h2;
    Real *const F_lo   = reinterpret_cast<Real *>(&Fstar_lo);
    Real *const F_hi   = reinterpret_cast<Real *>(&Fstar_hi);
    for (int row = 0; row < 5; ++row)
    {
        Real corr_pos = 0.0, corr_neg = 0.0;
        if (!force_minmod)
        {
            Real ddf_pos[2], ddf_neg[2];
            AFDAO5::weno_bz_o5(&Gmesh[row][2], h, ddf_pos);
            AFDAO5::weno_bz_o5(&Gmesh[row][1], h, ddf_neg);
            corr_pos = AFDAO5::correction_c0 * h2 * ddf_pos[0] +
                       AFDAO5::correction_c1 * h4 * ddf_pos[1];
            corr_neg = AFDAO5::correction_c0 * h2 * ddf_neg[0] +
                       AFDAO5::correction_c1 * h4 * ddf_neg[1];
        }
        Fnum_hi_out[row] = F_hi[row] + corr_pos;
        Fnum_lo_out[row] = F_lo[row] + corr_neg;
    }
}

// ===========================================================================
//  force_minmod = true must still be a flux difference (conservative):
//  summing rhs over a run of adjacent cells telescopes at the interior
//  faces just like the force_minmod = false path.  This is a minimal
//  finiteness/sanity check on the new branch, not a re-run of the full
//  equivalence lemma above.
// ===========================================================================
static void check_force_minmod_conservative()
{
    std::printf("\nFORCE_MINMOD sanity check (finite, still a flux "
                "difference, AND actually different from the AO(5,3) "
                "path)\n");

    const Real dx[3] = {Grid::h, Grid::h, Grid::h};
    const Real gam   = Manufactured::gamma_law;

    Real rhs_sum_minmod[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    Real rhs_sum_weno[5]   = {0.0, 0.0, 0.0, 0.0, 0.0};
    for (int c = -1; c <= 1; ++c)
    {
        MAKE_ACCESSORS(c, 0, 0, 0);

        Real rhs_minmod[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
        TF::SotonAFDDropCounters ctr_minmod{0, 0};
        SotonAFDFluid::add_flux_divergence(
            0, dx, acc_prim, acc_cons, acc_pot, acc_bcached, acc_metric, gam,
            /*force_minmod=*/true, rhs_minmod, &ctr_minmod);

        Real rhs_weno[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
        TF::SotonAFDDropCounters ctr_weno{0, 0};
        SotonAFDFluid::add_flux_divergence(
            0, dx, acc_prim, acc_cons, acc_pot, acc_bcached, acc_metric, gam,
            /*force_minmod=*/false, rhs_weno, &ctr_weno);

        for (int r = 0; r < 5; ++r)
        {
            rhs_sum_minmod[r] += rhs_minmod[r];
            rhs_sum_weno[r] += rhs_weno[r];
        }
    }
    // Interior faces telescope; ends don't, so just assert finiteness here
    // (the eq. (14) correction is skipped entirely when force_minmod, so
    // there is nothing for the correction-drop paths to drop).
    for (int r = 0; r < 5; ++r)
    {
        check(std::isfinite(rhs_sum_minmod[r]), "force_minmod rhs finite");
        check(std::isfinite(rhs_sum_weno[r]), "!force_minmod rhs finite");
    }

    // The two paths use a different reconstruction kernel (minmod2 vs.
    // weno_recon_o5) AND force_minmod=true additionally drops the eq.(14)
    // correction, so on this smooth, non-trivial manufactured state the two
    // results must differ in at least one component, by far more than
    // rounding noise. This is what actually catches a silently no-op'd
    // `force_minmod` (e.g. `recon_dispatch` always calling `weno_recon_o5`,
    // or the `if (!force_minmod)` correction guard being dropped): in that
    // failure mode rhs_sum_minmod and rhs_sum_weno would be identical and
    // this check would fail.
    Real max_abs_diff = 0.0;
    for (int r = 0; r < 5; ++r)
        max_abs_diff =
            std::fmax(max_abs_diff, std::fabs(rhs_sum_minmod[r] -
                                              rhs_sum_weno[r]));
    std::printf("  max|rhs_sum(force_minmod) - rhs_sum(!force_minmod)| = "
                "%.6e\n",
                max_abs_diff);
    check(max_abs_diff > 1.0e-6,
          "force_minmod=true measurably changes the result vs. false "
          "(kernel swap + eq.(14) skip actually took effect)");
}

// ===========================================================================
//  Vacuity guards on the manufactured state itself
// ===========================================================================
static void vacuity_state_guards()
{
    std::printf("VACUITY GUARDS on the manufactured state\n");

    Real min_dens = 1e300, max_dens = -1e300;
    Real max_absB = 0.0, max_absv = 0.0;
    Real min_gxx = 1e300, max_gxx = -1e300;
    Real max_absbeta = 0.0, max_absgxy = 0.0;
    Real max_absA = 0.0;

    for (int k = 0; k < Grid::N; ++k)
        for (int j = 0; j < Grid::N; ++j)
            for (int i = 0; i < Grid::N; ++i)
            {
                const GRMHDConsState u = Grid::cons_at(i, j, k);
                min_dens               = std::fmin(min_dens, u.dens);
                max_dens               = std::fmax(max_dens, u.dens);
                const GRMHDPrimState p = Grid::prim_at(i, j, k);
                max_absB = std::fmax(max_absB, std::fmax(std::fabs(p.Bx),
                                                         std::fmax(
                                                             std::fabs(p.By),
                                                             std::fabs(p.Bz))));
                max_absv = std::fmax(
                    max_absv,
                    std::fmax(std::fabs(p.velx),
                              std::fmax(std::fabs(p.vely), std::fabs(p.velz))));
                const GRMetricState g = Grid::metric_at(i, j, k);
                min_gxx               = std::fmin(min_gxx, g.gxx);
                max_gxx               = std::fmax(max_gxx, g.gxx);
                max_absbeta           = std::fmax(max_absbeta,
                                                  std::fabs(g.betax));
                max_absgxy = std::fmax(max_absgxy, std::fabs(g.gxy));
                const TF::SotonAFDVecPotState a = Grid::pot_at(i, j, k);
                max_absA                        = std::fmax(
                    max_absA, std::fmax(std::fabs(a.A[0]),
                                        std::fmax(std::fabs(a.A[1]),
                                                  std::fabs(a.A[2]))));
            }

    std::printf("  dens range %.6f .. %.6f ; max|B| %.4f ; max|v| %.4f ; "
                "gxx range %.4f .. %.4f ; max|beta^x| %.4f ; max|gxy| %.4f ; "
                "max|A| %.4f\n",
                min_dens, max_dens, max_absB, max_absv, min_gxx, max_gxx,
                max_absbeta, max_absgxy, max_absA);

    check(max_dens - min_dens > 1.0e-2, "state is non-uniform (dens varies)");
    check(max_absB > 1.0e-2, "B != 0");
    check(max_absv > 1.0e-2, "v != 0");
    check(max_gxx - min_gxx > 1.0e-2, "metric varies");
    check(max_absbeta > 1.0e-3, "shift != 0");
    check(max_absgxy > 1.0e-3, "3-metric has non-zero off-diagonals");
    check(max_absA > 1.0e-2, "vector potential != 0");
}

// ===========================================================================
//  The equivalence lemma + the shared-face check
// ===========================================================================
//! Face fluxes for every cell and direction, [dir][cell][lo/hi][row].
static std::vector<Real> g_face_lo;
static std::vector<Real> g_face_hi;

static size_t face_index(int dir, int c) { return 5 * (static_cast<size_t>(dir) * Grid::N * Grid::N * Grid::N + c); }

static void equivalence_lemma_and_shared_face_check(unsigned long long &lu_drops,
                                      unsigned long long &nf_drops)
{
    std::printf("\nEQUIVALENCE LEMMA (replica == shipped sweep, bit-for-bit) "
                "and SHARED-FACE FLUX AGREEMENT\n");

    const Real dx[3] = {Grid::h, Grid::h, Grid::h};
    const Real gam   = Manufactured::gamma_law;
    const size_t ncell =
        static_cast<size_t>(Grid::N) * Grid::N * Grid::N;
    g_face_lo.assign(3 * ncell * 5, 0.0);
    g_face_hi.assign(3 * ncell * 5, 0.0);

    TF::SotonAFDDropCounters ctr_sweep{0, 0};
    TF::SotonAFDDropCounters ctr_replica{0, 0};
    int lemma_mismatches = 0;

    for (bool fm : {false, true})
        for (int dir = 0; dir < 3; ++dir)
            for (int k = 0; k < Grid::N; ++k)
                for (int j = 0; j < Grid::N; ++j)
                    for (int i = 0; i < Grid::N; ++i)
                    {
                        MAKE_ACCESSORS(i, j, k, dir);

                        Real rhs[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
                        SotonAFDFluid::add_flux_divergence(
                            dir, dx, acc_prim, acc_cons, acc_pot, acc_bcached,
                            acc_metric, gam, fm, rhs, &ctr_sweep);

                        Real Flo[5], Fhi[5];
                        replica_face_fluxes(dir, dx, acc_prim, acc_cons,
                                            acc_pot, acc_bcached, acc_metric,
                                            gam, fm, Flo, Fhi, &ctr_replica);

                        // `0.0 +` is not cosmetic: the sweep accumulates into
                        // a zero-initialised rhs with `+=`, and 0.0 + (-0.0)
                        // is +0.0, which differs BIT-wise from -0.0.
                        // Reproducing the accumulation makes the lemma a
                        // memcmp, not a near-memcmp.
                        Real rhs_from_faces[5];
                        for (int row = 0; row < 5; ++row)
                            rhs_from_faces[row] =
                                0.0 + -(Fhi[row] - Flo[row]) / dx[dir];

                        if (std::memcmp(rhs, rhs_from_faces,
                                        5 * sizeof(Real)) != 0)
                            ++lemma_mismatches;

                        // The shared-face check below only needs the
                        // force_minmod = false face fluxes; that is the
                        // check's own scope; force_minmod = true is exercised
                        // here purely for the replica-lemma equality above.
                        if (!fm)
                        {
                            const size_t b =
                                face_index(dir, Grid::cell(i, j, k));
                            std::memcpy(&g_face_lo[b], Flo, 5 * sizeof(Real));
                            std::memcpy(&g_face_hi[b], Fhi, 5 * sizeof(Real));
                        }
                    }

    std::printf("  lemma: %d mismatching cells out of %zu (cells x "
                "directions x force_minmod in {false, true})\n",
                lemma_mismatches, 2 * 3 * ncell);
    check(lemma_mismatches == 0,
          "replica reproduces add_flux_divergence bit-for-bit (lemma, "
          "force_minmod = false and true)");

    // ---- shared-face check proper -----------------------------------------
    int face_mismatches = 0;
    size_t faces_checked   = 0;
    for (int dir = 0; dir < 3; ++dir)
        for (int k = 0; k < Grid::N; ++k)
            for (int j = 0; j < Grid::N; ++j)
                for (int i = 0; i < Grid::N; ++i)
                {
                    int nb[3] = {i, j, k};
                    nb[dir] += 1;
                    const size_t b_here =
                        face_index(dir, Grid::cell(i, j, k));
                    const size_t b_next =
                        face_index(dir, Grid::cell(nb[0], nb[1], nb[2]));
                    ++faces_checked;
                    if (std::memcmp(&g_face_hi[b_here], &g_face_lo[b_next],
                                    5 * sizeof(Real)) != 0)
                        ++face_mismatches;
                }

    std::printf("  shared faces: %d mismatching out of %zu, memcmp on the raw "
                "doubles\n",
                face_mismatches, faces_checked);
    check(lemma_mismatches == 0 && face_mismatches == 0,
          "shared-face flux agreement, BIT-FOR-BIT");
    if (lemma_mismatches != 0)
        std::printf("  *** The shared-face result is INVALID: the replica no longer "
                    "matches the shipped sweep. ***\n");

    lu_drops = ctr_sweep.lu_drops;
    nf_drops = ctr_sweep.nonfinite_drops;
    check(ctr_replica.lu_drops == ctr_sweep.lu_drops &&
              ctr_replica.nonfinite_drops == ctr_sweep.nonfinite_drops,
          "replica and sweep make the same drop decisions");
}

// ===========================================================================
//  Discrete conservation
// ===========================================================================
//! Kahan compensated summation, so the measured residual reflects the SCHEME's
//! telescoping rather than the accumulation order of 12288 terms.
struct Kahan
{
    Real sum = 0.0, c = 0.0;
    void add(Real v)
    {
        const Real y = v - c;
        const Real t = sum + y;
        c            = (t - sum) - y;
        sum          = t;
    }
};

static void conservation_check(unsigned long long &lu_drops, unsigned long long &nf_drops)
{
    std::printf("\nDISCRETE CONSERVATION on the periodic grid "
                "(sources excluded)\n");

    const Real dx[3] = {Grid::h, Grid::h, Grid::h};
    const Real gam   = Manufactured::gamma_law;
    TF::SotonAFDDropCounters ctr{0, 0};

    Kahan tot[5];
    Kahan abs_tot[5];

    for (int k = 0; k < Grid::N; ++k)
        for (int j = 0; j < Grid::N; ++j)
            for (int i = 0; i < Grid::N; ++i)
            {
                Real rhs[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
                for (int dir = 0; dir < 3; ++dir)
                {
                    MAKE_ACCESSORS(i, j, k, dir);
                    SotonAFDFluid::add_flux_divergence(dir, dx, acc_prim,
                                                       acc_cons, acc_pot,
                                                       acc_bcached, acc_metric,
                                                       gam,
                                                       /*force_minmod=*/false,
                                                       rhs, &ctr);
                }
                for (int row = 0; row < 5; ++row)
                {
                    tot[row].add(rhs[row]);
                    abs_tot[row].add(std::fabs(rhs[row]));
                }
            }

    static const char *names[5] = {"dens", "scon_x", "scon_y", "scon_z", "tau"};
    for (int row = 0; row < 5; ++row)
    {
        const Real s = tot[row].sum;
        const Real a = abs_tot[row].sum;
        // Vacuity guard: without this the ratio below is 0/0 and every
        // configuration "passes".
        const bool nontrivial = a > 1.0e-3;
        const Real ratio      = nontrivial ? std::fabs(s) / a : 1.0;
        std::printf("  %-7s  |sum dU/dt| = %.6e   sum|dU/dt| = %.6e   ratio = "
                    "%.3e\n",
                    names[row], std::fabs(s), a, ratio);
        char what[128];
        std::snprintf(what, sizeof(what),
                      "conservation vacuity: sum|dU/dt| non-trivial for %s", names[row]);
        check(nontrivial, what);
        std::snprintf(what, sizeof(what), "telescoping < 1e-13 for %s",
                      names[row]);
        check(ratio < 1.0e-13, what);
    }

    lu_drops += ctr.lu_drops;
    nf_drops += ctr.nonfinite_drops;
}

int main()
{
    std::printf("=== AFD conservation test (shared-face agreement, conservation) ===\n");
    std::printf("periodic grid %d^3, dx = %.6f, gamma = %.6f\n\n", Grid::N,
                Grid::h, Manufactured::gamma_law);

    Grid::build();
    vacuity_state_guards();

    unsigned long long lu = 0, nf = 0;
    equivalence_lemma_and_shared_face_check(lu, nf);
    conservation_check(lu, nf);
    check_force_minmod_conservative();

    std::printf("\nDROP COUNTERS over the whole run: LU-rejected = %llu, "
                "non-finite = %llu\n",
                lu, nf);
    check(lu == 0 && nf == 0,
          "vacuity: the eq. (14) correction was NEVER dropped on this smooth "
          "state (otherwise the conservation check would be testing the uncorrected scheme)");

    if (g_failures != 0)
    {
        std::fprintf(stderr, "\n%d CHECK(S) FAILED\n", g_failures);
        return 1;
    }
    std::printf("\nALL CONSERVATION CHECKS PASSED\n");
    return 0;
}

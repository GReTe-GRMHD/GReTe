/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 *
 * This file is derived from the Einstein Toolkit thorn Meudon_Bin_NS (src/Bin_NS.cc),
 * (c) 2009 Erik Schnetter, (c) 2010 Frank Loeffler,
 * which is licensed under the GNU General Public License, version 2 or
 * (at your option) any later version. This file is therefore distributed
 * under the same licence (GPLv2+), not under GReTe's own LICENSE.
 * Original: https://bitbucket.org/einsteintoolkit/einsteininitialdata (Meudon_Bin_NS)
 * See THIRD_PARTY.md in GReTe's root directory.
 */

#ifndef BNS_BNSDECOMPOSITION_HPP_
#define BNS_BNSDECOMPOSITION_HPP_

#include "ColdPolytropeEOS.hpp"
#include "LoreneBinNSData.hpp"
#include "LoreneUnits.hpp"

#include <cassert>
#include <cmath>
#include <cstddef>

namespace bns
{

//! Symmetric 3x3 tensor, components {xx, xy, xz, yy, yz, zz}.
struct Sym3
{
    double xx, xy, xz, yy, yz, zz;
};

inline double sym3_det(const Sym3 &m)
{
    return m.xx * (m.yy * m.zz - m.yz * m.yz) -
           m.xy * (m.xy * m.zz - m.yz * m.xz) +
           m.xz * (m.xy * m.yz - m.yy * m.xz);
}

inline Sym3 sym3_inv(const Sym3 &m)
{
    const double det = sym3_det(m);
    assert(std::fabs(det) > 0.0 && "sym3_inv: singular matrix");
    const double idet = 1.0 / det;
    Sym3 r{};
    r.xx = (m.yy * m.zz - m.yz * m.yz) * idet;
    r.xy = (m.xz * m.yz - m.xy * m.zz) * idet;
    r.xz = (m.xy * m.yz - m.xz * m.yy) * idet;
    r.yy = (m.xx * m.zz - m.xz * m.xz) * idet;
    r.yz = (m.xz * m.xy - m.xx * m.yz) * idet;
    r.zz = (m.xx * m.yy - m.xy * m.xy) * idet;
    return r;
}

//! a^{ij} b_{ij} for symmetric a, b (6 unique terms, off-diagonals x2).
inline double sym3_contract(const Sym3 &a, const Sym3 &b)
{
    return a.xx * b.xx + a.yy * b.yy + a.zz * b.zz +
           2.0 * (a.xy * b.xy + a.xz * b.xz + a.yz * b.yz);
}

inline Sym3 scale_sym3(const Sym3 &m, double s)
{
    return {s * m.xx, s * m.xy, s * m.xz, s * m.yy, s * m.yz, s * m.zz};
}

struct ADMPoint
{
    double alpha;
    double betax, betay, betaz;
    Sym3 gamma;
    Sym3 Kij;
};

//! Bin_NS.cc:165-187.  alpha = nnn; beta^i = -beta_i (LORENE stores the
//! shift with the opposite sign to Cactus/GReTe); gamma_ij = g_ij
//! (dimensionless); K_ij = k_ij * coord_unit (LORENE's k_ij are the
//! covariant components in its own length unit -> code units).
inline ADMPoint adm_from_lorene(const LoreneBinNSData &d, int i)
{
    const double cu = LoreneUnits::coord_unit;
    ADMPoint p{};
    p.alpha = d.nnn[static_cast<std::size_t>(i)];
    p.betax = -d.beta_x[static_cast<std::size_t>(i)];
    p.betay = -d.beta_y[static_cast<std::size_t>(i)];
    p.betaz = -d.beta_z[static_cast<std::size_t>(i)];
    const std::size_t k = static_cast<std::size_t>(i);
    p.gamma = {d.g_xx[k], d.g_xy[k], d.g_xz[k], d.g_yy[k], d.g_yz[k], d.g_zz[k]};
    p.Kij   = {d.k_xx[k] * cu, d.k_xy[k] * cu, d.k_xz[k] * cu,
               d.k_yy[k] * cu, d.k_yz[k] * cu, d.k_zz[k] * cu};
    return p;
}

struct CCZ4Point
{
    double chi;
    Sym3 h;
    double lapse;
    double shift1, shift2, shift3;
    double Ktrace;
    Sym3 A;
    double Theta;
};

//! Standard CCZ4/BSSN conformal decomposition (the inverse of
//! AlfvenWaveLevel::extract_adm_metric, which does
//! gamma_ij = h_ij/chi, K_ij = (A_ij + K h_ij/3)/chi).  Theta = 0 in
//! initial data.  Gamma^i is not set here; the BNS driver derives
//! it from finite differences of h_ij via GRTeclyn's GammaCalculator.
inline CCZ4Point ccz4_from_adm(const ADMPoint &adm)
{
    CCZ4Point c{};
    const double det = sym3_det(adm.gamma);
    assert(det > 0.0 && "ccz4_from_adm: non-positive det(gamma)");
    c.chi = std::pow(det, -1.0 / 3.0);
    c.h   = scale_sym3(adm.gamma, c.chi);

    const Sym3 gamma_up = sym3_inv(adm.gamma);
    c.Ktrace = sym3_contract(gamma_up, adm.Kij);

    const double third = 1.0 / 3.0;
    c.A.xx = c.chi * (adm.Kij.xx - c.Ktrace * third * adm.gamma.xx);
    c.A.xy = c.chi * (adm.Kij.xy - c.Ktrace * third * adm.gamma.xy);
    c.A.xz = c.chi * (adm.Kij.xz - c.Ktrace * third * adm.gamma.xz);
    c.A.yy = c.chi * (adm.Kij.yy - c.Ktrace * third * adm.gamma.yy);
    c.A.yz = c.chi * (adm.Kij.yz - c.Ktrace * third * adm.gamma.yz);
    c.A.zz = c.chi * (adm.Kij.zz - c.Ktrace * third * adm.gamma.zz);

    c.lapse  = adm.alpha;
    c.shift1 = adm.betax;
    c.shift2 = adm.betay;
    c.shift3 = adm.betaz;
    c.Theta  = 0.0;
    return c;
}

//! Inverse of ccz4_from_adm; identical algebra to
//! AlfvenWaveLevel::extract_adm_metric.  Provided for round-trip tests.
inline ADMPoint adm_from_ccz4(const CCZ4Point &c)
{
    ADMPoint a{};
    a.alpha = c.lapse;
    a.betax = c.shift1;
    a.betay = c.shift2;
    a.betaz = c.shift3;
    a.gamma = scale_sym3(c.h, 1.0 / c.chi);
    const double third = 1.0 / 3.0;
    a.Kij.xx = (c.A.xx + c.Ktrace * third * c.h.xx) / c.chi;
    a.Kij.xy = (c.A.xy + c.Ktrace * third * c.h.xy) / c.chi;
    a.Kij.xz = (c.A.xz + c.Ktrace * third * c.h.xz) / c.chi;
    a.Kij.yy = (c.A.yy + c.Ktrace * third * c.h.yy) / c.chi;
    a.Kij.yz = (c.A.yz + c.Ktrace * third * c.h.yz) / c.chi;
    a.Kij.zz = (c.A.zz + c.Ktrace * third * c.h.zz) / c.chi;
    return a;
}

struct PrimPoint
{
    double rho, press, eps;
    double velx, vely, velz;
    bool is_atmosphere;
};

//! Bin_NS.cc:191,207-220.  Note LORENE's u_euler_* is the Eulerian
//! (normal-observer) 3-velocity and is copied straight into v^i, exactly
//! as the thorn does; no Lorentz/lapse rescaling here.  The atmosphere
//! branch mirrors Bin_NS.cc:213-220 with the hard-coded 1e-20 replaced by
//! the rho_atmo parameter.
inline PrimPoint prim_from_lorene(const LoreneBinNSData &d, int i,
                                  const ColdPolytropeEOS &eos,
                                  double rho_atmo)
{
    const std::size_t k = static_cast<std::size_t>(i);
    PrimPoint p{};
    p.rho  = d.nbar[k] / LoreneUnits::rho_unit;
    p.velx = d.u_euler_x[k];
    p.vely = d.u_euler_y[k];
    p.velz = d.u_euler_z[k];

    if (p.rho < rho_atmo)
    {
        p.rho           = rho_atmo;
        p.velx = p.vely = p.velz = 0.0;
        p.is_atmosphere = true;
    }
    p.press = eos.press(p.rho);
    p.eps   = eos.eps(p.rho);
    return p;
}

} // namespace bns

#endif /* BNS_BNSDECOMPOSITION_HPP_ */

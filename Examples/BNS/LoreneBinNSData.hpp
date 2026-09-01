/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef BNS_LORENEBINNSDATA_HPP_
#define BNS_LORENEBINNSDATA_HPP_

#include <vector>

namespace bns
{

//! Plain container mirroring the public members of LORENE's `Bin_NS`
//! (Export/C++/Include/bin_ns.h).  All quantities are stored exactly as
//! LORENE returns them (SI / MKSA for the dimensional ones, km for
//! coordinates); the SI -> geometric conversion is done later, by
//! BNSDecomposition.hpp, so this struct and everything built on it is
//! testable without linking LORENE.
struct LoreneBinNSData
{
    int np = 0;

    double omega = 0.0, dist = 0.0, dist_mass = 0.0;
    double mass1_b = 0.0, mass2_b = 0.0, mass_adm = 0.0, angu_mom = 0.0;
    double rad1_x_comp = 0.0, rad1_y = 0.0, rad1_z = 0.0, rad1_x_opp = 0.0;
    double rad2_x_comp = 0.0, rad2_y = 0.0, rad2_z = 0.0, rad2_x_opp = 0.0;
    double gamma_poly1 = 0.0, kappa_poly1 = 0.0;
    double gamma_poly2 = 0.0, kappa_poly2 = 0.0;

    std::vector<double> nnn;
    std::vector<double> beta_x, beta_y, beta_z;
    std::vector<double> g_xx, g_xy, g_xz, g_yy, g_yz, g_zz;
    std::vector<double> k_xx, k_xy, k_xz, k_yy, k_yz, k_zz;
    std::vector<double> nbar, ener_spec;
    std::vector<double> u_euler_x, u_euler_y, u_euler_z;

    void resize(int n)
    {
        np = n;
        for (std::vector<double> *v :
             {&nnn, &beta_x, &beta_y, &beta_z, &g_xx, &g_xy, &g_xz, &g_yy,
              &g_yz, &g_zz, &k_xx, &k_xy, &k_xz, &k_yy, &k_yz, &k_zz, &nbar,
              &ener_spec, &u_euler_x, &u_euler_y, &u_euler_z})
        {
            v->assign(static_cast<std::size_t>(n), 0.0);
        }
    }
};

} // namespace bns

#endif /* BNS_LORENEBINNSDATA_HPP_ */

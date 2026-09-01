/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef BNS_COLDPOLYTROPEEOS_HPP_
#define BNS_COLDPOLYTROPEEOS_HPP_

#include <cmath>

namespace bns
{

//! Cold (zero-temperature) polytrope P = K rho^Gamma with the matching
//! specific internal energy eps = K rho^(Gamma-1) / (Gamma - 1).  This is
//! the closed form the Meudon thorn uses to (re)compute press/eps from
//! LORENE's baryon density (Bin_NS.cc:218-219), and it satisfies the
//! ideal-gas relation P = (Gamma - 1) rho eps identically, so t=0 data
//! built with it is consistent with a Gamma-law con2prim of the same
//! Gamma.  K, Gamma default to LORENE's gamma_poly1 / (SI-converted)
//! kappa_poly1; the BNS driver is responsible for asserting Gamma
//! matches the evolution EOS.
struct ColdPolytropeEOS
{
    double K     = 0.0;
    double Gamma = 2.0;

    double press(double rho) const { return K * std::pow(rho, Gamma); }
    double eps(double rho) const
    {
        return K * std::pow(rho, Gamma - 1.0) / (Gamma - 1.0);
    }
};

} // namespace bns

#endif /* BNS_COLDPOLYTROPEEOS_HPP_ */

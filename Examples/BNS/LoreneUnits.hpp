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

#ifndef BNS_LORENEUNITS_HPP_
#define BNS_LORENEUNITS_HPP_

#include <cmath>

namespace bns
{

//! SI (MKSA) -> geometric (G = c = M_sun = 1) unit conversion, a verbatim
//! paraphrase of ../Meudon_Bin_NS/src/Bin_NS.cc:55-74,152-154.  The SI
//! constants are copied from LORENE's own unites.h (the CODATA-2018
//! branch, g_si = 6.6743e-11), because Bin_NS.cc pulls them from
//! Lorene::Unites and "these are the constants Lorene uses ... they gave
//! the best results in some tests" (Bin_NS.cc:56-58).
struct LoreneUnits
{
    static constexpr double c_si      = 2.99792458e8;     // unites.h
    static constexpr double g_si      = 6.6743e-11;       // unites.h (CODATA 2018)
    static constexpr double msol_si   = 1.9885e30;        // unites.h
    static constexpr double m_u_si    = 1.6605390666e-27; // unites.h
    static constexpr double rhonuc_si = m_u_si * 1.0e44;  // unites.h

    // Bin_NS.cc:68-70
    static constexpr double cactusM = msol_si;
    static inline const double cactusL =
        cactusM * g_si / (c_si * c_si);
    static inline const double cactusT = cactusL / c_si;

    // Bin_NS.cc:73-74
    static inline const double coord_unit = cactusL / 1.0e3;
    static inline const double rho_unit =
        cactusM / (cactusL * cactusL * cactusL);

    //! Bin_NS.cc:152-154.  LORENE's EOS is P = kappa n^Gamma in its own
    //! units; converting to the dimensionless Cactus K amounts to
    //! multiplying by (c^6 / (G^3 M_sun^2 rho_nuc))^(Gamma-1).
    static double kappa_si_to_code(double kappa_poly1, double gamma_poly1)
    {
        const double bracket =
            std::pow(c_si, 6.0) /
            (std::pow(g_si, 3.0) * msol_si * msol_si * rhonuc_si);
        return kappa_poly1 * std::pow(bracket, gamma_poly1 - 1.0);
    }
};

} // namespace bns

#endif /* BNS_LORENEUNITS_HPP_ */

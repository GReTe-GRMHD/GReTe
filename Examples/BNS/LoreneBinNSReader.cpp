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

// The only translation unit in the project that includes a LORENE
// header, and only when -DHAVE_LORENE is set (see Examples/BNS/README.md
// for the build wiring).  A verbatim, line-referenced paraphrase of
// ../Meudon_Bin_NS/src/Bin_NS.cc's Bin_NS construction + field copy; the
// SI->geometric unit conversion is not done here (that is
// BNSDecomposition.hpp's job, kept testable without LORENE).

#include "LoreneBinNSReader.hpp"

#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef HAVE_LORENE
#include <fcntl.h>
#include <unistd.h>

#include <bin_ns.h>

// Bin_NS.cc:21-23: define the namespace for old LORENE revisions that
// predate it, then pull it in.  The gallery resu.d files require such an
// old revision (the ET-bundled LORENE), which does not declare the
// Lorene namespace; guarding this way keeps the file compilable against
// both old and modern LORENE.
namespace Lorene {}
using namespace Lorene;

namespace
{
//! LORENE's Bin_NS constructor unconditionally dumps a ~40-line metadata
//! block to stdout on every call.  fill_level() reads once per (grown)
//! box per rank, so a multi-box run prints it hundreds of times.  This
//! RAII guard redirects fd 1 to /dev/null for the duration of the read;
//! genuine errors still go through the exception path / stderr.  Set
//! GRETE_LORENE_VERBOSE=1 to keep the block (e.g. to eyeball the ID).
class StdoutSilencer
{
  public:
    StdoutSilencer()
    {
        if (const char *v = std::getenv("GRETE_LORENE_VERBOSE"))
            if (v[0] == '1')
                return;
        std::fflush(stdout);
        m_saved   = ::dup(1);
        m_devnull = ::open("/dev/null", O_WRONLY);
        if (m_saved >= 0 && m_devnull >= 0)
            ::dup2(m_devnull, 1);
    }
    ~StdoutSilencer()
    {
        if (m_saved < 0)
            return;
        std::fflush(stdout);
        ::dup2(m_saved, 1);
        ::close(m_saved);
        if (m_devnull >= 0)
            ::close(m_devnull);
    }
    StdoutSilencer(const StdoutSilencer &)            = delete;
    StdoutSilencer &operator=(const StdoutSilencer &) = delete;

  private:
    int m_saved   = -1;
    int m_devnull = -1;
};
} // namespace
#endif

namespace bns
{

LoreneBinNSData read_lorene_bin_ns(int npoints, const double *x_km,
                                   const double *y_km, const double *z_km,
                                   const char *filename)
{
#ifndef HAVE_LORENE
    (void)npoints;
    (void)x_km;
    (void)y_km;
    (void)z_km;
    (void)filename;
    throw std::runtime_error(
        "read_lorene_bin_ns: this GReTe build was compiled without LORENE "
        "(-DHAVE_LORENE not set); cannot read Bin_NS initial data. See "
        "Examples/BNS/README.md.");
#else
    // Bin_NS.cc:103-109: existence check with a clear message.
    if (std::FILE *f = std::fopen(filename, "r"))
    {
        std::fclose(f);
    }
    else
    {
        throw std::runtime_error(std::string("read_lorene_bin_ns: LORENE "
                                             "Bin_NS file does not exist: ") +
                                 filename);
    }

    try
    {
        // Bin_NS.cc:123: spectral evaluation at the given points.  The
        // silencer swallows LORENE's per-call stdout metadata dump.
        StdoutSilencer const lorene_quiet;
        Bin_NS bin_ns(npoints, x_km, y_km, z_km, filename);

        // Bin_NS.cc:157
        if (bin_ns.np != npoints)
        {
            throw std::runtime_error(
                "read_lorene_bin_ns: LORENE returned np != npoints");
        }

        LoreneBinNSData d;
        d.resize(npoints);

        d.np          = bin_ns.np;
        d.omega       = bin_ns.omega;
        d.dist        = bin_ns.dist;
        d.dist_mass   = bin_ns.dist_mass;
        d.mass1_b     = bin_ns.mass1_b;
        d.mass2_b     = bin_ns.mass2_b;
        d.mass_adm    = bin_ns.mass_adm;
        d.angu_mom    = bin_ns.angu_mom;
        d.rad1_x_comp = bin_ns.rad1_x_comp;
        d.rad1_y      = bin_ns.rad1_y;
        d.rad1_z      = bin_ns.rad1_z;
        d.rad1_x_opp  = bin_ns.rad1_x_opp;
        d.rad2_x_comp = bin_ns.rad2_x_comp;
        d.rad2_y      = bin_ns.rad2_y;
        d.rad2_z      = bin_ns.rad2_z;
        d.rad2_x_opp  = bin_ns.rad2_x_opp;
        d.gamma_poly1 = bin_ns.gamma_poly1;
        d.kappa_poly1 = bin_ns.kappa_poly1;
        d.gamma_poly2 = bin_ns.gamma_poly2;
        d.kappa_poly2 = bin_ns.kappa_poly2;

        for (int i = 0; i < npoints; ++i)
        {
            const std::size_t k = static_cast<std::size_t>(i);
            d.nnn[k]       = bin_ns.nnn[i];
            d.beta_x[k]    = bin_ns.beta_x[i];
            d.beta_y[k]    = bin_ns.beta_y[i];
            d.beta_z[k]    = bin_ns.beta_z[i];
            d.g_xx[k]      = bin_ns.g_xx[i];
            d.g_xy[k]      = bin_ns.g_xy[i];
            d.g_xz[k]      = bin_ns.g_xz[i];
            d.g_yy[k]      = bin_ns.g_yy[i];
            d.g_yz[k]      = bin_ns.g_yz[i];
            d.g_zz[k]      = bin_ns.g_zz[i];
            d.k_xx[k]      = bin_ns.k_xx[i];
            d.k_xy[k]      = bin_ns.k_xy[i];
            d.k_xz[k]      = bin_ns.k_xz[i];
            d.k_yy[k]      = bin_ns.k_yy[i];
            d.k_yz[k]      = bin_ns.k_yz[i];
            d.k_zz[k]      = bin_ns.k_zz[i];
            d.nbar[k]      = bin_ns.nbar[i];
            d.ener_spec[k] = bin_ns.ener_spec[i];
            d.u_euler_x[k] = bin_ns.u_euler_x[i];
            d.u_euler_y[k] = bin_ns.u_euler_y[i];
            d.u_euler_z[k] = bin_ns.u_euler_z[i];
        }
        return d;
    }
    catch (const std::ios::failure &e)
    {
        // Bin_NS.cc:257-259
        throw std::runtime_error(
            std::string("read_lorene_bin_ns: LORENE could not read '") +
            filename + "': " + e.what());
    }
#endif
}

} // namespace bns

/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef BNS_BNSIDMETA_HPP_
#define BNS_BNSIDMETA_HPP_

#include "LoreneBinNSReader.hpp"
#include "LoreneUnits.hpp"

#include <AMReX.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Utility.H>

#include <algorithm>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>

namespace bns
{

//! The handful of scalars the BNS evolution needs from its initial data
//! after t = 0: the EOS (used by every RHS evaluation) and the star
//! geometry (used by tag_cells to seed the refinement spheres / tracker).
//!
//! This is what makes the evolution independent of LORENE: the LORENE-
//! linked converter (Tools/LoreneToAMReX) evaluates the initial data
//! once, writes an ordinary AMReX checkpoint, and stores this record next
//! to it as `<chk>/BNSIdMeta`. A BNS build without LORENE then starts with
//! `amr.restart = <chk>` and reads the record from there.
struct BNSIdMeta
{
    static constexpr int format_version = 1;

    double eos_gamma = 0.0; //!< ideal-gas / polytropic Gamma
    double eos_k     = 0.0; //!< polytropic K, code units
    double half_sep  = 0.0; //!< half the coordinate separation, code length
    double r_star    = 0.0; //!< largest stellar radius, code length
    std::string id_file;    //!< provenance only

    void write(std::ostream &os) const
    {
        os << std::setprecision(std::numeric_limits<double>::max_digits10)
           << "BNSIdMeta " << format_version << '\n'
           << "eos_gamma " << eos_gamma << '\n'
           << "eos_k " << eos_k << '\n'
           << "half_sep " << half_sep << '\n'
           << "r_star " << r_star << '\n'
           << "id_file " << id_file << '\n';
    }

    //! Returns false on any parse error or version mismatch.
    bool read(std::istream &is)
    {
        std::string tag;
        int version = 0;
        if (!(is >> tag >> version) || tag != "BNSIdMeta" ||
            version != format_version)
            return false;
        int seen = 0;
        std::string key;
        while (is >> key)
        {
            if (key == "eos_gamma" && (is >> eos_gamma)) ++seen;
            else if (key == "eos_k" && (is >> eos_k)) ++seen;
            else if (key == "half_sep" && (is >> half_sep)) ++seen;
            else if (key == "r_star" && (is >> r_star)) ++seen;
            else if (key == "id_file") { std::getline(is >> std::ws, id_file); }
            else return false;
        }
        return seen == 4 && eos_gamma > 1.0 && eos_k > 0.0 && half_sep > 0.0 &&
               r_star > 0.0;
    }

    //! Straight from the LORENE file (converter builds only).
    static BNSIdMeta from_lorene(const std::string &a_id_file)
    {
        const double origin[1] = {0.0};
        const LoreneBinNSData d =
            read_lorene_bin_ns(1, origin, origin, origin, a_id_file.c_str());
        if (d.gamma_poly2 != d.gamma_poly1 || d.kappa_poly2 != d.kappa_poly1)
        {
            amrex::Abort("bns: the two stars in " + a_id_file +
                         " have different polytropes; only a single "
                         "EOS is supported");
        }
        const double cu = LoreneUnits::coord_unit; // code length -> km
        BNSIdMeta m;
        m.eos_gamma = d.gamma_poly1;
        m.eos_k     = LoreneUnits::kappa_si_to_code(d.kappa_poly1, d.gamma_poly1);
        m.half_sep  = 0.5 * d.dist_mass / cu;
        m.r_star    = std::max({d.rad1_x_comp, d.rad1_y, d.rad1_z, d.rad1_x_opp,
                                d.rad2_x_comp, d.rad2_y, d.rad2_z, d.rad2_x_opp}) /
                   cu;
        m.id_file = a_id_file;
        return m;
    }

    static std::string file_in(const std::string &a_chk_dir)
    {
        return a_chk_dir + "/BNSIdMeta";
    }

    //! The run's record, resolved once:
    //!   1. `amr.restart` given  -> `<restart>/BNSIdMeta` (required there);
    //!   2. else, LORENE build   -> from `bns.id_file`;
    //!   3. else                 -> abort with instructions.
    static const BNSIdMeta &get()
    {
        static const BNSIdMeta meta = resolve();
        return meta;
    }

  private:
    static BNSIdMeta resolve()
    {
        std::string restart;
        amrex::ParmParse("amr").query("restart", restart);
        if (!restart.empty())
        {
            const std::string f = file_in(restart);
            if (!amrex::FileExists(f))
            {
                amrex::Abort("bns: " + f +
                             " not found. Restart only from checkpoints "
                             "written by this BNS code or by "
                             "Tools/LoreneToAMReX.");
            }
            amrex::Vector<char> buf;
            amrex::ParallelDescriptor::ReadAndBcastFile(f, buf);
            // ReadAndBcastFile NUL-terminates the buffer: stop there.
            std::istringstream iss(std::string(buf.dataPtr()));
            BNSIdMeta m;
            if (!m.read(iss))
                amrex::Abort("bns: could not parse " + f);
            amrex::Print() << "bns: initial-data metadata from " << f
                           << " (Gamma = " << m.eos_gamma << ", K = " << m.eos_k
                           << ", half separation = " << m.half_sep
                           << ", R_star = " << m.r_star << ")\n";
            return m;
        }
#ifdef HAVE_LORENE
        std::string id_file;
        amrex::ParmParse("bns").get("id_file", id_file);
        return from_lorene(id_file);
#else
        amrex::Abort("bns: this BNS build has no LORENE. Convert the initial "
                     "data once with Tools/LoreneToAMReX and start from the "
                     "checkpoint it writes (amr.restart = <chk dir>).");
        return {};
#endif
    }
};

} // namespace bns

#endif /* BNS_BNSIDMETA_HPP_ */

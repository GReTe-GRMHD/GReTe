/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef CON2PRIMMETHODPARAM_HPP_
#define CON2PRIMMETHODPARAM_HPP_

#include <AMReX.H>
#include <AMReX_ParmParse.H>

#include <string>

//! Host only. GReTe has one con2prim method, Noble et al. (2006)
//! (Con2PrimNoble.hpp). `grmhd.con2prim_method` may still be given as
//! `noble`; any other value aborts.
inline void check_con2prim_method()
{
    std::string name;
    if (!amrex::ParmParse("grmhd").query("con2prim_method", name))
        return;
    if (name == "noble")
        return;
    if (name == "kastaun")
    {
        amrex::Abort("grmhd.con2prim_method = 'kastaun': the Kastaun "
                     "con2prim has been removed; use 'noble' (the only "
                     "method) or drop the parameter");
    }
    amrex::Abort("grmhd.con2prim_method = '" + name + "': expected 'noble'");
}

#endif /* CON2PRIMMETHODPARAM_HPP_ */

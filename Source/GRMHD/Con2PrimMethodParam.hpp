/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef CON2PRIMMETHODPARAM_HPP_
#define CON2PRIMMETHODPARAM_HPP_

#include <AMReX.H>
#include <AMReX_ParmParse.H>

#include "Con2PrimDispatch.hpp"
#include "GRHydroCon2Prim.hpp"

#include <string>

//! Host only. Reads `grmhd.con2prim_method` (kastaun | noble) into
//! `params.method`; leaves the default (kastaun) if the parameter is not
//! set, and aborts on any other value.
inline void read_con2prim_method(GRHydroCon2Prim::Params &params)
{
    std::string name;
    if (!amrex::ParmParse("grmhd").query("con2prim_method", name))
        return;
    if (!Con2PrimDispatch::method_from_string(name, params.method))
    {
        amrex::Abort("grmhd.con2prim_method = '" + name +
                     "': expected 'kastaun' or 'noble'");
    }
}

#endif /* CON2PRIMMETHODPARAM_HPP_ */

/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// Minimal stand-in for AMReX_ParmParse.H, used only by the standalone tests
// that include ComputeBFromA.hpp. Not part of GReTe's real build. There is
// no parameter file here, so every query leaves the caller's default.
#ifndef STUB_AMREX_PARMPARSE_H_
#define STUB_AMREX_PARMPARSE_H_
#include <string>
namespace amrex
{
class ParmParse
{
  public:
    explicit ParmParse(const std::string & /*prefix*/ = "") {}
    template <class T> int query(const char * /*name*/, T & /*value*/) const
    {
        return 0;
    }
};
} // namespace amrex
#endif

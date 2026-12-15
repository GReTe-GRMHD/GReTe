/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// Minimal stand-in for AMReX_REAL.H, used only by the standalone
// (no-AMReX-build-required) test in Tests/GRMHD/test_afd_face_geometry.cpp.
// Not part of GReTe's real build; never included by any production header.
#ifndef STUB_AMREX_REAL_H_
#define STUB_AMREX_REAL_H_
namespace amrex
{
using Real = double;
}
#endif

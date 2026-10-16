/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// Minimal stand-in for GRTeclyn's Source/Grids/Tensor.hpp, used only so
// that Tests/GRMHD/stub_amrex/GRMHDExternal.hpp's real counterpart
// (Source/GRMHD/GRMHDExternal.hpp) can be compiled without a real
// GRTeclyn checkout. Only the two operator() accessors SotonEMTensor.hpp
// actually calls are provided, not GRTeclyn's real (templated,
// AMReX_Array1D-backed) Tensor::GeneralRank machinery. Same shape as the
// inline stand-in Tests/GRMHD/test_soton_emtensor.cpp already uses.
// Picked up only via include-path order (see
// Tests/GRMHD/run_con2prim_roundtrip_test.sh); never part of GReTe's
// real build.
#ifndef TENSOR_HPP_
#define TENSOR_HPP_

#include <AMReX_REAL.H>

namespace Tensor
{
struct Rank1
{
    amrex::Real m[3]{};
    amrex::Real &operator()(int i) { return m[i]; }
    const amrex::Real &operator()(int i) const { return m[i]; }
};
struct Rank2
{
    amrex::Real m[3][3]{};
    amrex::Real &operator()(int i, int j) { return m[i][j]; }
    const amrex::Real &operator()(int i, int j) const { return m[i][j]; }
};
} // namespace Tensor

#endif /* TENSOR_HPP_ */

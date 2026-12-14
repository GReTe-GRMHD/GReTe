/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

// Minimal stand-in for GRTeclyn's Source/CCZ4/CCZ4Geometry.hpp, used
// only so that Tests/GRMHD/stub_amrex/GRMHDExternal.hpp's real
// counterpart (Source/GRMHD/GRMHDExternal.hpp) can be compiled without a
// real GRTeclyn checkout. Only `emtensor_t` (matching CCZ4Geometry.hpp's
// own definition field-for-field) is provided, none of the actual
// geometry-computation machinery, which nothing in Source/GRMHD/'s
// con2prim path needs. Same shape as the inline stand-in
// Tests/GRMHD/test_soton_emtensor.cpp already uses. Picked up only via
// include-path order (see Tests/GRMHD/run_con2prim_roundtrip_test.sh);
// never part of GReTe's real build.
#ifndef CCZ4GEOMETRY_HPP_
#define CCZ4GEOMETRY_HPP_

#include "Tensor.hpp"
#include <AMReX_REAL.H>

struct emtensor_t
{
    Tensor::Rank2 S{}; //!< S_ij = T_ij
    Tensor::Rank1 j{};  //!< j_i = T_ia_n^a
    amrex::Real trS{};  //!< trS = S^i_i
    amrex::Real rho{};  //!< rho = T_ab n^a n^b
};

#endif /* CCZ4GEOMETRY_HPP_ */

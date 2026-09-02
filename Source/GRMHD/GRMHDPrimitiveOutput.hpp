/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#ifndef GRMHDPRIMITIVEOUTPUT_HPP_
#define GRMHDPRIMITIVEOUTPUT_HPP_

#include <array>
#include <cstddef>

#include <AMReX_REAL.H>

namespace amrex
{
class Geometry;
class MultiFab;
}

class GRMHDPrimitiveOutput
{
  public:
    struct Field
    {
        const char *derive_name;
        const char *component_name;
        int primitive_component;
    };

    static constexpr std::array<Field, 9> fields()
    {
        return {{{"rho", "rho", 0},
                 {"press", "press", 1},
                 {"eps", "eps", 2},
                 {"velx", "velx", 3},
                 {"vely", "vely", 4},
                 {"velz", "velz", 5},
                 {"Bvecx", "Bvecx", 6},
                 {"Bvecy", "Bvecy", 7},
                 {"Bvecz", "Bvecz", 8}}};
    }

    static void set_up(int state_index);

  private:
    static void compute_field(amrex::MultiFab &out_mf, int dcomp, int ncomp,
                              const amrex::MultiFab &state_mf,
                              const amrex::Geometry &geomdata,
                              amrex::Real time, const int *bcrec, int level,
                              int primitive_component);
};

#endif /* GRMHDPRIMITIVEOUTPUT_HPP_ */

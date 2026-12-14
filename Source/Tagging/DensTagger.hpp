/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 * Parts of this file come from GRTeclyn; see THIRD_PARTY.md.
 */

#ifndef DENSTAGGER_HPP_
#define DENSTAGGER_HPP_

#include "DimensionDefinitions.hpp"
#include "FourthOrderDerivatives.hpp"
#include "Tensor.hpp"

#include <AMReX_Array4.H>
#include <AMReX_Gpu.H>
#include <AMReX_REAL.H>
#include <AMReX_TagBox.H>

//! Tags cells on the second derivative of the conserved rest-mass density
//! `dens`, like GRTeclyn's ChiTagger.hpp does for chi (see
//! planning/grete_dens_tagger_plan.md). `c_dens` must be in scope, from the
//! example's StateVariables.hpp.
class DensTagger
{
  protected:
    amrex::Real m_dx;
    FourthOrderDerivatives m_deriv;
    amrex::Real m_threshold;

  public:
    // NOLINTNEXTLINE(bugprone-easily-swappable-parameters)
    DensTagger(const amrex::Real dx, const amrex::Real a_threshold)
        : m_dx(dx), m_deriv(dx), m_threshold(a_threshold)
    {
    }

    // NOLINTBEGIN(bugprone-easily-swappable-parameters)
    AMREX_GPU_DEVICE void
    operator()(int i, int j, int k,
               const amrex::Array4<amrex::TagBox::TagType> &tags,
               const amrex::Array4<amrex::Real const> &state) const
    // NOLINTEND(bugprone-easily-swappable-parameters)
    {
        const auto d2_dens      = m_deriv.d2_scalar(i, j, k, state, c_dens);
        amrex::Real mod_d2_dens = 0;
        FOR (idir, jdir)
        {
            mod_d2_dens += d2_dens(idir, jdir) * d2_dens(idir, jdir);
        }
        amrex::Real criterion = m_dx * std::sqrt(mod_d2_dens);

        if (criterion >= m_threshold)
        {
            tags(i, j, k) = amrex::TagBox::SET;
        }
    }
};

#endif /* DENSTAGGER_HPP_ */

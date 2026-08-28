/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

#ifndef GRHYDROVARS_HPP_
#define GRHYDROVARS_HPP_

#include "CCZ4Vars.hpp"
#include "GRHydroPrimVariables.hpp"
#include "StateVariables.hpp" // must supply c_dens, c_sconx.., c_tau,
                              // c_Avecx.., c_Psi (see e.g.
                              // Examples/AlfvenWave/StateVariables.hpp)
#include "Tensor.hpp"

//! Accessors for the evolved GRMHD sector of the main state array: the
//! conserved fluid variables (dens, scon, tau, following GRHydro naming;
//! see planning/matter_variables.md) plus the vector/scalar potential
//! (Avec, Psi) this project evolves *instead of* GRHydro's own directly-
//! evolved densitized B field (planning/grete_grmhd_extension_plan.md sec.
//! 2/5).
class GRHydroConsVars : public CCZ4Vars
{
  public:
    AMREX_GPU_DEVICE
    GRHydroConsVars(const amrex::CellData<const amrex::Real> &input_cell_data)
        : CCZ4Vars(input_cell_data)
    {
    }

    [[nodiscard]] AMREX_GPU_DEVICE AMREX_FORCE_INLINE const amrex::Real &
    dens() const
    {
        return cell_data[c_dens];
    }

    [[nodiscard]] AMREX_GPU_DEVICE AMREX_FORCE_INLINE const amrex::Real &
    scon(int i) const
    {
        static const int c_scon[3] = {c_sconx, c_scony, c_sconz};
        return cell_data[c_scon[i]];
    }

    [[nodiscard]] AMREX_GPU_DEVICE AMREX_FORCE_INLINE const amrex::Real &
    tau() const
    {
        return cell_data[c_tau];
    }

    [[nodiscard]] AMREX_GPU_DEVICE AMREX_FORCE_INLINE const amrex::Real &
    Avec(int i) const
    {
        static const int c_Avec[3] = {c_Avecx, c_Avecy, c_Avecz};
        return cell_data[c_Avec[i]];
    }

    [[nodiscard]] AMREX_GPU_DEVICE AMREX_FORCE_INLINE const amrex::Real &
    Psi() const
    {
        return cell_data[c_Psi];
    }
};

//! Accessors for the "derived" primitive cache (GRHydroPrimVariables.hpp),
//! recovered from the conserved state by con2prim
//! (GRHydroCon2Prim.hpp), lives in its own amrex::MultiFab, see
//! GRHydroPrimVariables.hpp for why.
class GRHydroPrimVars
{
  public:
    AMREX_GPU_DEVICE
    GRHydroPrimVars(const amrex::CellData<const amrex::Real> &input_prim_data)
        : prim_data(input_prim_data)
    {
    }

    [[nodiscard]] AMREX_GPU_DEVICE AMREX_FORCE_INLINE const amrex::Real &
    rho() const
    {
        return prim_data[p_rho];
    }

    [[nodiscard]] AMREX_GPU_DEVICE AMREX_FORCE_INLINE const amrex::Real &
    press() const
    {
        return prim_data[p_press];
    }

    [[nodiscard]] AMREX_GPU_DEVICE AMREX_FORCE_INLINE const amrex::Real &
    eps() const
    {
        return prim_data[p_eps];
    }

    [[nodiscard]] AMREX_GPU_DEVICE AMREX_FORCE_INLINE const amrex::Real &
    vel(int i) const
    {
        static const int p_vel[3] = {p_velx, p_vely, p_velz};
        return prim_data[p_vel[i]];
    }

    [[nodiscard]] AMREX_GPU_DEVICE AMREX_FORCE_INLINE const amrex::Real &
    Bvec(int i) const
    {
        static const int p_Bvec[3] = {p_Bvecx, p_Bvecy, p_Bvecz};
        return prim_data[p_Bvec[i]];
    }

  protected:
    amrex::CellData<const amrex::Real> prim_data;
};

//! Combined view used as the GRMHD matter_t::Vars type for
//! CCZ4RHSWithMatter (see GRMHD.hpp): everything CCZ4Vars/GRHydroConsVars
//! exposes from the main state array, plus the primitive cache, which
//! CCZ4RHSWithMatter's single-CellData Vars constructor does not know
//! about, constructed instead via the two-argument constructor below at
//! the call sites that have both CellData refs available (GRMHDFluxes.hpp,
//! GRHydroCon2Prim.hpp), rather than via CCZ4RHSWithMatter's usual
//! single-argument construction. See
//! planning/grete_grmhd_extension_plan.md sec. 3/8 for why this deviates
//! from ScalarFieldVars' single-CellData pattern.
class GRHydroVars : public GRHydroConsVars, public GRHydroPrimVars
{
  public:
    AMREX_GPU_DEVICE
    GRHydroVars(const amrex::CellData<const amrex::Real> &input_cell_data,
               const amrex::CellData<const amrex::Real> &input_prim_data)
        : GRHydroConsVars(input_cell_data), GRHydroPrimVars(input_prim_data)
    {
    }
};

#endif /* GRHYDROVARS_HPP_ */

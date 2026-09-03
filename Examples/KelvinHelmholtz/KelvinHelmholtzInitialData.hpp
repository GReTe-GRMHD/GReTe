/* GReTe
 * Copyright 2026 GReTe.
 * Please refer to LICENSE in GReTe's root directory.
 */

#ifndef KELVINHELMHOLTZINITIALDATA_HPP_
#define KELVINHELMHOLTZINITIALDATA_HPP_

#include "Coordinates.hpp"
#include "GRHydroPrimVariables.hpp"
#include "StateVariables.hpp"
#include <AMReX_Array4.H>
#include <AMReX_REAL.H>
#include <cmath>
#include <cstdint>

//! The (special-relativistic) magnetized Kelvin-Helmholtz instability
//! test, built on the "well-posed" smooth double-shear-layer profile of
//! McNally, Lyra & Passy (2012, ApJS 201, 18, arXiv:1111.1764). That
//! paper poses a purely hydrodynamic, non-relativistic problem; here its
//! density/velocity profile and perturbation (their Sec. II, Eqs. 1-5)
//! are carried over essentially unchanged (U1/U2 = +-0.5 is already
//! mildly relativistic, so no rescaling was needed to fit into an SRHD
//! velocity range), and a uniform magnetic field along the flow
//! direction (B^x) is added as the "magnetised" extension the reference
//! itself does not include.
//!
//! The strength and role of that field, and the technique used to seed
//! genuine 3-D structure, both follow Obergaulinger, Aloy & Mueller
//! (2010, A&A 515, A30, arXiv:1003.6031), who simulate local
//! (non-relativistic) shear layers threaded by a field parallel to the
//! flow -- the same geometry as here -- and characterize its strength by
//! the Alfven number
//!
//!     A = U0 / c_A ,    c_A = Bx0 / sqrt(rho) ,    U0 = U1 - U2
//!
//! (their Eq. 1), below which (A <~ 2) the field stabilizes the KH
//! instability entirely (Chandrasekhar 1961). Bx0 here is fixed (via
//! `params_t::Bx0`/`kh_Bx0` and the params-file check below) to target
//! A = 50 using the outer density rho1 as the characteristic density --
//! one of the weak/intermediate field values they tabulate explicitly
//! (their Tables 3 and 5), safely in the disruptive/dissipative regime
//! (A >> 2) where the field is amplified by the vortex rather than
//! suppressing it outright.
//!
//! Sets:
//!  - the CCZ4 sector to flat Minkowski (special-relativistic test, run
//!    with fixed_spacetime = 1, i.e. the Cowling approximation, exactly
//!    as Examples/OTVortex/Examples/Balsara/Examples/AlfvenWave do);
//!  - the GRMHD primitives (rho, press, eps, vel, Bvec);
//!  - Avec = 0 identically and Psi = 0: the field is spatially uniform,
//!    so it is carried entirely through grmhd.B_background (see
//!    ComputeBFromA::BackgroundField) rather than through any vector
//!    potential -- exactly the uniform-B^x case documented in
//!    AlfvenWaveInitialData.hpp/AlfvenWaveLevel.cpp, but simpler here
//!    since there is no wave perturbation riding on top of it.
//!
//! DERIVATION (McNally, Lyra & Passy 2012, Sec. II). Domain [0,1) x [0,1)
//! (periodic in x AND y -- the profile below is built to close smoothly
//! at both y=0/1 and y=1/4 <-> y=3/4 so a doubly-periodic domain is
//! consistent), arbitrary thickness in z for a 2-D run, or a full [0,1)
//! extent in z (also periodic) for a 3-D run:
//!
//!     rho(y) = shear_profile(y; rho1, rho2, L)
//!     Vx(y)  = shear_profile(y; U1, U2, L)
//!     Vy     = vy_amplitude * sin(2*pi*mode*x)
//!
//! where shear_profile is the smoothed double step (outer value "o",
//! inner value "i", half-difference m = (o-i)/2, smoothing width L):
//!
//!     f(y) = o - m*exp( (y-1/4)/L)          0     <= y < 1/4
//!          = i + m*exp(-(y-1/4)/L)          1/4   <= y < 1/2
//!          = i + m*exp(-(3/4-y)/L)          1/2   <= y < 3/4
//!          = o - m*exp(-(y-3/4)/L)          3/4   <= y < 1
//!
//! i.e. the inner band 1/4 < y < 3/4 smoothly carries (rho2, U2) and the
//! outer region (y < 1/4 or y > 3/4, wrapping across the periodic y
//! boundary) smoothly carries (rho1, U1), with two shear layers of width
//! ~L centred at y=1/4 and y=3/4. Reference values (Sec. II): rho1=1.0,
//! rho2=2.0, U1=0.5, U2=-0.5, L=0.025, vy_amplitude=0.01, mode=2 (so
//! 2*pi*mode = 4*pi, matching the paper's sin(4*pi*x)), press0=2.5,
//! adiab_gamma=5/3.
//!
//! 3-D EXTENSION (not in McNally et al., which is 2-D only): to break
//! translational symmetry in z and seed genuinely 3-D billow structure,
//! a small random velocity perturbation is added to all three velocity
//! components, following Obergaulinger, Aloy & Mueller (2010) Eq. 17,
//!
//!     v_rndm = xi_rnd * vy_amplitude ,    xi_rnd in [1e-4, 1] ,
//!
//! (their `v_y0` is exactly our `vy_amplitude`). Rather than a true
//! random-number generator -- which would need per-zone state that is
//! awkward to make both GPU-portable and restart-reproducible -- a
//! deterministic integer hash of the zone indices (`hash_noise` below)
//! stands in for their random draw; it is reproducible across
//! MPI ranks/restarts and statistically equivalent for this purpose.
//! Left at 0 (the default, in Examples/KelvinHelmholtz/params_2d.txt)
//! this vanishes identically, reproducing the reference's exactly-2-D
//! setup for any domain thickness in z; Examples/KelvinHelmholtz/params_3d.txt
//! sets `xi_rnd` to a small nonzero value (their Sec. 5.1.2 "small
//! random perturbation" regime).
class KelvinHelmholtzInitialData
{
  public:
    struct params_t
    {
        amrex::Real rho1        = 1.0;   //!< outer (light) density
        amrex::Real rho2        = 2.0;   //!< inner (heavy) density
        amrex::Real U1          = 0.5;   //!< outer x-velocity
        amrex::Real U2          = -0.5;  //!< inner x-velocity
        amrex::Real press0      = 2.5;   //!< uniform initial pressure
        amrex::Real smoothing_L = 0.025; //!< shear-layer width
        amrex::Real vy_amplitude = 0.01; //!< seed y-velocity perturbation
        //! amplitude of the random 3-D symmetry-breaking perturbation,
        //! relative to vy_amplitude (Obergaulinger, Aloy & Mueller 2010,
        //! Eq. 17); 0 (default) recovers the exactly-2-D reference setup.
        amrex::Real xi_rnd      = 0.0;
        int mode                = 2;     //!< perturbation wavenumber /(2*pi)
        amrex::Real Bx0         = 0.0;   //!< uniform field along the flow
        amrex::Real adiab_gamma = 5.0 / 3.0;
    };

    AMREX_FORCE_INLINE
    KelvinHelmholtzInitialData(params_t a_params, amrex::Real a_dx)
        : m_params(a_params), m_dx(a_dx)
    {
    }

    //! Deterministic stand-in for a per-zone random draw in [-1,1),
    //! reproducible across MPI ranks/restarts and safe to call from GPU
    //! device code (unlike a stateful RNG) -- see the file-level comment
    //! on the random 3-D symmetry-breaking perturbation (Obergaulinger,
    //! Aloy & Mueller 2010 Eq. 17). Integer hash based on the finalizer
    //! of MurmurHash3.
    AMREX_GPU_DEVICE static amrex::Real
    hash_noise(int ix, int iy, int iz, int comp)
    {
        std::uint32_t h =
            static_cast<std::uint32_t>(ix) * 374761393u +
            static_cast<std::uint32_t>(iy) * 668265263u +
            static_cast<std::uint32_t>(iz) * 2147483647u +
            static_cast<std::uint32_t>(comp) * 2654435761u;
        h = (h ^ (h >> 16)) * 2246822519u;
        h = (h ^ (h >> 13)) * 3266489917u;
        h = h ^ (h >> 16);
        return 2.0 * (static_cast<amrex::Real>(h) /
                     static_cast<amrex::Real>(0xffffffffu)) - 1.0;
    }

    //! The smoothed double-shear-layer step used for both rho(y) and
    //! Vx(y) (McNally, Lyra & Passy 2012 Eqs. 1-4): "outer" over
    //! y in [0,1/4) u [3/4,1), "inner" over y in [1/4,3/4), joined by
    //! exponential ramps of width `L` centred at y=1/4 and y=3/4.
    AMREX_GPU_DEVICE static amrex::Real
    shear_profile(amrex::Real y, amrex::Real outer, amrex::Real inner,
                 amrex::Real L)
    {
        const amrex::Real m = 0.5 * (outer - inner);
        if (y < 0.25)
        {
            return outer - m * std::exp((y - 0.25) / L);
        }
        if (y < 0.5)
        {
            return inner + m * std::exp(-(y - 0.25) / L);
        }
        if (y < 0.75)
        {
            return inner + m * std::exp(-(0.75 - y) / L);
        }
        return outer - m * std::exp(-(y - 0.75) / L);
    }

    AMREX_GPU_DEVICE void
    operator()(int ix, int iy, int iz, const amrex::Array4<amrex::Real> &state,
               const amrex::Array4<amrex::Real> &prim) const
    {
        Coordinates coords(amrex::IntVect(ix, iy, iz), m_dx);
        const amrex::Real x = coords.x;
        const amrex::Real y = coords.y;

        const amrex::Real rho =
            shear_profile(y, m_params.rho1, m_params.rho2, m_params.smoothing_L);
        const amrex::Real two_pi_mode = 2.0 * M_PI * m_params.mode;

        // Random symmetry-breaking perturbation (Obergaulinger, Aloy &
        // Mueller 2010, Eq. 17): v_rndm = xi_rnd * vy_amplitude, applied
        // independently to all three velocity components. Vanishes
        // identically for xi_rnd = 0 (the 2-D default).
        const amrex::Real v_rndm = m_params.xi_rnd * m_params.vy_amplitude;

        const amrex::Real velx =
            shear_profile(y, m_params.U1, m_params.U2, m_params.smoothing_L) +
            v_rndm * hash_noise(ix, iy, iz, 0);
        const amrex::Real vely =
            m_params.vy_amplitude * std::sin(two_pi_mode * x) +
            v_rndm * hash_noise(ix, iy, iz, 1);
        const amrex::Real velz = v_rndm * hash_noise(ix, iy, iz, 2);

        const amrex::CellData<amrex::Real> &cell = state.cellData(ix, iy, iz);

        // --- CCZ4 sector: flat Minkowski ---
        cell[c_chi]   = 1.0;
        cell[c_h11]   = 1.0;
        cell[c_h22]   = 1.0;
        cell[c_h33]   = 1.0;
        cell[c_lapse] = 1.0;
        // c_K, c_A11.., c_Theta, c_Gamma1.., c_shift1.., off-diagonal
        // c_h12/h13/h23 are left at zero, matching the caller's
        // pre-zeroed state.

        // --- GRMHD primitives ---
        prim(ix, iy, iz, p_rho)   = rho;
        prim(ix, iy, iz, p_press) = m_params.press0;
        prim(ix, iy, iz, p_eps) =
            m_params.press0 / (rho * (m_params.adiab_gamma - 1.0));
        prim(ix, iy, iz, p_velx) = velx;
        prim(ix, iy, iz, p_vely) = vely;
        prim(ix, iy, iz, p_velz) = velz;
        // Written directly here for a well-defined prim state at t=0;
        // KelvinHelmholtzLevel::initData() overwrites Bvec right after
        // with background + curl(Avec) (background = (Bx0,0,0), Avec = 0
        // below, so the two agree identically) -- same two-step
        // convention as AlfvenWaveInitialData/OTVortexInitialData.
        prim(ix, iy, iz, p_Bvecx) = m_params.Bx0;
        prim(ix, iy, iz, p_Bvecy) = 0.0;
        prim(ix, iy, iz, p_Bvecz) = 0.0;

        // --- Vector potential: identically zero. The field is uniform
        // (no perturbation riding on it, unlike AlfvenWave), so it is
        // carried entirely by grmhd.B_background -- see
        // ComputeBFromA::BackgroundField for why a uniform field cannot
        // be represented by a periodic Avec at all (Stokes' theorem).
        cell[c_Avecx] = 0.0;
        cell[c_Avecy] = 0.0;
        cell[c_Avecz] = 0.0;
        cell[c_Psi]   = 0.0;

        // dens/scon/tau are left at zero here --
        // KelvinHelmholtzLevel::initData() runs a host-side prim2con pass
        // immediately after this functor, matching
        // OTVortexInitialData's/BalsaraInitialData's own convention.
    }

  protected:
    params_t m_params;
    amrex::Real m_dx;
};

#endif /* KELVINHELMHOLTZINITIALDATA_HPP_ */

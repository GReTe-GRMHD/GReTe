# Source/GRMHD

Ideal-GRMHD matter module for GRTeclyn. The design notes are in
[`planning/grete_grmhd_extension_plan.md`](../../planning/grete_grmhd_extension_plan.md).
GRHydro variable naming throughout (see `planning/matter_variables.md`).

## Status

The module compiles against GRTeclyn+AMReX and is exercised by every
example under `Examples/` and by the unit tests in `Tests/GRMHD/`. The
GRMHD flux Jacobian (`GRMHD_FluxJacobian`) is the one remaining stub; it is
only needed by the legacy fluid path (`grmhd.use_soton_afd = 0`).

## What's here

| File | Role |
|---|---|
| `AFDAO5.hpp` | The AFD-WENO AO(5,3) reconstruction (`weno_recon_o5`) and boundary-zone derivative (`weno_bz_o5`) kernels, ported from `afd/afd_weno_generated.c` (see `planning/afd_weno_vs_finite_volume.md`). |
| `GRHydroPrimVariables.hpp` | Component indices for the derived-primitives cache (its own `amrex::MultiFab`, not part of the MoL state) |
| `GRMHDExternal.hpp`/`.cpp`, `SotonHLLE.hpp`, `SotonEMTensor.hpp` | Interfaces for the HLLE solver, flux Jacobian and stress-energy tensor. The Soton HLLE solver and the stress-energy tensor are implemented in GPU-callable form; the flux Jacobian remains an `amrex::Abort()` stub. |
| `Con2PrimNoble.hpp`, `Con2PrimDispatch.hpp`, `Con2PrimMethodParam.hpp` | Con2prim: Noble et al. (2006) 2D, ported from GRHydro (GPLv2+, see `THIRD_PARTY.md`), with GRHydro's cold (K = 0 polytype) fallback. `Con2PrimDispatch::recover_with_fallback` adds the speed limit and the low-density atmosphere fallback. Noble uses the previous primitives as its initial guess. `grmhd.con2prim_method` may be left out or set to `noble`; any other value aborts. |
| `GRHydroCon2Prim.hpp`/`.cpp`, `PrimToCons.hpp` | `PrimToCons::to_conserved` is the prim2con map (`AMREX_GPU_HOST_DEVICE`, built on `SotonEMTensor.hpp`). `GRHydroCon2Prim` is a thin host-side wrapper holding the user-facing parameters (`con2prim_gamma_ideal`, `rho_atmo`, `rho_strict`, `z_lim`). |
| `GRMHDFluxes.hpp` | The dimension-by-dimension AFD+HLLE flux-divergence update for `dens,scon,tau`. |
| `GRMHDSources.hpp` | The metric-derivative-free geometric source terms, ported from `planning/spritz_equations.md` sec. 3. |
| `VectorPotentialRHS.hpp` | `Avec`/`Psi` RHS via AFD used purely as a derivative operator (no Riemann solver). |
| `ComputeBFromA.hpp` | `B = curl(Avec)`, also via the AFD derivative kernel. |
| `GRMHDRHS.hpp`/`.cpp` | Top-level driver: con2prim -> curl(A) -> AFD+HLLE sweep+sources -> vector-potential RHS. Called directly by each example's `specific_eval_rhs`, alongside (not through) `CCZ4RHSWithMatter`. |

## Known approximations and open points

These are flagged inline in the relevant files, collected here for
visibility:

- **`GRMHDFluxes.hpp`**: the correction-series boundary-zone kernel
  (`weno_bz_o5`) is applied using the same cell-centred stencil for both
  the low (`i-1/2`) and high (`i+1/2`) faces of a cell, rather than the
  distinct stencils each face's own convention would strictly call for.
  Flagged in the file as a modelling simplification, not derived from
  the AFD source material.
- **`GRMHDFluxes.hpp`**: the flux Jacobian is evaluated using the
  cell-centred metric for both faces (no face interpolation).
- **`GRMHDFluxes.hpp`**: the correction-series $A\partial_xQ$ term is
  built from a mix of the AO(5,3) `dq0` (at the cell centre) and plain
  2nd-order central differences (at neighbouring points needed by
  `weno_bz_o5`'s own stencil) -- not a pure AO(5,3)-throughout treatment.
- **`AlfvenWaveLevel::extract_adm_metric`**: `K_ij` derivatives feeding
  `GRMHDSources.hpp` are 2nd-order central differences of the physical
  metric, not AFD-consistent -- unlike the fluid/field sectors, the
  geometric source terms are not currently computed to AO(5,3) accuracy.
- **`VectorPotentialRHS::electric_field`**: uses the flat Levi-Civita
  symbol on lowered velocity components rather than the fully general
  densitized Levi-Civita tensor. `ComputeBFromA::curl` does apply the
  `1/sqrt(gamma)` factor; the standalone `SotonAFDJacobian::soton_afd_block_HA`
  and `SotonAFDFluid::curl_of_dA` do not (see
  `soton_afd_curl_includes_inv_sqrtg`), but the AFD sweep does not use them.
- **`GRMHDExternal.hpp`**'s split between `GRMHD_ComputeEMTensor` (ADM-
  projected, for CCZ4 coupling) and `GRMHD_ComputeStressTensor4D` (raw
  4-D components, for the geometric source terms) is this project's own
  interface design, not something derived from any single source
  document -- whoever implements the stress-energy-tensor code needs to
  supply both consistently.
- Whether GRTeclyn's RK/MoL core actually supports the evolved/derived
  variable split this design relies on was never
  confirmed against GRTeclyn's own `Source/GRTeclynCore/` -- this code
  assumes a separate, manually-managed `amrex::MultiFab` for the
  primitives cache works, which needed no core changes to write, but was
  not tested.
- **`SotonHLLE.hpp`**: the characteristic speeds default to the ideal-gas
  sound speed $c_s^2 = \Gamma p/(\rho h)$. The Cactus thorn this is ported
  from (`Soton_HLLE2.cc`) takes `cs_l`/`cs_r` from its caller instead.
  `state_and_flux`/`GRMHD_HLLE` now accept an explicit `cs2` for exactly
  that reason, but nothing supplies one yet -- so for any EOS other than a
  gamma law, the Riemann solver's wave speeds are inconsistent with the
  EOS `GRHydroCon2Prim` recovers primitives with (ideal gas). Wiring
  the EOS's sound speed from the primitives cache through
  `GRMHDFluxes.hpp`/`SotonAFDFluid.hpp` into these calls is open work.
- **`SotonHLLE.hpp`**: the thorn defines a pure-GRHD Banyuls wave-speed
  branch (`grhd_banyuls_wave_speeds`) and a field-negligibility test
  (`grhd_magnetic_field_negligible`), but `compute_hlle_flux` never calls
  either -- they are dead code in `Soton_HLLE2.cc` itself, and only the
  MHD wave-speed routine (`grmhd_state_wave_speeds`) is used. This port
  therefore also uses the MHD expression unconditionally, which is
  faithful to what the thorn actually runs, not a simplification of it.
  `Tests/GRMHD/test_soton_hlle.cpp` asserts the two agree at $B^i = 0$.
- **`SotonHLLE.hpp`**: the thorn's electron-fraction component (`DYe`) is
  not carried -- this project's conserved subsystem is `dens,scon,tau`
  only (see `GRMHDExternal.hpp`'s `GRMHDConsState`).

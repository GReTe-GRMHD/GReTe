# Source/GRMHD

Ideal-GRMHD matter module for GRTeclyn, implementing the design in
[`planning/grete_grmhd_extension_plan.md`](../../../GRTL/planning/grete_grmhd_extension_plan.md)
(also copied to this repository's own `planning/` directory if present --
see the top-level README). GRHydro variable naming throughout (see
`planning/matter_variables.md`).

## Status: unbuilt, untested scaffolding

**This code has not been compiled or run.** It was written directly from
the design plan and cross-checked against GRTeclyn's existing source for
API conventions (class shapes, naming, the `AMREX_GPU_DEVICE`/
`CellData`/`Array4` idioms), but no GRTeclyn+AMReX+RePrimAnd build was
available to actually verify it compiles or produces correct results.
Treat everything here as a structural first draft, not working code.

## What's here

| File | Role |
|---|---|
| `AFDAO5.hpp` | The AFD-WENO AO(5,3) reconstruction (`weno_recon_o5`) and boundary-zone derivative (`weno_bz_o5`) kernels, ported from `afd/afd_weno_generated.c` (see `planning/afd_weno_vs_finite_volume.md`). |
| `GRHydroPrimVariables.hpp` | Component indices for the derived-primitives cache (its own `amrex::MultiFab`, not part of the MoL state -- see the plan sec. 3). |
| `GRHydroVars.hpp`, `GRHydroD1Vars.hpp`, `GRHydroD2Vars.hpp`, `GRHydroAdvecVars.hpp` | The `matter_t::Vars`/`D1Vars`/`D2Vars`/`AdvecVars` types `CCZ4RHSWithMatter` requires. The D1/D2/Advec ones are deliberately empty beyond their CCZ4 base classes -- see their own header comments for why. |
| `GRMHDExternal.hpp`/`.cpp`, `SotonHLLE.hpp` | Soton GRMHD HLLE is implemented in GPU-callable form. The flux Jacobian and stress-energy projections remain `amrex::Abort()` stubs. |
| `Con2PrimNoble.hpp`, `Con2PrimDispatch.hpp`, `Con2PrimMethodParam.hpp` | Second con2prim method: Noble et al. (2006) 2D, ported from GRHydro (GPLv2+, see `THIRD_PARTY.md`). `grmhd.con2prim_method = kastaun \| noble` (default `kastaun`) picks the method; `Con2PrimDispatch::recover_with_fallback` calls it and applies the same atmosphere fallback to both. Noble uses the previous primitives as its initial guess. |
| `GRHydroCon2Prim.hpp`/`.cpp`, `Con2PrimIdealGas.hpp`, `EOSIdealGas.hpp` | In-house ideal-gas con2prim/prim2con, replacing the RePrimAnd-backed implementation this project used to link -- see `planning/grete_reprimand_replacement_plan.md`. Implements the same Kastaun, Kalinani & Ohme (2021) algorithm RePrimAnd itself uses, cross-checked directly against RePrimAnd's own numeric output and against AsterX's independent native port of the same algorithm. `Con2PrimIdealGas::recover`/`to_conserved` are `AMREX_GPU_HOST_DEVICE`; `GRHydroCon2Prim` is now a thin host-side wrapper around them, not a heap-allocated RePrimAnd object. |
| `GRMHDFluxes.hpp` | The dimension-by-dimension AFD+HLLE flux-divergence update for `dens,scon,tau`. |
| `GRMHDSources.hpp` | The metric-derivative-free geometric source terms, ported from `planning/spritz_equations.md` sec. 3. |
| `VectorPotentialRHS.hpp` | `Avec`/`Psi` RHS via AFD used purely as a derivative operator (no Riemann solver -- see the plan sec. 5). |
| `ComputeBFromA.hpp` | `B = curl(Avec)`, also via the AFD derivative kernel (the plan sec. 6). |
| `GRMHD.hpp`/`.impl.hpp` | The `matter_t` class satisfying `CCZ4RHSWithMatter`'s interface. `compute_emtensor` delegates to the external stress-energy-tensor stub; `add_matter_rhs` is a deliberate no-op (see the header comment for why). |
| `GRMHDRHS.hpp`/`.cpp` | Top-level driver: con2prim -> curl(A) -> AFD+HLLE sweep+sources -> vector-potential RHS. Called directly by `AlfvenWaveLevel::specific_eval_rhs`, alongside (not through) `CCZ4RHSWithMatter`. |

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
  EOS `GRHydroCon2Prim` recovers primitives with (`EOSIdealGas`). Wiring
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

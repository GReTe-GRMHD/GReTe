# Source/GRMHD

Ideal-GRMHD matter module for GRTeclyn. The design notes are in
[`planning/grete_grmhd_extension_plan.md`](../../planning/grete_grmhd_extension_plan.md).
GRHydro variable naming throughout (see `planning/matter_variables.md`).

## Status

The module compiles against GRTeclyn+AMReX and is exercised by every
example under `Examples/` and by the unit tests in `Tests/GRMHD/`.

## What's here

| File | Role |
|---|---|
| `AFDAO5.hpp` | The AFD-WENO AO(5,3) reconstruction (`weno_recon_o5`) and boundary-zone derivative (`weno_bz_o5`) kernels, ported from `afd/afd_weno_generated.c` (see `planning/afd_weno_vs_finite_volume.md`). |
| `GRHydroPrimVariables.hpp` | Component indices for the derived-primitives cache (its own `amrex::MultiFab`, not part of the MoL state) |
| `GRMHDExternal.hpp`, `SotonHLLE.hpp`, `SotonEMTensor.hpp` | Shared data types, the HLLE solver and the stress-energy tensor. |
| `Con2PrimNoble.hpp`, `Con2PrimDispatch.hpp`, `Con2PrimMethodParam.hpp` | Con2prim: Noble et al. (2006) 2D, ported from GRHydro (GPLv2+, see `THIRD_PARTY.md`), with GRHydro's cold (K = 0 polytype) fallback. `Con2PrimDispatch::recover_with_fallback` adds the speed limit and the low-density atmosphere fallback. Noble uses the previous primitives as its initial guess. `grmhd.con2prim_method` may be left out or set to `noble`; any other value aborts. |
| `GRHydroCon2Prim.hpp`/`.cpp`, `PrimToCons.hpp` | `PrimToCons::to_conserved` is the prim2con map (`AMREX_GPU_HOST_DEVICE`, built on `SotonEMTensor.hpp`). `GRHydroCon2Prim` is a thin host-side wrapper holding the user-facing parameters (`con2prim_gamma_ideal`, `rho_atmo`, `rho_strict`, `z_lim`). |
| `SotonAFDFluid.hpp` | The dimension-by-dimension AFD+HLLE flux-divergence update for `dens,scon,tau`. |
| `GRMHDSources.hpp` | The metric-derivative-free geometric source terms, ported from `planning/spritz_equations.md` sec. 3. |
| `VectorPotentialRHS.hpp` | `Avec`/`Psi` RHS via AFD used purely as a derivative operator (no Riemann solver). |
| `ComputeBFromA.hpp` | `B = curl(Avec)`, also via the AFD derivative kernel. |
| `GRMHDRHS.hpp`/`.cpp` | Top-level driver: con2prim -> curl(A) -> AFD+HLLE sweep+sources -> vector-potential RHS. Called directly by each example's `specific_eval_rhs`, alongside (not through) `CCZ4RHSWithMatter`. |

## Known approximations and open points

- **`AlfvenWaveLevel::extract_adm_metric`**: `K_ij` derivatives feeding
  `GRMHDSources.hpp` are 2nd-order central differences of the physical
  metric, not AFD-consistent, so the
  geometric source terms are 2nd-order accurate.
- **`VectorPotentialRHS::electric_field`**: uses the flat Levi-Civita
  symbol on lowered velocity components rather than the fully general
  densitized Levi-Civita tensor. `ComputeBFromA::curl` does apply the
  `1/sqrt(gamma)` factor.
- **`SotonHLLE.hpp`**: the wave speeds use the ideal-gas sound speed
  $c_s^2 = \Gamma p/(\rho h)$. `state_and_flux`/`GRMHD_HLLE` accept an
  explicit `cs2`, but nothing passes one yet; another EOS will need it.

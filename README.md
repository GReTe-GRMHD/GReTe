# GReTe

**GReTe** is a GRMHD (general-relativistic magnetohydrodynamics) extension
of [GRTeclyn](https://github.com/GRTLCollaboration/GRTeclyn), in the same
relationship GRTeclyn's own `AsterX`/`CarpetX` pairing has: GReTe provides
a matter module built on GRTeclyn's AMReX-native CCZ4 core, rather than
being a standalone code.

## Status

**Unbuilt, untested scaffolding.** This is a first structural
implementation of the design in
[`planning/grete_grmhd_extension_plan.md`](planning/grete_grmhd_extension_plan.md),
written directly from that plan and cross-checked against GRTeclyn's and
RePrimAnd's actual source for API conventions, but never compiled (no
GRTeclyn+AMReX+RePrimAnd build was available while writing it). The Soton
HLLE solver has now been supplied; the flux Jacobian and stress-energy
projections remain stubs that `amrex::Abort()` if called. Read
[`Source/GRMHD/README.md`](Source/GRMHD/README.md) and
[`Examples/AlfvenWave/README.md`](Examples/AlfvenWave/README.md) for the
full, honest list of what's implemented, approximated, or missing before
relying on any of this.

## What's here

- **`Source/GRMHD/`** -- the matter module itself: AFD-WENO AO(5,3)
  reconstruction, in-house ideal-gas con2prim (see
  [`planning/grete_reprimand_replacement_plan.md`](planning/grete_reprimand_replacement_plan.md)
  -- no longer RePrimAnd-based), the dimension-by-dimension HLLE flux
  sweep, vector-potential evolution, and the `matter_t` glue that plugs
  into GRTeclyn's `CCZ4RHSWithMatter`.
- **`Examples/AlfvenWave/`** -- the large-amplitude circularly-polarized
  Alfven wave test from del Zanna et al. (2007) (arXiv:0704.3206, sec.
  4.1), as a worked initial-data example exercising the module above.
- **`planning/`** -- the design documents this implementation follows,
  copied in from the parent `GRTL` repository's own `planning/` directory
  for self-containment. Cross-references between them use `[[name]]`-style
  links (the original wiki-link convention from where they were written);
  file names match those link targets.

## Design summary

Per [`planning/grete_grmhd_extension_plan.md`](planning/grete_grmhd_extension_plan.md):

- **Variable naming** follows GRHydro (`rho, press, eps, vel, Bvec, dens,
  scon, tau` -- see [`planning/matter_variables.md`](planning/matter_variables.md)),
  not AsterX's or Spritz's alternative conventions.
- **Reconstruction** is AFD-WENO's AO(5,3) scheme (see
  [`planning/afd_weno_vs_finite_volume.md`](planning/afd_weno_vs_finite_volume.md)),
  combined with the Soton **HLLE Riemann solver** and a **flux Jacobian**.
  HLLE is implemented in `Source/GRMHD/SotonHLLE.hpp`; the Jacobian remains
  an external stub.
- **Dimension-by-dimension** sweeps (three independent 1-D passes summed
  into one RHS, not time-operator splitting).
- **Boundary conditions** use GRTeclyn's own `BoundaryConditions`/state-
  descriptor machinery.
- **The stress-energy tensor** is likewise an external stub
  (`GRMHD_ComputeEMTensor`/`GRMHD_ComputeStressTensor4D` in the same
  file).
- **Con2prim/prim2con** are in-house (`GRHydroCon2Prim.hpp`/`.cpp`,
  `Con2PrimIdealGas.hpp`, `EOSIdealGas.hpp`) -- no longer a RePrimAnd
  dependency. Implements the same Kastaun, Kalinani & Ohme (2021)
  algorithm RePrimAnd itself uses, and is `AMREX_GPU_HOST_DEVICE`-callable
  (RePrimAnd's own API was host-only). See
  [`planning/grete_reprimand_replacement_plan.md`](planning/grete_reprimand_replacement_plan.md)
  for the full rationale, precedent (AsterX independently ported the same
  algorithm natively), and validation.
- **The vector potential** `Avec`/scalar potential `Psi` are evolved
  directly via AFD's own derivative kernels rather than Spritz/AsterX's
  staggered flux-CT scheme, since their evolution equations are smooth
  transport/gauge-fixing PDEs with no genuine Riemann-solver need.
- **The magnetic field** is recovered from `curl(Avec)`, differenced
  using the same AFD kernel rather than a plain central difference.

## Remaining pieces you need to supply

Declared in `Source/GRMHD/GRMHDExternal.hpp` and stubbed with
`amrex::Abort()` in `Source/GRMHD/GRMHDExternal.cpp`:

1. `GRMHD_FluxJacobian` -- the GRMHD flux Jacobian for the 5-variable
   (`dens,scon,tau`) fluid subsystem.
2. `GRMHD_ComputeEMTensor` / `GRMHD_ComputeStressTensor4D` -- the
   ideal-MHD stress-energy tensor, in the two projections
   (`CCZ4RHSWithMatter`'s ADM-projected form, and the raw 4-D form the
   geometric source terms need) this project's design happens to use.

## Building

Expects sibling checkouts of GRTeclyn and AMReX at `../GRTeclyn`,
`../amrex` relative to this repository (override via
`GRTECLYN_HOME`/`AMREX_HOME`; passing them explicitly on the command
line is more reliable than relying on the `GNUmakefile`'s built-in
guesses):

```bash
cd Examples/AlfvenWave
make -j4 GRTECLYN_HOME=<path> AMREX_HOME=<path>
```

RePrimAnd is **not** required (see the con2prim/prim2con entry above).

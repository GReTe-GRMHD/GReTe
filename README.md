<h1 align="center">GReTe</h1>

<p align="center">
  <strong>A General Relativistic Magnetohydrodynamics code for GRTeclyn.</strong>
</p>

---
**GReTe** is a GRMHD (general-relativistic magnetohydrodynamics) extension
of [GRTeclyn](https://github.com/GRTLCollaboration/GRTeclyn), in the same
relationship GRTeclyn's own `AsterX`/`CarpetX` pairing has: GReTe provides
a matter module built on GRTeclyn's AMReX-native CCZ4 core, rather than
being a standalone code.

## Name

**GReTe** is named after [Grete Hermann](https://en.wikipedia.org/wiki/Grete_Hermann), a German mathematician and physicist whose contributions to the foundations of quantum mechanics were not fully recognised during her lifetime.

## Status

This is a first structural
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
  reconstruction, RePrimAnd-based con2prim, the dimension-by-dimension
  HLLE flux sweep, vector-potential evolution, and the `matter_t` glue
  that plugs into GRTeclyn's `CCZ4RHSWithMatter`.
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
- **Con2prim/prim2con** go through RePrimAnd's actual C++ library
  directly (`GRHydroCon2Prim.hpp`/`.cpp`), following the pattern
  documented in [`planning/asterx_reprimand_con2prim.md`](planning/asterx_reprimand_con2prim.md),
  made the primary path here (unlike AsterX, where the equivalent code
  exists but isn't part of the default build).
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

Expects sibling checkouts of GRTeclyn and AMReX, and a built+installed
RePrimAnd, at `../GRTeclyn`, `../amrex`, `../RePrimAnd/install` relative to
this repository (override via `GRTECLYN_HOME`/`AMREX_HOME`/
`REPRIMAND_HOME`):

```bash
cd Examples/AlfvenWave
make -j4
```

This has not been tried against a real checkout of any of those three
dependencies -- see the Status section above.

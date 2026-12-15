<h1 align="center">GReTe</h1>

<p align="center">
  <strong>A General Relativistic Magnetohydrodynamics code for GRTeclyn.</strong>
</p>

---

**GReTe** is a GRMHD (general-relativistic magnetohydrodynamics) extension
of [GRTeclyn](https://github.com/GRTLCollaboration/GRTeclyn), it provides
a matter module built on GRTeclyn's AMReX-native CCZ4 core.

## Name

**GReTe** is named after [Grete Hermann](https://en.wikipedia.org/wiki/Grete_Hermann)
(1901-1984), a German mathematician and philosopher of physics.

She took her doctorate under Emmy Noether in Göttingen in 1926. Her thesis
showed that questions about polynomial ideals can be settled in a finite
number of steps, an early result in what is now computer algebra. In 1935
she gave the first published rebuttal of von Neumann's 1932 "no hidden
variables" proof, correctly identifying the hidden assumption behind it.
This work went largely unrecognised during her lifetime and was only
appreciated decades later.

## Based on

GReTe is ported directly from **RAKI**, our own group's GRMHD code
([Matur, Karakas, Hawke & Andersson 2026, arXiv:2610.39792](https://arxiv.org/abs/2610.39792)).
SotonGRMHD, which some file names and comments refer to, is the earlier
version of RAKI.
We also looked directly at, and got help from, three further codes:

- **GRHydro**: variable naming conventions (`rho, press, eps, vel, Bvec,
  dens, scon, tau`).
- **AsterX**: the con2prim integration pattern, and an independent native
  port of the Kastaun, Kalinani & Ohme (2021) con2prim algorithm that our
  in-house engine was cross-checked against.
- **[WhiskyTHC](https://github.com/WhiskyTHCX)**: reconstruction and flux
  formulation.

## Status

All matter-module code compiles and links against a real
GRTeclyn+AMReX checkout, and every example under `Examples/`
builds successfully. Of the two fluid-scheme paths described below, only
the AFD path (`grmhd.use_soton_afd = 1`, the one every shipped `params.txt`
selects) is actually exercised; the legacy path is not usable, see
[Fluid scheme](#fluid-scheme) below. Read
[`Source/GRMHD/README.md`](Source/GRMHD/README.md) and each example's own
`README.md` (e.g.
[`Examples/AlfvenWave/README.md`](Examples/AlfvenWave/README.md)) for the
per-file list of what's implemented, approximated, or open, and
[`planning/grete_grmhd_extension_plan.md`](planning/grete_grmhd_extension_plan.md)
for the design notes.

## Installation

Needs sibling checkouts of GRTeclyn and AMReX next to this repository (or anywhere, if you point the
variables below at them):

```
../GRTeclyn
../amrex
../GReTe          <- this repo
```

Point the build at them explicitly; the `GNUmakefile`'s own relative-path
guesses do not always resolve correctly, so it's best not to rely on them:

```bash
export GRTECLYN_HOME=/path/to/GRTeclyn
export AMREX_HOME=/path/to/amrex
```

RePrimAnd is **not** required: con2prim/prim2con are in-house (see
[Design summary](#design-summary)).

Then build any example the same way:

```bash
cd Examples/AlfvenWave
make -j4
```

See [Running an example](#running-an-example) below for a full worked
build-and-run.

## Code overview

`Source/GRMHD/` is the matter module: it plugs into GRTeclyn's CCZ4 core
through `matter_t` (`GRMHD.hpp`/`.impl.hpp`), the same interface
`CCZ4RHSWithMatter` expects from any matter sector.

Each timestep, `GRMHD_ComputeRHS` (`GRMHDRHS.hpp`/`.cpp`) runs three passes,
called directly by the example's `specific_eval_rhs` *alongside* (not
through) `CCZ4RHSWithMatter`:

1. **con2prim + `B = curl(Avec)`**: recovers `rho, press, eps, vel, Bvec`
   from the conserved state (`dens, scon, tau`) via the in-house,
   GPU-capable con2prim engine (`GRHydroCon2Prim.hpp`/`.cpp`,
   `Con2PrimIdealGas.hpp`, `EOSIdealGas.hpp`), into a primitives cache
   that is *not* part of the evolved MoL state.
2. **the fluid sweep**: a dimension-by-dimension (three independent 1-D
   passes, not operator-split) AFD-WENO AO(5,3) reconstruction + HLLE
   Riemann solver, adding into the `dens`/`scon`/`tau` RHS, plus the
   metric-derivative-free geometric source terms.
3. **the vector/scalar-potential RHS**: `Avec`/`Psi` evolved directly
   through AFD's own derivative kernels in a generalized Lorenz gauge,
   rather than a staggered flux-CT scheme, since their equations are
   smooth transport/gauge-fixing PDEs with no genuine Riemann-solver need.

#### Fluid scheme

Two implementations of step 2 exist, selected by `grmhd.use_soton_afd`:

- **`grmhd.use_soton_afd = 0`** (`GRMHDFluxes.hpp`, `GRMHDSweepDirection`):
  the original path. **Not usable**: it calls `GRMHD_FluxJacobian`,
  whose only definition (`GRMHDExternal.cpp`) is a stub that aborts.
- **`grmhd.use_soton_afd = 1`** (`SotonAFDFluid.hpp`): AFD-WENO(5,3) with
  a per-face metric and an explicit correction term. This is the tested
  path, and every shipped `params.txt` selects it.

The AFD path needs `evolution.num_ghosts >= 5` (`max(curl_radius = 5,
fluid_radius = 4)`, since the curl-of-`Avec` and the sweep's own
centre-derivative stencil are evaluated sequentially, not nested), and
every example's `params.txt` sets that minimum.

#### What's still a stub

`GRMHD_FluxJacobian` (`Source/GRMHD/GRMHDExternal.cpp`) is the one
remaining `amrex::Abort()` stub, irrelevant as long as
`grmhd.use_soton_afd = 1`. The ideal-MHD stress-energy tensor
(`GRMHD_ComputeEMTensor`/`GRMHD_ComputeStressTensor4D`) is implemented
(`SotonEMTensor.hpp`), as is the HLLE Riemann solver (`SotonHLLE.hpp`).

## What's here

- **`Source/GRMHD/`**: the matter module itself (see above).
- **`Examples/`**: worked initial-data problems exercising the module:
  `AlfvenWave` (a circularly-polarized Alfven wave, del Zanna et al. 2007),
  `TOV`/`TOVAMR`/`TOVDynamical`/`TOVMag` (static/AMR/dynamical/magnetized
  Tolman-Oppenheimer-Volkoff stars), `OTVortex` (Orszag-Tang vortex),
  `Balsara` (Balsara shock tubes), `BNS` (binary neutron star, work in
  progress), `KelvinHelmholtz`.
- **`Tests/GRMHD/`**: standalone unit tests for the module's individual
  pieces (AFD derivative order, con2prim round-trip, curl(A), HLLE, the
  TOV solver, ...), each with its own `run_*_test.sh`.
- **`planning/`**: the design documents this implementation follows,
  copied in from the parent `GRTL` repository's own `planning/` directory
  for self-containment. Cross-references between them use `[[name]]`-style
  wiki-links; file names match those link targets.

## Design summary

Per [`planning/grete_grmhd_extension_plan.md`](planning/grete_grmhd_extension_plan.md):

- **Variable naming** follows GRHydro (`rho, press, eps, vel, Bvec, dens,
  scon, tau`; see [`planning/matter_variables.md`](planning/matter_variables.md)),
  not AsterX's or Spritz's alternative conventions.
- **Reconstruction** is AFD-WENO's AO(5,3) scheme (see
  [`planning/afd_weno_vs_finite_volume.md`](planning/afd_weno_vs_finite_volume.md)),
  combined with the Soton **HLLE Riemann solver**.
- **Boundary conditions** use GRTeclyn's own `BoundaryConditions`/state-
  descriptor machinery.
- **Con2prim/prim2con** are in-house (`GRHydroCon2Prim.hpp`/`.cpp`,
  `Con2PrimIdealGas.hpp`, `EOSIdealGas.hpp`), no RePrimAnd dependency.
  They implement the same Kastaun, Kalinani & Ohme (2021) algorithm
  RePrimAnd itself uses, and are `AMREX_GPU_HOST_DEVICE`-callable
  (RePrimAnd's own API was host-only). See
  [`planning/grete_reprimand_replacement_plan.md`](planning/grete_reprimand_replacement_plan.md)
  for the rationale, precedent (AsterX independently ported the same
  algorithm natively), and validation.
- **The magnetic field** is recovered from `curl(Avec)`, differenced
  using the same AFD kernel rather than a plain central difference.

## Running an example

Worked walkthrough for `Examples/AlfvenWave`; the same steps apply to any
other example under `Examples/`.

```bash
# 1. Point the build at your GRTeclyn/AMReX checkouts.
export GRTECLYN_HOME=/path/to/GRTeclyn
export AMREX_HOME=/path/to/amrex

# 2. Build.
cd Examples/AlfvenWave
make -j4

# 3. Run against the example's own params.txt.
mkdir -p runs/N32
cd runs/N32
mpiexec -n 1 ../AlfvenWave3d.gnu.MPI.ex ../params.txt 2>&1 | tee run.log
echo "Exit code: ${PIPESTATUS[0]}"
```

A successful run writes plotfiles (`plt*`) into `runs/N32/` at the
cadence set by `amr.plot_int` in `params.txt`. `evolution.num_ghosts`,
`amr.blocking_factor` and `amr.n_proper` in each example's `params.txt`
must satisfy `num_ghosts <= blocking_factor` and `n_proper * max(1,
blocking_factor / ref_ratio) >= num_ghosts` (checked at startup by
GRTeclyn's `BaseParameterChecker`); every example already ships with a
working combination, so this only matters if you change resolution/AMR
settings yourself.

To sanity-check a build without a full run, most examples support a quick
parameter-only check:

```bash
./AlfvenWave3d.gnu.MPI.ex params.txt -- -check_params
```

## Citation

If you use GReTe, please cite the RAKI paper:

> R. Matur, B. Karakas, I. Hawke, N. Andersson, *RAKI: High-Order Alternative
> Finite Differences for General Relativistic Magnetohydrodynamics* (2026),
> [arXiv:2610.39792](https://arxiv.org/abs/2610.39792).

Citation metadata is in [`CITATION.cff`](CITATION.cff).

## License

Copyright (C) 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.

GReTe is released under the GNU General Public License, version 3 or later
(see [`LICENSE`](LICENSE) and [`NOTICE.md`](NOTICE.md)). Some files ported from other codes keep their
original licences (GPL v2 or later, LGPL v3, BSD 2-Clause); they are listed
in [`THIRD_PARTY.md`](THIRD_PARTY.md). Because the core includes a
GPL-derived con2prim (`Source/GRMHD/Con2PrimNoble.hpp`), GReTe executables
are covered by the GPL.

# OT Vortex

The special-relativistic Orszag-Tang vortex (Orszag & Tang 1979; RMHD
form from Beckwith & Stone 2011 sec. 4.8, Del Zanna et al. 2007 -- the
ECHO paper -- sec. 4.3, Mignone & Bodo 2006): a doubly-periodic,
smooth-but-compressive 2-D initial state that develops shocks and
current sheets and decays into MHD turbulence. It is the standard
multi-dimensional companion to the 1-D Balsara shock tubes
(`../Balsara/README.md`) and the 1-D circularly-polarized Alfven wave
(`../AlfvenWave/README.md`) -- both of those exercise genuinely 1-D
physics on a periodic-in-3D or outflow domain; this is the first test
in the repo with real 2-D structure.

## What it tests

- The reconstruction/HLLE/con2prim pipeline on smooth, then
  discontinuous (post-shock-formation), 2-D flow -- something no
  existing example does.
- A vector potential with **no uniform background component**: unlike
  AlfvenWave's `B_x = B0` or Balsara's shared `Bx`, both OT-vortex field
  components (`B_x = -sin(y)`, `B_y = sin(2x)`) have zero mean over the
  periodic domain, so `Avec` alone (no `grmhd.B_background`) reproduces
  the field. See `OTVortexInitialData.hpp`'s header comment for the
  derivation, and `Tests/GRMHD/test_ot_vortex_vecpot.cpp` for the
  standalone check against periodic ghost filling (mirrors
  `Tests/GRMHD/test_bfroma_periodic.cpp`'s role for AlfvenWave).

## What it does NOT test (yet)

There is no exact reference solution at late time -- OT vortex is
genuinely turbulent. This example is a **qualitative smoke test**
(does the pipeline stay stable and develop the expected structure) at a
deliberately modest resolution (64x64), not a converged
high-resolution turbulence study or a bit-for-bit comparison against a
published reference run. Spacetime is fixed (`fixed_spacetime = 1`,
Cowling): OT vortex is posed as a special-relativistic test on flat
Minkowski, matching AlfvenWave/Balsara's convention -- not a shortcut,
the reference literature runs it the same way.

## Build

```
cd Examples/OTVortex
make -j
```

Same `GRTECLYN_HOME` / `AMREX_HOME` lookup as
`Examples/Balsara/GNUmakefile` / `Examples/AlfvenWave/GNUmakefile`.
RePrimAnd is **not** required (con2prim is in-house, see
`planning/grete_reprimand_replacement_plan.md`).

## Run

```
./OTVortex3d.gnu.MPI.ex params.txt
```

Plotfiles every 20 steps (`amr.plot_int`); inspect `rho`, `press`, or
the derived `Bvec` (via `amr.derive_plot_vars = Bvec`, same mechanism as
AlfvenWave) with `yt`/`VisIt`/`ParaView` -- by `t ~ 0.5` the initially
smooth density/pressure should show the classic OT current-sheet /
shock structure along the diagonals.

## Testing

```
Tests/GRMHD/run_ot_vortex_vecpot_test.sh
```
verifies the closed-form `Avec` reproduces the analytic B field under
periodic ghost filling (worst error ~3e-6 at the params.txt resolution,
consistent with the AFD scheme's 5th-order truncation on a sinusoid --
see `Tests/GRMHD/test_afd_deriv_order.cpp`).

# OT Vortex

The special-relativistic Orszag-Tang vortex (Orszag & Tang 1979; RMHD
form from Beckwith & Stone 2011 sec. 4.8, Del Zanna et al. 2007 sec. 4.3,
Mignone & Bodo 2006): a doubly-periodic,
smooth 2-D initial state that develops shocks and current sheets and
decays into MHD turbulence.

## What it tests

- The reconstruction/HLLE/con2prim pipeline on smooth, then
  discontinuous, 2-D flow.
- A vector potential with **no uniform background component**: unlike
  AlfvenWave's `B_x = B0` or Balsara's shared `Bx`, both OT-vortex field
  components (`B_x = -sin(y)`, `B_y = sin(2x)`) have zero mean over the
  periodic domain, so `Avec` alone (no `grmhd.B_background`) reproduces
  the field. See `OTVortexInitialData.hpp`'s header comment for the
  derivation, and `Tests/GRMHD/test_ot_vortex_vecpot.cpp` for the
  standalone check against periodic ghost filling (mirrors
  `Tests/GRMHD/test_bfroma_periodic.cpp`'s role for AlfvenWave).

## Limits

There is no exact solution at late times. This is a qualitative test at
64x64 resolution on a fixed Minkowski spacetime, not a turbulence study.

## Build

```
cd Examples/OTVortex
make -j
```

Same `GRTECLYN_HOME` / `AMREX_HOME` lookup as
`Examples/Balsara/GNUmakefile` / `Examples/AlfvenWave/GNUmakefile`.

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

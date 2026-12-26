# Examples/AlfvenWave

The large-amplitude circularly-polarized Alfven wave test from del Zanna,
Bucciantini & Londrillo (2007) (the ECHO paper, arXiv:0704.3206), sec. 4.1,
implemented as a GReTe (GRMHD-extended GRTeclyn) initial-data problem. See
`planning/grteclyn_echo_alfven_wave_plan.md` for the physics and notation.

## What's implemented

- A flat-Minkowski CCZ4 background (the test is explicitly posed "in flat
  space-time" by the paper); running the coupled matter+CCZ4 evolution on
  a formally flat background is itself a regression test of the matter
  source-coupling terms.
- The exact CP-wave primitive profile (`rho,press,eps,vel,Bvec`) at $t=0$,
  1-D-along-$x$ case only.
- A closed-form vector potential `Avec` whose curl reproduces the wave's
  $B(x)$ exactly (derived in `AlfvenWaveInitialData.hpp`'s header comment).
- A convergence test against the analytic, translating solution:
  `alfven_error.py` (error of one plotfile against the exact wave) and
  `alfven_convergence.py` (runs several resolutions, measures the order,
  writes a log-log plot; `-h` for the options).

## What's *not* implemented

- **The 2-D diagonal-propagation case.** `AlfvenWaveInitialData` accepts
  `alfven_diagonal_2d` but `amrex::Abort()`s if it's set to true: the
  rotated vector potential for the 2-D case has not been worked out.

## Building

Expects sibling checkouts at `../../../GRTeclyn`, `../../../amrex`
(override with `GRTECLYN_HOME`/`AMREX_HOME` if laid out differently --
passing them explicitly is more reliable than the `GNUmakefile`'s
built-in guesses). No external con2prim library is needed:

```bash
cd Examples/AlfvenWave
make -j4
```

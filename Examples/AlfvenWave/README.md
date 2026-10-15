# Examples/AlfvenWave

The large-amplitude circularly-polarized Alfven wave test from del Zanna,
Bucciantini & Londrillo (2007) (the ECHO paper, arXiv:0704.3206), sec. 4.1,
implemented as a GReTe (GRMHD-extended GRTeclyn) initial-data problem. See
`planning/grteclyn_echo_alfven_wave_plan.md` for the physics and notation.

## Status: unbuilt, untested

See `Source/GRMHD/README.md` -- this example has not been compiled or run.
`params.txt` has likewise not been validated against a real build.

## What's implemented

- A flat-Minkowski CCZ4 background (the test is explicitly posed "in flat
  space-time" by the paper) -- since running the *actual* coupled
  matter+CCZ4 evolution on top of a formally-flat background is itself a
  regression test of the matter source-coupling terms, per the plan.
- The exact CP-wave primitive profile (`rho,press,eps,vel,Bvec`) at $t=0$,
  1-D-along-$x$ case only.
- A closed-form vector potential `Avec` whose curl reproduces the wave's
  $B(x)$ exactly (derived in `AlfvenWaveInitialData.hpp`'s header comment
  -- not given explicitly in the planning document, since that document's
  own §4b flagged the vector-potential construction as unresolved).

## What's *not* implemented

- **The 2-D diagonal-propagation case.** `AlfvenWaveInitialData` accepts
  `alfven_diagonal_2d` but `amrex::Abort()`s if it's set to true --
  the planning document explicitly left the 2-D vector-potential
  rotation as an open problem, and this implementation does not attempt
  to resolve it.
- **The analytic-solution diagnostic.** The plan (sec. 5) suggested
  reproducing the paper's own $L_1$-error convergence check via a
  `derive_lst` entry, following `KleinGordonLevel`'s pattern for
  `phi_analytic`/`Pi_analytic`. Not implemented here -- there is
  currently no way to check the numerical solution against the exact one
  from within a run; that would need to be added (e.g. as a
  `derive_lst`-registered field re-evaluating this file's own formulas at
  the current simulation time) before this example is useful for
  anything beyond "does it run without crashing."
- Everything listed as external/stubbed in `Source/GRMHD/README.md`
  (HLLE, the flux Jacobian, the stress-energy tensor) -- this example
  cannot actually run to completion without those being supplied.

## Building (once the external pieces above are supplied)

Expects sibling checkouts at `../../../GRTeclyn`, `../../../amrex`
(override with `GRTECLYN_HOME`/`AMREX_HOME` if laid out differently --
passing them explicitly is more reliable than the `GNUmakefile`'s
built-in guesses). RePrimAnd is **not** required (con2prim is in-house,
see `planning/grete_reprimand_replacement_plan.md`):

```bash
cd Examples/AlfvenWave
make -j4
```

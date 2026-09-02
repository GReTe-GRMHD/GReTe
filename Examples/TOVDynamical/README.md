# TOV, fully coupled (dynamical spacetime)

The same static TOV neutron star as `../TOV/` (identical hydro/metric
initial data; see that directory's README and `TOVSolver.hpp`), with
`fixed_spacetime = 0`: CCZ4 evolves the metric from the star's data via
`IntegratedMovingPunctureGauge`, and matter back-reaction is switched
on (`GRMHD_ComputeEMTensor` feeds the CCZ4 source terms). This is the
standard test of a coupled matter+CCZ4 evolution: does the star stay in
equilibrium, or does it collapse or blow up numerically.

## Why this matters beyond TOV itself

The `fixed_spacetime == 0` branch of `specificEvalRHS` has existed,
verbatim, in every fixed-spacetime example in this repo (AlfvenWave,
Balsara, OT vortex, TOV, TOVMag) since AlfvenWave was first written --
but `fixed_spacetime` has defaulted to (and every params.txt has set)
`1` in every one of them. This is the FIRST example in GReTe to
actually run that branch live. It is also the direct predecessor of
BNS Phase 3's dynamical-spacetime requirement
(`../BNS/README.md`/`docs/specs/2026-08-31-bns-gallery-run-staged-design.md`):
a single static star is the simplest possible case to find out whether
the matter+CCZ4 coupling even works before asking it to hold up two
orbiting stars.

## Build

```
cd Examples/TOVDynamical
make -j
```

## Run

```
./TOVDynamical3d.gnu.MPI.ex params.txt
```

## Expected behaviour

Run to `evolution.stop_time = 5.0` (24 steps) at the same `48^3`
resolution as `../TOV/`, `TOVDynamical3d.gnu.MPI.ex params.txt` gives no
`con2prim`, NaN or Inf warnings.

Comparing `fextrema` on `plt00000` and the final `plt00024` shows that
CCZ4 is evolving (in the fixed-spacetime examples `chi` and `lapse` are
bit-for-bit identical from start to finish): `K` (trace of the
extrinsic curvature) and `Theta` (the CCZ4 constraint-damping
variable), both exactly zero in the static initial data, become
non-zero and stay small and bounded:

| quantity | t=0 | t=5 (24 steps) |
|---|---|---|
| `chi` range | `[0.4953, 0.9215]` | `[0.4967, 0.9074]` |
| `lapse` range | `[0.6727, 0.9596]` | `[0.6755, 0.9478]` |
| `K` range | `[0, 0]` | `[-0.0062, 0.0024]` |
| `Theta` range | `[0, 0]` | `[-0.0037, 0.00026]` |
| `dens` max | `0.0035958` | `0.0033383` (~7.2% drift) |

`chi` stays well away from `0` (no sign of collapse toward a horizon)
and does not grow without bound. `lapse` keeps its initial profile
(about `0.67` at the centre, close to 1 at large radius) instead of
collapsing toward zero. The ~7.2% drift in `dens` is the same
relaxation seen in the fixed-spacetime runs of `../TOV/` (6.6%) and
`../TOVMag/` (7.2%). At this resolution and over this short window,
evolving the spacetime does not measurably destabilise the star
compared with holding it fixed.

This shows that the coupling works. It does not show long-time
equilibrium (that needs a much longer run and higher resolution) or
that the star's oscillation frequencies are captured correctly.

## Testing

The TOV solver itself is unchanged from `../TOV/`
(`Tests/GRMHD/run_tov_solver_test.sh`).

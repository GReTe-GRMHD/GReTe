# TOV with seed magnetic fields

The same static TOV neutron star as `../TOV/` (identical hydro/metric
solution; see that directory's README and `TOVSolver.hpp`), plus a
poloidal seed magnetic field added on top via the vector potential.
Unlike the flat-space examples (AlfvenWave, Balsara, OT vortex), the
metric here is curved, so the `1/sqrt(gamma)` factor in
`ComputeBFromA::curl` (`Source/GRMHD/ComputeBFromA.hpp`) is not 1.

## Seed field

`TOVInitialData.hpp` implements the widely-used "single poloidal loop"
seed field (Ciolfi et al. 2017; the same one, same default constants,
`AsterX`'s `AsterSeeds/src/magTOV.cxx` uses):

```
P_cut       = P_cut_frac * P_max           (seed_field.P_cut_frac = 0.04, P_max = central pressure)
A_phi(rbar) = A_b * max(P(rbar) - P_cut, 0)^n_s             (seed_field.n_s = 2.0)
```

converted to Cartesian components (`A_x = -y*A_b*f(P)`, `A_y = x*A_b*f(P)`,
`A_z = 0` -- see the header's derivation comment for why the `varpi^2`
factors cancel exactly). `n_s = 2` makes both `f` and its
derivative vanish at `P = P_cut`, so there is no current sheet at the
confinement boundary. The field is confined to the stellar interior:
`f(P) = 0` wherever `P <= P_cut`, well before the (non-periodic,
outflow) domain boundary, so unlike AlfvenWave/OT-vortex no
`grmhd.B_background` is needed. The `seed_field.*` keys are shared with
`../BNS/` through `Source/GRMHD/SeedMagneticField.hpp`.

## What it tests

- `ComputeBFromA::curl`'s `1/sqrt(gamma)` factor on a curved metric in
  a running example (`chi = 1/psi4` varies with radius here).
- con2prim, HLLE and the AFD Jacobian with a non-zero magnetic field on
  a curved background, in the simplest setting (a single static star).

## What it does not test

The spacetime is fixed (`fixed_spacetime = 1`) and AMR is not used.
`../TOVDynamical/` evolves the spacetime and `../TOVAMR/` adds mesh
refinement.

## Build

```
cd Examples/TOVMag
make -j
```

## Run

```
./TOVMag3d.gnu.MPI.ex params.txt
```

## Expected behaviour

Run to `evolution.stop_time = 5.0` (24 steps) at the same `48^3`
resolution as `../TOV/`, with `seed_field.A_b = 1e5` (a magnitude
guess, not a targeted plasma beta), `TOVMag3d.gnu.MPI.ex params.txt`
gives no `con2prim`, NaN or Inf warnings. Comparing `fextrema` on
`plt00000` and the final `plt00024`:

- The `chi` and `lapse` extrema are bit-for-bit identical
  (`fixed_spacetime = 1`).
- The maximum of `dens` drifts `0.0035958 -> 0.0033362` (about 7.2%),
  essentially the same relaxation as the unmagnetised `../TOV/` run
  (about 6.6%): the seed field is too weak to change how the star
  settles.
- `Avecx` and `Avecy` (`+-0.00236` at t=0) grow modestly to
  `[-0.00333, +0.00333]`, and `Avecz` (exactly 0 at t=0, since the seed
  only sets `A_x` and `A_y`) becomes non-zero (`+-0.00263`). The
  Lorenz-gauge-damped induction equation does not keep `A_z = 0` as a
  special state; the growth is bounded and of the same order as `A_x`
  and `A_y`.

The seed field therefore evolves stably at this resolution with the
`1/sqrt(gamma)` factor active (`chi` ranges over `[0.495, 0.922]`, so
`sqrt(gamma)` reaches about 2.85).

## Testing

The TOV solver itself is unchanged from `../TOV/`
(`Tests/GRMHD/run_tov_solver_test.sh`); the curved-metric `curl` has
its own standalone test,
`Tests/GRMHD/run_compute_b_from_a_curved_test.sh`.

# TOV with mesh refinement

The same static TOV neutron star as `../TOV/` (see that directory's
README and `TOVSolver.hpp` for the physics and the derivation; the star
and the initial-data generator are unchanged), with an AMR refinement
criterion in place of `../TOV/`'s fixed single-level grid.

## What's different from `../TOV/`

Only `TOVLevel::tag_cells`. It tags every cell within a sphere around
the star's centre, of radius `1.5 * R_isotropic` on level 0, halved at
each successive level. This follows the "halve the refined region per
level" idea of GRTeclyn's `Source/Tagging/FixedGridsTagger.hpp`, but
uses a **sphere** (matching the star's symmetry) instead of a
fraction-of-domain-length box.

The radius keeps every refined level strictly inside the domain, so
each level has a coarse/fine boundary. A level that covers the whole
coarse domain makes AMReX's `FillPatcher::storeRKCoarseData`
dereference a null factory on the first RK4 step after a regrid.

| file | spacetime | levels | finest dx near the star |
|---|---|---|---|
| `params.txt` | fixed (`fixed_spacetime = 1`) | `amr.max_level = 1` | ~0.625 |
| `params_dyn.txt` | dynamical (`fixed_spacetime = 0`) | `amr.max_level = 2` | ~0.3125 |

Both use a `32^3` base grid (`dx ~ 1.25`) on the same `40^3` box as
`../TOV/`, with `amr.ref_ratio` and `amr.regrid_int` left at GRTeclyn's
defaults (ratio 2, regrid every coarse step). Both reach a finer
resolution near the star than `../TOV/`'s uniform `48^3`
(`dx ~ 0.83`), with fewer cells in total.

## What it tests

- AMR regridding with this fluid scheme, on the simplest case: a
  single static, centred refinement region.
- con2prim and the atmosphere treatment in cells whose resolution
  changes as the mesh regrids.

## What it does not test

The refinement region is centred and static (the star does not move in
this zero-velocity solution), so this does not exercise AMR tracking a
moving feature. `../BNS/` does that with `NSTracker`.

## Build

```
cd Examples/TOVAMR
make -j
```

## Run

```
./TOVAMR3d.gnu.MPI.ex params.txt
```

## Testing

```
Tests/GRMHD/run_tov_solver_test.sh
```
The TOV solver is the same as in `../TOV/`; this directory has no
standalone tests of its own.

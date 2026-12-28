# TOV (fixed spacetime)

A single static (non-rotating) neutron star: the Tolman-Oppenheimer-
Volkoff solution for a cold polytrope, evolved on its own fixed
(Cowling) background.

## The physics

`TOVSolver.hpp` integrates the TOV equations with RK4 in the areal radius,
together with the isotropic radius, and matches them at the surface to the
exterior Schwarzschild solution. For the `Gamma=2, K=100, rho_c=1.28e-3`
polytrope (`G=c=Msun=1`, the model of the
[Einstein Toolkit TOV gallery](https://einsteintoolkit.org/gallery/ns/index.html))
it gives

```
M = 1.400160, R_areal = 9.585001, R_isotropic = 8.124516, 2M/R = 0.292156
```

The isotropic metric is conformally flat, so `h_ij = delta_ij`,
`chi = 1/psi4` and `Gamma^i = 0`. The star is static, so `K_ij` and the
shift are zero.

## What it tests

- A curved-spacetime initial-data generator implemented entirely in
  GReTe.
- con2prim and the atmosphere treatment at a stellar surface and in a
  vacuum exterior.
- The fixed-spacetime path on a non-Minkowski metric (AlfvenWave,
  Balsara and OT vortex are all special-relativistic):
  `extract_adm_metric` extracts a spatially varying `chi(r)` and
  `lapse(r)`.

## Expected behaviour

The star stays in place. On a coarse `48^3` grid up to `t = 5`, `chi` and
`lapse` stay bit-for-bit constant, as they must with `fixed_spacetime = 1`,
and the maximum of `dens` drifts by about 6.6%. `params.txt` uses `96^3`
cells and runs to `t = 1000`.

The atmosphere floor must satisfy `tov_rho_atmo = con2prim_rho_atmo`.
`1e-7` works on the `48^3` grid. Lower floors such as `1e-11` or
`1e-13` put an 8-order-of-magnitude density contrast across only 1-2
cells at the surface, which leads to con2prim recovery failures and a
NaN abort in `GRAmrLevel::post_timestep` (see `params.txt`).

## Related examples

The spacetime here is fixed (`fixed_spacetime = 1`), so the star sits
on its exact background instead of holding itself up through the CCZ4
evolution. `../TOVDynamical/` evolves the spacetime, `../TOVAMR/` adds
mesh refinement around the star and `../TOVMag/` adds a seed magnetic
field. All three use the same initial-data generator.

## Build

```
cd Examples/TOV
make -j
```

## Run

```
./TOV3d.gnu.MPI.ex params.txt
```

Prints the TOV model (`M`, `R_areal`, `R_isotropic`, `2M/R`) at startup,
then evolves it.

## Testing

```
Tests/GRMHD/run_tov_solver_test.sh
```

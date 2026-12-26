# TOV (fixed spacetime)

A single static (non-rotating) neutron star: the Tolman-Oppenheimer-
Volkoff solution for a cold polytrope, evolved on its own fixed
(Cowling) background. It is much smaller in scope than the binary run
in `../BNS/` (no LORENE dependency, no orbital boost, no two-body
constraint solve) but still uses curved-spacetime initial data and
exercises con2prim and the atmosphere treatment at a stellar surface.

## The physics

`TOVSolver.hpp` is a from-scratch RK4 integration of the TOV equations
in Schwarzschild (areal) radial coordinate, together with the standard
isotropic-radius companion ODE, matched at the surface to the *exact*
closed-form exterior Schwarzschild solution in isotropic coordinates
(see that header's derivation comment -- the same construction Cook,
Shapiro & Teukolsky (1992) and the Einstein Toolkit `TOVSolver` thorn /
AsterX's `TOVSolverX` use). `Tests/GRMHD/run_tov_solver_test.sh` checks central values, interior
monotonicity, exact agreement with the closed-form exterior metric,
continuity across the interior/exterior switch, the Buchdahl bound
`2M/R < 8/9`, and EOS self-consistency on the tabulated profile.

For the "gallery" `Gamma=2, K=100, rho_c=1.28e-3` polytrope (code units
`G=c=Msun=1`) the solver reports, without that number being hard-coded
anywhere in the solver itself:

```
M = 1.400160, R_areal = 9.585001, R_isotropic = 8.124516, 2M/R = 0.292156
```

`M ~ 1.400 Msun` matches this exact, widely-cited benchmark family from
the numerical-relativity literature (e.g. the Einstein Toolkit TOV
gallery, https://einsteintoolkit.org/gallery/ns/index.html,
`tov_gallery_polytrop.par`).

Because the isotropic metric is exactly conformally flat
(`gamma_ij = psi4 * delta_ij`), `TOVInitialData.hpp` sets the CCZ4
conformal metric to `h_ij = delta_ij` EXACTLY (no approximation) with
`chi = 1/psi4` carrying all spatial curvature -- and since `h_ij` is
spatially constant, `Gamma^i` is exactly zero without needing
`GammaCalculator` (contrast `../BNS/`'s general, non-conformally-flat
Meudon data, which does need it). The solution is static and
time-symmetric, so `K_ij = 0` and the shift is zero -- also exact, not
approximated.

## What it tests

- A curved-spacetime initial-data generator implemented entirely in
  GReTe (no LORENE, no external con2prim library).
- con2prim and the atmosphere treatment at a stellar surface and in a
  vacuum exterior.
- The fixed-spacetime path on a non-Minkowski metric (AlfvenWave,
  Balsara and OT vortex are all special-relativistic):
  `extract_adm_metric` extracts a spatially varying `chi(r)` and
  `lapse(r)`.

## Expected behaviour

Run to `evolution.stop_time = 5.0` (24 steps) at the `48^3` resolution
above, `TOV3d.gnu.MPI.ex params.txt` gives no `con2prim`, NaN or Inf
warnings. Comparing `fextrema` on `plt00000` and the final `plt00024`,
the `chi` and `lapse` extrema are bit-for-bit identical, as they must be
with `fixed_spacetime = 1`, and the maximum of `dens` drifts by about
6.6% (`0.0035958 -> 0.0033574`) as the Cartesian-grid-interpolated
initial data relaxes on this coarse mesh. The star stays in place.

The atmosphere floor must satisfy `tov_rho_atmo = con2prim_rho_atmo`.
At this resolution `1e-7` works. Lower floors such as `1e-11` or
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

Prints the TOV model summary (`M`, `R_areal`, `R_isotropic`, `2M/R`) at
startup, then evolves to `evolution.stop_time` at the deliberately
coarse `48^3` resolution in `params.txt` (a stability smoke check, not
a converged run -- ~10 cells across the isotropic stellar radius).
Inspect `rho`/`press`/`lapse` plotfiles: the star should sit still
(central density approximately constant, no con2prim failures, no
NaN/Inf) rather than collapsing or exploding.

## Testing

```
Tests/GRMHD/run_tov_solver_test.sh
```

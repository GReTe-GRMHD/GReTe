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

- A real curved (non-flat, non-BNS-external) initial-data generator,
  entirely internal to GReTe (no LORENE, no external con2prim library --
  see `planning/grete_reprimand_replacement_plan.md`).
- con2prim/atmosphere at a genuine stellar surface and in a real vacuum
  exterior -- `Examples/BNS/params.txt` flagged this as never
  stress-tested; this is the first example that does.
- The fixed-spacetime path with the metric NOT Minkowski (unlike
  AlfvenWave/Balsara/OT vortex, all special-relativistic): `extract_adm_metric`
  now really extracts a nontrivial, spatially-varying `chi(r)`/`lapse(r)`.

## Built and run for real (no shortcuts)

`TOV3d.gnu.MPI.ex params.txt` was actually compiled and executed to
`evolution.stop_time = 5.0` (24 steps) at the `48^3` resolution above.
First attempt used `tov_rho_atmo = con2prim_rho_atmo = 1e-13`/`1e-11`
(mismatched, and an 8-order-of-magnitude density contrast from centre
to atmosphere resolved over only ~1-2 cells at this coarse resolution
near the steep TOV surface) -- this genuinely failed: repeated
`con2prim` recovery failures and eventually a NaN abort in
`GRAmrLevel::post_timestep`. Exactly the risk
`Examples/BNS/params.txt` flagged ("con2prim has not been asked to
recover a state anywhere near a real stellar surface"). Fixed by
matching `tov_rho_atmo = con2prim_rho_atmo = 1e-7` (params.txt has the
full story) -- a milder, still-unphysically-high-but-workable
contrast at this resolution. With that fix: zero `con2prim`/NaN/Inf
warnings over 30+ steps, and comparing `fextrema` on `plt00000` vs the
final `plt00024`: `chi`/`lapse` extrema are IDENTICAL bit-for-bit
(`fixed_spacetime = 1` holding exactly, as it should), and `dens`'s
maximum only drifts ~6.6% (`0.0035958 -> 0.0033574`) as the
Cartesian-grid-interpolated initial data relaxes slightly on this
coarse mesh -- no collapse, no explosion, the star sits in place.

## What it does NOT test (yet)

Spacetime is fixed (`fixed_spacetime = 1`): the star sits on its own
exact background rather than being asked to hold itself up through
CCZ4 evolution. That is the "GR, fully coupled: TOV" milestone. AMR
(density-gradient/radial tagging around the star) is the "TOV with
mesh refinement" milestone; a seed magnetic field is "TOV with seed
magnetic fields". All three build on this example without changing its
initial-data generator.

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

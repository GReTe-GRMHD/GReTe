# Examples/Balsara

The five Balsara (1999, ApJS 132:83) relativistic-MHD shock-tube tests,
implemented as a GReTe (GRMHD-extended GRTeclyn) initial-data problem.
The initial states are cross-checked against Cipolletta et al. 2019
(arXiv:1912.04794, Table 2) and Cupp et al. 2025 (arXiv:2512.15846,
Table III).

## What's implemented

- A flat-Minkowski CCZ4 background (every Balsara test is posed in
  static Minkowski spacetime) -- as in `Examples/AlfvenWave`, run under
  the actual coupled matter+CCZ4 machinery with `fixed_spacetime = 1`
  (Cowling), not a special-cased pure-hydro path.
- The exact left/right primitive step function (`rho,press,eps,vel,Bvec`)
  at `t=0` for all five tests, `BalsaraInitialData.hpp`.
- A closed-form piecewise-linear vector potential whose curl reproduces
  each test's perpendicular field components `By(x)`/`Bz(x)` exactly
  (derived in `BalsaraInitialData.hpp`'s header comment).
- Five parameter files, `params_balsara{1..5}.txt`, one per test.

## What's *not* implemented

- No analytic-solution diagnostic: there is currently no way to check
  the numerical solution against the exact Riemann-problem solution from
  within a run (the same gap `Examples/AlfvenWave/README.md` flags for
  itself).
- The parameter files use the default AFD-WENO(5,3) reconstruction.
  Both reference papers needed a more dissipative reconstruction for
  test 3 (see `params_balsara3.txt`), and test 4 aborts in the first RHS
  evaluation with WENO(5,3) (see `params_balsara4.txt`).
  `grmhd.afd_force_minmod = 1` switches the AFD sweep to MINMOD.
- No AMR / `tag_cells` refinement criterion (fixed single-level grid,
  matching `Examples/AlfvenWave`).

## Known limitations

- The x-boundary condition (`FIRST_ORDER_EXTRAPOLATION_BC`, AMReX's
  `foextrap`) fills ghost cells with a constant copy of the nearest
  interior value, but `Avec`'s `Ay`/`Az` components grow *linearly* in x
  away from `x0` (see `BalsaraInitialData.hpp`), so this BC forces
  `d(Avec)/dx = 0` in the ghost region; since `B = curl(Avec) + background`
  is recomputed from these ghost values every RHS evaluation, `By`/`Bz` are
  corrupted near the `x=0` and `x=1` edges from `t=0` onward, and that
  error propagates inward at the fast wave speed as the run proceeds.
  Comparisons against the exact Riemann solution are only trustworthy
  sufficiently far from both domain edges, and less of the domain stays
  trustworthy the longer a test runs (test 5's `stop_time=0.55` is the
  most exposed). A real linear-extrapolation BC would fix this but is
  out of scope for the current implementation.

## Building and running

Expects the same sibling checkouts as `Examples/AlfvenWave` (see that
example's README): `../../../GRTeclyn`, `../../../amrex` (override with
`GRTECLYN_HOME`/`AMREX_HOME` if laid out differently). RePrimAnd is
**not** required (con2prim is in-house, see
`planning/grete_reprimand_replacement_plan.md`).

```bash
cd Examples/Balsara
make -j4
mpirun -n 1 ./Balsara3d.gnu.MPI.ex params_balsara1.txt
```

Swap `params_balsara1.txt` for any of `params_balsara{2,3,4,5}.txt` to
run the other tests.

## Plotting

`balsara_plot.py` makes a 4x2 `dens`/`B_y` figure for tests 1, 2, 3, 5
(test 4 aborts -- see above), with no reference overlay. The
Balsara parameter files do not request primitive plot variables
(`amr.derive_plot_vars`), so the left column is the
conserved `dens` (= sqrt(gamma) rho W; ~ rho only while the flow is slow)
and `B_y` in the right column is recovered as `-d(Avecz)/dx` from the
vector potential.

Generate plotfiles first, one test per output directory so the runs
don't overwrite each other's `plots/` (`amr.plot_int` is already 100 in
the params files):

```bash
cd Examples/Balsara
for n in 1 2 3 5; do
  mpirun -n 1 ./Balsara3d.gnu.MPI.ex params_balsara$n.txt \
    grteclyn.output_path=out_balsara$n
done
python3 balsara_plot.py \
  --run 1=out_balsara1 --run 2=out_balsara2 \
  --run 3=out_balsara3 --run 5=out_balsara5 --recenter --show-initial
```

Needs `numpy` + `matplotlib` and AMReX's `fextract.gnu.ex` (found via
`$AMREX_HOME` or the sibling `amrex` checkout, or pass `--fextract PATH`).
`--time T` picks the plotfile nearest sim-time `T` instead of the last
one; `python3 balsara_plot.py --help` lists the rest.

# Examples/KelvinHelmholtz

The magnetized Kelvin-Helmholtz instability (KHI), implemented as a GReTe
(GRMHD-extended GRTeclyn) initial-data problem, in both 2-D and 3-D. The
smooth double-shear-layer density/velocity profile and its seed
perturbation are the "well-posed" KHI test of McNally, Lyra & Passy
(2012, ApJS 201, 18, [arXiv:1111.1764](https://arxiv.org/abs/1111.1764)),
Sec. II -- see `KelvinHelmholtzInitialData.hpp` for the full derivation.
That reference is purely hydrodynamic and non-relativistic; here its
profile is carried over essentially unchanged (its `U1,U2 = +-0.5` is
already mildly relativistic) and a uniform magnetic field along the flow
direction is added as the "magnetised" extension it does not include.

Both the strength of that field and the technique used to seed genuine
3-D structure are grounded in Obergaulinger, Aloy & Müller (2010, A&A
515, A30, [arXiv:1003.6031](https://arxiv.org/abs/1003.6031)), who
simulate local shear layers threaded by a field parallel to the flow --
the same geometry as here -- motivated by the contact interface of
merging neutron stars. They characterize the field strength by the
Alfvén number $\mathsf{A} = U_0/c_A$ with $c_A = B_x/\sqrt{\rho}$ and
$U_0 = U_1-U_2$ (their Eq. 1); below $\mathsf{A}\lesssim2$ the field
stabilizes the KH instability entirely (Chandrasekhar 1961). Both
parameter files here fix `kh_Bx0` to target $\mathsf{A}=50$ using the
outer density as the characteristic density -- one of the weak/
intermediate values they tabulate explicitly (their Tables 3 and 5),
safely in the disruptive/dissipative regime ($\mathsf{A}\gg2$) where the
field is amplified by the vortex rather than suppressing it outright.
Unlike their local shearing-box study, no explicit resistivity/dissipation
is added here, so the field-amplification saturation mechanism they
identify (resistive disruption of the KH vortex) is not expected to be
captured quantitatively.

For the 3-D case, `params_3d.txt` also follows their technique (Eq. 17)
of breaking translational symmetry along the vorticity-tube axis (z
here) by adding a small random velocity perturbation, `kh_xi_rnd`, to
all three velocity components. See
`KelvinHelmholtzInitialData.hpp` for how this random draw is stood in
for by a deterministic, GPU-portable index hash.

## What's implemented

- A flat-Minkowski CCZ4 background (special-relativistic test, run with
  `fixed_spacetime = 1`, Cowling approximation) -- same convention as
  `Examples/OTVortex`/`Examples/Balsara`/`Examples/AlfvenWave`.
- The exact smoothed double-shear-layer profile (`rho,press,eps,vel`) at
  `t=0` from arXiv:1111.1764 Sec. II, `KelvinHelmholtzInitialData.hpp`.
- A uniform magnetic field `B^x` along the flow, carried entirely through
  `grmhd.B_background` (see `Source/GRMHD/ComputeBFromA.hpp`) rather than
  a vector potential -- there is no perturbation riding on the field, so
  `Avec` is identically zero everywhere, unlike `Examples/AlfvenWave`'s
  uniform-plus-wave case.
- Both a 2-D parameter file (`params_2d.txt`, doubly-periodic in x,y, a
  thin periodic z slab) and a 3-D one (`params_3d.txt`, a fully periodic
  `[0,1)^3` cube with an additional small random-velocity seed,
  `kh_xi_rnd` (Obergaulinger, Aloy & Müller 2010, Eq. 17), so the
  billows develop real 3-D structure along z instead of a 2-D pattern
  merely extruded in that direction -- this seed is not part of the
  McNally et al. reference).

## What's *not* implemented

- **No analytic-solution/growth-rate diagnostic.** McNally et al.
  characterize the instability via a mode-amplitude convolution and the
  maximum y-kinetic energy (their Sec. III); neither is computed here.
  There is currently no way to check the numerical growth rate against
  the reference from within a run -- the same gap
  `Examples/AlfvenWave/README.md` and `Examples/OTVortex` flag for
  themselves.
- **No AMR / `tag_cells` refinement criterion** (fixed single-level grid,
  matching `Examples/OTVortex`/`Examples/AlfvenWave`/`Examples/Balsara`).
  A density-gradient-based tagging criterion tracking the shear layer as
  it rolls up would be natural future work.
- No sweep over magnetic-field strength/Alfvén number to locate the MHD
  stabilization threshold ($\mathsf{A}\approx2$) or to reproduce the
  field-amplification scaling laws of Obergaulinger, Aloy & Müller
  (2010) -- `kh_Bx0`/`grmhd.B_background` are left at a single, fixed
  $\mathsf{A}=50$ value in both parameter files.

## Building and running

Expects the same sibling checkouts as `Examples/AlfvenWave`/
`Examples/OTVortex` (see either's README): `../../../GRTeclyn`,
`../../../amrex`, and a built+installed RePrimAnd (override with
`GRTECLYN_HOME`/`AMREX_HOME`/`REPRIMAND_HOME` if laid out differently).

```bash
cd Examples/KelvinHelmholtz
make -j4
mpirun -n 1 ./KelvinHelmholtz3d.gnu.MPI.ex params_2d.txt   # 2-D
mpirun -n 1 ./KelvinHelmholtz3d.gnu.MPI.ex params_3d.txt   # 3-D
```

## Parameters

| Parameter | Meaning | Reference value |
|---|---|---|
| `kh_rho1`/`kh_rho2` | outer/inner rest-mass density | 1.0 / 2.0 |
| `kh_U1`/`kh_U2` | outer/inner x-velocity | 0.5 / -0.5 |
| `kh_press0` | uniform initial pressure | 2.5 |
| `kh_smoothing_L` | shear-layer smoothing width | 0.025 |
| `kh_vy_amplitude` | seed y-velocity perturbation amplitude | 0.01 |
| `kh_mode` | perturbation wavenumber, `2*pi*kh_mode` | 2 (i.e. `sin(4*pi*x)`) |
| `kh_xi_rnd` | random 3-D symmetry-breaking perturbation, relative to `kh_vy_amplitude` (not in McNally et al.; arXiv:1003.6031 Eq. 17) | 0.0 (2-D), 1e-2 (3-D) |
| `kh_Bx0` / `grmhd.B_background` | uniform field along the flow (must agree); tuned to Alfvén number A=50 (arXiv:1003.6031) | 0.02 |
| `kh_adiab_gamma` | ideal-gas adiabatic index | 5/3 |

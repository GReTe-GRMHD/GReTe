# Examples/BNS: binary neutron star inspiral on LORENE initial data

A binary neutron star (BNS) inspiral on LORENE Meudon `Bin_NS` initial
data. The run uses a dynamical CCZ4 spacetime, GRMHD with an optional
poloidal seed field, and AMR spheres that follow both stars (NSTracker).

**The evolution code does not need LORENE.** LORENE is used once, by a
separate converter (`Tools/LoreneToAMReX`). The converter evaluates the
initial data on the AMR grid and writes it as an ordinary AMReX
checkpoint. The BNS executable then starts from that checkpoint with
`amr.restart`. This means the evolution builds wherever AMReX and
GRTeclyn build, GPU builds included. A checkpoint can also be converted
on one machine and evolved on another.

## Quick start

### 0. Prerequisites

| needed for | what |
|---|---|
| both builds | a C++17 compiler, MPI, [AMReX](https://github.com/AMReX-Codes/amrex), [GRTeclyn](https://github.com/GRTLCollaboration/GRTeclyn) |
| converter only | LORENE (see [LORENE compatibility](#lorene-compatibility)), FFTW3, GSL, LAPACK/BLAS, gfortran |

By default the makefiles look for `amrex/` and `GRTeclyn/` next to the
GReTe checkout:

```
<root>/
├── amrex/
├── GRTeclyn/
└── GReTe/          # this repository
```

(One directory further up also works.) Otherwise, set `AMREX_HOME` and
`GRTECLYN_HOME`. The converter also needs `LORENE_HOME`, which defaults
to `<root>/LORENE`. Set `FFTW_HOME` and `GSL_HOME` if those libraries
are not on the default library path.

### 1. Build (once)

```bash
cd Examples/BNS
make -j8 USE_MPI=TRUE                                 # -> BNS3d.gnu.MPI.ex (no LORENE)

export LORENE_HOME=/path/to/LORENE                    # expects $LORENE_HOME/Lib/liblorene.a
make -j8 -C ../../Tools/LoreneToAMReX USE_MPI=TRUE    # -> LoreneToAMReX3d.gnu.MPI.ex
```

The converter compiles the same BNS sources with `-DHAVE_LORENE`. It
builds in its own `tmp_build_lorene_to_amrex/`, so the two builds do not
interfere with each other.

### 2. Convert the initial data (once per parameter file)

Run from `Examples/BNS`, because `bns.id_file` is a relative path
(`et_id/G2_I12vs12_D4R33T21_45km.resu`). The file is not in the
repository: download it first (see [`et_id/README.md`](et_id/README.md)):

```bash
(cd et_id && curl -LO https://einsteintoolkit.org/gallery/bns/G2_I12vs12_D4R33T21_45km.resu.xz \
          && unxz G2_I12vs12_D4R33T21_45km.resu.xz)

mpirun -np 8 ../../Tools/LoreneToAMReX/LoreneToAMReX3d.gnu.MPI.ex \
    params_bns_lowres.txt bns.id_checkpoint_only=1 amr.check_file=bns_lowres_id_chk
# -> bns_lowres_id_chk00000/  (AMReX checkpoint + BNSIdMeta), then stops
```

### 3. Evolve

```bash
mpirun -np 8 ./BNS3d.gnu.MPI.ex params_bns_lowres.txt amr.restart=bns_lowres_id_chk00000 \
    > bns_lowres.log
```

Use the **same parameter file in steps 2 and 3**. The checkpoint fixes
the grid hierarchy, and the converter applies the seed magnetic field.
Every parameter file has the exact commands for its own run in its
header. The number of MPI ranks may differ between the two steps.

## Parameter files

| file | physics | grid (finest dx, levels) | end time |
|---|---|---|---|
| `params_bns_lowres.txt` | pure hydro | 0.5 (~20 cells / R_star), 5 levels | 2500 |
| `params_bns_lowres_mhd.txt` | same, ~1e15 G interior seed (`A_b = 1430`) | 0.5, 5 levels | 2500 |
| `params_bns_020.txt` | pure hydro | 0.2 (~52 cells / R_star), 7 levels | 2000 |
| `params_bns_amr_track.txt` | strong seed (`A_b = 1e5`) | 0.25, 7 levels | 100 (short tracking test) |

The orbital period is about 717 in code units (G = c = M_sun = 1). The
stars start at x ≈ ±15.22 and have R_star ≈ 10.3.

## Running: what to expect and what to set

- **EOS.** Gamma and K come from the `.resu` file (`gamma_poly1` /
  `kappa_poly1`). K is converted to code units with
  `LoreneUnits::kappa_si_to_code`. After t = 0 they are read back from
  `<chk>/BNSIdMeta`. Do not set `bns.eos_k` / `bns.eos_gamma`: a value
  that disagrees with the file (e.g. LORENE's raw `kappa_poly1`) aborts.
  `con2prim_gamma_ideal` must match the file's Gamma (2 here).
- **Grid is frozen in the checkpoint.** `amr.n_cell`,
  `geometry.prob_extent`, `amr.max_level`, `amr.blocking_factor` and
  `amr.ref_ratio` must be the same in both steps.
- **Seed field.** The converter applies `seed_field.*`, so the field is
  in the checkpoint. Changing `seed_field.A_b` at the evolution step has
  no effect: convert again instead.
- **Reconstruction.** Use `grmhd.afd_force_minmod = 1`. With WENO(5,3)
  the stellar surfaces blow up within the first step for
  `rho_atmo <= 1e-9`. MINMOD runs down to `1e-13`.
- **Con2prim method.** `grmhd.con2prim_method = kastaun` (default) or
  `noble` (Noble et al. 2006, ported from GRHydro).
- **Atmosphere.** A con2prim failure below `con2prim_rho_strict` is
  reset to the atmosphere, with one summary line per call. A failure
  above it stops the run.
- **Lorenz-gauge damping.** Keep `xi_damping * dt_coarse` below about
  2.5. `xi = 1.5` made Psi grow on level 0. See
  `planning/bns_hydro_mhd_fixes.md` for the MHD fixes and measurements.
- **Star tracking.** With `nstracker.verbose = 1`, every coarse step
  prints `NSTracker: t = ..., stars at (...) and (...)`, relative to the
  domain centre. The tracker state is saved in every checkpoint
  (`<chk>/NSTracker`), so restarts continue tracking.
- **Restarting** a crashed or stopped run works the same way:
  `amr.restart=chk_bns_lowres00400`. `GRMHDAmrLevel::specific_post_restart`
  rebuilds the auxiliary data and recovers the primitives.
- **Starting the evolution build without `amr.restart`** aborts with
  instructions.
- The converter also writes a z = 0 ASCII slice of the initial data,
  `bns_id_slice_z0.asc`. Turn it off with `bns.id_slice_output = 0`.

### Analysis scripts (`analysis/`)

| script | usage |
|---|---|
| `slices.py` | `python analysis/slices.py [run_dir] [var] [half_width]`: z = 0 slices of plotfiles |
| `movie.py` | `python analysis/movie.py [run_dir] [half_width] [pattern]`: movie of the slices |
| `analyze_tracking.py` | `python analysis/analyze_tracking.py [run_dir]`: tracks vs. finest-level grids. Needs the stdout saved as `bns_*.log` and `amr.grid_log = grid_log.txt` |

## Layout

**Evolution and converter (`Examples/BNS/`):**
- `Main_BNS.cpp`: driver. With `bns.id_checkpoint_only = 1` it writes
  the initial-data checkpoint and stops.
- `BNSLevel.{hpp,cpp}`: the AMR level (on top of `GRMHDAmrLevel`). It
  holds the initial data (converter only), the sphere tagging around the
  stars, NSTracker updates, and checkpoint/restart of `BNSIdMeta` and
  `NSTracker`.
- `BNSIdMeta.hpp`: the scalars the evolution needs after t = 0 (EOS
  Gamma and K, half separation, stellar radius). They are stored as
  `<chk>/BNSIdMeta`.
- `NSTracker.hpp`: port of the Einstein Toolkit NSTracker thorn. It moves
  the refinement spheres with the density maximum.
- `SimulationParameters.hpp`, `StateVariables.hpp`: parameters and state
  layout.
- `BNSInitialData.{hpp,cpp}`: fills a level from LORENE, plus the
  optional seed field (converter only).
- `LoreneBinNSData.hpp`, `LoreneBinNSReader.{hpp,cpp}`: the bridge to
  `Lorene::Bin_NS`. Everything that touches LORENE is behind
  `#ifdef HAVE_LORENE`. Without it, the reader throws
  `std::runtime_error`.
- `BNSDecomposition.hpp`: ADM/CCZ4 helpers (`adm_from_lorene`,
  `ccz4_from_adm`, `prim_from_lorene`, ...).
- `ColdPolytropeEOS.hpp`: `P = K rho^Gamma` with cold `eps`.
- `LoreneUnits.hpp`: SI/MKSA → geometric units (ported from
  `Bin_NS.cc:55-74`).
- `et_id/`: where the initial-data file `G2_I12vs12_D4R33T21_45km.resu`
  goes. It is downloaded, not tracked; see `et_id/README.md`.

**Converter build (`Tools/LoreneToAMReX/GNUmakefile`):** the same
sources with `-DHAVE_LORENE` and the LORENE/FFTW/GSL/LAPACK link line.

## Tests

Under `Tests/GRMHD/`:

```bash
Tests/GRMHD/run_bns_decomposition_test.sh      # pure math, no LORENE/AMReX -> ALL TESTS PASSED
Tests/GRMHD/run_lorene_reader_stub_test.sh     # no-LORENE build throws     -> [ ok ] threw runtime_error
Tests/GRMHD/run_ns_tracker_test.sh             # NSTracker logic
LORENE_HOME=/path/to/LORENE \
  Tests/GRMHD/run_lorene_bin_ns_smoke_test.sh  # reads the real file      -> SMOKE TEST PASSED
```

The smoke test skips unless `LORENE_HOME` is set. It reads
`et_id/G2_I12vs12_D4R33T21_45km.resu` (download it first) unless
`BNS_ID_FILE` points elsewhere.

## Licences

`NSTracker.hpp` and the LORENE bridge (`LoreneBinNSReader.cpp`,
`LoreneUnits.hpp`, `BNSDecomposition.hpp`) are derived from GPLv2+
Einstein Toolkit thorns, and the converter links LORENE (GPLv2+). See
`THIRD_PARTY.md` in the repository root.

## LORENE compatibility

A Meudon `Bin_NS` `.resu` file must be read with a LORENE revision that
matches the file's vintage. The LORENE bundled with the Einstein Toolkit
(`Cactus/configs/<config>/scratch/external/LORENE`, OpenMP build) reads
`G2_I12vs12_D4R33T21_45km.resu` correctly. A recent standalone LORENE
aborts on this file inside the `Map_et` radial inversion. This is a
known LORENE producer/consumer incompatibility, not a GReTe bug. The
reader has the `namespace Lorene {}` guard (from `Bin_NS.cc:21-23`), so
it also compiles against older LORENE versions that do not declare the
namespace.

Only the converter is affected: once the checkpoint exists, LORENE is no
longer needed.

## Gallery-file metadata

`G2_I12vs12_D4R33T21_45km.resu`, read with the ET LORENE:

| quantity | value |
|---|---|
| dist | 45 km |
| dist_mass (d_G) | 44.9628 km |
| omega | 1779.4645 rad/s |
| mass1_b = mass2_b | 1.444766 M_sun |
| mass_adm | 2.693939 M_sun |
| angu_mom | 7.390689 G M_sun^2/c |
| stellar radii | ~13.5-15.2 km |
| gamma_poly1 | 2 |
| kappa_poly1 | 0.0332278 (LORENE units; 123.5687 in code units) |

## Unit conventions

LORENE data are in SI/MKSA. The coordinates passed to
`read_lorene_bin_ns` are in km. `LoreneUnits` converts to geometric units
G = c = M_sun = 1, where one code length unit (`coord_unit`) is about
1.4768 km.

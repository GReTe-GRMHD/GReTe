# Examples/BNS: LORENE Bin_NS BNS, Phase 1 reader + Phase 2 Cowling run

## Status

- **Phase 1** (LORENE Bin_NS initial-data reader): implemented and tested.
- **Phase 2** (dynamical spacetime + poloidal seed field, AMR around both
  stars, NSTracker star tracking): runnable; see
  [Running](#running-amr--star-tracking) below. Runnable parameter file:
  `params_bns_amr_track.txt`. (`params.txt` is the older target file and
  does not run.)

Staged design doc: `docs/specs/2026-08-31-bns-gallery-run-staged-design.md`
and `docs/specs/2026-09-01-bns-seed-magnetic-field-port-design.md`.

## Layout

**Under `Examples/BNS/` (Phase 1 sources):**
- `LoreneBinNSData.hpp`: plain struct mirroring LORENE Bin_NS public members (21 vector fields + scalar metadata)
- `ColdPolytropeEOS.hpp`: Gamma-law EOS: `P = K rho^Gamma` with cold `eps`
- `LoreneUnits.hpp`: SI/MKSA → geometric unit conversion, ported verbatim from Bin_NS.cc:55-74
- `BNSDecomposition.hpp`: ADM/CCZ4 helpers: `sym3x3` utilities, `adm_from_lorene`, `ccz4_from_adm`, `adm_from_ccz4`, `prim_from_lorene`
- `LoreneBinNSReader.hpp`: public API (LORENE confined to `.cpp` behind `#ifdef HAVE_LORENE`)
- `LoreneBinNSReader.cpp`: RAII-style bridge to Lorene::Bin_NS; throws `std::runtime_error` if LORENE unavailable

**Test suite (under `Tests/GRMHD/`):**
- `test_bns_decomposition.cpp` + `run_bns_decomposition_test.sh`: pure-math suite (no LORENE, no AMReX): flat-space identity, conformally-flat `chi`, ADM↔CCZ4 round-trip, cold-EOS consistency, unit conversions, atmosphere reset (49 checks)
- `test_lorene_reader_stub.cpp` + `run_lorene_reader_stub_test.sh`: verifies no-LORENE build throws clear error
- `test_lorene_bin_ns_smoke.cpp` + `run_lorene_bin_ns_smoke_test.sh`: LORENE-linked smoke test vs real gallery file `G2_I12vs12_D4R33T21_45km.resu`

## How to test Phase 1

Run these three suites in order:

```bash
Tests/GRMHD/run_bns_decomposition_test.sh
Tests/GRMHD/run_lorene_reader_stub_test.sh
Tests/GRMHD/run_lorene_bin_ns_smoke_test.sh   # needs LORENE_HOME + BNS_ID_FILE
```

Expected output:
- Decomposition: `ALL TESTS PASSED`
- Stub: `[ ok ] threw runtime_error`
- Smoke: `SMOKE TEST PASSED`

## Initial data without LORENE (two-step workflow)

The BNS executable built here does **not** link LORENE (nor FFTW, GSL,
LAPACK or a Fortran runtime): it evolves from an AMReX checkpoint. The
LORENE-linked part lives in `Tools/LoreneToAMReX`, which compiles the same
BNS sources with `-DHAVE_LORENE`, evaluates the initial data on the full
initial AMR hierarchy, writes it as checkpoint `<check_file>00000` and
stops (`bns.id_checkpoint_only = 1`).

```
# build (once)
make -C Examples/BNS                  # LORENE-free evolution code
make -C Tools/LoreneToAMReX           # needs LORENE_HOME (+ FFTW_HOME, GSL_HOME)

# 1. convert (from Examples/BNS, or wherever et_id/ is reachable)
mpirun -np <N> ../../Tools/LoreneToAMReX/LoreneToAMReX3d.gnu.MPI.ex \
    params_bns_lowres.txt bns.id_checkpoint_only=1 amr.check_file=bns_id_chk
# 2. evolve
mpirun -np <N> ./BNS3d.gnu.MPI.ex params_bns_lowres.txt amr.restart=bns_id_chk00000
```

- Every checkpoint (the converter's and the evolution's) carries
  `<chk>/BNSIdMeta`: the EOS (Gamma, K in code units) and the star
  geometry (half separation, stellar radius), which the evolution needs
  after t = 0 (every RHS uses the EOS; `tag_cells` seeds the refinement
  spheres / NSTracker from the positions). See `BNSIdMeta.hpp`.
- The checkpoint freezes the grid hierarchy: `amr.n_cell`,
  `geometry.prob_extent`, `amr.max_level`, `amr.blocking_factor`,
  `amr.ref_ratio` must match between the two steps. The MPI rank count
  may differ.
- After the restart, `GRMHDAmrLevel::specific_post_restart` rebuilds the
  auxiliary MultiFabs and recovers the primitives from the conserved
  state.
- Starting the LORENE-free build without `amr.restart` aborts with these
  instructions.

## LORENE build wiring (Tools/LoreneToAMReX)

`Tools/LoreneToAMReX/GNUmakefile` holds the LORENE flags (it was the
`HAVE_LORENE` block of this directory's GNUmakefile). It builds in
`tmp_build_lorene_to_amrex/`, because its VPATH includes this directory.

**Compatibility note:**  Meudon `Bin_NS` `.resu` files must be read with a LORENE revision matching the file's vintage. The Einstein-Toolkit-bundled LORENE (OpenMP build) reads the gallery file `G2_I12vs12_D4R33T21_45km.resu` correctly and is the smoke test's default. The modern standalone LORENE aborts inside `Map_et` radial inversion on that file; this is a known LORENE producer/consumer incompatibility, not a GReTe bug. The reader carries the `namespace Lorene {}` guard (from `Bin_NS.cc:21-23`) so it also compiles against older LORENE that does not declare the namespace.

## Observed gallery-file metadata

The smoke test runs against the Meudon gallery file `G2_I12vs12_D4R33T21_45km.resu` using the ET LORENE:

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

## Running (AMR + star tracking)

Convert and evolve as above (`params_bns_lowres.txt`: finest dx = 0.5,
5 levels; `params_bns_amr_track.txt`: finest dx = 0.25, 7 levels).

- The EOS comes from the `.resu` file (via `BNSIdMeta`): `gamma_poly1` /
  `kappa_poly1`, K converted to code units with
  `LoreneUnits::kappa_si_to_code`. Setting `bns.eos_k` to LORENE's raw
  `kappa_poly1` (as older parameter files did) aborts with a message.
- `grmhd.afd_force_minmod = 1`: with WENO(5,3) the stellar surfaces blow
  up within the first step for `rho_atmo <= 1e-9`; MINMOD runs down to
  `1e-13`. With WENO, `rho_atmo = 1e-8` runs.
- Con2prim failures below `con2prim_rho_strict` are reset to the
  atmosphere (one summary line per call); failures above it still stop
  the run.
- With `nstracker.verbose = 1` every coarse step prints
  `NSTracker: t = ..., stars at (...) and (...)`; positions are relative
  to the domain centre.

## Unit conventions

LORENE data are stored as SI/MKSA; coordinates passed to `read_lorene_bin_ns` are in km. `LoreneUnits` (ported from `Bin_NS.cc:55-74`) converts to geometric units `G = c = M_sun = 1`. The conversion constant `coord_unit` ≈ 1.4768 km per code length unit.

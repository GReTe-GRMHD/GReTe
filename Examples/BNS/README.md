# Examples/BNS: LORENE Bin_NS BNS, Phase 1 reader + Phase 2 Cowling run

## Status

- **Phase 1** (LORENE Bin_NS initial-data reader): implemented and tested.
- **Phase 2** (Cowling BNS + poloidal seed field): implemented and runnable (see [Phase 2) Cowling BNS + seed field](#phase-2--cowling-bns--seed-field-implemented)
  below. Runnable parameter file: `params_bns_cowling.txt`.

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

## LORENE build wiring (for Phase 2)

When building with LORENE support in Phase 2, add to the GNUmakefile:

```makefile
LORENE_HOME ?= /path/to/LORENE

CXXFLAGS_SPECIAL += -DHAVE_LORENE -fopenmp
CXXFLAGS_SPECIAL += -I$(LORENE_HOME)/Export/C++/Include -I$(LORENE_HOME)/C++/Include
LINK_FLAGS_SPECIAL += -fopenmp

LIBRARIES += -L$(LORENE_HOME)/Lib -llorene_export -llorene -llorenef77 \
             -llapack -lblas -lfftw3 -lgsl -lgslcblas -lgfortran -lm
```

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
| kappa_poly1 | 0.0332278 |

## Unit conventions

LORENE data are stored as SI/MKSA; coordinates passed to `read_lorene_bin_ns` are in km. `LoreneUnits` (ported from `Bin_NS.cc:55-74`) converts to geometric units `G = c = M_sun = 1`. The conversion constant `coord_unit` ≈ 1.4768 km per code length unit.

#!/usr/bin/env bash
# GReTe
# Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
# SPDX-License-Identifier: GPL-3.0-or-later
# Please refer to LICENSE and NOTICE.md in GReTe's root directory.

# LORENE-linked smoke test for the BNS LORENE reader.  Skips (exit 0)
# unless a LORENE build and an ID file are available.
#
#   LORENE_HOME  a LORENE build (no default: the test skips if unset)
#   BNS_ID_FILE  default Examples/BNS/et_id/G2_I12vs12_D4R33T21_45km.resu
#                (download it first, see Examples/BNS/et_id/README.md)
#
# Note: the gallery resu.d files require a LORENE revision matching the
# file's vintage.  The Einstein-Toolkit-bundled LORENE build
# (Cactus/configs/<config>/scratch/external/LORENE, built with OpenMP)
# is known-good for them; the modern
# standalone LORENE aborts in Map_et radial inversion (zerosec) on these
# files.  If the ET scratch tree is cleaned, point LORENE_HOME at a
# compatible build.
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd "${script_dir}/../.." && pwd)"

LORENE_HOME="${LORENE_HOME:-}"
BNS_ID_FILE="${BNS_ID_FILE:-${repo_root}/Examples/BNS/et_id/G2_I12vs12_D4R33T21_45km.resu}"

if [[ ! -f "${LORENE_HOME}/Lib/liblorene.a" ]]; then
    echo "[SKIP] no LORENE build at '${LORENE_HOME}' (set LORENE_HOME)" >&2
    exit 0
fi
if [[ ! -f "${BNS_ID_FILE}" ]]; then
    echo "[SKIP] no BNS ID file at ${BNS_ID_FILE}" >&2
    exit 0
fi

out_bin="$(mktemp -t test_lorene_bin_ns_smoke.XXXXXX)"

# Link line from Lorene/local_settings (FFTW3 branch).  -fopenmp: the
# ET-bundled LORENE archive references GOMP_parallel / omp_* symbols
# (harmless for non-OpenMP builds).
g++ -O2 -Wall -Wextra -g -std=c++20 -fopenmp -DHAVE_LORENE \
    -I "${repo_root}/Examples/BNS" \
    -I "${LORENE_HOME}/Export/C++/Include" \
    -I "${LORENE_HOME}/C++/Include" \
    -o "${out_bin}" \
    "${repo_root}/Tests/GRMHD/test_lorene_bin_ns_smoke.cpp" \
    "${repo_root}/Examples/BNS/LoreneBinNSReader.cpp" \
    -L "${LORENE_HOME}/Lib" \
    -llorene_export -llorene -llorenef77 \
    -llapack -lblas -lfftw3 -lgsl -lgslcblas -lgfortran -lm

set +e
BNS_ID_FILE="${BNS_ID_FILE}" "${out_bin}"
status=$?
set -e
rm -f "${out_bin}"
exit ${status}

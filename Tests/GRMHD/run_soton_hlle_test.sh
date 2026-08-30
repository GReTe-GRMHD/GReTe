#!/usr/bin/env bash
# Builds and runs the standalone SotonHLLE.hpp test. No AMReX build
# required; uses the minimal stand-ins checked in under
# Tests/GRMHD/stub_amrex/. Run from anywhere; paths are resolved relative
# to this script's location.
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd "${script_dir}/../.." && pwd)"

out_bin="$(mktemp -t test_soton_hlle.XXXXXX)"

g++ -O2 -Wall \
    -I "${repo_root}/Tests/GRMHD/stub_amrex" \
    -I "${repo_root}/Source/GRMHD" \
    -o "${out_bin}" \
    "${repo_root}/Tests/GRMHD/test_soton_hlle.cpp"

"${out_bin}"
status=$?
rm -f "${out_bin}"
exit ${status}

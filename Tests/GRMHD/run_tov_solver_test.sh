#!/usr/bin/env bash
# GReTe
# Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
# SPDX-License-Identifier: GPL-3.0-or-later
# Please refer to LICENSE and NOTICE.md in GReTe's root directory.

# Builds and runs the standalone TOV solver tests (Examples/TOV/TOVSolver.hpp).
# No AMReX build required; the solver is double-only. Run from anywhere.
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd "${script_dir}/../.." && pwd)"

out_bin="$(mktemp -t test_tov_solver.XXXXXX)"

g++ -O2 -Wall -Wextra -g -std=c++20 \
    -I "${repo_root}/Examples/TOV" \
    -o "${out_bin}" \
    "${repo_root}/Tests/GRMHD/test_tov_solver.cpp"

set +e
"${out_bin}"
status=$?
set -e
rm -f "${out_bin}"
exit ${status}

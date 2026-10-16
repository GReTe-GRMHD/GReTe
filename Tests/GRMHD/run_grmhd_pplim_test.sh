#!/usr/bin/env bash
# GReTe
# Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
# SPDX-License-Identifier: GPL-3.0-or-later
# Please refer to LICENSE and NOTICE.md in GReTe's root directory.

# Builds and runs Tests/GRMHD/test_grmhd_pplim.cpp: GRMHDPPLim.hpp (the
# density positivity limiter and conserved-state projection ported from
# RAKI) and its use in SotonAFDFluid::add_flux_divergence.
#
# No AMReX build required: the sweep is a pure stencil function, so the
# "grid" is a plain periodic array and the minimal stand-ins checked in
# under Tests/GRMHD/stub_amrex/ suffice.
#
# Built with -DAMREX_DEBUG so the headers' debug-only assertions
# are live during the run as well.
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd "${script_dir}/../.." && pwd)"

out_bin="$(mktemp -t test_grmhd_pplim.XXXXXX)"

g++ -O2 -Wall -Wextra -g -DAMREX_DEBUG \
    -I "${repo_root}/Tests/GRMHD/stub_amrex" \
    -I "${repo_root}/Source/GRMHD" \
    -o "${out_bin}" \
    "${repo_root}/Tests/GRMHD/test_grmhd_pplim.cpp"

set +e
"${out_bin}"
status=$?
set -e
rm -f "${out_bin}"
exit ${status}

#!/usr/bin/env bash
# GReTe
# Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
# SPDX-License-Identifier: GPL-3.0-or-later
# Please refer to LICENSE and NOTICE.md in GReTe's root directory.

# Builds and runs the standalone AFD kernel/sweep design-order test:
# weno_recon_o5 and weno_bz_o5 orders, the correction-drop
# paths, and the order of SotonAFDFluid::add_flux_divergence against an
# analytic reference.  No AMReX build required; uses the minimal stand-ins
# checked in under Tests/GRMHD/stub_amrex/.
# Run from anywhere; paths are resolved relative to this script's location.
#
# Built with -DAMREX_DEBUG so the headers' debug-only assertions
# are live during the run as well.
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd "${script_dir}/../.." && pwd)"

out_bin="$(mktemp -t test_afd_kernel_order.XXXXXX)"

g++ -O2 -Wall -Wextra -g -DAMREX_DEBUG \
    -I "${repo_root}/Tests/GRMHD/stub_amrex" \
    -I "${repo_root}/Source/GRMHD" \
    -o "${out_bin}" \
    "${repo_root}/Tests/GRMHD/test_afd_kernel_order.cpp"

set +e
"${out_bin}"
status=$?
set -e
rm -f "${out_bin}"
exit ${status}

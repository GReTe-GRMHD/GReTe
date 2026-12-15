#!/usr/bin/env bash
# GReTe
# Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
# SPDX-License-Identifier: GPL-3.0-or-later
# Please refer to LICENSE and NOTICE.md in GReTe's root directory.

# Builds and runs Tests/GRMHD/test_con2prim_dispatch.cpp. No AMReX
# or GRTeclyn build required; uses the minimal stand-ins
# checked in under Tests/GRMHD/stub_amrex/.
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd "${script_dir}/../.." && pwd)"

out_bin="$(mktemp -t test_con2prim_dispatch.XXXXXX)"
trap 'rm -f "${out_bin}"' EXIT

g++ -O2 -Wall \
    -I "${repo_root}/Tests/GRMHD/stub_amrex" \
    -I "${repo_root}/Source/GRMHD" \
    -o "${out_bin}" \
    "${script_dir}/test_con2prim_dispatch.cpp"

"${out_bin}"

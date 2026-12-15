#!/usr/bin/env bash
# GReTe
# Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
# SPDX-License-Identifier: GPL-3.0-or-later
# Please refer to LICENSE and NOTICE.md in GReTe's root directory.

set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd "${script_dir}/../.." && pwd)"
out_bin="$(mktemp -t test_grmhd_primitive_output.XXXXXX)"
trap 'rm -f "${out_bin}"' EXIT
g++ -O2 -Wall -Wextra -std=c++17 \
    -I "${repo_root}/Tests/GRMHD/stub_amrex" \
    -I "${repo_root}/Source/GRMHD" \
    -o "${out_bin}" "${script_dir}/test_grmhd_primitive_output.cpp"
"${out_bin}"

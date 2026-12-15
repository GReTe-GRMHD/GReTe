#!/usr/bin/env bash
# GReTe
# Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
# SPDX-License-Identifier: GPL-3.0-or-later
# Please refer to LICENSE and NOTICE.md in GReTe's root directory.

# Builds LoreneBinNSReader.cpp WITHOUT -DHAVE_LORENE and checks the stub
# path throws a clear std::runtime_error (so a LORENE-less build cannot
# silently produce garbage initial data).  No AMReX, no LORENE.
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd "${script_dir}/../.." && pwd)"

out_bin="$(mktemp -t test_lorene_reader_stub.XXXXXX)"

g++ -O2 -Wall -Wextra -g -std=c++20 \
    -I "${repo_root}/Examples/BNS" \
    -o "${out_bin}" \
    "${repo_root}/Tests/GRMHD/test_lorene_reader_stub.cpp" \
    "${repo_root}/Examples/BNS/LoreneBinNSReader.cpp"

set +e
"${out_bin}"
status=$?
set -e
rm -f "${out_bin}"
exit ${status}

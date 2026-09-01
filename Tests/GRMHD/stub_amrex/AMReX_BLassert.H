/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// Minimal stand-in for AMReX_BLassert.H, used only by the standalone test
// in Tests/GRMHD/test_afd_face_geometry.cpp. Not part of GReTe's real
// build. Mirrors AMReX's AMREX_ASSERT semantics (abort on failure) closely
// enough for the admissibility assertions exercised by this test.
#ifndef STUB_AMREX_BLASSERT_H_
#define STUB_AMREX_BLASSERT_H_
#include <cstdio>
#include <cstdlib>
#ifndef AMREX_ASSERT
#define AMREX_ASSERT(cond)                                                   \
    do {                                                                     \
        if (!(cond)) {                                                       \
            std::fprintf(stderr, "AMREX_ASSERT failed: %s at %s:%d\n",       \
                          #cond, __FILE__, __LINE__);                        \
            std::abort();                                                    \
        }                                                                    \
    } while (0)
#endif
#endif

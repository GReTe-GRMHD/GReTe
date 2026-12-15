/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// Minimal stand-in for AMReX_GpuQualifiers.H, used only by the standalone
// test in Tests/GRMHD/test_afd_face_geometry.cpp. Not part of GReTe's real
// build.
#ifndef STUB_AMREX_GPUQUALIFIERS_H_
#define STUB_AMREX_GPUQUALIFIERS_H_
#ifndef AMREX_GPU_DEVICE
#define AMREX_GPU_DEVICE
#endif
#ifndef AMREX_GPU_HOST_DEVICE
#define AMREX_GPU_HOST_DEVICE
#endif
#ifndef AMREX_FORCE_INLINE
#define AMREX_FORCE_INLINE inline
#endif
#endif

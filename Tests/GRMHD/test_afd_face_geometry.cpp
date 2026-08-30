/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// Standalone test for SotonAFDFaceGeometry.hpp; compiles with plain g++
// against the minimal checked-in AMReX stand-ins in Tests/GRMHD/stub_amrex/
// (no built AMReX required). Verifies:
//   1. the /16 pointwise midpoint interpolant achieves ~4th-order convergence
//   2. the /12 cell-average interpolant ((not used by the sweep)) only
//      achieves ~2nd order, proving the two stencils really differ
//   3. the /16 interpolant reproduces a cubic exactly (to ~1e-13 relative)
//   4. the /256 six-point pointwise midpoint interpolant achieves
//      ~6th-order convergence
//   5. the /256 interpolant reproduces a degree-5 polynomial
//      exactly (to ~1e-13 relative)
//
// Build and run (from the GReTe repo root, no scratch setup needed):
//   g++ -O2 -Wall -I Tests/GRMHD/stub_amrex -I Source/GRMHD
//       -o /tmp/test_afd_face_geom Tests/GRMHD/test_afd_face_geometry.cpp
//       && /tmp/test_afd_face_geom
// (join the two lines above into one command; backslash line-continuation
// omitted here to avoid it being read as a multi-line // comment)
// Or simply: Tests/GRMHD/run_afd_face_geometry_test.sh

// GRMHDExternal.hpp is not included directly (it pulls in real AMReX
// headers beyond what Tests/GRMHD/stub_amrex/ stands in for); define the
// minimal GRMetricState struct here instead, matching
// Source/GRMHD/GRMHDExternal.hpp's layout exactly. Its own include guard
// then makes SotonAFDFaceGeometry.hpp's #include "GRMHDExternal.hpp" a
// no-op.
#ifndef GRMHDEXTERNAL_HPP_
#define GRMHDEXTERNAL_HPP_
#include <AMReX_REAL.H>
struct GRMetricState
{
    amrex::Real alpha;
    amrex::Real betax, betay, betaz;
    amrex::Real gxx, gxy, gxz, gyy, gyz, gzz;
};
#endif

#include "SotonAFDFaceGeometry.hpp"

#include <cmath>

using Real = amrex::Real;

// Smooth analytic function used for the order tests.
static Real f(Real x) { return std::sin(1.3 * x) + 0.4 * std::cos(0.7 * x); }

// The stencil weights this test compares:
//   correct (design):  (-1, 9, 9, -1) / 16   [pointwise midpoint, O(h^4)]
//   not used:           (-1, 7, 7, -1) / 12   [cell-average midpoint, O(h^2)]
static Real interp_o16(Real fm1, Real f0, Real fp1, Real fp2)
{
    return SotonAFDFaceGeometry::midpoint_interp_o4(fm1, f0, fp1, fp2);
}

static Real interp_o12_bug(Real fm1, Real f0, Real fp1, Real fp2)
{
    return (-fm1 + 7.0 * f0 + 7.0 * fp1 - fp2) / 12.0;
}

// The sweep-default six-point pointwise midpoint interpolant,
// weights (3, -25, 150, 150, -25, 3) / 256.
static Real interp_o256(Real fm2, Real fm1, Real f0, Real fp1, Real fp2,
                         Real fp3)
{
    return SotonAFDFaceGeometry::midpoint_interp_o6(fm2, fm1, f0, fp1, fp2,
                                                     fp3);
}

// Error of the six-point interpolant at grid spacing h, sampling f at
// offsets -5h/2, -3h/2, -h/2, +h/2, +3h/2, +5h/2 around x0.
static Real error_at_h_o6(Real x0, Real h)
{
    const Real fm2 = f(x0 - 2.5 * h);
    const Real fm1 = f(x0 - 1.5 * h);
    const Real f0 = f(x0 - 0.5 * h);
    const Real fp1 = f(x0 + 0.5 * h);
    const Real fp2 = f(x0 + 1.5 * h);
    const Real fp3 = f(x0 + 2.5 * h);
    const Real approx = interp_o256(fm2, fm1, f0, fp1, fp2, fp3);
    const Real exact = f(x0);
    return std::abs(approx - exact);
}

static Real measure_order_o6(Real x0)
{
    const Real h1 = 0.4;
    const Real h2 = 0.2;
    const Real e1 = error_at_h_o6(x0, h1);
    const Real e2 = error_at_h_o6(x0, h2);
    return std::log(e1 / e2) / std::log(h1 / h2);
}

// Error of a given interpolant at grid spacing h, sampling f at offsets
// -3h/2, -h/2, +h/2, +3h/2 around x0, interpolating to the face at x0.
template <typename Interp>
static Real error_at_h(Interp interp, Real x0, Real h)
{
    const Real fm1 = f(x0 - 1.5 * h);
    const Real f0 = f(x0 - 0.5 * h);
    const Real fp1 = f(x0 + 0.5 * h);
    const Real fp2 = f(x0 + 1.5 * h);
    const Real approx = interp(fm1, f0, fp1, fp2);
    const Real exact = f(x0);
    return std::abs(approx - exact);
}

template <typename Interp>
static Real measure_order(Interp interp, Real x0)
{
    // Use a modest h to stay away from roundoff floor, per plan guidance
    // about small-dx conditioning issues; two-point log-log slope.
    const Real h1 = 0.4;
    const Real h2 = 0.2;
    const Real e1 = error_at_h(interp, x0, h1);
    const Real e2 = error_at_h(interp, x0, h2);
    return std::log(e1 / e2) / std::log(h1 / h2);
}

int main()
{
    const Real x0 = 0.37;

    // --- Test 1: order of the /16 pointwise interpolant ---
    const Real order16 = measure_order(interp_o16, x0);
    std::printf("Measured order, /16 pointwise midpoint interpolant: %.4f\n",
                order16);
    AMREX_ASSERT(order16 >= 3.8);

    // --- Test 2: order of the /12 cell-average interpolant (the bug) ---
    const Real order12 = measure_order(interp_o12_bug, x0);
    std::printf("Measured order, /12 cell-average interpolant (bug): %.4f\n",
                order12);
    AMREX_ASSERT(order12 <= 2.5);

    // --- Test 3: exactness on a cubic polynomial ---
    auto cubic = [](Real x) {
        return 2.0 - 1.5 * x + 0.8 * x * x - 0.3 * x * x * x;
    };
    const Real h = 0.31;
    const Real cm1 = cubic(x0 - 1.5 * h);
    const Real c0 = cubic(x0 - 0.5 * h);
    const Real cp1 = cubic(x0 + 0.5 * h);
    const Real cp2 = cubic(x0 + 1.5 * h);
    const Real approx_cubic = interp_o16(cm1, c0, cp1, cp2);
    const Real exact_cubic = cubic(x0);
    const Real rel_err =
        std::abs(approx_cubic - exact_cubic) / std::abs(exact_cubic);
    std::printf("Cubic exactness, /16 interpolant: relative error = %.3e\n",
                rel_err);
    AMREX_ASSERT(rel_err < 1.0e-13);

    // --- Test 4: order of the /256 six-point pointwise interpolant ---
    const Real order256 = measure_order_o6(x0);
    std::printf(
        "Measured order, /256 six-point pointwise midpoint interpolant: "
        "%.4f\n",
        order256);
    AMREX_ASSERT(order256 >= 5.8);

    // --- Test 5: exactness on a degree-5 polynomial ---
    auto quintic = [](Real x) {
        return 2.0 - 1.5 * x + 0.8 * x * x - 0.3 * x * x * x +
               0.15 * x * x * x * x - 0.05 * x * x * x * x * x;
    };
    const Real qm2 = quintic(x0 - 2.5 * h);
    const Real qm1 = quintic(x0 - 1.5 * h);
    const Real q0 = quintic(x0 - 0.5 * h);
    const Real qp1 = quintic(x0 + 0.5 * h);
    const Real qp2 = quintic(x0 + 1.5 * h);
    const Real qp3 = quintic(x0 + 2.5 * h);
    const Real approx_quintic = interp_o256(qm2, qm1, q0, qp1, qp2, qp3);
    const Real exact_quintic = quintic(x0);
    const Real rel_err_quintic =
        std::abs(approx_quintic - exact_quintic) / std::abs(exact_quintic);
    std::printf(
        "Degree-5 exactness, /256 interpolant: relative error = %.3e\n",
        rel_err_quintic);
    AMREX_ASSERT(rel_err_quintic < 1.0e-13);

    // --- Test 6: face_metric_o4() end-to-end sanity + admissibility assertions ---
    GRMetricState gm1{1.0, 0.01, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0};
    GRMetricState g0{1.01, 0.011, 0.0, 0.0, 1.01, 0.0, 0.0, 1.01, 0.0, 1.01};
    GRMetricState gp1{1.02, 0.012, 0.0, 0.0, 1.02, 0.0, 0.0, 1.02, 0.0, 1.02};
    GRMetricState gp2{1.03, 0.013, 0.0, 0.0, 1.03, 0.0, 0.0, 1.03, 0.0, 1.03};
    GRMetricState face_o4 =
        SotonAFDFaceGeometry::face_metric_o4(gm1, g0, gp1, gp2);
    std::printf("face_metric_o4(): alpha=%.6f, sqrt(gamma)=%.6f\n",
                face_o4.alpha,
                SotonAFDFaceGeometry::face_sqrt_gamma(face_o4));
    AMREX_ASSERT(face_o4.alpha > 0.0);
    AMREX_ASSERT(SotonAFDFaceGeometry::determinant(face_o4) > 0.0);

    // --- Test 7: face_metric() / face_metric_o6() end-to-end sanity ---
    GRMetricState gm2{0.99, 0.009, 0.0, 0.0, 0.99, 0.0, 0.0, 0.99, 0.0, 0.99};
    GRMetricState gp3{1.04, 0.014, 0.0, 0.0, 1.04, 0.0, 0.0, 1.04, 0.0, 1.04};
    GRMetricState face_o6 = SotonAFDFaceGeometry::face_metric(
        gm2, gm1, g0, gp1, gp2, gp3);
    std::printf("face_metric() [o6 default]: alpha=%.6f, sqrt(gamma)=%.6f\n",
                face_o6.alpha,
                SotonAFDFaceGeometry::face_sqrt_gamma(face_o6));
    AMREX_ASSERT(face_o6.alpha > 0.0);
    AMREX_ASSERT(SotonAFDFaceGeometry::determinant(face_o6) > 0.0);

    std::printf("ALL TESTS PASSED\n");
    return 0;
}

#!/usr/bin/env python3
# GReTe
# Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
# SPDX-License-Identifier: GPL-3.0-or-later
# Please refer to LICENSE and NOTICE.md in GReTe's root directory.

"""SymPy derivation of the local partial derivatives used by
Source/GRMHD/SotonAFDJacobian.hpp.

Rationale: M, N, dU/dB, dF/dB and the
metric partials C_m are ~70 closed-form expressions per direction. They are
derived here symbolically and emitted as C++ rather than hand-differentiated.

The symbolic definitions of U_H and F^d_H below are a LITERAL transcription of
Source/GRMHD/SotonHLLE.hpp::state_and_flux (lines 51-101), with the clamp01()
guards omitted (they are inactive on any admissible state, and the Jacobian is
the derivative of the unclamped smooth map).  The gauge rows are
  F^d_Ai  = delta^d_i ( alpha Psi/sqrt(g) - beta^j A_j )
  F^d_Psi = alpha sqrt(g) gamma^{dj} A_j - beta^d Psi.

Output: a single C++ include fragment on stdout (or to the path given as
argv[1]).  It is #include-d by SotonAFDJacobian.hpp between the
BEGIN/END GENERATED markers.  Regenerate with:

    python3 Tests/GRMHD/derive_afd_jacobian.py \
        Source/GRMHD/SotonAFDJacobian_generated.inc
"""

import sys
import sympy as sp

# ---------------------------------------------------------------- symbols ---
rho, eps, vx, vy, vz = sp.symbols("rho eps vx vy vz", positive=False)
Bx, By, Bz = sp.symbols("Bx By Bz")
alpha, betax, betay, betaz = sp.symbols("alpha betax betay betaz")
gxx, gxy, gxz, gyy, gyz, gzz = sp.symbols("gxx gxy gxz gyy gyz gzz")
Gamma = sp.Symbol("Gamma")
Ax, Ay, Az, Psi = sp.symbols("Ax Ay Az Psi")

P_SYMS = [rho, vx, vy, vz, eps]            # primitive vector P
B_SYMS = [Bx, By, Bz]
G_SYMS = [alpha, betax, betay, betaz, gxx, gxy, gxz, gyy, gyz, gzz]  # 10, sec 5.5
UA_SYMS = [Ax, Ay, Az, Psi]

v = [vx, vy, vz]
B = [Bx, By, Bz]
beta = [betax, betay, betaz]
gm = sp.Matrix([[gxx, gxy, gxz], [gxy, gyy, gyz], [gxz, gyz, gzz]])

# determinant, matching SotonHLLE.hpp::determinant term for term
det = (gxx * (gyy * gzz - gyz * gyz)
       - gxy * (gxy * gzz - gyz * gxz)
       + gxz * (gxy * gyz - gyy * gxz))
sqrtg = sp.sqrt(det)
ginv = gm.adjugate().T / det   # symmetric; adjugate of a symmetric matrix

# ------------------------------------------------ U_H and F^d_H (5.1, 5.2) ---
vlow = [sum(gm[i, j] * v[j] for j in range(3)) for i in range(3)]
Blow = [sum(gm[i, j] * B[j] for j in range(3)) for i in range(3)]

v2 = sum(v[i] * vlow[i] for i in range(3))
W = 1 / sp.sqrt(1 - v2)
press = (Gamma - 1) * rho * eps
h = 1 + eps + press / rho                     # = 1 + Gamma*eps, gamma-law
B2 = sum(B[i] * Blow[i] for i in range(3))
Bv = sum(B[i] * vlow[i] for i in range(3))
b2 = B2 / W**2 + Bv**2
pstar = press + b2 / 2
Q = rho * h * W**2 + B2

D = sqrtg * rho * W
S = [sqrtg * (Q * vlow[i] - Bv * Blow[i]) for i in range(3)]
tau = sqrtg * (rho * h * W**2 + B2 - pstar) - D

U_H = [D, S[0], S[1], S[2], tau]


def flux_H(d):
    vhat = alpha * v[d] - beta[d]
    b0 = W * Bv / alpha
    bcov = [Blow[i] / W + W * Bv * vlow[i] for i in range(3)]
    BdW = B[d] / W
    F = [D * vhat]
    for m in range(3):
        f = S[m] * vhat - sqrtg * alpha * BdW * bcov[m]
        if m == d:
            f += sqrtg * alpha * pstar
        F.append(f)
    F.append(tau * vhat + sqrtg * alpha * pstar * v[d]
             - sqrtg * alpha**2 * b0 * BdW)
    return F


def flux_A(d):
    """Vector-potential / Psi flux rows."""
    A = [Ax, Ay, Az]
    gauge = alpha * Psi / sqrtg - sum(beta[j] * A[j] for j in range(3))
    F = [gauge if i == d else sp.Integer(0) for i in range(3)]
    F.append(alpha * sqrtg * sum(ginv[d, j] * A[j] for j in range(3))
             - beta[d] * Psi)
    return F


# ------------------------------------------------------------ code output ---
def emit(assignments, out):
    """CSE a list of (lhs_string, sympy_expr) and print C++ for it."""
    lhs = [a[0] for a in assignments]
    exprs = [sp.together(a[1]) for a in assignments]
    repl, reduced = sp.cse(exprs, optimizations="basic",
                           symbols=sp.numbered_symbols("t"))
    for sym, e in repl:
        out.append("        const amrex::Real %s = %s;"
                   % (sym, sp.cxxcode(e, standard="c++17")))
    for name, e in zip(lhs, reduced):
        out.append("        %s = %s;" % (name, sp.cxxcode(e, standard="c++17")))


def hydro_block(d, out):
    F = flux_H(d)
    asg = []
    for r in range(5):
        for c, s in enumerate(P_SYMS):
            asg.append(("M[%d][%d]" % (r, c), sp.diff(U_H[r], s)))
    for r in range(5):
        for c, s in enumerate(P_SYMS):
            asg.append(("N[%d][%d]" % (r, c), sp.diff(F[r], s)))
    for r in range(5):
        for c, s in enumerate(B_SYMS):
            asg.append(("dUdB[%d][%d]" % (r, c), sp.diff(U_H[r], s)))
    for r in range(5):
        for c, s in enumerate(B_SYMS):
            asg.append(("dFdB[%d][%d]" % (r, c), sp.diff(F[r], s)))
    for r in range(5):
        for c, s in enumerate(G_SYMS):
            asg.append(("dUdg[%d][%d]" % (r, c), sp.diff(U_H[r], s)))
    for r in range(5):
        for c, s in enumerate(G_SYMS):
            asg.append(("dFdg[%d][%d]" % (r, c), sp.diff(F[r], s)))
    emit(asg, out)


def gauge_block(d, out):
    F = flux_A(d)
    asg = []
    for r in range(4):
        for c, s in enumerate(G_SYMS):
            asg.append(("dFAdg[%d][%d]" % (r, c), sp.diff(F[r], s)))
    for r in range(4):
        for c, s in enumerate(UA_SYMS):
            asg.append(("dFAdUA[%d][%d]" % (r, c), sp.diff(F[r], s)))
    emit(asg, out)


HEADER = """/* GReTe
 * Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Please refer to LICENSE and NOTICE.md in GReTe's root directory.
 */

// ==== BEGIN GENERATED (Tests/GRMHD/derive_afd_jacobian.py) ====
// DO NOT EDIT BY HAND.  Regenerate with
//   python3 Tests/GRMHD/derive_afd_jacobian.py Source/GRMHD/SotonAFDJacobian_generated.inc
// Symbolic source: SotonHLLE.hpp::state_and_flux (hydro U_H, F^d_H) and
// the gauge flux rows F^d_A, F^d_Psi.  Metric parameter order (index 0..9):
//   alpha, betax, betay, betaz, gxx, gxy, gxz, gyy, gyz, gzz
// Primitive order P = (rho, vx, vy, vz, eps).
"""

FOOTER = "// ==== END GENERATED ====\n"


def main():
    out = [HEADER]
    out.append("""
//! All local partial derivatives of the HYDRO sector, at fixed everything
//! else.  M = dU_H/dP, N = dF^dir_H/dP; dUdB/dFdB the B^i
//! partials at fixed P (local factor of block (2)); dUdg/dFdg the metric
//! partials at fixed P (d sqrt(g)/d gamma_ij retained).
AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
soton_afd_hydro_partials(const GRMHDPrimState &prim, const GRMetricState &met,
                         int dir, amrex::Real adiabatic_gamma,
                         amrex::Real M[5][5], amrex::Real N[5][5],
                         amrex::Real dUdB[5][3], amrex::Real dFdB[5][3],
                         amrex::Real dUdg[5][10], amrex::Real dFdg[5][10])
{
    const amrex::Real Gamma = adiabatic_gamma;
    const amrex::Real rho = prim.rho;
    const amrex::Real eps = prim.eps;
    const amrex::Real vx = prim.velx;
    const amrex::Real vy = prim.vely;
    const amrex::Real vz = prim.velz;
    const amrex::Real Bx = prim.Bx;
    const amrex::Real By = prim.By;
    const amrex::Real Bz = prim.Bz;
    const amrex::Real alpha = met.alpha;
    const amrex::Real betax = met.betax;
    const amrex::Real betay = met.betay;
    const amrex::Real betaz = met.betaz;
    const amrex::Real gxx = met.gxx;
    const amrex::Real gxy = met.gxy;
    const amrex::Real gxz = met.gxz;
    const amrex::Real gyy = met.gyy;
    const amrex::Real gyz = met.gyz;
    const amrex::Real gzz = met.gzz;
    SOTON_AFD_TOUCH(Gamma); SOTON_AFD_TOUCH(rho); SOTON_AFD_TOUCH(eps);
    SOTON_AFD_TOUCH(vx); SOTON_AFD_TOUCH(vy); SOTON_AFD_TOUCH(vz);
    SOTON_AFD_TOUCH(Bx); SOTON_AFD_TOUCH(By); SOTON_AFD_TOUCH(Bz);
    SOTON_AFD_TOUCH(alpha); SOTON_AFD_TOUCH(betax); SOTON_AFD_TOUCH(betay);
    SOTON_AFD_TOUCH(betaz); SOTON_AFD_TOUCH(gxx); SOTON_AFD_TOUCH(gxy);
    SOTON_AFD_TOUCH(gxz); SOTON_AFD_TOUCH(gyy); SOTON_AFD_TOUCH(gyz);
    SOTON_AFD_TOUCH(gzz);
""")
    for d in range(3):
        out.append("    %sif (dir == %d)\n    {" % ("" if d == 0 else "else ", d))
        hydro_block(d, out)
        out.append("    }")
    out.append("}\n")

    out.append("""
//! Metric partials of the four GAUGE flux rows at fixed U_A, and
//! the closed-form 4x4 block (4) dF_A/dU_A derived from the
//! same expressions rather than re-typed.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
soton_afd_gauge_partials(const GRMetricState &met, int dir,
                         const amrex::Real A[3], amrex::Real Psi_in,
                         amrex::Real dFAdg[4][10], amrex::Real dFAdUA[4][4])
{
    const amrex::Real Ax = A[0];
    const amrex::Real Ay = A[1];
    const amrex::Real Az = A[2];
    const amrex::Real Psi = Psi_in;
    const amrex::Real alpha = met.alpha;
    const amrex::Real betax = met.betax;
    const amrex::Real betay = met.betay;
    const amrex::Real betaz = met.betaz;
    const amrex::Real gxx = met.gxx;
    const amrex::Real gxy = met.gxy;
    const amrex::Real gxz = met.gxz;
    const amrex::Real gyy = met.gyy;
    const amrex::Real gyz = met.gyz;
    const amrex::Real gzz = met.gzz;
    SOTON_AFD_TOUCH(Ax); SOTON_AFD_TOUCH(Ay); SOTON_AFD_TOUCH(Az);
    SOTON_AFD_TOUCH(Psi); SOTON_AFD_TOUCH(alpha);
    SOTON_AFD_TOUCH(betax); SOTON_AFD_TOUCH(betay); SOTON_AFD_TOUCH(betaz);
    SOTON_AFD_TOUCH(gxx); SOTON_AFD_TOUCH(gxy); SOTON_AFD_TOUCH(gxz);
    SOTON_AFD_TOUCH(gyy); SOTON_AFD_TOUCH(gyz); SOTON_AFD_TOUCH(gzz);
""")
    for d in range(3):
        out.append("    %sif (dir == %d)\n    {" % ("" if d == 0 else "else ", d))
        gauge_block(d, out)
        out.append("    }")
    out.append("}\n")
    out.append(FOOTER)

    text = "\n".join(out)
    if len(sys.argv) > 1:
        with open(sys.argv[1], "w") as f:
            f.write(text)
        sys.stderr.write("wrote %s (%d lines)\n"
                         % (sys.argv[1], text.count("\n") + 1))
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()

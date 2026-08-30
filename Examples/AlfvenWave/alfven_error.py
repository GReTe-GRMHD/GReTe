#!/usr/bin/env python3
# GReTe
# Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
# SPDX-License-Identifier: GPL-3.0-or-later
# Please refer to LICENSE and NOTICE.md in GReTe's root directory.

"""L1/L-inf error of the CP Alfven wave against its analytic solution.

The ECHO circularly-polarized Alfven wave is an exact non-linear solution
that translates rigidly along +x at the Alfven speed v_A, so the analytic
vector potential at time t is the t = 0 profile shifted by v_A * t:

    A_y(x, t) = -(eta*B0/k) cos(k (x - v_A t))
    A_z(x, t) = -(eta*B0/k) sin(k (x - v_A t))

Usage:
    fextract.gnu.ex -d 0 -v "Avecy Avecz" -s slice.txt plots/pltNNNNN
    python3 alfven_error.py slice.txt

Compare the printed L1 across resolutions: doubling the resolution should
divide the error by 2^p, where p is the convergence order.

NOTE: do not use max(|A|) from fextrema as an amplitude diagnostic. The
grid samples the profile at cell centres, so the largest sampled value
drifts between cos(k dx/2) and 1 purely according to where the peak happens
to fall relative to a cell centre, an apparent 'amplitude growth' of
order (k dx)^2/2 that is a sampling artefact, not a property of the
solution.
"""
import math
import sys

# Must match Examples/AlfvenWave/params.txt.
RHO0, P0, B0, ETA, GAMMA, K = 1.0, 1.0, 1.0, 1.0, 1.333333333333, 1


def scon_amplitude():
    """C in  scon_y = C cos(phi),  scon_z = C sin(phi).

    The transverse momentum density of the CP wave, in flat space
    (sqrt(gamma) = alpha = 1, beta = 0):

        scon_i = (rho h + b^2) W^2 v_i - alpha b^t b_i

    Every scalar in it (W, b^2, b^t, B.v) is constant over the wave, because
    B.v = -v_A eta^2 B0 and v^2 = v_A^2 eta^2 carry no phase; only v_i and
    b_i do. Cross-checked against the t = 0 plotfile, whose conserved state
    is produced independently by the code's prim2con: this gives
    |C| * max|cos| = 2.618006 * 0.99518 = 2.60543, matching the 2.6054274396
    that fextrema reports for scony at N = 32.
    """
    vA = alfven_speed()
    h = 1.0 + GAMMA / (GAMMA - 1.0) * P0 / RHO0
    w = 1.0 / math.sqrt(1.0 - vA * vA * ETA * ETA)
    b_dot_v = -vA * ETA * ETA * B0
    b2 = B0 * B0 * (1.0 + ETA * ETA) / (w * w) + b_dot_v * b_dot_v
    bt = w * b_dot_v
    return -(RHO0 * h + b2) * w * w * vA * ETA - bt * w * ETA * B0


def alfven_speed():
    """v_A, transcribed from AlfvenWaveInitialData's constructor."""
    h = 1.0 + GAMMA / (GAMMA - 1.0) * P0 / RHO0
    denom = RHO0 * h + B0 * B0 * (1.0 + ETA * ETA)
    ratio = 2.0 * ETA * B0 * B0 / denom
    return math.sqrt((B0 * B0 / denom) / (0.5 * (1.0 + math.sqrt(1.0 - ratio * ratio))))


def read_slice(path):
    """Parse an fextract slice: returns (time, xs, A_y, A_z)."""
    time = None
    xs, ays, azs = [], [], []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                if "time" in line:
                    time = float(line.split("=")[1])
                continue
            if not line.strip():
                continue
            cols = line.split()
            xs.append(float(cols[0]))
            ays.append(float(cols[1]))
            azs.append(float(cols[2]))

    if time is None:
        raise ValueError("no '# time =' line found in " + path)
    return time, xs, ays, azs


def errors(path, quantity="avec"):
    """L1 and L-inf of (A_y, A_z) against the analytic solution.

    Returns (n_cells, time, l1, linf).  The analytic solution is evaluated at
    the slice's own time, read from the file header; runs overshoot
    stop_time by a fraction of a step and the overshoot differs between
    resolutions, so a common nominal time would measure the overshoot rather
    than the discretisation error.
    """
    time, xs, ays, azs = read_slice(path)

    vA = alfven_speed()
    shift = vA * time
    if quantity == "avec":
        # A_y = -(eta B0/k) cos(phi),  A_z = -(eta B0/k) sin(phi)
        amp = -ETA * B0 / K
    elif quantity == "scon":
        amp = scon_amplitude()
    else:
        raise ValueError("quantity must be 'avec' or 'scon'")

    n = len(xs)
    l1 = linf = 0.0
    for x, ay, az in zip(xs, ays, azs):
        phase = K * (x - shift)
        err_y = ay - amp * math.cos(phase)
        err_z = az - amp * math.sin(phase)
        e = math.hypot(err_y, err_z)
        l1 += e
        linf = max(linf, e)
    l1 /= n
    return n, time, l1, linf


def main(path):
    n, time, l1, linf = errors(path)
    print(f"file      {path}")
    print(f"N         {n}")
    print(f"time      {time:.10f}   (v_A = {alfven_speed():.10f})")
    print(f"L1        {l1:.6e}")
    print(f"Linf      {linf:.6e}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])

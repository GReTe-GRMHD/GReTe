#!/usr/bin/env python3
# GReTe
# Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
# SPDX-License-Identifier: GPL-3.0-or-later
# Please refer to LICENSE and NOTICE.md in GReTe's root directory.

"""Gravitational-wave strain from the Psi4 mode files written by GRTeclyn's
Weyl extraction (WeylExtraction / SphericalExtraction).

Input: one mode file, e.g. weyl_extraction_mode_22.dat, as written with
`weyl_extraction.enabled = true`: comment lines start with '#', the second
one lists the radii ("# r = 100.0 100.0 150.0 150.0 ..."); every data line
is  t  Re(r Psi4_lm)(r1)  Im(r Psi4_lm)(r1)  Re(...)(r2)  Im(...)(r2) ...
Duplicate times left by restarts are dropped (the last value is kept).

Strain by fixed-frequency integration (FFI, Reisswig & Pollney 2011,
CQG 28 195015): with Psi4 = d^2/dt^2 (h_+ - i h_x),
    h~(f) = - Psi4~(f) / (2 pi max(|f|, f0))^2 ,
which suppresses the secular drift of a plain double time integral. f0
must lie below the lowest physical frequency of the mode: by default
f0 = 0.75 |m| / P_orb, with P_orb = --orbital-period (717 M_sun for the
BNS example's initial data). Give --f0 directly for other runs.

Time axis: retarded time u = t - r_*, with r_* = r + 2M ln(r/(2M) - 1)
if --mass M (ADM mass) is given, else u = t - r. The first --junk units
of u (initial-data junk radiation) are cut before the FFI.

Examples:
  python scripts/plot_gw_strain.py data/weyl_extraction_mode_22.dat
  python scripts/plot_gw_strain.py run_dir --mode 2 2 --mass 2.7 --cgs
  python scripts/plot_gw_strain.py run_dir --radius 150 --distance-mpc 40

Writes <file>_strain.png and <file>_strain.txt (u, then Re/Im of r h / M
per radius, or h itself with --distance-mpc) next to the input file
(or in --out).
"""
import argparse
import os
import re
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

MSUN_MS = 4.925490947e-3   # G M_sun / c^3 in ms
MSUN_M = 1476.625038       # G M_sun / c^2 in m
MPC_M = 3.0856775814913673e22


def read_modes(path):
    """Return t[n], radii[k], psi4[n, k] (complex, r * Psi4_lm)."""
    radii = None
    rows = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s.startswith("#"):
                m = re.search(r"\br\s*=\s*(.*)$", s)
                if m and radii is None:
                    vals = np.array(m.group(1).split(), float)
                    radii = vals[::2]  # each radius is listed for Re and Im
                continue
            rows.append(np.array(s.split(), float))
    if not rows:
        sys.exit(f"{path}: no data lines")
    ncol = min(len(r) for r in rows)
    data = np.array([r[:ncol] for r in rows])
    if (ncol - 1) % 2:
        sys.exit(f"{path}: expected t followed by Re/Im pairs, got {ncol} columns")
    nr = (ncol - 1) // 2
    if radii is None or len(radii) != nr:
        print(f"warning: radii not found in the header of {path}; using 1..{nr}", file=sys.stderr)
        radii = np.arange(1, nr + 1, dtype=float)
    t = data[:, 0]
    # drop duplicate times from restarts: keep the last occurrence
    _, idx = np.unique(t[::-1], return_index=True)
    keep = np.sort(len(t) - 1 - idx)
    data = data[keep]
    t = data[:, 0]
    psi4 = data[:, 1::2] + 1j * data[:, 2::2]
    return t, radii, psi4


def tortoise(r, mass):
    if not mass:
        return r
    return r + 2 * mass * np.log(r / (2 * mass) - 1)


def ffi(t, psi4, f0, taper):
    """Fixed-frequency integration of a uniformly sampled complex signal."""
    n = len(t)
    dt = t[1] - t[0]
    w = np.ones(n)
    nt = int(taper * n)
    if nt > 1:  # half-Hann taper at both ends, against FFT edge ringing
        ramp = 0.5 * (1 - np.cos(np.pi * np.arange(nt) / nt))
        w[:nt] = ramp
        w[-nt:] = ramp[::-1]
    f = np.fft.fftfreq(n, dt)
    denom = (2 * np.pi * np.maximum(np.abs(f), f0)) ** 2
    return np.fft.ifft(-np.fft.fft(psi4 * w) / denom)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog=__doc__.split("\n\n", 1)[1])
    ap.add_argument("path", help="mode file, or a directory that contains it")
    ap.add_argument("--mode", type=int, nargs=2, default=[2, 2], metavar=("L", "M"),
                    help="mode to read when PATH is a directory (default 2 2)")
    ap.add_argument("--prefix", default="weyl_extraction_mode_",
                    help="mode file prefix (weyl_extraction.integral_file_prefix)")
    ap.add_argument("--radius", type=float, action="append",
                    help="extraction radius to plot (repeatable; default: all)")
    ap.add_argument("--f0", type=float, help="FFI cut-off frequency in 1/M_sun")
    ap.add_argument("--orbital-period", type=float, default=717.0,
                    help="initial orbital period in M_sun for the default f0 (default 717)")
    ap.add_argument("--mass", type=float, help="ADM mass for the tortoise coordinate (default: u = t - r)")
    ap.add_argument("--junk", type=float, default=100.0,
                    help="cut the first JUNK units of retarded time (default 100)")
    ap.add_argument("--taper", type=float, default=0.02,
                    help="fraction of the series tapered at each end before the FFT (default 0.02)")
    ap.add_argument("--cgs", action="store_true", help="time in ms and frequency in kHz")
    ap.add_argument("--distance-mpc", type=float,
                    help="source distance: plot the dimensionless strain h instead of r h / M")
    ap.add_argument("--out", help="output directory (default: next to the mode file)")
    a = ap.parse_args()

    l, m = a.mode
    path = a.path
    if os.path.isdir(path):
        path = os.path.join(path, f"{a.prefix}{l}{m}.dat")
    if not os.path.isfile(path):
        sys.exit(f"{path}: not found")
    mm = re.search(r"(\d)(-?\d)\.dat$", os.path.basename(path))
    if mm and not os.path.isdir(a.path):
        l, m = int(mm.group(1)), int(mm.group(2))
    f0 = a.f0
    if f0 is None:
        if m == 0:
            sys.exit("m = 0: give --f0")
        f0 = 0.75 * abs(m) / a.orbital_period
    t, radii, psi4 = read_modes(path)
    sel = range(len(radii))
    if a.radius:
        sel = [int(np.argmin(np.abs(radii - r))) for r in a.radius]

    out_dir = a.out or os.path.dirname(os.path.abspath(path))
    os.makedirs(out_dir, exist_ok=True)
    base = os.path.join(out_dir, os.path.splitext(os.path.basename(path))[0] + "_strain")

    tunit, tlab = (MSUN_MS, "ms") if a.cgs else (1.0, r"M$_\odot$")
    funit, flab = (1.0 / (MSUN_MS * 1e-3) / 1e3, "kHz") if a.cgs else (1.0, r"1/M$_\odot$")
    scale, hlab = (1.0, r"$r\,h/M_\odot$")
    if a.distance_mpc:
        scale = MSUN_M / (a.distance_mpc * MPC_M)
        hlab = rf"$h$ at {a.distance_mpc:g} Mpc"

    fig, axs = plt.subplots(3, 1, figsize=(9, 9), sharex=True,
                            gridspec_kw={"height_ratios": [2, 1, 1]})
    table = []
    fplot = []
    print(f"{os.path.basename(path)}: l = {l}, m = {m}, {len(t)} samples, "
          f"t = {t[0]:g} .. {t[-1]:g}, f0 = {f0:.4g} /M_sun, radii {list(radii)}")
    for k in sel:
        r = radii[k]
        u = t - tortoise(r, a.mass)
        good = (np.isfinite(psi4[:, k].real) & np.isfinite(psi4[:, k].imag)
                & (u >= u[0] + a.junk))
        if good.sum() < 16:
            print(f"  r = {r:g}: fewer than 16 samples after the junk cut, skipped")
            continue
        uu, ps = u[good], psi4[good, k]
        # uniform resampling (coarse steps can vary slightly after restarts)
        du = np.median(np.diff(uu))
        ug = np.arange(uu[0], uu[-1] + 0.5 * du, du)
        psg = np.interp(ug, uu, ps.real) + 1j * np.interp(ug, uu, ps.imag)
        h = ffi(ug, psg, f0, a.taper)          # = r (h_+ - i h_x), in M_sun
        hp, hx = h.real * scale, -h.imag * scale
        amp = np.abs(h) * scale
        phase = np.unwrap(np.angle(h))
        freq = -np.gradient(phase, ug) / (2 * np.pi)   # h ~ A e^{-i phi}
        lab = f"r = {r:g}"
        col = f"C{len(table) % 10}"
        axs[0].plot(ug * tunit, hp, lw=0.9, color=col, label=rf"$h_+$, {lab}")
        axs[0].plot(ug * tunit, hx, lw=0.6, ls="--", color=col, label=rf"$h_\times$, {lab}")
        axs[1].plot(ug * tunit, amp, lw=0.9, color=col, label=lab)
        axs[2].plot(ug * tunit, freq * funit, lw=0.9, color=col, label=lab)
        table.append((r, ug, hp, hx))
        fplot.append(freq[amp > 0.05 * amp.max()])
        imax = int(np.argmax(amp))
        print(f"  r = {r:g}: max |h| = {amp[imax]:.4e} at u = {ug[imax]:.1f}"
              f" ({ug[imax] * MSUN_MS:.3f} ms), f there = {freq[imax]:.4g} /M_sun"
              f" ({freq[imax] / (MSUN_MS * 1e-3) / 1e3:.3f} kHz)")
    if not table:
        sys.exit("nothing to plot")
    axs[0].set_ylabel(hlab)
    axs[0].legend(fontsize=7, ncol=2)
    axs[0].set_title(f"(l, m) = ({l}, {m}) strain from Psi4 (FFI, f0 = {f0:.3g}/M$_\\odot$)")
    axs[1].set_ylabel("|h| " + ("" if a.distance_mpc else r"($r\,h/M_\odot$)"))
    axs[2].set_ylabel(f"f$_{{GW}}$ [{flab}]")
    fall = np.concatenate(fplot)
    fall = fall[np.isfinite(fall)]
    if fall.size:
        axs[2].set_ylim(0, 1.2 * np.percentile(fall, 99) * funit)
    axs[2].set_xlabel(("u = t - r$_*$" if a.mass else "u = t - r") + f" [{tlab}]")
    for ax in axs:
        ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(base + ".png", dpi=130)
    print("wrote", base + ".png")

    # text table on the first radius's grid (others interpolated onto it)
    u0 = table[0][1]
    cols = [u0]
    head = "u"
    for r, ug, hp, hx in table:
        cols += [np.interp(u0, ug, hp, left=np.nan, right=np.nan),
                 np.interp(u0, ug, hx, left=np.nan, right=np.nan)]
        head += f"  h_plus(r={r:g})  h_cross(r={r:g})"
    np.savetxt(base + ".txt", np.column_stack(cols),
               header=f"(l,m)=({l},{m}); f0={f0:g}; " + ("h" if a.distance_mpc else "r h / M_sun")
               + "; u in M_sun\n" + head)
    print("wrote", base + ".txt")


if __name__ == "__main__":
    main()

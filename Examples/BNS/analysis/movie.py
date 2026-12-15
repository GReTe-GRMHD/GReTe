#!/usr/bin/env python3
# GReTe
# Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
# SPDX-License-Identifier: GPL-3.0-or-later
# Please refer to LICENSE and NOTICE.md in GReTe's root directory.

"""2D (z = 0) rest-mass density movie from AMReX plotfiles.

The plotfiles hold conserved variables only, so the primitive rest-mass
density rho is recovered pointwise on the slice:
  sqrt(gamma) = chi^(-3/2)   (CCZ4, det h = 1),  gamma^ij = chi h^ij
  D, S_i, tau  = dens, scon_i, tau divided by sqrt(gamma)
  ideal gas Gamma = 2: solve for p with v^2 = S^2/(tau+D+p)^2,
  W = 1/sqrt(1-v^2), rho = D/W, eps = (tau + D(1-W) + p(1-W^2))/(D W),
  p = (Gamma-1) rho eps   (bisection, vectorised)
Every level is composited onto the finest resolution in a window.
Usage: python movie.py [run_dir] [half_width] [pattern]
Writes frames_rho/frame_XXXX.png (encode with ffmpeg).
"""
import glob
import os
import re
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

RUN = sys.argv[1] if len(sys.argv) > 1 else "."
HW = float(sys.argv[2]) if len(sys.argv) > 2 else 50.0
PAT = sys.argv[3] if len(sys.argv) > 3 else "plt_bns_lowres[0-9]*"
GAMMA = 2.0
RHO_ATMO = 1.0e-10
CU_TO_MS = 4.925490947e-3  # 1 M_sun in ms
RHO_CU_TO_CGS = 6.176269e17  # 1 M_sun^-2 (G=c=1) in g/cm^3
VARS = ["chi", "h11", "h12", "h13", "h22", "h23", "h33", "dens", "sconx", "scony", "sconz", "tau"]


def read_header(pf):
    L = open(os.path.join(pf, "Header")).read().split("\n")
    i = 1
    nvar = int(L[i]); i += 1
    names = L[i:i + nvar]; i += nvar
    i += 1
    time = float(L[i]); i += 1
    finest = int(L[i]); i += 1
    plo = np.array(L[i].split(), float); i += 1
    phi = np.array(L[i].split(), float); i += 1
    i += 3
    dxs = []
    for _ in range(finest + 1):
        dxs.append(float(L[i].split()[0])); i += 1
    return names, time, finest, plo, phi, dxs


def read_level_slice(pf, lev, comps, kz):
    """Yield (lo, hi, {comp: 2D array at global k = kz}) for boxes containing kz."""
    h = open(os.path.join(pf, f"Level_{lev}", "Cell_H")).read()
    boxes = re.findall(r"\(\((-?\d+),(-?\d+),(-?\d+)\) \((-?\d+),(-?\d+),(-?\d+)\) \(0,0,0\)\)", h)
    fods = re.findall(r"FabOnDisk: (\S+) (\d+)", h)
    for b, (fname, off) in zip(boxes, fods):
        lo = np.array(b[:3], int)
        hi = np.array(b[3:], int)
        if not (lo[2] <= kz <= hi[2]):
            continue
        shape = hi - lo + 1
        n = int(np.prod(shape))
        nxy = shape[0] * shape[1]
        out = {}
        with open(os.path.join(pf, f"Level_{lev}", fname), "rb") as f:
            f.seek(int(off))
            f.readline()
            start = f.tell()
            for c in comps:
                f.seek(start + (c * n + (kz - lo[2]) * nxy) * 8)
                a = np.fromfile(f, dtype="<f8", count=nxy)
                out[c] = a.reshape(shape[1], shape[0]).T  # [i, j]
        yield lo, hi, out


def composite(pf):
    names, time, finest, plo, phi, dxs = read_header(pf)
    comps = [names.index(v) for v in VARS]
    centre = 0.5 * (plo + phi)
    dxf = dxs[finest]
    n = int(round(2 * HW / dxf))
    img = {c: np.full((n, n), np.nan) for c in comps}
    for lev in range(finest + 1):
        dx = dxs[lev]
        r = int(round(dx / dxf))
        kz = int(np.floor((centre[2] - plo[2]) / dx))
        for lo, hi, arrs in read_level_slice(pf, lev, comps, kz):
            x0 = plo[0] + lo[0] * dx - centre[0]
            y0 = plo[1] + lo[1] * dx - centre[1]
            i0 = int(round((x0 + HW) / dxf))
            j0 = int(round((y0 + HW) / dxf))
            for c in comps:
                s = np.repeat(np.repeat(arrs[c], r, 0), r, 1)
                ii = slice(max(i0, 0), min(i0 + s.shape[0], n))
                jj = slice(max(j0, 0), min(j0 + s.shape[1], n))
                if ii.start >= ii.stop or jj.start >= jj.stop:
                    continue
                img[c][ii, jj] = s[ii.start - i0:ii.stop - i0, jj.start - j0:jj.stop - j0]
    return time, [img[c] for c in comps]


def rest_mass_density(chi, h11, h12, h13, h22, h23, h33, dens, sx, sy, sz, tau):
    chi = np.maximum(chi, 1e-6)
    sqrtg = chi ** -1.5
    # inverse of the unit-determinant conformal metric = its adjugate
    i11 = h22 * h33 - h23 * h23
    i12 = h13 * h23 - h12 * h33
    i13 = h12 * h23 - h13 * h22
    i22 = h11 * h33 - h13 * h13
    i23 = h12 * h13 - h11 * h23
    i33 = h11 * h22 - h12 * h12
    D = dens / sqrtg
    t = tau / sqrtg
    S2 = chi * (i11 * sx * sx + i22 * sy * sy + i33 * sz * sz
                + 2 * (i12 * sx * sy + i13 * sx * sz + i23 * sy * sz)) / sqrtg**2
    D = np.maximum(D, 1e-30)
    t = np.maximum(t, 0.0)

    def f(p):
        E = t + D + p
        v2 = np.clip(S2 / E**2, 0.0, 1 - 1e-12)
        W = 1 / np.sqrt(1 - v2)
        rho = D / W
        eps = (t + D * (1 - W) + p * (1 - W * W)) / (D * W)
        return p - (GAMMA - 1) * rho * eps, rho

    lo = np.maximum(np.sqrt(S2) - t - D, 0.0) * (1 + 1e-12)
    hi = np.maximum(10 * (t + D), lo + 1e-30)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        fm, _ = f(mid)
        neg = fm < 0
        lo = np.where(neg, mid, lo)
        hi = np.where(neg, hi, mid)
    _, rho = f(0.5 * (lo + hi))
    return np.where(np.isfinite(rho), rho, np.nan)


pfs = sorted(p for p in glob.glob(os.path.join(RUN, PAT)) if os.path.exists(os.path.join(p, "Header")))
os.makedirs(os.path.join(RUN, "frames_rho"), exist_ok=True)
rho0 = None
for k, pf in enumerate(pfs):
    t, arrs = composite(pf)
    rho = rest_mass_density(*arrs)
    if rho0 is None:
        rho0 = np.nanmax(rho)
    fig, ax = plt.subplots(figsize=(7, 6.2))
    im = ax.imshow(np.log10(np.maximum(rho.T * RHO_CU_TO_CGS, 1e-30)), origin="lower",
                   extent=[-HW, HW, -HW, HW], cmap="inferno",
                   vmin=np.log10(rho0 * RHO_CU_TO_CGS) - 5, vmax=np.log10(rho0 * RHO_CU_TO_CGS))
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cb.set_label(r"$\log_{10}\,\rho\ [\mathrm{g\,cm^{-3}}]$")
    ax.set_xlabel(r"$x\ [M_\odot]$")
    ax.set_ylabel(r"$y\ [M_\odot]$")
    ax.set_title(rf"rest-mass density, $z=0$    $t = {t:.0f}\,M_\odot$ ({t * CU_TO_MS:.2f} ms)")
    fig.tight_layout()
    out = os.path.join(RUN, "frames_rho", f"frame_{k:04d}.png")
    fig.savefig(out, dpi=110)
    plt.close(fig)
    print(f"{os.path.basename(pf)} t={t:.0f} max rho={np.nanmax(rho):.4e}", flush=True)

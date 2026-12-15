#!/usr/bin/env python3
# GReTe
# Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
# SPDX-License-Identifier: GPL-3.0-or-later
# Please refer to LICENSE and NOTICE.md in GReTe's root directory.

"""z = 0 density slices with the AMR level outlines, from AMReX plotfiles.

Minimal native-format reader (Header, Level_N/Cell_H, Cell_D_*); composites
every level onto the finest resolution in a window around the origin.
Usage: python slices.py [run_dir] [var] [half_width]
Writes slices_<var>.png.
"""
import glob
import os
import re
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

RUN = sys.argv[1] if len(sys.argv) > 1 else "."
VAR = sys.argv[2] if len(sys.argv) > 2 else "dens"
HW = float(sys.argv[3]) if len(sys.argv) > 3 else 40.0


def read_header(pf):
    L = open(os.path.join(pf, "Header")).read().split("\n")
    i = 1
    nvar = int(L[i]); i += 1
    names = L[i:i + nvar]; i += nvar
    i += 1  # dim
    time = float(L[i]); i += 1
    finest = int(L[i]); i += 1
    plo = np.array(L[i].split(), float); i += 1
    phi = np.array(L[i].split(), float); i += 1
    i += 1  # ref ratios
    i += 1  # domain boxes
    i += 1  # steps
    dxs = []
    for _ in range(finest + 1):
        dxs.append(float(L[i].split()[0])); i += 1
    return names, time, finest, plo, phi, dxs


def read_level(pf, lev, comp):
    """Yield (lo, hi, array[ix,iy,iz]) for every box of the level."""
    h = open(os.path.join(pf, f"Level_{lev}", "Cell_H")).read()
    boxes = re.findall(r"\(\((-?\d+),(-?\d+),(-?\d+)\) \((-?\d+),(-?\d+),(-?\d+)\) \(0,0,0\)\)", h)
    fods = re.findall(r"FabOnDisk: (\S+) (\d+)", h)
    for b, (fname, off) in zip(boxes, fods):
        lo = np.array(b[:3], int)
        hi = np.array(b[3:], int)
        with open(os.path.join(pf, f"Level_{lev}", fname), "rb") as f:
            f.seek(int(off))
            line = f.readline().decode()
            ncomp = int(line.strip().split()[-1])
            shape = hi - lo + 1
            n = int(np.prod(shape))
            f.seek(comp * n * 8, 1)
            a = np.fromfile(f, dtype="<f8", count=n)
        yield lo, hi, a.reshape(shape[::-1]).transpose(2, 1, 0)


def slice_z0(pf, var):
    names, time, finest, plo, phi, dxs = read_header(pf)
    comp = names.index(var)
    centre = 0.5 * (plo + phi)
    dxf = dxs[finest]
    n = int(round(2 * HW / dxf))
    img = np.full((n, n), np.nan)
    outlines = {}
    for lev in range(finest + 1):
        dx = dxs[lev]
        r = int(round(dx / dxf))
        kz = int(np.floor((centre[2] - plo[2]) / dx))  # cell containing z = 0+
        for lo, hi, a in read_level(pf, lev, comp):
            x0 = plo[0] + lo[0] * dx - centre[0]
            y0 = plo[1] + lo[1] * dx - centre[1]
            x1 = plo[0] + (hi[0] + 1) * dx - centre[0]
            y1 = plo[1] + (hi[1] + 1) * dx - centre[1]
            outlines.setdefault(lev, []).append((x0, y0, x1, y1))
            if not (lo[2] <= kz <= hi[2]):
                continue
            s = np.repeat(np.repeat(a[:, :, kz - lo[2]], r, 0), r, 1)
            i0 = int(round((x0 + HW) / dxf))
            j0 = int(round((y0 + HW) / dxf))
            ii = slice(max(i0, 0), min(i0 + s.shape[0], n))
            jj = slice(max(j0, 0), min(j0 + s.shape[1], n))
            if ii.start >= ii.stop or jj.start >= jj.stop:
                continue
            img[ii, jj] = s[ii.start - i0:ii.stop - i0, jj.start - j0:jj.stop - j0]
    return time, img, outlines


pfs = sorted(glob.glob(os.path.join(RUN, "plt_bns_lowres[0-9]*")))
pfs = [p for p in pfs if os.path.exists(os.path.join(p, "Header"))]
sel = [pfs[i] for i in np.linspace(0, len(pfs) - 1, min(8, len(pfs))).astype(int)]
fig, axs = plt.subplots(2, (len(sel) + 1) // 2, figsize=(4.2 * ((len(sel) + 1) // 2), 8.4))
axs = np.atleast_1d(axs).ravel()
vmax = None
for ax, pf in zip(axs, sel):
    t, img, outl = slice_z0(pf, VAR)
    if vmax is None:
        vmax = np.nanmax(img)
    ax.imshow(np.log10(np.maximum(img.T, 1e-12)), origin="lower",
              extent=[-HW, HW, -HW, HW], vmin=np.log10(vmax) - 6, vmax=np.log10(vmax), cmap="inferno")
    for lev, col in ((3, "cyan"), (4, "lime")):
        for x0, y0, x1, y1 in outl.get(lev, []):
            ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, lw=0.3, ec=col, alpha=0.6))
    ax.set_title(f"t = {t:.0f}")
    ax.set_xlim(-HW, HW)
    ax.set_ylim(-HW, HW)
    ax.set_xticks([])
    ax.set_yticks([])
for ax in axs[len(sel):]:
    ax.axis("off")
fig.suptitle(f"log10 {VAR}, z = 0 (6 decades); boxes: level 3 (dx=1, cyan), level 4 (dx=0.5, green)")
fig.tight_layout()
out = os.path.join(RUN, f"slices_{VAR}.png")
fig.savefig(out, dpi=120)
print("wrote", out, "from", [os.path.basename(p) for p in sel])

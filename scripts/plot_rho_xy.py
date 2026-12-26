#!/usr/bin/env python3
# GReTe
# Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
# SPDX-License-Identifier: GPL-3.0-or-later
# Please refer to LICENSE and NOTICE.md in GReTe's root directory.

"""Rest-mass density in the xy plane, one frame per plotfile, with the AMR
boxes drawn on top.

Reads AMReX native plotfiles directly (numpy + matplotlib only, no yt).
Every level is composited onto the finest resolution in a square window,
and the outline of every box that cuts the plane is drawn, one colour per
level.

The plotfiles hold conserved variables, so rho is recovered pointwise for
an ideal gas (gamma-law, --gamma) from chi, h_ij, dens, scon_i and tau:
  sqrt(gamma) = chi^(-3/2)  (CCZ4, det h = 1),  gamma^ij = chi h^ij,
  D, S_i, tau = dens, scon_i, tau / sqrt(gamma),
  p from p = (Gamma - 1) rho eps with v^2 = S^2 / (tau + D + p)^2
  (vectorised bisection), W = 1/sqrt(1 - v^2), rho = D / W; cells with an
  energy deficit (no solution with eps >= 0) get the cold solution
  eps = p = 0, W^2 = 1 + S^2/D^2, as in GReTe's con2prim. Cells with
  dens <= 0 in the plotfile have no rho; they are drawn grey and counted.
With --var NAME any plotfile variable is plotted as stored instead.

Examples:
  python scripts/plot_rho_xy.py run_dir                      # all plt*
  python scripts/plot_rho_xy.py run_dir --half-width 30 --every 4
  python scripts/plot_rho_xy.py run_dir/plt_bns_lowres00500  # one file
  python scripts/plot_rho_xy.py run_dir --var lapse --linear
  python scripts/plot_rho_xy.py tov_run --center 0 0 --z 0   # octant grid
  python scripts/plot_rho_xy.py run_dir --cells --movie      # cell edges + mp4

Frames go to <out>/rho_xy_<plotfile>.png (default out: <run_dir>/frames_rho_xy).
--cells also draws the cell edges of each level (in the level's colour),
each only where that level is the finest. --movie encodes the frames into
<out>/../<var>_xy.mp4 with ffmpeg. By hand:
  ffmpeg -framerate 10 -pattern_type glob -i 'frames_rho_xy/*.png' \
         -pix_fmt yuv420p rho_xy.mp4
"""
import argparse
import glob
import os
import re
import shutil
import subprocess
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

MSUN_MS = 4.925490947e-3  # G M_sun / c^3 in ms
RHO_CGS = 6.176269e17  # 1 M_sun^-2 (G = c = M_sun = 1) in g / cm^3
CONS_VARS = ["chi", "h11", "h12", "h13", "h22", "h23", "h33",
             "dens", "sconx", "scony", "sconz", "tau"]
LEVEL_COLOURS = ["white", "deepskyblue", "lime", "yellow", "magenta",
                 "orange", "red", "cyan", "violet"]


# ---------------------------------------------------------------------------
# AMReX native plotfile reader
# ---------------------------------------------------------------------------
def read_header(pf):
    """Variable names, time, finest level, domain corners and dx per level."""
    lines = open(os.path.join(pf, "Header")).read().split("\n")
    i = 1
    nvar = int(lines[i]); i += 1
    names = [s.strip() for s in lines[i:i + nvar]]; i += nvar
    dim = int(lines[i]); i += 1
    if dim != 3:
        sys.exit(f"{pf}: only 3-D plotfiles are supported (dim = {dim})")
    time = float(lines[i]); i += 1
    finest = int(lines[i]); i += 1
    plo = np.array(lines[i].split(), float); i += 1
    phi = np.array(lines[i].split(), float); i += 1
    i += 3  # ref ratios, domain boxes, level steps
    dxs = []
    for _ in range(finest + 1):
        dxs.append(np.array(lines[i].split(), float)); i += 1
    return names, time, finest, plo, phi, dxs


_BOX = re.compile(r"\(\((-?\d+),(-?\d+),(-?\d+)\) \((-?\d+),(-?\d+),(-?\d+)\) \(\d+,\d+,\d+\)\)")
_FOD = re.compile(r"FabOnDisk: (\S+) (\d+)")


def level_boxes(pf, lev):
    """[(lo, hi, data file, offset)] for every box of a level."""
    h = open(os.path.join(pf, f"Level_{lev}", "Cell_H")).read()
    boxes = _BOX.findall(h)
    fods = _FOD.findall(h)
    if len(boxes) < len(fods):
        sys.exit(f"{pf}: could not parse Level_{lev}/Cell_H")
    # Cell_H lists the BoxArray first, then FabOnDisk lines in the same order
    return [(np.array(b[:3], int), np.array(b[3:], int), f, int(o))
            for b, (f, o) in zip(boxes, fods)]


def _dtype_from_fab_header(line):
    # e.g. FAB ((8, (64 11 52 0 1 12 0 1023)),(8, (8 7 6 5 4 3 2 1)))(...) 34
    m = re.match(r"FAB \(\((\d+), \([^)]*\)\),\((\d+), \(([^)]*)\)\)\)", line)
    if not m:
        sys.exit(f"unrecognised FAB header: {line[:80]}")
    nbytes = int(m.group(1))
    order = m.group(3).split()
    little = order[0] == str(nbytes)  # (8 7 ... 1) is little endian
    return np.dtype(("<" if little else ">") + {8: "f8", 4: "f4"}[nbytes])


def read_plane(pf, lev, comps, k):
    """Yield (lo, hi, {comp: 2-D array [i, j]}) for the boxes that contain
    global cell index k (in z) on this level."""
    for lo, hi, fname, off in level_boxes(pf, lev):
        if not (lo[2] <= k <= hi[2]):
            continue
        shape = hi - lo + 1
        n = int(np.prod(shape))
        nxy = int(shape[0] * shape[1])
        out = {}
        with open(os.path.join(pf, f"Level_{lev}", fname), "rb") as f:
            f.seek(off)
            dt = _dtype_from_fab_header(f.readline().decode())
            start = f.tell()
            for c in comps:
                f.seek(start + (c * n + (k - lo[2]) * nxy) * dt.itemsize)
                a = np.fromfile(f, dtype=dt, count=nxy)
                out[c] = a.reshape(shape[1], shape[0]).T.astype(float)
        yield lo, hi, out


def composite(pf, var_names, centre, z, hw):
    """Composite the plane z = const of every level onto the finest grid in
    the window [cx - hw, cx + hw] x [cy - hw, cy + hw].  Returns time, the
    images (one per variable, [i, j]), the box outlines per level (relative
    to the window centre) and the cell size per level."""
    names, time, finest, plo, phi, dxs = read_header(pf)
    missing = [v for v in var_names if v not in names]
    if missing:
        sys.exit(f"{pf}: variable(s) {missing} not in plotfile; have {names}")
    comps = [names.index(v) for v in var_names]
    dxf = dxs[finest][0]
    n = int(round(2 * hw / dxf))
    imgs = {c: np.full((n, n), np.nan) for c in comps}
    outlines = {}
    level_dx = {}
    for lev in range(finest + 1):
        dx = dxs[lev][0]
        level_dx[lev] = dx
        r = int(round(dx / dxf))
        k = int(np.floor((z - plo[2]) / dx))
        nz_lev = int(round((phi[2] - plo[2]) / dx))
        k = min(max(k, 0), nz_lev - 1)  # z on the upper face -> last cell
        for lo, hi, arrs in read_plane(pf, lev, comps, k):
            x0 = plo[0] + lo[0] * dx - centre[0]
            y0 = plo[1] + lo[1] * dx - centre[1]
            x1 = plo[0] + (hi[0] + 1) * dx - centre[0]
            y1 = plo[1] + (hi[1] + 1) * dx - centre[1]
            outlines.setdefault(lev, []).append((x0, y0, x1, y1))
            i0 = int(round((x0 + hw) / dxf))
            j0 = int(round((y0 + hw) / dxf))
            for c in comps:
                s = np.repeat(np.repeat(arrs[c], r, 0), r, 1)
                ii = slice(max(i0, 0), min(i0 + s.shape[0], n))
                jj = slice(max(j0, 0), min(j0 + s.shape[1], n))
                if ii.start >= ii.stop or jj.start >= jj.stop:
                    continue
                imgs[c][ii, jj] = s[ii.start - i0:ii.stop - i0,
                                    jj.start - j0:jj.stop - j0]
    return time, [imgs[c] for c in comps], outlines, level_dx


def _subtract(lo, hi, cuts, eps):
    """Parts of [lo, hi] not covered by the open intervals in cuts."""
    parts = [(lo, hi)]
    for a, b in cuts:
        nxt = []
        for p0, p1 in parts:
            if b <= p0 + eps or a >= p1 - eps:
                nxt.append((p0, p1))
                continue
            if a > p0 + eps:
                nxt.append((p0, a))
            if b < p1 - eps:
                nxt.append((b, p1))
        parts = nxt
    return parts


def cell_segments(outlines, level_dx, lev, hw):
    """Cell edges of one level inside the window [-hw, hw]^2, leaving out
    the parts covered by the next finer level (whose own cells are drawn
    there instead).  Coordinates relative to the window centre."""
    dx = level_dx[lev]
    eps = 1e-6 * dx
    finer = np.array(outlines.get(lev + 1, []), float).reshape(-1, 4)
    segs = []
    for x0, y0, x1, y1 in outlines.get(lev, []):
        if x1 <= -hw or x0 >= hw or y1 <= -hw or y0 >= hw:
            continue
        ya, yb = max(y0, -hw), min(y1, hw)
        xa, xb = max(x0, -hw), min(x1, hw)
        nxc = int(round((x1 - x0) / dx))
        nyc = int(round((y1 - y0) / dx))
        for x in x0 + dx * np.arange(nxc + 1):
            if x < -hw - eps or x > hw + eps:
                continue
            f = finer[(finer[:, 0] < x - eps) & (finer[:, 2] > x + eps)]
            for p0, p1 in _subtract(ya, yb, f[:, [1, 3]], eps):
                segs.append([(x, p0), (x, p1)])
        for y in y0 + dx * np.arange(nyc + 1):
            if y < -hw - eps or y > hw + eps:
                continue
            f = finer[(finer[:, 1] < y - eps) & (finer[:, 3] > y + eps)]
            for p0, p1 in _subtract(xa, xb, f[:, [0, 2]], eps):
                segs.append([(p0, y), (p1, y)])
    return segs


# ---------------------------------------------------------------------------
# primitive recovery (ideal gas)
# ---------------------------------------------------------------------------
def rest_mass_density(gamma, chi, h11, h12, h13, h22, h23, h33,
                      dens, sx, sy, sz, tau):
    chi = np.maximum(chi, 1e-6)
    sqrtg = chi ** -1.5
    # inverse of the unit-determinant conformal metric = its adjugate
    i11 = h22 * h33 - h23 * h23
    i12 = h13 * h23 - h12 * h33
    i13 = h12 * h23 - h13 * h22
    i22 = h11 * h33 - h13 * h13
    i23 = h12 * h13 - h11 * h23
    i33 = h11 * h22 - h12 * h12
    D = np.maximum(dens / sqrtg, 1e-30)
    t = np.maximum(tau / sqrtg, 0.0)
    S2 = chi * (i11 * sx * sx + i22 * sy * sy + i33 * sz * sz
                + 2 * (i12 * sx * sy + i13 * sx * sz + i23 * sy * sz)) / sqrtg**2

    def residual(p):
        E = t + D + p
        v2 = np.clip(S2 / E**2, 0.0, 1 - 1e-12)
        W = 1 / np.sqrt(1 - v2)
        rho = D / W
        eps = (t + D * (1 - W) + p * (1 - W * W)) / (D * W)
        return p - (gamma - 1) * rho * eps, rho

    with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
        lo = np.maximum(np.sqrt(S2) - t - D, 0.0) * (1 + 1e-12)
        hi = np.maximum(10 * (t + D), lo + 1e-30)
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            fm, _ = residual(mid)
            neg = fm < 0
            lo = np.where(neg, mid, lo)
            hi = np.where(neg, hi, mid)
        _, rho = residual(0.5 * (lo + hi))
        # Energy deficit (no root with eps >= 0, e.g. cold cells at a stellar
        # surface): use the cold solution eps = p = 0, as GReTe's con2prim
        # does: rho W = D, W^2 = 1 + S^2 / D^2, so tau_cold = D (W - 1).
        w_cold = np.sqrt(1 + S2 / D**2)
        cold = t <= D * (w_cold - 1)
        rho = np.where(cold, D / w_cold, rho)
    # dens <= 0 has no physical rho: leave it NaN (drawn grey, counted)
    return np.where(np.isfinite(rho) & (dens > 0), rho, np.nan)


# ---------------------------------------------------------------------------
def find_plotfiles(paths, pattern):
    pfs = []
    for p in paths:
        if os.path.isfile(os.path.join(p, "Header")) and os.path.isdir(os.path.join(p, "Level_0")):
            pfs.append(p)
        else:
            pfs += glob.glob(os.path.join(p, pattern))
    # complete plotfiles only (skip *.temp from interrupted writes and *.old.*)
    pfs = [p for p in pfs if os.path.isfile(os.path.join(p, "Header"))
           and not re.search(r"\.(temp|old\.\d+)$", p)]

    def step(p):
        m = re.search(r"(\d+)$", os.path.basename(p))
        return int(m.group(1)) if m else -1

    return sorted(set(pfs), key=lambda p: (os.path.dirname(p), step(p)))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog=__doc__.split("\n\n", 1)[1])
    ap.add_argument("paths", nargs="+", help="run directories and/or plotfiles")
    ap.add_argument("--pattern", default="plt*", help="plotfile glob in a run directory (default plt*)")
    ap.add_argument("--var", default="rho",
                    help="'rho' (recovered, default) or any plotfile variable, e.g. dens, lapse")
    ap.add_argument("--gamma", type=float, default=2.0, help="ideal-gas Gamma for rho (default 2)")
    ap.add_argument("--half-width", type=float, default=50.0, help="half width of the window (default 50)")
    ap.add_argument("--center", type=float, nargs=2, metavar=("X", "Y"),
                    help="window centre (default: domain centre)")
    ap.add_argument("--z", type=float, help="height of the plane (default: domain centre)")
    ap.add_argument("--every", type=int, default=1, help="plot every N-th plotfile (default 1)")
    ap.add_argument("--min-mesh-level", type=int, default=1,
                    help="draw box outlines (and cells) from this level up (default 1; -1 for none)")
    ap.add_argument("--cells", action="store_true",
                    help="also draw the cell edges of every level, each only where it is the finest level")
    ap.add_argument("--movie", action="store_true", help="encode the frames into an mp4 with ffmpeg")
    ap.add_argument("--fps", type=int, default=10, help="frames per second for --movie (default 10)")
    ap.add_argument("--decades", type=float, default=6.0, help="colour range in decades for log plots (default 6)")
    ap.add_argument("--vmax", type=float, help="fixed colour maximum (default: max of the first frame)")
    ap.add_argument("--linear", action="store_true", help="linear instead of log10 colour scale")
    ap.add_argument("--cgs", action="store_true", help="rho in g/cm^3 and t in ms")
    ap.add_argument("--cmap", default="inferno")
    ap.add_argument("--out", help="output directory (default: <first run dir>/frames_<var>_xy)")
    ap.add_argument("--dpi", type=int, default=120)
    a = ap.parse_args()

    pfs = find_plotfiles(a.paths, a.pattern)[::max(a.every, 1)]
    if not pfs:
        sys.exit(f"no complete plotfiles found in {a.paths} (pattern {a.pattern})")
    first_dir = a.paths[0] if not os.path.isfile(os.path.join(a.paths[0], "Header")) \
        else os.path.dirname(os.path.abspath(a.paths[0]))
    out = a.out or os.path.join(first_dir, f"frames_{a.var}_xy")
    os.makedirs(out, exist_ok=True)

    recover = a.var == "rho"
    var_names = CONS_VARS if recover else [a.var]
    vmax = a.vmax
    for pf in pfs:
        _, _, _, plo, phi, _ = read_header(pf)
        mid = 0.5 * (plo + phi)
        centre = np.array(a.center if a.center else mid[:2])
        z = a.z if a.z is not None else mid[2]
        t, imgs, outlines, level_dx = composite(pf, var_names, centre, z, a.half_width)
        field = rest_mass_density(a.gamma, *imgs) if recover else imgs[0]
        unit = ""
        if recover and a.cgs:
            field = field * RHO_CGS
            unit = r" [g cm$^{-3}$]"
        if vmax is None:
            vmax = np.nanmax(np.abs(field)) if a.linear else np.nanmax(field)
        n_bad = int(np.sum(~np.isfinite(field)))
        cmap = plt.get_cmap(a.cmap).copy()
        cmap.set_bad("grey")
        fig, ax = plt.subplots(figsize=(7.2, 6.2))
        ext = [-a.half_width + centre[0], a.half_width + centre[0],
               -a.half_width + centre[1], a.half_width + centre[1]]
        if a.linear:
            im = ax.imshow(field.T, origin="lower", extent=ext, cmap=cmap,
                           vmin=np.nanmin(field) if np.nanmin(field) < 0 else 0, vmax=vmax)
            label = f"{a.var}{unit}"
        else:
            with np.errstate(divide="ignore", invalid="ignore"):
                lg = np.log10(np.maximum(field, vmax * 10 ** (-a.decades - 1)))
            im = ax.imshow(lg.T, origin="lower", extent=ext, cmap=cmap,
                           vmin=np.log10(vmax) - a.decades, vmax=np.log10(vmax))
            label = rf"$\log_{{10}}$ {a.var}{unit}"
        cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
        cb.set_label(label)
        handles = []
        if a.min_mesh_level >= 0:
            for lev in sorted(outlines):
                if lev < a.min_mesh_level:
                    continue
                col = LEVEL_COLOURS[lev % len(LEVEL_COLOURS)]
                if a.cells:
                    cs = [[(px + centre[0], py + centre[1]) for px, py in sg]
                          for sg in cell_segments(outlines, level_dx, lev, a.half_width)]
                    ax.add_collection(LineCollection(cs, colors=col, linewidths=0.6, alpha=0.45, snap=True))
                segs = []
                for x0, y0, x1, y1 in outlines[lev]:
                    x0, x1 = x0 + centre[0], x1 + centre[0]
                    y0, y1 = y0 + centre[1], y1 + centre[1]
                    segs += [[(x0, y0), (x1, y0)], [(x1, y0), (x1, y1)],
                             [(x1, y1), (x0, y1)], [(x0, y1), (x0, y0)]]
                ax.add_collection(LineCollection(segs, colors=col, linewidths=0.5, alpha=0.8))
                handles.append(plt.Line2D([], [], color=col, lw=1,
                                          label=f"level {lev} (dx = {level_dx[lev]:g})"))
        if handles:
            ax.legend(handles=handles, loc="upper right", fontsize=7, framealpha=0.5)
        ax.set_xlim(ext[0], ext[1])
        ax.set_ylim(ext[2], ext[3])
        ax.set_aspect("equal")
        ax.set_xlabel(r"$x\ [M_\odot]$")
        ax.set_ylabel(r"$y\ [M_\odot]$")
        tl = f"t = {t:.1f} M$_\\odot$" + (f"  ({t * MSUN_MS:.2f} ms)" if a.cgs else "")
        ax.set_title(f"{a.var}, z = {z:g}    {tl}")
        fig.tight_layout()
        png = os.path.join(out, f"{a.var}_xy_{os.path.basename(pf)}.png")
        fig.savefig(png, dpi=a.dpi)
        plt.close(fig)
        bad = f"  ({n_bad} finest-grid pixels without a value, grey)" if n_bad else ""
        print(f"{os.path.basename(pf)}  t = {t:.2f}  max {a.var} = {np.nanmax(field):.6e}{bad}  -> {png}",
              flush=True)

    if a.movie:
        ffmpeg = shutil.which("ffmpeg")
        mp4 = os.path.join(os.path.dirname(os.path.abspath(out)), f"{a.var}_xy.mp4")
        if not ffmpeg:
            print("ffmpeg not found: frames are in", out)
            return
        cmd = [ffmpeg, "-y", "-loglevel", "error", "-framerate", str(a.fps),
               "-pattern_type", "glob", "-i", os.path.join(out, f"{a.var}_xy_*.png"),
               "-vf", "scale=trunc(iw/2)*2:trunc(ih/2)*2", "-pix_fmt", "yuv420p", mp4]
        r = subprocess.run(cmd)
        print(("wrote " + mp4) if r.returncode == 0 else f"ffmpeg failed (exit {r.returncode})")


if __name__ == "__main__":
    main()

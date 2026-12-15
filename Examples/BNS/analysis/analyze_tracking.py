#!/usr/bin/env python3
# GReTe
# Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
# SPDX-License-Identifier: GPL-3.0-or-later
# Please refer to LICENSE and NOTICE.md in GReTe's root directory.

"""Star tracking vs. AMR grids for the low-res BNS run.

Reads every bns_*.log (NSTracker lines) and grid_log.txt (AMReX grid log)
in the run directory and writes
  tracking.png      : orbit tracks, finest-level footprints, separation,
                      grid-centre offset from each star, max dens
  tracking.txt      : the numbers behind it, one line per regrid
Usage: python analyze_tracking.py [run_dir]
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

RUN = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
DX0, CENTRE, MAXLEV = 8.0, 384.0, 4  # params_bns_lowres.txt

# ---- NSTracker ----------------------------------------------------------
trk_re = re.compile(
    r"NSTracker: t = ([-\d.eE+]+), stars at \(([^)]*)\) and \(([^)]*)\), max dens = ([-\d.eE+]+)"
)
trk = {}
for f in sorted(glob.glob(os.path.join(RUN, "bns_*.log"))):
    for line in open(f, errors="replace"):
        m = trk_re.search(line)
        if m:
            t = float(m.group(1))
            s1 = np.array([float(v) for v in m.group(2).split(",")])
            s2 = np.array([float(v) for v in m.group(3).split(",")])
            trk[t] = (s1, s2, float(m.group(4)))
ts = np.array(sorted(trk))
if len(ts) == 0:
    sys.exit("no NSTracker lines yet")
S1 = np.array([trk[t][0] for t in ts])
S2 = np.array([trk[t][1] for t in ts])
RHO = np.array([trk[t][2] for t in ts])

# ---- grid log -----------------------------------------------------------
box_re = re.compile(r"^\s*(\d+): \(\((-?\d+),(-?\d+),(-?\d+)\) \((-?\d+),(-?\d+),(-?\d+)\)")
regrids = []  # (time, {lev: [(lo, hi) in physical coords]})
cur = None
gl = os.path.join(RUN, "grid_log.txt")
if os.path.exists(gl):
    for line in open(gl, errors="replace"):
        if "REGRID" in line or "INITIAL GRIDS" in line:
            m = re.search(r"TIME = ([-\d.eE+]+)", line)
            cur = (float(m.group(1)) if m else 0.0, {})
            regrids.append(cur)
            continue
        m = box_re.match(line)
        if m and cur is not None:
            lev = int(m.group(1))
            lo = np.array([int(m.group(i)) for i in (2, 3, 4)])
            hi = np.array([int(m.group(i)) for i in (5, 6, 7)])
            dx = DX0 / 2**lev
            cur[1].setdefault(lev, []).append((lo * dx - CENTRE, (hi + 1) * dx - CENTRE))


def nearest_track(t):
    i = int(np.argmin(abs(ts - t)))
    return S1[i], S2[i]


# Directions for the covered-radius probe (Fibonacci sphere).
_n = 400
_k = np.arange(_n) + 0.5
_phi = np.arccos(1 - 2 * _k / _n)
_th = np.pi * (1 + 5**0.5) * _k
DIRS = np.stack([np.cos(_th) * np.sin(_phi), np.sin(_th) * np.sin(_phi), np.cos(_phi)], axis=1)


def covered_radius(s, boxes, rmax=40.0, dr=0.25):
    """Largest r such that the whole sphere |x - s| <= r lies in the union of boxes."""
    lo = np.array([b[0] for b in boxes])
    hi = np.array([b[1] for b in boxes])
    r = 0.0
    while r < rmax:
        pts = s + (r + dr) * DIRS
        inside = np.any(np.all((pts[:, None, :] >= lo[None]) & (pts[:, None, :] <= hi[None]), axis=2), axis=1)
        if not inside.all():
            break
        r += dr
    return r


rows = []
for t, levs in regrids:
    boxes = levs.get(MAXLEV, [])
    if not boxes:
        continue
    s1, s2 = nearest_track(t)
    rows.append((t, covered_radius(s1, boxes), covered_radius(s2, boxes), len(boxes)))

with open(os.path.join(RUN, "tracking.txt"), "w") as out:
    out.write("# t  covered_radius_star1  covered_radius_star2  n_finest_boxes"
              "  (radius around each tracked star fully inside level %d; R_star = 10.3)\n" % MAXLEV)
    for r in rows:
        out.write("%10.3f %8.3f %8.3f %d\n" % r)

# ---- plot ---------------------------------------------------------------
fig, ax = plt.subplots(2, 2, figsize=(12, 10))
a = ax[0, 0]
a.plot(S1[:, 0], S1[:, 1], "-", lw=1, label="star 1 (NSTracker)")
a.plot(S2[:, 0], S2[:, 1], "-", lw=1, label="star 2")
# finest-level footprints at a few regrids
sel = np.linspace(0, len(regrids) - 1, min(6, len(regrids))).astype(int) if regrids else []
cmap = plt.get_cmap("viridis")
for j, i in enumerate(sel):
    t, levs = regrids[i]
    for lo, hi in levs.get(MAXLEV, []):
        a.add_patch(Rectangle((lo[0], lo[1]), hi[0] - lo[0], hi[1] - lo[1], fill=False,
                              lw=0.4, ec=cmap(j / max(1, len(sel) - 1))))
    a.plot([], [], color=cmap(j / max(1, len(sel) - 1)), lw=1, label=f"level {MAXLEV} boxes, t={t:.0f}")
a.set_aspect("equal")
a.set_xlim(-40, 40)
a.set_ylim(-40, 40)
a.set_xlabel("x")
a.set_ylabel("y")
a.set_title("orbits and finest-level (dx=0.5) footprints, z-projection")
a.legend(fontsize=7, loc="upper right")

a = ax[0, 1]
a.plot(ts, np.linalg.norm(S1 - S2, axis=1))
a.set_xlabel("t")
a.set_ylabel("coordinate separation")
a.set_title("separation of the density maxima")

a = ax[1, 0]
if rows:
    R = np.array([(r[0], r[1], r[2]) for r in rows])
    a.plot(R[:, 0], R[:, 1], ".", ms=4, label="star 1")
    a.plot(R[:, 0], R[:, 2], "x", ms=4, label="star 2")
    a.axhline(10.3, ls=":", c="k", lw=0.8, label="R_star")
    a.set_ylim(0, max(25, R[:, 1:].max() + 2))
a.set_xlabel("t")
a.set_ylabel("radius around star fully on finest level")
a.set_title(f"level {MAXLEV} (dx=0.5) coverage around each tracked star")
a.legend(fontsize=8)

a = ax[1, 1]
a.plot(ts, RHO / RHO[0])
a.set_xlabel("t")
a.set_ylabel("max dens / initial")
a.set_title("max conserved density")
fig.tight_layout()
fig.savefig(os.path.join(RUN, "tracking.png"), dpi=130)
cov = np.array([min(r[1], r[2]) for r in rows]) if rows else np.array([np.nan])
print(f"{len(ts)} tracker samples (t up to {ts[-1]:.1f}), {len(rows)} regrids;"
      f" min covered radius around a star = {np.nanmin(cov):.2f} (R_star = 10.3)")

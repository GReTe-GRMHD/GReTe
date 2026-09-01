#!/usr/bin/env python3
# GReTe
# Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
# SPDX-License-Identifier: GPL-3.0-or-later
# Please refer to LICENSE and NOTICE.md in GReTe's root directory.

"""Plot the GRETE Balsara shock-tube results: a rho-ish / B_y figure.

Produces a 4x2 panel (Balsara tests 1, 2, 3, 5; test 4 currently aborts,
see params_balsara4.txt) with the conserved density `dens` in the left
column and the magnetic field component B_y in the right column, at (or
near) each test's final time.  No reference/exact overlay, just the
GRETE output.

What is actually plotted, and why
--------------------------------
GRETE's plotfiles do NOT carry primitive variables.  The state MultiFab
(and hence the plotfile) holds the CCZ4 sector, the Gamma-driver gauge
field `B1..B3` (NOT the magnetic field), the conserved fluid variables
`dens/scon/tau`, and the vector potential `Avec/Psi`.  So:

  * left column is `dens` = sqrt(gamma) * rho * W.  In flat space
    (these are Cowling runs) sqrt(gamma) = 1, and for the tests that
    start at rest (1, 2, 3) `dens` ~ rho until the flow picks up speed
    behind the shocks; it is labelled `dens`, not `rho`, on purpose.
  * right column is B_y, recovered as B_y = -d(A_z)/dx from the `Avecz`
    column of the slice (1-D: A depends only on x and A_x = 0, so
    curl(A)_y = -dA_z/dx).  The uniform B_x background (grmhd.B_background)
    has no y-component and does not enter B_y.

Usage
-----
Generate plotfiles first (from Examples/Balsara, one test at a time so the
runs don't overwrite each other's `plots/` directory)::

    ./Balsara3d.gnu.MPI.ex params_balsara1.txt grteclyn.output_path=out_balsara1
    ./Balsara3d.gnu.MPI.ex params_balsara2.txt grteclyn.output_path=out_balsara2
    ./Balsara3d.gnu.MPI.ex params_balsara3.txt grteclyn.output_path=out_balsara3
    ./Balsara3d.gnu.MPI.ex params_balsara5.txt grteclyn.output_path=out_balsara5

then::

    python3 balsara_plot.py \
        --run 1=out_balsara1 --run 2=out_balsara2 \
        --run 3=out_balsara3 --run 5=out_balsara5

`--run N=PATH` accepts a run directory (looked at for `plots/plt*`), a
`plots/` directory, or a single `pltNNNNN` directory.  If `--run` is
omitted for a test, `./out_balsara<N>` and then `./plots` are tried.
`--time T` picks the plotfile nearest sim-time T (default: the last one).
`--recenter` shifts x by -0.5 so the domain reads as [-0.5, 0.5], like the
Balsara papers.  `--show-initial` overlays the exact t=0 step profile
(dashed grey) reconstructed from the params file.
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
TESTS = (1, 2, 3, 5)


# --------------------------------------------------------------------------
# locating tools and plotfiles
# --------------------------------------------------------------------------
def find_fextract(explicit: str | None) -> Path:
    if explicit:
        p = Path(explicit).expanduser()
        if not p.is_file():
            sys.exit(f"--fextract: no such file: {p}")
        return p
    candidates = []
    amrex_home = os.environ.get("AMREX_HOME")
    if amrex_home:
        candidates.append(Path(amrex_home) / "Tools/Plotfile/fextract.gnu.ex")
    candidates += [
        HERE / "../../../amrex/Tools/Plotfile/fextract.gnu.ex",
        HERE / "../../../../amrex/Tools/Plotfile/fextract.gnu.ex",
    ]
    for c in candidates:
        c = c.resolve()
        if c.is_file():
            return c
    from shutil import which

    on_path = which("fextract.gnu.ex") or which("fextract")
    if on_path:
        return Path(on_path)
    sys.exit(
        "could not find fextract.gnu.ex -- pass --fextract PATH or set "
        "AMREX_HOME (looked for $AMREX_HOME/Tools/Plotfile/fextract.gnu.ex "
        "and ../../../amrex/... relative to this script)"
    )


def plotfile_time(pltdir: Path) -> float:
    """Read the sim-time out of an AMReX plotfile Header."""
    header = (pltdir / "Header").read_text().splitlines()
    ncomp = int(header[1])
    # line 0: version, line 1: ncomp, lines 2..2+ncomp-1: names,
    # line 2+ncomp: dim, line 2+ncomp+1: time
    return float(header[2 + ncomp + 1])


def resolve_run(test: int, spec: str | None) -> Path:
    """Return the chosen pltNNNNN directory for a test."""
    roots: list[Path] = []
    if spec:
        roots.append(Path(spec).expanduser())
    else:
        roots += [HERE / f"out_balsara{test}", HERE / "plots"]

    for root in roots:
        root = root.resolve()
        if not root.exists():
            continue
        if (root / "Header").is_file():  # a plt dir itself
            return root
        search = root / "plots" if (root / "plots").is_dir() else root
        plts = sorted(
            p for p in search.glob("plt*") if (p / "Header").is_file()
        )
        if plts:
            return search  # caller picks which plt by time
    tried = ", ".join(str(r) for r in roots)
    sys.exit(f"Balsara {test}: no plotfiles found (tried: {tried})")


def pick_plt(search_or_plt: Path, want_time: float | None) -> Path:
    if (search_or_plt / "Header").is_file():
        return search_or_plt
    plts = sorted(
        p for p in search_or_plt.glob("plt*") if (p / "Header").is_file()
    )
    if want_time is None:
        return plts[-1]
    return min(plts, key=lambda p: abs(plotfile_time(p) - want_time))


# --------------------------------------------------------------------------
# slicing
# --------------------------------------------------------------------------
def slice_1d(fextract: Path, pltdir: Path, variables: list[str]):
    """Run fextract -d 0 and return (time, {var: ndarray}) plus x."""
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "slice.txt"
        cmd = [
            str(fextract),
            "-d", "0",
            "-v", " ".join(variables),
            "-s", str(out),
            str(pltdir),
        ]
        subprocess.run(cmd, check=True, capture_output=True, text=True)
        lines = out.read_text().splitlines()

    time = plotfile_time(pltdir)
    xs: list[float] = []
    cols: list[list[float]] = [[] for _ in variables]
    for line in lines:
        s = line.strip()
        if not s or s.startswith("#"):
            if s.startswith("#") and "time" in s and "=" in s:
                try:
                    time = float(s.split("=")[1])
                except ValueError:
                    pass
            continue
        f = s.split()
        if len(f) < 1 + len(variables):
            continue
        xs.append(float(f[0]))
        for i in range(len(variables)):
            cols[i].append(float(f[1 + i]))
    x = np.asarray(xs)
    order = np.argsort(x)
    x = x[order]
    data = {v: np.asarray(c)[order] for v, c in zip(variables, cols)}
    return time, x, data


# --------------------------------------------------------------------------
# params file -> t=0 profile (only for the optional overlay / titles)
# --------------------------------------------------------------------------
def read_params(test: int) -> dict:
    path = HERE / f"params_balsara{test}.txt"
    vals: dict[str, str] = {}
    for line in path.read_text().splitlines():
        line = line.split("#", 1)[0].strip()
        if "=" not in line:
            continue
        k, v = line.split("=", 1)
        vals[k.strip()] = v.strip()
    return vals


def initial_profiles(test: int, x: np.ndarray):
    """Exact t=0 step for `dens` and B_y, from the params file."""
    p = read_params(test)
    g = lambda k: float(p[k])
    x0 = g("balsara_x0")
    left = x < x0

    def pick(a, b):
        return np.where(left, a, b)

    rho = pick(g("balsara_rho_L"), g("balsara_rho_R"))
    vx = pick(g("balsara_velx_L"), g("balsara_velx_R"))
    vy = pick(g("balsara_vely_L"), g("balsara_vely_R"))
    vz = pick(g("balsara_velz_L"), g("balsara_velz_R"))
    by = pick(g("balsara_By_L"), g("balsara_By_R"))
    v2 = vx * vx + vy * vy + vz * vz
    W = 1.0 / np.sqrt(1.0 - v2)  # flat space, sqrt(gamma) = 1
    return rho * W, by  # dens, B_y


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------
def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument(
        "--run", action="append", default=[], metavar="N=PATH",
        help="plotfile source for test N (repeatable)",
    )
    ap.add_argument("--time", type=float, default=None,
                    help="pick the plotfile nearest this sim-time")
    ap.add_argument("--fextract", default=None, help="path to fextract.gnu.ex")
    ap.add_argument("--recenter", action="store_true",
                    help="shift x by -0.5 (domain shown as [-0.5, 0.5])")
    ap.add_argument("--show-initial", action="store_true",
                    help="overlay the exact t=0 step profile (dashed grey)")
    ap.add_argument("--out", type=Path, default=HERE / "balsara_dens_by.png")
    ap.add_argument("--pdf", type=Path, default=HERE / "balsara_dens_by.pdf")
    args = ap.parse_args()

    run_spec: dict[int, str] = {}
    for item in args.run:
        if "=" not in item:
            sys.exit(f"--run wants N=PATH, got {item!r}")
        n, path = item.split("=", 1)
        run_spec[int(n)] = path

    fextract = find_fextract(args.fextract)

    fig, axes = plt.subplots(
        len(TESTS), 2, figsize=(11.0, 2.3 * len(TESTS)),
        sharex=True, constrained_layout=True,
    )

    for row, test in enumerate(TESTS):
        search = resolve_run(test, run_spec.get(test))
        pltdir = pick_plt(search, args.time)
        time, x, data = slice_1d(fextract, pltdir, ["dens", "Avecz"])
        by = -np.gradient(data["Avecz"], x)

        xplot = x - 0.5 if args.recenter else x
        p = read_params(test)
        gamma = float(p["balsara_adiab_gamma"])

        ax_rho, ax_by = axes[row, 0], axes[row, 1]
        ax_rho.plot(xplot, data["dens"], color="#1f5cff", lw=1.6)
        ax_by.plot(xplot, by, color="#1f5cff", lw=1.6)

        if args.show_initial:
            dens0, by0 = initial_profiles(test, x)
            ax_rho.plot(xplot, dens0, color="0.55", lw=1.0, ls="--")
            ax_by.plot(xplot, by0, color="0.55", lw=1.0, ls="--")

        for ax in (ax_rho, ax_by):
            ax.grid(True, color="0.8", lw=0.7)
            ax.tick_params(direction="in", top=True, right=True)
        ax_rho.set_ylabel(
            f"Balsara {test}\n" r"$\mathrm{dens}=\sqrt{\gamma}\,\rho W$",
            fontsize=11,
        )
        ax_by.set_ylabel(r"$B_y$", fontsize=11)
        ax_by.yaxis.set_label_position("right")
        ax_by.yaxis.tick_right()
        ax_rho.set_title(
            rf"$t={time:.4g}$,  $\Gamma={gamma:g}$", fontsize=9, loc="left"
        )

        print(f"Balsara {test}: {pltdir.name}  t={time:.6g}  {pltdir}")

    xlabel = r"$x - 0.5$" if args.recenter else r"$x$"
    axes[-1, 0].set_xlabel(xlabel, fontsize=11)
    axes[-1, 1].set_xlabel(xlabel, fontsize=11)
    if args.show_initial:
        axes[0, 0].plot([], [], color="0.55", lw=1.0, ls="--", label=r"$t=0$")
        axes[0, 0].plot([], [], color="#1f5cff", lw=1.6, label="GRETE")
        axes[0, 0].legend(fontsize=8, loc="best")

    for output in (args.out, args.pdf):
        output = Path(output)
        output.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(
            output,
            dpi=200 if output.suffix.lower() == ".png" else None,
            bbox_inches="tight",
        )
        print(f"wrote {output}")
    plt.close(fig)


if __name__ == "__main__":
    main()

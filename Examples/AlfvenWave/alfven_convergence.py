#!/usr/bin/env python3
# GReTe
# Copyright 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.
# SPDX-License-Identifier: GPL-3.0-or-later
# Please refer to LICENSE and NOTICE.md in GReTe's root directory.

"""Run the Alfven wave at several resolutions and measure the convergence order.

Runs the example at each requested N, extracts a 1-D slice with AMReX's
fextract, compares against the analytic translating solution (alfven_error.py)
and writes a log-log convergence plot.

    python3 alfven_convergence.py                    # N = 32, 64, 128
    python3 alfven_convergence.py -N 32 64           # cheaper
    python3 alfven_convergence.py --skip-runs        # re-plot existing output

The wave is uniform in y and z, so the transverse cell COUNT is held fixed
at 16 (the smallest that blocking_factor = 16 divides) and only the transverse
EXTENT is rescaled, as 8*dx, to keep cells cubic.  Cubic cells matter because
GRMHD_ComputeRHS takes a single dx and applies it to every sweep direction.

Two consequences.  Cost grows as N^2 rather than N^3, since only the x count
changes.  And N = 16 is reachable: pinning the transverse count to N/4 instead
would demand 4 cells across, which no blocking_factor >= 6 can divide.

N must be a multiple of 16 (blocking_factor).

Observed order and the time integrator
--------------------------------------
With a FIXED CFL number the measured order is 4, not the 5 of the spatial
AFD-WENO(5,3) scheme, because GRTeclyn integrates with RK4
(`AmrLevel::RK(4, ...)` in GRAmrLevel.cpp; AMReX supports orders 2-4 only, so
RK5 is not available) and `dt = evolution.dt_multiplier * dx` exactly. The
total error is then

    E = C1 dx^5 + C2 (nu dx)^4

and the second term wins as dx shrinks, for any fixed nu. Lowering nu does
not fix this: it only moves the crossover, because the time term still
falls as dx^4 while the spatial term falls as dx^5.

To see the spatial order the timestep has to shrink FASTER than dx, so that
dt^4 keeps pace with dx^5: `dt ~ dx^(5/4)`, i.e. `nu ~ dx^(1/4) ~ N^(-1/4)`.
That is `--dt-scaling 0.25`. SotonGRMHD's own AFD-WENO.ipynb does the same
thing, more aggressively (`cfl = 0.5*(0.5)**((5/4)*i)`, its cell 122,
commented "following Balsara ... to ensure the spatial discretization
dominates").

Cost with `--dt-scaling 0.25` grows as N^(9/4) rather than N^2.
"""
import argparse
import math
import os
import shutil
import subprocess
import sys

import alfven_error

HERE = os.path.dirname(os.path.abspath(__file__))
EXE = os.path.join(HERE, "AlfvenWave3d.gnu.MPI.ex")
PARAMS = os.path.join(HERE, "params.txt")

# The system OpenMPI, matching what the executable is linked against, the
# oneAPI mpirun that may come first on PATH starts N processes that each
# believe they are serial.
MPIRUN = "/usr/bin/mpirun"

# Transverse cell count, held fixed across resolutions; see the module
# docstring.  Must be divisible by blocking_factor (8 in params.txt).
TRANSVERSE_CELLS = 16

FEXTRACT_CANDIDATES = [
    os.path.join(HERE, "../../../amrex/Tools/Plotfile/fextract.gnu.ex"),
    os.path.join(HERE, "../../../../amrex/Tools/Plotfile/fextract.gnu.ex"),
]


def find_fextract():
    for c in FEXTRACT_CANDIDATES:
        if os.path.isfile(c):
            return os.path.abspath(c)
    sys.exit(
        "fextract.gnu.ex not found. Build it with:\n"
        "  cd <amrex>/Tools/Plotfile && make -j8 fextract.gnu.ex"
    )


def run_one(n, stop_time, nproc, dt_multiplier=None, method=None):
    outdir = os.path.join(HERE, f"conv{n}")
    if os.path.isdir(outdir):
        shutil.rmtree(outdir)
    os.makedirs(outdir)
    # Lx is fixed by the wave (k = 1 over one wavelength); the transverse
    # extent follows dx so the cells stay cubic at every N.
    lx = 2.0 * math.pi
    lt = TRANSVERSE_CELLS * lx / n
    cmd = [MPIRUN, "-np", str(nproc), EXE, PARAMS,
           f"evolution.stop_time={stop_time}",
           "amr.plot_int=100000",
           f"amr.n_cell={n} {TRANSVERSE_CELLS} {TRANSVERSE_CELLS}",
           f"geometry.prob_extent={lx!r} {lt!r} {lt!r}",
           f"amr.plot_file=conv{n}/plt"]
    if dt_multiplier is not None:
        # dt = evolution.dt_multiplier * dx exactly (GRAmrLevel.cpp:118), so
        # shrinking this shrinks the RK4 time error as its 4th power while
        # leaving the spatial discretisation untouched, the way to expose
        # the spatial order underneath a time-error-dominated total.
        cmd.append(f"evolution.dt_multiplier={dt_multiplier!r}")
    if method is not None:
        cmd.append(f"grmhd.con2prim_method={method}")
    print(f"  running N={n} ...", flush=True)
    res = subprocess.run(cmd, cwd=HERE, capture_output=True, text=True)
    if res.returncode != 0:
        sys.exit(f"run failed at N={n}:\n{res.stdout[-2000:]}\n{res.stderr[-2000:]}")
    # A non-zero exit is not the only failure mode worth catching.
    for bad in ("con2prim failed", "LU-rejected", "NaN"):
        if bad in res.stdout:
            print(f"    WARNING: run output mentions '{bad}'")


def last_plotfile(n):
    outdir = os.path.join(HERE, f"conv{n}")
    plts = sorted(d for d in os.listdir(outdir) if d.startswith("plt"))
    if not plts:
        sys.exit(f"no plotfiles in {outdir}")
    return os.path.join(outdir, plts[-1])


VARS = {"avec": "Avecy Avecz", "scon": "scony sconz"}


def extract(n, fextract, quantity="avec"):
    slice_path = os.path.join(HERE, f"slice{n}.txt")
    cmd = [fextract, "-d", "0", "-v", VARS[quantity], "-s", slice_path,
           last_plotfile(n)]
    res = subprocess.run(cmd, cwd=HERE, capture_output=True, text=True)
    if res.returncode != 0:
        sys.exit(f"fextract failed at N={n}:\n{res.stderr}")
    return slice_path


def plot(results, png, ylabel=r"$L_1$ error in $(A_y, A_z)$"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ns = [r[0] for r in results]
    l1 = [r[2] for r in results]

    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    ax.loglog(ns, l1, "o-", color="#1f77b4", lw=2, ms=7, label="measured $L_1$")

    # Reference slopes, anchored on the coarsest point.
    n0, e0 = ns[0], l1[0]
    xs = [ns[0], ns[-1]]
    for p, style, colour in ((4, "--", "#d62728"), (5, ":", "#7f7f7f")):
        ax.loglog(xs, [e0 * (n0 / x) ** p for x in xs], style, color=colour,
                  lw=1.5, label=f"$N^{{-{p}}}$ reference")

    ax.set_xlabel("resolution $N$ (cells along $x$)")
    ax.set_ylabel(ylabel)
    ax.set_title("CP Alfven wave: convergence against the analytic solution")
    ax.set_xticks(ns)
    ax.set_xticklabels([str(n) for n in ns])
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(png, dpi=150)
    print(f"\nplot written to {png}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-N", "--resolutions", type=int, nargs="+",
                    default=[16, 32, 64, 128, 256])
    ap.add_argument("-t", "--stop-time", type=float, default=1.0)
    ap.add_argument("-n", "--nproc", type=int, default=4)
    ap.add_argument("--dt-multiplier", type=float, default=None,
                    help="fixed evolution.dt_multiplier for every N "
                         "(default: leave params.txt's 0.25)")
    ap.add_argument("--dt-scaling", type=float, default=None, metavar="Q",
                    help="scale the CFL number as (N0/N)**Q, N0 the coarsest "
                         "resolution, to expose the spatial order underneath "
                         "the RK4 time error. Q=0.25 gives dt ~ dx**1.25 and "
                         "hence dt**4 ~ dx**5. See the module docstring.")
    ap.add_argument("--var", choices=sorted(VARS), default="avec",
                    help="'avec' measures the vector-potential (induction) "
                         "sector, which by design uses no eq. (14) "
                         "correction; 'scon' measures the fluid sector "
                         "actually carried by AFD+HLLE")
    ap.add_argument("--method", choices=["kastaun", "noble"], default=None,
                    help="con2prim method (grmhd.con2prim_method); default: "
                         "whatever params.txt says (kastaun if unset)")
    ap.add_argument("--skip-runs", action="store_true",
                    help="reuse existing conv<N>/ output")
    ap.add_argument("-o", "--output", default="alfven_convergence.png")
    args = ap.parse_args()

    for n in args.resolutions:
        if n % 16 != 0:
            sys.exit(f"N={n} is not a multiple of 16 -- see this file's docstring")

    fextract = find_fextract()

    results = []
    for n in args.resolutions:
        if not args.skip_runs:
            nu = args.dt_multiplier
            if args.dt_scaling is not None:
                base = args.dt_multiplier or 0.25
                nu = base * (args.resolutions[0] / n) ** args.dt_scaling
            run_one(n, args.stop_time, args.nproc, nu, args.method)
        path = extract(n, fextract, args.var)
        ncell, time, l1, linf = alfven_error.errors(path, args.var)
        results.append((ncell, time, l1, linf))

    print(f"\n{'N':>6} {'time':>12} {'L1':>14} {'Linf':>14} {'order':>8}")
    print("-" * 58)
    for i, (n, t, l1, linf) in enumerate(results):
        if i == 0:
            order = ""
        else:
            prev = results[i - 1]
            order = f"{math.log(prev[2] / l1) / math.log(n / prev[0]):8.2f}"
        print(f"{n:6d} {t:12.6f} {l1:14.6e} {linf:14.6e} {order:>8}")

    if len(results) >= 2:
        # Least-squares slope over all points, not just the last pair.
        xs = [math.log(r[0]) for r in results]
        ys = [math.log(r[2]) for r in results]
        k = len(xs)
        mx, my = sum(xs) / k, sum(ys) / k
        num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
        den = sum((x - mx) ** 2 for x in xs)
        print(f"\nleast-squares order over all {k} points: {-num / den:.3f}")

    label = {"avec": r"$L_1$ error in $(A_y, A_z)$",
             "scon": r"$L_1$ error in $(S_y, S_z)$"}[args.var]
    plot(results, os.path.join(HERE, args.output), label)


if __name__ == "__main__":
    main()

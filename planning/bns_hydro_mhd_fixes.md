# Low-resolution BNS runs: setup, numerical choices and results (hydro and MHD)

This note describes the numerical choices that make the low-resolution BNS
runs in `Examples/BNS` stable (`params_bns_lowres.txt`,
`params_bns_lowres_mhd.txt`) and the results they give. The runs used AMReX
`development` (3024ea4) and GRTeclyn 8d6de53e.

## Results

| run | setup | result |
|---|---|---|
| hydro (`params_bns_lowres.txt`) | 5 levels, finest dx = 0.5 (~20 cells per stellar radius), 1 node | t = 0 -> 2500 (12.3 ms): inspiral, merger (t ~ 650-700), remnant. 0 uncorrectable con2prim failures. 324 regrids; the finest level always covered >= 18.75 around each star (R = 10.3). ~165 code units / hour on 192 ranks. |
| MHD (`params_bns_lowres_mhd.txt`) | same grid, 1e15 G interior poloidal seed | t = 0 -> 2182 (stopped by hand): inspiral, merger, remnant. 0 uncorrectable con2prim failures, 0 atmosphere resets. ~190 code units / hour. |

The MHD run is *numerically stable*, not *physically converged*: at
dx = 0.5 the interior field decays by ~35x by t ~ 800 and no merger
amplification is resolved. That needs higher resolution, not a code fix.

## How to run (LORENE-free evolution)

```
# 1. once per grid/seed: LORENE -> AMReX checkpoint (needs LORENE)
mpirun $G/Tools/LoreneToAMReX/LoreneToAMReX3d.gnu.MPI.ex params_bns_lowres_mhd.txt \
     bns.id_checkpoint_only=1 amr.check_file=id_chk amr.plot_int=-1
# 2. evolution (no LORENE/FFTW/GSL in the binary)
mpirun $G/Examples/BNS/BNS3d.gnu.MPI.ex params_bns_lowres_mhd.txt \
     amr.restart=id_chk00000
```

The checkpoint fixes the grid hierarchy (domain, n_cell, max_level) and the
seed field; change any of them and convert again (~5 min on one node).

## Hydro

1. **One dispatching interpolater.** GReTe uses quartic interpolation for
   CCZ4 and a conservative one for matter. Recent AMReX aborts in the RK
   ghost fill when the components of a state have different interpolaters
   (`FillPatcherFill: all components must have the same interpolater`).
   `Source/GRMHD/GRMHDStateInterp.{hpp,cpp}` is a single interpolater that
   dispatches by component: quartic on CCZ4 [0,25),
   `grmhd.matter_interp = cons|quartic|pc` on matter [25,34). It covers
   regrid, `FillCoarsePatch` and the RK ghost fill.
2. **Volume-average restriction for matter.** GRTeclyn averages the state
   from fine to coarse with an unlimited 4th-order operator. At a stellar
   surface (a density jump over a few cells) it overshoots and produces
   tau < 0 or S^2 > (D+tau)^2 on covered coarse cells, which con2prim
   cannot recover. The matter sector is therefore restricted with a volume
   average (`amrex::average_down`), which is conservative and cannot
   overshoot; CCZ4 keeps the 4th-order operator
   (`grmhd.matter_restrict = average|fourth`).
3. **LORENE only for the initial data.** `Tools/LoreneToAMReX` writes the
   initial data as an AMReX checkpoint plus a small `BNSIdMeta` sidecar
   (EOS, star positions and radii needed by the tracker after t = 0).
   `Examples/BNS` restarts from it and links no LORENE/FFTW/GSL; the
   primitives are re-derived after the restart. The result is
   bit-identical to a direct LORENE start (`fcompare`: PLOTFILE AGREE, 34
   variables, 5 levels).
4. **Tracking.** NSTracker on, per-level refine radii 160/80/36/17 around
   each star, regrid every 4 coarse steps (`params_bns_lowres.txt`).

## MHD

With a seeded field, the vector-potential system needs dissipation and a
correct induction source, otherwise B grows exponentially at grid scale at
the stellar surface on the finest level (a factor ~1.4 per fine step, from
t ~ 6). Kreiss-Oliger dissipation on A/Psi (`grmhd.A_ko_sigma`) only
delays this growth. The scheme below follows RAKI (`rmatur/RAKI`), whose
BNS runs use it.

1. **Upwinded gauge sector.** In `SotonAFDFluid.hpp`
   (`add_potential_divergence`) the face states of (A_x, A_y, A_z, Psi) are
   AO(5,3)-reconstructed, combined with the gauge-characteristic HLLE flux
   (speeds -beta^d +- alpha sqrt(gamma^dd)), and corrected with the AFD
   eq. (14) series from the gauge rows of the AFD total-flux derivative.
   Equivalent to RAKI's `raki_gauge::gauge_hlle_flux`.
2. **Upwind part of the transverse A transport (`B_jump`).** The HLL
   electric-field jump term (Del Zanna et al. 2003): for b != dir,
   `coeff * eps_{k dir b} * (Bt+_k - Bt-_k)` at the node, with the fluid
   fast-wave bounds of the cell's two faces. Equivalent to RAKI's
   `raki_induction::ncp_node_dissipation` (`A_dissipation = B_jump`).
3. **Induction source.** `dt A_i += [ijk] V^j Btilde^k`, with
   `V = alpha v - beta` and `Btilde = sqrt(gamma) B`. The Psi flux raises A
   with gamma^{jk}.
   Items 1-3 are `grmhd.A_scheme = raki` (the default); `central` uses
   central AFD derivatives without dissipation and `E = -(v_lower x B)`.
4. **Centred curl(A).** `ComputeBFromA::curl` uses the symmetric AO(5,3)
   centre derivative `weno_deriv_o5` (+-2 points, as RAKI's
   `raki_weno::derivative`) by default (`grmhd.curl_centred = 1`) in the
   RHS, the BNS initial data and the plot output. `afd_deriv_o5` reads
   q[-5..+4] and uses only the left-edge WENO face values, which biases the
   derivative towards +x; for A transported the other way it is
   anti-dissipative. With the centred curl the surface field stays at ~1%
   of the interior field and does not grow.
5. **Lorenz damping vs. time step.** The damping `-xi alpha Psi` is
   integrated explicitly, so `xi * alpha * dt` must stay inside the RK
   real-axis stability interval (~2.5). With dt_coarse = 2, xi = 1.5 makes
   Psi grow on level 0 in vacuum. The BNS parameter files use xi = 0.5
   (the IllinoisGRMHD/RAKI rule xi = 1.5 / dt_max gives 0.75 here).

### Scheme comparison (seeded, finest dx = 0.5, no KO dissipation unless noted)

| A scheme | curl | seed | xi | result |
|---|---|---|---|---|
| central | biased | A_b = 1e5 | 1.5 | NaN at t = 12.4 |
| central + KO sigma = 0.3 | biased | 1e5 | 1.5 | to t = 40, growth restarts at t ~ 36 |
| raki | biased | 1e5 | 1.5 | NaN at t = 34 |
| raki | biased | 1e15 G | 0.5 | to t = 120, but surface B overtakes the interior field |
| raki | centred | 1e5 | 1.5 | surface clean; level-0 blow-up (xi) at t = 92 |
| raki | centred | 1e5 | 0.5 | to t = 150, clean, 0 failures |
| raki | centred | 1e15 G | 0.5 | to t = 2182 through merger, 0 failures |

A_b normalisation: in GReTe's seed A_b = 1e5 gives max |B| = 8.4e-4
(~7e16 G); A_b = 1430 gives ~4e-6. RAKI's A_b = 3739 is calibrated to
1e15 G in its own units.

## Parameters

| parameter | default | meaning |
|---|---|---|
| `grmhd.A_scheme` | `raki` | `raki`: MHD items 1-3 (needs the AFD sweep); `central`: central derivatives, no dissipation |
| `grmhd.curl_centred` | 1 | symmetric curl(A) (MHD item 4); 0 = `afd_deriv_o5` |
| `grmhd.matter_interp` | `cons` | matter-sector regrid interpolation |
| `grmhd.matter_restrict` | `average` | matter-sector fine -> coarse restriction |
| `grmhd.A_ko_sigma` | 0 | optional 6th-order KO on A/Psi (diagnostic) |
| `grmhd.b_growth_check`, `grmhd.b_nan_check`, `grmhd.b_ghost_fill`, `grmhd.probe_rate`, `grmhd.c2p_debug` | off | diagnostics |

## Open points

- Field decay at dx = 0.5 (interior max |B| / 35 by t ~ 800); needs a
  resolution study before any MHD physics.
- No run-time check of `xi * dt_coarse`; a warning would catch MHD item 5.
- TOVAMR shows its own NaN at t ~ 100 independently of the interpolation
  choice; its grids never change, so the interpolater is better tested on a
  moving-grid case (KH AMR or BNS).
- Analysis scripts: `Examples/BNS/analysis/{analyze_tracking.py, slices.py,
  movie.py}`.

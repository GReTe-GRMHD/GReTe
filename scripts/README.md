# scripts/

Post-processing scripts. Both need only Python 3, numpy and matplotlib;
run either with `-h` for every option.

| script | what it plots | input |
|---|---|---|
| `plot_rho_xy.py` | rest-mass density in the xy plane, one PNG per plotfile, with the boxes of every AMR level drawn on top (one colour per level) | AMReX plotfiles (`plt*`) of any GRMHD example |
| `plot_gw_strain.py` | GW strain h+ and hx, \|h\| and the GW frequency against retarded time, for each extraction radius | Psi4 mode files from GRTeclyn's Weyl extraction (`weyl_extraction_mode_22.dat`) |

```bash
python scripts/plot_rho_xy.py <run_dir> --half-width 50 --cgs
python scripts/plot_rho_xy.py <run_dir> --cells --movie   # cell edges of every level, mp4 via ffmpeg
python scripts/plot_gw_strain.py <run_dir>/weyl_extraction_mode_22.dat --mass 2.7 --cgs
```

`plot_rho_xy.py` recovers rho from the conserved variables (ideal gas,
`--gamma`, default 2) and uses the cold solution (eps = 0) where there is
an energy deficit, as GReTe's con2prim does. Cells with `dens <= 0` in
the plotfile have no rho; they are drawn grey and counted in the output.

`plot_gw_strain.py` integrates Psi4 twice by fixed-frequency integration
(Reisswig & Pollney 2011). The cut-off `f0` must lie below the lowest
physical frequency of the mode (default `0.75 |m| / P_orb`, with
`--orbital-period 717` for the BNS initial data). The BNS example does
not write Psi4 yet; the Weyl extraction has to be enabled in its level
class first.

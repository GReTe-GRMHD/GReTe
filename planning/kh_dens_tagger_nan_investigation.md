# Open issue: NaN in `GRAmrLevel::post_timestep` on the KH AMR test

Status: **open**. `Examples/KelvinHelmholtz/params_2d_amr.txt` (refinement
up to level 2, AFD-WENO(5,3), `DensTagger`) aborts with
"NaN in GRAmrLevel::post_timestep". The same setup without refinement
(`params_2d_smoke.txt`, `amr.max_level = 0`) runs with no con2prim
failures. This note records what is known.

## Symptom

- The blowup is localized to a single row of cells at `y=39`, the top edge
  of the valid region of one level-1 box (`(0,8,0)-(63,39,15)`).
- The RHS of `dens` jumps from `O(1)` to `~1.2e8` at one RK stage while
  `dens` itself is still normal (`~2.19`). `dens` becomes `~1.2e5` at the
  next stage through the ordinary RK update.
- `Avec`, `B` and `Bcons` stay exactly zero until con2prim fails; they go
  NaN afterwards, because the electric field in the `Avec` RHS reads the
  failed primitives. The magnetic sector is a consequence, not the cause.
- The stencil reach of `growntilebox(ng_fill = 4)` near the box edge is
  correct (it reaches exactly `y=43`).

The failure is tied to a box edge rather than to the interior stencil,
which points at the coarse/fine ghost fill of the RK sub-stages
(`AmrLevel::storeRKCoarseData` / `FillRKPatch`, backed by
`amrex::FillPatcher`) rather than at the flux divergence.

## Per-component interpolaters in the RK ghost fill

AMReX's RK coarse/fine ghost fill keeps one `FillPatcher` per state type.
AMReX up to 26.09 applied component 0's interpolater to every component
there, ignoring per-component interpolaters registered with
`StateDescriptor::setComponent`; newer AMReX aborts in that case. GReTe
needs quartic interpolation for the CCZ4 sector and a conservative,
limited one for the matter sector.

GReTe handles this without patching AMReX: `GRMHDStateInterp`
(`Source/GRMHD/GRMHDStateInterp.hpp`) is a single interpolater that
dispatches by component, so the matter sector is interpolated
conservatively on every path (regrid, `FillCoarsePatch`, RK sub-stage
ghost fill). Whether this alone removes the box-edge blowup above has not
been established.

## Parameter experiments

| `kh_U1`/`kh_U2` | `tagging.thresholds` | refines? | outcome |
|---|---|---|---|
| 0.5 / -0.5 (committed) | 10.0 | yes | crash reproduces |
| 0.1 / -0.1 | 10.0 | no | inconclusive, level 1 never created |
| 0.3 / -0.3 | 10.0 | no | inconclusive |
| 0.4 / -0.4 | 10.0 | no | inconclusive |
| 0.4 / -0.4 | 1.0 | yes, levels 1 and 2 | no con2prim failures and normal `rhs_dens` at the box edge while level 1 advanced; too short to be conclusive |

`params_2d_amr.txt` keeps `kh_U1 = 0.5`, `kh_U2 = -0.5` and
`tagging.thresholds = 10.0 10.0`.

## Next steps

1. Run `kh_U1 = 0.4`, `kh_U2 = -0.4`, `tagging.thresholds = 1.0 1.0` far
   enough into level 2 to see whether the box-edge blowup recurs.
2. If it recurs, instrument `SotonAFDFluid::add_flux_divergence` to find
   which term of the flux divergence produces the jump.
3. If it does not, confirm with a full run at the committed profile
   (`kh_U1 = 0.5`, `kh_U2 = -0.5`).

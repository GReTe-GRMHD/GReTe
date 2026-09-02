# `DensTagger`: refining on the density gradient

`Source/Tagging/DensTagger.hpp` tags cells on the second derivative of the
conserved rest-mass density `dens`, the same way GRTeclyn's
`Source/Tagging/ChiTagger.hpp` tags on the second derivative of `chi`.
It is used by `Examples/KelvinHelmholtz`.

## The tagger

The criterion is

$$\Delta x\,\sqrt{\textstyle\sum_{ij}\left(\partial_i\partial_j\,\mathrm{dens}\right)^2}\;\ge\;\text{threshold},$$

with the second derivatives from GRTeclyn's `FourthOrderDerivatives`. The
class is header-only, stateless and GPU-portable, like `ChiTagger`. It does
not include `StateVariables.hpp`: `c_dens` comes into scope through
`GRAmrLevel.hpp`'s include of the calling example's `StateVariables.hpp`,
as `c_chi` does for `ChiTagger`.

The threshold is the level's entry of `tagging.thresholds`, which
`GRAmrLevel::regrid()` passes to `tag_cells()`; the tagger needs no
parameters of its own.

## Wiring in an example

Following `BinaryBHLevel`:

- `pre_tag_cells()` fills 2 ghost cells of `c_dens` (the 4th-order
  `d2_scalar` stencil needs them).
- `tag_cells()` constructs `DensTagger(Geom().CellSize(0),
  a_regrid_threshold)` and runs it over the tag box with `ParallelFor`.
  Several taggers can be combined in the same loop; each sets
  `tags(...) = SET` independently, which is a logical OR.
- The example's `GNUmakefile` lists `$(GRETE_SOURCE)/Tagging` in
  `src_dirs`.

## Dynamic-range caveat

`chi` is O(1) everywhere, so one absolute threshold works across the
domain. `dens` spans from the atmosphere floor (`rho_atmo`, typically
`1e-10`) to the stellar core (`~1e-3`). An absolute threshold refines
mainly where `dens` changes sharply, such as a stellar surface or a shear
layer, which is usually what is wanted, but its value is problem-specific.
A relative criterion (e.g. `|d2(dens)| * dx / dens`, or `d2(log(dens))`)
would transfer better between problems but needs care near the atmosphere
floor; it is not implemented.

## Implementation notes

**Periodic ghosts in `pre_tag_cells()`.** The first time `tag_cells` runs
(when the initial grid hierarchy is built), `FillPatch` leaves the
low-index periodic ghosts of `c_dens` at zero. The 4th-order stencil then
sees a jump at every boundary row and the tagger marks almost the whole
domain. `KelvinHelmholtzLevel::pre_tag_cells()` therefore calls
`state_new.FillBoundary(0, NUM_VARS, Geom().periodicity())` after
`FillPatch`; this is a same-level periodic exchange and does nothing where
`FillPatch` already filled the ghosts.

**Threshold for `params_2d_amr.txt`.** With the ghosts filled, the
criterion peaks at about 15-20 on the two shear layers and is about 0 in
the flat regions. `tagging.thresholds = 10.0 10.0` gives localized refined
bands (level 1 about 50% of the domain, level 2 about 19%). A threshold of
20 or more refines nothing; 5 or less refines everything.

The AMR evolution of this setup does not yet complete; see
[kh_dens_tagger_nan_investigation](kh_dens_tagger_nan_investigation.md).

## Possible extensions

- Using `DensTagger` in `TOVAMR` alongside its geometric shell
  (`refine_radius = 1.5 * r_iso * 0.5^level`), so that the refined region
  follows the stellar surface rather than a fixed radius.
- A relative or log-density criterion (see the caveat above).
- A standalone unit test on a synthetic `dens` profile, using
  `Tests/GRMHD/stub_amrex`.

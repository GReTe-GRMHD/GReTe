# Common matter/fluid variables: RePrimAnd vs. Einstein Toolkit (HydroBase/GRHydro/WhiskyTHC/Spritz/AsterX)

Cross-reference of the fluid-state variables used by [RePrimAnd](https://wokast.github.io/RePrimAnd/notation.html)
against the Einstein Toolkit's [`HydroBase`](https://einsteintoolkit.org/thornguide/EinsteinBase/HydroBase/documentation.html)
(which defines the shared primitive-variable interface used by hydro/MHD evolution
thorns such as `GRHydro`, `WhiskyTHC`, and `Spritz`), [`GRHydro`](https://einsteintoolkit.org/thornguide/EinsteinEvolve/GRHydro/documentation.html)
(which additionally defines the evolved/conserved variables), `WhiskyTHC`'s
own evolution thorn `THC_Core` (`WhiskyTHC/THCCore/THC_Core`, whose `interface.ccl` and `con2prim.cc` give the authoritative variable names and
formulas quoted below), `Spritz`, a GRMHD code descended from WhiskyMHD
(`Spritz/Cactus/arrangements/SpritzCode/Spritz`, whose
`interface.ccl` and `src/Spritz_Prim2Con.F90` give its variable names and
formulas), and `AsterX`, the CarpetX/AMReX-based GRMHD code, with its own
reimplementation of `HydroBase` called `HydroBaseX` (`CarpetX/HydroBaseX`). Unlike the other
codes here, AsterX does not inherit the classic Cactus/Carpet `HydroBase`,
`HydroBaseX` is a separate, parallel thorn (same role, same variable names in
most cases) built for the `CarpetX` AMReX driver, of which AsterX (and
`GRTeclyn`) are both descendants.

Geometric units (:math:`G=c=1`) are used throughout, as in RePrimAnd. All
velocities and Lorentz factors below are defined with respect to the Eulerian
observer normal to the spatial foliation.

## Primitive variables

| Symbol | Meaning | RePrimAnd name | HydroBase name | WhiskyTHC (`THC_Core`) name | Spritz name | AsterX name |
|---|---|---|---|---|---|---|
| $\rho$ | Rest-mass (baryon) density | `rho` | `rho` | `HydroBase::rho` (aliased) | `HydroBase::rho` (aliased) | `HydroBaseX::rho` (aliased) |
| $P$ | Fluid pressure | `press` | `press` | `HydroBase::press` (aliased) | `HydroBase::press` (aliased) | `HydroBaseX::press` (aliased) |
| $\epsilon$ | Specific internal energy | `eps` | `eps` | `HydroBase::eps` (aliased) | `HydroBase::eps` (aliased) | `HydroBaseX::eps` (aliased) |
| $v^i$ | Fluid 3-velocity, Eulerian frame | `vel` | `vel[3]` | `HydroBase::vel[3]` (aliased) | `HydroBase::vel[3]` (aliased; `velx/vely/velz` as scalar args in the Fortran `Prim2Con`/`Con2Prim` routines) | `HydroBaseX::vel` (aliased; components `velx,vely,velz`) |
| $W$ | Lorentz factor, Eulerian frame, $W=(1-\gamma_{ij}v^iv^j)^{-1/2}$ | `w_lor` | `w_lorentz` | `HydroBase::w_lorentz` (aliased) | `HydroBase::w_lorentz` (aliased; local var `w`) | *(no grid variable at all, `HydroBaseX` doesn't declare `w_lorentz`; AsterX recomputes it on the fly as a local `w_lorentz` via `calc_wlorentz(v_low,v_up)` everywhere it's needed, e.g. in `prim2con.hxx`, `source.cxx`)* |
| $z^i=Wv^i$ | Lorentz-factor-weighted velocity (better-behaved than $v^i$ near $W\to\infty$) | `z` | *(no analogue)* | `THC_Core::zvec[3]`, evolved as the primitive itself in the con2prim, not just derived | *(no analogue, recovers $v^i$, $W$ directly)* | *(no analogue, recovers $v^i$, $W$ directly, like Spritz)* |
| $h = 1+\epsilon+P/\rho$ | Relativistic specific enthalpy | `h` | *(derived; not stored)* | *(derived; not stored)* | *(derived; not stored)* | *(derived; not stored, computed inline as `rhoenthalpyW2`$=\rho hW^2$ in `source.cxx`)* |
| $c_s$ | Adiabatic sound speed | `csnd` | *(not stored; computed internally)* | `THC_Core::csound` | *(not stored; computed internally, e.g. via `EOS_Omni_cs2`)* | *(not stored; local `cs2_rc` computed per-EOS in `fluxes.cxx` for the characteristic speeds)* |
| $T$ | Temperature | `temp` | `temperature` | `HydroBase::temperature` (aliased) | `HydroBase::temperature` (aliased) | `HydroBaseX::temperature` (aliased) |
| $s$ | Specific entropy per baryon | `sentr` | `entropy` | `HydroBase::entropy` (aliased) | *(not evolved as a primitive; `Constrain_Temp_now`/EOS calls handle entropy consistency)* | `HydroBaseX::entropy` (aliased) |
| $Y_e$ | Electron fraction | `ye` | `Y_e` | `HydroBase::Y_e` (aliased) | `HydroBase::Y_e` (aliased; gated by parameter `evolve_Y_e`) | `HydroBaseX::Ye` (aliased; note the different spelling, no underscore, unlike classic `HydroBase::Y_e`), currently wired only as a `dummy_Ye=0.5` placeholder in `con2prim.cxx`/`con2prim_rpa.cxx` (`// TODO: Correctly reconstruct Ye` in `fluxes.cxx`), i.e. tabulated-composition support is not yet complete |
| $\sqrt{\gamma}$ | Square root of 3-metric determinant (volume element) | *(used inline in formulas, not a named variable)* | *(n/a)* | `THC_Core::volform` (named `V_c` in the `con2prim.cc` formulas) | `sqrt(det)` computed inline via the aliased `SpatialDet` function (no dedicated grid variable) | `sqrt_detg`, a local variable computed inline via `calc_det(g)` (no dedicated grid variable) |
| $B^i$ | Magnetic field, Eulerian/lab frame | `B` | `Bvec[3]` | *(none, WhiskyTHC is a pure-hydro code, no MHD)* | `Spritz::Bx, By, Bz` (group `Spritz_mhd_vector_var`) | `HydroBaseX::Bvec` (aliased; components `Bvecx,Bvecy,Bvecz`) |
| $E^i$ | Electric field, Eulerian/lab frame | `E` | *(not stored as a primitive)* | *(none)* | `Spritz::Ex, Ey, Ez` (private group `Spritz_mhd_E_var`, "located on cells' hedges", i.e. edges, for constrained transport) | *(no grid variable, `AsterX::interface.ccl` declares `Ex,Ey,Ez` but they are commented out; the electric field is instead computed on the fly where needed for the flux-CT–style update, exactly as commented out of the interface)* |
| $b^\mu$ (comoving/fluid-frame magnetic 4-vector) | Alternative MHD variable: magnetic field as measured by an observer comoving with the fluid, with $b^2=b^\mu b_\mu$ and $\alpha b^0\equiv$ `bst` | *(uses Eulerian $B^i,E^i$ instead)* | *(uses Eulerian $B^i,E^i$ instead)* | *(no MHD)* | Computed inline in `Spritz_Prim2Con.F90`/`Spritz_Con2Prim_MHD.F90` as local variables `bst`, `bsx/bsy/bsz`, `bs2`, **not** grid functions | Computed inline in `prim2con.hxx`/`source.cxx` as local variables `bst`/`bs0` ($=\alpha b^0$ or $b^0$, naming varies slightly between the two files), `b_low`/`bs`, `bs2`, **not** grid functions; same physics and near-identical variable names to Spritz, confirming AsterX's con2prim/prim2con machinery is a direct descendant of the Spritz/WhiskyMHD formalism |
| $A_i$ | Vector potential (for constrained transport of $B^i$) | *(no analogue)* | `Avec[3]` (optional) | *(none)* | `Spritz::Avec_x, Avec_y, Avec_z`, staggered grid functions (`Prolongation="STAGGER011"` etc.) | `AsterX::Avec_x, Avec_y, Avec_z`, staggered grid functions (`CENTERING={cvv},{vcv},{vvc}`), **identical short names to Spritz** |
| $\Psi$ | GLM scalar potential for divergence-cleaning (time component of the 4-potential) | *(no analogue)* | `Aphi` (optional) | *(none)* | `Spritz::psi_mhd` (staggered, `Prolongation="STAGGER111"`) | `AsterX::Psi` (staggered, `CENTERING={vvv}`; doc string: *"t-component of vector potential: sqrt(det(gamma_ij))\*Phi"*, same definition as Spritz's $\Psi_\mathrm{mhd}=\sqrt\gamma\Phi$, different short name) |

Notes:
- `HydroBase` publishes these primitives as the common interface shared by
  all Einstein Toolkit hydro/MHD evolution thorns (`GRHydro`, `WhiskyTHC`,
  `Spritz`, `IllinoisGRMHD`, etc.); both `THC_Core`'s and `Spritz`'s
  `interface.ccl` explicitly `inherits: ... HydroBase ...` and read/write
  `rho`, `press`, `eps`, `vel`, `w_lorentz`, `temperature`, `Y_e` (and, for
  WhiskyTHC, `entropy`) through that aliasing rather than declaring their own
  copies; neither thorn's `interface.ccl` redeclares these as its own grid
  functions.
- `Abar` (average atomic mass) and `hydro_excision_mask` are additional
  `HydroBase` grid functions with no RePrimAnd counterpart (composition
  auxiliary and excision bookkeeping respectively, not fluid state).
- RePrimAnd's $z=Wv$ is explicitly realized in WhiskyTHC as the primitive
  `THC_Core::zvec[3]`, confirming it is not just a theoretical convenience,
  WhiskyTHC's conservative-to-primitive solver (`con2prim.cc`) recovers
  `zvec` directly instead of recovering $v^i$ and $W$ separately. Spritz, by
  contrast, recovers $v^i$ and $W$ directly (no $z$-type variable).
  Confirmed in `Spritz_Con2Prim_MHD.F90`.
- WhiskyTHC has no magnetic/electric field variables at all (confirmed by
  `interface.ccl` across every `WhiskyTHC` thorn); it is a purely
  hydrodynamic evolution code. **Spritz** and **AsterX**, by contrast, are
  full GRMHD codes and both carry a much larger set of MHD-specific variables
  than either RePrimAnd's notation or `HydroBase`/`GRHydro` alone would
  suggest, notably a constrained-transport vector potential (`Avec`), a GLM
  divergence-cleaning scalar (`psi_mhd`/`Psi`), and a fluid-frame (comoving)
  $b^\mu$ magnetic-field formalism computed on the fly from $B^i$, $v^i$, $W$
  (`bst`$=\alpha b^0$, `bs2`$=b^\mu b_\mu$) rather than RePrimAnd/`HydroBase`'s
  Eulerian-frame $B^i$/$E^i$ split, the two are physically equivalent
  (related by $E^i=-\epsilon^{ijk}v_jB_k$ in ideal MHD) but expressed
  differently in the source.
- **AsterX is unusual among the codes here in not storing $W$ (or a
  $z^i$-type variable) as a grid function at all**, even `w_lorentz`, which
  every other code here treats as either a stored primitive (`HydroBase`,
  Spritz) or an evolved primitive-in-disguise (WhiskyTHC's `zvec`), is
  recomputed from $v^i$ wherever needed via a small inline helper
  (`calc_wlorentz`). This is consistent with the CarpetX/AsterX design
  philosophy of favoring cheap on-the-fly recomputation over persistent
  auxiliary grid functions.
- `HydroBaseX`'s primitive set and short names are otherwise a near-exact
  match to classic `HydroBase` (`rho`, `press`, `eps`, `vel`, `temperature`,
  `entropy`, `Bvec`); the one naming divergence is `Ye` (no underscore)
  vs. `HydroBase`'s `Y_e`. AsterX's actual use of `Ye` is currently only a
  placeholder (`dummy_Ye = 0.5` in `con2prim.cxx`), so full tabulated-EOS /
  composition support is evidently still in progress as of this checkout.

## Evolved (conserved) variables

`HydroBase` does not define conserved variables; these are owned by each
evolution thorn. `GRHydro`'s, `WhiskyTHC`'s (`THC_Core`'s), `Spritz`'s, and
`AsterX`'s conserved variables all follow the same conventions as RePrimAnd's
(tensor densities incorporating a factor of $\sqrt{\gamma}$, the square root
of the 3-metric determinant), and, remarkably, (almost) all of them use
*identical* short names for the hydrodynamic conserved variables:

| Symbol | Meaning | RePrimAnd name | GRHydro name | WhiskyTHC (`THC_Core`) name | Spritz name | AsterX name |
|---|---|---|---|---|---|---|
| $D=\sqrt{\gamma}\,\rho W$ | Evolved mass density | `dens` | `dens` | `THC_Core::dens` | `Spritz::dens` | `AsterX::dens` |
| $\tau=\sqrt{\gamma}\left(\rho W(hW-1)-P+\tfrac12(E^2+B^2)\right)$ | Evolved energy density | `tau` | `tau` | `THC_Core::tau` | `Spritz::tau` | `AsterX::tau` |
| $S_i=\sqrt{\gamma}\left(\rho h W^2 v_i+\epsilon_{ijk}E^jB^k\right)$ | Evolved momentum density | `scon` | `scon` | `THC_Core::scon[3]` | `Spritz::scon[3]` (components via local vars `sx,sy,sz`) | `AsterX::mom` (components `momx,momy,momz`); the one hydrodynamic conserved variable whose *short name* actually differs across codes (`scon`/`Sj` vs. `mom`) |
| $B_c^i=\sqrt{\gamma}\,B^i$ | Evolved (densitized) magnetic field | `bcons` | `Bcons` | *(none, no MHD)* | `Spritz::dBx, dBy, dBz` (group `Spritz_mhd_evolved_var`; doc string: *"these are sqrt(det(gamma_ij))\*B^k, i.e. the variables evolved by MoL"*) | `AsterX::dB` (components `dBx,dBy,dBz`; doc string: *"Densitized magnetic field components: sqrt(det(gamma_ij))\*B^k"*, **identical component names and near-identical doc string to Spritz**) |
| $Y_e^T = D\,Y_e$ | Evolved electron-fraction tracer | `tracer_ye` | *(thorn-specific conserved tracer)* | Split into `THC_Core::densxn`/`densxp` (densitized neutron/proton mass density) when using a nuclear (tabulated) EOS; the plain ideal-gas system doesn't evolve $Y_e$ at all | `Spritz::Y_e_con`, a single conserved tracer variable, doc string *"Conserved electron fraction"* | *(not yet evolved, consistent with `Ye` being only a placeholder in the primitive sector; no conserved $Y_e$-tracer grid variable exists in `AsterX::interface.ccl`)* |

AsterX additionally stages the magnetic field on a staggered grid before
densitizing it, matching Spritz's staggered `B` handling: `Bx_stag,
By_stag, Bz_stag` (face-centered $B^i$, computed from the curl of `Avec`
in `computeBfromA.cxx`) and `dBx_stag, dBy_stag, dBz_stag` (their densitized,
still-staggered counterparts), before these are interpolated to the
cell-centered `dB`/`dBvec` used in `prim2con`/`source.cxx`.

`con2prim.cc` in `THC_Core` spells out the same relations as RePrimAnd's,
variable name for variable name (with $V_c=\sqrt{\det g_{ij}}=\sqrt{\gamma}$
= `volform`):
```
D     = V_c W rho
S_i   = V_c W^2 rho h v_i
tau   = V_c W^2 ( v^2 (rho W/(1+W) + P) + rho eps )   [Newtonian-safe form]
Y_e^T = D Y_e
```

`Spritz_Prim2Con.F90` gives the analogous (Valencia-formalism, ideal-MHD)
relations, written in terms of the comoving magnetic 4-vector $b^\mu$
(`bst`$=\alpha b^0$, `bs2`$=b^2=b^\mu b_\mu$, `bsx/bsy/bsz`$=b_i$) rather than
$E^i,B^i$ directly:
```
dens = sqrt(det) * rho * w
sx   = sqrt(det) * ( (rho*(1+eps)+press+bs2)*w**2 * vlowx - bst*bslowx )
tau  = sqrt(det) * ( (rho*(1+eps)+press+bs2)*w**2 - (press+0.5*bs2) - bst**2 ) - dens
dBx  = sqrt(det) * Bx
```
This is algebraically the same $\tau=\sqrt{\gamma}\left(\rho W(hW-1)-P+
\tfrac12(E^2+B^2)\right)$ and $S_i=\sqrt{\gamma}(\rho h W^2 v_i+\epsilon_{ijk}
E^jB^k)$ as RePrimAnd's, with the $\tfrac12(E^2+B^2)$/$\epsilon_{ijk}E^jB^k$
electromagnetic terms re-expressed via $b^2$/$b_i$/$\alpha b^0$ instead, a
different but equivalent MHD parametrization, common to comoving-frame GRMHD
codes.

`AsterX/AsterX/src/prim2con.hxx` implements essentially the *same* formula as
Spritz, variable-for-variable, confirming the shared comoving-$b^\mu$
lineage:
```cpp
cv.dens = sqrt_detg * pv.rho * w_lorentz;
cv.mom  = sqrt_detg * (w_lorentz*w_lorentz*(pv.rho*(1.0+pv.eps)+pv.press+bs2)*v_low
                       - bst*b_low);
cv.tau  = sqrt_detg * (w_lorentz*w_lorentz*(pv.rho*(1.0+pv.eps)+pv.press+bs2)
                       - (pv.press+0.5*bs2) - bst*bst) - cv.dens;
cv.dBvec = sqrt_detg * pv.Bvec;
```
(`bst`$=\alpha b^0$, `b_low`$=b_i$, `bs2`$=b^2$, same roles, same names, as
Spritz's `bst`/`bsx,bsy,bsz`/`bs2`.)

## Sources

- RePrimAnd notation table: `RePrimAnd/docsrc/sphinx/notation.rst`, published at https://wokast.github.io/RePrimAnd/notation.html
- `HydroBase` documentation: https://einsteintoolkit.org/thornguide/EinsteinBase/HydroBase/documentation.html
- `GRHydro` documentation: https://einsteintoolkit.org/thornguide/EinsteinEvolve/GRHydro/documentation.html
- `WhiskyTHC`: `THCCore/THC_Core/interface.ccl` (grid function declarations and descriptions) and `THCCore/THC_Core/src/con2prim.cc` (conserved-variable formulas and primitive/conserved name tables in `thc_claws.cc`)
- `Spritz` (`Cactus/arrangements/SpritzCode/Spritz`): `interface.ccl` (grid function declarations/doc strings) and `src/Spritz_Prim2Con.F90`/`src/Spritz_Con2Prim_MHD.F90` (conserved-variable and comoving-frame MHD formulas); `README` (Spritz's lineage from WhiskyMHD)
- `AsterX`: `interface.ccl` (grid function declarations/doc strings) and `src/{prim2con.hxx,source.cxx,fluxes.cxx,con2prim.cxx,computeBfromA.cxx}` (conserved-variable, source-term, and MHD formulas)
- `HydroBaseX` (`CarpetX/HydroBaseX`): `interface.ccl`: the CarpetX/AMReX-native reimplementation of `HydroBase` that `AsterX` inherits from
- Einstein Toolkit parameter files (e.g. `tov_collapse.par`, `benchmark_bns_ls220.par`) confirm these `HydroBase::`/`GRHydro::` variable names are the ones used in practice for setting up simulations.

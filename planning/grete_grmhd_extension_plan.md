# GRMHD module: design notes

GReTe adds an ideal-GRMHD fluid coupled to CCZ4 on top of GRTeclyn's
AMReX core, much as `AsterX` sits alongside `CarpetX`. The code lives in
`Source/GRMHD/`; `Source/GRMHD/CODE_MAP.md` describes it file by file. This
note records the design choices behind it and the reasons for them. The
section numbers are cited from the source code.

## 1. Repository and build integration

GRTeclyn is a plain GNUmakefile/AMReX build, not a Cactus arrangement.
Each example's `GNUmakefile` includes AMReX's own `Make.package` files and
GRTeclyn's `Make.defs`/`Make.rules`, and collects the sources of GRTeclyn's
`Source/*` directories, `Source/GRMHD` and the example directory itself
with wildcards (GRTeclyn ships no `Source/*/Make.package` manifests). The
layout mirrors GRTeclyn's own (`Source/`, `Examples/`, `Tests/`). No external con2prim
library is linked.

## 2. Variable conventions: GRHydro naming throughout

GReTe uses the naming shared by GRHydro, WhiskyTHC and Spritz (see
[matter_variables](matter_variables.md)), not AsterX's `mom`/`dB` or
Spritz's raw `Bx,By,Bz`:

| Role | Symbol | Name |
|---|---|---|
| Rest-mass density | $\rho$ | `rho` |
| Pressure | $P$ | `press` |
| Specific internal energy | $\epsilon$ | `eps` |
| Eulerian 3-velocity | $v^i$ | `vel` (`velx,vely,velz`) |
| Eulerian magnetic field | $B^i$ | `Bvec` (`Bvecx,Bvecy,Bvecz`) |
| Evolved mass density | $D$ | `dens` |
| Evolved momentum density | $S_i$ | `scon` (`sconx,scony,sconz`) |
| Evolved energy density | $\tau$ | `tau` |
| Densitized magnetic field | $B^i_c$ | `Bcons` (`Bconsx,Bconsy,Bconsz`) |

GRHydro evolves `Bcons` directly. GReTe evolves the vector potential
instead (§5, §6), so it adds two variables, named in the same style as
`vel`/`Bvec`:

| Role | Symbol | Name |
|---|---|---|
| Vector potential | $A_i$ | `Avec` (`Avecx,Avecy,Avecz`) |
| Scalar potential (generalized Lorenz gauge) | $\Psi_\mathrm{mhd}=\sqrt\gamma\,\Phi$ | `Psi` |

`Bcons` is derived from `Avec` (§6) and is not evolved.

## 3. State layout: evolved vs. derived quantities

**Evolved** (in each example's `StateVariables.hpp` enum, integrated by
GRTeclyn's RK/MoL core): `dens, sconx, scony, sconz, tau, Avecx, Avecy,
Avecz, Psi`, nine components.

**Derived, not evolved**: `rho, press, eps, velx, vely, velz, Bvecx, Bvecy,
Bvecz`. They live in a separate `amrex::MultiFab`, the primitive cache
(`GRHydroPrimVariables.hpp`), owned by `GRMHDAmrLevel` (`m_prim_mf`). B is
recomputed from `curl(Avec)` and the fluid primitives are recovered by
con2prim (§7) at the start of each RHS evaluation. After a regrid,
`GRMHDAmrLevel::specific_post_regrid` rebuilds the cache from the conserved
state. GRTeclyn's RK core needed no changes for this.

## 4. The fluid update: AFD AO(5,3) + HLLE, dimension-by-dimension

The RHS for `dens, scon, tau` is the sum of three 1-D sweeps, one per
coordinate direction. Each stencil extends only along the swept direction,
and all three sweeps contribute to the same RK-stage RHS (this is not
Strang splitting). The AFD method itself is described in
[afd_weno_vs_finite_volume](afd_weno_vs_finite_volume.md).

There are two sweeps, selected by `grmhd.use_soton_afd`:

- **`SotonAFDFluid`** (`use_soton_afd = 1`, used by every shipped
  parameter file). Per direction: reconstruct the primitives to the faces
  with `weno_recon_o5`, interpolate the metric to each face with a
  6th-order pointwise stencil, call HLLE at each face, build
  `G = A d_i U + C_m d_i g_m` from the full AFD Jacobian
  (`SotonAFDJacobian.hpp`, `SotonAFDTotalFlux.hpp`) and add the eq. (14)
  correction. `grmhd.afd_force_minmod = 1` replaces WENO(5,3) with a MINMOD
  reconstruction and skips the correction.
- **`GRMHDSweepDirection`** (`use_soton_afd = 0`, `GRMHDFluxes.hpp`), the
  legacy sweep. It uses the cell-centred metric at both faces and needs
  `GRMHD_FluxJacobian`, which is not implemented (§8).

The geometric source terms are added once per cell, not once per
direction (`GRMHDSources.hpp`, from [spritz_equations](spritz_equations.md)
§3). They need only $\alpha,\beta^i,\gamma_{ij},K_{ij}$ and $T^{\mu\nu}$.

## 5. Vector and scalar potential: AFD derivatives, no Riemann solver

Spritz and AsterX evolve $A_i$ on a staggered grid with constrained
transport. GReTe keeps `Avec` and `Psi` cell-centred, like every other
variable, and uses AFD as a pointwise derivative operator. The evolution
equations are the generalized-Lorenz-gauge ones from
[spritz_equations](spritz_equations.md) §5:
$$\partial_tA_m=-E_m-\partial_m\!\left(\alpha\frac{\Psi}{\sqrt\gamma}-\beta^jA_j\right),\qquad
\partial_t\Psi=-\partial_j\!\left(\alpha\sqrt\gamma\,A^j-\beta^j\Psi\right)-\xi\alpha\Psi.$$

$E_m$ is evaluated pointwise from the ideal-MHD relation
$\vec E=-\vec v\times\vec B$ using the primitive cache
(`VectorPotentialRHS.hpp`). By default (`grmhd.A_scheme = raki`) the
gauge terms get an HLLE flux and the AFD correction inside the AFD sweep.

## 6. Magnetic field from the vector potential

$B^i=B^i_\mathrm{background}+[ijk]\,\partial_jA_k/\sqrt\gamma$, computed
once per RHS evaluation into the primitive cache (`ComputeBFromA.hpp`). The
derivative is `AFDAO5::afd_deriv_o5`, which is 5th order, rather than a
2nd-order central difference (AsterX's `computeBfromA.cxx`) or the 4th-order
centre derivative of `weno_recon_o5`: a lower-order B would cap the whole
evolution at that order. A uniform field cannot be the curl of a periodic
vector potential, so it is carried separately as `grmhd.B_background`.

## 7. Conservative ↔ primitive conversion

con2prim is GReTe's own: the Noble et al. (2006) 2D solver
(`Con2PrimNoble.hpp`, ported from GRHydro) wrapped with GReTe's speed limit
and atmosphere rules (`Con2PrimDispatch.hpp`). Both are
`AMREX_GPU_HOST_DEVICE`. `GRHydroCon2Prim` is the host-side wrapper that
holds the run-time parameters (`con2prim_gamma_ideal`, `rho_atmo`,
`rho_strict`, `z_lim`). prim2con is `PrimToCons::to_conserved`, also
`AMREX_GPU_HOST_DEVICE`. con2prim receives the densitized field
`Bcons = sqrt(gamma) B^i` built from §6's B. Points that cannot be
recovered are reset to the atmosphere and counted. $Y_e$ is not evolved.

## 8. Externally specified interfaces

`GRMHDExternal.hpp` declares three functions the rest of the module calls:

- **HLLE solver** (`GRMHD_HLLE`): implemented header-only in
  `SotonHLLE.hpp`.
- **Stress-energy tensor** (`GRMHD_ComputeEMTensor` for the ADM-projected
  quantities that `CCZ4RHSWithMatter` needs, and
  `GRMHD_ComputeStressTensor4D` for the 4-D components the source terms
  need): implemented header-only in `SotonEMTensor.hpp` from one shared
  core, with
  $T^{\mu\nu}=(\rho h+b^2)u^\mu u^\nu+(p_\mathrm{gas}+p_\mathrm{mag})g^{\mu\nu}-b^\mu b^\nu$
  ([spritz_equations](spritz_equations.md) §2).
- **Flux Jacobian** (`GRMHD_FluxJacobian`, 5×5 on the fluid sector, B
  fixed): only the legacy sweep needs it, and it is not implemented; the
  stub in `GRMHDExternal.cpp` aborts. The AFD sweep uses
  `SotonAFDJacobian.hpp` instead.

## 9. Boundary conditions and ghost zones

Boundary conditions use GRTeclyn's `BoundaryConditions` mechanism, as for
CCZ4: each component's parity/type is registered in
`state_variable_set_up` from the parameter file (`foextrap`,
`reflect_even`, `reflect_odd` or periodic). `GRMHDAmrLevel` additionally
sets one interpolater per state type (quartic for CCZ4, conservative and
limited for the matter sector by default, see `GRMHDStateInterp.hpp`).

The AFD path needs `evolution.num_ghosts >= 5`:
`max(curl_radius = 5, fluid_radius = 4)`, because the curl of `Avec` and
the fluid sweep are evaluated one after the other, not nested.
`GRMHDRHS.cpp` checks this at run time.

## 10. Open points

- **Multi-dimensional AFD.** The dimension-by-dimension extension (§4, §5)
  is the standard approach for FD-WENO schemes, but it has not been checked
  against Balsara's paper for multi-D-specific correction terms.
- **Legacy sweep.** `GRMHDSweepDirection` lacks a flux Jacobian (§8), uses
  the cell-centred metric at both faces, and builds its correction from a
  flat-space estimate of the conserved state.
- **Levi-Civita factors.** `VectorPotentialRHS::electric_field` uses the
  flat Levi-Civita symbol on lowered velocity components. The standalone
  `SotonAFDJacobian::soton_afd_block_HA` and `SotonAFDFluid::curl_of_dA`
  omit the `1/sqrt(gamma)` factor that `ComputeBFromA::curl` applies; the
  AFD sweep does not use them.
- **AO(7,3).** Not used. See
  [afd_weno_vs_finite_volume](afd_weno_vs_finite_volume.md) §6 before
  raising the order.

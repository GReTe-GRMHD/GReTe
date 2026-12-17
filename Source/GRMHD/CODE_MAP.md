# `Source/GRMHD/`: Code Map

Ideal-GRMHD matter module for GRTeclyn. Below is a summary of what each file
does and the single most important mathematical expression in it. The
overall design of the directory lives in
`planning/grete_grmhd_extension_plan.md`; the code is still an unbuilt /
unrun scaffold (see `README.md`).

Evolved variables: the fluid conserved sector `(dens, scon_i, tau)` and the
magnetic sector via the vector/scalar potential `(A_i, Psi)`. The magnetic
field `B^i` is not evolved directly; it is derived from `curl(A)` every
step.

---

## Core numerical operator

### `AFDAO5.hpp`
AFD-WENO AO(5,3) reconstruction (`weno_recon_o5`) and boundary-zone
derivative (`weno_bz_o5`) kernels. The auto-generated coefficients of
Balsara's (2024) symbolic derivation, reduced to the single order this
project uses (a centred 5th-order stencil blended with fixed 3rd-order
biased sub-stencils). The central 5-point stencil plus three biased 3-point
stencils are blended via smoothness indicators `beta_j` and `tau` using the
linear-optimal `gamma` weights; the outputs are the pointwise values at the
cell edges `qL`, `qR` and the centre derivative `dq0`.

Most important expression: the AO(5,3) flux-correction series (raises the
order without breaking conservation form):
```
F_num = F_riemann + c0 · dx^2 · d²F/dx²  +  c1 · dx^4 · d⁴F/dx⁴
c0 = -1/24 ,   c1 = 7/5760
```
`afd_deriv_o5` also uses this form as a pure high-order derivative operator:
`df/dx|_i = (f_{i+1/2} − f_{i−1/2})/dx + c0·dx²·(d2_{i+1/2} − d2_{i−1/2})/dx
+ c1·dx⁴·(d4_{i+1/2} − d4_{i−1/2})/dx`, which yields a measured convergence
order of 5.00 (the centred `weno_deriv_o5` only reaches 4).

---

## External interface and data types

### `GRMHDExternal.hpp` / `GRMHDExternal.cpp`
Declarations of the three pieces the design deliberately leaves to be
"supplied externally": the HLLE Riemann solver, the GRMHD flux Jacobian,
and the ideal-MHD stress-energy tensor. Also the module's common plain-data
structs: `GRMHDPrimState` (rho, press, eps, vel^i, B^i), `GRMHDConsState`
(dens, scon_i, tau) and `GRMetricState` (alpha, beta^i, gamma_ij). The HLLE
solver and the stress-energy tensor are defined header-only in
`SotonHLLE.hpp` / `SotonEMTensor.hpp`; only `GRMHD_FluxJacobian` is a
stub in the `.cpp` that calls `amrex::Abort()` (reached only on the legacy
`use_soton_afd = 0` path).

Most important expression: the ideal-MHD stress-energy tensor (given in the
header comment):
```
T^{μν} = (ρh + b²) u^μ u^ν + (p_gas + b²/2) g^{μν} − b^μ b^ν
```

### `GRHydroPrimVariables.hpp`
Component indices of the derived primitive-variable cache
(`p_rho, p_press, p_eps, p_vel{x,y,z}, p_Bvec{x,y,z}`) and the name list.
This cache is not integrated by MoL/RK; it is a field living in its own
`amrex::MultiFab`, refilled by con2prim every RHS evaluation. No math; it
just notes that it holds the result of the `B^i = curl(A^i)` relation.

### `GRHydroVars.hpp`
The `matter_t::Vars` type that `CCZ4RHSWithMatter` expects.
`GRHydroConsVars` provides accessors for `dens/scon/tau` and `Avec/Psi`
from the main state array; `GRHydroPrimVars` provides accessors for
`rho/press/eps/vel/Bvec` from the separate cache; `GRHydroVars` combines
both. Pure accessor code, no equations.

### `GRHydroD1Vars.hpp`, `GRHydroD2Vars.hpp`, `GRHydroAdvecVars.hpp`
The `D1Vars/D2Vars/AdvecVars` types `CCZ4RHSWithMatter` requires,
deliberately empty beyond the CCZ4 base classes. Rationale: the RHS of the
GRMHD conserved variables comes from a separately scheduled AFD sweep, not
from the local per-cell `add_matter_rhs` hook, so no finite differences of
the primitives are needed. No equations.

---

## Primitive recovery

### `GRHydroCon2Prim.hpp` / `GRHydroCon2Prim.cpp`, `Con2PrimIdealGas.hpp`, `EOSIdealGas.hpp`
Conservative ↔ primitive conversion, in-house (no RePrimAnd dependency --
see `planning/grete_reprimand_replacement_plan.md`). Implements the same
Kastaun, Kalinani & Ohme (2021) 1D bracketed master-function algorithm
RePrimAnd's own `con2prim_mhd` uses, transcribed from and cross-checked
against RePrimAnd's `con2prim_imhd.cc` and AsterX's independent native
port of the same algorithm. `Con2PrimIdealGas::recover`/`to_conserved`
are plain, stateless `AMREX_GPU_HOST_DEVICE` functions -- `GRHydroCon2Prim`
is a thin host-side wrapper around them for callers that want the
class-based interface, not a heap-allocated object. `recover` finds the
primitives from `(dens, scon, tau, B_cons)` via a bracketed root-find
(no Newton seed needed, unlike RePrimAnd's own API shape -- see
`Con2PrimIdealGas.hpp`); `to_conserved` does the inverse in closed form,
reusing `SotonEMTensor.hpp`'s already-verified b^mu/W/v_i machinery so
it stays in the same magnetized-fluid convention as the stress-energy
tensor and the HLLE flux.

Most important expressions:
```
P = (Γ − 1) ρ ε                                     (EOSIdealGas::press)
cs^2 = Γ P / (ρ h),  h = 1 + ε + P/ρ                 (EOSIdealGas::sound_speed_sqr)
mu = 1/(h W)                    (Con2PrimIdealGas::detail::FRoot's root variable)
```

### `Con2PrimNoble.hpp`, `Con2PrimDispatch.hpp`, `Con2PrimMethodParam.hpp`
A second con2prim method, chosen with `grmhd.con2prim_method = kastaun | noble`
(default `kastaun`). `Con2PrimNoble` is the Noble et al. (2006) 2D
Newton-Raphson for (W, v^2), ported from GRHydro's `GRHydro_Con2PrimM_ptold`
with its helper names and constants (GPLv2+). It is seeded with the previous
primitives (GRMHDRHS.cpp reads them from prim_mf before overwriting them) and
falls back to v = 0, eps = tau/dens if they are unusable.
`Con2PrimDispatch::recover_with_fallback` calls the chosen method; for
`kastaun` it is exactly `Con2PrimIdealGas::recover_with_fallback`. For `noble`
it applies Kastaun's rules to the result: W > sqrt(1 + z_lim^2) fails at a
dense point and is speed-limited (rho = d/w_lim, v scaled to v_lim) at low
density; failures get the same low-density atmosphere fallback. When Noble's
root has rho0 <= 0 or u <= 0 (GRHydro's `epsnegative`, which also covers the
spurious collapsed-enthalpy root), the point is recovered again with GRHydro's
polytropic con2prim (`GRHydro_Con2PrimM_Polytype_pt`, `detail::poly`) at
K = 0, i.e. cold matter with eps = press = 0. That is the same state
Kastaun reaches by clamping eps. `con2prim_acc` / `con2prim_max_iter` apply to kastaun only.

---

## Riemann solver and stress-energy tensor (Soton ports)

### `SotonHLLE.hpp`
GPU-callable HLLE Riemann solver ported from RAKI, our own GRMHD thorn
(`Soton_HLLE2.cc` in its earlier version, SotonGRMHD). `state_and_flux` produces, from one primitive state,
the densitized conserved state `U`, the physical flux `F`, and the
characteristic speeds `λ_∓`; `GRMHD_HLLE` combines the two side states.
Floor values and a `det(γ)` floor are genuine runtime clamps (not asserts)
so atmosphere regions do not produce NaN.

Most important expression: the HLLE numerical flux:
```
F* = ( sR·F_L − sL·F_R + sL·sR·(U_R − U_L) ) / (sR − sL)
```
Wave speeds: `λ_∓ = α·(v^d(1−u²) ∓ √rad)/(1 − v²u²) − β^d`, with
`u² = v_A² + c_s²(1 − v_A²)`, `v_A² = b²/(ρh + b²)`,
`c_s² = Γ p/(ρ h)` (gamma-law fallback).

### `SotonEMTensor.hpp`
Produces two different projections of the ideal-MHD stress-energy tensor
from one shared core: `GRMHD_ComputeStressTensor4D` gives the raw
upper-index `T^{00}, T^{0i}, T^{ij}` (for the geometric source terms);
`GRMHD_ComputeEMTensor` gives the ADM projections (`ρ, j_i, S_ij, trS`)
that CCZ4's `matter_t` interface expects. The upper-index form is assembled
by contracting against the analytic 3+1 form of the inverse 4-metric (no
4×4 inversion).

Most important expressions:
```
T^{μν} = (ρh + b²) u^μ u^ν + (p + b²/2) g^{μν} − b^μ b^ν
g^{00} = −1/α² ,  g^{0i} = β^i/α² ,  g^{ij} = γ^{ij} − β^i β^j/α²
ρ_ADM = (ρh + b²)W² − p* − (α b^t)²
```

---

## Flux divergence: legacy path

### `GRMHDFluxes.hpp`
Dimension-by-dimension AFD AO(5,3) + HLLE update for the fluid conserved
sector `(dens, scon, tau)` (original/legacy path; used when
`use_soton_afd = 0`). Each direction is an independent 1-D sweep:
reconstruct the primitives to both cell edges, assemble the two Riemann
states at the `(i±1/2)` faces and call the external HLLE, then add the
correction series using the flux Jacobian and the centre derivative.
Several modelling simplifications are made deliberately and listed in
`README.md` (same face stencil for both faces, cell-centred metric for both
faces, mixed-order `A ∂_x Q` term).

Most important expression: the conserved update:
```
∂_t Q_i  +=  −( F_num_{i+1/2} − F_num_{i−1/2} ) / dx
F_num = F_HLLE + c0·dx²·(∂²f)  +  c1·dx⁴·(∂⁴f) ,   f = A(Q)·∂_x Q
```

### `GRMHDSources.hpp`
The metric-time-derivative-free geometric source terms (momentum and
energy), ported from `planning/spritz_equations.md` sec. 3. Only spatial
derivatives of `α, β^i, γ_ij` and the extrinsic curvature `K_ij` are
needed; added once per cell (not once per sweep direction).

Most important expressions:
```
(S_{S_k})_j = T^{00}( ½ β^l β^m ∂_j γ_lm − α ∂_j α )
            + T^{0i} β^l ∂_j γ_il + T^0_i ∂_j β^i + ½ T^{lm} ∂_j γ_lm

S_τ = α [ T^{00}(β^i β^j K_ij − β^i ∂_i α)
        + T^{0i}(−∂_i α + 2 β^j K_ij) + T^{ij} K_ij ]
```

---

## Magnetic sector (vector potential)

### `VectorPotentialRHS.hpp`
The RHS of the generalized-Lorenz-gauge induction equations for `A_m` and
`Psi`. No Riemann solver and no AFD correction series here; since these are
smooth transport / gauge-fixing equations, AFD is used purely as a
high-order derivative operator (`afd_deriv_o5`) applied to the already
pointwise bracketed terms `G_A` / `F_Psi`.

Most important expressions:
```
∂_t A_m = −E_m − ∂_m( α·Psi/√γ − β^j A_j )
∂_t Psi = −∂_j( α·√γ·A^j − β^j·Psi ) − ξ·α·Psi
E_m     = −(v × B)_m   (ideal-MHD, Eulerian frame; ε symbol on lowered v)
```

### `ComputeBFromA.hpp`
Computes the magnetic field from the curl of the vector potential, again
with the AFD derivative kernel (`afd_deriv_o5`, not a plain central
difference). Also a spatially-uniform, time-independent background field
`BackgroundField`: on a fully periodic domain `∮ A·dl = 0`, so a uniform
field cannot be represented by the potential and is carried outside
`curl(A)`.

Most important expression:
```
B^i = B^i_background + ε^{ijk} ∂_j A_k
```

---

## Magnetic sector (Soton AFD-WENO(5,3) path)

### `SotonAFDJacobian.hpp` (+ `SotonAFDJacobian_generated.inc`)
The coupled AFD Jacobian `A = ∂F/∂U` over the full evolved state
`U = (D, S_x, S_y, S_z, τ | A_x, A_y, A_z, Psi)`, gamma-law EOS. The `.inc`
file holds the SymPy-derived local partial derivatives. The file
deliberately never stores an `A[9][9]`: block (2) (`∂F_H/∂U_A`) is not a
pointwise matrix but a banded stencil operator. Block (2) is represented
only by the local factor `dFH_dB` and is contracted via the curl stencil
weights `w_m`. LU acceptance: if the 5×5 LU of `M = ∂U_H/∂P` is rejected it
returns `lu_accepted = false` (no abort, the correction is dropped).

Most important expressions:
```
        [ ∂F_H/∂U_H   ∂F_H/∂U_A ]   [ HH (5×5)      HA(m,j) banded ]
A  =    [                       ] = [                             ]
        [ ∂F_A/∂U_H   ∂F_A/∂U_A ]   [ AH (4×5)=0    AA (4×4)       ]

HH = N·M^{-1}
Σ_m w_m = 0 ,  Σ_m m·w_m = 1        (curl stencil consistency, exact)
Σ_{m,j} HA(m,j)·∂_i A[m,j]  ≡  dFH_dB · ∂_i B     (sec. 5.4.2 contraction identity)
```

### `SotonAFDTotalFlux.hpp`
Assembles the **total flux derivative** `G` that eq. (14) corrects with,
from the pre-computed Jacobian blocks. Block (2) collapses, via the 5.4.2
identity, to a single local 5×3 contraction instead of forming 15 banded
matrices. The identity is exact when `∂_i B` is the same frozen-weight
discrete curl applied to `∂_i A`; the AFD sweep differences the stored B
field instead, for which it holds to O(dx⁴). Drop policy: on an LU
rejection or a non-finite `G`, `G` is set to exactly zero,
the counter is bumped, and `false` is returned (never an abort); this
leaves the Riemann flux difference untouched, so conservation is not
broken.

Most important expression:
```
G_H = HH · ∂_i U_H  +  dFH_dB · ∂_i B  +  Σ_m C[0..4][m] · ∂_i g_m
G_A = AA · ∂_i U_A  +  AH · ∂_i U_H (≡ 0)  +  Σ_m C[5..8][m] · ∂_i g_m
```

### `SotonAFDFaceGeometry.hpp`
AO(5,3)-consistent pointwise interpolation of the ADM metric
(`α, β^i, γ_ij`) to a cell face. Since the metric grid functions are
pointwise samples, not cell averages, the pointwise midpoint interpolant is
used rather than the `(−1, 7, 7, −1)/12` (average→point) operator. The
default is 6th order, because a 4-point `/16` face metric caps the
whole scheme at 4th order wherever the metric varies with position. `√γ` is
never interpolated directly; it is computed from the interpolated `γ_ij`
(guaranteed consistency).

Most important expressions:
```
4th order:  f_face = ( −f[−1] + 9 f[0] + 9 f[+1] − f[+2] ) / 16
6th order:  f_face = ( 3 f[−2] − 25 f[−1] + 150 f[0] + 150 f[+1]
                       − 25 f[+2] + 3 f[+3] ) / 256      (default)
```

### `SotonAFDFluid.hpp`
The AFD-WENO(5,3) dimension-by-dimension sweep for the fluid conserved
sector, the default alternative to the legacy `GRMHDSweepDirection`. The
recipe: (1) gather the
stencil; (2) reconstruct each **primitive** component to the face states
with `weno_recon_o5`; (3) give each face its own 6th-order metric; (4)
`GRMHD_HLLE` at each face; (5) build the `G` mesh at five cell centres; (6)
apply `weno_bz_o5` with **distinct** face windows; (7)–(8) add the
correction to the Riemann flux **before** the difference (telescoping →
conservation form preserved). `∂_i U_H` comes from the `dq0` byproduct of
the same `weno_recon_o5` interpolant, on the conserved stencil; `∂_i B` is
the frozen-weight curl of `∂_i A`.

Most important expression: eq. (14):
```
F_num = F_HLLE  −  (dx²/24)·d1(G)  +  (7 dx⁴/5760)·d3(G)
∂_t Q  +=  −( F_num_{i+1/2} − F_num_{i−1/2} ) / dx
```

---

## Driver and the `matter_t` class

### `GRMHDRHS.hpp` / `GRMHDRHS.cpp`
The top-level driver `GRMHD_ComputeRHS` that ties everything together.
Called directly from `AlfvenWaveLevel::specific_eval_rhs`, *alongside* (not
through) `CCZ4RHSWithMatter`. Four passes: (1) device: `B = background +
curl(A)` into the primitive cache; (2) host: con2prim fills
`rho/press/eps/vel` (still a host-side pass even though the engine itself
is now GPU-capable -- see `Con2PrimIdealGas.hpp`'s header comment;
converting this pass to a device kernel is a separate follow-up);
(3) device: AFD+HLLE fluid sweep + geometric sources
into `rhs`'s `dens/scon/tau`; (4) device: vector/scalar-potential RHS into
`rhs`'s `Avec/Psi`. The `use_soton_afd` flag selects pass 3's fluid sweep
(legacy `GRMHDSweepDirection` or the new `SotonAFDFluid`); the AFD path
requires at least 6/9 ghost cells per direction and aborts with an explicit
message if they are missing. It also reports the AFD correction-drop counters
each RHS evaluation.

Most important expression: total RHS assembly:
```
rhs(scon_k) = rhs_fluid[k] + rhs_sources[k]
rhs(tau)    = rhs_fluid[4] + rhs_sources[3]
B_cons^i    = √(det γ_ij) · B^i        (densitized field passed to con2prim)
```

### `GRMHD.hpp` / `GRMHD.impl.hpp`
The `GRMHD` class satisfying the `CCZ4RHSWithMatter<matter_t>` interface.
`compute_emtensor` delegates to the external stress-energy tensor code
(dividing the conformal `h_ij` by `1/χ` to get the physical `γ_ij`).
`add_matter_rhs` is a deliberate empty no-op: because the evolution of the
GRMHD conserved variables needs neighbouring-cell information, it comes from
the separately scheduled `GRMHDRHS.cpp`, not from a local per-cell hook.

Most important expression: conformal→physical metric and its inverse:
```
γ_ij = h_ij / χ ,     γ^{ij} = χ · h_UU(i,j)
```

### `Make.package`
Build script only: adds this directory's `.cpp` files and headers to the
AMReX build system. No math.

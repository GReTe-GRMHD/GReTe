# AFD-WENO vs. finite volume: the method, and how it combines with an HLLE solver

Based on the AFD-WENO derivation and code generator (`AFD-WENO.ipynb`,
`generate_afd_weno.py`, `afd_weno_generated.c`,
`afd_weno_convergence_check.c`; GReTe's `Source/GRMHD/AFDAO5.hpp` is the
AO(5,3) part of the generated code), compared against the method described in
Balsara (2024), DOI `10.1007/s42967-023-00360-z` (the paper cited directly in
the notebook's second markdown cell; the notebook does not give a full
title/journal, only the DOI, and re-derives/cross-checks the paper's
equations symbolically rather than transcribing them). The repo does not
spell out what "AFD" stands for anywhere (`generate_afd_weno.py`'s docstring
and the notebook both just use it as the scheme's name), so it is called
"the AFD scheme" here as well.

## 1. The AFD-WENO sources

Four files, in a clear producer→consumer→checker chain:

- **`AFD-WENO.ipynb`**: the derivation notebook. Symbolically (re)derives,
  cell by cell, Balsara's reconstruction stencils, smoothness indicators,
  and correction-series coefficients, cross-checking against the paper's
  equation numbers as it goes (and catching at least one paper typo along
  the way, per markdown cell 51: *"note a typo in the paper in the first
  term, where the bracket should be squared, not the term inside"*). It also
  flags, in its own comment above the AO(7,3) code-gen cell, an
  **un-diagnosed sign/coefficient bug** in its own hand-transcribed
  smoothness indicator.
- **`generate_afd_weno.py`**: a from-scratch, order-generic reimplementation
  of the same derivation (`sympy`), explicitly written to replace the
  notebook's per-order hand transcription (see its own docstring, quoted in
  full below) and to add a self-test (`--selftest`) checking each stencil
  against exact polynomial reproduction, closing the gap the notebook left
  open (the AO(7,3) bug it flagged but never resolved).
- **`afd_weno_generated.c`**: the emitted output for orders AO(3,3),
  AO(5,3), AO(7,3), AO(9,3): a `weno_recon_o{N}` and a `weno_bz_o{N}`
  function per order, plus the shared `afd_correction_c[]` coefficient table.
- **`afd_weno_convergence_check.c`**: a standalone driver confirming each
  emitted kernel achieves its design order of accuracy against
  $q(x)=\sin(2\pi x)$ (mirrors notebook cells 115–118, but from C).

These files provide the kernels only (no flux loop, time integrator,
Riemann solver or Jacobian). In GReTe the full update is assembled in
`Source/GRMHD/SotonAFDFluid.hpp`, following §5; see
[grete_grmhd_extension_plan](grete_grmhd_extension_plan.md) §4.

## 2. The method, in the paper's/notebook's own terms

Starting point (notebook cell 3), a 1-D system of conservation laws
$\partial_t\bi q+\partial_x\bi f(\bi q)=0$, discretized as
$$\partial_t Q_i=-\frac1{\Delta x}\Big[\bi F^*(\hat{\bi Q}^-_{i+1/2},\hat{\bi Q}^+_{i+1/2})-\bi F^*(\hat{\bi Q}^-_{i-1/2},\hat{\bi Q}^+_{i-1/2})\Big],$$
where $\bi F^*$ is a (possibly approximate) Riemann-problem flux and (the
crucial, distinguishing point) **$Q_i$ is the pointwise value of $q$ at
$x_i$, not a cell average.** As the notebook states directly: *"even if the
boundary states $\hat{\bi Q}^\pm_{i\pm1/2}$ are provided to high accuracy,
this is only a second order method."* AFD's answer (cell 4) is a correction
series added to the raw Riemann flux:
$$\bi F^{\rm num}=\bi F^*-\frac{\Delta x^2}{24}\partial_x^2\bi F+\frac{7\Delta x^4}{5760}\partial_x^4\bi F-\frac{31\Delta x^6}{967680}\partial_x^6\bi F+\cdots,$$
computed using $\partial_x\bi f=A\,\partial_x\bi q$ (the flux Jacobian $A$)
so that $\partial_x^{2k}\bi F=\partial_x^{2k-1}(A\,\partial_x\bi Q)$, an odd
derivative, evaluated at the interface, of a quantity ($A\partial_xQ$) that
is itself easy to sample at cell centers and then interpolate to the edge.

### The two kernels, concretely

`weno_recon_o{N}(q, dx, &qL, &qR, &dq0)`, input `q` points at a cell
center; the function reads a symmetric stencil `q[-n..n]` around it (WENO
adaptive-order blend: a wide centered order-$N$ stencil plus 3 biased
order-3 sub-stencils, combined with Balsara/WENO-Z-style nonlinear weights
using a $\tau$ smoothness-deviation measure; see `afd_weno_generated.c`
lines 8–43 for the concrete AO(3,3) case). It returns, for **that one cell**:
the pointwise reconstructed value at its **left** edge (`qL`, i.e.
$\hat Q^+$ as seen from the interface to this cell's left), at its **right**
edge (`qR`, i.e. $\hat Q^-$ as seen from the interface to this cell's
right), and the pointwise first derivative `dq0` at the cell center.

`weno_bz_o{N}(f, dx, ddf)`, same idea, but for the "boundary zone": given
$f=A\,\partial_xQ$ sampled at cell centers, it reconstructs the *odd*
derivatives of $f$ (1st, and (for higher orders) 3rd, 5th, 7th) at the
zone edge immediately to the right of the input pointer. These are exactly
the $\partial_x^{2k}\bi F$ terms the correction series needs.

## 3. Notation cross-walk: AFD/ECHO variables → GRHydro conventions

Following the same GRHydro/HydroBase naming already established in
[matter_variables](matter_variables.md) (and the ECHO cross-walk in
[grteclyn_echo_alfven_wave_plan](grteclyn_echo_alfven_wave_plan.md); the AFD scheme is agnostic to *which*
conserved variables it's applied to, so the same GRHydro-name conserved set
used there applies here unchanged):

| AFD/paper symbol | Role | GRHydro name |
|---|---|---|
| $\bi q$ / $Q_i$ | the (pointwise) state vector at a grid point | `[dens, sconx, scony, sconz, tau, Bconsx, Bcons y, Bconsz]`, GRHydro's conserved-variable set (see [matter_variables](matter_variables.md)) |
| $\bi f(\bi q)$ | the physical flux | GRHydro's $\bi F^i$ (see [spritz_equations](spritz_equations.md) §3 for the explicit GRMHD flux vector, which is the same Valencia-formalism flux GRHydro, Spritz, and ECHO all share) |
| $\bi F^*$ | numerical (Riemann) flux at an interface | supplied externally by the HLLE solver; see §5 |
| $A=\partial\bi f/\partial\bi q$ | flux Jacobian | in GReTe, `Source/GRMHD/SotonAFDJacobian.hpp` (see §6) |
| $\bi S$ | geometric/gravitational source terms | unchanged from (and reusable verbatim from) [spritz_equations](spritz_equations.md) §3 (the metric-derivative-free $S_{S_k}$, $S_\tau$ derivation already written up there); AFD only replaces the *flux-divergence* part of the update, not the source term (§6 below) |

## 4. How this replaces a finite-volume update

The essential difference is **what the grid actually stores**, and it
explains both why AFD is simpler in one respect and why it needs the
correction series at all.

**Finite volume** (e.g. the reconstruction inside GRHydro, Spritz, or
AsterX's `ReconX`) stores **cell averages** $\bar Q_i=\frac1{\Delta x}
\int_{\rm cell}q\,dx$. High-order FV reconstruction must therefore: (a)
implicitly correct for the difference between a cell average and the
point value at the cell center (itself an $O(\Delta x^2)$ term for any
scheme above 2nd order; this is why FV reconstruction polynomials are
built to match *averages*, not point samples, e.g. via CWENO/PPM-style
primitive-function fits), then (b) extrapolate to the two cell edges to get
the Riemann states. The payoff is that flux-differencing cell averages is
**exact** (Gauss's theorem: $\bar Q_i^{n+1}=\bar Q_i^n-\frac{\Delta t}{\Delta x}(F_{i+1/2}-F_{i-1/2})$
has no truncation error in space beyond whatever error is in the flux
values themselves), no separate correction term is ever needed for the
volume-averaged update to reach the reconstruction's nominal order.

**AFD** instead stores **pointwise values** $Q_i=q(x_i)$ directly; the
reconstruction step (§2's `weno_recon_o{N}`) interpolates a polynomial to
match point samples, not averages, which is algebraically simpler (no
average↔point conversion machinery at all; this is exactly what the
Legendre-basis interpolants in the notebook/generator do). The price is
that pointwise flux-differencing $\big[F(x_{i+1/2})-F(x_{i-1/2})\big]/\Delta x$
is *not* an exact discretization of $\partial_xf$ at $x_i$; it's only
2nd-order accurate, as the notebook states explicitly (§2 above). AFD's
correction series (§2's `weno_bz_o{N}` + `afd_correction_c[]`) exists
**purely to buy back** the accuracy that finite-volume gets "for free" from
the divergence theorem, using extra derivative information ($A\partial_xQ$
and its odd derivatives) computed at the same interfaces.

**What's preserved:** discrete conservation. The update is still exactly
the telescoping flux-difference form $\partial_tQ_i=-(F^{\rm num}_{i+1/2}-
F^{\rm num}_{i-1/2})/\Delta x$, as long as the *same* $F^{\rm num}_{i+1/2}$
value is used by cells $i$ and $i{+}1$ (computed once per interface, not
recomputed per cell), the scheme is discretely conservative in the same
Lax-Wendroff sense as an FV scheme, even though $Q_i$ is no longer a cell
average. This is the key property that lets AFD "replace" FV without giving
up shock-capturing conservation; it's a genuinely different data
representation (points vs. averages) reaching the same discrete-conservation
guarantee via a different route (an explicit correction series instead of
an implicit volume integral).

**Practical consequence for a GRMHD/GRHydro-style code:** the reconstruction
and Riemann-solver machinery an FV code already has (WENO/PPM reconstruction
of primitive variables → con2prim-consistent boundary states → HLLE flux) is
*mostly* reusable; HLLE doesn't care whether the states it's handed came
from averages or points. What changes is (a) which reconstruction kernel
produces the boundary states (`weno_recon_o{N}` instead of an FV
reconstruction), and (b) an extra pass, per interface, computing and adding
the correction-series terms, which an FV scheme simply doesn't have.

## 5. Where the externally-provided HLLE solver plugs in

Per-interface recipe, assuming an HLLE solver with the conventional
signature `F_star = HLLE(prim_L, cons_L, prim_R, cons_R, metric_at_interface)`
(consistent with how GRHydro/Spritz/AsterX call theirs, see
[matter_variables](matter_variables.md)):

1. **Reconstruct.** For each cell $i$ and each conserved-variable component,
   call `weno_recon_o{N}(&Q_comp[i], dx, &qL, &qR, &dq0)`. Cell $i$'s `qR` is
   the minus-side ($\hat Q^-_{i+1/2}$) state at its right interface; cell
   $i{+}1$'s `qL` is the plus-side ($\hat Q^+_{i+1/2}$) state at that same
   interface. Do this once per cell (not once per interface) and reuse.
2. **Con2prim the reconstructed states.** HLLE (like every GRMHD Riemann
   solver) needs primitive, not just conserved, boundary states, recover
   `rho,press,eps,vel,Bvec` from each `(qL, qR)` pair via the same con2prim
   machinery used for the evolved state (in GReTe the Noble 2D solver,
   the same algorithm as ECHO's con2prim).
3. **Call HLLE**, unmodified, with those two states, to get $\bi F^*_{i+1/2}$;
   this is exactly the "leading order term" the notebook refers to; no
   change to the solver itself is needed.
4. **Compute $A(Q_i)\,\partial_xQ_i$ at each cell center**, using `dq0` from
   step 1 (already computed, no extra reconstruction needed) and the flux
   Jacobian $A$ evaluated at $Q_i$ (§6).
5. **Extract the correction derivatives.** Call `weno_bz_o{N}(&f[i], dx,
   ddf)` (with `f` = the array from step 4) to get $\partial_x(A\partial_xQ),
   \partial_x^3(A\partial_xQ),\ldots$ at the interface, i.e.
   $\partial_x^2\bi F,\partial_x^4\bi F,\ldots$ directly.
6. **Assemble** $\bi F^{\rm num}_{i+1/2}=\bi F^*_{i+1/2}+\sum_k
   \texttt{afd\_correction\_c}[k]\cdot\Delta x^{2(k+1)}\cdot\texttt{ddf}[k]$.
7. **Difference and add sources**: $\partial_tQ_i=-\big(\bi F^{\rm num}_{i+1/2}
   -\bi F^{\rm num}_{i-1/2}\big)/\Delta x+\bi S(Q_i)$, handed to the
   method-of-lines RK integrator (RK2/RK3 per the notebook's own convergence
   discussion, matching the order needed so time integration doesn't
   dominate the error budget, exactly as ECHO's own §4.1 convergence table
   does, per [grteclyn_echo_alfven_wave_plan](grteclyn_echo_alfven_wave_plan.md)).

## 6. Points the AFD sources leave open, and how GReTe handles them

- **Flux Jacobian $A$.** The AFD sources do not provide
  $\partial\bi f/\partial\bi q$ for GRMHD. GReTe derives it symbolically
  (`Tests/GRMHD/derive_afd_jacobian.py`, emitted into
  `SotonAFDJacobian_generated.inc`) and evaluates it in
  `SotonAFDJacobian.hpp`, including the geometry term
  $C_m\,\partial_ig_m$ for a varying metric.
- **Scalar vs. system.** Every kernel in `afd_weno_generated.c` acts on one
  scalar array. GReTe reconstructs component by component and forms the
  matrix-vector product $G=A\,\partial_iU+C_m\,\partial_ig_m$ itself
  (`SotonAFDTotalFlux.hpp`) before applying `weno_bz_o5` to each component
  of $G$.
- **Multi-dimensionality.** The notebook and the generator are 1-D. GReTe
  sums three 1-D sweeps (dimension by dimension, as GRHydro, Spritz and
  AsterX structure their sweeps); this has not been checked against
  Balsara's paper for multi-D correction terms.
- **Physical boundaries.** The kernels assume enough ghost zones
  (`Ngz = half_width + 2` in `afd_weno_convergence_check.c`); the notebook
  leaves boundary zones unfinished (cell 110). GReTe fills ghost zones
  through AMReX's boundary conditions before every sweep, so the kernels
  always see a full stencil.
- **The AO(7,3) discrepancy.** The notebook itself flags an "un-diagnosed
  sign/coefficient bug" in its own hand-transcribed AO(7,3) smoothness
  indicator (comment above `generate_afd_weno.py`'s module docstring); the
  generator's `--selftest` is designed to catch exactly this class of
  error, and the emitted `afd_weno_generated.c` passes it (per the
  convergence-check driver), so the generated code, not the notebook's
  hand-derivation, is the reference.

## Sources

- `AFD-WENO.ipynb`: the derivation notebook (the quoted markdown cells above are verbatim).
- `generate_afd_weno.py`: the order-generic symbolic derivation and C-code generator (docstring, `emit_reconstruction`, `emit_bz`, `correction_coefficients`, `selftest`).
- `afd_weno_generated.c`: the AO(3,3)/AO(5,3)/AO(7,3)/AO(9,3) kernels the API descriptions in §2 and §5 are based on.
- `afd_weno_convergence_check.c`: confirms the emitted kernels reach their design order; source of the ghost-zone requirement in §6.
- Balsara (2024), DOI `10.1007/s42967-023-00360-z`: cited by the notebook as the method's origin; used here through the notebook's equation-by-equation derivation.
- [matter_variables](matter_variables.md): the GRHydro conserved/primitive-variable naming used in §3–§5.
- [spritz_equations](spritz_equations.md): the GRMHD flux vector and the metric-derivative-free source terms.

# The ECHO large-amplitude CP Alfvén wave test (`Examples/AlfvenWave`)

Source: del Zanna, Bucciantini & Londrillo (2007), *"An efficient shock-capturing
central-type scheme for multidimensional relativistic flows - II. Magnetohydrodynamics"*
(the ECHO paper), arXiv:0704.3206, §4.1 "Large amplitude CP Alfvén wave",
building on the GRMHD conserved-variable definitions in §2.3 and the
con2prim scheme in §3.3. This note gives the physics and notation behind
`Examples/AlfvenWave`; the section numbers are cited from its source code.

## 1. The physics, in ECHO's own notation

An exact, large-amplitude circularly-polarized Alfvén wave propagating along
a uniform background field $\vec B_0=(B_0,0,0)$, in **flat spacetime**
($\alpha=1,\vec\beta=0,\vec K=0$):
$$B_y=\eta B_0\cos[k(x-v_At)],\qquad B_z=\eta B_0\sin[k(x-v_At)],$$
$$v_x=0,\qquad v_y=-v_A B_y/B_0,\qquad v_z=-v_A B_z/B_0,$$
with $\rho$, $p$ (hence $h$) exactly constant; the wave is incompressible.
The electric field follows from ideal-MHD Ohm's law $\vec E=-\vec v\times\vec B$:
$$E_y=v_AB_z,\qquad E_z=-v_AB_y,\qquad E_x=0.$$
The Alfvén speed $v_A$ is *not* free; it's fixed by the transverse momentum
equation, a quadratic in $v_A^2$:
$$v_A^2=\frac{B_0^2}{\rho h+B_0^2(1+\eta^2)}\left[\frac12\left(1+\sqrt{1-\left(\frac{2\eta B_0^2}{\rho h+B_0^2(1+\eta^2)}\right)^2}\right)\right]^{-1},$$
taking the smaller of the two roots (so $v_A^2<1$). Standard test normalization:
$\rho=p=B_0=\eta=1$, ideal-gas EOS with adiabatic index $4/3$ (so $h=1+\dfrac{\Gamma_{\rm ad}}{\Gamma_{\rm ad}-1}\dfrac{p}{\rho}$).

**Domains** (both periodic): 1-D, length $L=2\pi$ along $x$, $k$ = integer
number of wavelengths; 2-D, the same profile rotated onto the diagonal of a
$[0,2\pi]^2$ box (two wavelengths fit along the diagonal of length
$2\pi\sqrt2$). **Diagnostic**: $L_1$ error in $v_z$ after one period
$T=L/v_A$ (1-D) or half a period (2-D; two wavelengths already traversed),
compared against the $t=0$ initial condition evaluated at the final time
(the solution is exact, so this *is* the analytic reference solution, not
just the IC).

## 2. Notation cross-walk: ECHO → GRHydro/HydroBase

GReTe follows GRHydro's matter conventions (see
[matter_variables](matter_variables.md)) rather than ECHO's own notation or
AsterX/Spritz's `dens`/`mom`/`dB` naming. Three points need care because ECHO **overloads
Greek letters** relative to both its own later sections and to GRHydro:

| ECHO symbol | ECHO meaning | GRHydro/HydroBase equivalent |
|---|---|---|
| $\Gamma$ (capital) | Lorentz factor | $W$ (`w_lorentz`) |
| $\gamma$ (lower, adiabatic-index context) | EOS adiabatic index | same role, GRHydro usually calls it $\Gamma$ or a parameter `gl_gamma`/`poly_gamma`, **not** to be confused with... |
| $\gamma_{ij}$, $\gamma=\det\gamma_{ij}$ | spatial 3-metric / its determinant | same symbol in GRHydro (`gamma`, `ADMBaseX::metric` in the AMReX world) |
| $\rho$ | rest-mass density | $\rho$ (`rho`), same |
| $p$ | gas pressure | $P$ (`press`), same |
| $h=1+\varepsilon+p/\rho$ | specific enthalpy | same (`h`, derived, not stored; see [matter_variables](matter_variables.md)) |
| $\vec v$ | Eulerian 3-velocity | $v^i$ (`vel`), same, and same frame convention (Eulerian, not comoving) |
| $\vec B$, $\vec E$ | Eulerian magnetic/electric field | $B^i$ (`Bvec`), $E^i$ (**same Eulerian-frame convention as GRHydro/HydroBase**, via $\vec E=-\vec v\times\vec B$); note this is *unlike* Spritz/AsterX, which use the comoving $b^\mu$ formalism instead (see [matter_variables](matter_variables.md), [spritz_equations](spritz_equations.md)); ECHO's own convention already matches GRHydro's here, so no reformulation is needed. |
| $D=\rho\Gamma$ | conserved mass density | $D=\sqrt\gamma\,\rho W$ (`dens`), **note the $\sqrt\gamma$ factor**: ECHO's equations (216) carry $\gamma^{1/2}$ explicitly outside $D$ (i.e. ECHO's $D$ is *not* densitized, GRHydro's `dens` *is*); for this test $\gamma=1$ (flat space, Cartesian) so the distinction is moot numerically, but must be kept straight in the general case. |
| $\vec S=\rho h\Gamma^2\vec v+\vec E\times\vec B$ | conserved momentum density | $S_i$ (`scon`), same formula, same undensitized-vs-densitized caveat as $D$ |
| $U=\rho h\Gamma^2-p+\tfrac12(E^2+B^2)$ | conserved **total** energy density (includes rest mass) | **not** GRHydro's `tau` directly, GRHydro's $\tau\equiv\sqrt\gamma(\rho hW^2-p^*-\ldots)-D$ *subtracts* the rest-mass term. Conversion: $\tau_{\rm GRHydro}=U_{\rm ECHO}-D_{\rm ECHO}$ (up to the same $\sqrt\gamma$ densitization caveat). When porting the paper's formulas the $-D$ must be added explicitly. |
| $\vec B$ (evolved) | evolved magnetic field, $\partial_t(\gamma^{1/2}\vec B)$ | $B^i_c=\sqrt\gamma\,B^i$ (`Bcons`, GRHydro's name; see [matter_variables](matter_variables.md); note AsterX instead calls this `dB`/`dBvec`, Spritz calls it `dBx,dBy,dBz`, GReTe uses GRHydro's `Bcons`) |

## 3. Implementation in GReTe

The example uses the GRMHD module in `Source/GRMHD/` (see
[grete_grmhd_extension_plan](grete_grmhd_extension_plan.md)): AFD-WENO(5,3)
with HLLE for `dens, scon, tau`, the vector potential `Avec` and the scalar
potential `Psi` instead of an evolved `Bcons`, the Noble 2D con2prim (the
same algorithm as ECHO's §3.3), and the geometric source terms of
[spritz_equations](spritz_equations.md) §3. The metric is evolved with
CCZ4 on a flat background. The exact solution's $T^{\mu\nu}$ is
consistent with a static flat metric, so a drift of the metric away from
flat points to an error in the matter-to-CCZ4 coupling.

## 4. Initial data (`AlfvenWaveInitialData.hpp`)

### 4a. Background: flat Minkowski

After the state is zeroed: $\chi=1$, $\tilde\gamma_{ij}=\delta_{ij}$,
lapse $\alpha=1$; everything else in the CCZ4 sector stays zero.

### 4b. Matter: the CP Alfvén wave

$v_A$ is computed once from §1. The primitives `rho, press, eps, vel, Bvec`
are set to the exact $t=0$ profile, and `Psi = 0`. The perturbation field
comes from a closed-form vector potential,
$$A_x=0,\qquad A_y=-\frac{\eta B_0}{k}\cos kx,\qquad A_z=-\frac{\eta B_0}{k}\sin kx,$$
whose curl is $(0,\eta B_0\cos kx,\eta B_0\sin kx)$. The uniform
$B^x=B_0$ cannot be the curl of a periodic vector potential, so it is
passed separately as `grmhd.B_background`. The conserved variables are then
filled by prim2con.

Only propagation along $x$ is implemented. The 2-D diagonal case needs a
rotated vector potential that has not been worked out;
`alfven_diagonal_2d = 1` aborts.

## 5. Test protocol

The domain is periodic in all directions with length $L=2\pi$ along $x$
(`params.txt`) on a single fixed level (`tag_cells` does nothing). The
solution translates rigidly at $v_A$, so the analytic vector potential at
time $t$ is the $t=0$ profile shifted by $v_At$. `alfven_error.py` gives the
$L_1$/$L_\infty$ error of one plotfile against it, and
`alfven_convergence.py` runs several resolutions and measures the order.

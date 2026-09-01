# Spritz: stress-energy tensor, fluxes, and source terms

Extracted from the two Spritz code papers:

- **[P1]** Cipolletta, Kalinani, Giacomazzo, Ciolfi (2020), *"Spritz: a new fully general-relativistic magnetohydrodynamics code"*, arXiv:1912.04794 (source file `Spritz.tex`); the main code paper.
- **[P2]** the follow-up neutrino-leakage paper, arXiv:2012.10174 (source file `SpritzLeakage.tex`), which restates the core GRMHD equations of [P1] (with one notational change, $\tau\to\tilde\tau$) and adds the electron-fraction evolution equation.
- **[GRHydro]** the [GRHydro thornguide](https://einsteintoolkit.org/thornguide/EinsteinEvolve/GRHydro/documentation.html), used below (§3) to fill in the explicit, time-derivative-free momentum/energy source terms that the Spritz papers only cite by reference to an unpublished-online PhD thesis.

All equations use geometric units and the sign/index conventions of the Valencia GRMHD formulation (Antón et al. 2006; Banyuls et al. 1997; Martí et al. 1991), following `WhiskyMHD` (Giacomazzo et al. 2007), of which Spritz is a descendant.

## 1. Setup and definitions

3+1 line element:
$$ds^2 = -\left(\alpha^2-\beta^i\beta_i\right)dt^2 + 2\beta_i\,dx^i dt + \gamma_{ij}\,dx^i dx^j$$

The Eulerian observer has four-velocity $n^\mu=\tfrac1\alpha(1,-\beta^i)$, $n_\mu=(-\alpha,0,0,0)$. The fluid three-velocity measured by this observer, and the Lorentz factor, are
$$v^i = \frac{u^i}{W}+\frac{\beta^i}{\alpha}, \qquad W=\frac{1}{\sqrt{1-v^2}}, \qquad v^2\equiv\gamma_{ij}v^iv^j.$$

It is also convenient to define $\tilde v^i \equiv \alpha v^i - \beta^i$ (this appears throughout the fluxes below).

**Comoving-frame magnetic field.** Rather than the Eulerian $E^i,B^i$ split, Spritz (following WhiskyMHD) works with the magnetic field $b^\mu$ as measured by an observer comoving with the fluid:
$$b^0 = \frac{W B^i v_i}{\alpha}, \qquad b^i = \frac{B^i+\alpha b^0 u^i}{W}, \qquad b^2\equiv b^\mu b_\mu = \frac{B^2+\alpha^2(b^0)^2}{W^2},$$
where $B^2\equiv B^iB_i$ and $B^i$ is the magnetic field measured by the Eulerian observer ($U^\mu=n^\mu$ in the general expressions for the Faraday tensor $F^{\mu\nu}$ and its dual).

The ideal-MHD ($\sigma\to\infty$) induction equation, in terms of the densitized field $\tilde B^i\equiv\sqrt\gamma\,B^i$, splits into a divergence-free constraint and an evolution equation:
$$\partial_i\tilde B^i = 0, \qquad \partial_t \tilde B^i = \partial_j\left(\tilde v^i\tilde B^j - \tilde v^j\tilde B^i\right).$$

## 2. Stress-energy tensor

For a perfect fluid plus magnetic field contribution (ideal MHD):
$$T^{\mu\nu} = \left(\rho h + b^2\right)u^\mu u^\nu + \left(p_\mathrm{gas}+p_\mathrm{mag}\right)g^{\mu\nu} - b^\mu b^\nu,$$
with $\rho$ the rest-mass density, $p_\mathrm{gas}$ the gas pressure, $p_\mathrm{mag}\equiv b^2/2$ the magnetic pressure, and $h=1+\varepsilon+p_\mathrm{gas}/\rho$ the relativistic specific enthalpy ($\varepsilon$ = specific internal energy).

The system evolved is: energy-momentum conservation $\nabla_\nu T^{\mu\nu}=0$, baryon-number conservation $\nabla_\nu(\rho u^\nu)=0$, the magnetic induction equation above, and an EOS, together giving the evolution of the primitive variables $\bi U=[\rho, v_j, \varepsilon, B^k]$.

## 3. Conservative form, conserved variables, fluxes, sources (hydrodynamic sector)

The general conservative form used by Spritz is
$$\frac{1}{\sqrt{-g}}\Big[\partial_t\big(\sqrt\gamma\,\bi F^0\big) + \partial_i\big(\sqrt{-g}\,\bi F^i\big)\Big] = \bi S.$$

**Conserved variables** $\bi F^0 \equiv [D, S_j, \tau, B^k]$:
$$D \equiv \rho W,$$
$$S_j \equiv \left(\rho h+b^2\right)W^2 v_j - \alpha b^0 b_j,$$
$$\tau \equiv \left(\rho h+b^2\right)W^2 - \left(p_\mathrm{gas}+p_\mathrm{mag}\right) - \alpha^2(b^0)^2 - D,$$
$$B^k \equiv B^k.$$
([P2] renames the energy variable $\tilde\tau$ to avoid clashing with the optical depth $\tau$ used in the neutrino-leakage sections, but the definition is identical.)

**Fluxes** $\bi F^i$:
$$\bi F^i \equiv \left[\begin{aligned}
&D\tilde v^i/\alpha\\
&S_j\tilde v^i/\alpha + \left(p_\mathrm{gas}+p_\mathrm{mag}\right)\delta^i_j - b_j B^i/W\\
&\tau\tilde v^i/\alpha + \left(p_\mathrm{gas}+p_\mathrm{mag}\right)v^i - \alpha b^0 B^i/W\\
&B^k\tilde v^i/\alpha - B^i\tilde v^k/\alpha
\end{aligned}\right].$$

**Sources** $\bi S$:
$$\bi S \equiv \left[\begin{aligned}
&0\\
&T^{\mu\nu}\left(\partial_\mu g_{\nu j} - \Gamma^{\delta}_{\nu\mu}g_{\delta j}\right)\\
&\alpha\left(T^{\mu 0}\partial_\mu\ln\alpha - T^{\mu\nu}\Gamma^{0}_{\nu\mu}\right)\\
&0^k
\end{aligned}\right].$$

To avoid explicit time derivatives of the metric in the momentum/energy source terms, Spritz rewrites them following the `Whisky` code (Baiotti et al. 2005; see §4.3.2 of Baiotti's PhD thesis for the full derivation), [P1] does not reproduce the rewritten expressions in full, only cites this prescription. `GRHydro` uses the same Valencia-formulation source terms (its own general form, eq. (7) of its thornguide, is identical to Spritz's $\bi S$ above up to an overall sign convention on the $\Gamma^\delta_{\mu\nu}g_{\delta j}$ term) and its documentation spells out the derivation explicitly, reproduced here as the best available stand-in for the un-reproduced Whisky/Baiotti-thesis derivation Spritz cites.

**Eliminating the time derivatives.** The trick (credited by GRHydro's documentation to Mark Miller's `GR3D` code) is to repeatedly substitute the ADM evolution equation for the spatial metric,
$$\partial_t\gamma_{ij} = 2\left(-\alpha K_{ij} + \partial_{(i}\beta_{j)} - {}^{(3)}\Gamma^k_{ij}\beta_k\right),$$
into the 4-Christoffel symbols that appear in the general source vector $\bi S$ above, wherever a $\partial_t\gamma_{ij}$ term would otherwise appear. Working through the relevant components of ${}^{(4)}\Gamma$ this way gives, e.g.,
$${}^{(4)}\Gamma^0_{00} = \frac{1}{\alpha}\left(\partial_t\alpha+\beta^i\partial_i\alpha+K_{jk}\beta^j\beta^k\right), \qquad
{}^{(4)}\Gamma^0_{ij} = -\frac{1}{\alpha}K_{ij},$$
$${}^{(4)}\Gamma^j_{00} = -\frac{1}{\alpha}\left(\partial_i\alpha-\beta^jK_{ij}\right), \qquad
{}^{(4)}\Gamma^l_{0j} = \alpha K^l_{\ j}+\partial_l\beta_j+\partial_j\beta_l-\beta^k\,{}^{(3)}\Gamma^l_{jk},$$
i.e. every surviving term is expressed purely through the lapse, shift, spatial metric/Christoffels, and the **extrinsic curvature** $K_{ij}$, no $\partial_t\alpha$, $\partial_t\beta^i$, or $\partial_t\gamma_{ij}$ remain in the final source-term expressions below (any apparent $\partial_t\alpha$/$\partial_t\beta^i$ that shows up along the way cancels or is absorbed; only $K_{ij}$ carries the "extrinsic" time-evolution information).

**Momentum source, explicit form:**
$$\left(S_{S_k}\right)_j = T^{00}\left(\frac12\beta^l\beta^m\partial_j\gamma_{lm} - \alpha\partial_j\alpha\right) + T^{0i}\beta^l\partial_j\gamma_{il} + T^0_{\ i}\,\partial_j\beta^i + \frac12 T^{lm}\partial_j\gamma_{lm}.$$

**Energy source, explicit form:**
$$S_\tau = \alpha\Big[T^{00}\left(\beta^i\beta^jK_{ij}-\beta^i\partial_i\alpha\right) + T^{0i}\left(-\partial_i\alpha+2\beta^jK_{ij}\right) + T^{ij}K_{ij}\Big].$$

These are exactly the expressions actually implemented in `GRHydro` (and, per Spritz's citation of the same Whisky-derived prescription, in `Spritz` too): only spatial derivatives of $\alpha$, $\beta^i$, $\gamma_{ij}$, and the extrinsic curvature $K_{ij}$ appear, consistent with Spritz's requirement (stated in §3.1 of [P1]) that its sources "avoid time derivatives of the metric."

Note the $B^k$ row of $\bi F^0$/$\bi F^i$ above is the *conceptual* flux-conservative form of the induction equation; in practice Spritz does not evolve $B^k$ directly this way; it evolves the vector potential instead (§5), from which $B^k$ is reconstructed so that $\partial_i\tilde B^i=0$ is automatically satisfied.

## 4. Electron fraction (from [P2])

Defining $Y_e \equiv n_e/(n_p+n_n)$, local baryon-number conservation gives the advection equation $\nabla_\mu(Y_e\rho u^\mu)=0$, i.e. $Y_e$ is simply advected along fluid lines absent neutrino reactions. In hyperbolic conservative form (matching the `Y_e_con` grid variable, $Y_e_con \equiv D\,Y_e$, in the source code):
$$\partial_t\left(\sqrt\gamma\, D\,Y_e\right) + \partial_i\left[\alpha\sqrt\gamma\, D\,Y_e\left(v^i - \frac{\beta^i}{\alpha}\right)\right] = 0.$$
When neutrino emission/absorption is active (the leakage scheme), the GRMHD step is taken first without this source term (operator splitting), and $Y_e$ (and $\varepsilon$) are then updated using the leakage scheme's reaction rates.

## 5. Vector potential formulation

Rather than evolving $B^i$ directly, Spritz evolves a vector potential $\bi A$ with $\bi B=\nabla\times\bi A$, which automatically enforces $\nabla\cdot\bi B=0$. The four-vector potential is
$$\mathcal A_\nu = n_\nu\Phi + A_\nu,$$
with $A_\nu$ the purely spatial vector potential and $\Phi$ the scalar potential. This turns the constraint and induction equation into
$$B^i = \epsilon^{ijk}\partial_j A_k, \qquad \partial_t A_i = -E_i - \partial_i\left(\alpha\Phi-\beta^jA_j\right),$$
where $\epsilon^{ijk}=n_\nu\epsilon^{\nu ijk}$ is the spatial Levi-Civita tensor.

**Gauge choices** (the freedom in choosing $\mathcal A^\nu$):

- *Algebraic gauge*: $\Phi=\tfrac1\alpha(\beta^jA_j)$, reducing the induction equation to $\partial_t A_i=-E_i$ (no evolution equation needed for $\Phi$). Used in the earliest vector-potential GRMHD codes but prone to interpolation errors (spurious $B$) at AMR refinement boundaries.
- *Lorenz gauge*: imposes $\nabla_\nu\mathcal A^\nu=0$, requiring the scalar-potential evolution equation
  $$\partial_t\left(\sqrt\gamma\,\Phi\right) + \partial_i\left(\alpha\sqrt\gamma\,A^i - \sqrt\gamma\,\beta^i\Phi\right) = 0.$$
- *Generalized Lorenz gauge* (Farris et al. 2012); **the gauge Spritz actually uses**: imposes $\nabla_\nu\mathcal A^\nu=\xi\,n_\nu\mathcal A^\nu$, giving
  $$\partial_t\left(\sqrt\gamma\,\Phi\right) + \partial_i\left(\alpha\sqrt\gamma\,A^i - \sqrt\gamma\,\beta^i\Phi\right) = -\xi\alpha\sqrt\gamma\,\Phi,$$
  with damping parameter $\xi$ typically set to $1.5/\Delta t_\mathrm{max}$ ($\Delta t_\mathrm{max}$ = coarsest-level timestep). This is the same gauge used in `IllinoisGRMHD` and the latest `WhiskyMHD` simulations, and performs better under AMR than the plain Lorenz/algebraic gauges.

**Discretized update terms actually implemented** (defining $\Psi_\mathrm{mhd}\equiv\sqrt\gamma\,\Phi$, matching the code's `psi_mhd` grid variable):
$$\partial_t A_m = -E_m - \partial_m(G_A) = -E_m - \partial_m\left(\alpha\frac{\Psi_\mathrm{mhd}}{\sqrt\gamma} - \beta^jA_j\right), \quad m=1,2,3,$$
$$\partial_t \Psi_\mathrm{mhd} = -\partial_j\left({F_\Psi}^j\right) - \xi\alpha\Psi_\mathrm{mhd} = -\partial_j\left(\alpha\sqrt\gamma\,A^j - \beta^j\Psi_\mathrm{mhd}\right) - \xi\alpha\Psi_\mathrm{mhd}.$$

$E_m$ (needed for the $A_m$ update) is computed at cell edges via the flux-CT method (Balsara & Spicer 1999), from the HLLE fluxes of the magnetic field, exactly as in `WhiskyMHD`, giving the same properties as constrained transport without needing special AMR prolongation/restriction operators to preserve $\nabla\cdot B=0$.

**Staggering.** Fluid primitives ($\rho,p_\mathrm{gas},v_m$) live at cell centers $(i,j,k)$; $B^i$ components live on cell faces (e.g. $B^1$ at $(i+\tfrac12,j,k)$); $A_i$ components live on cell edges (e.g. $A_1$ at $(i,j+\tfrac12,k+\tfrac12)$); $\Psi_\mathrm{mhd}$ lives on cell vertices $(i+\tfrac12,j+\tfrac12,k+\tfrac12)$. Because $G_A$ and $F_\Psi^{\,j}$ in the RHS expressions above are needed at locations that don't match where $A_j$/$\Psi_\mathrm{mhd}$ actually live, Spritz: (i) interpolates $\Psi_\mathrm{mhd}$ (vertex→center) and $A_j$ (edge→center) to compute $F_\Psi^{\,j}$ and $G_A$ at cell centers, (ii) interpolates those results back out to edges (for $F_\Psi^{\,j}$) and vertices (for $G_A$), then (iii) differentiates with a centered finite difference at the point needed, e.g.
$$\partial_x G_A\big|_{(i,j+1/2,k+1/2)} = \frac{G_A(i+\tfrac12,j+\tfrac12,k+\tfrac12) - G_A(i-\tfrac12,j+\tfrac12,k+\tfrac12)}{\Delta x}.$$

The three interpolation stencils used:
- **Vertices → center** (used for $\Psi_\mathrm{mhd}$), trilinear average of the 8 surrounding vertices:
$$f(i,j,k) = \tfrac18\Big[f(i\mp\tfrac12,j\mp\tfrac12,k\mp\tfrac12)\ \text{(all 8 sign combinations)}\Big].$$
- **Edges → center** (used for $A_x$; permute indices for $A_y,A_z$), average of the 4 surrounding edges:
$$f(i,j,k) = \tfrac14\Big[f(i,j-\tfrac12,k-\tfrac12)+f(i,j+\tfrac12,k-\tfrac12)+f(i,j-\tfrac12,k+\tfrac12)+f(i,j+\tfrac12,k+\tfrac12)\Big].$$
- **Center → edge** (used to get $F_\Psi^{\,j}$ back onto edges), average of 4 neighboring centers:
$$f(i,j+\tfrac12,k+\tfrac12) = \tfrac14\Big[f(i,j,k)+f(i,j+1,k)+f(i,j,k+1)+f(i,j+1,k+1)\Big].$$
- **Center → vertex** (used to get $G_A$ back onto vertices), average of 8 neighboring centers:
$$f(i+\tfrac12,j+\tfrac12,k+\tfrac12) = \tfrac18\Big[f(i,j,k)+f(i+1,j,k)+f(i,j+1,k)+f(i,j,k+1)+f(i+1,j+1,k)+f(i+1,j,k+1)+f(i,j+1,k+1)+f(i+1,j+1,k+1)\Big].$$

## Correspondence to the local Spritz source (`Spritz/Cactus/arrangements/SpritzCode/Spritz`)

| Paper quantity | Grid variable |
|---|---|
| $D$ | `dens` |
| $S_j$ | `scon[3]` (`sx,sy,sz`) |
| $\tau$ | `tau` |
| $\tilde B^i=\sqrt\gamma B^i$ | `dBx,dBy,dBz` |
| $B^i$ (primitive) | `Bx,By,Bz` |
| $A_i$ | `Avec_x,Avec_y,Avec_z` |
| $\Psi_\mathrm{mhd}$ | `psi_mhd` |
| $E_i$ | `Ex,Ey,Ez` |
| $b^0=\alpha^{-1}Wb^iv_i$, $b^2$ | local variables `bst`, `bs2` in `Spritz_Prim2Con.F90`/`Spritz_Con2Prim_MHD.F90` |
| $D\,Y_e$ | `Y_e_con` |

## Sources

- [P1] Cipolletta, Kalinani, Giacomazzo, Ciolfi, *Spritz: a new fully general-relativistic magnetohydrodynamics code*, arXiv:1912.04794 (source file `Spritz.tex`), §2 ("Equations") and §3.2 ("Electromagnetic Field Evolution").
- [P2] follow-up neutrino-leakage paper, arXiv:2012.10174 (source file `SpritzLeakage.tex`), §2 ("Basic Equations and Assumptions").
- [GRHydro] thornguide documentation: https://einsteintoolkit.org/thornguide/EinsteinEvolve/GRHydro/documentation.html, §3 ("Physical System") for the general conserved-variable/flux/source form, and §8.1 ("Source terms", including §8.1.1/§8.1.2) for the explicit time-derivative-free momentum ($S_{S_k}$) and energy ($S_\tau$) source terms and their Christoffel-symbol derivation.
- Spritz source code: `Spritz/Cactus/arrangements/SpritzCode/Spritz/{interface.ccl,src/Spritz_Prim2Con.F90,src/Spritz_Con2Prim_MHD.F90}` (cross-referenced against [matter_variables](matter_variables.md) notes on Spritz's variable names).

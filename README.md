<h1 align="center">GReTe</h1>

<p align="center">
  <strong>A General Relativistic Magnetohydrodynamics code for GRTeclyn.</strong>
</p>

<p align="center">
  <a href="https://github.com/GReTe-GRMHD/GReTe/actions/workflows/tests.yml"><img src="https://github.com/GReTe-GRMHD/GReTe/actions/workflows/tests.yml/badge.svg" alt="Tests"></a>
</p>

---

**GReTe** is a general-relativistic magnetohydrodynamics (GRMHD) extension
of [GRTeclyn](https://github.com/GRTLCollaboration/GRTeclyn). It adds a
matter module to GRTeclyn's CCZ4 spacetime evolution, built on AMReX.

## Authors

Rahime Matur ([@rmatur](https://github.com/rmatur)),
Beyhan Karakas ([@NRchist](https://github.com/NRchist)) and
Ian Hawke ([@IanHawke](https://github.com/IanHawke))

## Maintainers

- Beyhan Karakas ([@NRchist](https://github.com/NRchist))

## Contributors

- Miquel Miravet-Tenés ([@miqmiq](https://github.com/miqmiq)):
  Kelvin-Helmholtz instability example

## Name

**GReTe** is named after [Grete Hermann](https://en.wikipedia.org/wiki/Grete_Hermann)
(1901-1984), a German mathematician and philosopher of physics. She received
her doctorate under Emmy Noether in Göttingen, laid early foundations for
computer algebra, and worked on the foundations of quantum mechanics.

## Methods

- **Fluid:** AFD-WENO AO(5,3) reconstruction with an HLLE Riemann solver.
- **Magnetic field:** evolved through the vector potential in a generalized
  Lorenz gauge.
- **Con2prim:** Noble et al. (2006), with an atmosphere fallback.
- **AMR:** conservative interpolation and restriction for the matter variables.

## Installation

Clone [GRTeclyn](https://github.com/GRTLCollaboration/GRTeclyn) and
[AMReX](https://github.com/AMReX-Codes/amrex), and point the build at them:

```bash
export GRTECLYN_HOME=/path/to/GRTeclyn
export AMREX_HOME=/path/to/amrex
```

Then build and run an example:

```bash
cd Examples/AlfvenWave
make -j4
mpiexec -n 1 ./AlfvenWave3d.gnu.MPI.ex params.txt
```

## Repository

| Directory | Contents |
|---|---|
| [`Source/GRMHD/`](Source/GRMHD/README.md) | the GRMHD module |
| `Examples/` | Alfven wave, Balsara shock tubes, Orszag-Tang vortex, Kelvin-Helmholtz, TOV stars, binary neutron stars |
| `Tests/GRMHD/` | unit tests, one `run_*_test.sh` each |
| [`scripts/`](scripts/README.md) | plotting scripts |
| `planning/` | design notes and equations |

Each example has its own `README.md`.

## Based on

GReTe is ported from **RAKI**, our own GRMHD code
([arXiv:2610.39792](https://arxiv.org/abs/2610.39792)). SotonGRMHD, which
some file names refer to, is an earlier version of RAKI. We also used:

- **GRHydro**: variable names and the Noble et al. con2prim.
- **AsterX**: the con2prim integration pattern.
- **[WhiskyTHC](https://github.com/WhiskyTHCX)**: reconstruction, flux
  formulation and the positivity-preserving limiter.

The port was written with the help of Claude (Anthropic). The authors ran
the tests and checked the results.

## Citation

If you use GReTe, please cite the RAKI paper:

> R. Matur, B. Karakas, I. Hawke, N. Andersson, *RAKI: High-Order Alternative
> Finite Differences for General Relativistic Magnetohydrodynamics* (2026),
> [arXiv:2610.39792](https://arxiv.org/abs/2610.39792).

Citation metadata is in [`CITATION.cff`](CITATION.cff).

## License

Copyright (C) 2026 Rahime Matur, Beyhan Karakas, Ian Hawke.

GReTe is released under the GNU General Public License, version 3 or later
(see [`LICENSE`](LICENSE)), with the additional terms in
[`NOTICE.md`](NOTICE.md). Code from other projects is listed in
[`THIRD_PARTY.md`](THIRD_PARTY.md).

GReTe comes with no warranty. We do not guarantee that its results are
correct; you use it at your own risk and are responsible for checking them.

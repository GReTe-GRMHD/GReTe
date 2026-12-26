# Third-party code and data

GReTe itself is licensed under the GNU General Public License, version 3 or
later (see `LICENSE` and `NOTICE.md`). It also includes code that was ported
from other projects. Those files keep their original copyright and licence notices in
their headers, are distributed under those licences, and are listed below.

## Code

| GReTe file(s) | derived from | copyright | licence |
|---|---|---|---|
| `Main_*.cpp`, `*Level.*`, `StateVariables.hpp`, `SimulationParameters.hpp` and `GNUmakefile` in `Examples/`, `Tools/LoreneToAMReX/GNUmakefile`, `Source/Tagging/DensTagger.hpp`, and the files in `Source/GRMHD` and `Tests/GRMHD` whose header mentions GRTeclyn | **GRTeclyn** ([github.com/GRTLCollaboration/GRTeclyn](https://github.com/GRTLCollaboration/GRTeclyn)) | (c) 2022 The GRTL Collaboration | BSD 3-Clause (`LICENSES/BSD-3-Clause-GRTeclyn.txt`) |
| `Examples/BNS/NSTracker.hpp` | Einstein Toolkit thorn **NSTracker**, `src/NSTracker.c` ([bitbucket.org/knarrff/nstracker](https://bitbucket.org/knarrff/nstracker)) | (C) 2008-2021 Frank Löffler | GPL v2 or later |
| `Examples/BNS/LoreneBinNSReader.cpp`, `Examples/BNS/LoreneUnits.hpp`, `Examples/BNS/BNSDecomposition.hpp` | Einstein Toolkit thorn **Meudon_Bin_NS**, `src/Bin_NS.cc` ([bitbucket.org/einsteintoolkit/einsteininitialdata](https://bitbucket.org/einsteintoolkit/einsteininitialdata)) | (c) 2009 Erik Schnetter, (c) 2010 Frank Löffler | GPL v2 or later |
| `Source/GRMHD/Con2PrimNoble.hpp` | Einstein Toolkit thorn **GRHydro**, `src/GRHydro_Con2PrimM_pt.c` and `src/GRHydro_Con2PrimM_polytype_pt.c` ([bitbucket.org/einsteintoolkit/einsteinevolve](https://bitbucket.org/einsteintoolkit/einsteinevolve)), itself derived from **PVS_GRMHD** | (c) 2006 Scott C. Noble, Charles F. Gammie, Jonathan C. McKinney, Luca Del Zanna | GPL v2 or later |
| `Source/GRMHD/SeedMagneticField.hpp`, `Tests/GRMHD/test_seed_magnetic_field.cpp` | Einstein Toolkit thorn **Seed_Magnetic_Fields** (WVUThorns, [bitbucket.org/zach_etienne/wvuthorns](https://bitbucket.org/zach_etienne/wvuthorns)) | (c) 2015 Zachariah B. Etienne | BSD 2-Clause (full text in the file headers) |
| `Tests/GRMHD/test_soton_emtensor.cpp` (the `reference_lower_T_asterx` check only) | **AsterX**, `AsterX/src/tmunu.cxx` ([github.com/jaykalinani/AsterX](https://github.com/jaykalinani/AsterX)) | M. Chabanov, L. Ji, J. Kalinani, A. Wen and contributors | LGPL v3 (`LICENSES/LGPL-3.0.txt`) |

The GPL-derived files are distributed under the GPL (version 2 or later),
as their licence requires. A binary that links them is also covered by
the GPL. Since `Con2PrimNoble.hpp` is part of the core (`Source/GRMHD`),
this applies to every GReTe executable, not only to the BNS example
(`Examples/BNS`, `Tools/LoreneToAMReX`). The converter also links LORENE itself
([lorene.obspm.fr](https://lorene.obspm.fr/)), which is licensed under
the GPL (version 2 or later). The full text of the GPL version 2 is in
`LICENSES/GPL-2.0.txt`.

## Our own earlier code

These files are ported from **RAKI**, our own GRMHD thorn for the Einstein
Toolkit (R. Matur, B. Karakas, I. Hawke), or from its earlier version,
**SotonGRMHD**. They are not third-party code:

- `Source/GRMHD/SotonHLLE.hpp`: HLLE Riemann solver
- `Source/GRMHD/SotonEMTensor.hpp`: stress-energy tensor
- `Source/GRMHD/AFDAO5.hpp`: AFD-WENO kernels
- `Source/GRMHD/GRMHDPPLim.hpp`: flux limiter and conserved-state projection

The flux limiter in `GRMHDPPLim.hpp` is a GRMHD version of the
positivity-preserving limiter in **WhiskyTHC** (D. Radice, L. Rezzolla and
F. Galeazzi, [arXiv:1312.5004](https://arxiv.org/abs/1312.5004)), which
follows Hu, Adams and Shu
([arXiv:1203.1540](https://arxiv.org/abs/1203.1540)).

## Data

The BNS initial-data file `G2_I12vs12_D4R33T21_45km.resu` is not part of
this repository. It is LORENE data from the Einstein Toolkit BNS gallery
example, and is downloaded separately (see
`Examples/BNS/et_id/README.md`). When you use it, cite the LORENE binary
neutron star papers listed on
[lorene.obspm.fr/data/binNS.html](https://lorene.obspm.fr/data/binNS.html).

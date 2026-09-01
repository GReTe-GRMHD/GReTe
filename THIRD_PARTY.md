# Third-party code and data

GReTe itself is licensed under the GNU General Public License, version 3 or
later (see `LICENSE` and `NOTICE.md`). It also includes code that was ported
from other projects. Those files keep their original copyright and licence notices in
their headers, are distributed under those licences, and are listed below.

## Code

| GReTe file(s) | derived from | copyright | licence |
|---|---|---|---|
| `Main_*.cpp`, `*Level.*`, `StateVariables.hpp`, `SimulationParameters.hpp` and `GNUmakefile` in `Examples/`, `Tools/LoreneToAMReX/GNUmakefile`, `Source/Tagging/DensTagger.hpp`, and the files in `Source/GRMHD` and `Tests/GRMHD` whose header mentions GRTeclyn | **GRTeclyn** ([github.com/GRTLCollaboration/GRTeclyn](https://github.com/GRTLCollaboration/GRTeclyn)) | (c) 2022 The GRTL Collaboration | BSD 3-Clause (`LICENSES/BSD-3-Clause-GRTeclyn.txt`) |
| `Tests/GRMHD/test_soton_emtensor.cpp` (the `reference_lower_T_asterx` check only) | **AsterX**, `AsterX/src/tmunu.cxx` ([github.com/jaykalinani/AsterX](https://github.com/jaykalinani/AsterX)) | M. Chabanov, L. Ji, J. Kalinani, A. Wen and contributors | LGPL v3 (`LICENSES/LGPL-3.0.txt`) |

## Data

The BNS initial-data file `G2_I12vs12_D4R33T21_45km.resu` is not part of
this repository. It is LORENE data from the Einstein Toolkit BNS gallery
example, and is downloaded separately (see
`Examples/BNS/et_id/README.md`). When you use it, cite the LORENE binary
neutron star papers listed on
[lorene.obspm.fr/data/binNS.html](https://lorene.obspm.fr/data/binNS.html).

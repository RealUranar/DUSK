# Third-party licences

DUSK itself is released under the BSD 2-Clause licence (see [LICENSE](./LICENSE)). This file lists what it builds against, contains or ships,
with licence and origin. `cmake --install` puts it into `share/doc/dusk/licences` together with the full texts it refers to. Whoever passes on a program that contains DUSK
has to pass on these texts as well.

## Compiled into the library

| Part | Licence | Origin | Full text |
|---|---|---|---|
| BITE (`extern/bite-src`) | BSD-2-Clause | https://github.com/RealUranar/BITE | `bite/LICENSE` |
| libxc 6.2.2, unmodified, fetched at build time and linked statically (`DUSK_WITH_LIBXC`) | MPL-2.0 | https://gitlab.com/libxc/libxc/-/archive/6.2.2/libxc-6.2.2.tar.gz | `libxc/COPYING` |
| D3 parameters (`src/d3/d3_params.cpp`) | Apache-2.0 | tad-dftd3 and tad-mctc, see [data/d3](data/d3/README.md) | `d3/LICENSE` |
| D4 parameters (`src/d4/d4_params.cpp`) | Apache-2.0 | tad-dftd4 and tad-mctc, see [data/d4](data/d4/README.md) | `d4/LICENSE` |
| EEQ parameters (`src/eeq/eeq_params.cpp`) | Apache-2.0 | multicharge and mctc-lib, see [data/eeq](data/eeq/README.md) | `eeq/LICENSE` |
| Solvent names and dielectric constants, formulas of the PCM surface (`src/solvent`) | Apache-2.0 | PySCF 2.15.1, https://github.com/pyscf/pyscf; rewritten in C++ | `d3/LICENSE` (the same Apache text), `pyscf/NOTICE` |
| UFF atom types (`src/opt/uff_params.inc`) | BSD-3-Clause | table of RDKit 2026.09.3, https://github.com/rdkit/rdkit; the force field is written from the paper | below |
| Lebedev rules (`src/dft/grid.cpp`) | BSD-2-Clause | C port in NoSpherA2, https://github.com/AK-Kleemiss/NoSpherA2; rules by V. Lebedev and D. Laikov, Doklady Mathematics 59, 477 (1999) | NoSpherA2's licence, the same text as `LICENSE` |
| Second-order and quasi-Newton SCF, ROHF (`src/scf/trah.cpp`, `soscf`, `rohf`) | BSD-2-Clause | NoSpherA2. The rule for the trust radius was written by Florian Kleemiß for the group's copy of occ and is released here by its author; occ's own code (GPL-3.0 or LGPL-3.0) is not used | as `LICENSE` |

The source of libxc is available from the address in the table. DUSK does not change it.

## Basis sets (`data/basis`)

| Files | Origin |
|---|---|
| `cc-pv*`, `def2-*`, `sto-3g` except the next row | Basis Set Exchange, https://www.basissetexchange.org (B. P. Pritchard and others, J. Chem. Inf. Model. 59, 4814 (2019)), partly by way of NoSpherA2's BasisSetGenerator or of the unchanged Basis Set Exchange files that occ ships |
| `aug-cc-pvtz`, `def2-qzvppd` | basis library of PySCF 2.15.1, Apache-2.0, converted to the Gaussian format (`pyscf/NOTICE`) |

The header of each file names its source. Basis sets are published data: please cite their authors.

## Libraries of the build environment

They are not part of this repository. A package that contains one of them needs its licence text too.

| Library | Licence | Used for |
|---|---|---|
| Intel oneMKL | Intel Simplified Software License | BLAS and LAPACK on x86-64 |
| OpenBLAS | BSD-3-Clause | BLAS and LAPACK without MKL (Apple silicon) |
| Apple Accelerate | part of macOS | BLAS and LAPACK, optional |
| LLVM OpenMP or Intel OpenMP | Apache-2.0 with LLVM exception; Intel Simplified Software License | threads |

## Tests only, not installed

| Part | Licence |
|---|---|
| doctest (`third_party/doctest`, also in BITE) | MIT, text in the file's header |

Reference values in `tests/ref` were computed with PySCF, ORCA and occ. They contain no code of these programs.

## RDKit

Copyright (c) 2006-2015, Rational Discovery LLC, Greg Landrum, and Julie Penzotti and others. All rights reserved.

Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions
are met:

1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.
2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in
   the documentation and/or other materials provided with the distribution.
3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote products derived from
   this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED
AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT
OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

# EEQ parameter tables: source and licence

Used by `src/eeq/eeq_params.cpp` (the numbers are embedded there; this directory holds the licence record).

## Licence check (done 2026-12-01 by reading the LICENSE files at the commits below)

| Candidate | Commit checked | LICENSE | Used |
|---|---|---|---|
| https://github.com/grimme-lab/multicharge | `aa2daadb0d34c98b971be8638cc264ec825d49a5` (2026-11-27) | Apache License 2.0 (`LICENSE`, git blob `d645695673349e3947e8e5ae42332d0ac3164cd7`; the source file header says `SPDX-Identifier: Apache-2.0`) | yes: chi, eta, kcn, rad |
| https://github.com/grimme-lab/mctc-lib | `71a21af5de3bf3e08d1e70bc91848fd539f90173` (2026-11-20) | Apache License 2.0 (`LICENSE`, byte-identical to the one above) | yes: covalent radii |
| https://github.com/tad-mctc/tad-multicharge | `523427e7dea0d789e99a4228f6d81f58db5a2c5d` (2026-10-26) | Apache-2.0 (GitHub licence detection of `LICENSE`) | no (same parameters, not needed) |
| occ (GPL-3), dftd4 (LGPL-3) | not consulted for tables or code | | no |

Neither repository has a NOTICE file at those commits (HTTP 404 for `NOTICE`), so Apache-2.0 section 4 asks for: a copy of
the licence (`data/eeq/LICENSE`, this directory), retained notices in the used data (the source headers give no copyright
line; the origin is recorded in the header of `src/eeq/eeq_params.cpp` and here), and a statement of changes: the numbers
were parsed from the Fortran arrays unchanged (printed with 8 decimals, as in the source) and stored as a C++ table; no
Fortran code is used. The covalent radii are stored as the original Pyykko-Atsumi values in angstrom (before the factor 4/3).

## What was taken, from where

* `eeq_chi`, `eeq_eta`, `eeq_kcnchi`, `eeq_rad` for Z = 1..103: `src/multicharge/param/eeq2019.f90` of multicharge at the commit
  above (EEQ model of Caldeweyher et al., J. Chem. Phys. 150, 154122 (2019), doi:10.1063/1.5090222). Atomic units.
* `covalent_rad_2009` (Z = 1..103 of 118): `src/mctc/data/covrad.f90` of mctc-lib at the commit above; Pyykko and Atsumi,
  Chem. Eur. J. 15, 188 (2009), values for metals decreased by 10 %. Angstrom.
* Constants (not tables) were read from `src/multicharge/param.f90` (`cn_exp = 7.5`, `cn_max = 8`, `cutoff = 25` bohr),
  `src/multicharge/model/eeq.f90` (self term `eta + sqrt(2/pi)/rad`, pair term `erf(r/sqrt(rad_i^2+rad_j^2))/r`,
  `kcnchi/sqrt(cn+1e-14)*cn`, charge constraint as a bordered matrix) and mctc-lib `ncoord/erf.f90`
  (`0.5 (1 + erf(-kcn (r - rc)/rc))`, `rc = rcov_i + rcov_j`) and `ncoord/type.f90` (`ln(1+e^cnmax) - ln(1+e^(cnmax-cn))`);
  `covrad.f90` scales the radii by 4/3. The algorithm in `src/eeq/eeq.cpp` is written from the published equations.

## Reference numbers

`tests/ref/eeq_ref.json` (generator `tools/gen_eeq_refs.py`): dftd4-python 4.3.1 (conda-forge) charges, used only as a numerical
reference. Tests compare to 1e-6 e.

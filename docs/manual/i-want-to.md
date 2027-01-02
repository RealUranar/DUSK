# I want to ...

Find your task, put the keys into your input file, and read the page for an example and for what can go wrong. New to DUSK? Start with [Getting started](01-getting-started.md).

Every input also needs `xyz`, `basis` and, where they are not 0 and 1, `charge` and `multiplicity`. If you have no reason for
something else, use `method = b3lyp`, `dispersion = d4`, `basis = def2-svp`, `aux_basis = def2-universal-jkfit` and `grids = DuskGrid2`.

## Structures

| I want to ... | keys | page |
|---|---|---|
| find the structure of a molecule | `task = opt` | [5](05-geometry-optimisation.md) |
| know whether a structure is a minimum | `task = opt+freq` | [5](05-geometry-optimisation.md) |
| compare conformers | `task = opt` for each, then compare the energies | [5](05-geometry-optimisation.md) |
| clean up a structure I have drawn | `method = uff`, `task = opt`, nothing else | [13](13-force-field-and-outside-forces.md) |
| turn a bond or stretch it step by step, or pull two molecules apart | `task = scan`, `scan_atoms`, `scan_from`, `scan_to` | [7](07-scans.md) |

## Energies

| I want to ... | keys | page |
|---|---|---|
| compute the energy of a structure | no `task` | [1](01-getting-started.md) |
| choose functional and basis set | `method`, `basis` | [2](02-choosing-a-method.md) |
| make a calculation faster | `aux_basis = def2-universal-jkfit` | [2](02-choosing-a-method.md) |
| compute a reaction energy or a binding energy | each molecule on its own, all with the same settings, then [difference.py](examples/scripts/difference.py) | [2](02-choosing-a-method.md) |
| get enthalpies and free energies | `task = opt+freq`, `freq_temperature`, `freq_qrrho` | [6](06-frequencies-and-thermochemistry.md) |
| describe molecules that touch without a bond | `dispersion = d4` | [3](03-dft-and-hartree-fock.md) |
| put the molecule into a solvent | `solvent_name = water` | [3](03-dft-and-hartree-fock.md) |
| put it into an electric field, or among charges | `field`, `point_charges_file` | [3](03-dft-and-hartree-fock.md) |
| compute a compound of a heavy element | `basis = def2-svp` brings the core potential with it | [3](03-dft-and-hartree-fock.md) |
| get a very accurate energy of a small molecule | `method = hf`, `post = ccsd(t)`, `basis = cc-pvtz` or larger, no `aux_basis` | [10](10-correlated-methods.md) |

## Reactions

| I want to ... | keys | page |
|---|---|---|
| find the barrier between two structures | `task = path+freq`, `xyz_end` | [8](08-reaction-paths.md) |
| improve my guess of a transition state | `task = saddle+freq` | [9](09-transition-states.md) |
| see which reactions start from a molecule | `task = ts+freq` | [9](09-transition-states.md) |
| see other ways between two structures | `task = explore`, `xyz_end` | [9](09-transition-states.md) |
| search with a fast machine-learned potential | `path_external` | [13](13-force-field-and-outside-forces.md) |

## Spectra and properties

| I want to ... | keys | page |
|---|---|---|
| know the vibrations, and see the atoms move | `task = opt+freq`, `freq_molden = file` (positions only, no intensities) | [6](06-frequencies-and-thermochemistry.md) |
| know where a molecule absorbs light | `td = tda`, `td_roots = 10` | [12](12-excited-states.md) |
| know dipole moment, charges and orbital energies | nothing, they are in every result | [1](01-getting-started.md), [14](14-densities-and-orbitals.md) |
| look at orbitals in a viewer | `molden = orbitals.molden` | [14](14-densities-and-orbitals.md) |

## Difficult molecules

| I want to ... | keys | page |
|---|---|---|
| compute a radical, a triplet or a metal complex with unpaired electrons | `multiplicity`, `reference = uhf` | [4](04-radicals-and-metals.md) |
| compute a singlet whose two electrons sit at different atoms | `reference = uhf`, `broken_symmetry = 45` | [4](04-radicals-and-metals.md) |
| get a stubborn calculation to converge | `second_order = on`, or `level_shift`, `damping` | [4](04-radicals-and-metals.md) |
| test whether the SCF found the right state | `reference = uhf`, `stability_check = true` | [4](04-radicals-and-metals.md) |
| go beyond a single determinant | from C++ only | [11](11-casci-and-full-ci.md) |

## Everything else

| I want to ... | | page |
|---|---|---|
| know what a key means | the alphabetical list | [All keys](keys.md) |
| find my ORCA keyword | | [15](15-coming-from-orca.md) |
| understand a message | | [16](16-troubleshooting.md) |
| call DUSK from my own program | C++ and Python programs next to the examples | [1](01-getting-started.md), [5](05-geometry-optimisation.md), [8](08-reaction-paths.md), [11](11-casci-and-full-ci.md) |

# All keys

Every setting of `dusk_cli`, with what it does, its default and the page that explains it. You need very few of them: start with the
first table. To look for something, search this page in the browser (Ctrl+F); to start from a task, see [I want to ...](i-want-to.md).

*This page is written by [tools/manual_keys.py](../../tools/manual_keys.py) from the source code of DUSK. Do not edit it by hand.*

## The keys most inputs need

| key | a good choice |
|---|---|
| `xyz`, `charge`, `multiplicity` | your molecule. With unpaired electrons also `reference = uhf` |
| `task` | nothing for an energy, `opt+freq` for a structure, `path+freq` for a reaction; more in [I want to ...](i-want-to.md) |
| `method` | `b3lyp` together with `dispersion = d4` |
| `basis` | `def2-svp` for structures, `def2-tzvp` for energies |
| `aux_basis` | `def2-universal-jkfit`: density fitting, faster |
| `grids` | `DuskGrid2` |
| `out` | a file for the results |

Leave everything else alone until a page of this manual tells you otherwise. The defaults are meant to work.

## Keys by their first word

| begins with | belongs to |
|---|---|
| `opt_` | geometry optimisation |
| `freq_` | frequencies and thermochemistry |
| `scan_` | scans |
| `path_`, `saddle_`, `ts_` | reaction paths and transition states |
| `td_` | excited states |
| `cc_` | coupled cluster |
| `conv_` | convergence of the SCF |
| `solvent_`, `cosx_`, `ri_` | solvent, exchange on a grid, density fitting |

A key of a task that you did not ask for is an error: `scan_points` needs `task = scan`, `td_roots` needs `td`.

## All 157 keys

Write `true` or `false` for yes or no. *Reference* in the last column: a key for experts, described in the technical documentation.

| key | values | default | what it does | page |
|---|---|---|---|---|
| `aux_basis` | text | `none` | auxiliary basis for density fitting: faster, with a negligible error. Good choice: `def2-universal-jkfit` | [2](02-choosing-a-method.md) |
| `basis` | text | needed | the basis set: a name such as `def2-svp`, or a file | [1](01-getting-started.md) |
| `basis_dir` | text | that of DUSK | folder with the basis set files | [reference](../user-guide.md#13-command-line-driver) |
| `bonds` | text | from the distances | force field only: the bonds, as `"1-2:1, 2-3:1.5"` (atoms from 1, then the order of the bond) | [13](13-force-field-and-outside-forces.md) |
| `broken_symmetry` | number | 0 | mixes HOMO and LUMO of the start by this angle in degrees, to find an open-shell singlet | [4](04-radicals-and-metals.md) |
| `cc_conv_energy` | number | 1e-11 | coupled cluster: largest change of the energy at the end, in hartree | [reference](../user-guide.md#8-correlated-methods-mp2-mp3-mp4-ccsd-ccsdt) |
| `cc_conv_residual` | number | 1e-10 | coupled cluster: how exactly the equations are solved | [reference](../user-guide.md#8-correlated-methods-mp2-mp3-mp4-ccsd-ccsdt) |
| `cc_max_iter` | whole number | 100 | coupled cluster: the largest number of steps | [reference](../user-guide.md#8-correlated-methods-mp2-mp3-mp4-ccsd-ccsdt) |
| `cc_spin_adapted` | `true` `false` | `true` | `false`: the slow general equations, only as a check | [reference](../user-guide.md#8-correlated-methods-mp2-mp3-mp4-ccsd-ccsdt) |
| `charge` | whole number | 0 | total charge of the molecule | [1](01-getting-started.md) |
| `conv_commutator` | number | 1e-6 | SCF convergence: largest element of FDS - SDF | [reference](../user-guide.md#3-options) |
| `conv_density_max` | number | 1e-5 | SCF convergence: largest change of an element of the density matrix | [reference](../user-guide.md#3-options) |
| `conv_density_rms` | number | 1e-6 | SCF convergence: mean change of the density matrix | [reference](../user-guide.md#3-options) |
| `conv_energy` | number | 1e-7 | SCF convergence: change of the energy in hartree | [reference](../user-guide.md#3-options) |
| `conv_gradient` | number | 7e-5 | SCF convergence: largest element of the Fock matrix between an occupied and an empty orbital | [reference](../user-guide.md#3-options) |
| `convergence` | `normal` `sloppy` `tight` `nosphera2` | `normal` | how exactly the SCF is solved. `normal` is enough for energies, `tight` is better when the atoms move | [4](04-radicals-and-metals.md) |
| `corr_aux` | text | none | auxiliary basis of the methods that begin with `df-` (needed) or `l` | [10](10-correlated-methods.md) |
| `cosx_grid` | whole number | 1 | `jk = cosx`: grid of the exchange, 1 (coarse) to 5. Take 2 or more when the atoms move | [reference](../cosx.md) |
| `cosx_overlap_fit` | `true` `false` | `true` | `jk = cosx`: corrects the error of the grid. Has to be `false` when the atoms move or frequencies are wanted | [2](02-choosing-a-method.md) |
| `cosx_schedule` | `true` `false` | `true` | `jk = cosx`: begins on a coarser grid. Saves time, same result | [reference](../cosx.md) |
| `d3_atm` | `true` `false` | `false` | D3: adds the term of three atoms | [reference](../user-guide.md#13-command-line-driver) |
| `d3_functional` | text | `method` | D3: take the parameters of this functional | [reference](../user-guide.md#13-command-line-driver) |
| `d4_functional` | text | `method` | D4: take the parameters of this functional | [reference](../user-guide.md#13-command-line-driver) |
| `damping` | number | 0 | mixes in this part of the old density (0 to below 1), against an SCF that swings | [4](04-radicals-and-metals.md) |
| `density` | `none` `unrelaxed` `relaxed` `both` | `none` | dipole and charges from a correlated method. `relaxed` is the one to take for a dipole moment | [10](10-correlated-methods.md) |
| `density_file` | text | none | writes the density matrices as text | [14](14-densities-and-orbitals.md) |
| `dh_aux` | text | `none` | auxiliary basis of the MP2 part of a double hybrid | [10](10-correlated-methods.md) |
| `diis_size` | whole number | 8 | SCF: how many earlier steps are used for the next one | [reference](../user-guide.md#3-options) |
| `dispersion` | `none` `d4` `d3bj` `d3zero` | `none` | adds the dispersion energy most functionals lack. Good choice: `d4`. Not for functionals that contain it | [3](03-dft-and-hartree-fock.md) |
| `domain_threshold` | number | 0 | local methods: atoms with less than this part of an orbital are left out | [reference](../user-guide.md#8-correlated-methods-mp2-mp3-mp4-ccsd-ccsdt) |
| `ecp` | text | `auto` | core potential of heavy atoms. `auto`: the one that belongs to the basis set | [3](03-dft-and-hartree-fock.md) |
| `eeq` | `true` `false` | `false` | also prints charges that need no wavefunction (those D4 uses) | [14](14-densities-and-orbitals.md) |
| `explore_depth` | whole number | 1 | `task = explore`: so many reaction steps away from the start | [reference](../reaction-path.md) |
| `field` | numbers | none | electric field `x,y,z` in atomic units | [3](03-dft-and-hartree-fock.md) |
| `freq_cphf_batch` | whole number | from `memory_mb` | analytic frequencies: displacements treated together | [reference](../user-guide.md#hessian-frequencies-thermochemistry-2026-12-19) |
| `freq_cphf_block` | `true` `false` | `true` | analytic frequencies: all equations at once. `false`: one after the other, slower | [reference](../user-guide.md#hessian-frequencies-thermochemistry-2026-12-19) |
| `freq_cphf_grid` | whole number | `grid` | analytic frequencies: a coarser grid for the slowest part, 1 to 5 | [reference](../user-guide.md#hessian-frequencies-thermochemistry-2026-12-19) |
| `freq_cphf_max_iterations` | whole number | 60 | analytic frequencies: the largest number of steps | [reference](../user-guide.md#hessian-frequencies-thermochemistry-2026-12-19) |
| `freq_cphf_tolerance` | number | 1e-9 | analytic frequencies: how exactly the equations are solved | [reference](../user-guide.md#hessian-frequencies-thermochemistry-2026-12-19) |
| `freq_hessian` | `true` `false` | `false` | also writes the second derivatives of the energy into the result | [6](06-frequencies-and-thermochemistry.md) |
| `freq_method` | `fd` `analytic` | `fd` | `analytic` is usually faster; `fd` (finite differences) works for every method that has forces | [5](05-geometry-optimisation.md) |
| `freq_molden` | text | none | writes the vibrations into this file, for viewers that show which atoms move | [6](06-frequencies-and-thermochemistry.md) |
| `freq_pressure` | number | 101325 | pressure in pascal | [6](06-frequencies-and-thermochemistry.md) |
| `freq_qrrho` | `true` `false` | `false` | better entropy of soft vibrations (quasi-RRHO, Grimme). Good choice for flexible molecules: `true` | [6](06-frequencies-and-thermochemistry.md) |
| `freq_qrrho_bav` | `molecule` or number | `1e-44` | quasi-RRHO: mean moment of inertia in kg m², or `molecule` | [reference](../user-guide.md#hessian-frequencies-thermochemistry-2026-12-19) |
| `freq_qrrho_enthalpy` | `true` `false` | `false` | the same idea for the enthalpy | [6](06-frequencies-and-thermochemistry.md) |
| `freq_qrrho_freq0` | number | 100 | quasi-RRHO: vibrations below this many cm⁻¹ count as soft | [6](06-frequencies-and-thermochemistry.md) |
| `freq_step` | number | 1e-3 | finite differences: how far the atoms are moved, in bohr | [reference](../user-guide.md#hessian-frequencies-thermochemistry-2026-12-19) |
| `freq_symmetry` | `auto` or number | `auto` | symmetry number of the rotation; `auto` finds it from the structure | [6](06-frequencies-and-thermochemistry.md) |
| `freq_symmetry_tolerance` | number | 1e-2 | how exact the symmetry has to be for that, in bohr | [reference](../user-guide.md#hessian-frequencies-thermochemistry-2026-12-19) |
| `freq_temperature` | number | 298.15 | temperature in kelvin | [6](06-frequencies-and-thermochemistry.md) |
| `frozen_core` | `auto` or number | `auto` | inner orbitals that are left out of the correlation. `auto` counts them for every element; a number is that of the whole molecule, `0` includes all electrons | [10](10-correlated-methods.md) |
| `gradient` | `true` `false` | `false` | also computes the forces on the atoms (the gradient) | [14](14-densities-and-orbitals.md) |
| `grid` | whole number | 3 | the grid of the functional alone, 1 (coarse) to 5 (best). `grids` sets all grids with one name | [2](02-choosing-a-method.md) |
| `grid_pruning` | `on` `off` `core` `light` | `on`; `DuskGrid1` and `2`: `light` | fewer grid points near the nuclei and far out. `off` and `core` are more exact and slower | [reference](../user-guide.md#3-options) |
| `grid_response` | `true` `false` | `true` | forces include the change of the grid with the atoms | [reference](../user-guide.md#13-command-line-driver) |
| `grids` | text | `DuskGridClassic` | the integration grids: `DuskGrid1`, `DuskGrid2` (good choice), `DuskGrid3`, or `DuskGridClassic`. Use the same for everything you compare | [2](02-choosing-a-method.md) |
| `guess` | `sad` `core` `smallbasis` | `sad` | the first orbitals: from atoms (`sad`), from bare nuclei (`core`), from a calculation in a small basis (`smallbasis`) | [4](04-radicals-and-metals.md) |
| `guess_basis` | text | `sto-3g` | the small basis of `guess = smallbasis` | [reference](../user-guide.md#3-options) |
| `guess_rank_cut` | number | 1e-4 | density fitting: how much of the first density is used. No effect on the result | [reference](../user-guide.md#5-density-fitting) |
| `hessian_aux_basis` | text | `none` | auxiliary basis for the stability check and the second-order steps with `jk = cosx` or without `aux_basis`: much faster, the energy does not change | [4](04-radicals-and-metals.md) |
| `integral_threshold` | number | 1e-12 | integrals below this are left out | [reference](../user-guide.md#3-options) |
| `jk` | `auto` `direct` `stored` `ri` `cosx` | `auto` | how Coulomb and exchange are computed. `auto` takes density fitting (`ri`) with `aux_basis`, else the exact integrals. `cosx`: exchange on a grid, for large molecules with hybrids | [2](02-choosing-a-method.md) |
| `level_shift` | number | 0 | moves the empty orbitals up by this many hartree, against an SCF that swings | [4](04-radicals-and-metals.md) |
| `light_speed` | number | 137.03599967994 | speed of light in atomic units, for `relativity = x2c` | [reference](../x2c.md) |
| `linear_dependence` | number | 1e-7 | combinations of basis functions that are more alike than this are removed | [reference](../user-guide.md#3-options) |
| `lno_threshold` | number | 1e-6 | local methods: smaller is more exact and slower | [reference](../user-guide.md#8-correlated-methods-mp2-mp3-mp4-ccsd-ccsdt) |
| `localization` | `pm` `boys` | `pm` | local methods: how the orbitals are localised (Pipek-Mezey or Boys) | [reference](../user-guide.md#8-correlated-methods-mp2-mp3-mp4-ccsd-ccsdt) |
| `max_iterations` | whole number | 100 | the largest number of SCF steps | [4](04-radicals-and-metals.md) |
| `memory_mb` | number | 8000 | memory DUSK may use, in megabytes | [1](01-getting-started.md) |
| `method` | text | `hf` | a functional such as `b3lyp`, or `hf` (Hartree-Fock), or `uff` (a force field) | [2](02-choosing-a-method.md) |
| `molden` | text | none | writes the orbitals into this file, for viewers | [14](14-densities-and-orbitals.md) |
| `multiplicity` | whole number | 1 | number of unpaired electrons plus one. Above 1 it needs `reference = uhf` | [1](01-getting-started.md) |
| `nl_grid` | whole number | two below `grid` | functionals with VV10: grid of that part, 1 to 5 | [reference](../user-guide.md#13-command-line-driver) |
| `opt_convergence` | `normal` `tight` `loose` | `normal` | when an optimisation stops. `tight` before frequencies | [5](05-geometry-optimisation.md) |
| `opt_coordinates` | `redundant` `cartesian` | `redundant` | moves bonds and angles (`redundant`), or x, y and z | [reference](../user-guide.md#13-command-line-driver) |
| `opt_dmax` | number | 3.4015070e-3 | optimisation: largest movement of an atom at the end, in bohr | [reference](../user-guide.md#13-command-line-driver) |
| `opt_drms` | number | 2.2676713e-3 | optimisation: mean movement of the atoms at the end, in bohr | [reference](../user-guide.md#13-command-line-driver) |
| `opt_energy` | number | 1e-6 | optimisation: change of the energy at the end, in hartree | [reference](../user-guide.md#13-command-line-driver) |
| `opt_gmax` | number | 4.5e-4 | optimisation: largest force at the end, in hartree/bohr | [reference](../user-guide.md#13-command-line-driver) |
| `opt_grms` | number | 3e-4 | optimisation: mean force at the end, in hartree/bohr | [reference](../user-guide.md#13-command-line-driver) |
| `opt_max_steps` | whole number | 100 | the largest number of steps | [5](05-geometry-optimisation.md) |
| `opt_trajectory` | text | none | writes every structure on the way into this file | [5](05-geometry-optimisation.md) |
| `opt_trust` | number | 0.3 | how far the first step may go | [reference](../user-guide.md#13-command-line-driver) |
| `opt_xyz` | text | none | writes the optimised structure into this file | [5](05-geometry-optimisation.md) |
| `out` | text | screen | writes the results into this file | [1](01-getting-started.md) |
| `pair_threshold` | number | 0 | local methods: pairs of orbitals with less energy than this (hartree) are treated by MP2 | [reference](../user-guide.md#8-correlated-methods-mp2-mp3-mp4-ccsd-ccsdt) |
| `path_detour` | number | 1.5 | how far the further starting paths go astray, in bohr | [reference](../reaction-path.md) |
| `path_error` | number | 1e-3 | how sure the search has to be of the energy along the path, in hartree | [reference](../reaction-path.md) |
| `path_explore` | whole number | 1; 2 with `task = ts` or `explore` | number of starting paths. More: slower, less likely to miss a lower way | [8](08-reaction-paths.md) |
| `path_external` | text | none | command line of another program that gives energies and forces for the search | [13](13-force-field-and-outside-forces.md) |
| `path_files` | text | none | writes the results into files that begin with this name | [8](08-reaction-paths.md) |
| `path_images` | whole number | 11 | number of structures along the path | [reference](../reaction-path.md) |
| `path_max_evaluations` | whole number | 1500; 4000 with `task = ts`; 20000 with `task = explore` | the search stops after so many calculations | [reference](../reaction-path.md) |
| `path_max_minima` | whole number | 8; 40 with `task = ts`; 200 with `task = explore` | the search stops after so many minima | [reference](../reaction-path.md) |
| `path_optimize_ends` | `true` `false` | `true` | `false`: the two structures are minima already | [8](08-reaction-paths.md) |
| `path_points` | text | none | writes every computed structure with energy and forces into this file | [reference](../reaction-path.md) |
| `path_relax` | `true` `false` | `false` | every structure along the path is computed and optimised, instead of taken from the model | [reference](../reaction-path.md) |
| `path_rough` | `true` `false` | `true` | functionals: search on a coarse grid, then refine. `false`: all on the final grid | [reference](../reaction-path.md) |
| `path_saddles` | text | none | writes the transition states into this file | [reference](../reaction-path.md) |
| `path_seed` | whole number | 1 | another number gives other random starting paths | [reference](../reaction-path.md) |
| `path_start` | text | none | file with your own starting path, three or more structures | [reference](../reaction-path.md) |
| `path_workers` | whole number | 1 | structures computed at the same time. Good choice for small molecules: the number of cores | [8](08-reaction-paths.md) |
| `path_xyz` | text | none | writes the structures along the path into this file | [reference](../reaction-path.md) |
| `point_charges` | numbers | none | charges around the molecule, as `q,x,y,z;q,x,y,z` | [3](03-dft-and-hartree-fock.md) |
| `point_charges_file` | text | none | the same from a file, one charge per line | [3](03-dft-and-hartree-fock.md) |
| `post` | text | none | correlated methods, separated by commas: `mp2`, `ccsd`, `"ccsd(t)"`, `df-mp2` and more | [10](10-correlated-methods.md) |
| `radial_points` | whole number | from `grid` | grid: points from the nucleus outwards | [reference](../user-guide.md#3-options) |
| `reference` | `rhf` `uhf` `rohf` | `rhf` | `rhf`: all electrons paired. `uhf`: unpaired electrons. `rohf` is experimental | [4](04-radicals-and-metals.md) |
| `relativity` | `none` `x2c` | `none` | `x2c`: relativistic effects without a core potential, needs an all-electron basis | [3](03-dft-and-hartree-fock.md) |
| `rescues` | whole number | 0 | starts an SCF again that got lost, at most so many times | [4](04-radicals-and-metals.md) |
| `ri_mixed_precision` | `true` `false` | `false` | density fitting: first steps in single precision. Faster with hybrids, same result | [reference](../user-guide.md#5-density-fitting) |
| `ri_occ_k_from` | whole number | never | density fitting: a faster exchange from this many basis functions on | [reference](../user-guide.md#5-density-fitting) |
| `ri_rsh_one_tensor` | `true` `false` | `false` | density fitting of range-separated hybrids with half the memory, less exact for small ions | [reference](../user-guide.md#5-density-fitting) |
| `ri_single_precision` | `true` `false` | `false` | density fitting: half the memory, an error of about 1e-6 hartree | [reference](../user-guide.md#5-density-fitting) |
| `saddle_along` | text | none | the bonds, angles or dihedrals that change, as `2,7/3,7` | [9](09-transition-states.md) |
| `saddle_from` | `guess` `minimum` | `guess` | whether `xyz` is a guess of the transition state or a minimum | [9](09-transition-states.md) |
| `scan_atoms` | numbers | needed | 2, 3 or 4 atoms: the bond, angle or dihedral to change | [7](07-scans.md) |
| `scan_back` | `true` `false` | `false` | also scans backwards and keeps the lower energies | [7](07-scans.md) |
| `scan_from` | number | needed | first value, in angstrom or degrees | [7](07-scans.md) |
| `scan_points` | whole number | 11 | number of structures, both ends included | [7](07-scans.md) |
| `scan_relax` | `true` `false` | `true` | `false`: the other atoms stay where they are | [7](07-scans.md) |
| `scan_saddle` | `true` `false` | `false` | goes on from the highest point to the transition state | [7](07-scans.md) |
| `scan_to` | number | needed | last value | [7](07-scans.md) |
| `scan_xyz` | text | none | writes the structures into this file | [7](07-scans.md) |
| `scratch_dir` | text | working folder | folder for temporary files, best on a fast local disk | [reference](../user-guide.md#13-command-line-driver) |
| `second_order` | `off` `auto` `on` | `auto` | slower and safer SCF steps: when needed (`auto`), from the start (`on`), never (`off`) | [4](04-radicals-and-metals.md) |
| `solvent_eps` | number | from `solvent_name` | solvent by its dielectric constant | [3](03-dft-and-hartree-fock.md) |
| `solvent_model` | `cpcm` `iefpcm` `cosmo` | `cpcm` | variant of the solvent model | [reference](../pcm.md) |
| `solvent_name` | text | none | solvent by its name, such as `water` | [3](03-dft-and-hartree-fock.md) |
| `solvent_points` | whole number | 302 | grid points on the sphere of every atom | [reference](../pcm.md) |
| `solvent_probe_radius` | number | 0 | makes every sphere larger by this, in angstrom | [reference](../pcm.md) |
| `solvent_radii_scale` | number | 1.2 | factor on the radii of the atoms | [reference](../pcm.md) |
| `soscf` | `true` `false` | `false` | other SCF steps near the end | [reference](../user-guide.md#3-options) |
| `spill_write_seconds` | number | 0 | longest time for writing integrals to the disk, in seconds. 0: no limit | [reference](../user-guide.md#3-options) |
| `stability_check` | `true` `false` | `false` | tests whether the SCF found a real minimum, and goes on downhill if not | [4](04-radicals-and-metals.md) |
| `symmetry` | `off` `auto` | `off` | `auto` uses the symmetry of the molecule to save time. It moves the atoms slightly | [reference](../symmetry.md) |
| `symmetry_tolerance` | number | 1e-3 | how exact the symmetry has to be, in bohr | [reference](../symmetry.md) |
| `task` | `energy` `opt` `freq` `opt+freq` `path` `path+freq` `scan` `saddle` `saddle+freq` `ts` `ts+freq` `explore` | `energy` | what to do with the structure | [tasks](i-want-to.md) |
| `td` | `none` `tda` `rpa` | `none` | excited states: `tda`, or `rpa` for full TDDFT | [12](12-excited-states.md) |
| `td_density` | `none` `unrelaxed` `relaxed` `both` | `none` | change of dipole and charges on excitation | [12](12-excited-states.md) |
| `td_residual` | number | 1e-6 | excited states: how exactly the equations are solved | [reference](../user-guide.md#13-command-line-driver) |
| `td_roots` | whole number | 5 | number of excited states | [12](12-excited-states.md) |
| `td_solver` | `auto` `dense` `davidson` | `auto` | excited states: how the equations are solved | [reference](../user-guide.md#13-command-line-driver) |
| `td_spin` | `singlet` `triplet` | `singlet` | `triplet`: excited triplet states of a closed-shell molecule | [12](12-excited-states.md) |
| `threads` | whole number | all cores | number of processor cores | [1](01-getting-started.md) |
| `triples_invariant` | `true` `false` | `true` | density of CCSD(T): `false` takes an older formula | [reference](../user-guide.md#8-correlated-methods-mp2-mp3-mp4-ccsd-ccsdt) |
| `ts_directions` | whole number | 16 | so many pairs of atoms are pushed together | [9](09-transition-states.md) |
| `ts_max_barrier` | number | 60 | higher barriers are not looked for, in kcal/mol | [9](09-transition-states.md) |
| `ts_trivial` | `true` `false` | `false` | also lists rotations of CH3 and the like | [9](09-transition-states.md) |
| `units` | `angstrom` `bohr` | `angstrom` | unit of the structure file | [reference](../user-guide.md#13-command-line-driver) |
| `verbosity` | whole number | 0 | 1 shows every step on the screen, 2 also the times. Use it together with `out` | [1](01-getting-started.md) |
| `xc_coarse_level` | whole number | off | functionals: begin the SCF on this coarser grid | [reference](../user-guide.md#3-options) |
| `xc_grid_final` | number | off | when to take the final grid | [reference](../user-guide.md#3-options) |
| `xc_grid_switch` | number | 1e-3 | when to leave the coarser grid | [reference](../user-guide.md#3-options) |
| `xyz` | text | needed | the structure file | [1](01-getting-started.md) |
| `xyz_end` | text | needed for `path` | the structure at the other end of a reaction path, its atoms in the same order | [8](08-reaction-paths.md) |

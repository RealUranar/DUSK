# DUSK user guide

A walk through the C++ API with examples. Every header in `include/dusk/` documents its functions in full; this
guide shows how they fit together. Units are atomic units throughout (bohr, hartree) unless a function says
otherwise. `examples/tour.cpp` contains the main examples of this page as one program that compiles and runs
(`examples/tour_more.cpp` the rest of the C++ snippets, `examples/c_tour.c` the C one):

```bash
build/release/tour tests/ref/geom/water.xyz     # build/tour if you built by hand
build/release/tour_more tests/ref/geom/water.xyz tests/ref/geom/hi.xyz
build/release/c_tour
```

Conventions (basis-function order, spin storage, every option in detail) are in [conventions.md](conventions.md).

### Getting DUSK and BITE (issue #36)

BITE, the integral library under DUSK, is a git submodule (`extern/bite-src`) pinned to the BITE commit this DUSK
commit was tested with, and DUSK's configure builds it: `git clone --recursive`, then one configure and one build
([building.md](building.md)). `git -C extern/bite-src log -1` names the BITE in use. A prebuilt BITE still works
with `-DDUSK_BITE_PREFIX=<install>`, and a parent project that adds BITE itself before DUSK (NoSpherA2) keeps its
own; the API of this guide is the same in all three cases.

## 1. Molecule and basis

```cpp
#include <dusk/scf.hpp>

dusk::Molecule mol = dusk::read_xyz("water.xyz");               // XYZ in angstrom, stored in bohr
dusk::Molecule ion = dusk::read_xyz("water.xyz", /*charge=*/1, /*multiplicity=*/2);
bite::Basis basis  = dusk::load_basis(mol, "def2-svp");          // name or path to a Gaussian94 file
```

A `Molecule` can also be filled directly: `atoms` (each `bite::Atom` has `Z` and a position in bohr), `charge`,
`multiplicity`.

Bundled basis sets (`data/basis/`, Gaussian94 format, spherical functions): `sto-3g`, `def2-svp`, `def2-svpd`,
`def2-tzvp`, `def2-qzvpp`, `cc-pvdz`, `cc-pvtz`, `cc-pvqz`, `cc-pv6z`; auxiliary sets `def2-universal-jkfit`, `def2-svp-rifit`,
`def2-tzvp-rifit`, `cc-pv6z-rifit`. The def2 files contain the def2 ECPs of Rb-Rn. Any other Gaussian94 file
(from the Basis Set Exchange, for example) is loaded by its path. `dusk::set_basis_directory(dir)` or the
environment variable `DUSK_BASIS_DIR` changes where names are looked up.

A program with its own basis library and input format fills a `dusk::Input` (shells as exponents and
coefficients, atoms, options) and calls `dusk::make_scf(input)`; see `include/dusk/input.hpp`.

## 2. Running an SCF

```cpp
dusk::SCF scf(mol, basis);           // RHF with default options
dusk::Result r = scf.run();

r.converged;                         // bool
r.energy;                            // total energy, hartree
r.components;                        // "nuclear", "one_electron", "coulomb", "exchange", "xc", "perturbation"
r.wfn.C[0], r.wfn.eps[0];            // MO coefficients (nbf x nmo, MOs in columns), orbital energies
r.wfn.total_density();               // AO density, alpha + beta
```

Matrices are `dusk::Matrix`: row-major, `m(i, j)`, `m.data()`, `m.rows`, `m.cols`. Spin index 0 is alpha and 1 is
beta. A restricted wavefunction stores only index 0, and `D[0]` is the **alpha** density (half of the total):
use `total_density()` when you want the total.

`run()` can be called again: it restarts from the previous orbitals and reuses integrals and grids unless an
option they depend on changed.

**Threads with a pthreads OpenBLAS** (not MKL). OpenBLAS's own thread pool and the OpenMP threads of DUSK compete for
the cpus between DUSK's parallel regions (alanine PBE RI 3x, CCSD(T) 20x slower on 16 threads, docs/performance.md).
DUSK's own programs and tests therefore run OpenBLAS's parallel jobs on OpenMP threads. This hook is process-wide and
permanent, so a program that links DUSK gets it only when it asks: call `dusk::blas::openblas_on_openmp()` (header
`core/blas.hpp`) once, or set `DUSK_OPENBLAS_OPENMP=1`. `DUSK_OPENBLAS_POOL=1` keeps OpenBLAS's own pool everywhere.
Without the hook, `OMP_WAIT_POLICY=passive` in the environment removes most of the competition.

## 3. Options

```cpp
dusk::Options opt;
opt.method = "b3lyp";                                   // "hf" (default) or a functional
opt.reference = dusk::Reference::Unrestricted;          // Restricted (default) or Unrestricted
opt.convergence = dusk::Convergence::tight();           // or sloppy(), or set the five thresholds
opt.max_iterations = 200;
opt.threads = 8;                                        // 0 = OpenMP default
opt.verbosity = 0;                                      // 0 silent, 1 one line per iteration, 2 timings
dusk::SCF scf(mol, basis, opt);
```

Frequently used fields:

| Field | Default | What it does |
|---|---|---|
| `method` | `"hf"` | Hartree-Fock or a functional (section 4) |
| `reference` | `Restricted` | `Unrestricted` for UHF/UKS. `RestrictedOpen` is experimental, do not use it |
| `jk` | `Auto` | `Direct`, `Stored` (integrals in memory), `RI` (density fitting), `COSX` (semi-numerical K, section 5), `Auto` picks |
| `cosx_grid_level`, `cosx_overlap_fit`, `cosx_grid_schedule` | 1, true, true | `jk = COSX`: grid level of K (1..5), the overlap fit, coarse grid first; gradients, opt and FD frequencies need the fit off and should use level 2 or higher (docs/cosx.md "Gradient", "Frequencies"); COSX frequencies are slower than exact-K FD and the analytic Hessian (alanine 4x / 30x): recommended is the analytic Hessian without COSX; `jk` is never set to COSX for `task=freq` unless asked |
| `guess` | `SAD` | `Core`, `SAD`, `SmallBasis` (a `guess_basis` calculation projected up), `Read` |
| `convergence` | energy 1e-7, commutator 1e-6, ... | all five criteria must hold |
| `second_order` | `Auto` | without perturbation terms: quasi-Newton steps from a model Hessian (one Fock build each) for the end of the run and when DIIS stalls or is lost, the trust-region second-order solver if they give up; with perturbations that solver when DIIS stalls; `On`, `Off` (DIIS alone) |
| `hessian_df` | false | NoSpherA2's `hessian_df_basis`: exact Fock builds, density fitting (auxiliary basis from `SCF::set_hessian_aux_basis`) only in the second-order solver's Hessian products; dropped when the fitting tensor does not fit `memory_mb` |
| `hessian_threshold` | 0 | screening threshold of those products where they are integral-direct (0 = `integral_threshold`); 100 x `integral_threshold` leaves the converged energy alone |
| `damping`, `level_shift` | 0 | for difficult cases |
| `stability_check` | false | lowest orbital-Hessian eigenvalue after convergence; follows saddle points downhill; a UHF singlet that converged to the restricted solution without it prints a note at verbosity 1 |
| `broken_symmetry` | 0 | degrees of HOMO-LUMO mixing in the UHF guess, to reach broken-symmetry solutions |
| `grid_level` | 3 | DFT grid, 1 (coarse) .. 5 (reference) |
| `grid_radial_points` | 0 | radial points per atom instead of the level's count (0 = from the level); SCAN wants 300 to 400 where level 5 has 150 |
| `grid_pruning` | `On` | angular pruning of levels 1-4 (level 5 is never pruned): `On` the pruned grid, `Core` finer rules in the two regions nearest each nucleus, `Off` the level's largest rule on every shell ("Angular pruning and frequencies" below); `Light` about half the points at levels 1-3, COSX grids included ("Light grids" below; C++ and `dusk_cli` only) |
| `nl_grid_level` | 0 | grid of the VV10 double integral (section 4): 0 = two levels below `grid_level`, or 1..5 |
| `linear_dependence` | 1e-7 | overlap eigenvalues below it are projected out (`nmo < nbf`). If the smallest kept one is below 1e-4 the density-change criteria are judged in the orthonormal basis; below 1e-6 (`Result::near_linear_dependence`, `smallest_overlap_eigenvalue`) a warning is printed at `verbosity` >= 1 as well (subsection below) |
| `memory_mb` | 8000 | one budget for the SCF stage: J/K builders (stored integrals, RI tensor), XC grid cache, SCF matrices ("Memory of the SCF" below); post-HF methods have their own rules (section 8) |
| `spill_write_seconds` | 0 (no limit) | stored integrals that do not fit `memory_mb` are written to a file in `scratch_dir`; if writing would take longer than this, the file is given up and the integrals are computed in every iteration. For computers with a slow disk |
| `ri_single_precision` | false | RI tensor in single precision: half the memory, energy error about 1e-6 Eh (also switched on by the environment variable `DUSK_RI_SINGLE`) |
| `ri_mixed_precision` | false | opt-in: RI-K (B in core) in single precision in the early DIIS iterations (previous commutator above max(3e-5, 30 x `convergence.commutator`), and the first iteration without start orbitals); also K of the Hessian products of second-order steps and of the stability analysis (`jk = RI` or `hessian_df`), which do not enter the converged result; later iterations, the energy, the orbital gradient, the convergence test, response properties and nuclear gradients are double precision. Whole SCF 3-12 % faster on sucrose/gly15 def2-SVP; the single-precision Fock matrices leave the DIIS subspace once a double-precision iteration lowers the commutator by less than a fifth; the energies of those iterations carry errors up to ~3e-5 Eh (`IterationInfo::low_precision`, ` sp` in the iteration printout). Iteration counts against off on 13 hard cases (tight): equal or fewer except stretched N2 RHF (11 vs 9) and FeCl4- UHF B3LYP (15 vs 14), hence still off by default |
| `guess_rank_cut` | 1e-4 | `jk = RI`: K of the guess Fock matrix and of the first step length in single precision, the guess density cut to its eigenvalues above this fraction of the largest; only the start orbitals see it; 0: exact |
| `ri_occ_k_from` | 0 (never) | `jk = RI`, B in core, from this many basis functions on: K of the DIIS iterations from its action on the occupied orbitals alone (occ-RI-K), a full K once at the end for the virtual orbitals; about 500 is a sensible value; only the guess where the run ends with quasi-Newton steps (`second_order = Auto` without perturbations), which need the virtual orbitals. In long molecules the screened K (below, "RI-K of long molecules") is used instead where it is the cheaper one |
| `ri_rsh_one_tensor` | false | `jk = RI`, range-separated hybrids with exchange at short and long range (CAM-B3LYP, wB97X, wB97M-V; not HSE06, LC functionals): J and all exchange from one fitted tensor instead of two: half the K work and memory, and the options above act on all exchange. For molecules from 14 atoms on the energy moves by 1e-6 to 4e-5 Eh, within the size of the fitting error. Not for halides, hydrides or H2, also as counter-ions: up to 8e-4 Eh (Br-) and 1.3e-3 Eh (H-); gradient yes, analytic Hessian no |
| `xc_coarse_level`, `xc_grid_switch`, `xc_grid_final` | 0 (off), 1e-3, 0 | Kohn-Sham, cold start: Vxc from the DFT grid of this lower level until the commutator falls below `xc_grid_switch`, then from `grid_level`. `xc_grid_final` > 0: between the two commutators the coarse Vxc plus the difference of the two grids at the density of the switch, `grid_level` below it (with commutator thresholds of 1e-6 and looser once, then again as a difference; 1e-5 with level 1 is what was measured). The converged energy is that of `grid_level`. Hessian products of the second-order solver use the coarse kernel above a commutator of 1e-3 |
| `solvent` | off | implicit solvent (C-PCM, IEF-PCM, COSMO as pyscf's `solvent.PCM`): `solvent.name = "water"` or `solvent.eps`; section 7 and docs/pcm.md |
| `relativity`, `light_speed` | `None`, 137.03599967994 | `X2C`: scalar-relativistic sfX2C-1e one-electron Hamiltonian for all-electron bases (section 6) |

Solver and convergence options that NoSpherA2 sets (details and the NoSpherA2 keyword mapping: [conventions.md](conventions.md), "Options and what each value does"):

| Field | Default | What it does |
|---|---|---|
| `convergence.density_rms`, `convergence.density_max` | 1e-6, 1e-5 | the two density-change criteria (with `energy`, `commutator`, `gradient` the five that must all hold; presets `sloppy()`, `tight()`, `nosphera2()`) |
| `gradient_norm`, `commutator_ao` | false | NoSpherA2's measures of the orbital gradient and of the commutator (AO basis) instead of DUSK's |
| `second_order_start` | 0 (off) | commutator below which `second_order = Auto` also hands over to the trust-region solver, not only when DIIS is stuck (NoSpherA2 without SOSCF: 3.3e-3) |
| `warm_start_second_order` | true | under `Auto` a run that starts from orbitals (`SCF::set_guess`, a previous run) goes straight to the second-order solver, back to DIIS if the commutator does not halve in 10 iterations (test_interface; costs more J/K builds than DIIS for some scans) |
| `warm_start_eigenvalue_check` | false | also do the lowest-eigenvalue (saddle) check of `Result::lowest_hessian_eigenvalue` for a warm-started second-order run |
| `trah_refine_steps` | 10 | conjugate-gradient steps refining the second-order preconditioner without J/K builds; 0 = diagonal only; NoSpherA2's XCW fits use 2 (34-42 % less time than 10, same J/K builds; docs/CHANGES.md) |
| `check_hessian` | false | finite-difference check of the Hessian-vector product at the first second-order step, into `Result::hessian_check` (three Fock builds) |
| `full_rebuild_drop`, `full_rebuild_every` | 0 (off), 8 | with `incremental_fock`: a full J/K rebuild every N iterations, or once the commutator has fallen by this factor since the last one (NoSpherA2: 10) |

For SCAN, set `grid_radial_points` to 300 to 400: level 5's 150 radial points leave 2.3e-5 Eh on water, 400 points are within
1e-8 Eh of pyscf's converged grid (r2SCAN and the GGAs do not need it).

#### Named grids

`dusk::set_grids(opt, "DuskGrid2")`, `dusk_cli grids=DuskGrid2`: the DFT grid, its pruning and the COSX grid in one word, as ORCA's DefGrid
(other grids, so other numbers). Keys given besides it (`grid`, `grid_pruning`, `cosx_grid`, `radial_points`) go on from there. Without a name everything is as
before, which is `DuskGridClassic`. Energies of different names do not compare.

| | for | DFT grid | COSX grid | error HF / B3LYP / PBE, mEh | time B3LYP / PBE |
| --- | --- | --- | --- | --- | --- |
| `DuskGrid1` | rough work, first steps | 1, light | 1, light | 0.05 (0.7) / 0.07 (0.5) / 0.08 (0.8) | 96 / 40 s |
| `DuskGrid2` | everything | 3, light | 1, light | 0.05 (0.7) / 0.04 (0.2) / 0.04 (0.3) | 107 / 42 s |
| `DuskGrid3` | final energies, HF and hybrids | 4 | 3, light | 0.04 (0.1) / 0.04 (0.2) / 0.03 (0.3) | 230 / 50 s |
| `DuskGridClassic` | repeating older energies | 3 | 1 | 0.11 (2.2) / 0.05 (0.4) / 0.04 (0.3) | 129 / 47 s |

Error: total energy against ORCA 7 without density fitting, COSX and with DefGrid3, 64 molecules from H to Bi, def2-TZVP, median (largest). Density
fitting is part of it: for PBE nothing else is left from `DuskGrid2` on. Time: 198 atoms, def2-SVP, 8 threads, mean of 3 runs. At that size
`DuskGrid1` is off by 0.8 to 1.1 mEh from `DuskGrid3`, `DuskGrid2` by 0.1. Gradients with COSX need `cosx_grid` 2 or more (docs/cosx.md).

#### Angular pruning and frequencies (2026-12-20)

Levels 1-4 prune the Lebedev rules by distance from each nucleus: the two regions nearest it (below 0.5 Bragg radii,
0.4 from Na on) have 50 / 110 points on every level, the third region the rule of the level below, the fourth the level's
largest rule, the outermost the level below again (docs/conventions.md, "Grid"); level 5 is not pruned. `grid_pruning`
(`Options`, C `dusk_options.grid_pruning`, CLI `grid_pruning=`) chooses `On` (the default: the grid and every energy of
before, bit for bit), `Core` (the two inner regions get the third region's rule) or `Off` (the level's largest rule on
every shell). Energies hardly move (water PBE/def2-SVP, level 3: Core +4e-13 Eh, Off -1.0e-8 Eh); water points on
levels 2 / 3 / 4: On 16704 / 32054 / 67372, Core 19404 / 42458 / 95672, Off 28396 / 57682 / 122616.

Since 2 January 2027 the grid moves with the atoms in the analytic Hessian as well, and the gaps of this section are gone (below 0.1 cm^-1).
They remain with `grid_response = false`, for which the following was measured.

It matters for an analytic Hessian that holds the grid fixed (`hessian_analytic`, `freq_method=analytic`, both with `grid_response=false`), against
finite differences of gradients with grid response (`hessian_fd`, `freq_method=fd`). Largest |nu_analytic - nu_fd|,
cm^-1, def2-SVP, `dusk_cli task=freq` (water and CH2 at the geometries of V9, `$D/logs/w2`; alanine at its own PBE /
TPSS minimum, optimised on grid 5; wB97X with def2-universal-jkfit), levels 2 / 3 / 4 / 5 (level 5 has no pruning):

| system | On | Core | Off |
|---|---|---|---|
| CH2 triplet TPSS | 10.6 / 14.5 / 10.4 / 0.15 | 2.4 / 2.7 / 1.6 | 1.8 / 3.2 / 2.4 |
| CH2 triplet PBE | 0.42 / 0.07 / 0.04 / 0.00 | | 0.26 / 0.07 / 0.04 |
| CH2 triplet wB97X | 0.87 / 1.23 / 0.17 / 0.00 | 1.09 / 0.98 / 0.20 | 1.28 / 0.76 / 0.11 |
| water TPSS | 1.98 / 0.27 / 0.17 / 0.01 | 2.06 / 0.30 / 0.12 | 1.85 / 0.31 / 0.12 |
| water PBE | 0.91 / 0.20 / 0.10 / 0.00 | | 0.79 / 0.20 / 0.10 |
| water wB97X | 0.63 / 0.75 / 0.50 / 0.01 | 0.55 / 0.43 / 0.01 | 0.46 / 0.40 / 0.02 |
| alanine PBE | 7.1 / 16.5 / 0.66 / 0.01 | 7.1 / 16.5 / 0.66 | 7.4 / 16.2 / 0.65 |
| alanine TPSS | 44.8 / 12.0 / 2.1 / (level 5 `fd` not run) | 44.0 / 11.2 / 3.2 | 44.1 / 11.7 / 3.1 |

Cost, alanine/def2-SVP, analytic Hessian seconds on 16 threads (each method on one node; the SCF takes 0.6-6 s more):

| | level 2 | level 3 | level 4 | level 5 |
|---|---|---|---|---|
| PBE On / Core / Off | 10.8 / 12.9 / 15.7 | 17.4 / 18.2 / 21.8 | 25.6 / 33.0 / 42.8 | 253 |
| TPSS On / Core / Off | 41.5 / 49.0 / 70.6 | 62.7 / 90.0 / 121.1 | 90.8 / 145.8 / 158.9 | 857 |

So the near-nucleus pruning is what an open-shell meta-GGA's analytic frequencies feel (CH2 triplet TPSS: 4-6x smaller
gap with `Core` or `Off`), but not the gaps of a closed-shell molecule such as alanine, which come from the rest of the
grid and fall with the level (PBE 0.66 cm^-1 at level 4, 0.01 at level 5; TPSS 2.1 at level 4 with `On`, 3.2 with `Core`). Hessian and frequency runs therefore keep
`On`; `Core` / `Off` cost 1.05-1.6x / 1.25-1.9x the Hessian time. For analytic frequencies on a fixed grid use grid 5 (every gap
measured there <= 0.15 cm^-1) or, for GGAs, grid 4; for an open-shell meta-GGA below grid 5 add `grid_pruning=core`. `freq_method=fd`
has no such gap (it differentiates the moving grid). Tests "dft: grid_pruning: ...", "hessian: grid_pruning Core and
Off shrink the analytic / finite-difference frequency gap of the pruned grid (CH2 triplet TPSS, grid 3)" (at pyscf's
minimum: 6.6 / 3.9 / 2.9 cm^-1 On / Core / Off), "cli: grid_pruning=on|off|core ...", "capi: grid_pruning reaches
Options and dusk_frequencies".

Example (C++: `opt.grid_pruning = dusk::GridPruning::Core;`, C: `o.grid_pruning = DUSK_GRID_PRUNING_CORE`), water PBE/def2-SVP,
level 3, run with `dusk_cli` (the default and `Core` agree to 1e-10 Eh, `Off` is 1.0e-8 Eh lower):

```bash
dusk_cli xyz=tests/ref/geom/water.xyz basis=def2-svp method=pbe grid=3                    # scf.energy -76.27203419340
dusk_cli xyz=tests/ref/geom/water.xyz basis=def2-svp method=pbe grid=3 grid_pruning=core  # scf.energy -76.27203419340
dusk_cli xyz=tests/ref/geom/water.xyz basis=def2-svp method=pbe grid=3 grid_pruning=off   # scf.energy -76.27203420341
```

#### Light grids (2027-01-01)

`grid_pruning = Light` (`dusk_cli grid_pruning=light`) is another grid of about the same quality at levels 1 to 3 with about half the points, for
XC and for COSX. At the default levels the error of the XC energy is about that of `On` (1e-6 Eh per atom), the error of COSX
1.3 to 4.7 times smaller, and a whole SCF takes 13 to 29 % less time (PBE of 200 atoms 9 to 11 %). Energies differ from those of `On` by about the error of
either (HF with COSX: 5e-5 to 6e-4 Eh for 40 to 200 atoms, PBE 6e-6 to 7e-5), so do not mix the two in an energy difference. Not
measured with all-electron basis sets below the fourth row, and not meant for `grid_level` 1. Tables: docs/performance-xc.md, "Light grids".

#### Grid levels and heavy elements (2026-12-04)

The radial count of a grid level depends on the row of the atom: H-He, Li-Ne, Na-Ar, K-Kr, Rb-Xe, Cs-Rn, Fr-Og
(`src/dft/grid.cpp`, `make_grid`; Fr-Og 110 / 130 / 150 / 170 / 250 on levels 1 to 5, see "Elements beyond Rn" below). Rb-Xe and Cs-Rn have more radial points on levels 1 to 4 than the rows above them
(Rb-Xe 70 / 90 / 110 / 130, Cs-Rn 90 / 110 / 130 / 150; level 5 has 200 from Na on), so that their radial error per atom
is no larger than a light atom's on the same level; before, Hg was 1e-3 Eh off on level 1 and 4e-6 on level 3. With an
ECP the same counts apply (by Z). Points whose weight is below 1e-15 / Z^3 are dropped from Na on (H-Ne: 1e-15). Grids
of H-Kr are unchanged by the radial part; the cutoff change moves Na-Ar results by up to 6e-8 Eh on level 5 and 1e-9 on level 4.
Not changed: the angular orders. Compact molecules with Na-Ar or heavier atoms (CCl4, [PdCl4]2-) keep 1e-5 Eh of
angular error on levels 3 and 4; use level 5 for reference values. Measurements: [crosscheck.md](crosscheck.md),
"Grid for heavy elements, rows 5 and 6".

#### Elements beyond Rn (2026-12-18)

DFT grids and the SAD guess cover Z = 1-118. Fr-Og have their own radial counts (110 / 130 / 150 / 170 / 250 on levels 1
to 5, measured on Ra and No: docs/crosscheck.md, "Grid beyond Rn") and pyscf's Bragg radii. The SAD guess uses the
Madelung order with the ground configurations of Ac, Th, Pa, U, Np, Cm and Lr (6d or 7p instead of 5f); an atom whose
basis has 150 or more functions runs its atomic SCF with all threads. DUSK ships no basis set or ECP beyond Rn: give a
Gaussian94 file (`load_basis(mol, "/path/file.gbs")`, ECP blocks in the same file for `load_ecp`). All-electron actinides
need a relativistic Hamiltonian for chemistry; without one, use an ECP basis. Checked against pyscf on the same grid:
Ra and ThH4 with the CRENBL ECP (test "dft: grid and SAD for Z = 87-103, against pyscf") and all-electron Ra in
dyall-v2z, non-relativistic (slow test).

#### Threads and small molecules (issue #30)

Nothing to set. The SAD guess solves the atoms of different kinds (element, shells, ECP) at the same time, one thread
each, with their integrals stored in memory. Those integrals come on top of the molecule's J/K builder: together the
atoms may use 1/16 of `memory_mb`, split evenly among them, and an atom whose integrals do not fit its share runs
integral-direct (silently, same density). The atomic densities agree with the integral-direct ones to round-off, so converged
energies move by less than 1e-10 Eh (4e-11 on sucrose, the convergence threshold's scale). A DFT run keeps the XC
block buffers of one accumulation chunk (about 64 MB) between iterations instead of allocating them each time; they come
out of the XC share of `memory_mb` (below), but are kept even when that share is smaller. What to expect from more threads on a molecule of 10 to 30 atoms: the RI-J step reads
the whole three-index tensor twice per iteration and is limited by memory bandwidth, not by cores; the Fock-matrix
diagonalisation runs on one thread below 1000 basis functions (threaded LAPACK was slower there, measured again for this
change); the remaining time is spread over many short steps. Measurements and the thread counts at which each case stops
gaining: [performance.md](performance.md), "Small-molecule fixed costs and thread scaling".

#### Memory of the SCF (`memory_mb`, 2026-12-19)

**The rules in short.**
(a) `memory_mb` is a budget for the SCF's J/K builders, XC cache and matrices; it is planned, not enforced: the peak resident
memory is about `memory_mb` + what the XC object's work and buffers exceed their share (the `verbosity` 2 line) + 0.1 GB + 20 MB
a thread (the documented overhead rule; every run of the tables below meets it). Host builders, the SAD guess and
MKL's allocator cache are outside the plan. COSX is counted only where it takes memory that is left over: the potentials of its
coarse grid (docs/cosx.md).
(b) Post-HF methods (MP2, closed-shell CCSD and (T), UHF CC) plan within `memory_mb` by spilling to `scratch_dir` and by batching
(section 8; local and DF correlation are not yet bounded) and do not refuse for memory, except as in (c)
and when integrals that need more than twice `memory_mb` find no room in `scratch_dir` either: the run stops before computing
them and the message names the disk space and the memory that would do.
(c) The relaxed coupled-cluster density (`relaxed_density`) is the exception, refused only when its estimated
need exceeds twice `memory_mb` (the message names the `memory_mb` that suffices); between one and two times it runs and may overrun
`memory_mb` (section 8; before 2026-12-19 it was refused above once `memory_mb`). Since 2026-12-20 relaxed CCSD on an RHF
reference runs the closed-shell equations, whose estimate counts only what cannot go to disk (with `spill = Never`: everything, AB4) (benzene def2-SVP 1597
MB instead of 43.5 GB; peak within max(estimate, `memory_mb`) + 0.38 GB, section 8), relaxed CCSD(T) too since AA4
(benzene 2729 MB instead of 72 GB); UHF runs on the spin blocks with its own estimate since AE1 (allyl def2-SVP CCSD
2172 MB instead of 7587, CCSD(T) 3525 instead of 8767).
(d) With MKL (config A) set `MKL_DISABLE_FAST_MM=1` where `memory_mb` is tight; DUSK does not set it itself.
(e) Analytic Hessians batch their coupled-perturbed products to fit `memory_mb` beside the SCF object (section 12).

`memory_mb` is one budget for what the SCF keeps between iterations (`FockModel::MemoryPlan`, printed at
`verbosity` >= 2 as `memory_mb ...: J/K ... MB`):

1. J/K builders: together within 3/4 of `memory_mb`. The builder of J and K(1/r) is planned first, as before (RI: B in
   core when it fits, else integral-direct batches; stored integrals: in memory when they fit `memory_mb`, else on disk
   or integral-direct). A range-separated hybrid (wB97X, wB97X-V, ...) has a second builder for K(erfc(omega r)/r):
   with RI both tensors stay in core when they fit the 3/4 together (as for def2-SVP sucrose at the default), else each
   builder gets half of it and runs integral-direct RI (same fit, however many passes over B that takes; one line at
   verbosity 1 when B is computed more than twice per build). Before, each planned with 3/4 of its own (both in core up to 1.5 x `memory_mb`). Other builders:
   the second gets what the first leaves. An in-core RI builder keeps its temporary K block (up to 256 MB) within
   its share as long as that leaves the block 32 MB. `Options::hessian_df` builders get the 3/4 less
   what the others hold between builds (the chunk buffers of integral-direct builds are free by then); if the fitting
   tensor does not fit that, the products are exact (one line at verbosity 1).
   Integral-direct J/K (`jk` Direct, stored integrals over `memory_mb` with `spill` Never, spilled integrals once
   dropped): bite::build_jk's chunk buffers, at most 4 a thread of a two-density J and K build (128 nbf^2 threads
   bytes, within the 3/4; alanine def2-TZVP, 16 threads: 102 MB). Before 2026-12-19 the plan counted them as 0 while
   up to 3/4 of `memory_mb` of them could sit on top of the XC share.
   A run with a symmetry (`SCF::set_symmetry`) holds the RI tensor of the unique auxiliary shells instead (smaller) and
   makes the whole one only when something needs it; the plan reserves what the whole one would take. If both are needed
   and do not fit the 3/4 together (with a functional: always, the XC object has the rest), one is freed for the other and computed again at its next use (docs/symmetry.md).
2. RI-K's B C_occ of the second-order products (section 5) only when it fits the 3/4 next to both builders.
3. The SCF's own matrices (DIIS pairs, accumulated J/K/Vxc, orbitals; an estimate, 8 nbf^2 (nd (2 diis_size + 5) + 10) bytes).
4. The model Hessian of the quasi-Newton steps (`second_order` Auto, no perturbations), at most a quarter of `memory_mb`:
   a J tensor of 4 functions per atom (100 atoms def2-TZVP: 1.6 GB). Without room for it J comes, as K always does, from
   zero differential overlap, which needs no memory (about one iteration more).
5. The XC object everything that is left: first its work scratch (`work` in that line: the block scratch of the XC
   passes, which every thread keeps, and the response kernel at every grid point; alanine def2-TZVP PBE, 16 threads:
   78 MB), then the Vxc accumulation buffers, the incremental state and the AO cache (section 4,
   "Incremental XC potential"). This is the quarter it had before, less the SCF's matrices, whenever the J/K builders
   keep within their 3/4, and more when they need less (e.g. RI-J only, or a small B), so DFT iterations at the default `memory_mb` are
   as fast or faster.

Not counted (the fixed overhead on top of `memory_mb`): the program and libraries (about 0.1 GB resident), BLAS
workspaces, BITE's per-thread integral workspaces (1.3-2 MB a thread), the basis, the grids (32 bytes a point) and
their block lists, temporary matrices of one iteration, whatever of the XC object's work scratch, Vxc buffers (they
keep about 64-96 MB) and incremental state exceeds its share (all in the `memory_mb` line at `verbosity` 2), a host J/K
builder (`SCF::set_jk_builder`), COSX (its own quarter and eighth of `memory_mb`, section 5), and the SAD guess's atoms
(1/16, freed before the first XC pass). The largest of these is MKL's fast memory manager (config A), which keeps
freed BLAS buffers per thread: alanine def2-TZVP, 16 threads, `memory_mb` 300, peak RSS with `MKL_DISABLE_FAST_MM=1`
357 against 424 MB (PBE RI), 270 against 414 (B3LYP integral-direct), 468 against 706 (PBE, stored integrals on
disk), at the same wall time (one run each): set it where `memory_mb` is tight. `verbosity` 2 also prints the resident
memory at the end of `run()`. BITE request (BITE is not changed here): a way to bound or query its per-thread
workspaces (`bite::ExecOptions` has none), the integral workspaces above and `coulomb_4c_hessian`'s quartet scratch
(about 0.28 GB at 16 threads, docs/hessian-analytic.md), so that DUSK could count them.

NoSpherA2 (config A, MKL): DUSK does not set `MKL_DISABLE_FAST_MM` itself (a library must not change the
process's allocator, and MKL reads it only before its first call; `mkl_disable_fast_mm()` is the in-process
equivalent). The saving is 70-240 MB at 16 threads, small against NoSpherA2's usual `memory_mb` of several GB, so
nothing is needed there by default. A NoSpherA2 run on a memory-tight node (many parallel jobs, `memory_mb` under
1 GB) may export `MKL_DISABLE_FAST_MM=1` or call `mkl_disable_fast_mm()` before its first BLAS call (one run each:
same wall time).

Inventory (V5, 2026-12-19; gperftools heap profile at the peak, before the two counting changes above; alanine
def2-TZVP, 16 threads, `memory_mb` 300; MB):

| part | PBE RI | B3LYP direct | UKS B3LYP direct | PBE stored | HF RI | in the plan |
|---|---|---|---|---|---|---|
| J/K builder (RI B; chunk buffers; stream buffer; RI-K block) | 115 | 19 | 54 | 225 | 115 + 103 | yes (direct: now) |
| XC AO cache | 0 | 178 | 170 | 0 | - | yes |
| XC Vxc buffers | 48 | 47 | 94 | 48 | - | yes, floor |
| XC thread scratch | 98 | 90 | 90 | 88 | - | now (`work`) |
| XC response kernel | 12 | 12 | 25 | 12 | - | now (`work`) |
| MKL fast memory manager | 180 | 270 | 316 | 309 | 193 | no |
| BITE workspaces | 21 | 25 | 34 | 34 | 21 | no |
| heap in use / peak RSS without the profiler | 525 / 433 | 698 / 619 | 851 / 848 | 779 / 735 | 462 / 388 | |

Everything else was below 1 % of the peak. Second-order runs (`second_order` On) hold the same parts.
Peak RSS of the whole run (`dusk_cli`, MB, before -> after V5; alanine def2-TZVP, cation doublet for UKS, 16
threads, one run each; energies bit-identical in every cell):

| case | `memory_mb` 300 | 1000 | 4000 | 8000 (default) |
|---|---|---|---|---|
| PBE RI | 433 -> 419 | 918 -> 802 | 1134 -> 1131 | 1132 -> 1128 |
| PBE RI, `second_order` On | 417 -> 413 | 917 -> 787 | 1116 -> 1129 | 1119 -> 1123 |
| B3LYP integral-direct | 619 -> 432 | 1156 -> 1100 | 1163 -> 1127 | 1126 -> 1127 |
| UKS PBE RI | 528 -> 524 | 1003 -> 876 | 1226 -> 1225 | 1225 -> 1231 |
| UKS B3LYP integral-direct | 848 -> 598 | 1318 -> 1251 | 1300 -> 1295 | 1292 -> 1298 |
| PBE stored integrals (on disk at 300, 1000) | 735 -> 711 | 1031 -> 907 | 3531 -> 3517 | 3541 -> 3518 |

Plan for: peak <= `memory_mb` + what the XC object's work and buffers exceed its share (verbosity 2 line) + 0.1 GB +
20 MB a thread (MKL and BITE workspaces). Every run above and a thread scan (1, 4, 16 threads at 300) meets it; the
largest remainder was PBE stored at 300 (711 = 300 + 146 + 265 MB at 16 threads). Earlier measurements (S5, 8 threads;
sucrose def2-SVP PBE, B3LYP, wB97X-V RI and def2-TZVP r2SCAN RI, `memory_mb` 2000 to 8000) stayed below `memory_mb` +
0.5 GB. A smaller AO cache at small `memory_mb` costs time only there (B3LYP integral-direct at 300: 10.7 -> 11.0 s,
one paired run); at the default nothing changes (`ab.sh` n = 5: alanine-tzvp-pbe-ri 1.016 [0.947, 1.090],
alanine-hf-direct 1.011 [0.987, 1.035], alanine-pbe-direct 0.991 [0.969, 1.014]).
Gradients, TDDFT and post-HF methods add their own memory on top of the SCF's builders and XC cache.

#### Near-linear dependence and saddle points (2026-12-04)

Canonical orthogonalisation drops the overlap eigenvectors with eigenvalue below `linear_dependence` (default 1e-7,
pyscf's `remove_linear_dep_` and ORCA's `sthresh` do the same). When the smallest kept eigenvalue s is below 1e-4,
the two density-change criteria are judged on the orthonormal-basis density X^T S D S X instead of the AO density D:
the AO density carries rounding noise amplified by up to 1/s along the near-null directions, and with s = 1.5e-7 its
change stayed at 1e-4 (rms) and 1e-2 (max) after the energy and the commutator had converged, so such runs never
ended (at s = 1.4e-6 it still stalled at 8e-6 rms). Runs with s >= 1e-4 are judged as before (AO density). The
warning and `Result::near_linear_dependence` stay at s < 1e-6.

What is left: the energy and the commutator of a full Fock build carry rounding noise of the same origin. For the test
case (two H atoms 0.05 A apart with an s-g basis, s = 1.5e-7) DUSK's own energies scatter by about 5e-8 Eh between
starts and the commutator by 3e-7; DIIS, whose difference builds do not see it, converges to `Convergence::tight()`,
`second_order = On` (every build full) reaches the default criteria but not the tight commutator 1e-7 there. The
scatter is not the accuracy: pyscf with the same threshold differs by 1.1e-6 Eh at s = 1.5e-7 and 4.6e-7 Eh at
s = 1.4e-6 (and does not converge itself there), and agrees to 4e-12 Eh at s = 1.5e-5 (threshold 1e-5). For energies
better than about 1e-6 Eh in such a basis, raise `linear_dependence` to 1e-5; the energy moves with the number of
functions dropped (0.06 Eh for that case from 1e-7 to 1e-5, 7e-9 Eh for ethylene/def2-QZVPPD from 1e-7 to 1e-6). Diffuse sets of ordinary molecules (ethylene/def2-QZVPPD, benzene/aug-cc-pVTZ and def2-QZVPPD,
s = 2e-9 to 3e-7) agree with pyscf at the same threshold to 1e-10 Eh ([crosscheck.md](crosscheck.md)).

`stability_check` accepts the lowest eigenpair of the orbital Hessian at a residual of 1e-5 (was 1e-3): a looser
residual accepted the zero mode of a continuous symmetry (rotation about the bond of broken-symmetry singlet O2) and
missed a negative eigenvalue of -0.073 next to it, so a DIIS run ended on a saddle 2.1e-3 Eh above the minimum. The
analysis costs more response builds, at minima too (counted in the review: water 8 to 12, alanine 25 to 30, CH3 9 to
19; O2 13 to 16 instead of 7 to 12). Saddle points are still followed at most
twice per run; a third one is reported in `Result::lowest_hessian_eigenvalue` and a second `run()` of the same object
goes on from it (N2 at 2.2 A, `docs/conventions.md`).

### Options the second-order solver ignores

`level_shift`, `damping`, `diis_size`, `adiis`, `adiis_threshold`, `level_shift_off`, `damping_off`, `damping_eases` and
`rescues` act only in DIIS iterations. When the second-order solver (or SOSCF) took every step of a run
(`second_order = On` without a fall-back, or a warm start under `Auto` that stayed there), those of them set away from
their defaults are listed in `Result::ignored_options` and printed as a warning at `verbosity` >= 1. The energy is not
affected; a run that took no step at all (converged or stopped on its first iteration) reports nothing.

The full list with every value's effect: `include/dusk/options.hpp` and [conventions.md](conventions.md).

### What is supported (2026-12-19)

The short form of the matrix below (every cell there has a test or a named refusal). Y = analytic or direct, F = by finite
differences of analytic gradients (`hessian_fd`), - = refused with a message that names the reason, `x` = not meaningful.

| Method | Energy | Gradient, `optimize` | Hessian, frequencies, thermochemistry | TDDFT / CPKS | Post-HF (HF reference) |
|---|---|---|---|---|---|
| RHF, UHF | Y | Y | Y analytic (`freq_method = analytic`), F | Y | MP2, MPn, CCSD, CCSD(T), CI, local, DF |
| RKS, UKS: LDA, GGA, global hybrids | Y | Y | Y analytic, F | Y | x (KS reference refused) |
| range-separated hybrids (wB97X, CAM-B3LYP) | Y | Y | Y analytic with RI-JK or exact, F | Y | x |
| meta-GGA (tau) | Y | Y | F | Y | x |
| VV10 (wB97X-V, B97M-V, ...) | Y | Y | F | Y | x |
| laplacian meta-GGA | Y | Y | F | Y | x |
| double hybrid | Y | - | - | - | MP2 part: Y (`dusk::double_hybrid`) |
| RI-JK | Y | Y | Y analytic, F | Y | refused (exact reference needed) |
| COSX | Y | Y with `cosx_overlap_fit = false` and level >= 2 advised | F with `cosx_overlap_fit = false` (level >= 2 advised; analytic refused) | Y | refused |
| X2C | Y | Y (X2C term by differences) | F (analytic refused) | Y | MP2, CCSD |
| ECP | Y | Y | Y analytic, F | Y | MP2 (frozen core), others untested |
| PCM (C-PCM, IEF-PCM, COSMO) | Y | Y | F (analytic refused) | Y | MP2, CCSD without reaction-field relaxation |
| fields, point charges | Y | Y | point charges: Y analytic (held fixed), F; uniform field: F (analytic refused); library only | Y | MP2, CC |
| ROHF (experimental) | Y | - | - | - | MP2 (energy), CI |
| host J/K builder (`set_jk_builder`) | Y | - | - | Y | MP2, CCSD |

C interface: energies, gradient, `dusk_optimize`, `dusk_frequencies` (finite differences, or `method = DUSK_FREQ_ANALYTIC`: `hessian_analytic` of the last `dusk_run`, with `cphf_tolerance`, `cphf_max_iterations`, `cphf_batch`; fields appended 2026-12-20, older `struct_size` keeps finite differences), the options of the table
at the end of this section; TDDFT and post-HF are C++ and `dusk_cli` only. Planned or in review and not yet documented here: the analytic
meta-GGA Hessian, local CC memory.

### What combines with what (2026-12-19)

Built from the code at `claude/integration` 8c03544: every cell is either a test that runs the combination, a refusal
that is a `throw` in `src/` (file:line of that commit; lines move, the message text is the stable key), or marked
untested. No code was changed for this table. T1 (2026-12-19) then added the tests tagged E15, G13, M1, O5, O6, Q4, D7-D10, P9-P12, S9 (tests/test_combo.cpp, tools/gen_combo_refs.py, tests/ref/combo_*.inc) and removed a verbatim second copy of the table.

Legend: **Y** supported and a test runs it (tag -> key below); **R** refused with `std::invalid_argument`
(tag -> refusal below; "refusal untested" when no test checks the throw); **U** untested: no refusal in `src/`, so it
should work by construction, but no test proves it; **n/a** not meaningful. A KS reference (any method other than `hf`
and the double hybrids) refuses MP2, CC, local and DF correlation (R9), so the post-HF column concerns HF references only.

| Row \ Column | Energy | Gradient | Optimise | Freq (FD Hessian) | TDDFT / CPKS | Post-HF (MP2, CC, CI, local) | Second order / stability |
|---|---|---|---|---|---|---|---|
| RHF / RKS | Y E1 | Y G1 | Y O1 | Y Q1 (analytic tau meta-GGA: Y Q12; laplacian, semi-numerical: Y Q13) | Y D1 | Y P1 | Y S1 |
| UHF / UKS | Y E2 | Y G2 | Y O2 | Y Q2 (analytic: Y Q5; tau meta-GGA: Y Q12; laplacian, semi-numerical: Y Q13) | Y D2 | Y P2 | Y S2 |
| ROHF (`RestrictedOpen`, experimental) | Y E3 | R R1 | R R1 (O3) | R R1 (O6) | R R2 (D10) | MP2, CI: Y P3; CC: R R3 (P10); local: R R4 (P10) | Y S3 |
| RI-JK | Y E4 | Y G3 | Y O5 | Y Q4 (analytic, also range-separated hybrids: Y Q9) | Y D3 | R R5 (P9; RI-MP2: Y; exact MP2, CC and local need an exact reference) | Y S4 |
| `ri_mixed_precision` (RI-K only) | Y E5 | Y G13 | Y O7 | Y Q5 | Y D12 | as RI-JK (R5) | Hessian products of second-order steps only; the Fock builds of those steps are double precision |
| COSX | Y E6 | Y G14 (`cosx_overlap_fit = false`); with the fit R R6 (G4) | Y O9 (no fit); with the fit R R6 (O6) | Y Q10 (no fit, FD); with the fit R R6 (Q3); analytic R R6 | Y D4 | RI-MP2: Y; exact MP2, CC, local: R R5 (P9) | Y S5 |
| X2C | Y E7 | Y G5 (X2C term by finite differences, docs/x2c.md) | Y O10 | Y Q8 (analytic: R R7) | Y D9 | Y P11 (MP2, CCSD) | Y S9 |
| ECP | Y E8 | Y G6 | Y O5 | Y Q4 | Y D7, D8 | MP2 (frozen core): Y P5; others U | Y S9 |
| PCM (`Options::solvent`) | Y E9 | Y G7 | Y O5 | Y Q4 | Y D5 | MP2, CCSD: Y P12 (no reaction-field relaxation, docs/pcm.md); CI: R R8 | Y S6 |
| VV10 | Y E10 | Y G8 | Y O8 | Y Q6 | Y D8 (against the finite field: pyscf has no VV10 kernel) | R R9 (P9) | Y S9 |
| laplacian meta-GGA | Y E11 | Y G15 | Y O11 | Y O11 (FD; `freq_method=analytic` semi-numerical: Y Q13) | Y D11 | R R9 (P9) | Y S9 |
| double hybrid | Y E12 | R R11 (G10) | R R11 (O6) | R R11 (O6) | R R12 (P6) | MP2 energy: Y P6; CC: R R13 (P6) | Y S9 |
| field / point charges | Y E13 | Y G11 | Y O4 | Y Q7 (library; analytic: point charges Y Q11, field R R22); `dusk_cli`: R R14 | Y D13 | MP2, CC: Y P7; CI: R R15 (P8) | Y S7 |
| external J/K builder (`set_jk_builder`) | Y E14 | R R16 (G12) | R R16 (O6) | R R16 (O6) | Y D6 | MP2, CCSD: Y P13 (post-HF recomputes exact integrals itself; not refused) | Y S8 |

Pairs between the rows (all refusals are in `SCF`'s constructor, `run()` or `gradient()`):

- X2C with an ECP: R R17 (either order, tested). X2C with PCM: Y E15. X2C with RI-JK: Y E16; with VV10: Y E16; with a field: Y E16; with COSX: Y E17.
- external J/K builder with RI, COSX or a range-separated functional: R R18 (tested). With a plain hybrid or pure functional: Y E14.
- `ri_mixed_precision` without `jk = RI`: silently no effect (no refusal; the energy is bit-identical, M1).
- COSX with ECP: Y E6 (HI+ in `slow-cosx`). COSX with range separation: Y E6. COSX with RI-J: Y E6. COSX with PCM: Y E18; with X2C: Y E17; with VV10: Y E21 (no pyscf reference: pyscf's sgX grid is not DUSK's and a range-separated functional cannot take a host builder; checked against exact K).
- PCM with RI (HF and PBE), ECP, ECP with RI, X2C: Y E15. PCM with COSX: Y E18; with VV10: Y E19. PCM with fields or point charges: runs, the continuum does not see them (docs/pcm.md).
- double hybrid with an ECP: Y P5. With RI-JK in the SCF part: Y E12. With COSX in the SCF part: Y E20 (`mp2.cpp:54` lets a double hybrid skip the exact-integral check: the MP2 part runs on the COSX orbitals, tested).
- fields or point charges with ECP: Y E8 ("created before or after `set_ecp`"). With DFT (grid response): Y G11. With density fitting: Y G11.
- Pairs added by U7 (2026-12-19): see E16-E20, O7, O8, Q5-Q7, D11 below.
- Any perturbation without a gradient (`one_electron_perturbation`, `callback_perturbation`, constraint) with a non-zero strength: gradient R R19.
- A linear dependence projected out (`nmo < nbf`): gradient R R20 (test_combo "gradient: a projected-out linear dependence is refused").

C interface (`dusk.h`) and `dusk_cli` reach a subset:

| Feature | C interface | `dusk_cli` |
|---|---|---|
| RHF, UHF | Y C1 | Y L1 |
| ROHF | `reference = 2` accepted, U | `reference=rohf`: U in ctest; `tools/check_dusk_cli.py` runs `post=mp2,df-mp2` on it (cluster script, not a ctest) |
| RI-JK, `ri_mixed_precision` | Y C2, Y C3 | `jk=ri` energy: U in ctest; `tools/check_dusk_cli.py` runs it |
| COSX | Y C3 (energy) | keys `jk=cosx`, `cosx_*`: U; `task=freq` without the fit: Y L8; `gradient`/`task=opt`/`task=freq` with the overlap fit and `freq_method=analytic` refused before the SCF: Y L6 |
| X2C | Y C3 | Y L2 |
| ECP | Y C4 | Y L7 (`ecp = auto`, energy and gradient) |
| PCM | Y C3 (energy, `e_solvent`) | keys `solvent_*`: U |
| VV10 | Y C5 | Y L7 (energy and gradient) |
| double hybrid | Y C6 (result fields) | energy U; `post`, gradient, `task=opt`, `task=freq` with a double hybrid: R R21 (test_cli) |
| fields, point charges | Y C7 (energy and gradient) | U; `task=freq` with either: R R14 (test_cli) |
| gradient | Y C8 | Y L3 |
| optimise, frequencies, thermochemistry | Y C9 (HF/STO-3G); a handle with perturbations is refused (`capi.cpp:130`, U); the no-gradient cases (ROHF, COSX with the overlap fit) refused, tested | Y L4, Y L5 |
| TDDFT, post-HF, external J/K builder | not in `dusk.h` (n/a) | TDDFT: U in ctest; post-HF: see above; external J/K builder n/a |

Tests (file: case name, shortened):

- E1 test_reference: "HF energies against occ_hf.json", "pyscf and ORCA: HF and DFT, exact and RI, ECP, field, point charges".
  E2 test_solver: "N2 at 2.2 A, UHF with second order and stability_check, against pyscf's lowest UHF solution".
  E3 test_solver: "ROHF (experimental) is RHF for a closed shell, stationary and spin-pure for open shells".
  E4 test_jk: "RI-JK HF energies against occ (water, ethane, def2-SVP)". E5 test_jk: "Options::ri_mixed_precision ends at the double-precision energy".
  E6 test_cosx: "HF and B3LYP energies against pyscf sgx", "range-separated exchange (wB97X) and RI-J with COSX"; test_cosx_open: "UHF and UKS-B3LYP energies against pyscf sgx", "slow-cosx: ... HI+ with its ECP".
  E7 test_x2c: "HF and PBE energies against pyscf sfx2c1e (HBr, AgH, HI; HI+ UHF)". E8 test_ecp: "occ reference energies, HI AgH RbH def2-SVP", "electric field and point charge give the same energy created before or after set_ecp".
  E9 test_pcm: "C-PCM energies against pyscf". E10 test_dft: "VV10 water energies against pyscf". E11 test_dft: "laplacian meta-GGA E_xc of the HF density against libxc" (the SCF itself: "VV10 and laplacian Vxc is the derivative of E_xc", "UKS equals RKS for VV10 and laplacian functionals").
  E12 test_dh: "total, scalings and refusals (water B2PLYP)", "revDSD-PBEP86-D4 ...; RI-JK in the SCF part is accepted". E13 test_perturbation: "electric field gives the dipole and a stable polarisability", "point charges". E14 test_jk: "external J/K builder, RHF water STO-3G", "UHF methyl STO-3G", "B3LYP water RKS".
  E15 test_combo: "pcm: C-PCM with RI-JK (HF, PBE), ECP, ECP with RI, X2C; MP2 and CCSD on the solvated reference, against pyscf" (total and solvent energies <= 7e-11 Eh, MP2 and CCSD <= 4e-11). M1 test_combo "jk: ri_mixed_precision without jk = RI has no effect".
- E16 test_combo "x2c: RI-JK, wB97X-V and an electric field on the sfX2C-1e reference (HBr, DZP-DKH) against pyscf" (<= 7.3e-11 Eh; VV10 on DUSK's grids level 3 / VV10 level 1 with the weight cut-off reproduced in pyscf; the relativistic shift of 39.6 Eh is checked to be in effect). E17 "x2c: COSX (HBr HF, DZP-DKH) ..." (DUSK's COSX builder on pyscf's sgX grid through `set_jk_builder`: 9.5e-11 Eh; with `jk = COSX` the relativistic shift equals the exact-K one within 2e-4). E18 "pcm: C-PCM with COSX (water HF) ..." (sgX grid: E 3.8e-13, E_solvent 9e-13 Eh; with `jk = COSX` the solvation shift is the exact-K one within 2e-9). E19 "pcm: C-PCM with VV10 (wB97X-V water) against pyscf" (1.1e-12 Eh). E20 "dh: B2PLYP with COSX exchange in the SCF part ..." (sgX grid: E_scf 7e-13, 0.27 MP2 1.1e-12 Eh; `jk = COSX` runs and its MP2 part differs from the exact-K one by 2.5e-7 Eh at COSX level 1).
  E21 test_combo "cosx: wB97X-V (VV10) with COSX exchange ..." (level 2 COSX - exact K -1.5e-8 Eh, wB97X without VV10 -1.2e-8; moving the VV10 grid from level 1 to 2 shifts the energy by -4.586e-7 Eh with exact K and with COSX alike, difference < 1e-12; no pyscf number, see the pair line above). D12 test_combo "tddft: ri_mixed_precision gives the double-precision excitation energies ..." (HF and B3LYP, TDA and RPA: 9e-11 Eh; single-precision K iterations counted in the SCF). D13 test_combo "tddft: field and point charges (water HF and PBE, TDA and RPA) against pyscf ..." (<= 1.9e-10 Eh; the same runs without the perturbation are 1.2e-2 to 3.5e-2 Eh away). P13 test_combo "mp2: MP2 and CCSD on a reference made with set_jk_builder ..." (an exact host builder: E_scf, MP2, CCSD identical to the run without; a host K scaled by 0.9 moves E_scf by 0.89 and MP2/CCSD by 0.89 Eh, so the hook is in effect).
  O7 "opt: ri_mixed_precision ends at the double-precision minimum ..." (energy 7e-14 Eh, distances 3e-14 bohr; single-precision K iterations counted: 12). O8 "opt: VV10 (wB97X-V water) reaches pyscf + geomeTRIC's minimum on the same grids" (9e-12 Eh, 2.8e-6 bohr). Q5 the O7 case (Hessian 1e-10 Eh/bohr^2). Q6 "hessian: finite-difference Hessian with VV10 (wB97X-V water) against central differences of pyscf's analytic nlc gradients" (2.8e-7 Eh/bohr^2). Q7 "hessian: ... in a uniform electric field (library) equals second differences of the energy (water HF)" (2.7e-7 Eh/bohr^2; the field changes the Hessian by 8e-3). D11 "tddft: z_vector polarisability with laplacian meta-GGAs (SCAN-L, r2SCAN-L water) against the finite field" (2.2e-6 and 3.7e-7 au).
- G1 test_gradient: "RHF against pyscf". G2 "UHF methyl against pyscf and finite differences". G3 "RI-JK (water RHF, methyl UHF) against pyscf and finite differences". G4 test_cosx: the `scf.gradient(r)` throw with the default overlap fit (test_cosx.cpp:223; message: test_cosx_gradient "cosx: refusals: gradient and finite-difference Hessian with the overlap fit (default), analytic Hessian").
  G5 test_x2c: "gradient against pyscf and finite differences of the energy (HBr HF, def2-SVP)", "slow-x2c: gradient against pyscf and finite differences (HBr PBE, HI HF and PBE, HI+ UHF, CH3I HF and PBE)" (<= 1e-6 Eh/bohr against pyscf sfx2c1e and four-point differences of the X2C energy), "slow-x2c: gradient step study ...". G6 test_gradient: "ECP (HI, def2-SVP)". G7 test_pcm: "gradient against pyscf and finite differences". G8 "VV10 functionals against pyscf and finite differences".
  G9 retired 2026-12-20 (Z8: the laplacian refusal it checked is gone, see G15). G10 test_dh: "total, scalings and refusals" (`scf.gradient(r)`). G11 test_gradient: "electric field and point charges, water RHF", "field and point charges with DFT", "... with density fitting", "CH3 UHF and HI with ECP".
  G12 test_gradient: "unsupported combinations throw" (host J/K builder block). "ROHF" block of the same case: R1.
  G13 test_combo "gradient: ri_mixed_precision gives the double-precision gradient (RHF, B3LYP, UHF; RI-JK)" (<= 4.6e-10 Eh/bohr, energies 2e-13).
  G14 test_cosx_gradient: "cosx: gradient against finite differences (water HF and B3LYP, CH3 UHF)" (<= 1e-6 Eh/bohr against five-point differences of the COSX energy), "cosx: exchange gradient at a fixed density against finite differences, frozen and moving grid ..." (grid response off and on), "slow-cosx: gradient against finite differences (HI with ECP HF and B3LYP, CH3 UKS-B3LYP, wB97X, RI-J)". G15 test_gradient: "laplacian meta-GGA (SCAN-L, r2SCAN-L) gradient equals finite differences (RKS, UKS)" (fixed density, grid 2: SCAN-L, r2SCAN-L <= 3.3e-9 at step 6.25e-5, BR89 7e-11 Eh/bohr; larger steps pick up the jumps of libxc 6.2.2's PC07-OPT kinetic energy density, see CHANGES), "slow-gradient: laplacian meta-GGA SCF gradients against finite differences ..." (water, NH3, CH3 and CH2 triplet UKS, grids 3 and 5: r2SCAN-L <= 1.9e-8, SCAN-L <= 2.4e-7, BR89 2.7e-10; pyscf has no laplacian functionals).
- O1 test_opt: "water HF and PBE/def2-SVP reach pyscf's minimum". O2 "CH3 and NH2 UHF reach pyscf's minimum". O3 "methods without gradients throw from the optimiser" (ROHF cation). O4 "water in an electric field: Cartesian coordinates".
  O5 test_combo "opt: RI-JK, ECP and C-PCM (HF) reach pyscf + geomeTRIC's minimum" (energy at pyscf's minimum 1e-8 Eh; RI and ECP end points 3e-11 Eh and 3e-7 bohr in distances; PCM end point 2.8e-6 Eh above pyscf's, an orientation effect of the Lebedev surface as for DFT grids in test_opt, tolerance 1e-5 there). O6 "opt: COSX, ROHF, double hybrid and a host J/K builder are refused by optimize and hessian_fd" (also the Hessian refusals of those cells; COSX there with its default overlap fit). O9 test_cosx_gradient "cosx: opt reaches the exact-K minimum within the COSX error, water HF def2-SVP". O10 test_x2c "x2c: optimisation reaches pyscf's minimum (HBr HF/def2-SVP)". O11 test_gradient "slow-gradient: laplacian meta-GGA optimisation and finite-difference Hessian (water r2SCAN-L, grid 3)" (6 evaluations, max |g| 6e-6; Hessian asymmetry 4e-7, translation sums 2e-7).
- Q1 test_hessian: "water HF/def2-SVP finite-difference Hessian and frequencies against pyscf" (slow: NH3, CO2, PBE). Q2 "UHF Hessians and frequencies of NH2 (doublet) and CH2 (triplet) against pyscf" (slow: UKS-PBE). Q3 "methods without gradients throw at the reference geometry" (COSX with the overlap fit); test_cosx_gradient "cosx: refusals: gradient and finite-difference Hessian with the overlap fit (default), analytic Hessian" (messages; `hessian_analytic` without the fit).
  Q4 test_combo "hessian: finite-difference Hessians with RI-JK, ECP and C-PCM (HF) against pyscf's analytic Hessians" (<= 2.9e-7 Eh/bohr^2). Q8 test_x2c "slow-x2c: finite-difference Hessian at pyscf's minimum (HBr HF/def2-SVP); the analytic Hessian is refused".
  Q5 test_hessian "analytic UHF Hessian against pyscf (NH2, CH2 triplet, CH3, allyl; exact and RI)" (<= 1.0e-9), "analytic UKS Hessian against pyscf (PBE: CH2 triplet, NH2; B3LYP: CH2 triplet)" (<= 7e-10, fixed grid), "analytic and finite-difference UHF Hessians agree (CH2 triplet; exact and RI)"; ROHF stays refused (R R1).
  Q11 test_hessian "analytic Hessian with point charges against finite differences (RHF water, UHF CH2 triplet); fields refused" (<= 5.2e-7 against 3-point differences, the field R R22), "analytic Hessian with a point charge 0.5 Angstrom from an atom (water RHF; exact and RI-JK) against 5-point differences" (2.6e-7), "slow-hessian: analytic Hessians in 2-20 point charges against 5-point differences of DUSK's gradients ..." (water, NH3 RHF and PBE, CH2 triplet UKS PBE, grid 5: <= 7.2e-8 at h = 2e-3; pyscf has no QM/MM Hessian).
  Q9 test_hessian "analytic RI-JK Hessian of range-separated hybrids against pyscf (wB97X, CAM-B3LYP; restricted, unrestricted)" (<= 2.9e-9, fixed grid; pyscf made to fit the short-range exchange as DUSK), "analytic Hessian of a range-separated hybrid with RI-K against finite differences (restricted, unrestricted)" (H_RI - H_exact, <= 1.6e-7), "slow-hessian: RI-K range-separated Hessians against 5-point differences of DUSK's gradients (water, CH2 triplet; step study; grid 3 and 5)" (independent of pyscf; H_RI - H_exact 1.5e-7 at grid 3, 2.7e-9 at grid 5), the RSH refusals with an auxiliary basis (wB97X-V, COSX; M11 is covered since V9, Q12) of "analytic Hessian, what is refused and the options", the wB97X RI case of "unrestricted analytic Hessian of a closed shell equals the restricted one" (1.5e-12).
  Q10 test_cosx_gradient "cosx: finite-difference frequencies (fit off) agree with exact exchange within the COSX error" (water HF level 2: 0.6 cm^-1 from the exact-K analytic Hessian; asymmetry 1.4e-7, translational sum 8e-8), "slow-cosx: finite-difference frequencies, water B3LYP and CH3 UHF at levels 2 and 3, step study" (docs/cosx.md "Frequencies").
  Q12 test_hessian "analytic meta-GGA Hessian against pyscf (TPSS, r2SCAN)", "analytic UKS meta-GGA Hessian against pyscf (CH2 triplet: TPSS, r2SCAN)" (grid 3, <= 3.2e-10), "slow-hessian: analytic meta-GGA Hessians against pyscf at grid level 5 (TPSS, r2SCAN, M06-L; water, NH3, CH2 triplet) and finite differences" (<= 1.9e-9; against 5-point differences of DUSK's gradients with grid response within the fixed-grid error, frequencies <= 0.28 cm^-1), "slow-hessian: analytic RI-JK Hessian of a range-separated meta-GGA hybrid against pyscf (M11; restricted, unrestricted)" (<= 3.7e-9), the TPSS case of "unrestricted analytic Hessian of a closed shell equals the restricted one" (2.9e-13).
  Q13 (AG1) test_hessian "analytic Hessian of laplacian meta-GGAs against differences of DUSK's gradients (water BR89 and r2SCAN-L, CH2 triplet UKS r2SCAN-L; grid 3)" (<= 4.8e-6 Eh/bohr^2 against 3-point differences at 1e-3 bohr, frequencies <= 0.012 cm^-1, translation sums <= 6.1e-7; UKS = RKS for closed-shell water 1.4e-10), "slow-hessian: analytic Hessians of laplacian meta-GGAs against 5-point differences of DUSK's gradients (water BR89, r2SCAN-L, SCAN-L; CH2 triplet UKS BR89, r2SCAN-L; grids 4 and 5, Core pruning)" (grids 4 and 5 (Core pruning) against 5-point differences <= 9.0e-6 (SCAN-L), 7.5e-6 (r2SCAN-L), 8.5e-8 (BR89) Eh/bohr^2 and <= 0.019 cm^-1 (water RKS, CH2 triplet UKS BR89 and r2SCAN-L)); test_dft "XC second derivatives by displaced shells equal the analytic ones (PBE, TPSS; restricted, unrestricted); laplacian step study" (fixed grid <= 4.8e-9 against the analytic terms; laplacian steps 1e-4 / 5e-5 <= 3.4e-9); test_capi "dusk_frequencies method analytic refuses what hessian_analytic refuses ..." (SCAN-L through the C API; VV10 refused); the r2SCAN-L cases of "analytic Hessian, what is refused and the options".
- D1 test_tddft: "CIS and TDHF against pyscf, water singlets and triplets", "TDA and TDDFT against pyscf, water PBE" (B3LYP, TPSS, meta-GGA in the slow cases). D2 "methyl radical UHF" (same case), "slow-tddft: ... methyl radical UKS PBE".
  D3 test_response: "RI with many trials equals one trial at a time", "slow-response: ... RI, meta-GGA, open-shell DFT". D4 test_cosx: "response products are self-adjoint; TDDFT Davidson and Z-vector converge". D5 test_pcm: "excitation energies with equilibrium solvation against pyscf" and "response products are the derivative of the Fock matrix". D6 test_response: "host J/K builder, refusals".
  D7 test_combo "tddft: ECP (HI) TDA and RPA, HF and PBE, against pyscf" (HF 2e-11 Eh; PBE on the converged grid pair (400, 1454) 1.9e-8 Eh). D8 test_tddft "z_vector polarisability with an ECP (HI HF and PBE) and with VV10 (wB97X-V, B97M-V), against the finite field" (<= 1.7e-7 au). D9 test_combo "x2c: MP2, CCSD and TDA/RPA on the sfX2C-1e reference (HBr, DZP-DKH) against pyscf" (1e-10 Eh). D10 test_combo "response: ROHF reference is refused".
- P1 test_mp2 "total energies against pyscf"; test_cc "water RHF against pyscf (CCSD, (T), density dipole)"; test_mpn; test_ci "full CI of water and CH2"; test_local "untruncated LNO-MP2 and LNO-CCSD reproduce canonical". P2 test_mp2 "relaxed density dipole is dE/dF, OH UHF"; test_cc "OH UHF against pyscf"; test_local "open-shell local MP2 / CCSD / (T) without truncation reproduce canonical UHF, OH".
  P3 test_mp2 "ROHF reference (semicanonical ROHF-MP2), conventional and density-fitted, against pyscf and ORCA"; test_ci "full CI of water and CH2 (sto-3g), RHF and ROHF orbitals". P4 test_cosx: the `mp2(hf, rh)` throw (test_cosx.cpp:232). P5 test_dh "automatic frozen core beyond Ar and with ECPs against pyscf".
  P6 test_dh "total, scalings and refusals" (`df_correlation` ccsd, `response_products`, `double_hybrid`; `mp2` relaxed is served since AH1). P7 test_mp2 "relaxed density dipole is dE/dF" (field applied through `add_perturbation`, test_mp2.cpp:92); test_cc "HeH+ density dipole is the finite-difference derivative of the CCSD energy". P8 test_ci "refused inputs" (field, callback perturbation).
  P9 test_combo "mp2: refusals on RI, DFT and ROHF-for-CC references, one per correlation method (R5, R9)" (MP2, CC, DF, local on a KS or RI reference) and "cc: a COSX reference is refused by CC, DF and local correlation". P10 "cc: ROHF reference is refused by CC, closed-shell local correlation and the open-shell local code". P11 the D9 case (MP2 and CCSD 7e-11). P12 the E15 case (MP2 3e-12, CCSD 4e-11).
- S1 test_solver "stability analysis on a minimum, also after a DIIS-only run". S2 "stability analysis takes UHF water at 2 A from the saddle to pyscf's minimum, DIIS and second order". S3 "ROHF and the stability analysis against ORCA 6.1.0". S4 test_jk "RI-JK SCF: second order = DIIS, threads 1 = 8, orbitals = incremental".
  S5 test_cosx "builder is linear, K symmetric, ..." (`second_order = On`, test_cosx.cpp:204). S6 test_pcm "response products are the derivative of the Fock matrix" (`second_order = On`, `stability_check`, test_pcm.cpp:180). S7 test_solver "perturbations are told when an evaluation must be exact". S8 test_jk "external J/K builder, second-order solver (RHF and UHF)".
  S9 test_combo "solver: second order and the stability analysis reach the DIIS energy with X2C, ECP, VV10, laplacian meta-GGA and a double hybrid" (<= 4e-12 Eh).
- C1 test_capi "water RHF energy and matrices equal the C++ API", "methyl UHF". C2 "a basis given as shells equals the bundled file, with and without density fitting". C3 "relativity, solvent, COSX and ri_mixed_precision reach Options; e_solvent". C4 "dusk_set_ecp, dusk_set_options and dusk_get_dims argument checks"; test_ecp "the C interface attaches an ECP by basis name".
  C5 test_capi (`method = "vv10"`, test_capi.cpp:862). C6 "double-hybrid result fields equal dusk::double_hybrid". C7 "gradients with a field and point charges". C8 "dusk_nuclear_gradient equals SCF::gradient (RHF, density-fitted PBE)". C9 "dusk_optimize and dusk_frequencies equal the C++ results (water HF/STO-3G)", "... check their arguments and refuse what has no gradient".
- L1 test_cli "HF and PBE energies equal the C++ API". L2 "X2C key changes the energy exactly as Options::relativity does". L3 "gradient equals SCF::gradient". L4 "task=opt gives the minimum of dusk::optimize". L5 "task=freq and task=opt+freq give dusk::hessian_fd's frequencies and thermochemistry". L6 "jk=cosx refuses gradient, task=opt and task=freq with the overlap fit, and freq_method=analytic, before the SCF (no output files)". L8 "jk=cosx task=freq without the overlap fit gives dusk::hessian_fd's frequencies; cosx_grid=1 warns". L7 "an ECP (HI, def2-SVP: ecp = auto) and VV10 (wB97X-V water) equal the C++ API in energy and gradient" (HI HF and PBE, water wB97X-V: energies and gradients bit-identical, <= 1e-12 required; `ecp=none` is refused for HI).

Refusals (`std::invalid_argument` unless noted; "test" names the case that checks the throw):

- R1 `src/scf/scf.cpp:1181` "ROHF / ROKS gradients are not implemented ..." (test_gradient "unsupported combinations throw"). R2 `scf.cpp:1233` `response_products`: "Reference::RestrictedOpen is not covered" (D10).
  R3 `src/post/cc.cpp:555`, `:662` "restricted open-shell references are not supported" (P10). R4 `src/post/local_corr.cpp:695` "open_shell needs an unrestricted (UHF) reference" (P10).
- R5 (MP2 without `aux_basis`, DF-CCSD) `mp2.cpp`, `cc.cpp:554`, `:661`, `df_corr.cpp:95`, `local_corr.cpp:688` "the reference must use exact integrals, not RI or COSX" (test_cosx: `mp2` only; test_combo P9 for RI and the CC, DF and local throws); since 2026-12-20 also a density-fitted reference from `jk = Auto` with `set_aux_basis` (`SCF::density_fitted()`, P9). R6 `scf.cpp` (check_derivative) "COSX with the overlap fit (cosx_overlap_fit, the default) has no gradient ...; set cosx_overlap_fit = false" (test_cosx.cpp:223, test_cosx_gradient); `hessian.cpp` (hessian_fd_scf) refuses COSX with the fit ("hessian_fd: COSX with the overlap fit ... set cosx_overlap_fit = false"), `scf.cpp` (check_derivative) the analytic Hessian with or without it ("no analytic Hessian (use hessian_fd ...)").
- R7 `scf.cpp` (check_derivative) "Relativity::X2C has no analytic Hessian" (test_x2c "refusals (ECP atoms, analytic Hessian, light_speed)", Q8; test_hessian "analytic Hessian, what is refused and the options"). The gradient exists since 2026-12-19 (G5). R8 `src/post/ci.cpp:510` "the reference has an implicit solvent" (test_pcm "CI refuses a solvated reference").
- R9 `mp2.cpp:49`, `cc.cpp:553`, `:660`, `df_corr.cpp:93`, `local_corr.cpp:687` "the reference must be Hartree-Fock" (test_dh.cpp:159 checks `mp2` on a B3LYP reference; the CC, DF and local throws have no test).
- R10 retired 2026-12-20 (Z8): laplacian meta-GGAs have gradients (G15, O11).
- R11 `scf.cpp:1184-1185` "double hybrids (...) have no gradient" (test_dh). R12 `scf.cpp:1235-1236` "double hybrids ... are not covered: the MP2 part has no response here" (test_dh). R13 `df_corr.cpp:94` "a double-hybrid reference takes MP2 only" (test_dh.cpp:148); plain `cc` on a double hybrid hits R9. (`mp2` relaxed on a DH reference: served since AH1.)
- R14 `examples/dusk_cli.cpp:470-471` "task=freq: no field or point charges" (test_cli "task=freq with a field or point charges, and a double hybrid with post, gradient, opt or freq, are refused"). R15 `ci.cpp:508` "the reference has perturbations of non-zero strength" (test_ci "refused inputs").
- R16 `scf.cpp:1187` "a run with set_jk_builder has no gradient" (test_gradient "unsupported combinations throw"). R17 `scf.cpp:243`, `:267` (kX2CEcp): "Relativity::X2C needs an all-electron basis" (test_x2c "refusals").
  R18 `src/scf/fock.cpp:27`, `:29`, `:49` `set_jk_builder` with RI, COSX, or a range-separated functional (test_jk "external J/K builder is refused for range-separated exchange and for RI"; test_cosx.cpp:243 for COSX).
  R19 `scf.cpp:1201` (test_gradient "unsupported combinations throw", one-electron block). R20 `scf.cpp:1191` (test_combo).
  R21 `examples/dusk_cli.cpp:509` "a double hybrid takes no post methods, unrelaxed densities, gradient, task=opt or task=freq here" (test_cli, same case as R14; `density=relaxed` is served since AH1, test_cli "density=relaxed with a double hybrid ...").
  R22 `src/hessian/analytic.cpp` "a perturbation without a second derivative (electric_field, one-electron matrix, callback) has a non-zero strength" (test_hessian "analytic Hessian with point charges against finite differences ...; fields refused"; `hessian_fd` covers the field, Q7).

Findings after the T1 tests (2026-12-19; U7 then covered most of them, see E16-E20, O7, O8, Q5-Q7, D11; V4 (2026-12-19) then covered COSX with VV10 (E21), TDDFT with fields and point charges (D13) and with `ri_mixed_precision` (D12), post-HF on a host-builder reference (P13) and the `dusk_cli` ECP and VV10 cells (L7); COSX frequencies by finite differences without the overlap fit since Y7 (Q10, L8); the analytic Hessian and the fit stay refused (R6). Still open: the TDDFT excitation energies of laplacian functionals against a second program): TDDFT with laplacian
meta-GGAs (the VV10 and laplacian kernels are central differences, `xc.cpp:1099`, `tddft.cpp:431`; VV10 is checked against the
finite field, not against pyscf, which has no VV10 kernel); opt and freq with VV10, fields (opt with a field is tested, freq
with a field is not) and with `ri_mixed_precision`; PCM with COSX and VV10; X2C with RI, COSX, VV10, fields; CC, DF and local
correlation on an ECP reference (MP2 only is tested); double hybrid with COSX in the SCF part.


## 4. Density functionals

`method` takes a usual name or libxc names, comma-separated for exchange and correlation. Case, `-` and `_` in a usual name do not
matter (`M06-2X`, `m062x`):

| | |
| --- | --- |
| LDA, GGA | `lda`/`svwn`, `svwn5`, `pbe`, `blyp`, `bp86`, `pw91`, `revpbe`, `rpbe`, `pbesol`, `olyp` |
| meta-GGA | `tpss`, `revtpss`, `scan`, `rscan`, `r2scan`, `m06-l`, `m11-l`, `mn15-l`, `scan-l`, `r2scan-l` |
| hybrids | `b3lyp`, `b3lyp5`, `pbe0`, `b3pw91`, `b3p86`, `x3lyp`, `o3lyp`, `bhandhlyp`, `b97-1`, `b97-2`, `b97-3`, `tpssh`, `tpss0`, `scan0`, `r2scanh`, `r2scan0`, `r2scan50`, `pw6b95`, `m05`, `m05-2x`, `m06`, `m06-2x`, `m06-hf`, `mn15` |
| range-separated | `cam-b3lyp`, `hse03`, `hse06`, `wb97`, `wb97x`, `m11` |
| with VV10 | `vv10`, `lc-vv10`, `wb97x-v`, `wb97m-v`, `b97m-v` |

`b3lyp` has VWN3 as in Gaussian, `b3lyp5` has VWN5 as in ORCA. `bp86` has P86 on the local correlation of Perdew and Zunger as in Gaussian;
ORCA's BP86 is `gga_x_b88,gga_c_p86vwn`. Functionals with an empirical dispersion term of their own (wB97X-D, B97-D) have no usual name here,
because libxc leaves that term out.

```cpp
opt.method = "pbe";
opt.method = "gga_x_pbe,gga_c_pbe";        // the same
opt.method = "hyb_gga_xc_b3lyp";
opt.method = "wb97x-v";                    // = "hyb_gga_xc_wb97x_v", with VV10 non-local correlation
```

LDA, GGA, meta-GGA (also those that need the laplacian of the density), global and range-separated hybrids and
VV10 non-local correlation are supported. Refused with `std::invalid_argument` and the reason: unknown names,
Yukawa range separation, functionals for which libxc has no energy or no potential, two VV10 components in one
method, elements beyond Z = 118 (Og). Double hybrids: see "Double hybrids" below; the ones not listed there are refused.

### VV10 non-local correlation

A functional whose libxc definition carries a VV10 term (`vv10` = rPW86 + PBE correlation + VV10, `lc-vv10`,
`wb97x-v`, `wb97m-v`, `b97m-v`, or any libxc name with it) gets the VV10 energy and its Fock contribution in
every SCF iteration (self-consistent, restricted and unrestricted). The parameters b and C are libxc's
(`xc_nlc_coef`), e.g. 6.0 and 0.01 for wB97X-V. The VV10 energy is part of `components["xc"]`.

The VV10 double integral runs on a second, coarser grid, because its cost grows with the square of the number
of points while the integrand is smooth:

| option | default | meaning |
|---|---|---|
| `nl_grid_level` | 0 | grid of the VV10 double integral: 0 = two levels below `grid_level` (at least 1), or 1..5 |

Water, def2-SVP, VV10 energy of one density (0.04363 Eh) on the levels 1 to 4: 6 500, 16 700, 32 100 and 67 400
points, errors 5e-7, 4e-9, 1e-9 Eh and the reference; 0.03, 0.2, 0.5 and 2.5 s per evaluation on two threads.
The default (level 1 under `grid_level` 3) is therefore converged to better than 1e-6 Eh; level 5 has no pruning
and is only meant for checks on small molecules (water: 640 000 points, minutes per evaluation).

Checked against pyscf 2.15.1 (its grids (150, 974) for XC and (75, 302) for VV10, both unpruned; DUSK
`grid_level` 5, `nl_grid_level` 3): water/def2-SVP total energies of the five aliases agree within 2.3e-8 Eh,
except B97M-V with 1.3e-7, which is pyscf's XC grid (4e-9 against its (200, 1454) grid). Ar2 at 3.76 A, def2-TZVP,
with VV10, wB97X-V and B97M-V: totals within 1.6e-7 Eh and interaction energies (-5.6e-4, -5.5e-4, -4.3e-4 Eh)
within 1.1e-7 Eh; against pyscf's (200, 1454) grid 7e-8 and 3e-8 Eh. On the defaults (`grid_level` 3, VV10 on
level 1) the water totals are within 4.2e-7 Eh and the Ar2 interaction energies within 2.5e-6 Eh of those
references (moving VV10 from level 2 to 3 changes the Ar2 interaction energy by 1e-7 Eh, the XC grid from
level 4 to 5 by 1e-6 Eh: the XC grid dominates). The numbers per grid level are in the tests "dft: VV10 ..."
and "slow-dft: VV10 ...".

Nuclear gradients (section 12) include the VV10 term since 2026-12-18: the Pulay term of its potential on the VV10
grid and, with `grid_response` (the default), the response of that grid (points moving with their atoms, through
the density and through the distances in the kernel, and the Becke weights), so the gradient is the exact
derivative of the energy on any pair of grids, apart from the density cut-off of the VV10 sums (points with
rho < 1e-8 are left out, as in pyscf): a point crossing it changes E_nl by a step of about 1e-11 Eh that no gradient
sees (finite-difference checks therefore use steps of 5e-4 bohr, see the test). It costs one more pass over the pairs of VV10 points, about two energy
evaluations. Checked (test "gradient: VV10 functionals against pyscf and finite differences", def2-SVP): against pyscf
2.15.1 given DUSK's own grids (`tools/gen_pyscf_gradient_refs.py --dusk-grid`) to 1.3e-9 Eh/bohr with the grid
response and 1.7e-10 without (water with `vv10`, `wb97x-v`, `b97m-v`, `wb97m-v`, Ar2, CH3 UKS `wb97x-v`); against
five-point finite differences of the SCF energy to 2.1e-10; dE_xc/dR at a fixed density against finite differences
of E_xc to 1.3e-11, the sum of the forces 1e-14. On converged grids (DUSK `grid_level` 5, `nl_grid_level` 3 against
pyscf on (200, 1454) for XC and (75, 302) for VV10, both programs' own grids, 2026-12-18): water within 2.7e-8 Eh/bohr
(`vv10`, `wb97x-v`, `b97m-v`, either `grid_response`); Ar2 at 3.76 A within 2.7e-7 without and 2.6e-6 with grid
response, where each program's two `grid_response` settings already differ by 1.4e-6 (argon's grid error, not the
formulas). On `grid_level` 4 the water deviations are 1e-6 (B97M-V 9e-6), the XC grid.

### Functionals of the laplacian

Meta-GGAs that need the laplacian of the density (`scan-l`, `r2scan-l`, `mgga_x_br89`, ...) use the second
derivatives of the basis functions on the grid; nothing has to be set. They are more sensitive to the grid than
the tau-based ones: E_xc of one water density moves by 3e-6 Eh (r2SCAN-L) and 9e-5 Eh (SCAN-L) between
`grid_level` 4 and 5, against 5e-7 Eh for Becke-Roussel 89. pyscf does not run these functionals; E_xc of the
HF density of water was compared with libxc called on pyscf's (150, 974) grid: BR89 2e-8 Eh, r2SCAN-L 3e-6 Eh,
SCAN-L 1e-5 Eh (the last two limited by the grids of both programs). The second-order solver and the response
products take their kernel from a finite difference of the potential (the meta-GGAs without the laplacian use libxc's
second derivatives, section 14). Nuclear gradients (RKS and UKS, with the grid response) use the third derivatives of
the basis functions; `optimize`, `hessian_fd` and (since AG1) the analytic Hessian take them.
Against five-point differences of the SCF energy (def2-SVP, grids 3 and 5; pyscf has no laplacian functionals):
r2SCAN-L <= 2e-8 Eh/bohr, BR89 3e-10, SCAN-L <= 2.4e-7; at a fixed density SCAN-L and r2SCAN-L keep a rest of 1-3e-8 that
shrinks neither with the step nor with the grid (BR89 1e-10), put down to their deorbitalised kinetic energy density.

Semi-numerical Hessian (`hessian_analytic`, `task=freq freq_method=analytic`, `DUSK_FREQ_ANALYTIC`; RKS and UKS; AG1,
2026-12-20). It is not analytic: only the Coulomb, exchange, one-electron and CPHF parts are. bite evaluates basis-function derivatives to third order; the second derivatives of these functionals at
a fixed density need the fourth. DUSK takes them from five-point differences (step 1e-4 bohr) of its analytic XC
gradient and Kohn-Sham potential with one atom moved together with its shells and its grid points
(`dft::XC::hessian_displaced`: 12 natom XC gradient and potential passes, each on a grid built for the displaced
geometry); the CPHF kernel is the central difference of the potential that the second-order solver uses. As for the
other functionals, the Hessian includes the grid response, so it is the second derivative that differences of SCF gradients approximate: held fixed,
the grid put water r2SCAN-L / def2-SVP (grid 3) 34 cm^-1 off in the bend, with translation sums of 1.3 Eh/bohr^2.
Against differences of DUSK's own SCF gradients (pyscf has no laplacian functionals), def2-SVP: grid 3 <= 4.8e-6
Eh/bohr^2 and 0.012 cm^-1 (water BR89 and r2SCAN-L, CH2 triplet UKS r2SCAN-L), grids 4 and 5 (Core pruning) against 5-point differences <= 9.0e-6 (SCAN-L), 7.5e-6 (r2SCAN-L), 8.5e-8 (BR89) Eh/bohr^2 and <= 0.019 cm^-1 (water RKS, CH2 triplet UKS BR89 and r2SCAN-L). The step of the differences
matters little (1e-4 against 5e-5: <= 3.4e-9 Eh/bohr^2). VV10 and double hybrids stay refused.

Cost and value against `freq_method=fd` (6N differences of SCF gradients): the XC part costs 12 natom XC gradient and
potential passes, each with its own grid, so the gain over `fd` is small. r2SCAN-L / def2-SVP, grid 4, Core pruning,
16 threads, Hessian stage: water 4.0 s against 5.7 s, NH3 8.5 against 10.3 s, alanine (13 atoms) 331 s against 542 s
(peak resident memory 2.4 against 4.4 GB). The accuracy is that of `fd`, not better: alanine 1.9e-6 Eh/bohr^2 and
0.009 cm^-1 apart; NH3 r2SCAN-L and SCAN-L 2.7e-6 and 1.4e-6 from 5-point differences of the gradients (`fd` at its
default step 5.9e-7 and 9.1e-6). Either method is fine; `analytic` is the cheaper one.

Example (water r2SCAN-L / def2-SVP, grid 3, 16 threads):

```bash
dusk_cli xyz=tests/ref/geom/water.xyz basis=def2-svp method=r2scan-l grid=3 gradient=true
#   scf.energy -76.36187656, gradient[0] = [~0, ~0, -0.0113609]  (hartree/bohr; atom 0 is the oxygen, on the z axis)
dusk_cli xyz=tests/ref/geom/water.xyz basis=def2-svp method=r2scan-l grid=3 task=freq freq_method=analytic
#   frequencies 1600.623 3901.733 4013.108 cm^-1, 9 CPHF iterations, 1.9 s
dusk_cli xyz=tests/ref/geom/water.xyz basis=def2-svp method=r2scan-l grid=3 task=freq freq_method=fd
#   frequencies 1600.618 3901.742 4013.116 cm^-1 (19 SCF + gradient runs), 2.7 s
```

### Incremental XC potential

With `incremental_fock` (the default) the SCF iterations between full rebuilds (`full_rebuild_every`) build Vxc
as the previous Vxc plus its change: per grid block, the part of the change that a basis function carries is
left out when a rigorous bound puts it at or below 1e-12 per matrix element. The density, E_xc and the potential
at the grid points are computed in full in every iteration, so the energy of a given density does not change; Vxc
is off by at most a bound DUSK tracks (`dft::XC::incremental_bound`), and a full XC pass follows by itself once that
bound exceeds 1e-9 (100 times below the commutator threshold of `Convergence::tight()`). Converged energies
moved by less than 1e-9 Eh on the systems checked: up to 5e-10 Eh on gly15 at the default convergence, below 1e-10 Eh
at `Convergence::tight()` ([performance-xc.md](performance-xc.md), section (C)); the difference comes from the
convergence path, not from a systematic error. The incremental state (the potential at every grid point and the last
Vxc, e.g. about 50 MB for gly15 def2-SVP PBE) is taken out of the XC share of `memory_mb` (section 3, "Memory of the
SCF": what the J/K builders and the SCF's matrices leave, at least about a quarter), and so are the
Vxc accumulation buffers (up to half of what is left; 8 grid blocks per thread). The AO cache
(values and gradients of the basis functions on the grid, kept across SCF iterations) caches as many grid blocks as
fit that share; the others are recomputed in every XC pass, so a larger `memory_mb` makes DFT iterations faster
when the grid does not fit (sucrose def2-SVP needs about 3 GB, def2-TZVP more).
`incremental_fock = false` switches it off together with the incremental J/K builds and keeps no such state.

### Double hybrids (2026-12-04)

`b2plyp`, `b2gp-plyp`, `mpw2plyp`, `dsd-pbep86`, `revdsd-pbep86-d4`, `pwpb95`, `pbe0-dh`, `pbe-qidh` (case, `-` and `_`
do not matter). `SCF::run()` converges the SCF part (exact exchange plus the scaled semi-local exchange and
correlation); `Result::energy` does NOT contain the MP2 term. `double_hybrid` (in `dusk/mp2.hpp`) adds it on the
converged Kohn-Sham orbitals:

```cpp
#include <dusk/mp2.hpp>
dusk::SCF scf(mol, basis, {.method = "b2plyp"});                  // RKS, or Reference::Unrestricted for UKS
dusk::Result r = scf.run();
dusk::DoubleHybridResult dh = dusk::double_hybrid(scf, r);        // exact four-index MP2 part
bite::Basis ri = dusk::load_basis(mol, "def2-svp-rifit");         // def2-SVP/C
dusk::DoubleHybridResult dh_ri = dusk::double_hybrid(scf, r, {.aux_basis = &ri});   // RI-MP2 part
double e = dh.e_total;   // = e_scf + c_os e_mp2_os + c_ss e_mp2_ss (+ e_dispersion for revdsd-pbep86-d4)
```

- MP2 part: opposite- and same-spin MP2 energies with the KS eigenvalues, no singles term (as ORCA and pyscf), scaled by
  the functional's `c_os`, `c_ss`. Frozen core: by default `dusk::chemical_core(scf.molecule())`, the chemical core as
  pyscf freezes it (H-Be none, B-Mg 1s, Al-Zn [Ne], Ga-Sr [Ar], ... up to Rn; ECP cores subtracted; table in
  `include/dusk/mp2.hpp` and `docs/double-hybrids.md`); `frozen_core` sets the number per spin. The same function
  gives the count for `mp2`, `cc`, `mpn`, `df_correlation` and `local_correlation`, whose default stays 0. Call `dusk::core_first(scf, r.wfn)` before them:
  they freeze the lowest orbitals, which are not the core where Cu or Zn meets Al, Si or P.
- `revdsd-pbep86-d4` includes its D4 (`e_dispersion`); for the others add D4 yourself if wanted (`d4_parameters`
  knows `b2plyp`, `b2gpplyp`, `mpw2plyp`, `pwpb95`, `pbe0_dh` and ignores `-` and `_`, so the method names work too). `dsd-pbep86` is the set Kozuch and Martin fitted
  WITHOUT dispersion; their dispersion-corrected sets (DSD-PBEP86-D3BJ: 0.69 / 0.44 / 0.52 / 0.22) are other functionals
  and are not implemented.
- The SCF part may use any J/K method (RI-JK too); `mp2(scf, r, {.relaxed = false})` and `df_correlation` with
  `ccsd = false` also accept the SCF part of a double hybrid (unscaled MP2). `double_hybrid` asks `mp2` for energies
  only (`MP2Options::density = false`: no amplitudes or density kept).
- Only the C++ API gives the total: the C API (`dusk_set_options`) and the occ input reader refuse a double-hybrid
  method, since their energy would be the SCF part alone. `dusk_cli` gives the total (below), with `density=relaxed`
  also the relaxed density (in `double_hybrid.densities`; `density_file` name `double_hybrid_relaxed`), and refuses
  `post`, unrelaxed densities and `gradient` with a double hybrid.
- Relaxed density (2026-12-20, AH1): `double_hybrid(scf, r, {.relaxed_density = true}).D_relaxed` (AO, per spin, total):
  D_KS plus the relaxed MP2 correction on the KS reference, its same- and opposite-spin parts weighted by `c_ss` and
  `c_os` (so also DSD / SCS double hybrids), with the KS orbital Hessian and the KS Fock response (J, exact exchange
  and the XC kernel of the SCF part) in the Z-vector. Its dipole is the field derivative of `e_total`: water B2PLYP
  def2-SVP frozen core 0 and 1, OH UKS, RI MP2 part, all within 7e-10 au of the Richardson finite field
  (test "dh: relaxed B2PLYP density dipole is dE/dF ..."). RKS and UKS; exact or RI (`aux_basis`) MP2 part; any J/K of the
  SCF part. Cost: a relaxed MP2 density (MP2 Lagrangian over all orbitals, one Z-vector solve of KS response
  products). `mp2(scf, r, {.relaxed = true})` on the same reference gives the unscaled correction (D_KS + it).
  This is the density NoSpherA2 `-occ` needs for a double hybrid.
- Refused with `std::invalid_argument`: `SCF::gradient` and `response_products` (the MP2 part has no derivative or
  response here), RestrictedOpen.
- P86 in `dsd-pbep86` and `revdsd-pbep86-d4` is P86 on PZ81 local correlation (libxc `gga_c_p86`, as Gaussian, Q-Chem,
  psi4 and the parametrisations); ORCA's is on VWN5 and its DSD energies differ by about 2e-3 Eh. ORCA also rounds
  PBE-QIDH to 0.69 / 0.67 / 0.33; DUSK uses the defining 3^(-1/3) and 1/3.

Parameters, sources and the comparison with pyscf and ORCA: [double-hybrids.md](double-hybrids.md).

## 5. Density fitting

Give an auxiliary basis and `jk = Auto` (the default) uses RI-J and RI-K:

```cpp
#include <dusk/autoaux.hpp>

scf.set_aux_basis(dusk::load_basis(mol, "def2-universal-jkfit"));
scf.set_aux_basis(dusk::auto_aux(scf.molecule(), scf.basis()));   // or one generated from the orbital basis (AutoAux)
```

AutoAux follows ORCA 6.1 and pyscf (same shells and exponents for H to Au in def2-SVP, def2-TZVP and cc-pVDZ, test
"jk: AutoAux against pyscf ..."). With ECPs call it after `set_ecp`: `scf.molecule()` then carries the core electrons, and
the highest occupied l of the valence decides the angular momenta, as in ORCA.

### RI-K of long molecules (2027-01-02)

With `jk = RI`, the tensor in memory and in double precision, the exchange of the SCF leaves out contributions below a limit where a molecule is
long enough for that to save time (chains, peptides). Compact molecules take the same path as before, with the same bits, and so do ROHF,
response densities and single precision. The limit follows `integral_threshold` and is tightened above 1000 basis functions. The energy moves
by about 3e-12 Eh per atom.

### External J/K builder

`SCF::set_jk_builder` replaces DUSK's J/K builders (Fock matrices and second-order Hessian products) by a host function, e.g. a GPU
Fock build. The contract is the comment at `dusk::JKCallback` in `include/dusk/scf.hpp`; in short:

```cpp
scf.set_jk_builder([&](const dusk::Matrix* D, int nd, dusk::Matrix* J, dusk::Matrix* K) {
  // nd = 1 (RHF: D[0] = alpha density) or 2 (UHF: alpha, beta); D[s] symmetric, nbf x nbf row-major
  // J[s](m,n) = sum (mn|lk) D[s](l,k),  K[s](m,n) = sum (ml|nk) D[s](l,k): no 1/2, no hybrid fraction
  // J, K: nd preallocated zero matrices to overwrite; K == nullptr: not needed (pure DFT)
});
```

D is a density DIFFERENCE with `incremental_fock` (default) and the trial density change in second-order products, so the builder
must be linear in D. Called from the thread that calls `run()`, one call at a time. `run()` throws `std::invalid_argument` for
`jk = RI` and for range-separated functionals (wB97X); `jk`, `eri_file` and the auxiliary basis are then unused for J/K. The SAD
and SmallBasis guesses and MP2/CC keep DUSK's own integrals. Unlike the sketch in issue #5 it takes arrays `J`, `K` (an
unrestricted build needs two of each). Not in the C interface yet (follow-up).

### RI-K in second-order and stability products (issue #29)

The Hessian products of the second-order solver (TRAH, `second_order`) and of the stability analysis (`stability_check`)
change the density by dD = C_occ Y^T + Y C_occ^T with Y = C_vir kappa. With RI-K and the 3-index tensor in memory, K[dD]
is built from these factors: B C_occ is computed once per set of reference orbitals and kept in the builder, every
product then needs only the half-transform with Y and one dgemm (sucrose def2-SVP, 8 threads: K per product 0.60x
[0.45, 0.79] the time of the eigen-decomposition path, a second-order RI HF run 0.75x the CPU time; numbers in
docs/performance-rijk.md). Nothing to switch on. The kept B C_occ costs
nbf x nocc x naux doubles (sucrose def2-SVP 0.67 GB; peak working set +0.64 GB measured), is freed when `SCF::run`
returns, and is taken only when it fits `memory_mb` next to B; otherwise, and
for integral-direct RI (B not in memory), the products use the density path as before. Results agree with the density
path to rounding (K 1e-15 relative, test "jk: RI-K of response densities from factors = density path ..."). The
linear-response products (`response_products`, section 14) take AO trial matrices and keep the density path.

### Semi-numerical exchange (COSX, 2026-12-18)

`jk = COSX` builds K semi-numerically (chain of spheres / sgX, as ORCA's COSX and pyscf's `sgx`): one AO pair on a grid,
the other analytic (bite's `contract_point_potential`), with the overlap fit of Izsak and Neese (2011). J stays
analytic: RI-J when an auxiliary basis is set (RIJCOSX), else four-index as `Auto` without one. Formulas and the
internal API: docs/cosx.md.

```cpp
o.jk = dusk::JKMethod::COSX;
o.cosx_grid_level = 1;        // 1..5: DUSK's DFT grid of that level, independent of grid_level (default 1)
o.cosx_overlap_fit = true;    // default
o.cosx_grid_schedule = true;  // default: early SCF iterations on a coarse grid, converged on cosx_grid_level
scf.set_aux_basis(dusk::load_basis(mol, "def2-universal-jkfit"));   // optional: RI-J
```

For HF, global and range-separated hybrids (both ranges in one pass over the grid), RHF and UHF; the SCF, second-order steps, stability
analysis and the response / TDDFT products all use the COSX K (response products without the overlap fit, which is
not self-adjoint: docs/cosx.md). Gradients and geometry optimisation with `cosx_overlap_fit = false` (since
2026-12-19; with the default fit `SCF::gradient` throws: the fitted K is not self-adjoint, its gradient would need a
Z-vector term). Frequencies (since 2026-12-19) by central differences of that gradient, `hessian_fd` or `dusk_cli
task=freq` with `cosx_overlap_fit=false` (no analytic Hessian; docs/cosx.md "Frequencies": B3LYP def2-SVP at level 2: water and NH3
within 0.1 cm^-1 of exact-K differences, alanine within 1.5 cm^-1 above 300 cm^-1 and 3.8 on its two lowest modes, at 4x
the exact-K FD time; a warning at level 1). The gradient carries the COSX error of the grid
(alanine HF def2-SVP, max |g - g(exact K)|: 1.6e-3 Eh/bohr at level 1, 2.2e-4 at level 2): for optimisations
`cosx_grid_level = 2` is the safer choice. Sucrose def2-SVP HF gradient: 45 s against 22 s four-index (16 threads). Not covered: MP2 / MPn / CC / local correlation refuse a COSX reference (as an RI one), the C interface has no COSX value.
`dusk_cli`: `jk=cosx`, `cosx_grid=`, `cosx_overlap_fit=`, `cosx_schedule=`.

Grid schedule (default on, as ORCA): from a cold start the SCF takes K from a coarse grid until its commutator is below
1e-4, then from the `cosx_grid_level` grid to convergence; the converged energy is that of the final grid alone (to the
SCF convergence), at about one iteration more. Warm starts use the
final grid throughout. Details: docs/cosx.md "Grid schedule".

Accuracy (E(COSX) - E(exact K), def2-SVP, four-index J): water HF 1.3e-6 / 2.5e-7 Eh at levels 1 / 2, B3LYP 4.7e-7 /
4.9e-8; alanine HF 8.6e-5 / 2.0e-7, B3LYP 1.7e-5 / 4.0e-8; sucrose HF 1.2e-4, B3LYP 2.7e-5 at level 1 (the largest
measured). The error is not monotonic in the level (alanine level 3: 4e-6). On pyscf's own sgX grid the energies equal
pyscf's to 3e-12 Eh (test "cosx: HF and B3LYP energies against pyscf sgx on its grid ...").

Cost: at def2-SVP/TZVP sizes COSX is SLOWER than RI-K. Sucrose def2-SVP HF, 16 threads on a shared 16-cpu node, 10
iterations each, n = 3, mean wall time [95 % interval]: RI-J + COSX 93.9 s [88.6, 99.2], RI-JK 10.3 s [9.3, 11.3],
integral-direct 91.3 s [78.7, 103.8], stored 102.2 s [92.0, 112.3], four-index (stored) J + COSX 207.9 s [143.8, 272.1];
alanine def2-TZVP (single runs) J/K build 7.8 s COSX, 0.27 s RI-JK, 10.8 s integral-direct. Most of the time is bite's
point-potential contraction (sucrose: 94 % of the K build). Use it where four-index or RI-K are not an option (e.g. RI-K
memory), not for speed at these sizes. Since 2026-12-19 (grid schedule, point pruning, K screening at 10 x
`integral_threshold`) RI-J + COSX takes 0.60 of that time on sucrose and 0.69 on alanine (ab.sh n = 5; docs/cosx.md
"Cost"), still well above RI-JK.

## 6. Effective core potentials

```cpp
#include <dusk/ecp.hpp>

dusk::SCF scf(mol, dusk::load_basis(mol, "def2-svp"));
scf.set_ecp(dusk::load_ecp(mol, "def2-svp"));   // before run(); a no-op for an all-electron basis
```

### Scalar relativity without ECPs: X2C (2026-12-18)

For all-electron bases, `Options::relativity = dusk::Relativity::X2C` replaces the one-electron Hamiltonian T + V by the
spin-free exact two-component one (sfX2C-1e), as pyscf's `scf.RHF(mol).sfx2c1e()` with its defaults: the basis is
decontracted (per atom and l one primitive per distinct exponent), the modified Dirac equation is solved there with
bite's `pnucp` integrals, and the decoupled electronic Hamiltonian is projected back onto the contracted functions.
J, K and XC stay non-relativistic; point nuclei; HF and any functional, restricted or unrestricted.

```cpp
const dusk::Molecule mol = dusk::read_xyz("hi.xyz");
dusk::Options opt;
opt.relativity = dusk::Relativity::X2C;
dusk::SCF scf(mol, dusk::load_basis(mol, "my-all-electron-basis.gbs"), opt);   // e.g. DZP-DKH, x2c-SVPall, dyall
dusk::Result r = scf.run();   // HI DZP-DKH HF: -7107.69563336 Eh (non-relativistic -6841.98593483)
```

- Use a basis made for relativistic all-electron work (DKH or X2C contractions); a non-relativistic contraction
  (cc-pVXZ, def2 without ECP) misses the contracted core. The bundled def2 files carry ECPs for Rb-Rn: X2C with ECP atoms
  is refused (`std::invalid_argument`, in either order of `set_ecp` and the option).
- Agreement with pyscf 2.15.1 `sfx2c1e()` (same basis file, HBr, AgH, HI; HF, PBE on matched converged grids, HI+ UHF):
  at most 3.4e-10 Eh. Tests "x2c: ..." (`tests/test_x2c.cpp`).
- Gradient, `optimize`, `hessian_fd` (2026-12-19): the X2C correction h_X2C - T - V is differentiated by central
  differences (step 1e-2 bohr, 6 natom rebuilds of the decoupling run in parallel; BITE has no derivative of `pnucp`),
  everything else analytically: <= 1.5e-8 Eh/bohr from pyscf's analytic sfx2c1e gradient (HBr, HI, CH3I; step study
  in docs/x2c.md). Cost: iodobenzene DZP-DKH (12 atoms) 0.7 s for the X2C term at 16 threads, against an SCF of 1.0 s.
  `hessian_analytic` refuses X2C.
- Not covered: no picture-change correction of properties
  (dipoles, densities on grids and Molden files are those of the transformed orbitals), external point charges and
  fields stay non-relativistic, the C API struct has no field for it.
- Cost: a dense eigenproblem of twice the number of decontracted functions, once per SCF object and change of geometry (HI in DZP-DKH: 53 contracted, 118 decontracted functions, a 236 x 236 eigenproblem).
- `light_speed` changes c, for tests: the rounding of the decoupling grows as c^2, so c far above 1e4 does not give the
  non-relativistic limit back (pyscf behaves the same; docs/x2c.md).
- `dusk_cli`: `relativity=x2c`, `light_speed=<c>`.

## 7. External fields and other perturbations

A perturbation adds `strength * E_p[D]` to the energy and its derivative to the Fock matrix. Built in:

```cpp
#include <dusk/perturbation.hpp>

auto f = scf.add_perturbation(dusk::electric_field(scf, {0, 0, 1}), 0.005);   // 0.005 a.u. along z
auto q = scf.add_perturbation(dusk::point_charges(scf, {{-0.8, {0, 0, 6.0}}}));  // charge, position (bohr)
auto v = scf.add_perturbation(dusk::one_electron_perturbation(V));             // E_p = Tr(D V)
scf.set_strength(f, 0.01);                                                     // change it between runs
```

Your own term, as a callback or as a class (`evaluate` gets the total AO density `D` and fills `F = dE_p/dD`):

```cpp
scf.add_perturbation(dusk::callback_perturbation([](const dusk::Matrix& D, dusk::Matrix& F) {
  F(0, 0) = D(0, 0);                     // E_p = D_00^2 / 2
  return 0.5 * D(0, 0) * D(0, 0);
}), 0.01);

struct MyTerm : dusk::Perturbation {
  double evaluate(const dusk::Matrix& D, dusk::Matrix& F) override { /* ... */ return 0.0; }
  // optional: response() for second-order convergence, save()/restore() for internal state
};
scf.add_perturbation(std::make_shared<MyTerm>(), 1.0);
```

Continuation in one strength, each point starting from the previous orbitals, with step halving on failure:

```cpp
auto points = dusk::scan(scf, f, /*start=*/0.0, /*step=*/0.002,
                         [](const dusk::ScanPoint& p) { return p.strength < 0.02; });
for (const auto& p : points) std::printf("%8.4f %18.10f\n", p.strength, p.result.energy);
```

`examples/field_scan.cpp` is a complete program around this.

### Implicit solvent (PCM, 2026-12-18)

A polarisable continuum around the molecule (C-PCM, IEF-PCM or COSMO with pyscf's SWIG surface; docs/pcm.md has the
model, the fields and what is not covered):

```cpp
dusk::Options o;
o.solvent.name = "water";                        // dusk::solvent_names(): 30 solvents; or o.solvent.eps = 35.7
o.solvent.model = dusk::SolventModel::IEFPCM;    // default CPCM
dusk::SCF scf(mol, basis, o);
dusk::Result r = scf.run();
r.components.at("solvent");                      // reaction-field energy, included in r.energy
dusk::Matrix g = scf.gradient(r);                // with the solvent
```

Works for RHF, UHF, RKS and UKS, with the second-order solver and the stability check (the term has its exact
response), and for the gradient. Energies agree with pyscf 2.15.1 to 1e-9 Eh or better, gradients to about 1e-8 Eh/bohr
(test entry `pcm`). The same term is available as a perturbation, `dusk::pcm(scf, solvent)` (`dusk/solvent.hpp`).
Default: no solvent, and every result is unchanged.

## 8. Correlated methods (MP2, MP3, MP4, CCSD, CCSD(T))

On a converged Hartree-Fock result with exact integrals (not RI), RHF or UHF (MP2 also on ROHF, energy only: "MP2 on an
ROHF reference" below):

```cpp
#include <dusk/mp2.hpp>
#include <dusk/cc.hpp>

dusk::SCF scf(mol, dusk::load_basis(mol, "def2-svp"));
dusk::Result hf = scf.run();

dusk::MP2Result m = dusk::mp2(scf, hf, {.frozen_core = 1});
m.e_total; m.e_corr; m.D_relaxed;           // relaxed density by default (MP2Options::relaxed)

dusk::CCResult c = dusk::cc(scf, hf, {.frozen_core = 1});
c.e_ccsd; c.e_triples; c.e_total; c.D;      // CCSD, (T), CCSD(T), unrelaxed CCSD density
```

`c.D` is the unrelaxed CCSD density (the orbital-relaxed ones: table below). For the unrelaxed CCSD(T) density ask for it:

```cpp
dusk::CCResult t = dusk::cc(scf, hf, {.frozen_core = 1, .triples_density = true});
t.D;                                        // unrelaxed CCSD(T) density (t.e_total is the CCSD(T) energy as before)
```

What "unrelaxed CCSD(T) density" means here: the Lambda equations are solved with the derivative of the (T) energy
with respect to the amplitudes as an extra source, and the density is the derivative of E_CCSD + E_(T) + Lambda *
residual with respect to the Fock matrix with the orbitals held fixed. E_(T) is the orbital-invariant (T): the usual
canonical formula evaluated in the semicanonical basis, the one that diagonalises the occupied-occupied and the
virtual-virtual blocks of the Fock matrix. Like the CCSD energy it does not change when the occupied orbitals are
rotated among themselves or the virtual ones among themselves, so it is a function of the Hamiltonian alone, and the
response of the CCSD(T) energy to a one-electron operator at fixed orbitals is its derivative. That derivative has,
besides the diagonal (the triples denominator) and the occupied-virtual block (f_ia in the disconnected triples),
occupied-occupied and virtual-virtual off-diagonal (T) elements. This is the density of pyscf's
`ccsd_t_rdm_slow` / `uccsd_t_rdm` with `for_grad=True` and of ORCA's `AUTOCI-CCSD(T)` unrelaxed density (water
cc-pVDZ: natural occupations within 6e-7 of ORCA 6.1), the density of analytic CCSD(T) gradients. Before issue #46
dusk dropped the off-diagonal blocks (pyscf `for_grad=False`): that is the derivative of the canonical formula with
the Fock diagonal, which is not invariant to those rotations; the natural occupations differ by up to 1.1e-4 (water
cc-pVDZ; the smallest one 1.26e-4 instead of 4.8e-5). It is still available with `.triples_semicanonical = false`
(`tools/check_cc_t_invariance.py` shows by finite differences that each density is the derivative of its own (T)
energy: 3e-12 for both, while they differ by 2.6e-5 to 2.0e-4 in Tr(D V)). There is no orbital response:
this is not the orbital-relaxed density, and its dipole is not the derivative of the CCSD(T) energy in a real
electric field (that derivative also contains the response of the Hartree-Fock orbitals). It is the derivative for a
one-electron operator that is added after the SCF with the orbitals kept
(`CCOptions::frozen_orbital_perturbation`, a symmetric AO matrix; this is how the tests check the density by finite
differences; the perturbed (T) is evaluated in the semicanonical basis of f + V). RHF and UHF, with or without frozen
core; frozen-core orbitals keep occupation 1. An RHF reference runs the closed-shell (spin-adapted) CCSD and Lambda
equations with the (T) derivatives typed for spatial orbitals (since 2026-12-20; same density as the spin-orbital route
to 1.3e-12, test "cc: closed-shell CCSD(T) unrelaxed density equals the spin-orbital route (frozen core too)"); a UHF
reference runs the spin-blocked CCSD and Lambda equations, with the (T) energy and its derivatives from the
spin-orbital formula on t1, t2 and the (T) integral slices assembled from the spin blocks (since 2026-12-20; same
density as the spin-orbital route to 6.4e-13, test "cc: UHF CCSD(T) unrelaxed density through the spin-blocked route
equals the spin-orbital one (frozen core too)"; memory and timings below); `spin_adapted = false` and
`frozen_orbital_perturbation` run the spin-orbital equations on full spin-orbital tensors. `triples_density` without
`triples` and `density` throws `std::invalid_argument`. Cost: the (T)
step does about twice the matrix products of the (T) energy per occupied triple and, for the occupied-occupied block,
a second pass over the triples (see "Memory of the CCSD(T) density" below), and the Lambda equations are those of the
CCSD density with a constant extra term. RHF, def2-SVP, all electrons, 8 threads, default `memory_mb`, CCSD(T) density
against CCSD density + (T) energy: CH3CHO 2.4 s, 1.05 GB against 1.7 s, 0.37 GB (spin-orbital route before
2026-12-20: 109 s, 5.1 GB); benzene 68 s, 3.7 GB against 31 s, 3.1 GB (spin-orbital: not done in 110 min, >= 44.5 GB); alanine 117 s, 4.2 GB against 68 s, 4.2 GB.

Which coupled-cluster density is which:

| Density | Options | Tr(D V) is the derivative of the energy when x V is ... |
|---|---|---|
| `c.D`, unrelaxed CCSD | default | added after the SCF, orbitals kept (`frozen_orbital_perturbation`) |
| `c.D`, unrelaxed CCSD(T) | `triples_density` | the same, for the CCSD(T) energy |
| `c.D_relaxed`, relaxed CCSD | `relaxed_density` | in the Hamiltonian during the SCF (a real field): dE_CCSD/dx |
| `c.D_relaxed`, relaxed CCSD(T) | `relaxed_density` and `triples_density` | the same, for the CCSD(T) energy |

#### Memory of the CCSD(T) density (2026-12-04)

The occupied-occupied (T) block needs every triple again after the energy loop. While 2 o^3 v^3 / 6 doubles (o, v the
active occupied and virtual spin orbitals) fit `Options::memory_mb` less what the spin-orbital path holds at that point
(integral blocks, amplitudes, the tape, the (T) slices and derivatives; not the SCF's own stored integrals), they are
kept from that loop; otherwise each triple is computed three more times (one line at verbosity >= 1;
`CCResult::triples_kept` says which ran). Both give the same density to rounding. On the closed-shell route (RHF) the
same rule holds with o, v the active occupied and virtual spatial orbitals and 2 v^3 doubles for each of the
o (o + 1) (o + 2) / 6 triples i <= j <= k: CH3CHO def2-SVP 0.73 GB (kept at the default `memory_mb`), benzene 22.8 GB
(recomputed: the (T) part takes 46 s instead of 10 s for the (T) energy alone, peak 3.7 GB). There, when the triples
are recomputed, the pass over the occupied block also does the work of the first loop (each triple is built three
times), over batches of pairs (j, k) whose rows (16 o v^3 bytes per pair) take what `memory_mb` leaves. Water dimer cc-pVDZ, 2 frozen: 3.9 GB
kept (peak 1.6 -> 4.9 GB), the (T) step
0.57 [0.34, 0.79] of its old time (n = 5, `docs/performance.md`). Lower `memory_mb` to trade the memory for time.

On the spin-blocked route (UHF) the (T) step is that of the spin-orbital route (same keep rule, o and v spin orbitals),
on spin-orbital copies of t1, t2, <ij||ab> and the (T) slices, with the matrix products restricted to the spin blocks
that are not zero. It holds at least 8 (3 o v^3 + 5 o^2 v^2 + o^3 v) bytes (the slices of <ei||bc>, the rows of t and
z over every occupied spin orbital for the occupied block, t2-sized copies and derivatives; 11/8 o v^3 instead of
3 o v^3 with `triples_semicanonical = false`). This is checked before any integral as for the relaxed density: above
`memory_mb` a note at verbosity >= 1, above twice `memory_mb` `std::runtime_error` (allyl def2-SVP: 1.0 GB, at the
default `memory_mb` 8000 the triples are recomputed; NO2: kept). UHF, def2-SVP, all electrons, 16 threads, default
`memory_mb`, `dusk_post <xyz> def2-svp uhf 2 cc 0 new T` (bench/geom), wall and peak RSS, spin-blocked route against
the spin-orbital route of before 2026-12-20 (same node, alternating, n = 3): allyl 78 s, 3.1 GB against 205 s, 6.8 GB;
NO2 15 s, 7.0 GB (triples kept) against 32 s, 8.1 GB; 1-methylallyl 628 s, 6.8 GB (n = 1) against not done in 51 min, >= 16.9 GB (its (T) step on about one core:
the spin-orbital route held more than `memory_mb`, leaving no room for further threads). The (T)
step is most of it (allyl 64 of 78 s; its occupied-block pass recomputes every triple three times when they are not
kept); allyl on one thread 285 s, 1.7 GB.

```cpp
dusk::CCResult r = dusk::cc(scf, hf, {.frozen_core = 1, .triples_density = true, .relaxed_density = true});
r.D;          // unrelaxed CCSD(T) density
r.D_relaxed;  // orbital-relaxed CCSD(T) density: its dipole is the finite-field derivative of r.e_total
```

The relaxed density is the one a finite-field calculation reproduces: put a small homogeneous field into the SCF
(`electric_field`, `SCF::set_strength`), rerun SCF and `cc`, and the central difference of the total energy is the
dipole of `D_relaxed`, not of `D` (water in def2-SVP: the unrelaxed CCSD dipole is off by 1.9e-3 a.u., the unrelaxed
CCSD(T) one by 1e-4). It contains the response of the Hartree-Fock orbitals (one Z-vector / CPHF solve as for the
relaxed MP2 density), with a frozen core also the rotations between core and correlated occupied orbitals. The
orbital-invariant (T) needs nothing for the rotations among occupied and among virtual orbitals; with
`.triples_semicanonical = false` those are fixed by the canonical conditions instead, and the relaxed density comes out
the same either way (test "cc: relaxed-density triples is the same for the invariant and the canonical (T) density"). RHF and UHF, with or without frozen core. Relaxed CCSD on an RHF reference
runs the closed-shell (spin-adapted) equations since 2026-12-20, its Z-vector from AO J/K builds, and so does relaxed
CCSD(T) (`triples_density`) since AA4; a UHF reference takes CCSD, (T) and Lambda from the spin-blocked equations and
the pieces of the orbital response from one spin-blocked reverse pass too (AC1, AE1, 2026-12-20, below), and `spin_adapted = false` runs the
spin-orbital equations throughout (all routes give the same density: 2e-13 for water def2-SVP, CCSD(T) 6.4e-13; tests "cc: closed-shell relaxed CCSD density
equals the spin-orbital route (frozen core too)" and "cc: closed-shell relaxed CCSD(T) density equals the spin-orbital
route (frozen core too)"; against pyscf's relaxed CCSD density (`pyscf.grad.ccsd`) test "cc: closed-shell relaxed CCSD
density equals pyscf's (water, frozen core 0 and 1)", CH3CHO in slow-cc). Checked against central differences of the energy in a field
(steps 4e-3 and 2e-3 a.u., Richardson): water RHF and OH UHF in def2-SVP agree to 2e-9 a.u. for CCSD and CCSD(T).
`relaxed_density` without `density`, or together with `frozen_orbital_perturbation`, throws `std::invalid_argument`.
With `.triples_semicanonical = false`, two orbitals of one spin that are degenerate within 1e-6 Eh are only accepted
when the (T) energy is stationary for their rotation (degeneracy by symmetry in a totally symmetric state); otherwise
`std::runtime_error`. The default has no such limit.
Closed-shell route (RHF reference, relaxed CCSD; since 2026-12-20): one more reverse pass over one residual of the
spin-adapted equations with the integrals differentiable ((ac|bd) enters only as two o^2 v^2 factors), W from the
integrals with one general index (in memory or on disk, `MOBlock`, a few indices at a time), and the Z-vector from AO
J/K builds (no MO integral array). Estimate, with o, v the active occupied and virtual spatial orbitals: 8 (5 o v^3 +
60 o^2 v^2 + 4 o^3 v + 2 o^4) bytes plus a chunk of at most 256 MB, only what cannot go to disk; with `spill = Never` also the packed
(ac|bd) and (ia|bc), about v^4/8 + o v^3/2 doubles (CH3CHO def2-SVP 391,
benzene 1597, alanine 2182 MB), with the same rule (refused above twice `memory_mb`, test "cc: closed-shell relaxed
density that exceeds memory_mb is refused before the CC iterations"). The CCSD part plans its blocks and pool within
`memory_mb` less what the relaxed pass adds, and the heap is trimmed between the stages, so the peak stays within
max(estimate, `memory_mb`) + 0.38 GB, 0.20-0.23 GB of which is the process with its SCF object (peak RSS, def2-SVP,
chemical core frozen, 16 threads, memory_mb = estimate / half of it / default 8000: CH3CHO 424 / 424 / 458 MB;
benzene 1909 / 1833 / 3844 MB, 70 / 75 / 15 s; alanine 2562 / 2498 / 4646 MB, 98 / 119 / 32 s; the same density to
8e-14 at every memory_mb; test "cc: closed-shell relaxed CCSD density on one thread and with the blocks on disk equals
the default run"). Spin-orbital route before -> closed-shell route at the default memory_mb (`dusk_post ... cc <nfc>
so|new r`): water 0.34 GB, 0.7 s -> 0.05 GB, 0.1 s; CH3CHO 4.96 GB, 24 s -> 0.46 GB, 3 s; benzene 43.5 GB, 548 s
(memory_mb 45000; refused at the default) -> 3.8 GB, 15 s; alanine 54.3 GB, 1196 s (memory_mb 57000) -> 4.6 GB, 32 s.
Relaxed CCSD(T) on the closed-shell route (RHF, since AA4, 2026-12-20): the CCSD(T) density of AA1 (Lambda with the (T)
source) plus the derivatives of the closed-shell (T) energy with respect to (ia|bc), (ia|jk) and (ia|jb), which start
the derivative blocks of the relaxed pass, and its Fock derivatives in gamma; with `triples_semicanonical = false` the
occupied-occupied and virtual-virtual rotations are fixed in the closed-shell Z-vector step as on the spin-orbital route
(the same density either way). The adjoint in the integrals doubles the adjoint work of the (T) step (12 more matrix products
per occupied triple); while it runs, each further thread holds its own copy of the (ia|bc) derivative (o v^3), within what
`memory_mb` leaves. Estimate: the CCSD one plus 8 (2 o^2 v^2 + 2 o^3 v) bytes (CH3CHO, benzene, alanine def2-SVP, all
electrons: 483, 2729, 3541 MB). Peak RSS and wall, all electrons, 8 threads, default `memory_mb` (`dusk_post ... cc 0
so|new Tr`, median of 3): CH3CHO 6.2 GB, 195 s (spin-orbital route, n = 1) -> 1.09 GB, 3.1 s; benzene 4.27 GB, 86 s
(spin-orbital: estimate 72 GB, refused); alanine 5.01 GB, 148 s (spin-orbital: 90 GB, refused). At memory_mb = the
estimate / half of it: CH3CHO 488 / 396 MB, benzene 3154 / 3020 MB, alanine 3785 / 3722 MB; benzene at its estimate
is 0.43 GB above it, from the (T) step, which plans its threads and rows within all of `memory_mb` (as the unrelaxed
CCSD(T) density does).
UHF route (AC1, AE1, 2026-12-20): CCSD, (T) and Lambda from the spin-blocked equations of the unrelaxed density
(cc_uhf.cpp; with `triples_density` the (T) step of the unrelaxed UHF CCSD(T) density, which then also differentiates
with respect to <ei||bc>, <ma||jk>, <ij||ab>), every integral spin block in memory and differentiable in one more
reverse pass at the converged lambda (stage `cc_lambda`); then, with the tape given back, the MO integrals of the three
spin pairs are made and W is built from the derivatives of the stored spin blocks and of the (T) step (cut into spin
blocks), each contracted with the integrals of one general index cut from them a few orbitals at a time (at most 256
MB; stage `cc_relaxed_w`); the Z-vector is that of the spin-orbital route (below). No spin-orbital t, lambda, integral
block or derivative of the CCSD part is built; the (T) step keeps its spin-orbital slices and derivatives (o v^3) and
plans its kept triples and threads within all of `memory_mb`, so at the default `memory_mb` a relaxed CCSD(T) peak
stays near `memory_mb`. Estimate (o_s, v_s the active occupied and virtual orbitals of spin s, N = nmo, S the
elements of the stored integral spin blocks, T2 = o_a^2 v_a^2 + o_b^2 v_b^2 + o_a o_b v_a v_b): 8 max(3 S + 60 T2,
S + 3 N^4 + the largest block) bytes + 256 MB, for CCSD(T) plus what the (T) step holds and 8 (o v^3 + o^2 v^2 + o^3 v
+ the largest block) bytes (o, v spin orbitals); refused above twice `memory_mb` as before (test "cc: UHF relaxed
density on the spin blocks that exceeds memory_mb is refused before the CC iterations"). Same density as
`spin_adapted = false` to <= 3.3e-13 (CH3, CH2 triplet, OH def2-SVP, CCSD and CCSD(T), frozen core 0 and 1,
amplitudes converged to 1e-12; NO2 within the test's 1e-10; tests "cc: UHF relaxed CCSD density from spin-blocked amplitudes equals the spin-orbital
route (frozen core too)", its CCSD(T) twin, NO2 in slow-cc) and as the AC1 route (spin-orbital reverse pass) to <=
9.3e-16 (allyl, 1-methylallyl); 1 against 16 threads 3.3e-16 (allyl CCSD; test "cc: UHF relaxed CCSD(T) density on
the spin blocks on one thread equals the default run"). The field-derivative tests of OH and CH3 UHF run this route
(OH STO-3G, frozen core: 5.1e-11 a.u., CCSD and CCSD(T)). Memory and time, def2-SVP, all electrons, 16 threads
(`dusk_post ... uhf 2 cc 0 new dr|Tr`; before = AC1, after = AE1; default `memory_mb` 8000 columns: both arms in one
job, mean of 2; peak RSS / wall):

| case | estimate before -> after | before | after | after, memory_mb = estimate / half of it |
|---|---|---|---|---|
| NO2 CCSD | 1744 -> 631 MB | 1.77 GB / 5.1 s | 0.45 GB / 4.4 s | |
| NO2 CCSD(T) | 1975 -> 898 MB | 7.79 GB / 12.4 s | 7.80 GB / 11.5 s | 0.88 GB / 21 s |
| allyl CCSD | 7587 -> 2172 MB | 7.26 GB / 16.7 s | 1.83 GB / 11.9 s | 1.83 / 1.70 GB, 14 s |
| allyl CCSD(T) | 8767 -> 3525 MB | 7.46 GB / 76.8 s | 7.45 GB / 72.0 s | 2.80 GB / 116 s |
| 1-methylallyl CCSD | 25157 -> 6752 MB | refused; 23.95 GB / 67.9 s at 27000 | 5.89 GB / 58 s; 5.93 GB / 49.3 s at 27000 | 5.90 / 5.23 GB, 59 / 53 s |
| 1-methylallyl CCSD(T) | 29152 -> 11335 MB | refused; 25.4 GB / 344 s at 27000 | 6.78 GB / 1452 s (the (T) step recomputes its triples on fewer threads); 25.5 GB / 410 s at 27000 (other node) | 9.13 GB / 840 s (the (T) step recomputes its triples: 782 s of it) |

Before AE1 (AC1) the converged t and lambda were written into spin-orbital tensors and one spin-orbital residual was
recorded for the reverse pass, so memory and estimate were those of the spin-orbital route.
Spin-orbital route (UHF with `spin_adapted = false`; the orbital response of the UHF route): cost on top of the unrelaxed density: one more reverse pass that also differentiates with respect to the integrals
(derivatives as large as the spin-orbital integral blocks), plus a Z-vector solve; the symmetrised two-particle
derivative and the integrals with one general index are built for a few indices at a time (at most 256 MB, never as
(2 nmo)^4 arrays, since 2026-12-19). Memory: with o, v the active occupied and virtual spin orbitals, about
8 (nmo^4 [3 nmo^4 for UHF] + 2 (v^4 + 3 o v^3 + 3 o^2 v^2 + 3 o^3 v + o^4) + 56 o^2 v^2) bytes, for CCSD(T) plus
8 (4 o v^3 + 2 o^3 v + 4 o^2 v^2 + o^3); what the SCF object holds and about 0.3 GB of process overhead come on top
(measured peaks at memory_mb = estimate: within that, docs/CHANGES.md). When that exceeds twice `Options::memory_mb`,
`cc` throws `std::runtime_error` before any integral, naming the `memory_mb` it needs; between once and twice it runs
with a note (verbosity >= 1), the tape's buffer pool off and the (T) part on fewer threads, so `memory_mb` is a budget the
relaxed route may overrun up to twice, not a hard limit (NoSpherA2 passes half of the available memory as `memory_mb`;
test "cc: relaxed density that exceeds memory_mb is refused before the CC iterations"). Earlier measured peak RSS (def2-SVP,
chemical core frozen, 16 threads, `dusk_post ... cc <nfc> new r|Tr`): CH3CHO CCSD 7.8 -> 5.0 GB (estimate 4.2 GB), CCSD(T)
8.5 -> 6.9 GB (estimate 4.5 GB; the (T) threads use what memory_mb leaves), benzene CCSD 74.0 -> 45.2 GB at memory_mb
40000 (estimate 43.5 GB; default 8000: refused after the SCF), alanine CCSD 90.6 -> 57.4 GB at memory_mb 55500
(estimate 55.5 GB; the pool takes up to half of what memory_mb leaves); densities unchanged
(<= 2.2e-16). The water def2-SVP test (four energy and two relaxed-density runs) takes 8 s on 2 threads. For a degenerate open-shell state (OH is 2-Pi) only a field that keeps the state apart from
its partner gives a derivative at all (along the bond).

All MO integrals are kept in memory (nmo^4 numbers), so these are for small molecules. A restricted reference runs
closed-shell coupled-cluster equations: CCSD(T) with the density takes 0.2 s for water and 6 s for CH3F in
def2-TZVP (43 and 80 basis functions, 2 threads). An unrestricted reference runs the equations per spin block and
costs several times more for the same size (CH3, 49 functions: 1.6 s, 0.3 GB). `CCOptions::spin_adapted = false`
runs the spin-orbital equations on full spin-orbital tensors for either reference (CH3: 9.8 s, 1.5 GB); it exists
as a cross-check. (T) uses `Options::threads` on both default paths. Densities are AO spin densities, both spins
stored.

#### Speed of MP2, MPn and coupled cluster (issue #12, 2026-12-05)

Nothing to set: the same calls, the same numbers (energies within 1e-12 Eh of the earlier code). Against main 4ccd8a4
on a loaded 32-core Windows machine, n = 5 interleaved pairs (`docs/performance.md`): relaxed MP2 of benzene def2-SVP
(114 functions) 2.4 times faster on 1 thread and 4.2 on 8; MP4 of the water dimer 2.3 and 6.4 (its triples now use all
threads); closed-shell CCSD(T) with the density 1.5 to 2.2; UHF CCSD(T) with the density 1.3 to 2.1; MP3 1.1. With a
small `Options::memory_mb` (integral blocks on disk or streamed) 1.05 to 1.5, since the disk passes did not change.
The ladder keeps (ac|bd) with every value once (an eighth of that block; alpha-beta a quarter; with enough `memory_mb` the
unpacked halves of its two parts instead, a quarter, which saves the unpacking in each iteration) and unpacks its parts
symmetric and antisymmetric in (c, d) in blocks. Some runs peak higher than before (benzene CCSD(T) 3.0 -> 3.4 GB): tensors freed during `cc()` and `mpn()` are
kept for reuse until the call returns; `memory_mb` does not count them. The (T) part of the CCSD(T) density
(`CCOptions::triples_density`) runs on as many threads as `memory_mb` leaves room for, each thread after the first
holding a copy of the derivative tensors: with a `memory_mb` below what `cc()` already holds it runs on one thread
(on the closed-shell route one line at verbosity >= 1 when it runs on fewer threads than asked; CH3CHO def2-SVP: 3.4 times faster than before at 8 threads with the default `memory_mb`).

### Localised orbitals and local correlation (issue #10)

```cpp
#include <dusk/local.hpp>

dusk::LocalizedOrbitals l = dusk::localize_occupied(scf, hf, {.method = dusk::Localization::Boys, .frozen_core = 1});
l.C;  l.U;  l.functional;  l.centroid;  l.spread;  l.charges;   // frozen core first (canonical), then the localised orbitals

dusk::LocalCorrelationResult r = dusk::local_correlation(scf, hf, {.frozen_core = 1, .lno_threshold = 1e-6, .ccsd = true});
r.e_mp2;  r.e_ccsd;  r.e_ccsd_corrected;  r.n_lno;               // correlation energies (no e_hf added)
```

Localisation (Foster-Boys or Pipek-Mezey with Mulliken charges) works on any closed-shell restricted result. The local
correlation is cluster-in-molecule with local natural orbitals: one MP2 (and CCSD) calculation per localised orbital
in the space of all active occupied orbitals plus that orbital's natural orbitals with occupation >= `lno_threshold`.
`lno_threshold = 0` reproduces canonical MP2 and CCSD exactly (that is what the tests check). Two cluster thresholds
(both 0 = off by default): `pair_threshold` (Eh) keeps in the cluster of orbital i only the occupied orbitals j with
local MP2 pair energy |e_ij + e_ji| above it (the weak pairs enter `e_ccsd_corrected` at the MP2 level);
`domain_threshold` projects each cluster onto the basis functions of the atoms on which one of its occupied orbitals
has a Mulliken population above it and computes the cluster integrals in that smaller basis. `r.n_occ`, `r.n_bf`,
`r.n_atoms` report the cluster sizes. At the sizes this code can reach (n-alkanes up to C6, def2-SVP, exact four-index
integrals) it is NOT faster than `dusk::cc` (tables in `docs/HANDOVER.md`, "Local correlation"). Hartree-Fock with
exact integrals only; DFT and RI references throw `std::invalid_argument`. `triples = true` (with `ccsd`) adds a (T)
per cluster, `r.e_triples` (not MP2-corrected); without truncation it equals the canonical (T).

When local correlation pays: only when the clusters are clearly smaller than the molecule. With the defaults
(`pair_threshold = 0`, `domain_threshold = 0`, which NoSpherA2's `ccsd_local` keeps) every cluster holds all active
occupied orbitals and the whole basis, and only the virtual space is cut (`lno_threshold`); the run is then slower than
`dusk::cc`, and the verbosity-1 line "local correlation gains nothing here ..." (`r.clusters_untruncated`) says so
(clusters average >= 90 % of both the active occupied orbitals and the basis functions; closed shell with `ccsd`). Measured
(8 threads, unrelaxed CCSD densities, lno 1e-6; wall time, canonical = `dusk::cc` energy run, no density):
alanine def2-SVP (18 active occupied, 119 basis functions): local 147 s, canonical density 57 s; `pair_threshold` 1e-5 /
1e-4: 157 / 159 s (clusters 18 / 14.9 occupied); `domain_threshold` 0.02 adds a 13 s projection and takes 226 s (the
clusters still span all 13 atoms, 119 functions). `domain_threshold` alone never shortens a cluster, it needs a
`pair_threshold` that drops orbitals first. Cyclic water trimer def2-SVP: local 18.8 s, with `pair_threshold` 1e-4 9.8 s
(8.5 of 12 occupied; the correlation energy moves by 2e-4 Eh), canonical CCSD 1.7 s. Use `dusk::cc` (NoSpherA2: `-occ`
with `ccsd`, not `ccsd_local`) at these sizes; the defaults stay because a change would change NoSpherA2's densities.
Raw numbers: `bench/20261220-ab5` and `bench/20261220-scout7-local` on the cluster.

Unrelaxed densities (closed shell, exact integrals; `density = true`, default off):

```cpp
dusk::LocalCorrelationResult r = dusk::local_correlation(scf, hf, {.frozen_core = 1, .lno_threshold = 1e-6, .ccsd = true,
                                                                   .density = true});
r.D_mp2;  r.D_ccsd;   // AO spin densities (alpha, beta; equal), HF part included, like MP2Result::D_unrelaxed / CCResult::D
```

Each cluster contributes the derivative of its MP2 / CCSD Lagrangian with respect to the Fock matrix with the first
occupied index of the Lagrange multipliers projected on its central localised orbital; the shares are added on top of
the HF density. Without truncation the result is the canonical unrelaxed density of `dusk::mp2` / `dusk::cc` (tests:
largest element 4e-16 (water) / 7e-16 (water dimer)); the electron count is exact also with truncation (every share is
traceless). With truncation the occupied-virtual block of the CCSD density converges much more slowly with
`lno_threshold` than the other blocks (water dimer, lno 1e-6: 7.5e-4 against 2e-5; dipole off by 1.1e-3 au), so CCSD
dipoles need tight LNO thresholds. This is truncation error in the singles (t1 and Lambda1), not a bug: water dimer,
def2-SVP, dipole error 4.1e-3, 1.5e-3, 1.1e-3, 1.6e-4, 2.0e-5 au for `lno_threshold` 1e-4 to 1e-8.
Experimental, default off: `density_singles_correction = true` (with `density`) additionally fills `r.D_ccsd_corrected`;
`r.D_ccsd` and all energies are unchanged. Water dimer dipole error 1.13e-3 -> 2.8e-4 au at lno 1e-6 and
1.55e-4 -> 4.2e-5 at 1e-7, but worse at some loose thresholds (water, lno 1e-5: 2.0e-4 -> 1.2e-3 au); details in
`docs/HANDOVER.md`, "Local correlation". Not with `aux_basis` or open shell (`std::invalid_argument`). No (T) density.

Open-shell (UHF) references (`open_shell = true`, default off; without it a UHF reference throws as before):

```cpp
dusk::LocalizedOrbitals la = dusk::localize_occupied(scf, uhf, {.frozen_core = 1, .spin = 0});   // alpha; .spin = 1: beta
dusk::LocalCorrelationResult r = dusk::local_correlation(scf, uhf, {.frozen_core = 1, .lno_threshold = 1e-6, .ccsd = true,
                                                                    .triples = true, .open_shell = true});
r.lmo_spin;  r.orbitals;  r.orbitals_beta;   // per-cluster vectors run over the localised spin orbitals, alpha first
```

Alpha and beta occupied orbitals are localised separately; there is one cluster per localised spin orbital with the
LNOs of both spins and the spin-orbital CCSD / (T) equations of `dusk::cc`. Without truncation it reproduces the
canonical UHF MP2 / CCSD / (T) (tests: OH and CH3, def2-SVP, below 2e-16 Eh). Spin-orbital LNO occupations are
smaller than the closed-shell ones, so the same `lno_threshold` keeps fewer LNOs (CH3, lno 1e-5: 29 of 49 per
cluster, CCSD(T) with MP2 correction 0.3 mEh off). `aux_basis` works (all integrals fitted); `domain_threshold > 0` and
`density` throw. Small molecules only: every cluster builds all of its antisymmetrised integrals ((2n)^4 memory).
Localisation takes a second-order step when the Jacobi sweeps stall at a saddle point, so it ends on a true maximum
(this fixed Foster-Boys on the OH alpha orbitals). OH alpha and beta Boys and Pipek-Mezey agree with pyscf within
1.9e-9.

Density fitting of the correlation integrals (the reference stays an exact-integral RHF):

```cpp
#include <dusk/df_corr.hpp>

bite::Basis aux = dusk::load_basis(mol, "def2-svp-rifit");
dusk::DFCorrelationResult d = dusk::df_correlation(scf, hf, {.aux_basis = &aux, .frozen_core = 1, .ccsd = true, .triples = true});
d.e_mp2;  d.e_ccsd;  d.e_triples;                                  // canonical RI-MP2, DF-CCSD, DF-(T)
dusk::DFCorrelationResult dd = dusk::df_correlation(scf, hf, {.aux_basis = &aux, .frozen_core = 1, .ccsd = true, .density = true});
dd.D[0];  dd.D[1];                                                  // unrelaxed DF-CCSD AO densities (alpha, beta)
dusk::LocalCorrelationResult r = dusk::local_correlation(scf, hf, {.frozen_core = 1, .ccsd = true, .aux_basis = &aux});
```

`df_correlation` fits every (pq|rs) with the Coulomb metric; with the same auxiliary basis it gives pyscf's DF-MP2 /
DF-CCSD / DF-(T) (tests: within 3e-11 Eh). DF-CCSD still builds all n^4 fitted integrals (the n^4 / (2n)^4 array
is held while the solver runs: no memory saving over `cc`, which keeps v^4 and may spill it; see CHANGES.md 2026-12-19). Energy-only DF-CCSD / (T) follows the same `memory_mb` rule as the density, checked before any integral: refused above twice `memory_mb` (the message names the `memory_mb` that suffices and `cc()` as the low-memory alternative), a note at `verbosity` >= 1 between once and twice (alanine def2-SVP: 3.97 GB estimated, 3.90 GB peak).
`DFCorrelationOptions::density = true` (with `ccsd`, without `triples`) adds the unrelaxed DF-CCSD one-particle density
`DFCorrelationResult::D` (AO, alpha/beta, HF occupations and frozen core as `CCResult::D`) from the Lambda equations on the
same fitted integrals: RHF (spin-adapted) and, with `open_shell`, UHF (spin-orbital); no MP2, (T) or orbital-relaxed
fitted density. Against pyscf's `dfccsd.RCCSD` / `dfuccsd.UCCSD` `make_rdm1` with the same auxiliary basis (water,
NH3, UHF NH3+ def2-SVP; test_df_cc_density.cpp): natural occupations, dipole and Tr(D h) within 1e-8.
The density has no disk route: it estimates its memory before any integral (all fitted integrals, the solver's blocks,
amplitudes and multipliers; alanine def2-TZVP 42.7 GB, 45 GB measured) and, as cc()'s relaxed density, is refused
above twice `Options::memory_mb` (the message names the memory_mb it needs) and runs with a note (verbosity >= 1)
between once and twice. Larger cases: `cc` with exact integrals, which spills (ac|bd) to disk.
`LocalCorrelationOptions::aux_basis` fits the full-molecule (ia|jb) and every cluster; with `domain_threshold` a
cluster is fitted with the auxiliary functions on its domain atoms only. Zero thresholds give `df_correlation`'s
numbers. `DFCorrelationOptions::open_shell = true` accepts a UHF reference: fitted UMP2 and spin-orbital DF-CCSD /
DF-(T) (against pyscf's dfump2 / dfuccsd with the same auxiliary basis: within 5.2e-11 Eh for OH and CH3).
RI-MP2 with the relaxed density is `mp2` with `MP2Options::aux_basis` (next section).

### RI-MP2 with the relaxed density (`MP2Options::aux_basis`, 2026-12-19)

`mp2` with an auxiliary basis is RI-MP2: energy, unrelaxed and relaxed density of the fitted MP2 energy.

```cpp
bite::Basis ri = dusk::load_basis(mol, "def2-svp-rifit");     // an RI/C set (def2-tzvp-rifit, ...); kept alive during the call
dusk::MP2Result m = dusk::mp2(scf, hf, {.frozen_core = 1, .aux_basis = &ri});
m.e_corr; m.D_relaxed;                                         // RI-MP2 energy and its relaxed density
```

- Every (pq|rs) of the amplitudes and of the MP2 Lagrangian is fitted, sum_P B_pq^P B_rs^P with the Coulomb metric (the
  MP2 energy of `df_correlation` is the same routine, `src/post/ri_mp2.cpp`). The Z-vector equations and the Fock response
  G[P] use the SCF's own J/K, so the density is the derivative of the computed energy also on an RI-JK
  Hartree-Fock reference (water, OH: 1e-9 au in the dipole against the finite field). COSX is accepted too; its response
  uses the self-adjoint K without the overlap fit, so the dipole is off by 2.5e-5 (water) to 3e-4 au (alanine def2-SVP 2.3e-4, TiO2 3.1e-4). Both since 2026-12-29; exact
  MP2 still needs an exact reference. With exact J/K this is the
  density of pyscf's `dfmp2_native` / `dfump2_native` `make_rdm1(relaxed=True)`: with the same basis files within
  5e-9 per AO element and 1.5e-8 au in the dipole (water, NH3, alanine RHF, NH2 UHF, def2-SVP / def2-svp-rifit, with
  and without frozen core), and its dipole is the field derivative of the RI-MP2 energy (water RHF, OH UHF: 2.2e-9 au
  from a Richardson-extrapolated finite difference). Tests: test_mp2 "RI-MP2 relaxed density is the field derivative
  of the RI-MP2 energy (RHF, UHF, frozen core)", "RI-MP2 relaxed density and energy equal pyscf's DF-MP2 (water and NH3
  RHF, NH2 UHF, frozen core)", "slow-mp2: RI-MP2 relaxed density of alanine def2-SVP (frozen core) equals pyscf's DF-MP2".
- Cost: every pair of occupied orbitals once, about 3 o^2 v^2 naux operations with the density and 1 without. Off-diagonal
  elements of the density come from the Lagrangian divided by the orbital-energy difference. Memory: the half-transformed
  integrals (o n naux doubles, one spin at a time), B_ia and Gamma (o v naux each, single precision with
  `ri_mixed_precision`), blocks of three-index integrals of at most 512 MB, and v^2 per thread; no n^2 naux tensor and no
  disk. Above `memory_mb` it runs over the limit with a verbosity-1 note, above 2 x `memory_mb` it is refused with
  `std::runtime_error` naming the size.
- The Z-vector stops at a relative residual of 10 x `convergence.commutator`, within 1e-9 .. 1e-5. On an RI-JK reference
  it takes K in the occupied columns only, and with `xc_coarse_level` its inner steps see the XC kernel on that grid; the
  residual that decides is on the full one. Exact-integral Hartree-Fock references are solved to 1e-11 as before.
- With `ri_mixed_precision` the amplitudes, Gamma and the Z-vector's K are single precision: against double 1e-9 to 8e-9 Eh
  and, largest AO density element, 3e-7 (C40H56O4 def2-SVP) to 5e-6 (sucrose def2-TZVP; rms 4e-8), 2e-5 for
  ferrocene def2-TZVP and gly3 aug-cc-pVTZ. Two runs differ by as much; the energies do not. Grid level 3 to 4
  changes 3e-5, the SCF's default convergence 1e-6.
- Measured (i7-13700, 8 threads, whole program, frozen core, RI-JK SCF with `ri_mixed_precision`, `xc_coarse_level` 1; ORCA
  6.1.1 `RIJCOSX def2/J SloppySCF EasyConv`; mean of 3, seconds; before = the row-by-row code of 2026-12-19):

  | relaxed density | before | DUSK | ORCA |
  |---|---|---|---|
  | gly3 (24 atoms) B2PLYP def2-TZVP | 38.8 | 10.7 | 36.1 |
  | gly3+ UKS B2PLYP def2-TZVP | not possible | 38.1 | 97.2 |
  | gly3 HF-MP2 def2-TZVP | exact J/K only: 77.5 | 7.0 | 36.0 |
  | sucrose (45 atoms) B2PLYP def2-SVP | 71.8 | 23.4 | 53.5 |
  | sucrose B2PLYP def2-TZVP | 394.5 | 82.0 | 321.2 |
  | C40H56O4 (100 atoms) B2PLYP def2-SVP | - | 259.4 | 1172 (1 run) |

  With COSX in the SCF part the Z-vector costs one COSX build per step (gly3 def2-SVP: 9.5 instead of 1.5 s), and the relaxed
  densities are then as slow as ORCA's (gly3 def2-TZVP 41.6 against 36.0 s, sucrose def2-SVP 56.4 against 54.2 s): use RI-JK
  as long as its tensor fits. An unstable reference is not always noticed at this tolerance.
- Refused with `std::invalid_argument`: an ROHF reference (ROHF-MP2 with fitting is `df_correlation`, energy only),
  an auxiliary basis of another angular type (cartesian / spherical) than the orbital basis.
- NoSpherA2 `-occ` with `method = "ri-mp2"` (or `df-mp2`) and a `df-basis` needs a NoSpherA2 change (it refuses
  fitted correlation in `ccsd_density.cpp`): patch proposal in the run's logs (`logs/z3/nosphera2_patches/`).

### MP2 on an ROHF reference

`mp2` and `df_correlation` (with `open_shell = true`) accept a converged `Reference::RestrictedOpen` Hartree-Fock result
(ROHF is experimental, `options.hpp`; only its converged orbitals and spin Fock matrices are read). Energies only:

```cpp
o.reference = dusk::Reference::RestrictedOpen;
dusk::SCF scf(mol, dusk::load_basis(mol, "def2-svp"), o);
dusk::Result hf = scf.run();
dusk::MP2Result m = dusk::mp2(scf, hf, {.frozen_core = 1, .relaxed = false});   // relaxed = true throws
m.e_total; m.e_singles; m.e_same_spin; m.e_opposite_spin;                        // e_corr = ss + os + singles
dusk::DFCorrelationResult d = dusk::df_correlation(scf, hf, {.aux_basis = &aux, .frozen_core = 1, .open_shell = true});
d.e_mp2; d.e_mp2_singles;                                                         // ccsd = true throws
```

The definition is the semicanonical ROHF-MP2, "RMP2" of Knowles, Andrews, Amos, Handy and Pople (Chem. Phys. Lett. 186,
130 (1991)); its second-order energy is the same as ROHF-MBPT(2) (Lauderdale et al., Chem. Phys. Lett. 187, 21 (1991)).
It is what pyscf 2.15.1 computes for `mp.MP2` on an ROHF object (`pyscf.mp.romp2.ROMP2`, DF: `dfromp2.DFROMP2`) and ORCA
6.1.1 for `! ROHF MP2` / `RI-MP2` (its output: "RO-MP2: semicanonical orbital energies", "ROMP2-ALPHA / -BETA SINGLES"):

- from the ROHF spin densities the spin Fock matrices F_alpha and F_beta are formed; per spin s the ROHF orbitals are
  rotated so that F_s is diagonal within the occupied and within the virtual orbitals of that spin (alpha occupied =
  doubly + singly occupied, beta virtual = singly occupied + virtual). The diagonal elements are the orbital energies;
- doubles: the UMP2 expression in these semicanonical orbitals (`e_same_spin`, `e_opposite_spin`);
- singles: ROHF makes only Roothaan's effective Fock matrix block-diagonal, F_s keeps occupied-virtual elements, and
  `e_singles` = sum_s sum_ia (F^s_ia)^2 / (e_i - e_a) over the active occupied orbitals (zero for a closed shell);
- a frozen core is the lowest `frozen_core` semicanonical orbitals of each spin (pyscf's and ORCA's choice);
- in `df_correlation` the doubles are fitted, the singles use the exact Fock matrices (as in pyscf and ORCA).

`MP2Result::D_unrelaxed` stays empty for an ROHF reference (the doubles-only density would lack the singles terms);
relaxed densities, gradients and ROHF-based CCSD are not implemented. Against pyscf and ORCA (CH3, NH2, OH, O2 triplet,
def2-SVP, frozen core 0 and the chemical core, conventional and fitted): within 2.8e-12 Eh of pyscf and 1.4e-10 Eh of
ORCA (test "mp2: ROHF reference ...", `tests/ref/rohf_mp2.txt`, `docs/crosscheck.md`). Driver: `reference=rohf
post=mp2,df-mp2` (with `density=none`).
### MP3, MP4(SDQ), MP4

```cpp
#include <dusk/mpn.hpp>

dusk::MPnResult r = dusk::mpn(scf, hf, {.method = dusk::MPnMethod::MP4, .frozen_core = 1});
r.e2; r.e3; r.e4_sdq; r.e4_t; r.e_corr; r.e_total; r.D;   // MPnMethod::MP3, MP4SDQ, MP4; r.D the unrelaxed density
```

Same requirements as `mp2` and `cc` (converged HF, exact integrals, RHF or UHF). `e4_sdq` is the fourth-order singles,
doubles and quadruples energy, `e4_t` the fourth-order triples (only for `MP4`); `e_corr = e2 + e3 + e4_sdq + e4_t`.
`MPnOptions::density = false` gives the energies only.

The density is the "unrelaxed" density of ORCA's AutoCI (`%autoci density unrelaxed end`), which is what NoSpherA2
reads for these methods: its occupied-occupied and virtual-virtual blocks are the derivative of the MPn energy with
respect to the Fock matrix with the orbitals held fixed (no orbital response, like the CC densities above); the
occupied-virtual block is zero for MP3, and for MP4(SDQ) and MP4 holds two small fourth-order terms that ORCA adds
(formulae at the top of `src/post/mpn.cpp`; they were identified by fitting ORCA's density, they are not a derivative
of the energy). Frozen-core orbitals keep occupation 1. Against ORCA 6.1.1 (water RHF with and without frozen core,
OH UHF, def2-SVP; test "mpn: ..."): energies within 3e-8 Eh, dipole within 8e-7 a.u., natural occupations within
1e-8. The dipole is not the derivative of the MPn energy in a real electric field.

Spin-orbital equations for RHF and UHF, all MO integrals in memory and, for MP4, the connected triples of all
occupied triples (o^3 v^3 / 6 numbers in spin orbitals): small molecules only. No speed work yet.

### CASCI and full CI (issue #42)

```cpp
#include <dusk/ci.hpp>

// CAS(6,6) on the RHF orbitals: 2 core orbitals, the next 6 active, 6 active electrons, the 3 lowest roots at Ms = 0
dusk::CIResult r = dusk::ci(scf, hf, {.frozen_core = 2, .active_orbitals = 6, .active_electrons = 6, .nroots = 3});
dusk::CIResult t = dusk::ci(scf, hf, {.frozen_core = 2, .active_orbitals = 6, .active_electrons = 6, .spin = 2});  // Ms = 1
dusk::CIResult f = dusk::ci(scf, hf);                         // full CI: every orbital and electron active, the reference's spin
for (const dusk::CIRoot& x : r.roots) { x.energy; x.s_squared; x.dm1[0]; x.dm2_total; x.D[0]; x.natural_orbitals; x.occupations; }
```

The reference is any converged restricted calculation (RHF, ROHF, RKS: only its orbitals C are used; UHF and
references with perturbations of non-zero strength are refused). Orbitals are taken in the column order of C: the first
`frozen_core` doubly occupied in every determinant, the next `active_orbitals` active (default: all the rest), the rest
empty; `2 frozen_core + active_electrons` must be the electron count of the reference and the core may not reach into
its open shells (no charged active spaces; std::invalid_argument otherwise). The active-space Hamiltonian is built from the exact four-centre integrals (`bite::mo_eri` or the AO tensor, by
Options::memory_mb as for MP2/CC), the core Hamiltonian (ECPs included) and the core Fock matrix; `CIResult::e_core`
is the nuclear repulsion plus the core energy, `CIResult::Fc` and `CIResult::eri` are the active one- and two-electron
integrals. Determinants are alpha x beta strings at fixed Ms = `spin` / 2 (default: that of the reference), so the
roots are the lowest states of every S >= |Ms| (a triplet appears among Ms = 0 roots; `spin = 2` gives triplets and
higher only); `<S^2>` of each root tells them apart. Davidson with a direct sigma build (Knowles-Handy); the CI
vectors (2 x max(20, 4 nroots) + 3 nroots + 2 vectors of all determinants; when short of memory the Davidson space
shrinks down to 2 nroots + 1, `CIResult::davidson_space`) and the string link tables must fit Options::memory_mb, else
std::runtime_error with the number of determinants, also above 2^31 - 1 determinants; the sigma build then works in
blocks of alpha strings in what is left. Up to 63
active orbitals. `conv_residual` (1e-9) bounds |H c - E c| per root; energies are then exact to ~1e-15, RDM elements
to ~1e-9.

Per root: `dm1[0]`, `dm1[1]` (alpha, beta, n x n), `dm1_total`; `dm2[0]`, `dm2[1]`, `dm2[2]` (alpha-alpha,
alpha-beta, beta-beta) and `dm2_total`, each an n^2 x n^2 row-major `Matrix` whose element ((t n + u) n + v) n + w is

    dm1[s](t, u) = <a+_ts a_us>          dm2(t n + u, v n + w) = <a+_t a+_v a_w a_u>   (alpha-beta: t, u alpha; v, w beta)

(pyscf's `make_rdm12s` convention, chemists' order). Then E = e_core + sum Fc_tu dm1_total_tu +
1/2 sum (tu|vw) dm2_total_tuvw, sum_tv dm2_total(tt, vv) = N (N - 1) and sum_v dm2_total(tu, vv) = (N - 1) dm1_total(t, u).
`D` are the AO spin densities with the core, `natural_orbitals` (nbf x nmo) the reference orbitals with the active block
rotated to the natural orbitals of `dm1_total` (descending occupation, `occupations` 2 / active / 0), `U` that rotation.
`rotate_rdms(root, U)` returns the RDMs in rotated active orbitals; with `root.U` they are those of the natural orbitals.

**NoSpherA2 `.ci_rdm2`.** NoSpherA2's `CiRdm2` (`Src/core/analysis/ci_rdm2.h`) uses the same conventions and the
same element order, in the orbitals its WFN holds. Its reader requires the 1-RDM to be diagonal with the WFN
occupations, so write the WFN with `root.natural_orbitals` / `root.occupations` and the RDMs of
`y = dusk::rotate_rdms(root, root.U)`: `first = r.frozen_core`, `n = r.active_orbitals`, `g1[0] = y.dm1[0].a`,
`g1[1] = y.dm1[1].a`, `G = y.dm2_total.a`, `Gab = y.dm2[1].a` (copies of the `std::vector<double>`s); then
`write_ci_rdm2`. DUSK itself does not read or write the file. The molden beside it takes the fractional occupations:
`dusk::write_molden(file, mol, basis, w, &occ)` with `w.C[0] = root.natural_orbitals` and `occ[0] = root.occupations`.

**Spin.** `CIOptions::multiplicity` (default 0: every S) keeps only roots whose `<S^2>` is within 1e-3 of S(S + 1);
when roots of other S lie below, the Davidson is rerun for twice as many roots, started from the vectors it has, until
`nroots` of that S are found (std::runtime_error when the determinants hold fewer). A multiplicity the Ms cannot reach
(2S < na - nb, or of the other parity) is std::invalid_argument.

**CI vectors and strings.** `CIRoot::c` is the normalised CI vector over the canonical active orbitals, element
Ia nb + Ib, and `CIResult::alpha_strings` / `beta_strings` the strings in that order: bit t set = active orbital t
occupied, |Ia Ib> = (alpha creators of Ia in ascending t)(beta creators of Ib in ascending t)|0>. Written in the
1a 1b 2a 2b ... order of ORCA's determinant printout, a coefficient takes the sign (-1)^(number of (alpha t, beta u)
pairs with u < t).

**CIOperator.** `dusk::CIOperator op(scf, hf, options)` does the setup of `ci()` (checks, integrals, strings, sigma
blocks) and keeps it for callers with their own iterations, e.g. NoSpherA2's fit of the CI weights to structure factors:

| method | |
|---|---|
| `sigma(c, &dh)` | (H + sum_tu dh_tu E_tu) c without `e_core`; `dh = nullptr`: H c |
| `one_electron(dh, c)` | sum_tu dh_tu E_tu c |
| `energy(c)` | <c\|H\|c> / <c\|c> + `e_core` |
| `transition_dm1(bra, ket)` | spin-summed <bra\|E_tu\|ket>, not symmetrised; (bra = ket) `dm1_total` |
| `s_squared(c)`, `state(c)` | `<S^2>`; the full `CIRoot` of c (RDMs, densities, natural orbitals, c) |
| `solve(nroots, guess)` | the Davidson of `ci()` started from up to nroots guess vectors (warm start), with the options' multiplicity |
| `set_Fc(F)` | replaces the active one-electron integrals for every later call |

E_tu = sum_s a+_ts a_us. `e_core()`, `Fc()`, `eri()`, `alpha_strings()`, `frozen_core()`, `active_orbitals()`,
`determinants()` report the space. The methods share the work buffers: one call at a time per object.

Tests "ci: ..." against pyscf 2.15.1 `mcscf.CASCI` / `fci.direct_spin1` (`tools/gen_ci_refs.py`,
`tests/ref/ci_pyscf.inc`): water cc-pVDZ CAS(6,6) singlet and triplet roots, water and CH2 sto-3g full CI on RHF
and ROHF orbitals, LiH cc-pVDZ full CI (29241 determinants), water CAS(8,12) with one core orbital (245025
determinants, "slow-ci"): energies within 6.2e-11 Eh, `<S^2>` 1e-14, MO-basis RDM elements within 1.9e-9, densities and
pair densities at points 2.8e-10 (relative), all against tolerances of 1e-9 Eh and 1e-8. Tests "ci: CIOperator ..."
check the operator against `ci()`, the one-electron term against finite differences and Hellmann-Feynman, the transition
1-RDM, the warm start, the multiplicity filter and the strings. Not yet: CASSCF, spin adaptation or spin penalty,
point-group symmetry.
#### Which MP4 density (issue #46 follow-up, 2026-12-04)

The MPn energies are orbital-invariant (the canonical formulae in the semicanonical basis of the Fock matrix, like the
(T) of `CCOptions::triples_semicanonical`), and the occupied-occupied and virtual-virtual blocks of `r.D` are their
derivative at fixed orbitals, the fourth-order triples included: their t3 t3 term has full occupied-occupied and
virtual-virtual blocks, not only the diagonal of the canonical denominator. This was already so before issue #46;
nothing changed. Test "mpn: oo and vv density blocks are the derivative of the orbital-invariant MPn energy" (water RHF
def2-SVP, all electrons and frozen core, a V that couples occupied with occupied and virtual with virtual orbitals;
finite differences of the MPn energy of the orbitals rotated to diagonalise f + x V): MP3, MP4(SDQ) and MP4 within
6e-13 a.u., the triples part of the derivative 2.7e-4. Keeping only the diagonal of the t3 t3 term (tried once, not
in the code) misses that finite difference by 4.7e-5 and ORCA's AutoCI natural occupations by 4.6e-5 (dipole by
1.7e-4 a.u.), so ORCA reports the invariant derivative as well; pyscf has no MP3 or MP4. There is no option for the
diagonal-only variant.

### Atomic charges without an SCF (EEQ)

```cpp
#include <dusk/eeq.hpp>

std::vector<double> q = dusk::eeq_charges(mol);            // fractional charges (e), sum = mol.charge
std::vector<double> cn = dusk::eeq_coordination_numbers(mol);
```

Electronegativity-equilibration charges of the D4 model (Caldeweyher et al., J. Chem. Phys. 150, 154122 (2019)): four
parameters per element, Z = 1..103 (`std::invalid_argument` otherwise), non-periodic, coordinates in bohr like everywhere
else. Cheap (one small linear solve), independent of any basis set. Parameter source and licence: `data/eeq/README.md`.

### Dispersion energy (D4)

```cpp
#include <dusk/d4.hpp>

dusk::D4Parameters p = dusk::d4_parameters("pbe0");   // published values; or {s6, s8, a1, a2, s9} yourself
dusk::D4Result r = dusk::d4_dispersion(mol, p);        // r.energy = r.e2 + r.e3 (Eh); r.c6, r.charges, r.cn
double e_int = dusk::d4_dispersion(ab, p).energy - dusk::d4_dispersion(a, p).energy - dusk::d4_dispersion(b, p).energy;
```

DFT-D4 of Caldeweyher et al. (J. Chem. Phys. 150, 154122 (2019)) with EEQ charges (`eeq_charges`), rational damping and the
Axilrod-Teller-Muto three-body term (`s9`, set it to 0 for the two-body energy only). `d4_parameters` knows the published
`bj-eeq-atm` parameters of about 120 functionals (case-insensitive: `pbe`, `pbe0`, `b3lyp`, `tpss`, `r2scan`, `wb97x`, `hf`,
`blyp`, ...) and throws `std::invalid_argument` for an unknown name. Z = 1..103, non-periodic, coordinates in bohr;
`d4_dispersion(mol, p, mol.charge, true)` also gives the gradient (`r.gradient`, Eh/bohr). `b3lyp5` takes the set of `b3lyp`, as with D3. `wb97x` (alias `wb97x-2008`) is the set fitted for the original 2008 functional, which is
the one behind DUSK's own `wb97x`; dftd4-python's plain `wb97x` means the 2013 set, which is not included. A pair interaction is the difference of three energies as shown. Reference data, source commits and
licence: `data/d4/README.md`; checked against dftd4-python 4.3.1 to 1e-9 Eh.

### Dispersion energy and gradient (D3: D3(BJ) and D3(0))

```cpp
#include <dusk/d3.hpp>

dusk::D3Parameters p = dusk::d3_parameters("b3lyp", dusk::D3Damping::bj);   // or D3Damping::zero for D3(0)
p.s9 = 1.0;                                    // optional: ATM three-body term ("-D3(BJ)+ATM"); default 0 = two-body
dusk::D3Result r = dusk::d3_dispersion(mol, p, true);   // r.energy = r.e2 + r.e3 (Eh), r.gradient (natom x 3, Eh/bohr)
dusk::Matrix g = scf.gradient(res);                      // add r.gradient to get the DFT-D3 gradient
```

Grimme's DFT-D3 (J. Chem. Phys. 132, 154104 (2010)) with zero damping (`D3Damping::zero`: `s6`, `s8`, `rs6`, `rs8`,
`alp` = 14) or Becke-Johnson damping (`D3Damping::bj`, J. Comput. Chem. 32, 1456 (2011): `s6`, `s8`, `a1`, `a2`),
coordination-number dependent C6 from the reference table, and an optional Axilrod-Teller-Muto term (`s9`; off by default
as in ORCA's and most programs' `D3BJ`/`D3ZERO`; simple-dftd3's `-atm` is `s9 = 1`). The ATM term uses zero damping with
the pairwise radii for both dampings, as simple-dftd3 does. `d3_parameters` knows the published sets of about 170
functionals (case-insensitive, with simple-dftd3's aliases such as `bp86`, `pbeh`, `b3lyp5`; `d3_functionals()` lists them)
and throws `std::invalid_argument` for an unknown name or a damping the functional has no parameters for (e.g. `r2scan`
has BJ only). Note that `wb97x` with zero damping is the parameter set of the separate functional wB97X-D3 (Lin et al. 2013),
as in simple-dftd3; with BJ damping it is the set for the 2008 wB97X. Analytic nuclear gradient (`gradient = true`),
including the coordination-number terms. Independent of charge and spin; Z = 1..103, non-periodic, bohr. Cut-offs as in
simple-dftd3 (CN and ATM 40 bohr, two-body 60 bohr). Reference data, source commits and licence: `data/d3/README.md`;
checked against simple-dftd3 1.7.0 to 1e-10 Eh (energies) and 1e-10 Eh/bohr (gradients) on 28 molecules up to U, and every
functional of the table by name except `dsdblyp` and `slaterdirac` D3(0), which simple-dftd3 does not have
(`tests/test_d3.cpp`). The tables are those of tad-dftd3 with four D3(0) corrections (`opbe` s8 = 2.055; `bop`, `hcth120`,
`revpbe0` added), listed in `data/d3/README.md`.

### Polarisation energy of a pair of molecules (CE model)

The polarisation term of the CrystalExplorer interaction-energy model, from the wavefunctions of the two
separate molecules:

```cpp
#include <dusk/ce.hpp>

dusk::SCF scf_a(mol_a, basis_a), scf_b(mol_b, basis_b);          // each monomer on its own, same frame
dusk::Result ra = scf_a.run(), rb = scf_b.run();
dusk::CEPolarisation p = dusk::ce_polarisation(mol_a, basis_a, ra.wfn.total_density(),
                                               mol_b, basis_b, rb.wfn.total_density());
p.energy;                 // Eh; p.energy_a, p.energy_b: the two halves; p.field_a, p.field_b: fields at the atoms

auto F = dusk::molecular_field(mol_a, basis_a, ra.wfn.total_density(), {{0.0, 0.0, 5.0}});   // field at any point
```

`E_pol = -1/2 sum_i alpha_i |F(R_i)|^2` over the atoms of A in the electric field of B's nuclei and electrons,
plus the same for B in the field of A (atomic units). The result is not multiplied by the model's fitted factor
(`k_pol` = 0.740 for CE-B3LYP, 0.651 for CE-HF; Mackenzie et al., IUCrJ 4, 575 (2017)): do that yourself.
The `alpha_i` are the model's polarisabilities of isolated atoms, and of the ion when a monomer is a single
charged atom (Na+, Cl-, ...). The built-in table covers H, Li-F, Na-Ca, Br, Rb, Sr, I, Cs, Ba; `data/ce/README.md`
gives the source of every value and says which ones still have to be compared with the original table
(H). For other elements, or other values, pass one polarisability per atom as the last two arguments;
without them an element that is missing throws `std::invalid_argument`. Any density works (HF, DFT, MP2, CC):
pass the total AO density.

## 9. Output

```cpp
#include <dusk/io.hpp>

dusk::write_molden("water.molden", mol, scf.basis(), r.wfn);   // orbitals for viewers (l <= 4)
dusk::write_molden("nat.molden", mol, scf.basis(), w, &occ);    // given occupations, e.g. natural orbitals (Occup= %.12f)
dusk::write_json("water.json", r);                              // energies, components, orbital energies
dusk::write_json("water_full.json", r, /*matrices=*/true);      // plus C, D, F
```

Progress of a run: `scf.set_iteration_callback([](const dusk::IterationInfo& it) { ... })`.

## 10. C interface

`include/dusk/dusk.h` (C99) wraps creation, options, perturbations, results and output for C, Fortran
(`iso_c_binding`) and other languages. Functions return 0 or a negative status, `dusk_run` returns 1 when not
converged, and `dusk_last_error()` gives the message. No exception crosses the boundary.

```c
#include <stdio.h>
#include "dusk/dusk.h"

const int Z[3] = {8, 1, 1};
const double xyz[9] = {0, 0, 0.2226, 0, 1.4276, -0.8904, 0, -1.4276, -0.8904};   /* bohr */
dusk_scf* s = dusk_create(3, Z, xyz, /*charge*/ 0, /*mult*/ 1, "def2-svp", NULL); /* aux: NULL, "auto" or a name */
dusk_options o; dusk_options_default(&o); o.method = "pbe";
dusk_set_options(s, &o);
dusk_result r = {0}; r.struct_size = sizeof r;
if (dusk_run(s, &r) < 0) fprintf(stderr, "%s\n", dusk_last_error());
printf("E = %.10f\n", r.energy);
dusk_destroy(s);
```

Matrices come out through `dusk_get_matrix` (row-major, explicit buffer lengths), the nuclear gradient of the last
run through `dusk_nuclear_gradient` (section 12). `examples/c_api_demo.c` is a
complete program. With `-DDUSK_SHARED=ON` the library is a shared object exporting the C interface, which
`examples/python_ctypes/` loads with ctypes (water HF/PBE, gradient, matrices, callback term, implicit solvent;
see its README).

Every struct starts with `struct_size`; fields are only appended, so a program compiled against an older `dusk.h`
keeps working (options it does not know keep their defaults, results it does not know are not written). No function
writes or reads more of a caller's struct than its `struct_size`. The option structs are filled by
`dusk_options_init(&o, sizeof o)` (likewise `dusk_opt_options_init`, `dusk_freq_options_init`): the defaults of the
first `struct_size` bytes, nothing beyond. `dusk_options_default(&o)` in C/C++ source is a macro for exactly that call
with this header's size; the exported function of that name, which a program compiled against an older `dusk.h` calls,
writes only the struct of the last published header (main 6567afa, up to `spill`; `dusk_freq_options` without the
qrrho fields). Bindings that call the library directly (ctypes, Fortran `bind(C)`) use the `*_init` functions with
their own struct size (`examples/python_ctypes/`). The fields appended on 2026-12-19 reach the features of sections 4
and 12:

| `dusk_options` field | C++ (`dusk::Options`) | Checked by `dusk_set_options` |
|---|---|---|
| `jk = DUSK_JK_COSX` | `JKMethod::COSX` | |
| `relativity` (`DUSK_RELATIVITY_NONE`, `DUSK_RELATIVITY_X2C`), `light_speed` | `relativity`, `light_speed` | 0..1; finite, > 0 |
| `solvent_name` (copied), `solvent_eps`, `solvent_model` (`DUSK_SOLVENT_CPCM`, `_IEFPCM`, `_COSMO`) | `solvent.name`, `eps`, `model` | known name; 0 or > 1; 0..2 |
| `solvent_lebedev_points`, `solvent_radii_scale`, `solvent_probe_radius` | `solvent.lebedev_points`, `radii_scale`, `probe_radius` | 50, 110, 194, 302, 434, 1454; > 0; >= 0 |
| `cosx_grid_level`, `cosx_overlap_fit` | `cosx_grid_level`, `cosx_overlap_fit` | 1..5 |
| `ri_mixed_precision` | `ri_mixed_precision` | |
| `grid_pruning` (appended 2026-12-20; `DUSK_GRID_PRUNING_ON`, `_OFF`, `_CORE`), `reserved5` | `grid_pruning` | 0..2 |

A value out of range returns `DUSK_ERR_INVALID_ARGUMENT` and leaves the options as they were. `dusk_result.e_solvent`
is the reaction-field energy (part of `energy`).

Geometry optimisation and frequencies run over the handle: each geometry gets an SCF built as the handle was
(basis and auxiliary basis names, or the shells moved with their atoms; ECP; options), the handle itself is not changed.
A handle with perturbations is refused.

```c
dusk_opt_options oo; dusk_opt_options_default(&oo);          /* geomeTRIC GAU criteria, redundant internals */
dusk_opt_result orr = {0}; orr.struct_size = sizeof orr;
double xmin[9];
int st = dusk_optimize(s, &oo, &orr, xmin, 9);                 /* 0 converged, 1 max_steps reached, < 0 error */
dusk_scf* m = dusk_create(3, Z, xmin, 0, 1, "def2-svp", NULL); /* the minimum; tighter convergence for the Hessian */
o.conv_energy = 1e-9; o.conv_commutator = 1e-9; dusk_set_options(m, &o);
dusk_freq_options fo; dusk_freq_options_default(&fo);         /* symmetry_number 0: detected; fo.qrrho = DUSK_QRRHO_*;
                                                                   fo.method = DUSK_FREQ_ANALYTIC (after dusk_run): analytic Hessian */
dusk_freq_result fr = {0}; fr.struct_size = sizeof fr;
double freq[9], hess[81];                                       /* 3 natom and (3 natom)^2 */
dusk_frequencies(m, &fo, &fr, freq, 9, hess, 81);               /* freq[0 .. fr.nvib-1] cm^-1; fr.zpe, fr.h, fr.g */
```

`dusk_optimize` is `dusk::optimize_scf`, `dusk_frequencies` is `dusk::hessian_fd_scf` + `frequencies` + `thermo`
(section 12); they give the C++ results to 1e-10 (tests "capi: dusk_optimize and dusk_frequencies equal the C++
results (water HF/STO-3G)").

## 11. occ input files

A TOML input file written for an SCF with [occ](https://github.com/peterspackman/occ) runs through DUSK:

```cpp
#include <dusk/occ_input.hpp>

std::vector<std::string> notes;
dusk::Input in = dusk::read_occ_input("water.toml", &notes);   // geometry, basis sets, ECP, options
for (const auto& n : notes) std::printf("note: %s\n", n.c_str());
dusk::Result r = dusk::make_scf(in).run();
```

```toml
threads = 4
verbosity = "normal"

[scf]
input = "water.xyz"            # relative to the .toml file
method = "b3lyp"
basis = "def2-svp"
df-basis = "def2-universal-jkfit"
spherical = true
charge = 0
multiplicity = 1
```

The keys are those of occ's own TOML reader (occ commit 3058350, `src/io/occ_input.cpp`). `in.options` can be
changed before `make_scf`; settings that occ's input cannot express (convergence thresholds, grid level, guess)
keep DUSK's defaults, so iteration counts and the last digits differ from an occ run of the same file.

Keys that are read:

| Key | Type | Goes to | Remarks |
|---|---|---|---|
| `threads` (top level) | integer | `Options::threads` | absent: DUSK's default (OpenMP's count), not occ's 1 |
| `verbosity` (top level) | string | `Options::verbosity` | absent: 0 (occ: normal); `silent`, `minimal`: 0; `normal`: 1; `verbose`, `debug`: 2; another word is taken as `normal` (as occ does), with a note |
| `scf.input` | string | atoms and positions | an XYZ file (angstrom); other formats are refused. `geometry_filename`, which occ's example files use, is taken as the same key |
| `scf.method` | string | `Options::method`, `reference` | `hf`, `rhf`; `uhf` (unrestricted); anything else is passed on as a functional name (section 4) and refused by the SCF if unknown. Absent: `rhf` |
| `scf.basis` | string | `Input::basis`, `Input::ecp` | a name or a Gaussian94 file, looked up as in section 1 (a file relative to the input is tried first). An ECP in that file is applied to its elements, with a note. Absent: occ's default `3-21G`, which is not bundled |
| `scf.df-basis` | string | `Input::aux_basis` | density fitting of J and K. Absent: exact integrals (occ would pick density fitting by itself) |
| `scf.basis_set_directory` | string | basis lookup | `<directory>/<name>.gbs` is tried before DUSK's own directory; occ's JSON basis files are not read |
| `scf.charge` | whole number | `Input::charge` | |
| `scf.multiplicity` | integer | `Input::multiplicity` | above 1 the run is unrestricted even without `unrestricted = true` (note) |
| `scf.unrestricted` | boolean | `Options::reference` | |
| `scf.spherical` | boolean | - | DUSK has spherical functions only. `false` or absent (occ's default: cartesian) is accepted for a basis of s and p shells, where it makes no difference, and refused otherwise |
| `scf.integral_precision` | number | `Options::integral_threshold` | |
| `scf.driver` | string | - | `energy` only |

Refused with an error (they would change the result and DUSK has no counterpart): `scf.solvent_name` (occ's
solvation is SMD; DUSK's PCM, `Options::solvent`, lacks its non-electrostatic terms),
`scf.xdm = true`, a nonzero `scf.orbital_smearing_sigma`, `scf.point_charge_file` (add `dusk::point_charges` to
the SCF instead), `scf.frequencies = true`, a `driver` other than `energy` (for `opt` the message names
`dusk::optimize(read_occ_input(file))`, section 12), the methods `ghf`, `rohf`, `mp2`,
`ccsd`, `ccsd(t)` (run the SCF, then section 8), every table other than `[scf]` (`[pair]`, `[cube]`, ...), and
every key that occ's reader does not know: a misspelt key stops the run instead of silently changing it. The same
keys set to their "off" value (`xdm = false`, an empty `solvent_name`) are accepted.

Accepted and ignored, each reported in `notes`: `output`, `chelpg`, `solvent_file`, `solvent_radii_scaling`,
`xdm_a1`, `xdm_a2`, `use_direct_df_kernels`, `ri-basis`, the grid keys `dft_grid_max_angular`,
`dft_grid_min_angular`, `dft_grid_radial_precision`, `dft_grid_reduce_light_elements` (set `Options::grid_level`
instead), and the keys of occ's geometry optimiser (`opt_*`, `lbfgs_*`, `neb_*`, `optimizer`, `ts_mode`,
`project_tr_rot`).

Errors are `std::runtime_error` with file and line: `water.toml:7: unknown key 'scf.mehtod': ...`. The TOML
parser is DUSK's own and covers what such files contain: comments, tables, bare, quoted and dotted keys, basic and
literal strings, integers, floats, booleans, arrays. Multi-line strings, inline tables, arrays of tables, dates
and hexadecimal numbers are reported as not supported.

## 12. Nuclear gradients

Analytic first derivatives of the SCF energy with respect to the atom positions:

```cpp
dusk::Options opt;
opt.method = "pbe";
opt.convergence = dusk::Convergence::tight();        // see the note on convergence below
dusk::SCF scf(mol, dusk::load_basis(mol, "def2-svp"), opt);
dusk::Result r = scf.run();

dusk::Matrix g = scf.gradient(r);                    // natom x 3, dE/dR in hartree/bohr; force = -g
g(0, 2);                                             // dE/dz of the first atom
dusk::Matrix g0 = scf.gradient(r, /*grid_response=*/false);
```

`r` must be the result of the last `run()` of the same `SCF` object, with no option, ECP, auxiliary basis or
perturbation strength changed and no perturbation added in between. This is checked: every `run()` writes a run stamp
(`Result::run_stamp`, a number no other `run()` in the process gets), and `gradient` refuses a `Result` with another
stamp (`std::invalid_argument`, message "... run stamp ..."): the `Result` of another `SCF` object, for instance at
another geometry with the same basis, of an earlier `run()`, of a `run()` that threw, or one made by hand. A copy of the
last `Result` is accepted. In a geometry loop, keep each step's `SCF` object and `Result` together.

| Covered | Not covered: `gradient` throws |
|---|---|
| RHF, UHF | ROHF / ROKS (`Reference::RestrictedOpen` is experimental; use `Reference::Unrestricted`) |
| LDA, GGA, meta-GGA (also laplacian meta-GGAs: `scan-l`, `r2scan-l`, ...), global hybrids, range-separated hybrids, VV10 functionals (`vv10`, `wb97x-v`, `wb97m-v`, `b97m-v`, ...) (RKS and UKS) | perturbations without a gradient at a non-zero strength (`one_electron_perturbation`, callbacks, your own terms unless they override `nuclear_gradient`) |
| exact four-index integrals (`JKMethod::Direct`, `Stored`) | a basis whose linear dependencies were projected out (`nmo < nbf`) |
| density fitting (`JKMethod::RI`, an auxiliary basis): RI-J, RI-K, short-range RI-K | density fitting with a linearly dependent auxiliary basis (directions of the fitting metric dropped) |
| effective core potentials | density-fitted exchange whose fitted tensor did not fit `Options::memory_mb` |
| external electric fields and point charges (`electric_field`, `point_charges`), with the forces on the charges | |
| implicit solvent (C-PCM, IEF-PCM, COSMO; docs/pcm.md) | |
| spin-free X2C-1e (`relativity = X2C`): the X2C term of the core Hamiltonian by finite differences (docs/x2c.md) | |
| COSX exchange with `cosx_overlap_fit = false` (use `cosx_grid_level` >= 2; docs/cosx.md "Gradient") | COSX with the overlap fit (the default) |
| | a run with `set_jk_builder` (the host's J/K are not differentiated) |
| | a run that did not converge; a `Result` that is not the last `run()`'s (run stamp); double hybrids (the MP2 part is not differentiated); gradients of MP2 and coupled cluster |

An unsupported case throws (`std::invalid_argument`, `std::logic_error` when `run()` is missing or stale,
`std::runtime_error` when the SCF did not converge); it never returns an approximate gradient.

From C: `dusk_nuclear_gradient(scf, grid_response, out, nout)` after `dusk_run` writes the same numbers into
`out[3 * natom]` (`[atom][x y z]`, hartree/bohr). A case the table excludes returns `DUSK_ERR_FAILED` with the
reason in `dusk_last_error()`, a missing run `DUSK_ERR_NO_RESULT`; nothing is written then. A perturbation strength
changed with `dusk_set_strength` after `dusk_run` is refused the same way until the next `dusk_run`.

### External fields and point charges (2026-12-04)

A run with `electric_field` or `point_charges` at any strength has a gradient, with every method of the table:

```cpp
auto f = scf.add_perturbation(dusk::electric_field(scf, {0.0, 0.0, 0.005}));
auto q = scf.add_perturbation(dusk::point_charges(scf, mm_charges));   // {charge, position in bohr}
dusk::Result r = scf.run();
dusk::Matrix g  = scf.gradient(r);             // natom x 3: the field and the charges included
dusk::Matrix gq = scf.source_gradient(r, q);   // ncharge x 3: dE/dC_k; the force on charge k is -gq(k, .)
```

The terms added to the gradient, with `D` the total density and `Z_A` the effective (ECP) charges the energy uses:
field `F` about the origin `O`, `F . sum D_mn d<mu|r - O|nu>/dR_A - Z_A F` (the origin is held fixed); point charges
`q_k` at `C_k`, `sum D_mn dV_mn/dR_A` for the functions on atom A plus the derivative of `Z_A q_k / |R_A - C_k|`. The
orbital response needs nothing more: the overlap term of the gradient uses the Fock matrix, which holds the
perturbation. `source_gradient` is the derivative with respect to the charge positions (electrons and nuclei),
exact for a converged energy because the basis does not move with the charges; it is what a QM/MM program adds to the
force on its MM atoms. Gradients of both are scaled by the strength. A term of your own can take part by overriding
`Perturbation::nuclear_gradient` (and `source_gradient`). With grid response (DFT) the forces on atoms and charges
together sum to zero, except that a field adds -Q F to the sum for a molecule of charge Q (the field acts on the
molecule, not on the point charges).

Checked in `tests/test_gradient.cpp` (water, CH3, HI with ECP, def2-SVP; a field of (0.01, -0.02, 0.015) au and
three charges of +0.5, -0.7, +0.3 at 4 to 5 bohr): against pyscf 2.15.1 (`qmmm.mm_charge`, and a field through
hcore and the gradient hooks; `tests/ref/pyscf_external_gradients.inc`, `tools/gen_pyscf_external_gradient_refs.py`)
to 3.8e-10 Eh/bohr for the atoms and 2.9e-11 for the charges (RHF, UHF, RHF with ECP); against five-point finite
differences of DUSK's energy, in the atoms and in the charge positions, to 3.9e-10 for these and for PBE and B3LYP
(grid 1, grid response), RI-JK RHF, RI-J UKS and PBE with an ECP; sum over atoms and charges 1.4e-14. pyscf has no
counterpart run for the DFT and density-fitted cases here (finite differences only). From C:
`dusk_source_gradient(scf, index, out, nout)`; from `dusk_cli`: `gradient=true` with `field=` or `point_charges=`,
the charges' gradient is `point_charge_gradient` in the JSON.

**Density fitting.** With an auxiliary basis (`scf.set_aux_basis(...)`, section 5) the gradient is the exact
derivative of the density-fitted energy: the three-index integrals (mu nu|P) and the metric (P|Q) are both
differentiated, so the auxiliary functions move with their atoms and nothing is neglected. It therefore agrees with
finite differences of the density-fitted energy as closely as the exact gradient does with the exact energy, and
it differs from the exact-integral gradient by the fitting error. Measured with def2-SVP and
def2-universal-jkfit (`tests/test_gradient.cpp`; water, H2S, CH3, HI with ECP), largest values in hartree/bohr:

| | against finite differences | against pyscf 2.15.1, same auxiliary basis | density-fitted minus exact gradient |
|---|---|---|---|
| RI-J (LDA, PBE, TPSS) | 5.5e-10 | 3.9e-10 | 2.4e-6 (water) to 1.2e-4 (H2S) |
| RI-JK (RHF, UHF, B3LYP) | 9.0e-10 | 5.9e-10 | 3.4e-6 (water B3LYP) to 8.0e-5 (H2S) |
| short-range RI-K (wB97X) | 3.9e-10 | 1.1e-7, see below | 3.0e-6 |

The pyscf column for DFT compares the difference between the density-fitted and the exact-integral gradient of each
program, in which the quadrature error cancels (grid level 3; 7e-9 on level 1, and 6e-8 to 8e-8 for the gradients
themselves on level 5). The short-range exchange of a range-separated hybrid is fitted with
erfc(omega r)/r in the integrals and in the metric, as in the energy. pyscf does the same for a functional with
short-range exchange only (HSE06: agreement 1.7e-9); for wB97X it fits the full-range and the long-range (erf)
exchange instead, a different approximation of the same energy, hence 1.1e-7.

HSE06 has no finite-difference figure: its energy is not smooth enough for one, with exact integrals as well. On
water the analytic gradient minus the five-point finite difference along one direction is 3.0e-6, -3.0e-6 and
9.0e-6 hartree/bohr at steps of 0.01, 0.005 and 0.0025 bohr, the pattern of noise of about 1e-8 hartree in the
energy (cause not established), while the analytic gradient agrees with pyscf's to 8e-8 on grid level 5. The
other functionals tested (LDA, PBE, B3LYP, TPSS, r2SCAN, wB97X) agree with their finite differences to 3e-9.

Density-fitted exchange keeps a three-index intermediate of nocc x nbf x naux doubles while the gradient is
computed and needs the fitted tensor of the run in memory (`gradient` throws when the tensor did not fit
`Options::memory_mb`). RI-J alone has no such limit. The three-index derivative integrals of the exchange part
are computed shell block by shell block without further screening; its speed on large molecules is not measured.

**Convergence.** The formula assumes a stationary energy, so the error of the gradient is of the order of the
orbital gradient the SCF leaves behind, not its square as for the energy. Use `Convergence::tight()` or tighter
thresholds for geometry work and finite-difference comparisons.

**DFT grid (`grid_response`).** With `grid_response = true` (the default) the quadrature is differentiated too:
the Becke weights depend on the atom positions and every grid point moves with its atom. The result is then the
exact derivative of the energy DUSK computes on that grid, on any grid level, and the gradient sums to zero over
the atoms. With `false`, weights and points are held fixed (the default of pyscf, `grid_response = False`, and of
most programs): cheaper, but the gradient carries a grid-dependent error and the forces do not sum to zero. The
Lebedev spheres keep their orientation in space, so a DFT energy and gradient are invariant under rotation of the
molecule only to the accuracy of the grid, with either setting.

**Grid error of the gradient.** Measured on water/def2-SVP (distorted geometry of `tests/test_gradient.cpp`),
largest component in hartree/bohr against pyscf 2.15.1 on an unpruned (400, 5810) grid per atom (converged to
1e-9: its two `grid_response` settings agree to that), with the grid response on both sides:

| `grid_level` | wB97X | TPSS |
|---|---|---|
| 3 | 1.2e-5 | 5.4e-6 |
| 4 | 4.1e-6 | 9.3e-7 |
| 5 | 3.0e-7 | 8.3e-8 |

Level 5 is as large as pyscf's unpruned (200, 1454) grid, and there the two programs agree to 6e-10 hartree/bohr
(energies to 3e-10 hartree) for both functionals and both `grid_response` settings, so what the table shows is the
quadrature, not the formulas; pyscf on (200, 1454) is off its own (400, 5810) result by the same 3.0e-7 and 8.3e-8.
PBE, B3LYP and LDA are an order of magnitude less sensitive (6e-8 or better at level 5 against pyscf on (150, 974)).
There is no grid finer than level 5.

### Geometry optimisation (2026-12-18)

`include/dusk/opt.hpp` minimises the energy over the nuclear positions on these gradients (minima only; no
transition states, constraints or scans). docs/geomopt.md has the algorithm, the thresholds and the tests.

```cpp
#include <dusk/opt.hpp>

dusk::Options o;
o.method = "pbe";
o.convergence = dusk::Convergence::tight();           // the gradient is as exact as the SCF is converged
dusk::OptResult r = dusk::optimize(dusk::read_xyz("water.xyz"), "def2-svp", o);
r.converged; r.energy; r.molecule;                    // the minimum, positions in bohr
r.trajectory[k].energy; r.trajectory[k].grms;         // every evaluation; r.scf: the SCF result at the minimum

dusk::OptOptions oo;                                  // geomeTRIC's default criteria (OptConvergence)
oo.convergence = dusk::OptConvergence::tight();
oo.on_step = [](const dusk::OptStep& s) { std::printf("%d %.10f\n", s.step, s.energy); };
// any SCF set-up: auxiliary basis, ECP, point charges ... built anew for every geometry
dusk::OptResult q = dusk::optimize_scf(mol, [&](const dusk::Molecule& m) {
  dusk::SCF scf(m, dusk::load_basis(m, "def2-svp"), o);
  scf.set_aux_basis(dusk::load_basis(m, "def2-universal-jkfit"));
  return scf;
}, oo, [](const dusk::Molecule& m) {                  // optional: an energy added to the SCF's (D3 here)
  const auto d = dusk::d3_dispersion(m, dusk::d3_parameters("pbe", dusk::D3Damping::bj), true);
  return dusk::EnergyGradient{d.energy, d.gradient};
});
// any energy at all: dusk::optimize(mol, [](const dusk::Molecule& m) { return dusk::EnergyGradient{E, g}; }, oo);
```

Overloads: `optimize(mol, basis name, Options)` (ECP of the basis applied as `dusk_cli`'s `ecp=auto`),
`optimize(Input)` (`make_scf` at every geometry; model terms are refused, build them in an `SCFFactory`),
`optimize_scf(mol, factory, OptOptions, add)` and `optimize(mol, energy-and-gradient function, OptOptions)`. Every
geometry gets a new `SCF` object whose `run()` starts from the previous geometry's orbitals (Loewdin-orthonormalised in
the new overlap). A method whose gradient throws (ROHF, COSX with the overlap fit, a J/K callback, an
unconverged SCF) throws from the optimiser; a solvent model with a gradient works through `optimize_scf` once it exists.

Coordinates: redundant internals (bonds, angles, dihedrals, out-of-plane) with a Lindh model Hessian, BFGS updates and
RFO steps in a trust radius; Cartesian coordinates (`OptCoordinates::Cartesian`) on request and automatically when the
internals do not span the molecule (linear chains), a step cannot be back-transformed, or the energy is not invariant
to overall translation and rotation (an external field, point charges). `OptResult::message` says why.

Expected geometry accuracy: the default `opt_convergence = normal` is geomeTRIC's GAU set (max gradient 4.5e-4 Eh/bohr,
RMS 3e-4, max step 1.8e-3 A, energy change 1e-6 Eh; ORCA's NormalOpt is the same order), so a flat coordinate such as the
bend of water stops with bond distances a few 1e-4 A off the true minimum while the energy is already within 1e-7 Eh
(water HF/def2-SVP, 2026-12-20: 4 evaluations, distances 4.3e-4 A from the minimum, E 7.0e-8 Eh above it; geomeTRIC's
own default run is off by 2.7e-5 A from the same minimum by chance of its path). With `opt_convergence = tight`
(GAU_TIGHT) the same run takes 7 evaluations and the distances agree with a geomeTRIC run on very tight criteria to
5.1e-7 A (E to 2e-13 Eh). Use `tight` when distances to better than about 1e-3 A matter (frequencies, comparison with
other programs); the energy needs no more than the default.

Against pyscf 2.15.1 + geomeTRIC 1.1.1 from the same starts, def2-SVP, DUSK with the default criteria, the reference
minimum with very tight ones (pyscf on DUSK's grid with the grid response, so both minimise the same energy):

| molecule, method | evaluations DUSK / geomeTRIC | E(DUSK) - E_min | RMSD to the reference minimum |
|---|---|---|---|
| water HF | 6 / 5 | 3.0e-10 Eh | 1.3e-5 bohr |
| water PBE | 5 / 4 | 4.5e-8 Eh | 4.1e-4 bohr |
| ethanol HF | 8 / 8 | 5.4e-9 Eh | 8.4e-5 bohr |
| hydrogen peroxide HF (soft torsion) | 6 / 8 | 3.7e-8 Eh | 1.2e-3 bohr |
| ethanol PBE (slow) | 7 / 9 | 9.1e-8 Eh (2.0e-6 against pyscf's orientation) | 1.3e-3 bohr |
| ethanol PBE, tight criteria (slow) | 10 / - | -2.3e-9 Eh | 8.1e-5 bohr |
| n-butane HF, gauche (slow) | 9 / 10 | 9.9e-9 Eh | 8.3e-4 bohr |

E_min of a DFT case is DUSK's energy of the reference structure superimposed onto DUSK's final one: a DFT grid is
not invariant to rotations of the molecule, and the same structure in pyscf's orientation differs by up to 2e-6 Eh
(ethanol PBE, grid level 3). For HF it is pyscf's energy.

### Hessian, frequencies, thermochemistry (2026-12-19)

`include/dusk/hessian.hpp`: the Hessian by central differences of the analytic gradients (6N gradients), harmonic
frequencies and rigid rotor - harmonic oscillator thermochemistry, as `pyscf.hessian.thermo` computes them (same
isotope-averaged masses, projection and formulas). docs/hessian.md has the method, the step study and the tests.

```cpp
#include <dusk/hessian.hpp>

dusk::Options o;
o.convergence = dusk::Convergence::tight();       // needed: the differences amplify the gradient's SCF noise
o.convergence.commutator = 1e-9;                   // 10x less noise (docs/hessian.md, step study)
dusk::HessianResult h = dusk::hessian_fd(mol, "def2-svp", o);       // at a minimum (dusk::optimize first)
h.hessian;                                         // 3N x 3N, hartree/bohr^2; h.asymmetry: a noise estimate
dusk::Frequencies f = dusk::frequencies(h.molecule, h.hessian);    // cm^-1, imaginary ones negative
f.frequencies; f.modes; f.reduced_masses; f.linear;
dusk::Thermo t = dusk::thermo(h.molecule, f, h.energy, 298.15, 101325.0);   // T (K), p (Pa); sigma detected
t.zpe; t.u; t.h; t.s; t.g;                         // hartree, hartree/K; t.symmetry_number (2 for water)
dusk::ThermoOptions to;                            // quasi-RRHO, the symmetry number given, ...
to.qrrho_entropy = to.qrrho_enthalpy = true;       // Grimme 2012 entropy, Li/Head-Gordon 2015 energy
dusk::Thermo q = dusk::thermo(h.molecule, f, h.energy, to);
dusk::rotational_symmetry_number(mol);             // 2 (H2O), 3 (NH3), 12 (CH4, C6H6), 24 (SF6); tolerance 1e-2 bohr
```

Overloads as for the optimiser: `hessian_fd(mol, basis name, Options)`, `hessian_fd(Input)`,
`hessian_fd_scf(mol, factory, HessianOptions, add)` (any SCF set-up, plus an added energy such as D3) and
`hessian_fd(mol, energy-and-gradient function)`. Every displaced geometry gets a new `SCF` object whose `run()` starts
from the reference geometry's orbitals (Loewdin-orthonormalised); the displacements run one after the other, each SCF
with `Options::threads`. What the gradient refuses (ROHF, COSX with the overlap fit, a J/K callback) throws at the reference geometry,
before any displacement. `HessianOptions::step` (1e-3 bohr) is the central-difference step; `grid_response` (true) is
passed to `SCF::gradient`. The rotational symmetry number is detected from the geometry by default (`symmetry_number`
0; the number of proper rotations that map the molecule onto itself within `ThermoOptions::symmetry_tolerance`, 1e-2
bohr, as pyscf; until 2026-12-19 the default was 1); give it to override. `ThermoOptions::qrrho_entropy` /
`qrrho_enthalpy` switch on the quasi-RRHO corrections of the low modes (weight 1 / (1 + (100 cm^-1 / nu)^4),
`qrrho_freq0`, `qrrho_bav` = 1e-44 kg m^2 or 0 for the molecule's own), as pyscf's `thermo(qrrho=True,
qrrho_enthalpy=True)`; plain RRHO stays the default. Thermochemistry uses CODATA 2018 constants.

**Analytic Hessian (2026-12-19).** `dusk::hessian_analytic(scf, result)` (or `(mol, basis name, Options)`) computes
the same `HessianResult` from one SCF: second-derivative integrals at fixed density, the derivative Fock matrices of
the 3N coordinates and the coupled-perturbed equations (docs/hessian-analytic.md). Covered: RHF and UHF, restricted
and unrestricted Kohn-Sham (LDA, GGA, meta-GGAs of tau such as TPSS, r2SCAN, M06-L, M11 since V9; global and
range-separated hybrids) with exact
four-index integrals (`jk` = Direct, Stored, or Auto without an auxiliary basis) or with density fitting (`SCF::set_aux_basis`:
J and K fitted, the exact second derivative of the fitted energy as for the gradient - for a range-separated hybrid
also of its short-range exchange, fitted in the erfc metric as in the SCF (2026-12-19, V8); in batches
when the derivative tensors do not fit `memory_mb`), with or without ECPs, in point charges (2026-12-19, Y8; see below); everything else (ROHF, laplacian meta-GGAs such as SCAN-L, VV10, solvent,
other perturbations such as `electric_field`, and what the gradient refuses) throws `std::invalid_argument` - use `hessian_fd` there. **Kohn-Sham:
the grid points and weights move with the atoms**, as in differences of SCF gradients, from which the frequencies differ by less than
0.01 cm^-1 (docs/hessian-analytic.md, "Grid response"). `HessianAnalyticOptions::grid_response = false` holds the grid fixed as pyscf's
Hessian does: faster, but Br2 PBE0/def2-TZVP then has 673i instead of 334 cm^-1. It needs no step and no extra-tight SCF: water HF/def2-SVP is 3e-7
hartree/bohr^2 from pyscf with the default convergence and 2e-9 with `Convergence::tight()` (water, NH3, CO2: <= 1.4e-9
with the convergence of the finite-difference tests, which themselves reach 4e-7; with RI-JK against pyscf
`df.hessian` 1.1e-9, 5.8e-10, 1.3e-8; Kohn-Sham against pyscf `hessian.rks` on the same grid: water LDA, PBE, B3LYP
<= 9e-10 and wB97X 4e-9 at grid level 3, water and NH3 PBE 5e-7 and 2e-7 at level 5, where the two programs' energies
already differ by 3e-10). Cost: alanine/def2-SVP on 16 threads, HF 11 s against 64 s for the 79 gradients of
`hessian_fd` (PBE 23 s against 132 s; HF with RI-JK 19 s against 25 s). `HessianAnalyticOptions`:
`cphf_tolerance` (1e-9, largest residual element), `cphf_max_iterations` (60), `verbosity` (1: the time and, on Linux,
the resident memory of every part), `cphf_batch` (0: right-hand sides per response call from `memory_mb`). `asymmetry` is
here the asymmetry of the unsymmetrised analytic matrix; it shows only errors of the response products, not how well the SCF or the
coupled-perturbed equations are converged (`cphf_residual`: the largest residual of the latter). Unrestricted (2026-12-19, U9): UHF
against pyscf `hessian.uhf` / `df.hessian.uhf` <= 1e-9 (NH2, CH2 triplet, CH3, allyl; exact and RI-JK), UKS PBE and
B3LYP against `hessian.uks` on the same grid <= 7e-10; alanine cation UHF/def2-SVP on 16 threads 43 s against 137 s for
`hessian_fd` (RI-JK: 55 s against 69 s; frequencies within 0.004 cm^-1 of the FD ones). `cphf_block` (true): one subspace for all
right-hand sides of the coupled-perturbed equations; false: conjugate gradients for each. Point charges (2026-12-19, Y8):
`point_charges` with a non-zero strength is differentiated twice (RHF / UHF / RKS / UKS, exact and RI); the charges stay
fixed in space, so the Hessian is over the 3N nuclear coordinates only (no derivatives with respect to the charge
positions; `SCF::source_gradient` has their first derivative) and is not translationally invariant. Water and NH3 in
2-20 charges, CH2 triplet UKS, def2-SVP: within 7e-8 hartree/bohr^2 of five-point differences of DUSK's gradients (HF;
PBE grid 5: the charges' part). `electric_field` and the other perturbations stay refused (`hessian_fd`). Range-separated hybrids with RI-JK
(2026-12-19, V8): against pyscf `df.hessian` fitting the same way <= 2.9e-9 (wB97X, CAM-B3LYP; water, NH3, CH2 triplet
UKS); alanine/def2-SVP wB97X on 16 threads 41 s against 110 s for `hessian_fd` (UKS cation 156 s against 274 s). Meta-GGAs of tau (2026-12-19, V9; TPSS, r2SCAN, M06-L, M11 with RI-JK): against pyscf `hessian.rks` / `uks` on the same grid <= 1.9e-9 (water, NH3, CH2 triplet UKS, grid 5). Laplacian meta-GGAs (2026-12-20, AG1; SCAN-L, r2SCAN-L, BR89, RKS and UKS): semi-numerical, the XC part by differences of analytic first derivatives with the grid moving with the atoms (section "Functionals of the laplacian"), so for them the grid response is included. Meta-GGAs feel the fixed grid more than GGAs (r2SCAN water 2.7e-3 hartree/bohr^2 from the differences with grid response at grid 5, 0.05 cm^-1; CH2 triplet TPSS/STO-3G 16 cm^-1 at grids 3 and 4): use `grid_level` 5 (section 3, "Angular pruning and frequencies": the gaps and costs per level and `grid_pruning`; an open-shell meta-GGA below level 5 gains 4-6x from `grid_pruning = Core`, alanine nothing). Alanine/def2-SVP TPSS RI-J at grid 5 on 16 threads: 496 s against 1452 s for `hessian_fd` (UKS cation 1147 s against 2916 s). Memory (U11): `memory_mb` now bounds the Hessian's work beside what the SCF object
keeps (the coupled-perturbed products go in batches, docs/hessian-analytic.md "Memory"): alanine/def2-TZVP HF peak
resident memory at `memory_mb` 300 / 1000 / 4000 0.70 / 1.42 / 3.45 GB (before 1.40 / 2.11 / 3.62 GB); PBE 0.98 / 1.62 / 4.26 GB (the
RKS SCF itself keeps its grid cache, 0.67 / 0.93 GB at 300 / 1000). The Hessian equals the unbatched one to rounding.

**Grid for Kohn-Sham Hessians with `grid_response = false`.** Use `grid_level` 5: the analytic Hessian then holds the
grid fixed, and the frequencies of water PBE0/def2-SVP are 0.003 cm^-1 from the finite-difference ones at level 5 but 0.09 cm^-1
at level 3, and in a scan of larger systems the analytic-minus-FD frequency gap at level 4 was not smaller than at level 3
(cause not found), so use 5, not 4. With the default, `grid_response = true`, the grid of the SCF will do.
`dusk::Frequencies` also carries `force_constants` (eigenvalues of the projected mass-weighted Hessian, hartree/(bohr^2 amu))
and `n_external` (6, 5 for a linear molecule, 3 for an atom). The C interface has the finite-difference route only
(`dusk_frequencies`); `dusk_cli task=freq freq_method=analytic` uses the analytic one (section 13).

```cpp
dusk::SCF scf(mol, dusk::load_basis(mol, "def2-svp"), o);
dusk::Result r = scf.run();
dusk::HessianResult h = dusk::hessian_analytic(scf, r);            // then frequencies() and thermo() as above
```

Optimiser limits (`OptOptions`): `trust_min` (1e-3 bohr) and `trust_max` (1.0 bohr) bound the trust radius, `drms` and `dmax`
(2.27e-3, 3.4e-3 bohr) are the step criteria of the GAU preset (`opt_drms`, `opt_dmax` in `dusk_cli`).

`OptOptions::hessian` (dusk/opt.hpp) takes such a Hessian (3N x 3N Cartesian) as the optimiser's initial Hessian instead
of the Lindh model: `oo.hessian = dusk::hessian_fd(start, "def2-svp", o).hessian;` (useful for difficult starts; the
internal-coordinate Hessian is its image through the generalised inverse of the Wilson B matrix).

## 13. Command-line driver

`dusk_cli` (`examples/dusk_cli.cpp`, built next to `run_scf`) runs any calculation of the sections above without
writing C++ and prints one JSON object:

```bash
build/win-clang-release/dusk_cli xyz=tests/ref/geom/water.xyz basis=def2-svp method=b3lyp dispersion=d4
build/win-clang-release/dusk_cli xyz=tests/ref/geom/water.xyz basis=def2-svp post="mp2,ccsd(t)" frozen_core=1 density=both
build/win-clang-release/dusk_cli job.inp threads=8 out=job.json
```

Arguments are `key=value` pairs and input files (any argument without `=`): lines `key = value`, `#` starts a comment.
A key on the command line overrides the same key of a file. Keys are case-insensitive, choice values too. An unknown
key, a key given twice in one source, a number that does not parse completely, an integer key with a fraction, a
choice outside its list, or a density a method cannot give is an error: nothing is computed, so a typo never changes a
calculation. Exit code 0: done; 1: the SCF (or with `task=opt` the optimisation) did not converge (the JSON is written, `scf.converged` is false; with
`post` or `gradient` the run ends in error 2 instead, since those refuse an unconverged reference); 2: error, the output is then `{"error": "<message>"}` and the message also goes to
stderr. Library errors (an unknown functional, MP2 on a DFT reference, a gradient of a ROHF run) arrive the same way.

**Geometry and basis**

| key | values (default) | |
|---|---|---|
| `xyz` | path (required) | XYZ file |
| `units` | `angstrom` \| `bohr` (`angstrom`) | unit of the XYZ file and of the point-charge positions |
| `charge`, `multiplicity` | integers (0, 1) | |
| `basis` | name or path (required) | as `load_basis` |
| `basis_dir` | directory (DUSK_BASIS_DIR, else `data/basis`) | `set_basis_directory` |
| `ecp` | `auto` \| `none` \| name or path (`auto`) | `auto`: `load_ecp` of the `basis` name (def2: Rb-Rn), empty for an all-electron basis |
| `aux_basis` | `none` \| `autoaux` \| name (`none`) | `set_aux_basis`; with `jk=auto` it selects RI |

**SCF** (every key is the `dusk::Options` field of the same meaning, section 3 and `options.hpp`)

| key | values (default) |
|---|---|
| `method` | `hf` or any functional name or libxc string DUSK accepts (`hf`); `uff`: the force field, with `task=opt` only |
| `reference` | `rhf` \| `uhf` \| `rohf` (`rhf`; ROHF is experimental, see `options.hpp`) |
| `jk` | `auto` \| `direct` \| `stored` \| `ri` \| `cosx` (`auto`) |
| `cosx_grid` (1), `cosx_overlap_fit` (true) | `Options::cosx_grid_level`, `cosx_overlap_fit` (with `jk=cosx`) |
| `guess`, `guess_basis` | `sad` \| `core` \| `smallbasis` (`sad`); basis of `smallbasis` (`sto-3g`) |
| `convergence` | preset `normal` \| `sloppy` \| `tight` \| `nosphera2` (`normal`) |
| `conv_energy`, `conv_commutator`, `conv_gradient`, `conv_density_rms`, `conv_density_max` | override one threshold of the preset |
| `max_iterations` (100), `diis_size` (8), `damping` (0), `level_shift` (0), `rescues` (0), `broken_symmetry` (0, degrees) | |
| `second_order` | `off` \| `auto` \| `on` (`auto`) |
| `hessian_aux_basis` | name, file, `autoaux` or `none` (`none`) | `Options::hessian_df`: the products of the stability check and of second-order steps density-fitted in this basis; for exact J/K and `jk=cosx` (with `jk=ri` they are fitted anyway). Energies stay those of the main settings |
| `soscf`, `stability_check` | true/false (false); also accepted: 1/0, yes/no, on/off |
| `integral_threshold` (1e-12), `linear_dependence` (1e-7) | |
| `relativity` | `none` \| `x2c` (`none`): sfX2C-1e for all-electron bases (section 6); `light_speed` (137.03599967994) |
| `grid` (3), `radial_points` (0 = from the level), `nl_grid` (0 = two below `grid`) | DFT grids |
| `grid_pruning` | `on` \| `off` \| `core` \| `light` (`on`): `Options::grid_pruning` (section 3, "Angular pruning and frequencies", "Light grids") |
| `memory_mb` (8000), `scratch_dir` (cwd), `spill_write_seconds` (0 = no limit), `threads` (0 = OpenMP default), `ri_single_precision` (false), `ri_mixed_precision` (false) | |
| `solvent_name`, `solvent_eps` | name of `dusk::solvent_names()` (none), dielectric constant (0 = from the name) | implicit solvent (docs/pcm.md); either switches it on |
| `solvent_model`, `solvent_points`, `solvent_radii_scale`, `solvent_probe_radius` | `cpcm` \| `iefpcm` \| `cosmo` (`cpcm`), 50 \| 110 \| 194 \| 302 \| 434 \| 1454 (302), factor on the Bondi radii (1.2), angstrom (0) | need `solvent_name` or `solvent_eps` |
| `verbosity` | 0 (default): silent. The SCF prints to stdout, so with 1 or 2 give `out=` to keep the JSON apart |

**Geometry optimisation** (section 12, "Geometry optimisation"; docs/geomopt.md)

| key | values (default) | |
|---|---|---|
| `task` | `energy` \| `opt` \| `freq` \| `opt+freq` (`energy`) | `opt`: optimise first (`optimize_scf`), then everything else of the run (properties, `gradient`, `post`, `td`, `molden`) at the final geometry; every other `opt_` key needs `opt` or `opt+freq`. `freq`: the finite-difference Hessian, frequencies and thermochemistry at the (final) geometry; every `freq_` key needs `freq` or `opt+freq` |
| `opt_convergence` | `normal` \| `tight` \| `loose` (`normal`) | geomeTRIC's GAU, GAU_TIGHT, GAU_LOOSE (`OptConvergence`) |
| `opt_energy`, `opt_grms`, `opt_gmax`, `opt_drms`, `opt_dmax` | numbers (of the preset) | override one criterion; hartree, hartree/bohr, bohr |
| `opt_coordinates` | `redundant` \| `cartesian` (`redundant`) | `OptCoordinates` |
| `opt_max_steps` (100), `opt_trust` (0.3) | | `OptOptions::max_steps`, initial trust radius |
| `bonds` | `"1-2:1, 2-3:1.5"` (from the distances) | `method=uff`: atoms from 1 and the order of every bond, 1.5 aromatic; docs/geomopt.md, "UFF" |
| `opt_xyz` | path (none) | the final geometry (XYZ, angstrom) |
| `opt_trajectory` | path (none) | every evaluated geometry (multi-frame XYZ; step, energy, grms, gmax in the comment line) |

With `task=opt`, `dispersion` puts the D3 or D4 energy and gradient into the optimised energy; double hybrids are refused; `grid_response` and `verbosity` (one line per step) apply.

**Reaction path** (docs/reaction-path.md): `task=path`, or `task=path+freq` for the frequencies at the highest transition state

| key | values (default) | |
|---|---|---|
| `xyz_end` | path | the structure at the other end, with its atoms in the order of `xyz` |
| `path_workers` (1) | | energies and gradients at the same time; `threads` and `memory_mb` are shared among them |
| `path_explore` (1), `path_detour` (1.5), `path_seed` (1) | | starting paths; displacement (bohr) and random numbers of those after the first |
| `path_start` | path (none) | the first starting path: 3 or more structures from `xyz` to `xyz_end` (XYZ, angstrom) |
| `path_images` (11), `path_error` (1e-3) | | images of a path; hartree, how sure the model has to be of each |
| `path_relax` | `true` \| `false` (`false`) | minimise every image across the path: computed energies |
| `path_max_evaluations` (1500), `path_max_minima` (8) | | where the search stops |
| `path_optimize_ends` | `true` \| `false` (`true`) | minimise the two structures first |
| `path_xyz`, `path_saddles`, `path_points` | paths (none) | the images; the transition states (XYZ, angstrom); every computed point with its gradient (atomic units) |

`opt_convergence` holds for the minima and transition states. JSON: `"reaction_path"`; with `+freq`, here and in the searches below, every minimum and transition state with
vibrations has them as `frequencies` (`imaginary`, `frequencies`, `thermo`, ..., as in the `frequencies` of `task=freq`). Exit code 1 when the ends were not connected.

**Transition states from one structure** (docs/reaction-path.md): `task=saddle`, `task=saddle+freq`

| key | values (default) | |
|---|---|---|
| `saddle_from` | `guess` \| `minimum` (`guess`) | `xyz` is a guess of the transition state, or a minimum to climb from |
| `saddle_along` | groups of 2, 3 or 4 atom numbers, `2,7/3,7` (none) | bonds, angles, dihedrals the reaction changes; without them the `path_explore` softest modes |

`path_workers`, `path_explore`, `path_max_evaluations`, `path_max_minima`, `path_saddles` and `path_points` apply. JSON: `"saddle_search"`, as `"reaction_path"`.

**A selection of transition states out of a minimum** (docs/reaction-path.md): `task=ts`, `task=ts+freq`

| key | values (default) | |
|---|---|---|
| `ts_max_barrier` | kcal/mol (60) | higher ones are not looked for |
| `ts_directions` | int >= 1 (16) | pairs of atoms pushed together, besides every rotation |
| `ts_trivial` | `true` \| `false` (`false`) | also rotations of CH3 and the like, and other exchanges of equivalent atoms below 10 kcal/mol (not inversions at N or P) |

The `path_` keys of `task=saddle` apply; defaults here: `path_explore=2`, `path_max_evaluations=4000`, `path_max_minima=40`. JSON: `"saddle_search"`, with `selection` and
`trivial_left_out`.

**Exploration** (docs/reaction-path.md): `task=explore`, with or without `xyz_end`

| key | values (default) | |
|---|---|---|
| `explore_depth` | int >= 0 (1) | minima so many steps away from the structures given are left uphill too |

The `ts_` and `path_` keys apply; defaults here: `path_max_evaluations=20000`, `path_max_minima=200`. JSON: `"exploration"`.

For every search: `path_rough` (`true`: a functional is searched on a coarse grid, the result refined), `path_external` (a command line: another program gives the energies and forces of the search, docs/reaction-path.md), `path_files` (stem of the files for other programs).

**Relaxed scan** (docs/reaction-path.md): `task=scan`

| key | values (default) | |
|---|---|---|
| `scan_atoms` | 2, 3 or 4 numbers from 1 | a bond, an angle (vertex in the middle), a dihedral |
| `scan_from`, `scan_to` | numbers | angstrom or degrees |
| `scan_points` (11), `scan_back` (`false`) | | points with both ends; also back from the end, the lower energy of each point kept |
| `scan_relax` | `true` \| `false` (`true`) | `false`: the rest of the molecule is not minimised, one energy per point |
| `scan_xyz` | path (none) | the structures |
| `scan_saddle` | `true` \| `false` (`false`) | on from the highest point to the transition state, as `task=saddle` |

JSON: `"scan"` with `values`, `energies`, `forces` (hartree per bohr or radian) and `geometries`.

**Frequencies** (section 12, "Hessian, frequencies, thermochemistry"; docs/hessian.md)

| key | values (default) | |
|---|---|---|
| `freq_method` | `fd` \| `analytic` (`fd`) | `fd`: `hessian_fd_scf`, 6N displaced gradients. `analytic`: `hessian_analytic` from the SCF of the run (RHF / UHF and LDA / GGA / meta-GGA / hybrid RKS / UKS, range-separated included; exact integrals or `aux_basis`; section 12); the Kohn-Sham grid moves with the atoms unless `grid_response=false` (laplacian meta-GGAs: semi-numerical, their XC second derivatives by finite differences with the grid moving with the atoms, section "Functionals of the laplacian") (use `grid=5` for frequencies: alanine wB97X 4.8 / 5.7 / 0.14 cm^-1 from `fd` at levels 3 / 4 / 5 (docs/hessian-analytic.md stage 8), alanine PBE at its minimum 16.5 / 0.66 / 0.01; meta-GGAs are more sensitive: CH2 triplet TPSS/STO-3G 16 / 17 / 0.002 cm^-1; `grid_pruning=core` cuts the open-shell meta-GGA gap 4-6x at levels 2-4 and leaves alanine's unchanged, section 3 "Angular pruning and frequencies"). D3 is added by differences of its own gradient. What it does not cover (`reference=rohf`, VV10, `solvent_name`, ...) ends with exit code 2 |
| `freq_cphf_grid` | 0 to 5 (0) | analytic: grid of the exchange-correlation kernel in the coupled-perturbed equations, 0: that of the SCF. `1` with `freq_cphf_tolerance=1e-6` takes a fifth of the time with a GGA, and frequencies move by up to 0.1 cm^-1 |
| `freq_cphf_tolerance` | hartree (1e-9) | `HessianAnalyticOptions::cphf_tolerance`; needs `freq_method=analytic` |
| `freq_cphf_max_iterations`, `freq_cphf_batch` | int >= 1 (60), int >= 0 (0) | `HessianAnalyticOptions::cphf_max_iterations`, `cphf_batch`; need `freq_method=analytic` |
| `freq_step` | bohr (0.001) | `HessianOptions::step`; with `freq_method=analytic` only together with `dispersion`, whose part is always by differences |
| `freq_temperature`, `freq_pressure` | K (298.15), Pa (101325) | of the thermochemistry |
| `freq_cphf_block` | bool (true) | `HessianAnalyticOptions::cphf_block`: all right-hand sides in one subspace; false: conjugate gradients for each; needs `freq_method=analytic` |
| `freq_symmetry` | `auto` or an integer >= 1 (auto) | rotational symmetry number; auto: from the geometry (2 for water, 3 for ammonia); before 2026-12-19 the default was 1 |
| `freq_symmetry_tolerance` | bohr (0.01) | largest deviation of an atom from its symmetric image for auto |
| `freq_qrrho` | true/false (false) | quasi-RRHO entropy (Grimme 2012) |
| `freq_qrrho_enthalpy` | true/false (false) | quasi-RRHO vibrational energy (Li, Head-Gordon 2015) |
| `freq_qrrho_freq0` | cm^-1 (100) | frequency where the quasi-RRHO weight is 1/2 |
| `freq_qrrho_bav` | kg m^2 or `molecule` (1e-44) | B_av of the free-rotor entropy; `molecule`: its mean moment of inertia |
| `freq_hessian` | true/false (false) | write the Hessian (3N x 3N, hartree/bohr^2) into the JSON |
| `freq_molden` | path (none) | the vibrations as a Molden file, for viewers that show the motion (`dusk::write_molden(file, molecule, frequencies)`); `task=freq` and `opt+freq`, a search writes them with `path_files` |

`task=freq` sets `convergence=tight` with `conv_commutator=1e-9`, `conv_gradient=1e-8`, `conv_density_rms=1e-10`,
`conv_density_max=1e-9` unless `convergence` or a `conv_` key is given (docs/hessian.md: the step study); with
`freq_method=analytic` it sets `convergence=tight` only (no differences amplify the SCF's residual). D3 and D4 enter the Hessian and the
thermochemistry's energy as with `task=opt`; double hybrids, `field` and point charges are refused.

**Point-group symmetry** (docs/symmetry.md)

| key | values (default) | |
|---|---|---|
| `symmetry` | `off` \| `auto` (`off`) | `auto`: `find_symmetry` before the basis is made. **It moves the atoms** to exactly symmetric positions (the shift is printed to stderr with the group order), and every result, `molden` included, belongs to the moved geometry. `scf.symmetry_order` and `scf.symmetry_broken` in the JSON say what the SCF used. Ignored, with one line on stderr, for `task=opt`, `opt+freq` and `freq` with `freq_method=fd` (the atoms move) |
| `symmetry_tolerance` | bohr (0.001) | how far an atom may be from its symmetric image; doubled up to 8 times this where the set found is no group. Above about 0.1 bohr nothing is found (order 1). Needs `symmetry=auto` |

The SCF runs without the symmetry, whatever was found, with a J/K callback (`set_jk_builder`), with `broken_symmetry` and
with `reference=rohf`; a Cartesian basis is refused; a spin density that does not have the symmetry drops it during the run
(`symmetry_broken`). DFT energies differ from the run without symmetry at the level of the grid error (the grids of the
unique atoms are used), as do Hartree-Fock energies with `jk=cosx`; with the other J/K methods Hartree-Fock energies
agree. With a solvent, gradients and dipoles differ by about 1e-5 atomic units (the surface points are not symmetric). In C: `dusk_find_symmetry` (before `dusk_create`, which takes the
moved coordinates), `dusk_symmetrise` (the same for operations the host already has, e.g. a site symmetry with
coordinates rounded as in a CIF) and `dusk_set_symmetry` (`dusk.h`, "POINT-GROUP SYMMETRY"); in python `Lib.find_symmetry` and
`Scf.set_symmetry`.

**Terms, properties, output**

| key | values (default) | |
|---|---|---|
| `field` | `x,y,z` (none) | homogeneous electric field, atomic units, `electric_field` about the origin |
| `point_charges` | `q,x,y,z;q,x,y,z;...` (none) | positions in `units` |
| `point_charges_file` | path (none) | lines `q x y z` (positions in `units`); added to `point_charges` |
| `dispersion` | `none` \| `d4` \| `d3bj` \| `d3zero` (`none`) | D4 energy (`d4_dispersion`) or D3(BJ) / D3(0) (`d3_dispersion`), added in `energy_with_dispersion`; with `gradient=true` its gradient is also added in `gradient_with_dispersion` |
| `d4_functional` | name (`method`) | parameter set of `d4_parameters` (needed when `method` is a libxc string) |
| `d3_functional`, `d3_atm` | name (`method`), true/false (false) | parameter set of `d3_parameters`; `d3_atm=true` sets `s9 = 1` |
| `gradient`, `grid_response` | true/false (false, true) | `SCF::gradient` |
| `eeq` | true/false (false) | EEQ charges |
| `molden` | path (none) | `write_molden` of the SCF orbitals |
| `density_file` | path (none) | every density as text: a line `density <name> <total\|alpha\|beta> <nbf>`, then nbf rows (AO basis, bite order; alpha and beta only for an unrestricted reference). Names: `scf`, `<method>_unrelaxed`, `<method>_relaxed`, `td<n>_unrelaxed`, `td<n>_relaxed` |
| `out` | path (stdout) | the JSON |

**Correlated methods** (section 8; all need a converged HF reference with exact J/K, as the library does)

| key | values (default) | |
|---|---|---|
| `post` | comma list (none) of `mp2`, `mp3`, `mp4sdq`, `mp4`, `ccsd`, `ccsd(t)`, `df-mp2`, `df-ccsd`, `df-ccsd(t)`, `lmp2`, `lccsd`, `lccsd(t)` | each runs on the same reference; `_t` may replace `(t)` (quote `(t)` in a shell) |
| `frozen_core` | `auto`, or the number of orbitals per spin (`auto`) | core orbitals left out of the correlation, for every method and the MP2 part of a double hybrid. `auto` counts the chemical core of each element (C 1, Cl 5, Fe 5, Br 9, I 18, Cm 34 orbitals; what a core potential replaces is taken off), as ORCA and pyscf do, and freezes those orbitals even where a correlated one lies below them (Zn 3s below Si 2p: `dusk::core_first`; ORCA does the same, pyscf does not); a number freezes the lowest orbitals; `0` correlates all electrons and needs a basis made for it |
| `dh_aux` | `none` \| name \| `autoaux` (`none`) | `method` = a double hybrid only: RI basis of its MP2 part (e.g. `def2-svp-rifit`); `none`: exact integrals |
| `density` | `none` \| `unrelaxed` \| `relaxed` \| `both` (`none`) | a double hybrid (no `post`): `relaxed` only (`double_hybrid.densities`); MP2: both; MP3/MP4: unrelaxed; CCSD and CCSD(T): both (for `ccsd(t)` the CCSD(T) density, `triples_density`); local: unrelaxed (closed shell); `df-mp2`: RI-MP2 (`MP2Options::aux_basis` = `corr_aux`) unrelaxed and relaxed on explicit request, `df-ccsd`: unrelaxed (`DFCorrelationOptions::density`, RHF/UHF) on explicit request; the other `df-*` and `reference=rohf`: none. A kind a listed method cannot give is an error |
| `corr_aux` | name \| `autoaux` (none) | fitting basis of `df-*` (required) and of `l*` (optional: exact integrals without it) |
| `cc_conv_energy` (1e-11), `cc_conv_residual` (1e-10), `cc_max_iter` (100), `cc_spin_adapted` (true) | | `CCOptions`; the two thresholds also for `df-*` and `l*` |
| `triples_invariant` | true/false (true) | `CCOptions::triples_semicanonical` |
| `lno_threshold` (1e-6), `pair_threshold` (0), `domain_threshold` (0), `localization` (`pm` \| `boys`) | | `LocalCorrelationOptions` |

A UHF reference sets `open_shell` of the DF and local methods.

**Excited states** (section 15; on the SCF reference: RHF, RKS, UHF, UKS; CIS / TDHF for `method=hf`)

| key | values (default) | |
|---|---|---|
| `td` | `none` \| `tda` \| `rpa` (`none`) | `TDOptions::kind`; every other `td_` key needs it |
| `td_roots` | integer (5) | `nroots` |
| `td_spin` | `singlet` \| `triplet` (`singlet`) | `triplet`; an unrestricted reference gives its whole spectrum and refuses `triplet` |
| `td_solver` | `auto` \| `dense` \| `davidson` (`auto`) | `solver` |
| `td_residual` | number (1e-6) | Davidson `residual` |
| `td_density` | `none` \| `unrelaxed` \| `relaxed` \| `both` (`none`) | difference densities; `relaxed` runs the Z-vector solve |

**Summary.** With `out` the run ends with a short text on the screen: method, convergence, `total_energy`, dipole moment, HOMO and LUMO, and what belongs to the task
(imaginary and lowest frequencies, H and G, barrier and reaction energy, scan, excitation energies), the files written, and a last line that begins with `finished normally` if all went
well, else with `finished, but`, `NOT CONVERGED` or `NOT FOUND`. Without `out` the screen has the JSON alone.

**Output.** One object; numbers in atomic units, non-finite numbers as `null`:

- `program`, `input` (every key as given), `natoms`, `atomic_numbers`, `nuclear_charges` (Z minus ECP core),
  `charge`, `multiplicity`, `nelectrons` (valence with an ECP), `nalpha`, `nbeta`, `nbf`, `nmo`;
- `scf`: `energy`, `components` (`nuclear`, `one_electron`, `coulomb`, `exchange`, `xc`, `perturbation`),
  `converged`, `iterations`, `fock_builds`, `criteria` (the five measures of the last iteration), `s_squared`,
  `lowest_hessian_eigenvalue`, `smallest_overlap_eigenvalue`, `orbital_energies` (`alpha`; `beta` if unrestricted),
  `dipole` (`[x, y, z]`), `mulliken_charges` (per atom, of the effective nuclear charges);
- `double_hybrid` (double-hybrid `method` only: `e_scf`, `e_mp2_os`, `e_mp2_ss`, `c_os`, `c_ss`, `e_pt2`,
  `e_dispersion`, `e_total`, `frozen_core`, `aux_basis`); `energy`: the method's energy, `scf.energy` or, for a
  double hybrid, its `e_total` (`dusk_cli ... method=b2plyp` gives the B2PLYP total here);
- `dispersion` (`model`, `parameters`, `energy`, `e2`, `e3`; for D3 also `atm`; with `gradient=true` also `gradient`) and
  `energy_with_dispersion` (`energy` plus the dispersion; refused for `revdsd-pbep86-d4`, which has its D4, and D4 for
  `dsd-pbep86` unless `d4_functional=` is given: which DSD-PBEP86 set dftd4's `dsdpbep86` belongs to is not checked);
  `eeq_charges`;
  `gradient` (`[[dE/dx, dE/dy, dE/dz], ...]` per atom, hartree/bohr; the SCF gradient with the field and point
  charges, without dispersion) and, with `dispersion`, `gradient_with_dispersion`; with point charges, `point_charge_gradient` (the
  same per charge, `SCF::source_gradient`; the force on a charge is minus it);
- `total_energy`, the last entry: the number to use. `energy`, with the dispersion if `dispersion` is given; with `post` the `e_total` of the last
  method listed there, without dispersion (at the structure the run ends with: after a search the transition state, after a scan its last point);
- `post.<method>`: `mp2`: `e_hf`, `e_corr`, `e_same_spin`, `e_opposite_spin`, `e_singles` (ROHF reference; else 0),
  `e_total`; `mp3`/`mp4sdq`/`mp4`: `e_hf`,
  `e2`, `e3`, `e4_sdq`, `e4_t`, `e_corr`, `e_total`; `ccsd`/`ccsd(t)`: `e_hf`, `e_ccsd_corr`, `e_triples`, `e_ccsd`,
  `e_total`, `iterations`, `iterations_lambda`; `df-*`: `e_hf`, `e_mp2`, `e_mp2_os`, `e_mp2_ss`, `e_mp2_singles`, `e_ccsd`,
  `e_triples`, `e_total`, `naux`, `iterations`; `l*`: `e_hf`, `e_mp2_full`, `e_mp2`, `e_ccsd`, `e_ccsd_corrected`,
  `e_triples`, `e_total`, `n_lno`, `nvir`. `e_total` of `df-ccsd(t)` is `e_hf + e_ccsd + e_triples`, of `lccsd(t)`
  `e_hf + e_ccsd_corrected + e_triples`. With `density`, `densities.unrelaxed` / `densities.relaxed` hold `dipole`,
  `mulliken_charges` and `electrons` (Tr DS) of that density;
- `optimization` (`task=opt`): `converged`, `message`, `evaluations`, `rejected_steps`, `cartesian`, `energy` (the
  optimised energy, D3 included), `energies`, `grms`, `gmax` (one per evaluation) and `final_geometry` (angstrom);
  every other entry belongs to the final geometry;
- `frequencies` (`task=freq`, `opt+freq`): `method` (`fd` or `analytic`), `step`, `evaluations` (6N + 1, or 1),
  `cphf_iterations`, `cphf_residual` (analytic; else 0; the largest residual of the coupled-perturbed equations), `seconds` (wall time of the Hessian), `asymmetry` (largest |H_ij - H_ji| / 2
  before the symmetrisation), `energy` (the reference energy, D3 included), `linear`, `imaginary` (count), `frequencies` (cm^-1,
  imaginary ones negative; any imaginary one also prints a warning on stderr), `reduced_masses`, `masses` (amu), `thermo` (`temperature`, `pressure`, `symmetry_number`,
  `symmetry_detected`, `qrrho_entropy`, `qrrho_enthalpy`, `qrrho_freq0` (cm^-1), `qrrho_bav` (kg m^2), `rotational_constants` (GHz), `energy`, `zpe`, `e_trans`, `e_rot`, `e_vib`, `s_elec`, `s_trans`, `s_rot`, `s_vib`,
  `cv`, `u`, `h`, `s`, `g`; hartree and hartree/K), and with `freq_hessian=true` `hessian`;
- `excited_states`: `kind`, `spin` (`singlet`, `triplet` or `unrestricted`), `solver` (`dense` or `davidson`), `pairs`,
  `iterations`, `products`, and `states`, one object per root: `energy`, `energy_ev`, `oscillator_strength`,
  `transition_dipole`; with `td_density`, `difference_densities.unrelaxed` / `.relaxed` hold the changes of `dipole`
  and `mulliken_charges` (excited minus ground state, no nuclear part) and `electrons` (Tr PS, zero). `density_file`
  writes them as `td<n>_unrelaxed` / `td<n>_relaxed` (n from 1).

Every dipole is nuclear (effective charges) plus electronic, about the origin of the coordinates, so it depends on the
origin for a charged molecule; the field is about the same origin.

Not covered: `Guess::Read` and restarts, CASCI and full CI, ROHF densities after post-HF (the library refuses), the CE
polarisation (two monomers), localised orbitals on their own, Hessian-DF and the remaining solver options of
`options.hpp` (`adiis`, `confirm_convergence`, `soscf_start`, ...): those need the C++ API.

### Worked examples of the features of 2026-12-20

Each line was run with the `dusk_cli` of the branch (water, `tests/ref/geom/water.xyz`, def2-SVP, 4 threads, 0-1 s each);
the key output (a path in the JSON, section 13 "Output") follows as a comment.

```bash
# Analytic frequencies with the CPHF options (freq_cphf_tolerance, freq_cphf_max_iterations, freq_cphf_batch; section 12)
dusk_cli xyz=tests/ref/geom/water.xyz basis=def2-svp method=pbe grid=4 task=freq freq_method=analytic freq_cphf_tolerance=1e-10
#   frequencies.method "analytic", frequencies.evaluations 1, frequencies.cphf_iterations 10,
#   frequencies.frequencies 1539.04 3905.90 4020.88 cm^-1

# Relaxed closed-shell CCSD density (RHF reference: spin-adapted equations, Z-vector from AO J/K builds)
dusk_cli xyz=tests/ref/geom/water.xyz basis=def2-svp post=ccsd frozen_core=1 density=relaxed
#   post.ccsd.e_total -76.17175672740, post.ccsd.densities.relaxed.dipole[2] -0.801035

# CCSD(T): unrelaxed (triples_density) and relaxed density (RHF: closed-shell route, (T) included; AA4)
dusk_cli xyz=tests/ref/geom/water.xyz basis=def2-svp "post=ccsd(t)" frozen_core=1 density=both
#   post.ccsd(t).e_total -76.17474258607 (e_triples -0.00298586),
#   dipole[2] unrelaxed -0.795693, relaxed -0.795585

# RI-MP2 relaxed density and RI-CCSD unrelaxed density (corr_aux is required; the density kind is explicit)
dusk_cli xyz=tests/ref/geom/water.xyz basis=def2-svp post=df-mp2 corr_aux=autoaux density=relaxed
#   post.df-mp2.e_total -76.16461903764, densities.relaxed.dipole[2] -0.807169
dusk_cli xyz=tests/ref/geom/water.xyz basis=def2-svp post=df-ccsd corr_aux=autoaux density=unrelaxed frozen_core=1
#   post.df-ccsd.e_total -76.17185235340, densities.unrelaxed.dipole[2] -0.799043

# X2C gradient (section 6; HBr, all-electron DZP-DKH basis)
dusk_cli xyz=tests/ref/geom/hbr.xyz basis=tests/ref/dzp-dkh.gbs relativity=x2c gradient=true
#   scf.energy -2604.89107535, gradient[0] = [~0, ~0, -0.01184266], gradient[1] = [~0, ~0, +0.01184267]
```

The relaxed and unrelaxed densities differ in the dipole as the table of section 8 says. Logs of this run: `$D/logs/ab6/run2` on the cluster.

Verification (`python -I tools/check_dusk_cli.py <dusk_cli> <scratch dir> [parallel runs] [threads] [sections]`,
tolerances fixed beforehand, most of them the test suite's), 2026-12-04, 357 runs, 783 checks, none failed; the
excited-state section (`K`, the last two rows) was added and run alone on 2026-12-05, 26 runs, 166 checks, none
failed; the ROHF-MP2 row (section `N`) was run with the rest on its branch on 2026-12-05: 365 runs, 815 checks,
none failed:

| what | reference | checks | largest difference / tolerance |
|---|---|---|---|
| SCF energies, components, dipoles of all 53 cases of `tests/ref/pyscf_orca.json` (HF, UHF, ROHF, 20 functionals, RI, ECP, field, point charges; dipoles of the ECP cases too) | pyscf, ORCA | 509 | 0.35 (r2SCAN UKS Coulomb energy, 7e-6 of 2e-5) |
| MP2 water, CH3, OH, frozen core 0 / 1 | pyscf (`test_mp2.cpp`) | 6 | 3e-11 Eh of 1e-8 |
| CCSD, (T), CCSD density dipole, water RHF and OH UHF, frozen core 0 / 1 | pyscf (`test_cc.cpp`) | 20 | 5e-9 au of 1e-5 |
| MP3, MP4(SDQ), MP4 energies and density dipoles | ORCA AUTOCI (`orca_mpn.json`) | 27 | 2e-8 Eh of 1e-7 |
| DF-MP2, DF-CCSD, DF-(T), exact MP2 / CCSD / (T), RHF and UHF | pyscf (`df_corr_pyscf.txt`, `df_uhf_pyscf.txt`) | 30 | 1e-10 Eh |
| MP2 and DF-MP2 on ROHF: CH3, NH2, OH, O2, frozen core 0 / chemical core | pyscf, ORCA (`rohf_mp2.txt`) | 32 | 1.4e-10 Eh of 1e-9 |
| SCF (HF, PBE), relaxed MP2, CCSD and CCSD(T) dipoles | -dE/dF of the driver's own energies in a field (Richardson) | 7 | 4e-10 au |
| analytic gradients: HF, PBE, RI-B3LYP, UHF, HI with ECP | central differences of the driver's energies (bohr input) | 45 | 1e-9 Eh/bohr |
| D4 energies (all functionals of `d4_ref.json`) and EEQ charges, bohr input, charged and open-shell molecules | dftd4-python | 135 | 5e-15 Eh |
| local CCSD(T) and DF-LMP2 with every LNO kept | the canonical result | 2 | 1e-17 Eh |
| `jk=direct`, `jk=stored` | pyscf | 2 | 6e-14 Eh |
| CIS, TDHF, TDA, TDDFT energies and oscillator strengths, water HF / PBE / B3LYP singlets and triplets, methyl UHF / UKS PBE (`td=tda`, `td=rpa`; section 15) | pyscf (`tddft_pyscf.json`) | 162 | 1.9e-8 Eh of 1e-7 |
| relaxed TDHF singlet and TDA PBE triplet difference dipoles, electrons of the difference density | -dw/dF of the driver's own excitation energies (Richardson) | 4 | 7e-10 au of 1e-5 |

Mulliken charges and dipoles of water (RHF), OH (UHF) and HI (def2-SVP with its ECP) agree with pyscf 2.15.1
(`mulliken_pop`, `dip_moment`) to 2e-8; that run is not part of the script (pyscf is on the cluster).
## 14. Linear-response products (TDHF, TDDFT, CPKS; issue #40)

`dusk::response_products` returns the first-order change of the Fock (Kohn-Sham) matrix for trial density changes,
the building block of TDA / RPA excitation energies, coupled-perturbed equations and stability analyses. It works on
the converged `Result` of the same `SCF` object, with the J/K builders and the grid that SCF used:

```cpp
#include <dusk/response.hpp>

dusk::Result r = scf.run();
// TDA/RPA trial of the pair (i, a): X = c_i c_a^T (non-symmetric is fine)
std::vector<dusk::Matrix> trial = {X1, X2, X3};
dusk::ResponseProducts p = dusk::response_products(scf, r, trial, dusk::ResponseSpin::Singlet);
// dF = p.J[t] - p.K[t] + p.fxc[t];  C^T dF C gives the (A + B) or A column of the pair
```

| `ResponseSpin` | trials | spin density change | returned |
|---|---|---|---|
| `Singlet` | one X each (restricted reference) | dD_alpha = dD_beta = X | alpha (= beta) change |
| `Triplet` | one X each (restricted reference) | dD_alpha = X, dD_beta = -X | alpha change (beta: minus it) |
| `Unrestricted` | pairs: `trial[2t]` alpha, `trial[2t+1]` beta | as given | per spin |

Conventions are those of `Wavefunction::D`: a restricted dD_alpha is half the change of the total density, and
`J = J[dD_alpha + dD_beta]`, `K = ax K[dD_s] + bx K_erfc(omega)[dD_s]` (the functional's exact-exchange coefficients,
as in the Fock build), `fxc` the XC kernel applied to dD. With X = c_j c_b^T the singlet product projected on
(i, a) is 2 (ia|jb) - ax (ij|ab) + f_xc, pyscf's singlet A coupling; c_j c_b^T + c_b c_j^T gives A + B, the
antisymmetric combination A - B.

- **Non-symmetric trials.** J and fxc depend only on the symmetric part (an antisymmetric matrix changes no
  density). K is that of the matrix as passed: exact builders (Direct, Stored, spilled to disk) use bite's
  `nonsymmetric_k`; RI-K takes the antisymmetric part from the whole fitted tensor, which needs 16 nbf^2 naux bytes
  next to the B tensor held in core, all within 3/4 of `Options::memory_mb`, and is refused with
  `std::invalid_argument` otherwise (a shortcut for small and medium molecules). A host builder
  (`SCF::set_jk_builder`) gets symmetric matrices only, so non-symmetric trials there need a functional without
  exact exchange. A matrix with max|X - X^T| <= 1e-12 max|X| (for example C_o U C_v^T plus its transpose from two
  separate products) counts as symmetric: its symmetric part is used, and the K change is below 1e-12 relative.
- **Builders.** Exact four-index or density fitting, whatever the SCF used (no separate response basis; RI-J plus
  exact K is not offered). Range-separated hybrids (CAM-B3LYP, wB97X) add the short-range K with the SCF's omega.
- **fxc.** LDA, GGA and meta-GGA: analytic (libxc second derivatives, one kernel pass per trial). On DUSK's grid the
  meta-GGA products equal pyscf's `nr_rks_fxc` / `nr_uks_fxc` within 7e-12 relative (TPSS, SCAN, r2SCAN, M06-L, RKS
  and UKS) and the Richardson central difference of DUSK's own potential within 1e-11. Meta-GGAs that need the
  laplacian (and a libxc built without second derivatives; `XC::analytic_kernel()`), and the VV10 part of any
  functional: central difference of the XC potential along each trial, step 1e-4 / max|dD| (`xc_step` for the
  former), two XC evaluations per trial; its step error, estimated against twice the step, was 1.3e-9 (TPSS) and
  1.4e-9 (r2SCAN) of the product on water. The second-order solver's first step (issue #37) keeps the secant
  difference over 0.1 of the step for every meta-GGA.
- **Refused**: ROHF, `Singlet`/`Triplet` on an unrestricted reference, a `Result` that is not the object's last
  `run()`, active perturbations with a second derivative.

Verification (`tests/test_response.cpp`): the products equal the central difference of DUSK's own Fock matrix
(`FockModel::build`) to 1.3e-9 relative for HF, PBE, B3LYP, wB97X and TPSS, singlet, triplet and unrestricted; traces
of J and K of a non-symmetric density agree with pyscf's `get_jk(hermi=0)` (exact, density-fitted, wB97X exchange);
TDA and RPA excitation energies built from the products agree with pyscf's `tdscf` `get_ab`, see
[crosscheck.md](crosscheck.md#linear-response-products-issue-40-2026-12-04); "response: analytic meta-GGA kernel against
pyscf (TPSS, SCAN, r2SCAN, M06-L; RKS and UKS)" compares traces of the kernel products with pyscf on DUSK's own grid
(`tools/gen_response_refs.py --kernel`, tolerance 1e-8 relative).

## 15. Excited states: TDA, RPA, CIS, TDHF, TDDFT (issue #41)

`dusk::tddft` (`include/dusk/tddft.hpp`) gives the lowest excited states of a converged RHF, RKS, UHF or UKS reference,
on top of the products of section 14 (same J/K builders and grid as the SCF). With `method = "hf"` TDA is CIS and RPA
is TDHF.

```cpp
#include <dusk/tddft.hpp>

dusk::Result r = scf.run();
dusk::TDOptions t;
t.nroots = 5;
t.kind = dusk::TDKind::RPA;   // or TDA
t.triplet = false;            // restricted reference only
t.relaxed = true;             // also the relaxed difference densities (one Z-vector solve for all roots)
dusk::TDResult x = dusk::tddft(scf, r, t);
for (const dusk::ExcitedState& s : x.states) { /* s.energy, s.oscillator_strength, s.transition_density, ... */ }
```

| `TDOptions` | default | |
|---|---|---|
| `nroots` | 5 | lowest roots, ascending |
| `kind` | `RPA` | `TDA`: A X = w X; `RPA`: full response |
| `triplet` | false | restricted reference: M_S = 0 triplets instead of singlets. Refused for an unrestricted reference (its states are not spin-adapted, the spectrum holds both) |
| `solver` | `Auto` | `Dense` up to `dense_max_pairs` occupied-virtual pairs (both spins) when it fits the memory (below), else `Davidson` |
| `dense_max_pairs` | 200 | dense costs one product per pair (two for RPA with exact exchange), Davidson about 2 `nroots` per iteration |
| `residual`, `max_iterations` | 1e-6, 100 | Davidson: largest residual norm of a root (energy error about its square) |
| `relaxed`, `z_residual` | false, 1e-9 | relaxed difference densities; Z-vector residual relative to the right-hand side |

Solvers. Dense builds A (TDA) or A + B and A - B (RPA) column by column from the products and diagonalises
(A - B)^1/2 (A + B) (A - B)^1/2. Davidson: TDA the usual one with the orbital-energy-difference preconditioner; RPA the
Stratmann-Scuseria-Frisch form (X + Y and X - Y in one subspace, the small problem solved in the same symmetric
form). Every guess vector (the lowest max(2 `nroots`, `nroots` + 3) pairs) keeps a root that gets corrections; only the
lowest `nroots` must converge. With corrections for `nroots` roots only, ethylene PBE's bright pi pi* (TDA root 3 of 5),
whose Ritz value starts above the five lowest, was never found. Without exact exchange A - B is diagonal and needs no product. RPA throws `std::runtime_error` when A - B is not
positive definite (a reference instability: use TDA). Roots with w^2 <= 1e-6 (imaginary or zero, w <= 1e-3 Eh as pyscf's
`positive_eig_threshold`) are skipped as pyscf and occ skip them: `TDResult::skipped` counts them, a warning is printed at
verbosity >= 1, and the states are the next real roots (fewer than `nroots` only when the space has no more).

Per root (`ExcitedState`), per spin s (a restricted reference fills both):

- `energy` (Eh); `X`, `Y` (nocc_s x nvir_s, in the MO basis of `r.wfn.C`, `Y` empty for TDA), normalised
  sum_s (X.X - Y.Y) = 1. Restricted singlet: X_alpha = X_beta = x / sqrt(2); triplet: X_beta = -X_alpha;
- `transition_density` T_s = C_occ (X + Y)_s C_vir^T (AO, not symmetric): <0|O|n> = sum_s sum_mn T_s(m, n) O(m, n);
- `transition_dipole` d = <0|r|n> (electronic, about the origin; its sign is arbitrary) and `oscillator_strength`
  2/3 w |d|^2 (length gauge; zero for triplets). Roots of a degenerate group have no unique per-root strength, only
  their sum is defined;
- `difference_density`, unrelaxed: C_vir (X^T X + Y^T Y) C_vir^T - C_occ (X X^T + Y Y^T) C_occ^T, tr(P_s S) = 0;
- `relaxed_difference_density` (with `relaxed`): the unrelaxed one plus the orbital relaxation from the Z-vector
  (Furche and Ahlrichs 2002). Its expectation value of a one-electron operator is the derivative of w with respect to
  that operator added to h, so the excited-minus-ground dipole is -sum_s tr(P_s r).

`TDResult` also reports `pairs`, `dense`, `iterations` and `products` (trial matrices passed to `response_products`,
Z-vector included: the cost measure).

**Z-vector solver.** `dusk::z_vector(scf, r, rhs, spin, tol, max_iterations)` solves the coupled-perturbed HF / KS
equations (A + B) Z = rhs for any number of right-hand sides at once (preconditioned conjugate gradients, one product
per right-hand side and iteration). `rhs` are nocc x nvir matrices in the MO basis, laid out as the trials of
`response_products`: `Singlet` / `Triplet` one (alpha) matrix per right-hand side, `Unrestricted` two (alpha, beta).
For a right-hand side -dE/dx_ia the relaxation density is (C_occ Z C_vir^T + its transpose) / 2 per spin. The same
solver gives static polarisabilities (right-hand side: the dipole integrals in the occupied-virtual block).

Memory. The solver's own vectors stay within half of `Options::memory_mb`: products in batches of at most 32 trials
(about 5 nbf^2 doubles per trial and spin), `Auto` takes Davidson when the dense matrices (3 N^2 doubles for TDA, 5 N^2
for RPA, N pairs) do not fit, and the Davidson subspace is capped to fit. `TDSolver::Dense`, or a Davidson subspace
smaller than 4 (TDA 2) vectors per guess vector, over that limit throws `std::invalid_argument`.

Limits. The third XC derivative of the relaxed density is a central difference of the analytic kernel (step 1e-5;
1e-4 with VV10 or a laplacian meta-GGA, there a second difference of the potential). Laplacian meta-GGA kernels are
finite differences, and their TDDFT products use the step 1e-5 / max|dD| instead of the 1e-4 of section 14: at 1e-4
the step error made the products asymmetric by about 2e-8 of a residual, which the Davidson cannot remove (water
r2SCAN RPA, while its kernel was a difference, stalled at 1.8e-8 against `residual` 1e-8). Relaxed dipole minus a
Richardson finite field (water def2-SVP, grid 3, field steps 5e-4 / 2.5e-4): PBE, TPSS within 1e-8 au, r2SCAN RPA
-5.5e-8 au (finite-difference kernels: 6e-7; third-derivative step 1e-4 with the analytic kernel: -9.4e-8; the rest
does not change from 1e-5 to 3e-6). The finite field itself scatters by +-1.5e-8 au over field steps 1.7e-4 to 7e-4,
and r2SCAN's w(F) has a large fifth-order term: from steps 1e-3 / 5e-4 the extrapolation is 1.4e-7 au off. A host J/K builder
(`SCF::set_jk_builder`) serves pure functionals only: CIS, TDHF and every hybrid TDA or RPA need non-symmetric (TDA) or
antisymmetric (RPA A - B) exchange products, which section 14 refuses for it (`std::invalid_argument`). Not offered:
spin-flip, ROHF references, excited-state gradients beyond the density.

Verification (`tests/test_tddft.cpp`, suite `tddft`; tolerances fixed before the numbers were seen;
[crosscheck.md](crosscheck.md#excited-states-issue-41-2026-12-04)): CIS, TDHF, TDA and TDDFT singlets and triplets of
water (HF, PBE, B3LYP) and the unrestricted methyl radical (UHF, UKS PBE) against pyscf 2.15.1 `tdscf`: energies within
1.9e-8 Eh (tolerance 1e-7), oscillator strengths within 3.4e-8 (1e-6); Davidson against dense within 2e-13 Eh (1e-8);
tr(P S) of every difference density below 6e-15 (1e-10); the relaxed difference dipole equals the finite-field
derivative of w (Richardson) within 1e-8 au (1e-5) for CIS, TDHF singlet and triplet, PBE, B3LYP, UHF and UKS, where
the unrelaxed one is off by 0.06 to 0.33 au, and within 1e-7 au (fixed after measuring) for TPSS and r2SCAN; `z_vector` reproduces the finite-field polarisability within 3e-8 au.
Against NoSpherA2's `ref_water_relaxed.txt` (pyscf five-point finite field, first singlet of water, HF / PBE / PBE0,
TDA and RPA; `tests/ref/tddft_relaxed_pyscf.inc` from `tools/gen_tddft_relaxed_refs.py`): w within 1.8e-8 Eh (HF
tolerance 1.8e-7, DFT 1e-6), relaxed difference dipole within 1.6e-8 au (HF, PBE) and 2.4e-7 au (PBE0; tolerance
1e-6 HF, 1e-5 DFT).

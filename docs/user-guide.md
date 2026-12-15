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
`def2-tzvp`, `cc-pvdz`, `cc-pvtz`, `cc-pvqz`, `cc-pv6z`; auxiliary sets `def2-universal-jkfit`, `def2-svp-rifit`,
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
| `jk` | `Auto` | `Direct`, `Stored` (integrals in memory), `RI` (density fitting), `Auto` picks |
| `guess` | `SAD` | `Core`, `SAD`, `SmallBasis` (a `guess_basis` calculation projected up), `Read` |
| `convergence` | energy 1e-7, commutator 1e-6, ... | all five criteria must hold |
| `second_order` | `Auto` | trust-region second-order solver when DIIS stalls; `On`, `Off` |
| `hessian_df` | false | NoSpherA2's `hessian_df_basis`: exact Fock builds, density fitting (auxiliary basis from `SCF::set_hessian_aux_basis`) only in the second-order solver's Hessian products |
| `damping`, `level_shift` | 0 | for difficult cases |
| `stability_check` | false | lowest orbital-Hessian eigenvalue after convergence; follows saddle points downhill |
| `broken_symmetry` | 0 | degrees of HOMO-LUMO mixing in the UHF guess, to reach broken-symmetry solutions |
| `grid_level` | 3 | DFT grid, 1 (coarse) .. 5 (reference) |
| `grid_radial_points` | 0 | radial points per atom instead of the level's count (0 = from the level); SCAN wants 300 to 400 where level 5 has 150 |
| `nl_grid_level` | 0 | grid of the VV10 double integral (section 4): 0 = two levels below `grid_level`, or 1..5 |
| `linear_dependence` | 1e-7 | overlap eigenvalues below it are projected out (`nmo < nbf`). If the smallest kept one is below 1e-4 the density-change criteria are judged in the orthonormal basis; below 1e-6 (`Result::near_linear_dependence`, `smallest_overlap_eigenvalue`) a warning is printed at `verbosity` >= 1 as well (subsection below) |
| `memory_mb` | 8000 | budget for stored integrals and the RI tensor |
| `ri_single_precision` | false | RI tensor in single precision: half the memory, energy error about 1e-6 Eh (also switched on by the environment variable `DUSK_RI_SINGLE`) |

For SCAN, set `grid_radial_points` to 300 to 400: level 5's 150 radial points leave 2.3e-5 Eh on water, 400 points are within
1e-8 Eh of pyscf's converged grid (r2SCAN and the GGAs do not need it).

#### Grid levels and heavy elements (2026-12-04)

The radial count of a grid level depends on the row of the atom: H-He, Li-Ne, Na-Ar, K-Kr, Rb-Xe, Cs-Rn
(`src/dft/grid.cpp`, `make_grid`). Rb-Xe and Cs-Rn have more radial points on levels 1 to 4 than the rows above them
(Rb-Xe 70 / 90 / 110 / 130, Cs-Rn 90 / 110 / 130 / 150; level 5 has 200 from Na on), so that their radial error per atom
is no larger than a light atom's on the same level; before, Hg was 1e-3 Eh off on level 1 and 4e-6 on level 3. With an
ECP the same counts apply (by Z). Points whose weight is below 1e-15 / Z^3 are dropped from Na on (H-Ne: 1e-15). Grids
of H-Kr are unchanged by the radial part; the cutoff change moves Na-Ar results by up to 6e-8 Eh on level 5 and 1e-9 on level 4.
Not changed: the angular orders. Compact molecules with Na-Ar or heavier atoms (CCl4, [PdCl4]2-) keep 1e-5 Eh of
angular error on levels 3 and 4; use level 5 for reference values. Measurements: [crosscheck.md](crosscheck.md),
"Grid for heavy elements, rows 5 and 6".

#### Threads and small molecules (issue #30)

Nothing to set. The SAD guess solves the atoms of different kinds (element, shells, ECP) at the same time, one thread
each, with their integrals stored in memory. Those integrals come on top of the molecule's J/K builder: together the
atoms may use 1/16 of `memory_mb`, split evenly among them, and an atom whose integrals do not fit its share runs
integral-direct (silently, same density). The atomic densities agree with the integral-direct ones to round-off, so converged
energies move by less than 1e-10 Eh (4e-11 on sucrose, the convergence threshold's scale). A DFT run keeps the XC
block buffers of one accumulation chunk (about 64 MB) between iterations instead of allocating them each time; they are
not counted in `memory_mb`. What to expect from more threads on a molecule of 10 to 30 atoms: the RI-J step reads
the whole three-index tensor twice per iteration and is limited by memory bandwidth, not by cores; the Fock-matrix
diagonalisation runs on one thread below 1000 basis functions (threaded LAPACK was slower there, measured again for this
change); the remaining time is spread over many short steps. Measurements and the thread counts at which each case stops
gaining: [performance.md](performance.md), "Small-molecule fixed costs and thread scaling".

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

## 4. Density functionals

`method` takes an alias (`lda`/`svwn`, `svwn5`, `pbe`, `blyp`, `b3lyp`, `b3lyp5`, `pbe0`, `tpss`, `scan`,
`r2scan`, `wb97x`, `vv10`, `lc-vv10`, `wb97x-v`, `wb97m-v`, `b97m-v`, `scan-l`, `r2scan-l`) or libxc names,
comma-separated for exchange and correlation:

```cpp
opt.method = "pbe";
opt.method = "gga_x_pbe,gga_c_pbe";        // the same
opt.method = "hyb_gga_xc_b3lyp";
opt.method = "wb97x-v";                    // = "hyb_gga_xc_wb97x_v", with VV10 non-local correlation
```

LDA, GGA, meta-GGA (also those that need the laplacian of the density), global and range-separated hybrids and
VV10 non-local correlation are supported. Refused with `std::invalid_argument` and the reason: unknown names,
Yukawa range separation, functionals for which libxc has no energy or no potential, two VV10 components in one
method, elements beyond Z = 86. Double hybrids: see "Double hybrids" below; the ones not listed there are refused.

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

### Functionals of the laplacian

Meta-GGAs that need the laplacian of the density (`scan-l`, `r2scan-l`, `mgga_x_br89`, ...) use the second
derivatives of the basis functions on the grid; nothing has to be set. They are more sensitive to the grid than
the tau-based ones: E_xc of one water density moves by 3e-6 Eh (r2SCAN-L) and 9e-5 Eh (SCAN-L) between
`grid_level` 4 and 5, against 5e-7 Eh for Becke-Roussel 89. pyscf does not run these functionals; E_xc of the
HF density of water was compared with libxc called on pyscf's (150, 974) grid: BR89 2e-8 Eh, r2SCAN-L 3e-6 Eh,
SCAN-L 1e-5 Eh (the last two limited by the grids of both programs). The second-order solver takes their
response from a finite difference of the potential, as for every meta-GGA.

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
Vxc, e.g. about 50 MB for gly15 def2-SVP PBE) is taken out of the AO cache's quarter of `memory_mb`.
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
  the functional's `c_os`, `c_ss`. Frozen core: by default the chemical core as ORCA and pyscf freeze it (H-He none,
  Li-Ne 1s, Na-Ar 1s2s2p); `frozen_core` sets the number per spin (needed beyond Ar).
- `revdsd-pbep86-d4` includes its D4 (`e_dispersion`); for the others add D4 yourself if wanted (`d4_parameters`
  knows `b2plyp`, `b2gpplyp`, `mpw2plyp`, `pwpb95`, `pbe0_dh` and ignores `-` and `_`, so the method names work too). `dsd-pbep86` is the set Kozuch and Martin fitted
  WITHOUT dispersion; their dispersion-corrected sets (DSD-PBEP86-D3BJ: 0.69 / 0.44 / 0.52 / 0.22) are other functionals
  and are not implemented.
- The SCF part may use any J/K method (RI-JK too); `mp2(scf, r, {.relaxed = false})` and `df_correlation` with
  `ccsd = false` also accept the SCF part of a double hybrid (unscaled MP2). `double_hybrid` asks `mp2` for energies
  only (`MP2Options::density = false`: no amplitudes or density kept).
- Only the C++ API gives the total: the C API (`dusk_set_options`) and the occ input reader refuse a double-hybrid
  method, since their energy would be the SCF part alone. `dusk_cli` gives the total (below) and refuses `post`,
  `density` and `gradient` with a double hybrid.
- Refused with `std::invalid_argument`: `SCF::gradient` and `response_products` (the MP2 part has no derivative or
  response here), relaxed MP2 densities on a double-hybrid reference, RestrictedOpen.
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

## 6. Effective core potentials

```cpp
#include <dusk/ecp.hpp>

dusk::SCF scf(mol, dusk::load_basis(mol, "def2-svp"));
scf.set_ecp(dusk::load_ecp(mol, "def2-svp"));   // before run(); a no-op for an all-electron basis
```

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
differences; the perturbed (T) is evaluated in the semicanonical basis of f + V). RHF and UHF, with or without frozen core (on either reference it runs the spin-orbital equations on
full spin-orbital tensors, as `frozen_orbital_perturbation` does); frozen-core orbitals keep occupation 1.
`triples_density` without `triples` and `density` throws `std::invalid_argument`. Cost: the (T) step does a few more matrix
products per occupied triple than the (T) energy alone and, for the occupied-occupied block, a second pass over the
triples (see "Memory of the CCSD(T) density" below), and the Lambda equations are those of the CCSD density with a
constant extra term (water in def2-SVPD, 41 basis functions: 27 s on 2 threads, 2.2 GB,
almost all of it CCSD and Lambda).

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
`CCResult::triples_kept` says which ran). Both give the same density to rounding. Water dimer cc-pVDZ, 2 frozen: 3.9 GB
kept (peak 1.6 -> 4.9 GB), the (T) step
0.57 [0.34, 0.79] of its old time (n = 5, `docs/performance.md`). Lower `memory_mb` to trade the memory for time.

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
the same either way (test "cc: relaxed-density triples is the same for the invariant and the canonical (T) density"). RHF and UHF, with or without frozen core (on an RHF reference it runs the spin-orbital equations, as
`triples_density` does). Checked against central differences of the energy in a field
(steps 4e-3 and 2e-3 a.u., Richardson): water RHF and OH UHF in def2-SVP agree to 2e-9 a.u. for CCSD and CCSD(T).
`relaxed_density` without `density`, or together with `frozen_orbital_perturbation`, throws `std::invalid_argument`.
With `.triples_semicanonical = false`, two orbitals of one spin that are degenerate within 1e-6 Eh are only accepted
when the (T) energy is stationary for their rotation (degeneracy by symmetry in a totally symmetric state); otherwise
`std::runtime_error`. The default has no such limit.
Cost on top of the unrelaxed density: one more reverse pass that also differentiates with respect to the integrals,
and two dense arrays of (2 nmo)^4 numbers (the symmetrised two-particle derivative and the integrals with one general
index) next to the ones `cc` already holds, plus a Z-vector solve. Time and memory of this step were not measured
separately (the water def2-SVP test, four energy and two relaxed-density runs, takes 8 s on 2 threads). For a degenerate open-shell state (OH is 2-Pi) only a field that keeps the state apart from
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
The closed-shell ladder keeps (ac|bd) as its parts symmetric and antisymmetric in (c, d): half the memory of that
block. Some runs peak higher than before (benzene CCSD(T) 3.0 -> 3.4 GB): tensors freed during `cc()` and `mpn()` are
kept for reuse until the call returns; `memory_mb` does not count them. The (T) part of the CCSD(T) density
(`CCOptions::triples_density`) runs on as many threads as `memory_mb` leaves room for, each thread after the first
holding a copy of the derivative tensors: with a `memory_mb` below what `cc()` already holds it runs on one thread
(CH3CHO def2-SVP: 3.4 times faster than before at 8 threads with the default `memory_mb`).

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
dusk::LocalCorrelationResult r = dusk::local_correlation(scf, hf, {.frozen_core = 1, .ccsd = true, .aux_basis = &aux});
```

`df_correlation` fits every (pq|rs) with the Coulomb metric; with the same auxiliary basis it gives pyscf's DF-MP2 /
DF-CCSD / DF-(T) (tests: within 3e-11 Eh). Energies only; DF-CCSD still builds all n^4 fitted integrals.
`LocalCorrelationOptions::aux_basis` fits the full-molecule (ia|jb) and every cluster; with `domain_threshold` a
cluster is fitted with the auxiliary functions on its domain atoms only. Zero thresholds give `df_correlation`'s
numbers. `DFCorrelationOptions::open_shell = true` accepts a UHF reference: fitted UMP2 and spin-orbital DF-CCSD /
DF-(T) (against pyscf's dfump2 / dfuccsd with the same auxiliary basis: within 5.2e-11 Eh for OH and CH3).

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
`blyp`, ...) and throws `std::invalid_argument` for an unknown name. Z = 1..103, non-periodic, energy only (no gradients
yet), coordinates in bohr. `wb97x` (alias `wb97x-2008`) is the set fitted for the original 2008 functional, which is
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
complete program. DUSK is a static library only, so languages that load shared libraries at run time (Python
ctypes) cannot use it yet.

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
| `verbosity` (top level) | string | `Options::verbosity` | `silent`, `minimal`: 0; `normal`: 1; `verbose`, `debug`: 2; another word is taken as `normal` (as occ does), with a note |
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

Refused with an error (they would change the result and DUSK has no counterpart): `scf.solvent_name`,
`scf.xdm = true`, a nonzero `scf.orbital_smearing_sigma`, `scf.point_charge_file` (add `dusk::point_charges` to
the SCF instead), `scf.frequencies = true`, a `driver` other than `energy`, the methods `ghf`, `rohf`, `mp2`,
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
| LDA, GGA, meta-GGA, global hybrids, range-separated hybrids (RKS and UKS) | perturbations without a gradient at a non-zero strength (`one_electron_perturbation`, callbacks, your own terms unless they override `nuclear_gradient`) |
| exact four-index integrals (`JKMethod::Direct`, `Stored`) | a basis whose linear dependencies were projected out (`nmo < nbf`) |
| density fitting (`JKMethod::RI`, an auxiliary basis): RI-J, RI-K, short-range RI-K | density fitting with a linearly dependent auxiliary basis (directions of the fitting metric dropped) |
| effective core potentials | density-fitted exchange whose fitted tensor did not fit `Options::memory_mb` |
| external electric fields and point charges (`electric_field`, `point_charges`), with the forces on the charges | |
| | VV10 functionals (`wb97x-v`, ...) and functionals of the density laplacian (`scan-l`, ...) |
| | a run with `set_jk_builder` (the host's J/K are not differentiated) |
| | a run that did not converge; a `Result` that is not the last `run()`'s (run stamp); second derivatives; gradients of MP2 and coupled cluster |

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
calculation. Exit code 0: done; 1: the SCF did not converge (the JSON is written, `scf.converged` is false; with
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
| `method` | `hf` or any functional name or libxc string DUSK accepts (`hf`) |
| `reference` | `rhf` \| `uhf` \| `rohf` (`rhf`; ROHF is experimental, see `options.hpp`) |
| `jk` | `auto` \| `direct` \| `stored` \| `ri` (`auto`) |
| `guess`, `guess_basis` | `sad` \| `core` \| `smallbasis` (`sad`); basis of `smallbasis` (`sto-3g`) |
| `convergence` | preset `normal` \| `sloppy` \| `tight` \| `nosphera2` (`normal`) |
| `conv_energy`, `conv_commutator`, `conv_gradient`, `conv_density_rms`, `conv_density_max` | override one threshold of the preset |
| `max_iterations` (100), `diis_size` (8), `damping` (0), `level_shift` (0), `rescues` (0), `broken_symmetry` (0, degrees) | |
| `second_order` | `off` \| `auto` \| `on` (`auto`) |
| `soscf`, `stability_check` | true/false (false); also accepted: 1/0, yes/no, on/off |
| `integral_threshold` (1e-12), `linear_dependence` (1e-7) | |
| `grid` (3), `radial_points` (0 = from the level), `nl_grid` (0 = two below `grid`) | DFT grids |
| `memory_mb` (8000), `scratch_dir` (cwd), `threads` (0 = OpenMP default), `ri_single_precision` (false) | |
| `verbosity` | 0 (default): silent. The SCF prints to stdout, so with 1 or 2 give `out=` to keep the JSON apart |

**Terms, properties, output**

| key | values (default) | |
|---|---|---|
| `field` | `x,y,z` (none) | homogeneous electric field, atomic units, `electric_field` about the origin |
| `point_charges` | `q,x,y,z;q,x,y,z;...` (none) | positions in `units` |
| `point_charges_file` | path (none) | lines `q x y z` (positions in `units`); added to `point_charges` |
| `dispersion` | `none` \| `d4` \| `d3bj` \| `d3zero` (`none`) | D4 energy (`d4_dispersion`) or D3(BJ) / D3(0) (`d3_dispersion`), added in `energy_with_dispersion`; with `gradient=true` the D3 gradient is also added in `gradient_with_dispersion` |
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
| `frozen_core` | integer per spin (0; for a double hybrid the chemical core) | for every method and the MP2 part of a double hybrid |
| `dh_aux` | `none` \| name \| `autoaux` (`none`) | `method` = a double hybrid only: RI basis of its MP2 part (e.g. `def2-svp-rifit`); `none`: exact integrals |
| `density` | `none` \| `unrelaxed` \| `relaxed` \| `both` (`none`) | MP2: both; MP3/MP4: unrelaxed; CCSD and CCSD(T): both (for `ccsd(t)` the CCSD(T) density, `triples_density`); local: unrelaxed (closed shell); `df-*`: none. A kind a listed method cannot give is an error |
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
- `dispersion` (`model`, `parameters`, `energy`, `e2`, `e3`; for D3 also `atm` and, with `gradient=true`, `gradient`) and
  `energy_with_dispersion` (`energy` plus the dispersion; refused for `revdsd-pbep86-d4`, which has its D4, and D4 for
  `dsd-pbep86` unless `d4_functional=` is given: which DSD-PBEP86 set dftd4's `dsdpbep86` belongs to is not checked);
  `eeq_charges`;
  `gradient` (`[[dE/dx, dE/dy, dE/dz], ...]` per atom, hartree/bohr; the SCF gradient with the field and point
  charges, without dispersion) and, for D3, `gradient_with_dispersion`; with point charges, `point_charge_gradient` (the
  same per charge, `SCF::source_gradient`; the force on a charge is minus it);
- `post.<method>`: `mp2`: `e_hf`, `e_corr`, `e_same_spin`, `e_opposite_spin`, `e_singles` (ROHF reference; else 0),
  `e_total`; `mp3`/`mp4sdq`/`mp4`: `e_hf`,
  `e2`, `e3`, `e4_sdq`, `e4_t`, `e_corr`, `e_total`; `ccsd`/`ccsd(t)`: `e_hf`, `e_ccsd_corr`, `e_triples`, `e_ccsd`,
  `e_total`, `iterations`, `iterations_lambda`; `df-*`: `e_hf`, `e_mp2`, `e_mp2_os`, `e_mp2_ss`, `e_mp2_singles`, `e_ccsd`,
  `e_triples`, `e_total`, `naux`, `iterations`; `l*`: `e_hf`, `e_mp2_full`, `e_mp2`, `e_ccsd`, `e_ccsd_corrected`,
  `e_triples`, `e_total`, `n_lno`, `nvir`. `e_total` of `df-ccsd(t)` is `e_hf + e_ccsd + e_triples`, of `lccsd(t)`
  `e_hf + e_ccsd_corrected + e_triples`. With `density`, `densities.unrelaxed` / `densities.relaxed` hold `dipole`,
  `mulliken_charges` and `electrons` (Tr DS) of that density;
- `excited_states`: `kind`, `spin` (`singlet`, `triplet` or `unrestricted`), `solver` (`dense` or `davidson`), `pairs`,
  `iterations`, `products`, and `states`, one object per root: `energy`, `energy_ev`, `oscillator_strength`,
  `transition_dipole`; with `td_density`, `difference_densities.unrelaxed` / `.relaxed` hold the changes of `dipole`
  and `mulliken_charges` (excited minus ground state, no nuclear part) and `electrons` (Tr PS, zero). `density_file`
  writes them as `td<n>_unrelaxed` / `td<n>_relaxed` (n from 1).

Every dipole is nuclear (effective charges) plus electronic, about the origin of the coordinates, so it depends on the
origin for a charged molecule; the field is about the same origin.

Not covered: `Guess::Read` and restarts, scans, ROHF densities after post-HF (the library refuses), the CE
polarisation (two monomers), localised orbitals on their own, Hessian-DF and the remaining solver options of
`options.hpp` (`adiis`, `confirm_convergence`, `soscf_start`, ...): those need the C++ API.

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
- **fxc.** LDA and GGA: analytic (libxc second derivatives). Meta-GGA, and the VV10 part of any functional: central
  difference of the XC potential along each trial, step 1e-4 / max|dD|; its step error, estimated against twice the
  step, is 1.3e-9 (TPSS) and 1.4e-9 (r2SCAN) of the product on water. Two XC evaluations per trial.
- **Refused**: ROHF, `Singlet`/`Triplet` on an unrestricted reference, a `Result` that is not the object's last
  `run()`, active perturbations with a second derivative.

Verification (`tests/test_response.cpp`): the products equal the central difference of DUSK's own Fock matrix
(`FockModel::build`) to 1.3e-9 relative for HF, PBE, B3LYP, wB97X and TPSS, singlet, triplet and unrestricted; traces
of J and K of a non-symmetric density agree with pyscf's `get_jk(hermi=0)` (exact, density-fitted, wB97X exchange);
TDA and RPA excitation energies built from the products agree with pyscf's `tdscf` `get_ab`, see
[crosscheck.md](crosscheck.md#linear-response-products-issue-40-2026-12-04).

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

Limits. The third XC derivative of the relaxed density is a central difference of the kernel (step 1e-4; meta-GGA a
second difference of Vxc). Meta-GGA kernels are finite differences, and all TDDFT products use the step 1e-5 / max|dD|
instead of the 1e-4 of section 14. At 1e-4 the step error made the products asymmetric by about 2e-8 of a residual,
which the Davidson cannot remove (water r2SCAN RPA stalled at 1.8e-8 against `residual` 1e-8; at 1e-5 it reaches
3e-10 in 7 iterations, and the roots move by at most 1.3e-8 Eh). For the relaxed density: with 1e-4 the relaxed dipole of r2SCAN was 3.1e-5 au off -dw/dF (TPSS 3e-7), the
error scaling as the step squared (3e-4: 2.8e-4 au). Measured now (water def2-SVP, grid 3, against a Richardson finite
field): PBE, TPSS within 1e-8 au, r2SCAN 4e-7 to 6e-7 au (TDA and RPA, restricted and unrestricted alike); a smaller step (1e-6) does
not reduce the r2SCAN rest, and the excitation energies move by 2e-9 Eh between the steps. A host J/K builder
(`SCF::set_jk_builder`) serves pure functionals only: CIS, TDHF and every hybrid TDA or RPA need non-symmetric (TDA) or
antisymmetric (RPA A - B) exchange products, which section 14 refuses for it (`std::invalid_argument`). Not offered:
spin-flip, ROHF references, excited-state gradients beyond the density.

Verification (`tests/test_tddft.cpp`, suite `tddft`; tolerances fixed before the numbers were seen;
[crosscheck.md](crosscheck.md#excited-states-issue-41-2026-12-04)): CIS, TDHF, TDA and TDDFT singlets and triplets of
water (HF, PBE, B3LYP) and the unrestricted methyl radical (UHF, UKS PBE) against pyscf 2.15.1 `tdscf`: energies within
1.9e-8 Eh (tolerance 1e-7), oscillator strengths within 3.4e-8 (1e-6); Davidson against dense within 2e-13 Eh (1e-8);
tr(P S) of every difference density below 6e-15 (1e-10); the relaxed difference dipole equals the finite-field
derivative of w (Richardson) within 1e-8 au (1e-5) for CIS, TDHF singlet and triplet, PBE, B3LYP, UHF and UKS, where
the unrelaxed one is off by 0.06 to 0.33 au; `z_vector` reproduces the finite-field polarisability within 3e-8 au.
Against NoSpherA2's `ref_water_relaxed.txt` (pyscf five-point finite field, first singlet of water, HF / PBE / PBE0,
TDA and RPA; `tests/ref/tddft_relaxed_pyscf.inc` from `tools/gen_tddft_relaxed_refs.py`): w within 1.8e-8 Eh (HF
tolerance 1.8e-7, DFT 1e-6), relaxed difference dipole within 1.6e-8 au (HF, PBE) and 2.4e-7 au (PBE0; tolerance
1e-6 HF, 1e-5 DFT).

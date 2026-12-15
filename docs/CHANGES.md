# DUSK change log

Newest first. One entry per change that a user of the library or of the NoSpherA2 coupling would notice, with the test that
covers it. Commits and branches in brackets.

## 2026-12-15

- `tddft` Davidson: corrections go to every guess root (at least `nroots` + 3), only the lowest `nroots` must converge.
  It converged five roots of ethylene PBE TDA without the bright pi pi* (root 3, 0.33115 Eh, f 0.555), whose Ritz value
  started above them. Test "tddft: Davidson finds a root whose Ritz value starts above the requested ones, ethylene PBE
  TDA" (fails with corrections for `nroots` roots: 0.343314 for 0.33115). It costs more products (that case 54 instead
  of 28). `TDResult::skipped` is the most imaginary roots the subspace held: a collapse keeps only real
  roots, and ethylene HF's triplet count fell to 0. [nosphera2-ci-operator]
- `tddft`: meta-GGA (finite-difference) kernel products at step 1e-5 instead of 1e-4, as the relaxed density already
  used. The step error made the products asymmetric by about 2e-8 of a residual; water r2SCAN RPA stalled at 1.8e-8
  and threw after 100 iterations at `residual` 1e-8 (NoSpherA2 TddftOccTests.WaterR2scanMatchesPyscf); at 1e-5 it
  reaches 3e-10 in 7 iterations, roots moving by at most 1.3e-8 Eh. [nosphera2-ci-operator]
- CI as an operator, for NoSpherA2's CI-XCW (fit of the CI weights to structure factors) and its `-occ` CASCI route:
  `dusk::CIOperator` (`include/dusk/ci.hpp`) keeps the setup of `ci()` (checks, integrals, strings, sigma blocks) and
  offers `sigma(c, &dh)` = (H + sum_tu dh_tu E_tu) c, `one_electron(dh, c)`, `energy(c)`, `transition_dm1(bra, ket)`
  (spin-summed <bra|E_tu|ket>), `s_squared(c)`, `state(c)` (the full `CIRoot`), `solve(nroots, guess)` (the Davidson,
  warm-started from guess vectors) and `set_Fc`. `ci()` is now one `CIOperator::solve`, the same sigma code (Knowles-Handy).
  New `CIRoot::c` (the CI vector), `CIResult::alpha_strings` / `beta_strings` (bit strings in the vector's order) and
  `CIOptions::multiplicity` (keep the roots of one S by `<S^2>`; the Davidson asks for twice as many until enough).
  Tests "ci: CIOperator gives the roots, RDMs and strings of ci(), ..." (operator vs ci() 1e-11 Eh, RDMs 1e-10, the
  one-electron term linear to 1e-14, dE/deps of a one-electron shift vs tr(dh dm1) by central differences, warm start)
  and "ci: multiplicity keeps the roots of one S, ..." (water CAS(6,6): singlets and the Ms = 0 triplets equal the
  filtered roots and the Ms = 1 roots). Existing CI tests unchanged. [nosphera2-ci-operator]
- `write_molden` takes optional occupations per spin (`Occup= %.12f`), for natural orbitals with fractional occupations;
  test "perturbation: Molden with given occupations (CASCI natural orbitals) reads back" (occupations 1e-12, the density
  sum_k n_k C_k C_k^T equals the CI's to 1e-10). Without them the file is unchanged. [nosphera2-ci-operator]
- `tddft`: RPA roots with w^2 <= 1e-6 (imaginary or zero: an instability of the reference) are skipped with a warning,
  as pyscf and occ do, instead of throwing; new `TDResult::skipped`, the states are the next real roots. Test "tddft:
  imaginary RPA roots are skipped, ethylene HF triplets" (dense and Davidson agree). [nosphera2-ci-operator]

## 2026-12-07

- SCF: second order stops at the noise floor of a model term. NoSpherA2's XCW criterion (SuperSugar, def2-SVP,
  lambda 0.67) made E scatter by +-3e-7 Eh between iterations on steps predicted to gain 1e-11 Eh, and the commutator,
  gradient and largest density change stayed at 1.2-1.8 times their thresholds for 100 iterations; the run failed and
  NoSpherA2 halved its lambda step. Now a second-order run whose steps are predicted to gain less than the noise
  (1e-10 |E|, at least 1e-8 Eh), with the energy met and the worst other criterion within 10 times its threshold,
  neither halved nor doubled for 4 iterations, and E rising by more than 10 times the predicted change at least twice in
  them, is converged; new `Result::noise_floor_limited`, the criteria where it stopped in `Result::criteria`. The
  confirmation iteration accepts the same factor. SuperSugar lambda 0.67: 8 iterations instead of three failed runs of
  100. Tests "convergence: second order stops at the noise floor of a model term" (seeded noise on E and F of water) and
  "convergence: a slow second-order descent without noise is no noise floor" (a term without response(), 69 iterations,
  not flagged). Other results unchanged: the fast suite passes, and the rule fired in no other test. [scf-noise-floor]
- tests/CMakeLists.txt takes doctest and the sources from `PROJECT_SOURCE_DIR`, so `DUSK_BUILD_TESTS` also builds inside
  a parent project (NoSpherA2). [scf-noise-floor]

## 2026-12-04

- Excited states (issue #41): `dusk::tddft` (`include/dusk/tddft.hpp`) gives TDA and RPA (CIS, TDHF, TDDFT) roots of
  RHF, RKS (singlet and triplet), UHF and UKS references with a dense or a Davidson solver (RPA: Stratmann-Scuseria-
  Frisch), chosen by the number of occupied-virtual pairs; per root the energy, length-gauge oscillator strength,
  transition density and dipole, unrelaxed and (optionally) relaxed difference density. New public Z-vector (CPHF/CPKS)
  solver `dusk::z_vector` on the response products. `dusk_cli` keys `td`, `td_roots`, `td_spin`, `td_solver`,
  `td_residual`, `td_density` and the JSON field `excited_states`. docs/user-guide.md sections 15 and 13. Tests
  "tddft: ..." (pyscf `tdscf` energies within 1.9e-8 Eh, oscillator strengths 3.4e-8; Davidson vs dense 2e-13 Eh;
  relaxed difference dipole vs finite field 1e-8 au; `tests/ref/tddft_pyscf.json` from `tools/gen_tddft_refs.py`) and
  section K of `tools/check_dusk_cli.py`. Existing results unchanged (new files only). Relaxed difference dipole against
  NoSpherA2's `ref_water_relaxed.txt` (pyscf finite field; HF, PBE, PBE0, TDA and RPA): within 2.4e-7 au, w within
  1.8e-8 Eh (`tests/ref/tddft_relaxed_pyscf.inc` from `tools/gen_tddft_relaxed_refs.py`). After review: the meta-GGA
  relaxed density takes its kernel products at step 1e-5 (new trailing argument `xc_step` of `response_products`,
  default 1e-4 = unchanged), r2SCAN relaxed dipole 3.1e-5 -> 4e-7 au off the finite field (TPSS 3e-7 -> 6e-9);
  `tddft` keeps its vectors within half of `Options::memory_mb` (batch size, dense only when it fits, capped Davidson
  space; explicit Dense over the limit throws); TPSS energies against pyscf, relaxed checks for TPSS, r2SCAN, wB97X and
  UKS B3LYP RPA (the B3LYP / wB97X ones as "slow-tddft"); BSD notice of NoSpherA2 in the copied generator.
- DFT-D3 dispersion (`include/dusk/d3.hpp`, `src/d3/`): D3(BJ) and D3(0), optional ATM term (`s9`, off by default),
  energy and analytic nuclear gradient, published parameters of 170 functionals with simple-dftd3's aliases
  (`d3_parameters(name, D3Damping::bj | zero)`). Tables from the Apache-2.0 tad-dftd3 / tad-mctc (`data/d3/README.md`,
  generator `tools/gen_d3_params.py`). `dusk_cli`: `dispersion=d3bj|d3zero`, `d3_functional`, `d3_atm`; with
  `gradient=true` also `gradient_with_dispersion`. Tests `d3: ...` against simple-dftd3 1.7.0 (`tests/ref/d3_ref.inc`,
  `tools/gen_d3_refs.py`): 28 molecules (H..U, incl. an underflowing-weight case and pairs between the cut-offs) x 4
  runs, energy 1e-10 Eh and gradient 1e-10 Eh/bohr; 249 parameter-table entries by name or alias (all but `dsdblyp` and
  `slaterdirac` D3(0), unknown to simple-dftd3); gradients against finite differences 1e-8 Eh/bohr. The vendored
  parameters.toml had OPBE-D3(0) s8 = 2.033 (BPBE's value; published 2.055) and lacked the D3(0) sets of bop, hcth120 and
  revpbe0: corrected in the generator, each checked against simple-dftd3 (`data/d3/README.md`).
- Small-molecule fixed costs (issue #30): the SAD guess solves the atoms of different kinds in parallel (one thread
  each) with stored atomic integrals (together 1/16 of `memory_mb` on top of the J/K builder; over it,
  integral-direct, silently), about 4x faster at 1 thread, at 8 to 16 threads about 15x for def2-SVP and 3 to 8x
  for def2-TZVP (alanine def2-TZVP at 16 threads: 0.23 -> 0.05 s); the XC object keeps its block buffers (one chunk, about 64 MB)
  between calls; RI-K zeroes its work arrays inside the threads. Alanine HF/PBE/B3LYP def2-SVP/TZVP at 1 to 16
  threads: 0.87 [0.84, 0.91] of the time, sucrose: no difference. Energies move by less than 1e-10 Eh (round-off of the
  atomic densities). Threaded or dsyevr diagonalisation and a parallel grid bisection were measured and not taken.
  docs/performance.md, "Small-molecule fixed costs and thread scaling"; docs/user-guide.md section 3. Covered by the
  existing guess tests ("physics: SAD and core guesses, ...", "input: atoms of one element with different shells get
  their own SAD density", "ecp: UHF doublets of the I and Ag atoms converge ...").
- RI-K in the Hessian products of the second-order solver and the stability analysis (issue #29, second part): with B in
  memory, K of dD = C_occ Y^T + Y C_occ^T is built from the factors (`JKBuilder::build_response`, B C_occ kept per
  set of reference orbitals) instead of the eigen-decomposition of dD. Sucrose def2-SVP RI HF, second order on, 8 threads:
  K per product 0.60x [0.45, 0.79] the time, the whole run 0.75x [0.72, 0.79] the CPU seconds (wall not resolved on a
  shared machine); costs nbf nocc naux doubles more memory (0.67 GB there; peak working set +0.64 GB measured), used
  only when they fit `memory_mb`, freed at the end of each `SCF::run` (`JKBuilder::release_response`). Energy
  -1.2e-11 Eh; DIIS runs unchanged. Main RI-K build examined, not changed (docs/performance-rijk.md). Test "jk: RI-K of
  response densities from factors = density path ..."; user guide section 5 [branch worktree-wf_f162c70f-cd4-4].

- BITE is a git submodule, `extern/bite-src`, pinned to f3438fc (the commit CI used), and DUSK's configure builds it as
  a CMake subproject (library only; IOMP + MKL from `DUSK_ENV_PREFIX`, macOS SYSTEM OpenMP + Accelerate; DUSK's
  compiler, build type, runtime library and ccache). Clone with `--recursive`; there is no separate BITE build or
  install step (`tools/build.sh bite` is gone, `toolchain` takes BITE's environment files from the submodule) and a BITE
  update is a submodule bump. `DUSK_BITE_PREFIX` (default now empty, was `extern/bite`) still selects an installed
  BITE, and a parent's `bite::bite` (NoSpherA2) still wins. `cmake --install` of a submodule build installs BITE into
  the same prefix. CI checks out the submodule and caches BITE's objects in ccache instead of a BITE install; on
  Windows DUSK respells BITE's `/clang:` flags (which ccache refuses) to `-Xclang -ffp-contract=off` and `-march=`,
  with byte-identical object code. A wrong `DUSK_BITE_PREFIX` now says so instead of pointing at the submodule, and a
  changed `DUSK_ENV_PREFIX` in an existing build directory stops the configure (the subproject cached the old env).
  Configure prints which BITE it uses (parent target, install directory, or submodule), warns when an old build
  directory still has the old default `extern/bite`, and on Windows without `DUSK_ENV_PREFIX` stops with a message
  naming that variable. docs/building.md. Results unchanged: the fast set passes against the submodule BITE on Windows and Linux (issue #36).
  Also checked on Windows: `tests/install_check` against an install of the submodule build with only the DUSK prefix
  given, and a `DUSK_SHARED=ON` build (`dusk.dll`, 21 `dusk_` exports, `c_api_demo` prints the static build's numbers).
- MP2, MP3/MP4 and coupled cluster faster, results unchanged (issue #12; energies within 1e-12 Eh of before): relaxed
  MP2 of benzene def2-SVP 2.4 times (1 thread) to 4.2 times (8 threads) faster, MP4 2.3 to 6.4 (its triples are
  threaded), closed-shell CCSD(T) with density 1.5 to 2.2, UHF CCSD(T) 1.3 to 2.1, under a small `memory_mb` 1.05 to
  1.5. Buffer pool for the tape, tiled permutations, packed (ac|bd) ladder (half its memory), threaded spin-orbital
  (T) energy and gradient, dgemm in the MP2 and MPn densities. Some peaks grew (benzene CCSD(T) 3.0 -> 3.4 GB). Numbers
  in `docs/performance.md`; tests "mp2*", "mpn*", "cc*", "slow-cc*", "slow-mp*" unchanged. (b9f8a1f)
  After review (2bc2a3c): the threads of the (T) gradient (CCSD(T) density with its (T) part) are capped by what
  `memory_mb` leaves, one thread holding no extra copy (before, a small `memory_mb` still gave every thread its copies);
  the canonical (T) density is threaded too; the relaxed-MP2 Lagrangian holds one reordered amplitude copy, counted
  in `memory_mb`. CH3CHO CCSD(T) (T) density 3.4 times faster than main at 8 threads.
- Double hybrids: `b2plyp`, `b2gp-plyp`, `mpw2plyp`, `dsd-pbep86` (the dispersion-free set), `revdsd-pbep86-d4` (with its
  D4), `pwpb95`, `pbe0-dh`, `pbe-qidh`, RKS and UKS. `SCF::run()` converges the SCF part (it was refused before);
  the new `double_hybrid(scf, r, {.aux_basis, .frozen_core})` in `dusk/mp2.hpp` adds the scaled opposite- and
  same-spin MP2 on the KS orbitals (exact or RI, chemical frozen core by default) and returns the total; `dusk_cli
  method=b2plyp` reports it as `energy` (new key, also for other methods: the SCF energy) and in `double_hybrid`,
  `dh_aux=` selects an RI basis. `mp2` (unrelaxed) and `df_correlation` (MP2 only) accept a double-hybrid reference;
  `SCF::gradient` and `response_products` refuse one. Functionals now carry per-component weights and libxc external
  parameters (weight 1.0 for every earlier functional: their energies are bit-for-bit those of before). DSD and revDSD
  use P86 on PZ81 as the papers, Gaussian and psi4; ORCA's P86 is on VWN5 (1.9e-3 Eh on water), and ORCA rounds PBE-QIDH.
  Against pyscf on matched grids the SCF parts agree to 1.3e-8 Eh and the MP2 parts to 2.4e-9 Eh; against ORCA (all
  but DSD/revDSD) the totals to 1.2e-8 Eh. Tests "dh: ..." and "slow-dh: double hybrids against pyscf (matched grids)
  and ORCA 6.1.1" (`tests/ref/dh_refs.inc` from `tools/gen_dh_refs.py`); docs/double-hybrids.md.
- Double hybrids, review fixes: the C API (`dusk_set_options`) and the occ input reader refuse a double-hybrid method
  (their energy would be the SCF part only); `dusk_cli` refuses `post`, `density` and `gradient` with one, and D4 on
  `dsd-pbep86` without `d4_functional=` (revDSD's D4 refusal now comes before the SCF). `d4_parameters` ignores `-` and
  `_` (`b2gp-plyp`, `pbe0-dh` find their sets). `MP2Options::density = false` gives energies only (no amplitudes or
  density kept); `double_hybrid` uses it, same energies. New `tests/ref/dh_p86vwn.inc` (`gen_dh_refs.py --p86vwn`) and
  the fast test "dh: the DSD parameters of dh_table give ORCA's DSD energies ...": pyscf with ORCA's P86 (on VWN5) and
  dh_table's DSD weights reproduces ORCA's SCF parts to 1.7e-9 Eh and MP2 parts to 4.8e-9 Eh, which ties the DSD and
  revDSD parameters to ORCA's independently entered ones.
- Nuclear gradients with an electric field and with point charges (`SCF::gradient` refused both). `electric_field` and
  `point_charges` now differentiate themselves (new virtuals `Perturbation::nuclear_gradient` and `source_gradient`,
  defaults "no gradient"); the new `SCF::source_gradient(r, term)` and C `dusk_source_gradient` give dE/dC of the
  point-charge positions (QM/MM forces); `dusk_cli` writes `point_charge_gradient`. HF and DFT, RHF/UHF, exact and RI
  J/K, ECPs (effective charges). Against pyscf 2.15.1 (qmmm.mm_charge, field via hcore and gradient hooks) 3.8e-10
  Eh/bohr, against finite differences 3.9e-10. Tests "gradient: electric field and point charges, ...", "gradient:
  field and point charges ..." (four cases), "gradient: perturbation strengths scale both gradients ...",
  "slow-gradient: field and point charges with DFT (B3LYP, PBE with ECP) ...", "capi: gradients with a field and
  point charges, ..."; references
  `tests/ref/pyscf_external_gradients.inc` from `tools/gen_pyscf_external_gradient_refs.py`. A one-electron or callback
  perturbation at non-zero strength is still refused. `SCF::set_ecp` now invalidates the last run's Result (run stamp
  0), so `source_gradient` refuses after it as `gradient` does; the terms' BITE calls follow `Options::threads`; new
  `const Options& SCF::options() const`. user-guide section 12.
- SCF robustness (HANDOVER open work 6). (1) Near-linear dependence: when the smallest overlap eigenvalue kept by
  `linear_dependence` is below 1e-6 (`Result::near_linear_dependence`), the density-change criteria are judged on the
  orthonormal-basis density X^T S D S X; the AO density amplified rounding noise by 1/eigenvalue and the two-centre
  test basis (two H 0.05 A apart, eigenvalue 1.5e-7) never converged. Now 8 iterations to tight criteria (DIIS), energy
  8.52141888 Eh with a rounding scatter of about 5e-8 Eh; `second_order = On` reaches the default criteria only (the
  noise of its full Fock builds, 3e-7 in the commutator, is above the tight 1e-7). Runs above 1e-6 are unchanged.
  New basis files `data/basis/aug-cc-pvtz.gbs`, `def2-qzvppd.gbs` (H-Ar, from pyscf); ethylene/def2-QZVPPD and
  benzene/aug-cc-pVTZ and def2-QZVPPD agree with pyscf at the same canonical threshold to 1e-8 Eh (tests "lindep: ..."
  and "slow-lindep: ...", `tests/ref/lindep_pyscf.inc` from `tools/gen_lindep_refs.py`; test "hard: near-linear dependence
  from two identical centres 0.05 A apart converges, nmo < nbf"). (2) `stability_check` accepts its lowest Hessian
  eigenpair at residual 1e-5 instead of 1e-3: at the broken-symmetry saddle of singlet UHF O2 the old acceptance took the
  zero mode of the rotation about the bond for the lowest and missed -0.073, so DIIS ended 2.1e-3 Eh above pyscf's
  minimum -149.4637690877; DIIS, Auto and On now reach it (test "solver: stability analysis takes singlet UHF O2 to
  pyscf's broken-symmetry minimum ..."). A few more response builds per analysis. docs/crosscheck.md, "Update 2026-12-04".
  Amended after review (2026-12-05): the orthonormal density measure now applies below a kept eigenvalue of 1e-4, no
  longer tied to the 1e-6 warning flag (threshold 1e-6 on the two-centre basis, kept 1.4e-6, still stalled at 8e-6 rms;
  now 8 iterations); the hard test runs 1e-7, 1e-6, 1e-11 and checks the 1e-5 energy against pyscf
  (`tests/ref/lindep_dup_pyscf.inc`, `tools/gen_lindep_refs.py dup`: -3.9e-12 Eh). The 5e-8 Eh quoted above is DUSK's own
  scatter: pyscf differs by 1.1e-6 Eh at s = 1.5e-7 and 4.6e-7 Eh at 1.4e-6. Of the fast tests only "input: per-atom shells" (kept 1.2e-5) falls between 1e-6 and 1e-4: energy and iteration count
  identical with either measure (slow tests not probed). More response builds at minima
  as well (water 8 to 12, alanine 25 to 30, CH3 9 to 19, counted in the review). "lindep: ..." cases run with
  `JKMethod::Direct` (Auto stored 4.4 GB for ethylene); the stability line at verbosity 1 labels with the new residual;
  the two basis files carry their literature references and pyscf's Apache-2.0 attribution.
- MP2 on an ROHF reference (the correctness sweep found `mp2` refusing it): `mp2` and `df_correlation` (with
  `open_shell`) accept a converged `Reference::RestrictedOpen` HF result and compute the semicanonical ROHF-MP2 (RMP2 of
  Knowles et al. 1991 = ROHF-MBPT(2) at second order), the definition of pyscf 2.15.1 (`mp.MP2` on ROHF = `romp2.ROMP2`)
  and ORCA 6.1.1 (`! ROHF MP2`): spin Fock matrices diagonalised within the occupied and virtual orbitals of each spin,
  UMP2 doubles in those orbitals plus the singles sum_ia (F^s_ia)^2 / (e_i - e_a); frozen core = lowest semicanonical
  orbitals per spin. Energies only: `relaxed = true` and fitted CCSD throw, `D_unrelaxed` stays empty. New
  `MP2Result::e_singles`, `DFCorrelationResult::e_mp2_singles` (0 for RHF/UHF); driver keys `e_singles` /
  `e_mp2_singles`, `reference=rohf post=mp2,df-mp2`. The ROHF solver is not touched (only its orbitals and Fock
  matrices are read), but ROHF-MP2 is only as trustworthy as that experimental ROHF reference (`src/scf/rohf.hpp`);
  Lukas agreed on 2026-12-05 to build on it. Against pyscf and ORCA (CH3, NH2, OH, O2 triplet, def2-SVP, frozen core 0 / chemical core,
  conventional and fitted): within 2.8e-12 Eh of pyscf, 1.4e-10 Eh of ORCA (tolerance 1e-9). Tests "mp2: ROHF reference
  ..." and "mp2: ROHF-MP2 of a closed shell is RHF-MP2" (`tests/ref/rohf_mp2.txt`, `tools/gen_rohf_mp2_refs.py`),
  section N of `tools/check_dusk_cli.py`; docs/user-guide.md "MP2 on an ROHF reference", docs/crosscheck.md.
- AutoAux (`auto_aux`) now gives the auxiliary basis of ORCA 6.1 and pyscf. It had l_max,aux = max(2 l_occ, l_occ + l_max +
  l_inc) instead of the paper's max(2 l_val, l_max + l_inc), so every element from Li on got up to l_val extra angular
  momenta (water cc-pVDZ: a g shell on O, 9 functions; DF-MP2 7.4e-6 Eh and DF-CCSD 8.5e-5 Eh off pyscf and ORCA). l_val is
  now the highest occupied l (K and Ca: 1, they had 2; Cs and Ba: 2, they had 3) and, as in the paper and ORCA, that of the
  valence outside an ECP when `Molecule::ncore` is set (pass `scf.molecule()` after `set_ecp`): def2 Rb, Sr, Cs, Ba 1,
  Ag, I, Au 2. The undocumented cap "a_eff > 1e7: largest product exponent" for l > 2 l_val is gone (not in the paper or
  pyscf). Water def2-SVP: 151 functions (was 160), RI-JK error 1.10e-5 Eh (was 2.69e-6; def2-universal-jkfit 5.60e-5).
  Test "jk: AutoAux against pyscf, shell by shell, ..." (61 element/basis pairs, 3381 shells, `tests/ref/autoaux_pyscf.txt`
  from `tools/gen_autoaux_refs.py`; ORCA agrees on 17 of them, see `tests/ref/README.md`).
- New program `dusk_cli` (`examples/dusk_cli.cpp`): every calculation of the public headers (SCF, DFT, RI, ECP, field,
  point charges, D4, EEQ, gradient, MP2 / MP3 / MP4(SDQ) / MP4 / CCSD / CCSD(T), DF and local correlation, unrelaxed
  and relaxed densities with their dipoles and Mulliken charges, density dump, Molden) from `key=value` arguments or an
  input file, one JSON object out; unknown keys are errors. docs/user-guide.md section 13. Checked by
  `tools/check_dusk_cli.py` (783 comparisons against pyscf, ORCA, dftd4 and finite differences, none outside its
  tolerance); not part of ctest [branch worktree-wf_e1fcca6e-9da-1].
- `Result::ignored_options`: the stabiliser and DIIS options set away from their defaults that a run did not use because
  the second-order solver (or SOSCF) took every step; the warning of 70e14a8 is printed from the same list. A run that
  took no step at all (stopped on its first iteration) no longer claims it used only the second-order solver. Energies
  unchanged. Test "solver: options the second-order solver ignored are reported in Result::ignored_options".
- DFT grid for heavy elements (HANDOVER open work 12): `make_grid` has six rows for the radial count; Rb-Xe get
  70 / 90 / 110 / 130 / 200 radial points on levels 1 to 5, Cs-Rn 90 / 110 / 130 / 150 / 200 (were 50 / 70 / 90 / 130 /
  200, as K-Kr still are). Radial error of a spherical atom on level 1 / 3: Hg 1.1e-3 -> 3.7e-6 / 3.7e-6 -> 2.0e-7 Eh,
  now no larger per atom than a light atom's on the same level. The weight cutoff 1e-15 / Z^3 now starts after Ne (was
  after Ar): Cl and Ar lost up to 6e-8 Eh on level 5, 2.4e-7 with 400 radial points. H-Ne grids are bit-identical; H-Kr
  radial counts unchanged. Angular orders not changed (the 1e-5 Eh angular error of CCl4 and [PdCl4]2- on levels 3 and 4
  is not specific to heavy atoms). Measurements and the list of moved test energies: `docs/crosscheck.md`, "Grid for
  heavy elements, rows 5 and 6"; DUSK matches pyscf for all-electron Hg, Pd, AgH, HI, HgH2, CH3I to 3e-10 Eh on
  converged grids.
- SCAN (open work 10): converged value for water/def2-SVP is -76.3273499 (+-1e-7); DUSK with 400 radial points is 5e-8
  from pyscf (600, 5810); level 5 is 2.3e-5 Eh short, libxc 6.2.2 vs 7.1.2 is not a cause. Test "slow-reference: SCAN
  water/def2-SVP with 400 radial points against pyscf's converged grid". `examples/run_scf` reads `DUSK_ECP` and
  `DUSK_TIGHT`.
- New `dusk::response_products` (`include/dusk/response.hpp`, issue #40): the first-order Fock / Kohn-Sham matrix change
  (J, exact exchange with the functional's coefficients incl. range separation, XC kernel) for trial densities, restricted
  singlet and triplet and unrestricted, non-symmetric trials included (K through bite's `nonsymmetric_k`; RI-K from the
  whole fitted tensor, refused above the memory limit), with the SCF's own builders and grid. Meta-GGA and VV10 kernels
  by central difference (step error about 1e-9 relative). `tests/test_response.cpp`: TDA/RPA excitation energies against
  pyscf to 1e-8 Eh closed-shell and 2e-8 Eh open-shell (HF, LDA, GGA, hybrids, RI), 2.5e-7 (wB97X), 6e-7 (TPSS), 4e-6 (r2SCAN); docs/crosscheck.md.
- Internal: `JKBuilder::build_nonsymmetric` (Direct, Stored, spilled, RI); the host callback of `set_jk_builder` refuses it.
- Internal: the RI builder computes K for at most the number of densities its per-thread buffers were sized for (1
  restricted, 2 otherwise) per pass; a longer list (MP2 relaxed density: 2 on a restricted reference; response trials)
  is split, so `memory_mb` holds. Results change by rounding only.
- CASCI and full CI (`dusk::ci`, `include/dusk/ci.hpp`, issue #42 items 1-4): active space from a frozen core count,
  active orbitals, electrons and spin on any restricted reference (RHF, ROHF, RKS); determinant CI over alpha/beta
  strings with a direct (Knowles-Handy) sigma and a thick-restart Davidson for several roots at fixed Ms; per root the
  energy, `<S^2>`, alpha/beta/spin-summed RDM1 and RDM2 (pyscf's and NoSpherA2's `CiRdm2` convention), the AO spin
  densities with the core, natural orbitals and occupations; `rotate_rdms` for the natural-orbital basis NoSpherA2's
  `.ci_rdm2` needs (user guide, "CASCI and full CI"). CI vectors and string tables must fit `Options::memory_mb`
  (refused otherwise); 2 frozen_core + active_electrons must be the reference's electron count. New
  `SCF::perturbation_count()`.
  Against pyscf 2.15.1 (7 cases, `tools/gen_ci_refs.py`): energies within 6.2e-11 Eh, RDM elements within 1.9e-9.
  Tests "ci: ..." and "slow-ci: ...". Not done: item 5 (CI-XCW: perturbed CI energy and its density derivative), the
  NoSpherA2 `tests/ci_occ/` cases.
- Incremental XC potential (issue #28): on the SCF's incremental iterations Vxc is the previous Vxc plus its change,
  with a function's part of a grid block's change left out below a rigorous bound of 1e-12 per element; a full pass
  follows once the tracked bound (`dft::XC::incremental_bound`) exceeds 1e-9. Density and E_xc stay full, so E_xc of
  a density is unchanged; converged energies moved by < 1e-9 Eh (5e-10 on gly15 at default convergence, < 1e-10 at
  tight; 3.6e-12 on water/alanine tests). The state is kept only with `incremental_fock` and counted against the AO
  cache's share of `memory_mb`. Sucrose def2-SVP: XC 1.18x (PBE) and 1.14x (r2SCAN) faster; alanine def2-TZVP B3LYP: no
  difference (`docs/performance-xc.md` (C)). Off with `incremental_fock = false`. Tests "dft: incremental Vxc has the
  same E_xc and stays within its bound", "dft: incremental Vxc falls back to a full pass once its bound passes 1e-9",
  "dft: SCF energies with and without the incremental Fock build (J/K and Vxc) agree" [branch of issue #28].
- MP4 unrelaxed density (`mpn`, issue #46 follow-up): checked, not changed. Its occupied-occupied and virtual-virtual
  blocks were already the fixed-orbital derivative of the orbital-invariant MPn energy (full t3 t3 blocks of the
  triples, not the diagonal-only form): finite differences within 6e-13 a.u. for MP3, MP4(SDQ) and MP4; the
  diagonal-only variant would miss them by 4.7e-5 and ORCA by 4.6e-5 in the occupations. Test "mpn: oo and vv density
  blocks are the derivative of the orbital-invariant MPn energy".
- CCSD(T) density (`triples_density`): the occupied-occupied (T) block reads t and z of every triple kept from the
  energy loop instead of computing each triple three more times, when they fit what `Options::memory_mb` leaves after
  the tensors the path holds (`CCResult::triples_kept`)
  (2 v^3 doubles per occupied triple i<j<k, spin orbitals; otherwise the old recomputation, one line at verbosity >= 1).
  Same density to 1.5e-21 (test "cc: triples density with the triples kept equals the recomputed one"). Water dimer
  cc-pVDZ, 2 frozen: the (T) step 0.57 [0.34, 0.79] of its old time, the whole call 0.68 (n = 5, loaded machine),
  peak memory 1.6 -> 4.9 GB (`docs/performance.md`).

## 2026-12-03

- Unrelaxed CCSD(T) density (`CCOptions::triples_density`, issue #46): now the fixed-orbital derivative of the
  orbital-invariant (semicanonical) (T), with occupied-occupied and virtual-virtual off-diagonal (T) blocks: the density
  of pyscf `ccsd_t_rdm_slow` / `uccsd_t_rdm` with `for_grad=True` and of ORCA AUTOCI-CCSD(T). Water cc-pVDZ (NoSpherA2's
  geometry, all electrons): natural occupations within 9.6e-13 of pyscf and 5.8e-7 of ORCA 6.1 (the old density: 1.05e-4
  off ORCA; smallest occupation 4.77e-5, was 1.26e-4). Why: the canonical (T) formula with the Fock diagonal is not
  invariant to occupied-occupied / virtual-virtual rotations; the invariant (T) is, and finite differences
  (`tools/check_cc_t_invariance.py`, pyscf only; test "cc: triples density water RHF is the derivative of the
  semicanonical (T) for an oo/vv coupling") show each density is the derivative of its own (T) definition (3e-12, 6e-12),
  the two differing by 2.6e-5 to 2.0e-4 in Tr(D V). New `CCOptions::triples_semicanonical` (default true; false = the old
  density). `frozen_orbital_perturbation` now evaluates (T) in the semicanonical basis of f + V. `D_relaxed` unchanged
  (invariant vs canonical route 1.9e-12; the invariant one no longer needs the degenerate-orbital check). Cost: the
  density's (T) step does a second pass over the triples (~3x the (T) energy). NoSpherA2's pinned gap test
  (`CcsdDensity.DuskTriplesDensityIsTheFixedOrbitalOne`) and `ccsd_t_occ_water.good` must change. Tests "cc: triples
  density ..." and "cc: relaxed-density triples is the same for the invariant and the canonical (T) density"
  [branch issue-46-triples-density].

## 2026-12-02

- Local CCSD density (issue #10): the 1e-3 au dipole error of the truncated local CCSD density (water dimer, lno 1e-6)
  is an inherent truncation error of its singles (t1 / Lambda1) terms, not a bug (analysis in `docs/HANDOVER.md`,
  stage 5a). New opt-in `LocalCorrelationOptions::density_singles_correction` (default off) fills
  `LocalCorrelationResult::D_ccsd_corrected` with a model-singles correction of the occupied-virtual block: water dimer
  dipole error 1.13e-3 -> 2.8e-4 au (lno 1e-6) and 1.55e-4 -> 4.2e-5 au (1e-7), but worse at some loose settings
  (water lno 1e-5 2.0e-4 -> 1.2e-3 au): experimental. `D_ccsd` and all energies unchanged. Tests "local: unrelaxed ..."
  and "slow-local: unrelaxed local densities, water dimer" (now also lno 1e-7 and pinned truncation errors).

- `dusk::localize_occupied` (issue #10): Foster-Boys on the UHF OH alpha orbitals no longer throws "the Jacobi sweeps
  did not converge". The sweeps had stalled at a saddle point whose unstable direction mixes several orbital pairs;
  near a stationary point a second-order step on the whole orbital Hessian now leaves it, and convergence requires
  that neither a pair rotation nor that step raises the functional by more than `conv` (`LocalizeOptions::conv`
  documentation updated). OH alpha / beta Boys and Pipek-Mezey agree with pyscf 2.15.1 within 1.9e-9
  (`tools/gen_local_uhf_refs.py`); closed-shell results unchanged. Test "local: per-spin Foster-Boys and Pipek-Mezey of
  OH match pyscf".

- SCF: a `Convergence::energy` below the resolution of the total energy (1000 x machine epsilon x |E|, 7.1e-11 Eh for
  alanine) is met at that resolution once the other four criteria hold; new `Result::energy_resolution_limited`
  records it, verbosity >= 1 prints a note. Before, such a run converged only when dE happened to be 0.0: `bench_post`
  RHF alanine/def2-SVP (energy 1e-13) failed "SCF not converged" on the cluster and needed 83 iterations here
  (2 threads), now 24; energy -321.5668844174412, 1.2e-11 Eh from pyscf 2.15.1 (conv_tol 1e-12). Runs with a
  reachable energy threshold are unchanged; bench_post water/alanine RHF and UHF e_hf within 6.5e-12 Eh of before,
  MP2 within 5.4e-13 Eh. Tests "convergence: an energy threshold below the energy's resolution ..." and
  "slow-convergence: alanine RHF/def2-SVP with bench_post's ..." [issue #38, branch issue-38-scf-convergence].

- New `Result::run_stamp` (`std::uint64_t`): a number every `run()` sets, different for every `run()` of every `SCF`
  object in the process (0 = not returned by `run()`). `SCF::gradient` and `dusk_nuclear_gradient` now refuse a
  `Result` that is not the one of the same object's last `run()` (`std::invalid_argument` naming the run stamp; before,
  only the basis size, electron counts and reference were compared, so the `Result` of another geometry in the same
  basis, or of an earlier run with another method, was differentiated silently), and a run after which a perturbation
  was added or its strength changed (`std::logic_error`; before, the strengths at the time of the `gradient` call were
  checked, not those of the run). The ROHF refusal now says why. Tests "gradient: the run stamp accepts the last run's
  Result only", "gradient: unsupported combinations throw", "capi: dusk_nuclear_gradient ..." [issue #34, branch
  issue-34-rohf-stamp]. ROHF / ROKS gradients are still not implemented (see `docs/HANDOVER.md`).

- No code change: the ~1e-8 Eh noise of HSE06 energies along a geometry scan (found with the #34 gradients) is libxc's
  `gga_x_wpbeh`, whose reduced-gradient scaling jumps at s = 1; pyscf shows it too (water def2-SVP, quartic-fit RMS
  residual DUSK 4.5e-9 Eh, pyscf 2.3e-8 Eh; PBE0 and wB97X 1e-13). Analysis and a reproducer for a libxc issue in
  `docs/HANDOVER.md` [branch issue-hse06-noise].

- Meta-GGA SCF (r2SCAN, TPSS, ...): the optimal-damping first step takes the XC kernel as the secant over D +- 0.1 of the
  Roothaan step instead of the local finite difference, whose curvature can have the wrong sign along such a long step
  (issue #37: r2SCAN alanine def2-TZVP took the whole step, E rose 7.1 Eh and the run went to TRAH; 37.4 s on the cluster
  against 1.4 s PBE). Now 14 DIIS iterations, WSL 2 threads 152.8-155.1 s -> 11.76-11.91 s (n = 3), energy changed by
  4.3e-11 Eh. `XC::response` / `FockModel::response` take an optional secant length; LDA, GGA and VV10 ignore it, so
  HF, LDA and GGA runs are unchanged. Tests "dft: XC response with a secant length ..." and "slow-convergence: alanine
  r2SCAN/def2-TZVP ..." [issue-37-r2scan-speed].

## 2026-12-01

- `dusk::cc` on an unrestricted reference evaluates the coupled-cluster equations per spin block (new file
  `src/post/cc_uhf.cpp`; `CCOptions::spin_adapted`, default true, now selects it; false gives the spin-orbital path as
  before). Same CCSD and (T) energies and density (within 9e-14 Eh, 2e-15 Eh and 6e-13 against the spin-orbital path),
  CH3 def2-TZVP CCSD(T) + density 9.75 s -> 1.55 s and 1.5 GB -> 0.3 GB. Tests "cc: spin-blocked equations ..."
  (also "slow-cc: ..."); the test "cc: spin_adapted has no effect on an unrestricted reference" is gone
  [issue #12, branch issue-12-uhf-blocks]. A UHF job with `triples_density` or `frozen_orbital_perturbation` still
  runs the spin-orbital path (test "cc: a UHF job with triples_density or frozen_orbital_perturbation is not run on
  the spin-blocked path").
- New: orbital-relaxed CCSD and CCSD(T) one-particle density, `CCOptions::relaxed_density` -> `CCResult::D_relaxed`
  (issue #3). Its dipole is the finite-field derivative of the CCSD / CCSD(T) energy (2e-9 a.u., water RHF and OH UHF,
  with and without frozen core). Nothing changes without the option. Tests "cc: relaxed-density ..." and
  "slow-cc: relaxed-density ..." [issue-3-relaxed-density].
- Local correlation, stage 5 (issue #10): (a) `LocalCorrelationOptions::density` (default off): unrelaxed local MP2
  and CCSD one-particle densities for closed shell (`r.D_mp2`, `r.D_ccsd`); without truncation equal to the densities
  of `dusk::mp2` / `dusk::cc` (largest element 4e-16 water, 7e-16 water dimer; dipole 1.4e-14 au), electron count
  exact. (b) `LocalCorrelationOptions::open_shell` (default off) with `LocalizeOptions::spin` (default -1 = closed
  shell only): UHF references, spin-orbital clusters, MP2 / CCSD / (T); without truncation equal to canonical UHF
  within 1.4e-16 Eh (OH, CH3). (c) `aux_basis` for the open-shell path and `DFCorrelationOptions::open_shell`
  (fitted UHF MP2 / CCSD / (T), within 5.2e-11 Eh of pyscf, `tools/gen_df_uhf_refs.py`, `tests/ref/df_uhf_pyscf.txt`).
  Unsupported combinations (density with aux_basis or open shell, open shell with domains) throw. `dusk::cc` gives
  the same numbers as before (its spin-orbital and closed-shell solvers were split into callable pieces). Tests
  "local: unrelaxed ...", "local: open-shell ...", "local: density-fitted open-shell ..." and four "slow-local: ...".
- Local correlation, stage 4 (issue #10): density fitting. New `dusk::df_correlation` (`include/dusk/df_corr.hpp`):
  closed-shell RI-MP2, DF-CCSD and DF-(T) energies on an exact-integral RHF, against pyscf 2.15.1 with the same
  auxiliary basis file within 2.4e-11 Eh (`tools/gen_df_refs.py`, `tests/ref/df_corr_pyscf.txt`).
  `LocalCorrelationOptions::aux_basis` fits the local calculation (local fitting domains with `domain_threshold`);
  zero thresholds reproduce `df_correlation` within 2e-14 Eh. The full-molecule MP2 of `local_correlation` is now the
  canonical MP2 turned to the localised orbitals (exact, non-iterative; its numbers change at the 1e-13 level).
- Local correlation, stage 3 (issue #10): per-cluster (T) for `dusk::local_correlation`
  (`LocalCorrelationOptions::triples`, result `e_triples`), partitioned to the central localised orbital; without
  truncation equal to the canonical (T) within 8e-16 Eh. `dusk::cc`'s closed-shell (T) now builds W through a shared
  function (same operations, same numbers; cc tests pass by name).
- Local correlation, stage 2 (issue #10): cluster construction for `dusk::local_correlation` with strong-pair
  selection (`LocalCorrelationOptions::pair_threshold`) and atomic domains for the cluster integrals
  (`domain_threshold`), both off by default; cluster sizes in the result (`n_occ`, `n_bf`, `n_atoms`,
  `pair_energies`). Zero thresholds reproduce canonical MP2 / CCSD within 6e-14 Eh. Size series on n-alkanes (C2-C6,
  def2-SVP) in `docs/HANDOVER.md`: no speed-up over `dusk::cc` at these sizes. Bench program `dusk_local`
  (`bench/bench_local.cpp`), alkane geometries `bench/geom/alkane_c*.xyz`.
- Local correlation, first stage (issue #10, branch `issue-10-local-cc`): `dusk::localize_occupied` (Foster-Boys,
  Pipek-Mezey) and `dusk::local_correlation` (closed-shell cluster-in-molecule MP2 / CCSD with local natural orbitals,
  `include/dusk/local.hpp`). New functions only; `dusk::mp2` and `dusk::cc` give the same numbers as before (the
  closed-shell CCSD solver was split into callable pieces). Without truncation the local energies equal canonical MP2
  and CCSD within 7.4e-13 Eh. No occupied domains yet: slower than canonical, small molecules only. Tests "local: ..."
  (suite `local`) and "slow-local: ...".
- MP3, MP4(SDQ) and MP4 (issue #4, branch `issue-4-mpn`): `dusk::mpn` (`include/dusk/mpn.hpp`) gives the energies and
  the unrelaxed one-particle density as ORCA's AutoCI defines it (what NoSpherA2 reads for `mp3`, `mp4(sdq)`, `mp4`),
  RHF and UHF, with frozen core. Test "mpn: ..." against `tests/ref/orca_mpn.json` (ORCA 6.1.1, water RHF with and without
  frozen core, OH UHF, def2-SVP): energies within 3e-8 Eh, dipole within 8e-7 a.u., natural occupations within 1e-8.
  Internal: the spin-orbital integral setup and `triples_energy` of `cc.cpp` are shared through `cc_internal.hpp`.

- Warning for a nearly singular overlap matrix (issue #18, no numerical change): when the smallest overlap eigenvalue kept by
  `Options::linear_dependence` is below 1e-6, `Result::near_linear_dependence` is set (value in
  `Result::smallest_overlap_eigenvalue`), one line is printed at `verbosity` >= 1 and, if the SCF then does not converge, a
  second one; both advise `linear_dependence = 1e-5`. Test "hard: near_linear_dependence is set for the two-centre s-g basis,
  not for water/def2-SVP".

- Fixes from the review of #34, #35, #12 when merging them: `SCF::gradient` throws after `set_jk_builder` (it would
  differentiate DUSK's exact integrals, not the host's J/K) and for VV10 and laplacian functionals (their terms are not
  in `XC::gradient`); `dusk::cc` on an RHF reference with `triples_density` or `frozen_orbital_perturbation` runs the
  spin-orbital equations (the closed-shell path ignored both: it returned the CCSD density and the unperturbed
  energies). Tests "gradient: unsupported combinations throw", "cc: an RHF job with triples_density or
  frozen_orbital_perturbation is not run on the closed-shell path" (replaces a case that compared a path with itself).
  Needs BITE e74ca0e or newer (`ao_shell_radii` with a derivative order, #35).
- No behaviour change, measurements only (issue #20): TiO triplet from a core guess without ADIIS converges on a saddle
  point, `stability_check` goes on to pyscf's ground state; N2 at 2.2 A UHF has several stationary points, where
  `stability_check` ends depends on the path (list in `docs/conventions.md`). Tests "slow-solver: TiO triplet, core guess
  without ADIIS ...", "solver: N2 at 2.2 A, UHF with second order and stability_check ...", and the second `run()` in
  "solver: stability analysis follows a saddle point at most twice ...".
- VV10 non-local correlation and laplacian-dependent meta-GGAs (issue #35, branch `issue-35-vv10`). Functionals that
  threw "not supported" now run: new aliases `vv10`, `lc-vv10`, `wb97x-v`, `wb97m-v`, `b97m-v`, `scan-l`, `r2scan-l`, and
  every libxc name with a VV10 term or the density laplacian (`mgga_x_br89`, ...). VV10: energy and Fock contribution in
  every iteration, b and C from libxc, on a second grid `Options::nl_grid_level` (new; 0 = two levels below `grid_level`).
  Laplacian: AO second derivatives from `bite::ao_values` order 2. Still refused, now with the reason: Yukawa range
  separation, functionals without energy or potential in libxc (`gga_x_lb`; such names were accepted before), two
  VV10 components. Against pyscf 2.15.1: water totals of the five VV10 aliases within 2.3e-8 Eh (B97M-V 4e-9 against
  pyscf's finest grid), Ar2 interaction energies within 1.1e-7 Eh; E_xc of BR89 2e-8 Eh from libxc on pyscf's grid.
  Tests "dft: VV10 ...", "dft: laplacian ...", "dft: UKS equals RKS for VV10 and laplacian functionals", "slow-dft: VV10
  ...", "slow-dft: laplacian ..."; references from `tools/gen_vv10_refs.py`. Not in the C API: `nl_grid_level` (default
  used). Not verified against another program: SCF energies of SCAN-L and r2SCAN-L (pyscf refuses them).
- `dusk::cc` on a restricted reference runs closed-shell spin-adapted equations (new option `CCOptions::spin_adapted`,
  default true; false gives the spin-orbital equations as before). Same energies and density (within 3e-13 Eh and
  9e-13 against the spin-orbital path), water def2-TZVP CCSD(T) + density 40 s -> 0.24 s and 3.4 GB -> 0.1 GB. The
  unrestricted path is 8 times faster (CH3 def2-TZVP 78 s -> 9.5 s, 6.0 -> 1.5 GB) from leaner tensor kernels; MP2 on
  a restricted reference needs about half the memory. Numbers and what is still slow: `docs/HANDOVER.md`,
  "Correlated methods". Tests "cc: closed-shell equations reproduce the spin-orbital ones ..." (also "slow-cc: ..."),
  "cc: einsum and the tape reproduce their first versions ...", "cc: the tensor kernels reproduce their first
  versions ..." [issue #12, branch issue-12-cc-speed].

## 2026-11-29

- DEFAULT CHANGE: `Options::soscf` is false again (also `dusk_options_default`). The SOSCF rung cost 17 to 31 % SCF time
  for PBE and B3LYP on alanine and sucrose (more iterations; `docs/performance-cluster.md`), so it is an opt-in keyword:
  `soscf = true` gives NoSpherA2's ladder Roothaan < DIIS < SOSCF < TRAH. `damping_eases` stays on. Test "convergence:
  alanine ..." pins both paths.

## 2026-11-27

- `set_basis_directory` and `load_basis` share the directory under a mutex (review-round2 item 16: a data race when both ran
  at once). Test "unit: set_basis_directory while another thread loads bases". `examples\run_scf` also reads DUSK_METHOD,
  at once). Test "unit: set_basis_directory while another thread loads bases". `examples
un_scf` also reads DUSK_METHOD,
  DUSK_GRID, DUSK_AUX (RI-JK) and DUSK_SOSCF.
- REVERTED: the scaled L-BFGS seed of SOSCF (gamma = s.y / y.D^-1.y, entry below). On CH3 UKS/LDA, grid level 5, RI-J it
  sent SOSCF to a point the quadrature puts 6e-8 Eh below the SCF solution, with a commutator of 9e-2, where neither TRAH nor
  DIIS converged (slow test "slow-dft: reference energies against occ_dft.json"); capping gamma at 1 did not help, the
  unscaled seed (NoSpherA2's) converges there in 9 iterations. Alanine back to PBE 23 / B3LYP 19 iterations.
- C API: `dusk_create_shells` / `dusk_shells` take the orbital basis (and optionally the auxiliary basis) as shells per atom,
  for C, Fortran or Python hosts with their own basis library, built through `dusk::Input` like a C++ host's. Test "capi: a
  basis given as shells equals the bundled file, with and without density fitting" (bit-identical energies, malformed
  shells refused with a message).
- The level shift raises the virtual space of the orbitals of the last diagonalisation (S - S C_o C_o^T S, NoSpherA2's
  S C_v C_v^T S), not S - S D S of the density: under damping D is a mix and not idempotent, and the shift reached into the
  occupied space. Damping 0.8 with a 1 Eh shift (NoSpherA2's `slow_conv`): water 37 -> 26 iterations, stretched water
  66 -> 44 (test "solver: a fixed damping eased as NoSpherA2 does"); P1 XCW lambda 0 with `slow_conv` 35 -> 27 (occ 25).
  The ROHF shift has the same form and was left as it is (its code carries the do-not-touch warning).
- Hand-overs to SOSCF/TRAH take their first step in the same iteration also after a difference Fock build (exact to ~1e-11
  Eh, the steps are judged at 1e-8), unless model terms were evaluated incrementally in that iteration. Alanine HF/def2-SVP
  14 -> 13 iterations.
- The eigensolvers of the SCF step (`la::eigh`, also inside `solve_fock`, and `la::lstsq`) run with one MKL thread up to
  dimension 1000 (`la::kSerialDim`; `DUSK_SERIAL_DENSE=<dim>` overrides it for measurements). Threaded dsyevd waits at every
  barrier: sucrose HF/def2-SVP at 8 threads, diagonalisations of one run 2.15 s threaded, 0.12 s serial (measured on a host
  loaded by another job); the gemms stay threaded (they gain: 0.21 s against 0.30 s serial). NoSpherA2's SCF runs these serial
  too. `examples\run_scf` reads `DUSK_VERBOSITY` and `DUSK_THREADS`.
- DFT grid: the Becke cell products visit the other atoms nearest-first and stop below 1e-30, instead of the full O(natom^2)
  product per point. Sucrose level 3: point count, weight sum and a smooth integral equal to 16 digits (test "dft: Becke
  weights of sucrose ..."); gly15 (108 atoms) grid build 5.44 -> 1.74 s at level 3, 2.69 -> 0.86 s at level 2 (test
  "slow-dft: grid build time of gly15", report only; measured beside another 12-thread job).
- An exception inside the XC quadrature or the RI-K half transform (bad_alloc of a per-thread buffer, a throwing XC
  body) reaches the caller of `SCF::run` instead of terminating the process (`src\core\omp_exceptions.hpp`; review-round2
  item 9). The XC loop also clears its per-block flag before each block, so a failed block cannot be scattered from a
  stale buffer. Test "unit: an exception inside an OpenMP loop reaches the caller".
- SOSCF: the L-BFGS seed diag(h)^-1 is scaled every step by gamma = s.y / y.diag(h)^-1.y of the newest curvature pair
  (Nocedal & Wright 7.20); NoSpherA2's SOSCF does not scale it. Alanine zwitterion def2-SVP RI: PBE 23 -> 18 iterations,
  B3LYP 19 -> 16; hard HF cases: methyl/TZVP 15 -> 14, TiO 29 -> 27, stretched water 18 -> 19, O2 and F- unchanged.
- DEFAULT CHANGE: NoSpherA2's ladder Roothaan < DIIS < SOSCF < TRAH is the standard (`Options::soscf` now true). A cold
  start hands over to SOSCF once the commutator is below 3.3e-3, to TRAH when SOSCF gives up or DIIS is stuck or lost; warm
  starts go to TRAH. Hand-overs whose natural orbitals reproduce the density of a full Fock build take their first step in
  the same iteration (saves one Fock build per hand-over). Cost against DIIS alone, alanine zwitterion def2-SVP RI: PBE 23
  vs 16 iterations, B3LYP 19 vs 14 (test "convergence: alanine ..." pins both). `soscf = false` gives the old behaviour.
- DEFAULT CHANGE: a set `damping` follows NoSpherA2's dynamic damping (`Options::damping_eases`, default true): times
  0.75 per tenfold fall of |dE|, off below 10 x the energy threshold or at `damping_off`. Damping 0.8 (NoSpherA2's
  `slow_conv`): 45 -> 25 iterations on water, 45 -> 24 on stretched water (test "solver: a fixed damping eased as NoSpherA2
  does"); P1 XCW lambda 0 with `slow_conv` 45 -> 35 (NoSpherA2's own SCF 25). Also in the C API (`damping_eases`).
- C API: `dusk_set_strength` with an index out of range returns `DUSK_ERR_INVALID_ARGUMENT`, as `dusk.h` says (was
  `DUSK_ERR_FAILED`; review-round2 item 15). Test "capi: errors do not crash and leave a message".
- SAD guess: the atomic densities are cached per element, shell set and ECP instead of per element. Two atoms of one
  element with different shells (a per-atom basis through `BasisInput::atoms`) shared one block: the second got the
  first's density, and read past its end when its block was larger (review-round2 item 11). Test "input: atoms of one
  element with different shells get their own SAD density" (fails on the old code in both orders).
- Host-independent input interface `include\dusk\input.hpp` (`Input`, `BasisInput`, `ElementEcp`, `InputTerm`, `make_scf`):
  an SCF job as plain data for any host program, model terms included. Test suite `input`. [a994846]
- Replaced the first NoSpherA2-specific interface (`dusk::nosphera2`), which mirrored NoSpherA2's settings struct inside
  DUSK. [a994846]
- ROHF O2 triplet test passes on agreement with ORCA's saddle point; the stability analysis going on to the lower ROHF
  minimum is checked for doing so. [4e21fb3]
- ORCA 6.1.0 references for ROHF and the stability analysis (`tools\orca_solver_refs.py`, `tests\ref\orca_solver.json`):
  ROHF methyl, UHF O2, stability following of stretched H2 and water agree to < 1e-9 Eh. [e777b7d]
- Solver features of NoSpherA2's SCF_solver: stability analysis with instability following, confirmation iteration,
  SOSCF, rescue, level-shift/damping switch-off thresholds, TRAH stall give-up, natural-orbital hand-over starts, trust
  radius across runs, finite-difference Hessian check, broken-symmetry guess, <S^2>, NoSpherA2's convergence measures,
  commutator-drop full rebuild, `Perturbation::exact_evaluation`. Experimental ROHF/ROKS (`Reference::RestrictedOpen`, with
  NoSpherA2's warning). Test suite `solver`. `tools\build.ps1` finds Visual Studio's CMake. [65e1d48]
- Branch `nosphera2-solver` pushed to origin.

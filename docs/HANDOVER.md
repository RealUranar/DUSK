# DUSK handover (state of 2026-11-27)

For whoever continues the work. Everything here was true at commit `ca1dbdc` plus the commit that adds this file.
`docs/STATUS.md` is the chronological working log of the first two days (newest block on top, old names
"molscf"/"gtoint"/"libgtoint" in it); read it only for history. This file is the summary.

State of the branches on 2026-11-30:

- `main` is the only branch of this project, locally and on GitHub (pushed 2026-11-30 on Lukas's word; before
  that GitHub `main` was ce54eb1). `portable-build` (PR #2; 14/14 on Windows and on Linux with MKL and with
  OpenBLAS before the merge) and the local integration branch `ns2-portable` are merged into it and deleted. Johannes's `nosphera2-solver` stays on GitHub (Lukas: keep it).
- `main` = `nosphera2-solver` (Johannes, d552b4f) + `portable-build` + the commit that makes
  SOSCF opt-in (`Options::soscf = false`; it cost 17 to 31 % SCF time for PBE and B3LYP on alanine and sucrose,
  `docs/performance-cluster.md`; `damping_eases` stays on). Test "convergence: alanine ..." pins both paths.
  With the tests of 2026-11-29 on top: 14/14 on Windows and on Linux with MKL at b8082ab (later commits are
  documentation); OpenBLAS was not run for this tree (the cluster tree `~/source/dusk-linux/dusk-ns2` has no
  `build/ob`).
- BITE: on Linux b8082ab passes 14/14 against BITE 808ff6a and against 38a2474 (BITE's state of 2026-11-29). The
  newer BITE makes the SCF faster at 23 threads: sucrose 2 to 5 %, direct RI-K 12 %, gly15 4 % (HF) and 16 % (PBE)
  (B tensor, stored contraction, XC; `docs/performance-cluster.md`, section 5). Passing the derivative order to `ao_shell_radii` cost 2 to 5 % and was not taken. The Windows
  install of BITE is still the old commit.
- BITE on GitHub is 0265d29 since 2026-11-30 (38a2474 minus old internal paths). The same DUSK code passes 14/14
  against it on Linux with MKL (cluster head node, 16 threads, 2026-11-30; `~/source/dusk-linux/bite-install-0265d29`,
  build directory `dusk-ns2/build/b0265`). Not tested on Windows, with OpenBLAS or on macOS.
- The second checkout `D:\Claude_SCF_wt\nosphera2-solver` was removed on 2026-11-30 (with it the coverage build:
  `tools\coverage.ps1` builds it again). The dead branch `rik-pairs` is deleted; BITE removed
  `half_transform_pairs`.
- "jk: Options::eri_file ..." writes the fixed name `dusk_test_eri.bin` in the temporary directory: two test runs
  at the same time on one machine can fail each other (seen once, cluster job 1950057).

## What exists and where

| Piece | Location | State |
|---|---|---|
| DUSK (this library) | github.com/RealUranar/DUSK, branch `main` | everything pushed |
| BITE (integral library, formerly gtoint) | github.com/RealUranar/BITE; developed in a separate checkout | DUSK needs commit `eb8e903` or later; check that GitHub has it (its maintainer pushes only on request) |
| XCW backend in NoSpherA2 | github.com/AK-Kleemiss/NoSpherA2, branch `dusk-xcw` (3 commits on `0781070b`) | published, no pull request, not rebased on current `master` |
| Reference data | `tests/ref/` (occ and ORCA energies as JSON, geometries) | committed; regenerating needs occ/ORCA, running the tests does not |
| Benchmarks | `bench/`, results in `bench/results/`, report `docs/performance.md` | committed |

Layout: `include/dusk/` public headers; `src/core` (matrix helpers, molecule, timers), `src/integrals` (J/K
back-ends over BITE: direct, stored, RI), `src/guess`, `src/scf` (driver `scf.cpp`, Fock model `fock.*`, DIIS,
second-order solver `trah.*`, perturbations, scan), `src/dft` (grid, XC over libxc), `src/io`, `src/capi`;
`tests/` (doctest, one executable); `tools/` (build script, reference generators); `examples/`; `bench/`.
About 9-10k lines of C++.

## Building on a fresh machine

See `docs/building.md` (the user-facing build guide; `README.md` and `docs/user-guide.md` are written for
outside users since 2026-11-30, `examples/tour.cpp` compiles the guide's main examples). Things that are
machine-specific and will bite:
- `CMakePresets.json` hard-codes `D:/Claude_Integration/.mambaenv/...` (compiler, linker, Ninja, PATH).
- `CMakeLists.txt` falls back to `D:/Claude_SCF/extern/bite` when `extern/bite` is missing (marked `shortcut:`; it
  exists so that git worktrees of the repository can build). `extern/` is git-ignored: BITE must be installed
  there by hand (`docs/building.md`). After a BITE update: re-install, then rebuild DUSK (everything recompiles).
- BITE's installed package config points MKL at the environment it was built with; DUSK overrides `MKL_DIR` from
  `DUSK_ENV_PREFIX`. One MKL (static, LP64, intel_thread) and one OpenMP runtime (libiomp5md) per process; LLVM's
  `libomp.dll` must never be on the run-time PATH. The test executables get `libiomp5md.dll` copied next to them.
- The debug preset uses /MD (a /MDd build cannot link the release BITE). ASan preset: `win-clang-asan`.
- Linux and macOS (branch `portable-build`, 2026-11-28): `tools/build.sh toolchain|bite|dusk <root>` builds
  everything from micromamba prefixes; `.github/workflows/ci.yml` runs it on Windows, Linux and macOS (fast
  label) with the toolchain, BITE and object files cached. Linux x86-64 (clang 22, static MKL, Intel OpenMP) was
  built on the AKL cluster in `~/source/dusk-linux` and passes 14/14 on a compute node (job script in
  `/work/akkleemiss/lukas/agent-work/dusk/2026-11-28_linux-tests`). LAPACK goes through the Fortran symbols
  (`src/core/blas.hpp`, no LAPACKE; the wrappers copy into 64-byte aligned memory because MKL is bit-identical
  from run to run only then), one code path for MKL, OpenBLAS and Accelerate. macOS with Accelerate
  (`BITE_BLAS=ACCELERATE`) was built for the first time on 2026-11-30 on the AKL Mac (Apple M2, macOS 27.2,
  Apple clang 21, Homebrew cmake and libomp, BITE 0265d29, DUSK 3f91dd2): 0 warnings, 14/14 at 4 threads, ctest
  585 s, nothing had to be changed. It lives in `~/agent-work/dusk` there (`ssh AKL_MAC`, Florian's account: stay
  in that folder, `nice`, at most 4 threads; `bash mac_run.sh [ctest arguments]` builds and tests, summary in
  `result.txt`). That run used the system toolchain with `-DOpenMP_ROOT=/opt/homebrew/opt/libomp`, not the
  micromamba one of `tools/build.sh`, whose macOS branch is still untested. Without BLAS in BITE (`BITE_BLAS=NONE`) DUSK links
  conda-forge's OpenBLAS; that configuration passes 14/14 on Linux (OpenBLAS's thread-count setter is not thread-safe: `src/core/blas.hpp` skips it inside parallel
  regions), macOS itself only runs in CI. BITE's own `BITE_BLAS=OPENBLAS` fails to configure with conda-forge's
  OpenBLAS (no `OpenBLAS::OpenBLAS` target). The CI is manual-only and has never run (`docs/TODO.md`).
  The bench driver `bench/run_bench.py` is still Windows-only; the bench binaries build everywhere.
- As a subproject (2026-11-30, for NoSpherA2, which plans DUSK and BITE as git submodules): after the parent's
  `add_subdirectory(bite)`, `add_subdirectory(dusk)` uses that `bite::bite` and BITE's `BITE_BLAS`, builds only
  the library (`DUSK_BUILD_TESTS` and `DUSK_BUILD_PROGRAMS` default to off there), reuses a parent's `xc` target
  and exports `DUSK_BASIS_DIR`. Tested on Linux with a two-line parent project (run files in
  `/home/lukas/agent-work/dusk/2026-11-30_subproject` on AKL007); not tested on Windows, on macOS, with /MT or
  with a parent that brings its own MKL and libxc.
- No licence file yet: the licence of DUSK (and BITE) is undecided.

## Tests

`tools\build.ps1 -Preset win-clang-release -Test` runs the `fast` ctest label (11 entries, about a minute);
`-Slow` adds the long cases. One ctest entry per doctest name prefix (`unit`, `physics`, `reference`, `jk`,
`dft`, `perturbation`, `convergence`, `capi`, `ecp`, `hard`; a case named "slow-<suite>: ..." only runs under
the slow label). The full slow label takes several minutes on a quiet machine and hung for hours when the
machine was heavily loaded; running `dusk_tests.exe -tc=slow*` directly is the fallback. No test compares time.

Regenerating references (only needed for new cases):
- `tools/gen_occ_refs.py` drives occ through NoSpherA2 (`NoSpherA2.exe -occ <toml>`; the path to the exe and to
  occ's data is hard-coded at the top). occ cannot switch density fitting off from its input, so exact-integral
  HF references go through NoSpherA2's MP2 path; NoSpherA2 then hangs in `exit()` and the script kills it once
  the SCF is logged (leftover idle `NoSpherA2.exe` processes are a known nuisance).
- `tools/orca_ecp.py` needs ORCA 6.1.1 (`C:\ORCA_6.1.1\orca.exe`); `tools/convert_occ_basis.py` converts basis
  sets and def2 ECPs from occ's `share/basis` JSON to Gaussian94 (no downloads were used anywhere).
- `tests/ref/README.md` documents settings, grids and functional definitions of the references.
- `tools/gen_pyscf_orca_refs.py` (Linux; pyscf has no Windows build) writes `tests/ref/pyscf_orca.json`. On the
  AKL cluster: `sbatch <tree>/tools/gen_pyscf_orca_refs.sbatch <tree>` from a directory under `/work` (pyscf
  2.15.1 in `~/source/dusk-pyscf/env`, module `orca/6.1.1-avx2`; about an hour, alanine in pyscf is most of it;
  `--merge <old json>` keeps the pyscf values of unchanged cases, then 12 minutes). The run of 2026-11-29 is in
  `/work/akkleemiss/lukas/agent-work/dusk/2026-11-29_pyscf-orca-refs`.

Coverage: `tools\coverage.ps1` (preset `win-clang-cov`, llvm-cov) runs the whole suite and writes
`docs/coverage.md`: 99.5 % of the lines of `src/` and `include/dusk/` are reached (2026-11-29; 95.7 % before
the tests of that day), the 20 unreached lines and every reached line with a branch side never taken are
listed there. Branch sides are less complete (`scf.cpp` 667 of 734, `trah.cpp` 341 of 382).

## Correlated methods (`src/post/`, since 2026-11-30)

Basic versions for NoSpherA2 (list and order: `docs/TODO.md`, first section): everything in memory, plain loops
or one gemm, small molecules only; RHF and UHF references with exact integrals (DFT, RI and ROHF are refused).
- `dusk::mp2` (`include/dusk/mp2.hpp`): energy, unrelaxed and relaxed (Z-vector) density, frozen core.
- `dusk::cc` (`include/dusk/cc.hpp`): CCSD, (T) energy, unrelaxed CCSD density. Restricted reference: closed-shell
  spin-adapted equations (`src/post/cc_rhf.cpp`); unrestricted: the spin-orbital equations evaluated per spin block
  (`src/post/cc_uhf.cpp`); `CCOptions::spin_adapted = false`: the spin-orbital equations on full spin-orbital tensors
  for either reference (`src/post/cc.cpp`, the reference of the tests). In all three the Lambda equations are the
  reverse-mode derivative of the Lagrangian (`src/post/tape.hpp`).
- `src/post/mo_integrals.*`: AO to MO transformation of BITE's `coulomb_4c`, all nmo^4 in memory.
- Speed (issue #12, 2026-12-01; WSL, 2 threads at low priority, median of 5 alternating runs, min-max in brackets;
  CCSD + (T) + Lambda + density, no frozen core; program `bench/bench_post.cpp` = `dusk_post`):
  | case | before | now | peak memory |
  |---|---|---|---|
  | water def2-TZVP (43 functions), RHF | 40.0 s (39.8-40.5) | 0.24 s (0.23-0.25) | 3369 -> 93 MB |
  | the same with `spin_adapted = false` | 40.0 s | 6.0 s (5.8-6.1) | 3369 -> 874 MB |
  | CH3 def2-TZVP (49 functions), UHF | 78.4 s (77.7-79.1) | 9.5 s (9.4-9.6) | 6041 -> 1505 MB |
  | ethane def2-TZVP (98 functions), RHF, MP2 + relaxed density | 3.84 s (3.73-3.88) | 2.72 s (2.66-2.76) | 3026 -> 1619 MB |
  Before the change 70 % of the coupled-cluster time was copying (tensor permutations 42 %, sums of gradients and
  intermediates 28 %), 21 % dgemm, 1 to 2 % (T). What was done: (1) closed-shell equations for RHF; (2) `tn::einsum`
  hands operands to dgemm without a copy where their index order allows (transposition flags, either operand order),
  threaded permutations and sums; (3) the spin-orbital particle-particle ladder no longer builds the v^4 intermediate
  W_abef (UHF: kernels alone 78.4 -> 40.1 s, with the ladder 9.5 s); (4) a restricted reference stores one block of MO
  integrals, not three, and the AO integrals are moved into the transformation. The first versions stay callable
  for the tests: `CCOptions::spin_adapted = false` and the internal switch `tn::reference_kernels`. Closed shell
  against spin-orbital: energies within 3e-13 Eh, density elements within 9e-13 (water, CH3F, with and without a
  frozen core); new kernels against the first ones: identical to the printed 14 digits.
  One larger closed-shell run: CH3F def2-TZVP (80 functions) 5.7 s, 878 MB.
- The water row checked stage by stage (2026-12-01, a second sitting: 5 alternating runs of the three variants of
  `dusk_post`, median and min-max in seconds, iteration counts in brackets; the stages are its `s_cc_<stage>` output):
  | stage | first version (`old`) | spin orbitals, new kernels (`so`) | closed shell (`new`) |
  |---|---|---|---|
  | integrals (AO, transformation, blocks) | 0.39 (0.38-0.48) | 0.38 (0.38-0.42) | 0.058 (0.054-0.067) |
  | CCSD iterations | 19.1 (18.5-19.6) [17] | 2.41 (2.34-2.49) [17] | 0.078 (0.076-0.095) [16] |
  | (T) | 0.77 (0.76-0.79) | 0.78 (0.77-0.80) | 0.012 (0.011-0.013) |
  | Lambda iterations | 20.8 (20.4-20.9) [14] | 2.51 (2.48-2.55) [14] | 0.098 (0.088-0.104) [15] |
  | density (assembly after the last Lambda pass) | < 0.001 | < 0.001 | < 0.001 |
  | whole call | 41.1 (40.6-41.4) | 6.09 (6.05-6.23) | 0.250 (0.234-0.267) |
  The three variants do the same work to the same thresholds: E_CCSD,c agrees within 4e-12 Eh, (T) within 3e-13 Eh,
  each density has the electron count to 5e-15 and the dipole -0.82573734 a.u. (difference 1e-10). So the factor of
  about 165 is like for like; it is 6.7 from the kernels, the ladder and the integral blocks at unchanged equations
  times 24 from the closed-shell equations, and every stage gains (integrals 7, an amplitude or Lambda iteration 230,
  (T) 65). `old` is the first version's algorithm inside today's binary; main's own code (b7ad75b with timers) took
  40.6 s and 3425 MB in the log of the first sitting.
- Spin blocks for an unrestricted reference (`src/post/cc_uhf.cpp`, 2026-12-01, after the table above): amplitudes
  t1 (a, b) and t2 (aaaa, bbbb, abab), antisymmetrised integrals per spin pattern (v^4: aaaa, bbbb, abab), CCSD, (T),
  Lambda and density. The equations were not typed again: the class `Blocks` takes the einsum chain of the
  spin-orbital residual (a copy of the one in `cc.cpp`) and records, for each block of the result, the products of
  the operand blocks on the tape; antisymmetric index pairs keep one spin order, a contracted antisymmetric pair
  counts its (alpha, beta) part twice, so the o^2 v^4 ladder is three dgemm calls. Lambda and density are the same
  reverse pass; (T) is the spin-orbital formula per spin class (aaa, bbb, aab, abb), one occupied triple per OpenMP
  task. CH3 def2-TZVP, UHF, CCSD(T) + Lambda + density, 5 alternating runs, median (min-max):
  | stage | spin orbitals (`spin_adapted = false`) | spin blocks (default) |
  |---|---|---|
  | integrals | 0.93 s (0.90-0.95) | 0.36 s (0.35-0.37) |
  | CCSD, 19 iterations | 3.94 s (3.84-3.99) | 0.58 s (0.57-0.59) |
  | (T) | 1.04 s (1.00-1.05) | 0.067 s (0.064-0.084) |
  | Lambda, 15 iterations | 3.84 s (3.77-3.87) | 0.54 s (0.53-0.55) |
  | whole call | 9.75 s (9.60-9.85) | 1.55 s (1.54-1.57) |
  | peak memory | 1505 MB | 317 MB |
  One run each with a frozen core: 6.4 s / 1410 MB and 1.18 s / 299 MB. Against the spin-orbital path (OH, CH3, NH3+,
  quartet N, def2-SVP, with and without a frozen core, tightly converged): E_CCSD,c within 9e-14 Eh, (T) within
  2e-15 Eh, density elements within 6e-13. Against pyscf 2.15.1 (OH and CH3, frozen 0 and 1): E_CCSD,c and (T) within
  5e-11 Eh, dipole within 5e-9 a.u. (CH3 x component 6e-8: pyscf's own value of a dipole that is zero by symmetry).
  Tests "cc: spin-blocked equations ..." and "slow-cc: spin-blocked equations ...".
  What is left in the 1.55 s: 0.36 s permutations and 0.5 s small dgemm calls (the chain is ordered for
  spin-orbital tensors, and blocks derived from integrals by a permutation are made again in every iteration),
  0.26 s AO integrals and transformation.
- MERGE NOTE: main meanwhile has `CCOptions::triples_density` and `frozen_orbital_perturbation` in the spin-orbital
  path of `cc.cpp`. Neither `cc_rhf.cpp` nor `cc_uhf.cpp` knows them: when the branches meet, the two dispatch lines
  at the top of `cc()` must send calls with either option to the spin-orbital path (add
  `&& !opt.triples_density && !opt.frozen_orbital_perturbation` to both conditions), and the residual in `cc.cpp`
  stays the reference. Changes of this work to existing functions: `cc()` in `cc.cpp` (one dispatch line, five stage
  timers), `cc_closed_shell()` (one timer), `Tape::add` in `tape.hpp` (body moved to the new `Tape::sum`, which
  takes a vector), `main` of `bench/bench_post.cpp`.
- NOT done for speed: (a) MP2 beyond the integral blocks: in the ethane run above the transformation and the AO
  integrals are 66 % of the time, the plain loops (Lagrangian, Z-vector, density) the rest; the transformation waits
  for BITE's whole-tensor `mo_eri`. (b) Cache-blocked permutations, buffer reuse between iterations, integral-direct
  or density-fitted vvvv, contraction orders chosen for the spin blocks.
- Verified against pyscf 2.15.1 (water, CH3, OH, def2-SVP): MP2 totals to 10 decimals, CCSD and (T) within
  4e-11 Eh, dipole of the CCSD density within 3e-9 a.u.; relaxed MP2 density and (for HeH+) the CCSD density
  against finite differences of the energy in a field to 1e-9. Linux/MKL full suite 16/16; Windows fast label
  15/15 (run by the agent that wrote the code); macOS not run with these.

## What is verified (numbers are differences DUSK minus reference)

- Against pyscf and ORCA (53 cases, `docs/crosscheck.md`, asserted by the test "reference: pyscf and ORCA ..."):
  HF with exact integrals and RI-JK, RHF/UHF/ROHF, ECP, field and point charges within 2e-11 Eh of pyscf and
  5e-10 Eh of ORCA (AgH 5e-9); DFT (LDA to wB97X, exact and RI) within 5e-7 Eh of pyscf and 5e-6 Eh of ORCA;
  also the energy components, dipoles, HOMO/LUMO energies and <S^2> against pyscf. r2SCAN agrees with pyscf to
  7e-8 Eh, which answers the r2SCAN question in the occ line below: occ's grid, not DUSK's. NOT verified: SCAN
  (item 10 of the open work).

- Exact-integral HF vs occ: 24 cases (water, CH3, CH3F, ethane, NH3+, alanine; sto-3g to cc-pVTZ) within 1e-7 Eh.
- Density-fitted HF vs occ (RI-J and RI-K, def2-universal-jkfit): -9e-11 (water), -8e-11 (ethane), -1.4e-9 (alanine).
- DFT vs occ with RI-J, finest grids: LDA, PBE, BLYP, TPSS within 1.8e-6 Eh on 5 cases; hybrids on water
  (RI-JK): B3LYP +4e-8, PBE0 -2e-8, wB97X +1.1e-6. r2SCAN differs by up to 3.2e-5 (ethane): DUSK is converged
  to 2e-6 between its two finest grids, occ moves 8e-5 between its own grids - occ's grid is the likely cause,
  not proven.
- ECP (def2-SVP, exact RHF): vs ORCA <= 7.9e-9 Eh on HI, AgH, RbH, AuH, I2, CH3I, ICl, RbCl, iodobenzene
  (-1.35e-9); vs occ <= 7e-8.
- Internal: Vxc and Hessian-vector products against finite differences (<= 1.2e-8 relative), energy components
  sum to the total, rotation/translation invariance, 1 vs 8 threads, RI-K bit-reproducible for a fixed thread
  count, Molden output against an independent evaluator (4e-16), ASan-clean suites.
- XCW through NoSpherA2 (branch `dusk-xcw`, `scf_backend dusk`; occ stays the default): P1 test lambda = 0
  energy -1961.925585145 Eh (= reference); lambda scans agree with the occ backend to <= 1.2e-7 Eh at tight
  settings; NoSpherA2 ctest 1513/1513. P1 scan cost: 54 iterations / 115 J/K builds vs occ 55 / 104.

## Performance (details and caveats in `docs/performance.md`)

Same basis, density fitting and thread count; SCF time DUSK / occ: sucrose (45 atoms) HF 0.93, PBE 0.72, B3LYP
0.79 at 8 threads, r2SCAN 0.84 at 24; alanine HF 1.13 (1.56 at 24 threads), PBE 0.72, B3LYP 0.91, r2SCAN 0.67.
Neither program gains beyond 8 threads on an i9-13900 (8 P + 16 E cores); DUSK is best at 12-16. Background
load was 6-13 % during the run; DFT grids differ between the programs.

On a cluster node with 2 x 24 equal cores (2026-11-28, `docs/performance-cluster.md`) DUSK does gain beyond 8
threads: sucrose HF 5.3x at 8 threads, 7.1x at 23 (one socket), 8.3x at 46; PBE 6.1x, 9.6x, 13.8x. The JK build
limits HF. Timing there: `sbatch bench/cluster_time.sbatch <tree A> <tree B>` from a run directory (a new tree is
configured on the login node first, compute nodes have no network; `/usr/bin/llvm-ar` is missing on them too).

How to time: `bench/README.md`. `python -I bench\run_bench.py --table overnight --dry` shows the plan,
`--start-at`/`--stop-at`/`--resume` control a run, `--only` filters on the case id (last column of `--list`),
`bench/conv_check.py <results dir>` says whether the intervals are tight enough to stop,
`bench/analyse_overnight.py` rebuilds the report tables. The development machine was shared with BITE's
benchmarks: the two sides took turns and used a lock file `D:\bench_running.lock` (first word RELEASED = free).
House rules that were followed: every comparison with a 95 % interval and n, same-sitting interleaved A/B only,
a difference inside the noise is "no difference".

## Open work, most useful first

Postponed items with a date (CI on GitHub, macOS with Accelerate, cluster benchmarks): `docs/TODO.md`.
Every item below and in `docs/TODO.md` is also a GitHub issue (#3 to #35, created 2026-11-30).

1. **XC build**: DUSK's own density and Vxc assembly loops are 61 % (PBE) to 83 % (r2SCAN) of a DFT run on
   sucrose (`src/dft/xc.cpp`). Next step written up in `docs/performance-xc.md`: incremental XC with a rigorous
   per-block bound, which needs a shell-pair envelope max|chi_mu chi_nu| from BITE (asked for, not delivered).
   The Becke partition is still O(N_atom^2) per point; the AO cache budget is a fixed `memory_mb / 4`.
2. **RI-K**: dgemm/dsyrk are 69 % of density-fitted HF on sucrose (`src/integrals/ri_jk.cpp`). BITE has two
   requests in its `docs/optimization-backlog.md` (a half-transform over shell pairs; a Q range for the tensor).
   The second-order solver's response builds still use the density path, not occupied orbitals.
   Both requests were delivered in BITE 808ff6a (2026-11-29). `half_transform_pairs` in the direct path was
   about 6 times slower than the present code and is not used (`docs/performance-cluster.md`, section 4, local
   branch `rik-pairs`); Lukas asked BITE on 2026-11-29 to delete that function, so the branch is dead. The Q
   range saves memory only. The 69 % of the in-core path are untouched by either.
3. **Thread scaling**: nothing gains beyond 8 threads; `ri_j` gains 1.4x from 1 to 8, Fock diagonalisation does
   not scale. Per-section, per-thread-count data: group c in `bench/results/2026-11-26_overnight.csv`.
4. **Small-molecule HF** is slower than occ (fixed costs: guess, B-tensor set-up, diagonalisation).
5. **XCW**: the P1 energy jitters by about +-2e-8 Eh within a run (source not found: XCW evaluation or build),
   which costs iterations at tight convergence; the 115-vs-104 build gap is mostly that. NoSpherA2 settings
   without a DUSK equivalent: damp, shift, diis_damping, diis_shift, slow/fast_conv, check_hessian,
   hessian_df_basis, GPU Fock. The GPU build of the branch was never compiled.
6. **Robustness**: two centres 0.05 A apart (forced linear dependence) do not converge in 100 iterations;
   UHF has no instability following (stretched water lands on a saddle, lowest Hessian eigenvalue -0.61).
7. **Review leftovers** (`docs/review-round2.md`, section "left"): exceptions inside OpenMP regions terminate the
   process; per-thread RI-K buffers are not counted against `memory_mb`; the SAD density cache is keyed by Z
   only; `set_basis_directory` races with `load_basis`; under the second-order solver `level_shift`, `damping`
   and the DIIS options are ignored silently; `electric_field`/`point_charges` created before `set_ecp` use Z
   instead of the effective charge.
8. **Not implemented**, with what BITE already offers for it: nuclear gradients (`coulomb_4c_gradient`,
   3-centre and ECP gradients), X2C (`pnucp`), semi-numerical exchange/COSX (`contract_point_potential`),
   functionals that need the laplacian, VV10, double hybrids (not detected: they would run without the MP2
   part), a shared-library build (needed for Python ctypes), Fortran bindings, install rules
   (`find_package(dusk)`).
9. **Not verified**: def2-TZVP ECP numerics (only the data conversion was checked), a full SCF on a lanthanide,
   the meaning of the Molden `[Pseudo]` field as written, I2 PBE (+3.8e-5 vs occ, unexplained), unrestricted
   and density-fitted scans with the new second-order preconditioner, meta-GGA response other than r2SCAN,
   anything above 108 atoms, ECP timings (the bench binary never attaches an ECP; BITE's ECP has no screening).
10. **SCAN on the grid** (found 2026-11-29, `docs/crosscheck.md`): water/def2-SVP SCAN is -76.3273727 in DUSK
   (grid levels 4 and 5 agree to 7e-7 Eh), -76.3273498 in pyscf on its two largest grids, -76.3273610 in ORCA
   on a fine grid: 2.3e-5 Eh apart, no reference. A radial grid denser than level 5 would tell whether DUSK's
   value is the unconverged one; the test reports the case and does not assert it. r2SCAN is fine.
11. **Found by the tests of 2026-11-29, left as they are** (from the reports of the agents that wrote the tests;
   the numbers were not re-measured): `la::eigh` of a matrix with NaN returns NaN
   eigenvalues without an error (no check for non-finite input); single-precision storage of the RI tensor is
   switched on only by the environment variable `DUSK_RI_SINGLE`, not by an option (1.4e-6 Eh on water PBE);
   `JKBuilder::build_occ`'s base version (`src/integrals/jk.hpp` 28-31), `scf.cpp` 296 and
   `Soscf::last_gradient` are never called; TiO triplet from a core guess with ADIIS off and no rescue converges
   to -923.0223 Eh, 0.07 Eh above the ground state (-923.0940). Measured: N2 at 2.2 A, UHF with
   `stability_check`, ends after its two follows on a third saddle on Windows (lowest eigenvalue -0.42) and in a
   minimum on Linux (+0.013); the test "solver: stability analysis follows a saddle point at most twice ..." pins
   only the two follows and the lower energy. Whether the two platforms end at the same energy was not compared.
12. **Grid for heavy elements** (from the BITE session's reading of NoSpherA2 PR 256, FlorianKleemiss/NoSpherA2,
   head bda024a3, 2026-11-30; nothing measured in DUSK): (a) `make_grid` (`src/dft/grid.cpp` 236) has three
   element classes only (Z <= 2, <= 10, heavier), so Na and Hg get the same radial count, Lebedev ladder and
   pruning bounds. Florian found Fe, Hg and I about 10 times worse than C, N, O at one setting (his metric is
   form factors, harder than an XC energy) and added shells and Lebedev orders per row. The check: energy of
   level 3 against level 5 for an all-electron Fe, Rh or Hg case next to a light molecule. (b) The weight cutoff
   `wt[k] < 1e-15` (line 291) drops core points next to a heavy nucleus, where rho is about Z^3. Estimate by the
   BITE session from a hydrogenic 1s^2 density, not a DUSK run: below 1e-9 Eh at level 3, at level 5 about 4e-8
   (Fe), 4e-7 (Rh), 4e-6 Eh (Hg), constant per atom. Fix if wanted: divide the cutoff by max(1, Z^3), checked by
   the electron count of a heavy atom at level 5 with the cutoff on and off. Build fact for `dusk-xcw`: that PR
   makes NoSpherA2 on Windows use the static CRT (/MT) in every target; DUSK and BITE inherit it inside
   NoSpherA2's CMake tree, a separately built /MD copy would not link.

Deliberate limits in the code are marked `// shortcut: <limit>, <when to upgrade>`; `git grep "shortcut:"`
lists them all.

## Findings about other programs (worth knowing, not DUSK bugs)

- occ converges I2 at 2.666 A (RHF/def2-SVP) to an excited closed-shell state 0.22 Eh above the ground state.
- occ puts the unpaired electron of a doublet into beta (n_alpha < n_beta), so occ-based XCW wavefunctions of
  radicals carry negative spin density; energies are unaffected.
- occ's SCF thresholds cannot be set from its input (|dE|/E < 1e-6, commutator 1e-5); its default basis
  functions are cartesian unless `spherical = true` is set.
- ORCA's PBE uses rounded constants (mu 0.21952, beta 0.066725): 1.4e-5 Eh on water against libxc's PBE, gone
  with `%method XMuePBE 0.2195149727645171 CBetaPBE 0.06672455060314922 end`. ORCA's `VWN3` is libxc's
  `lda_c_vwn_rpa`. ORCA's DefGrid3 leaves 2.8e-5 Eh for r2SCAN on water (AngularGrid 7, IntAcc 8: 1.5e-7).
  ORCA's RI-JK for wB97X is 3.3e-5 Eh from DUSK and pyscf, cause not established.
- NoSpherA2's `gen_auto_aux` uses `gaussian_int(2l+2)`, which makes the effective exponent constant; DUSK's port
  uses `2l+3`. Flagged as a possible NoSpherA2 bug, not checked against the AutoAux paper.
- occ and BITE order spherical functions identically (m = -l..l, p as y z x): no index or sign map is needed
  between NoSpherA2/occ and DUSK, only row-/column-major copies and occ's factor 1/2 on the density.

## Working with BITE

BITE is a separate project with its own maintainer. The rule set by the owner: every integral DUSK needs is
implemented in BITE, never in DUSK. Requests go to BITE's maintainer with an exact signature and layout; its
`docs/STATUS.md` and `docs/optimization-backlog.md` track them. Delivered for DUSK so far: AO values on grids,
non-symmetric K, the fitted three-index tensor (packed and per shell pair), ECP integrals and gradients, pnucp,
point potentials for COSX, the four-centre J/K gradient, the stored-integral J/K object.

**BITE keeps no backward compatibility** (owner's decision, 2026-11-28): no deprecated aliases, no transition
headers; interfaces simply change. Every breaking change is recorded in BITE's `docs/breaking-changes.md` in
the same commit, newest first, each with a "what to change on your side" part. Before moving the BITE install
forward, read the entries above the commit DUSK was last built against (`eb8e903` on the first development
machine, `5914ed0` on the second; nothing breaks between those two). Candidates named there that would touch
DUSK when they come: atom indices as `size_t`, the `ShellPair` member type (used in `src/integrals/ri_jk.cpp`),
the argument order of `fit_density`, one name for the three-centre overlap.

## Conventions used in this repository

Commits: files staged by name, one logical change each; pushes only when the owner says so. Tests are never
weakened to pass; a failure is reported with its output. `docs/literature.md` is the method survey the design
started from; `docs/conventions.md` is the user-facing reference and was checked against the code.

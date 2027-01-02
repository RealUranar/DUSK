# DUSK handover (state of 2026-11-27)

For whoever continues the work. Everything here was true at commit `ca1dbdc` plus the commit that adds this file.
`docs/STATUS.md` is the chronological working log of the first two days (newest block on top, old names
"molscf"/"gtoint"/"libgtoint" in it); read it only for history. This file is the summary.

## NEXT (2026-12-29): BITE e19d112 (PR #53, W52) in the submodule, AVX2 default

- Submodule 1cc7fa2 -> e19d112 (197 BITE commits). Breaking changes (BITE `docs/breaking-changes.md`): none touches a
  DUSK call site (finite thresholds, one `Angular`, no BITE exception caught). `ExecOptions` grew a member: recompile.
- BITE's default became `BITE_ARCH=portable` (BITE #52). Standalone on x86-64 DUSK now sets `BITE_AVX2=ON` (= the old
  x86-64-v3); as a subproject (NoSpherA2) it sets nothing; a given or cached `BITE_ARCH`/`BITE_AVX2` wins. Configure
  prints `DUSK: BITE instruction set: ...`. Table in `docs/building.md`. Machine code checked (llvm-objdump, %ymm/%zmm/
  vfmadd; a plain "ymm" grep matches "nonsymmetric"): standalone Windows and Linux, BITE AVX2 in 75/79 resp. 70/79
  objects, DUSK 0; Linux portable and two NoSpherA2-like parents (-msse4.2, BITE_ARCH=portable FORCE; and a parent with
  DUSK only): DUSK 0, BITE AVX only in the 17 `*_avx2` copies and the AVX-512 `row_one_v4` of `stored_jk` (all run-time
  dispatched); Windows clang-cl portable: no AVX at all (no dispatch with clang-cl/MSVC/GCC: SSE2, ~1.5x slower).
- Tested: Windows clang-cl 72/72 (python skipped), Linux clang 22 + MKL head node 72/72; warnings as before (Linux 48
  in both BITE versions; Windows 68 from `getenv`/`fopen` in tests/examples/bench, not BITE). Energies old vs new BITE:
  same DUSK, head node, 8 cases from `2026-12-24_accuracy` (closed shell + ECP, UHF, ROHF, RI-JK, PBE0, r2SCAN, X2C,
  MP2; gradients for HF/UHF/PBE0): |dE| <= 3.6e-12 Eh (X2C, E = -7244.5), MP2 e_corr 1.8e-15, gradients <= 1.3e-14;
  run dir deleted (2026-12-31). Speed (old / new as configured / new portable + dispatch): not measured; the exclusive
  Slurm job 2957282 waited two days behind the accuracy arrays and was cancelled on Lukas's word (outdated by then).
- For NoSpherA2: its forced `portable` + SSE4.2 stays SSE4.2 in DUSK and BITE; on Linux/clang BITE's hot kernels then
  run as AVX2 copies chosen at run time (BITE measured 0.99 of x86-64-v3); on Windows (clang-cl) there are no such
  copies, BITE stays at the parent's flags (unchanged, it forced portable before too). An old NoSpherA2 build directory may still cache
  `BITE_ARCH=x86-64-v3` from before its FORCE; the configure line shows it.
- BITE bug (minor, not filed): with clang-cl and `BITE_AVX2=ON` the configure check tests `/arch:AVX2`
  (`cmake/Avx2Option.cmake` is included at `Options.cmake:37`, before `BITE_CLANG_CL` is set at :70); the build itself
  uses `/clang:-march=x86-64-v3`. Reproducer: configure BITE with clang-cl and `-DBITE_AVX2=ON`, the status line says
  `compiler OK (/arch:AVX2)`.
- New in BITE, not used yet: `pnucp_deriv_atoms`/`pnucp_gradient` (X2C gradients), `coulomb_3c_deriv_atoms_*`
  (density/coefficients/half/mo: per-atom RI derivatives, RI-K), workspace estimate and cap (`workspace_bytes`,
  `ExecOptions::workspace_bytes_max`, `retained_bytes`: could serve `memory_mb`), `multipole_deriv_atoms`/
  `multipole_hessian`, `contract_point_potential_multi`, `cpu_supported()`.

## NEXT (2026-12-21): improvement run of 18-20 Dec merged (main ed313d34)

- Source: Lukas's handover archive `DUSK_handover_2026-12-21.zip` (made on another computer; copy of the archive in
  `/home/lukas/agent-work/dusk/2026-12-21_handover/`, NoSpherA2 patches + `APPLY.md` + `SUMMARY.md` also in
  `D:\Claude_SCF_wt\handover_2026-12-21\`). Its bundle's `claude/integration` 201e1ab (643 commits on 6567afa) was taken
  with the history, authors rewritten to Lukas (tree identical; so every hash in its `SUMMARY.md` is the pre-rewrite one,
  tip 201e1ab = aa8d19ac here). What is new: `SUMMARY.md` section 2 (X2C, PCM, geometry optimiser, COSX, FD and analytic
  Hessians + thermochemistry, relaxed DH / RI-MP2 / DF-CCSD densities, C API shared library and install, big memory cuts
  in the CC densities). Caller-visible: `frozen_core = -1` is pyscf's chemical core (Li/Be 0, Na/Mg 1);
  `*_options_init` respects `struct_size`; `dusk_get_matrix` takes `int`.
- Fixes on top (518b620b, ed313d34): the handover was built on Linux only; three tests did not compile on Windows and
  two failed there (open files removed, `dusk.dll` not on PATH); `dusk_set_ecp` returning 0 overwrote the ECP name that
  `dusk_optimize`/`dusk_frequencies` reload; the python-test PIC build only with the BITE submodule; a "df:" test that
  never ran is now "cc:".
- Tested: Windows clang-cl 72/72 (python skipped); Linux clang 22 + MKL head node all 72 (fast 36/36, slow in three runs
  because one log was damaged). Not run: GCC/OpenBLAS (the handover ran it), macOS (CI).
- Review findings left open (low): `StoredJK` background save failure removes the target `eri_file` too; direct RI-K no
  longer falls back to exact K when B cannot be held (deliberate, prints at verbosity 1); COSX gradient scratch allocated
  outside `OmpExceptions`; `dusk_frequencies(ANALYTIC)` after `dusk_set_options` uses the old Result; X2C+ECP refusal in
  `SCF::init` after `h_threshold` is set. The handover's own open list: its `SUMMARY.md` section 8,
  `bite_requests.md` (12 BITE functions), `libxc_issue.md` (not filed).
- NoSpherA2: the 8 patches are applied on dusk-bite by the "Work on the dusk-bite branch" session, which moves its dusk
  submodule to ed313d34.

## NEXT (2026-12-14): BITE PR #40 (1cc7fa2) in the submodule

- Submodule moved f3438fc -> 1cc7fa2 (218 BITE commits: J-engine NaN fix #34, ECP quadrature fixes, ECP 0.3-0.6,
  Hessian integrals, `coulomb_3c_deriv_bounds`; read BITE `docs/breaking-changes.md`, none affects DUSK). Linux/MKL
  head node: 28/28 at 997dadf (the merge adds only a Windows C-ABI fix); Windows not built here (CI does).
- DUSK changes with it: `ri_exchange_gradient` skips (pair, P) triples with |w| B sum|Gamma| < integral_threshold
  (gradient change 9.7e-12 on n-octane/def2-TZVP B3LYP, energy bit-identical; whole run 1.004 [0.982, 1.026], n = 10,
  shared head node: no difference end to end; BITE measured the RI-K gradient part at 0.89-0.90 on an exclusive node);
  `MOBlock` counts mo_eri's working memory (max(out/2, 32 MiB)) before holding a block in memory; the iodobenzene
  ECP test checks all eight C-I distances instead of retrying.
- Not taken: PointPotentialPlan (DUSK builds V once per SCF), the Hessian integrals as a BITE-side fused kernel (DUSK has had analytic Hessians since 2026-12-19, docs/hessian-analytic.md, built on BITE's
  second-derivative integrals; the answer on BITE #17 parked `ri_jk_deriv`/`ri_jk_hessian`), AVX-512 dispatch (cluster only).

## NEXT (2026-12-05): three rounds of improvements on main

Each item was implemented in its own worktree, adversarially reviewed, fixed, fast set passing there; then merged.
- Round 1 (4ccd8a4, pushed, CI green): AutoAux fix, `dusk_cli` driver, response products #40, CASCI/FCI #42,
  incremental Vxc #28, heavy-element grid and Z^3 cutoff, `Result::ignored_options`, (T)-density follow-ups, the
  correctness sweep (`bench/results/2026-12-04_sweep/`, `docs/crosscheck.md`: ~880 comparisons, only AutoAux was wrong).
- Round 2 (8a8b758, pushed, CI green): TDA/RPA `dusk::tddft` #41, D3 (BJ/zero/ATM), small-molecule fixed costs #30,
  factored RI-K response #29, BITE as git submodule `extern/bite-src` #36 (`git submodule update --init`; the build
  takes it when present, `DUSK_BITE_PREFIX`/`bite_DIR` still work).
- Round 3 (55a6885, pushed with 64e5b4b): double hybrids (`dusk::double_hybrid`, `docs/double-hybrids.md`), nuclear gradients with an
  electric field and point charges plus forces on the charges (`SCF::source_gradient`), MP2/MPn/CC speed #12
  (`docs/performance.md`), near-linear dependence converges and stability analysis no longer misses a saddle
  (HANDOVER open work 6 and 8).
  Tested before the push at 64e5b4b (with ROHF-MP2): Windows submodule build 27/27 fast + slow, Linux/MKL 27/27 fast.
- ROHF-MP2 (64e5b4b, merge of branch `worktree-wf_fa3ce655-ab1-4`): semicanonical ROHF-MP2 (pyscf/ORCA definition,
  1e-9 Eh on CH3, NH2, O2, OH), energy only, conventional and fitted. It builds on the experimental ROHF orbitals
  (`src/scf/rohf.hpp`); Lukas agreed on 2026-12-05. In the merge, the ROHF path reuses `MP2Options::density = false`
  (the double-hybrid energy-only path) instead of its own `mp2_impl`; a double hybrid on an ROHF/ROKS reference is
  refused. `tools/check_dusk_cli.py` sections: K = TDDFT, L = D3, M = double hybrids, N = ROHF-MP2.
- Open from the reviews: double hybrids have no gradients or relaxed densities,
  ORCA's P86-on-VWN5 DSD variant not offered; field/charge gradients have no pyscf reference for DFT and RI (finite
  differences only); the post-HF buffer pool is capped at half of what `memory_mb` leaves (a guess, the tape's live
  intermediates are not measured); relaxed CCSD(T) density not benchmarked; lindep noise floor at s ~ 1e-7 (5e-8 Eh);
  N2 DIIS ends on a third saddle after two follows (documented); the "Intel oneMKL ERROR: Parameter 4 ... DGELSS" line
  came from the unit test that feeds `la::lstsq` a NaN (now refused before the call); r2SCAN relaxed TDDFT dipole 4e-7
  au off; the Molden test in `test_hard.cpp` uses fixed temp names (races when
  test binaries run in parallel); `docs/TODO.md` items 3/4 from the BITE-submodule review. Not run: OpenBLAS, macOS
  by hand (CI covers macOS).
- Leftovers to clean up on Lukas's word: worktrees under `.claude/worktrees/`, the
  test worktree `D:\Claude_SCF_wt\int-test`, cluster trees `~/source/dusk-linux/dusk-int1204`, `dusk-int1205`.

## Issue #46: which unrelaxed CCSD(T) density (2026-12-03, branch `issue-46-triples-density`)

Done: `triples_density` is now the derivative of the orbital-invariant (semicanonical) (T) (occupied-occupied and
virtual-virtual (T) blocks, formulae above `triples_energy` in `src/post/cc.cpp`), the pyscf `for_grad=True` / ORCA AUTOCI
density; `CCOptions::triples_semicanonical = false` keeps the old one (Fock diagonal only). Argument in `include/dusk/cc.hpp`
and the user guide: like CCSD the invariant (T) does not depend on rotations among occupied or among virtual orbitals, so it
is a function of f + V and its fixed-orbital derivative is the response density; the canonical formula with the diagonal of
f is not invariant. Independent check `tools/check_cc_t_invariance.py` (pyscf only, water cc-pVDZ, NoSpherA2 geometry):
E(x) with V added after the SCF, (T) in the semicanonical basis of f + x V vs with the diagonal of f + x V; for a V with
only oo/vv couplings and for z: for_grad=True matches the semicanonical FD to 3e-12 / 3e-11, for_grad=False the diagonal
FD to 4e-12 / 4e-11, the two differ by 2.6e-5 / 2.0e-4. ORCA 6.1 AUTOCI vs pyscf for_grad=True: occupations 5.8e-7
(for_grad=False 1.05e-4). DUSK vs pyscf for_grad=True: occupations 9.6e-13, |gamma_MO| 7e-11; vs ORCA 5.8e-7.
`frozen_orbital_perturbation` evaluates (T) in the semicanonical basis of f + V (gradient turned back), so the DUSK FD
tests check the new definition (water oo/vv V: 5.6e-12; old option against the diagonal (T): 1.7e-13). Relaxed density:
with the invariant (T) `cc_relaxed.cpp` runs without the canonical oo/vv conditions (`in.canonical = false`) and gives the
same `D_relaxed` as the old route to 1.9e-12 (water, OH def2-SVP) while the unrelaxed densities differ by 2e-4: the new
blocks reproduce the (T) orbital gradient computed from the integral derivatives. Fast tests 21/21; slow CC density tests (`-tc="slow-cc: *density*"`)
9/9: pyscf for_grad=True refs within 2.3e-11 (occupations), FD of the unrelaxed CCSD(T) density 3.3e-9, relaxed
CCSD(T) dipoles against the field FD 2.6e-9 (incl. CH3 with its degenerate e' pairs, now without the degeneracy check). Built in WSL against BITE main f3438fc (main fd57504 does not compile against the
shared WSL install e74ca0e: `StoredJK::create_streaming`; the i46 clone has its own f3438fc install).
Open: NoSpherA2 side (`CcsdDensity.DuskTriplesDensityIsTheFixedOrbitalOne`, `ccsd_t_occ_water.good`, wiki row) must move to
the new definition; the oo-block pass recomputes every triple (3x the (T) energy, a `shortcut:` comment); MP4 density
(`mpn.cpp`) is checked against finite differences incl. triples and frozen core, RHF and UHF (2026-12-19, `tests/test_mpn.cpp`); no Windows/cluster run.

## NEXT (2026-12-02 evening): five follow-up branches merged into `main`

Merged on Lukas's word (archive `dusk-unmerged-2026-12-02b.zip`, each branch verified alone on c86917d against BITE
main e74ca0e): `issue-10-fixes` (Foster-Boys saddle-point step; local CCSD density truncation analysed, opt-in
`density_singles_correction`), `issue-38-scf-convergence`, `issue-34-rohf-stamp`, `issue-hse06-noise` (docs only),
`issue-37-r2scan-speed`. The sections below give each one's cause, numbers and what is not done. Conflicts were only
appended entries (CHANGES, HANDOVER, `tests/test_convergence.cpp`; both kept). Still open from them: ROHF gradients
(need Johannes's / Lukas's yes, see #34 below), a cluster rerun of #37, the libxc issue for HSE06 (Lukas's call),
`bench_local` C6H14 with energy 1e-13 not rerun, Windows / macOS not run for the merge.

Cluster, 2026-12-02 evening: the per-phase profile (job 2002264, c86917d) is in `docs/performance.md` ("Per-phase profile") and
`bench/results/2026-12-02_cluster_profile/`. The DUSK / occ / ORCA comparison (job 2011906, see "Before that" below) is still
running. Its DUSK is `~/source/dusk-linux/dusk-bench-530aece`, a SYMLINK to `dusk-main-merge1202`: never build in that tree
while a job uses it (on 2026-12-02 17:26-17:32 it briefly held the merge build; restored to c86917d and rebuilt, no DUSK run
started in that window). The merge was tested in its own tree `dusk-merge1202b`.

## Memory limit without failures, part 1: RI B on disk (2026-12-02, branch `claude/memory-limits-9fa714`)

Lukas: `memory_mb` should never make a run fail; data that does not fit goes to disk when reading it back is cheaper than
recomputing it, by a soft measured rule. `memory_mb` stays the one limit (per process; the benchmarks' "100 GB RI
budget" is `memory_mb = 100000`). New: `Options::scratch_dir` (empty = current directory; the C API has it too) and
`Options::spill` (Auto / Never / Always), `src/core/scratch.hpp` (`ScratchFile`, `keep_on_disk`: keep while a read pass
costs at most 0.8 of the computation, a drop is for good). Used by RI-K's B on the direct path: the first build writes the
batches, later builds read them; exact K only when the reads of all passes cost more than two computations of B. No room,
no directory, a failed write or read: recomputed, one line at verbosity 1. Table of what each part does in
`docs/conventions.md` "Threads, memory and scratch".
Tests (tolerance fixed before the run): water def2-SVP, B on disk vs in core, K 2.5e-16, energy -7.1e-14 Eh (limit 1e-10);
many passes stay RI on disk (1.3e-15); Never and a missing directory recompute; ScratchFile round trip, cleanup, no-room
message; C API `spill` checked. Windows (BITE e74ca0e install) 21/21 fast; cluster head node see the commit message.
Two tests that check the exact-K fallback now set `spill = Never`.
Not done: post-HF (still runs over the limit), stored integrals beyond memory, the RI gradient's throw (all in
`docs/TODO.md`, first section; BITE #36 and #37 filed for them); no cluster timing of the rule on a real disk yet.
Found on the way: `extern/bite` (the default `DUSK_BITE_PREFIX` on Windows) is older than `main` needs (`src/dft/xc.cpp:191`
does not compile against it); builds of `main` need `-DDUSK_BITE_PREFIX=D:/Claude_SCF/extern/bite-e74ca0e`.

Part 2 (2026-12-03, same branch): BITE answered #36/#37 with `mo_eri_half` and the streaming StoredJK (f3438fc); both
were checked independently and DUSK #44/#45 closed (numbers in the issue comments). DUSK now builds against BITE f3438fc:
CI `BITE_REF`, Windows install `D:\Claude_SCF\extern\bite-f3438fc` (source `D:\Claude_SCF_wt\bite-f3438fc`, built with
BITE's `tools\build.ps1`), Linux `~/source/dusk-linux/bite-install-f3438fc` (52/52 BITE tests). No DUSK source change
was needed for the move. New `SpilledJK` (`src/integrals/stored_jk.cpp`): stored integrals over `memory_mb` (explicit
Stored or Auto) stream from disk instead of throwing (explicit Stored) or going direct (Auto); the first build is done
from disk and integral-direct on the same densities and the timing decides; `eri_file` is streamed and kept. Tests:
streamed J/K bit-identical to the in-memory tensor, energy difference 0, eri_file reused without rewrite, missing
directory goes direct. The old test "explicit Stored over the budget throws" now checks disk / direct instead.

Part 3 (2026-12-03): review of the branch (9 findings, all handled in a45dac3: `SpillMeter` shared by RI and stored and
re-checked on every read, build_jk buffers within memory_mb, Windows wide paths, eri_file free-space check, ...). Post-HF
step 1: `mo_integrals(basis, wfn, opt)` and `mo_eri(basis, opt, C1..C4)` (`src/post/mo_integrals.cpp`) keep the fast AO
route (coulomb_4c + transform_eri, about 2 nbf^4 at the peak, 3 unrestricted) while it fits `memory_mb` and otherwise use
`bite::mo_eri` per block, without the AO tensor. Used by MP2, CC (RHF, UHF, spin-orbital) and MPn through cc.cpp; local
correlation still uses the AO tensor (its many cluster transforms would recompute the integrals for each). Test: water RHF
and OH UHF def2-SVP under a limit that forces the route (asserted), MP2 and CCSD within 1.1e-16 of the AO route. Not
timed: mo_eri computes each quartet about four times (BITE shortcut), so the fallback is slower than the AO route.

Part 4 (2026-12-03): MP2 on disk. `MOBlock` (`src/post/mo_integrals.*`): one (pq|rs) block read in rows of p, in memory
when it fits its budget, else `bite::mo_eri_half` writes the half-transformed rows [mu][q][r][s] to a scratch file in one
integral pass and the first index is transformed in batches of p into a second one. MP2 now needs only K[s][o] =
(p q | j b) (n^2 o v per spin pair; one block RHF, four UHF) instead of three nmo^4 blocks: amplitudes and energy from the
active occupied rows, the Lagrangian from one pass over all rows. The CPHF (Gov) uses AO J/K builds from `make_jk` with the
SCF's options instead of the MO integrals (the old shortcut said so). Tests: MOBlock on disk vs memory 1.7e-15 (water
(nn|ov)); MP2 RHF water and UHF OH with memory_mb 0.5 (blocks on disk by the arithmetic in the test comment): e_corr
within 1.1e-16, unrelaxed and relaxed densities within 1e-10; the existing MP2 tests (pyscf energies, finite-difference
dipoles of the relaxed density, RHF = UHF paths) pass unchanged. Amplitudes stay in memory. Not timed.

Part 5 (2026-12-03): closed-shell CCSD. `cc_closed_shell` builds its blocks with occupied / virtual columns (`MOSource`:
the AO tensor computed once and shared while three nbf^4 plus the blocks fit, else `mo_eri`), never the nmo^4 tensor.
(ac|bd) is an `MOBlock` (memory or disk, by `ccdetail::ccsd_vvvv_budget`: memory_mb less an estimate of the other blocks
and about 30 o^2 v^2 of working set) and is applied row by row (`vvvv_from_rows`: per a, the row reordered to [b][c][d]
and one dgemm), through a new tape node `Tape::lin(a, F, F^T)` whose backward pass calls F^T (F itself here, (ac|bd) is
symmetric). `load_constants` takes a block function; the n^4 overload used by DF and local correlation wraps it.
Test: water def2-SVP CCSD(T) + density with (ac|bd) on disk (asserted by the budget): CCSD 5.6e-17, (T) 5.6e-18, density
1.7e-16 from the in-memory run; all cc tests incl. closed-shell = spin-orbital pass. Not done: ovvv (ov^3) and (T) stay in
memory; UHF / spin-orbital CC and MPn still hold nmo^4. Not timed.

Part 6 (2026-12-03, benchmark / review / cycles, Lukas: "benchmark, review, revise, two implementation cycles, repeat"):
- Benchmark 1 (job 2034294, c3a19ca: main f51d3a4 vs branch at default memory_mb, and the disk routes; script and
  `summary.py` in `bench/results/2026-12-03_memory_limits/`) and benchmark 2 (job 2034640, c20b548, adds a UHF CCSD(T)
  A/B and butane CCSD(T) with ovvv on disk) were queued; results go into that folder and `docs/performance.md`.
- Its smoke run found a real bug: MP2 relaxed CPHF stalled on alanine (frozen core 6) because the J/K builders screen
  the small CG trial vectors away (absolute threshold); fixed by scaling X to max 1 (c3a19ca, test fails without it).
- Script edits had turned five CRLF files into LF; restored (c3a19ca). Edits now go through a line-ending-keeping helper.
- Reviews: in-memory (ac|bd) back to one einsum (00f8a1f, the smoke run had CCSD(T) butane 29.7 s vs 20.3 s on main);
  MP2 RHF reads its block once; CC keeps main's integral route while it fits (94f689b; the per-block route transformed
  the AO tensor about 60 times for UHF).
- Cycle 1 (fc0825c): closed-shell (ia|bc) on disk, streamed einsums (`Streamed`, `Tape::lin`), (T) over occupied blocks.
- Cycle 2 (c20b548): UHF CC blocks from occupied/virtual columns. Cycle 3: the spin-orbital path (cc.cpp, MPn) cuts its
  blocks straight from the spin-pair integrals, no (2 nmo)^4 tensor (bit-identical). Cycle 4: the RI gradient no longer
  throws when B is not in core (fitted_pairs streams B; exact-K gradient when the energy's K was exact: finite
  difference 3e-10). Cycle 5 (85928e1): streaming moved into the tape (`Tape::stream_leaf`: any constant leaf can be
  read in slices; the closed-shell special case is gone); UHF <ab||cd> streamed from disk.
- Benchmarks: Lukas, 2026-12-03 night: "just do the work on the main node"; the Slurm jobs were cancelled and the
  benchmark of d109f27 against main runs on the head node (runs-head4.txt). Scratch on /home.old/lukas/dusk-scratch
  (local XFS, 336 GB free; Lukas: never the NFS home, "the maximally worst case"; the 70 GB root is not to be filled).
- Results in `docs/performance.md` (newest section): at the default memory_mb no difference to main except MP2 relaxed
  0.56 x (CPHF from J/K). Review 4 (890469d) after it: the Auto rule must never change the method (RI kept RI-K with a
  usable disk; it had switched to the exact K by timing, 1.5e-3 Eh), the stored rule decides on build 2 (build 1 is a
  guess density). Cycle 6 (12ab3f4): vvvv on disk reordered once, (T) blocks sized for the threads; CC on disk 1.59 x
  (vvvv) and 2.13 x (vvvv and ovvv) of in memory.
- Open (docs/TODO.md, first section): ovvv read six times per residual (fuse), UHF blocks other than vvvv, the
  spin-orbital nmo^4 blocks, MP2 amplitudes and the CC working set, local and DF correlation; a quiet-node (Slurm)
  repeat of the benchmark; the branch is not pushed (review first, Lukas's word).

Part 7 (2026-12-03, Lukas: "keep iterating"): 55dbde0 `Tape::ein_streamed` (several streamed constants of one base
stream, forward and adjoint in one pass; `Streamed::base/derive`): closed-shell (ia|bc) read once per residual, 0.848 +-
0.003 of the time. 8c60230: UHF ovvv, vovv, vvvo streamed when `ccsd_uhf_ovvv_on_disk` (one generic streamed-block
lambda from (pr|qs)/(ps|qr) row blocks, equal budget shares); UHF (T) reads vovv from the streams after CCSD. 91935df:
`ccdetail::Diis` keeps the overlap matrix (bitwise the same steps) and can keep its history in scratch files
(`disk_dir`), set when the ovvv blocks are on disk (1.047 +- 0.032, peak -190 MB on butane). Then the UHF slice
reordering threaded (0.89 / 0.93). Mutation checks: disabling the fused backward step or the exchange part of the
non-vvvv UHF streams fails the disk tests. Benchmarks 6-8 in `docs/performance.md`. Still open: see docs/TODO.md.
Review 5 (2026-12-03): UHF (T) reads its vovv streams in batches (a whole-block read left each row block a buffer of
its full size), in-memory DIIS without copies. Lukas: "Review and push": the branch fast-forwarded onto main.

## Issue #38 (2026-12-02, branch `issue-38-scf-convergence`, merged 2026-12-02)

`bench_post` RHF alanine/def2-SVP "SCF not converged". Cause: its `Convergence::energy` = 1e-13 is below the
resolution of E. Reproduced with bench_post's options (2 threads, WSL, BITE main e74ca0e): commutator 1e-10 at it 21,
1e-13 from it 36 (second order from 35), but |dE| scattered between 2e-13 and 2.0e-11 Eh until iteration 83, where it
was 0.0 by chance; on the cluster (23 threads) not within 100. No oscillation, no guess / DIIS / level-shift problem;
the UHF singlet of the same run converged by the same chance. pyscf 2.15.1 RHF same geometry: -321.566884417453 Eh
(conv_tol 1e-12, 15 cycles; default 1e-9: 11 cycles).
Decision (mine, nobody to ask): not a looser threshold in bench_post but a rule in the SCF: when the energy threshold is
below 1000 x machine epsilon x |E| (measured scatter: up to 280 of these units), |dE| at or below that resolution counts
as met, only once the commutator, gradient and both density criteria hold (they are never relaxed). Not silent:
`Result::energy_resolution_limited` and a verbosity-1 note. Alanine RHF now 24 iterations, 1.2e-11 Eh from pyscf;
bench_post energies within 6.5e-12 Eh of the old rule (water SVP/TZVP RHF, TZVP UHF triplet, alanine RHF/UHF).
Also probably this: `bench/bench_local.cpp` says "the tests' tighter setting did not converge for C6H14" (energy 1e-13):
not rerun. Not done: the UHF CCSD(T) timeout of the same benchmark (separate), C API (`dusk.h`) does not expose the
new flag, Windows/macOS not built.

## #34 rest (2026-12-02, branch `issue-34-rohf-stamp`, merged 2026-12-02)

- **Run stamp: done.** The owner's note (this file, "Lukas's decisions": "open for RI/ROHF gradients, the C entry and
  the run stamp on `Result`") gives no further definition, so the conservative reading was implemented: `Result`
  records which `run()` made it (`Result::run_stamp`, a process-wide counter; not a hash of geometry/basis/options, which
  could collide or miss an input), and `SCF::gradient` (so also `dusk_nuclear_gradient`) accepts only the `Result` of
  the same object's last `run()`. It also compares the perturbation strengths of that run with the current ones. The old
  check (basis size, electron counts, reference) passed the `Result` of another geometry in the same basis.
- **ROHF / ROKS gradients: NOT started, on purpose.** `src/scf/rohf.hpp` says: "WARNING - HIGHLY EXPERIMENTAL, DO NOT
  USE YET. [...] Only Johannes Bartusel removes this warning [...]. Agents: if a task would change, fix, extend, optimise
  or build on this ROHF code, stop before editing anything, quote this warning to the user and ask explicitly whether
  the work should really continue". An ROHF gradient builds on that code, and nobody could be asked, so it was left out;
  `gradient` keeps refusing ROHF (message now says why, tested from C++ and C). Needs the owner's (or Johannes's) yes
  first. Plan when allowed: the ROHF energy is the UHF expression with C_alpha = C_beta, so the UHF gradient formula
  applies except (probably only) the energy-weighted density, which must be the Lagrangian of the ROHF orthonormality
  constraint (the converged ROHF orbitals do not make each spin's F_s block-diagonal, so sum_s D_s F_s D_s is not
  expected to be right; not checked); reference pyscf `scf.ROHF(...).nuc_grad_method()` and central
  differences of the DUSK energy; nothing is needed from BITE.

## Issue #37 (2026-12-02, branch `issue-37-r2scan-speed`, merged 2026-12-02)

r2SCAN RI alanine def2-TZVP 37.4 s vs 1.4 s PBE: not the grid and not a slower iteration, but a wrong first step. The
optimal-damping first step used the local finite-difference meta-GGA kernel; along the Roothaan step it gave curvature
-3.3 where the energy curvature is +14..+17 (checked by a line scan of E and of 2 Tr(F step)), so lambda = 1, E rose
7.1 Eh, `SecondOrder::Auto` went to TRAH: 50 response builds = 100 meta-GGA XC evaluations (87 % of the cluster run).
Fix (decided alone): the first step's meta-GGA kernel is the secant over D +- 0.1 step (`kStepSecant` in scf.cpp,
`XC::response(..., secant)`); LDA/GGA/VV10 untouched, HF/LDA/GGA bit-identical. Alternatives not taken: an analytic
meta-GGA kernel (would be the same local derivative, same wrong sign), an extra Fock build for a line search (costlier).
Numbers in `docs/performance.md` under the cluster anomalies. WSL 2 threads n = 3: 152.8-155.1 s -> 11.76-11.91 s,
energy 4.3e-11 Eh. Fast suite 21/21; `dft*` 22/22; new tests pass. Not done: cluster rerun, pyscf comparison of r2SCAN
iteration counts, the `slow` label as a whole, the other functionals' first-step lambda (only alanine r2SCAN/PBE looked
at). Open: TRAH with a meta-GGA stays expensive (2 XC evaluations per Hessian product) whenever a run does enter it
(sucrose def2-TZVP r2SCAN spent 5.3 s of 48 s there); one r2SCAN XC evaluation is ~3x PBE.

## Before that (2026-12-02 morning): converged cluster benchmark done

`main` = `origin/main` = 10db4af. On 2026-12-02 a converged timing run was made on one exclusive cluster node (Slurm job 1995583,
2.49 h, DUSK 530aece, BITE 78931c4 = head of BITE `codex/open-issues`; 23 threads unless stated). Cases are
shuffled each round and repeated until n >= 5 and the 95 % half-width is <= 2 % of the mean; 76/79 converged.
Results are now the headline section of `docs/performance.md`; reproduce via `bench/README.md`; raw data, loop and job
script in `bench/results/2026-12-01_cluster_bite-78931c4/`. Cluster trees: `~/source/dusk-linux/bite-78931c4`,
`bite-install-78931c4`, `dusk-bench-530aece`; run dir `/work/akkleemiss/lukas/agent-work/dusk/2026-12-01_bench/`.
Open from it, not investigated (Lukas: issues only): #37 r2SCAN RI on alanine def2-TZVP 37.4 s vs 1.4 s PBE;
#38 `bench_post` RHF alanine def2-SVP fails "SCF not converged" (UHF CCSD(T) timeout at 1500 s noted there).
Not covered by the run: RI-J with exact K and analytic gradients (no bench entry).

MERGED 2026-12-02 (archive `dusk-unmerged-2026-12-02.zip`): #34 RI gradients + `dusk_nuclear_gradient`, #12 spin-blocked
UHF CC, #3 relaxed CCSD/CCSD(T) density, #10 local correlation (stages 1-5); one compile fix (`sl.Ti`) and the ethane
localisation test now compares the Fock trace with the canonical-orbital trace instead of sum(eps) (the old check
measured SCF convergence, 7.3e-12; now 4e-14, tolerance unchanged). Linux/MKL, BITE 78931c4, 16 threads: full suite
21/22 before the test fix, the failing case passes after it (tree `~/source/dusk-linux/dusk-main-merge1202`).
Windows and macOS not run. Open from the archive: HSE06 energy noise ~1e-8 Eh (cause found in libxc, see the
next paragraph); Foster-Boys does not
converge on OH alpha orbitals; local CCSD density error 1.1e-3 a.u. in the dipole when truncated.

HSE06 ENERGY NOISE (2026-12-02, branch `issue-hse06-noise`, docs only): the cause is libxc, not DUSK and not BITE.
libxc's `gga_x_wpbeh` (both components of `hyb_gga_xc_hse06`/`hse03`/`hse12`...) rescales the reduced gradient with
`s_scaling_2` (maple/scaling.mpl): s for s < 1, s - ln(1 + e^(s - 8.572844)) from s = 1 on, a step of 5.1e-4 in s
at s = 1 and so a step in e_xc at every grid point whose s crosses 1 when atoms move. Same code in libxc 6.2.2 (DUSK)
and pyscf 2.15.1's libxc 7. Measured on water def2-SVP (gradient-test geometry), 11 energies over +-0.01 bohr along one
fixed direction, RMS residual of a quartic fit (quadratic fits are dominated by the cubic term, 5.5e-8, for every
functional): DUSK grid 3: HSE06 4.5e-9, PBE0 3.6e-13, wB97X 1.0e-13, PBE 4.2e-13; HSE06 with tighter SCF
(1e-12 Eh) 4.5e-9, integral_threshold 1e-20 4.5e-9 (energies identical to 1e-12), grid 5 4.1e-9; semilocal only
(`gga_x_wpbeh,gga_c_pbe`, no exact exchange at all) 8.2e-9. pyscf grid 3: HSE06 2.3e-8, PBE0 3.4e-13, wB97X 6.8e-13,
so pyscf is not smooth either. Decisive: on pyscf's converged HSE06 densities, re-evaluating the semilocal part with the
gradient scaled so that libxc sees the continuous H(s) = s - ln(1 + e^(s - smax)) below s = 1 too takes the residual from
2.3e-8 to 2.9e-12 (it also moves the energy by 4.2e-4 Eh; 210 grid points within |s - 1| < 0.01). Decision: no change
in DUSK. A local patch of libxc or a DUSK-side input transform would make DUSK's HSE06 differ from every libxc-based
program by ~4e-4 Eh and break the pyscf references; finite-difference checks of HSE gradients stay impossible until libxc
changes. Request for a libxc upstream issue (gitlab.com/libxc/libxc; not BITE): `xc_gga_exc` of `hyb_gga_xc_hse06`,
unpolarised, rho = 0.1, sigma = 8.247848175956364e-02 (s = 1 - 1e-10) gives exc = -0.3367043432037167, sigma =
8.247848179255506e-02 (s = 1 + 1e-10) gives -0.3366709980100140: a step of 3.3e-5 Eh where gga_x_pbe steps -1.9e-11.
Expected: continuous (e.g. the Henderson form s - ln(1 + e^(s - smax)) for all s, or s_scaling_3). Scripts (outside the
repo): `D:\Claude_Integration\DUSK\scripts\hse_*.py`, `hse_dusk_exp.sh`, `test_zz_hse_exp.cpp`. The comment in the
HSE06 case of `tests/test_gradient.cpp` ("not smooth enough") could name this cause when that file is next touched.

IN FLIGHT (2026-12-02): same-sitting DUSK / occ 09_26 / ORCA 6.1.1 SCF timing, Slurm job 2011906 (2002258 cancelled: ORCA could not start its MPI ranks under Slurm, fixed with OMPI_MCA_rmaps_base_oversubscribe and a water guard run; state not checked since), run dir
`/work/akkleemiss/lukas/agent-work/dusk/2026-12-02_cmp/` (`bench_cmp.py`, `cmp_full.sbatch`, `settings.md`; done when
`results/DONE` exists). 25 cases DUSK and ORCA, 20 occ (its RI wB97X gives HF-like energies: not run). All RI-JK,
23 threads. Pilot alanine SVP PBE: occ -1.7e-6, ORCA -6.6e-5 Eh from DUSK (ORCA's XC; HF agrees to 1e-9; grid-
independent). ORCA uses `B3LYP/G`; its peak RSS is one MPI rank. When done: add a comparison section to
`docs/performance.md` with n, mean and 95 % CI per program, whole-process and SCF-only times.

## Before that (2026-12-01 night): issue walk-through with Lukas done

`main` = `origin/main` (pushed). Tonight: #35, #34, #12 merged with the review fixes; #7 merged (B-F polarisabilities
read in Das and Thakkar 1998 via Zotero); #18 warning on a nearly singular overlap (option b); #17 tolerance (option
c: 4 waters at level 5 asserted at 1e-7 Eh/atom, 150 atoms reported only) and Molden [Pseudo] checked; BSD-2
`LICENSE`; ORCA AutoCI MP3/MP4(SDQ)/MP4 references for #4 (`tests/ref/orca_mpn.json`, `tools/gen_orca_mpn_refs.py`,
no DUSK code uses them yet). Full suite 20/20 on Windows, Linux and macOS at bbdc409 against BITE `codex/open-issues`
f49f70d (GitHub's branch has moved on: 9711118 at 2026-12-01 night). Closed: #35, #7, #14, #17, #18, #24, #26.

Lukas's decisions per open issue (2026-12-01):
- #3 (T) density: work is under way elsewhere, expected in the next zip. Do not start it here.
- #4 MPn: DONE 2026-12-01, `dusk::mpn` (`include/dusk/mpn.hpp`), see "Correlated methods". NoSpherA2 can now accept `mp3`,
  `mp4(sdq)`, `mp4` (not passed on yet).
- #10 CIM-CCSD: keep open, last of the NoSpherA2 list.
- #12 CC speed: wait for BITE `mo_eri` on BITE `main` before the MO-integral work.
- #22 CI: later; BITE is public, no deploy key needed. #36 (new): BITE as a git submodule; also holds the
  Windows/macOS install and shared-build check moved from #24.
- #25 Accelerate threads, #28-#30 speed, #31 XCW jitter, #32 benchmarks: keep open, no work now ("correctness first").
- #34 gradients: open for RI/ROHF gradients, the C entry and the run stamp on `Result`. (2026-12-02: RI and C entry
  merged; run stamp on branch `issue-34-rohf-stamp`; ROHF waits for permission, see the top of this file.)

Builds: Windows `build\local-release` is configured against `extern\bite-f49f70d` (`DUSK_BITE_PREFIX`, `bite_DIR`);
`extern\bite` is still the old install. Cluster: `~/source/dusk-linux/bite-install-f49f70d`, DUSK trees
`dusk-main-bbdc409`, `dusk-i17`, `dusk-i18`; Mac: `~/agent-work/dusk/bite-install-f49f70d`, `dusk-bbdc409`.
For NoSpherA2 (not passed on yet): NoSpherA2 10_26 rejects a Molden `[Pseudo]` block right after `[Atoms]`.
Cleanup when convenient: worktrees `D:\Claude_SCF_wt\i17`, `i18`; local branches `integration-2026-12-01*`,
`integration-issue-7`, `issue-17-followup`, `issue-18-lindep-warning`; refs `refs/bundle*`.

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
- Version numbers (README, "Version numbers"), from release 0.1.0 on: the third digit counts corrections, the second one new features, changed defaults and changes of the
  interface. So say of every change which of the two it is, in its entry in `docs/CHANGES.md` and in the pull request. Only corrections go to a release branch.
- Licence: BSD 2-Clause, as BITE. Whoever adds code, tables or data of others adds a line to `THIRD_PARTY_LICENSES.md`, and the licence text to the
  install rules in `CMakeLists.txt`.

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
- `dusk::mpn` (`include/dusk/mpn.hpp`, `src/post/mpn.cpp`, issue #4): MP3, MP4(SDQ), MP4 energies and ORCA AutoCI's
  unrelaxed density, spin orbitals, RHF/UHF, frozen core. How ORCA's density was pinned down (prototype scripts in
  `/home/lukas/agent-work/dusk/2026-12-01_mpn/proto` on the cluster, ORCA runs in `../gen/orca_mpn_runs`): oo/vv blocks =
  dE_MPn/df at fixed orbitals (MP3: ov block zero, natural occupations 8e-9); MP4(SDQ)/MP4 add an ov block, fitted
  against ORCA's MO-basis density after mapping its AO order to pyscf's (residual 6e-11): 1/2 sum_me u_imae s_me and, for
  MP4, 1/8 sum u_ijab t3_ijkabc (u, s second-order doubles and singles). Only water and OH checked; a molecule where
  these terms are larger would test them harder. Test "mpn: ..." (`tests/test_mpn.cpp`).
- `dusk::cc` (`include/dusk/cc.hpp`): CCSD, (T) energy, unrelaxed CCSD density. Restricted reference: closed-shell
  spin-adapted equations (`src/post/cc_rhf.cpp`); unrestricted: the spin-orbital equations evaluated per spin block
  (`src/post/cc_uhf.cpp`); `CCOptions::spin_adapted = false`: the spin-orbital equations on full spin-orbital tensors
  for either reference (`src/post/cc.cpp`, the reference of the tests). In all three the Lambda equations are the
  reverse-mode derivative of the Lagrangian (`src/post/tape.hpp`).
- Unrelaxed CCSD(T) density (`CCOptions::triples_density`, issue #3, 2026-12-01): dE_(T)/dt as a constant source in
  the Lambda equations, dE_(T)/df (denominator diagonal, f_ia) added to the density; both typed by hand in
  `triples_energy` (`src/post/cc.cpp`), not on the tape. Definition of pyscf's `make_rdm1` (no off-diagonal
  occupied-occupied / virtual-virtual (T) terms, no orbital response). SUPERSEDED 2026-12-03 by issue #46 (section at
  the top): the default now has those terms (pyscf for_grad=True); the numbers below are of the old definition. RHF and UHF, with and without frozen core (an RHF or UHF job with `triples_density`
  or `frozen_orbital_perturbation` runs the spin-orbital path: the closed-shell and spin-blocked ones have neither).
  Against pyscf 2.15.1 (`tests/ref/cc_t_density.inc`; water def2-SVP/SVPD, OH, CH3): energies within 8e-12 Eh, MO
  density elements 6e-11, natural occupations 2e-11, dipole 2.3e-10 a.u. Against central differences of the CCSD(T)
  energy for an operator added after the SCF at fixed orbitals (`CCOptions::frozen_orbital_perturbation`): 3e-9
  a.u. (water, OH). NOT compared with a field through the SCF: that derivative contains orbital response, which
  this density does not have. Linux only (WSL, MKL); tests "cc: ccsdt-density ..." and "slow-cc: ccsdt-density ...".
- Orbital-relaxed CCSD and CCSD(T) density (`CCOptions::relaxed_density` -> `CCResult::D_relaxed`, issue #3 follow-up,
  2026-12-01; `src/post/cc_relaxed.cpp`, equations in its header comment). `cc()` hands over dL/df and, from one more
  reverse pass with the integral leaves switched on, dL/d<pq||rs> (plus the hand-typed (T) integral derivatives in
  `triples_energy`); `cc_relaxed.cpp` builds the orbital gradient with one gemm, fixes the core-active rotations (and
  for (T) the occupied-occupied and virtual-virtual ones: canonical orbitals) directly, solves the Z-vector equations
  (same CG as `mp2.cpp`, a copy) and back-transforms. RHF and UHF, with and without frozen core. Check: dipole against
  central differences of the total energy with the field in the SCF (h = 4e-3 and 2e-3, Richardson): water RHF and OH
  UHF, def2-SVP, 0 and 1 frozen: largest difference 2.0e-9 a.u. (CCSD and CCSD(T)); STO-3G cases 1.5e-10; HeH+ (full
  CI) relaxed = unrelaxed to 7e-14. The finite-field numbers themselves agree with pyscf 2.15.1 finite-field CCSD and
  CCSD(T) energies to 2e-10 a.u. (water, script not in the repository). CH3 only runs through (dipole zero by symmetry).
  Not covered: `frozen_orbital_perturbation` together with it (refused), degenerate orbitals with a non-stationary
  (T) energy (refused), the C interface and the input readers (no key), any speed or memory work (two more dense
  (2 nmo)^4 arrays). Tests "cc: relaxed-density ..." and "slow-cc: relaxed-density ...". Linux only (WSL, MKL).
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
  stays the reference. Done in the merge of main e253998 (branch `issue-12-uhf-blocks-main`): one dispatch condition
  for both fast paths; test "cc: a UHF job with triples_density or frozen_orbital_perturbation is not run on the
  spin-blocked path". Changes of this work to existing functions: `cc()` in `cc.cpp` (one dispatch line, five stage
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

## Local correlation (issue #10, branch `issue-10-local-cc`, stages 1-5 done)

On 2026-12-02 (branch `issue-10-local-cc-main` = that work merged with `main`): the Foster-Boys saddle point on OH
fixed and the CCSD density truncation error analysed (inherent; experimental singles correction), both under stage 5.

Scheme: the issue asks for "local (cluster-in-molecule) CCSD", so the route is cluster-in-molecule (CIM) with local
natural orbitals (LNO), not DLPNO: Li, Ma, Jiang, J. Comput. Chem. 23, 237 (2002); Li, Piecuch, Gour, Li, J. Chem.
Phys. 131, 114109 (2009); Rolik, Kallay, J. Chem. Phys. 135, 104111 (2011). Its advantage here: every cluster is an
ordinary closed-shell CCSD in a small orbital set, so the existing solver (`cc_rhf.cpp`) does the work; no PNO
residual with pair-specific virtual spaces is needed. Localisation: Foster-Boys (Rev. Mod. Phys. 32, 300 (1960)) and
Pipek-Mezey (J. Chem. Phys. 90, 4916 (1989)) by Jacobi sweeps. Local MP2 equations in non-canonical occupied
orbitals: Pulay, Saebo, Theor. Chim. Acta 69, 357 (1986). Nothing copied from other programs.

Stage 1 (done; `include/dusk/local.hpp`, `src/post/localize.cpp`, `src/post/local_corr.cpp`, `tests/test_local.cpp`):
- `localize_occupied`: rotation within the active occupied space (frozen core kept canonical). Tests: U orthogonal,
  density and Fock trace unchanged to 1e-12, functional >= canonical, functional and Boys spread sum against pyscf
  2.15.1 (`tools/gen_local_refs.py`) within 4.8e-9 for water, water dimer (fast) and ethane (slow), def2-SVP, both
  methods. pyscf's optimiser alone stops at saddle points from symmetric starts (water Boys F 1.18 instead of 2.58);
  its own stability step (`stability(return_status=True)`, repeated) reaches DUSK's values, which are the references.
- `local_correlation`: iterative local MP2 for all pairs in localised occupied / canonical virtual orbitals; for each
  localised orbital i the virtual density from its pairs D(i) = sum_j sym(T_ij^T (2 T_ij - T_ij^T) + T_ij (...)^T)
  (sum_i D(i) = the MP2 virtual density), its eigenvectors with |occupation| >= `lno_threshold` (semicanonicalised)
  are the LNOs of i; MP2 and optionally CCSD in (all active occupied, semicanonical) + (LNOs of i); E_i =
  sum_j sum_ab (2 (ia|jb) - (ib|ja)) tau_ij^ab with i fixed (amplitudes rotated back to the localised basis);
  E = sum_i E_i; `e_ccsd_corrected` adds E_MP2(all) - E_MP2(LNO).
- Anchors (lno_threshold = 0, both localisations): water def2-SVP fc 1: MP2 7.4e-13, CCSD 2.8e-17 Eh from `dusk::mp2`
  / `dusk::cc`; water dimer fc 2: MP2 4.0e-13, CCSD 5.0e-16 Eh.
- Truncation (Pipek-Mezey, def2-SVP, % of the canonical correlation energy; thresholds fixed before the run, printed by
  "slow-local: ..." and not asserted). Water dimer (8 localised orbitals, 38 virtuals):

  | lno_threshold | LNOs per orbital (min-max) | MP2 | CCSD | CCSD + MP2 correction |
  |---|---|---|---|---|
  | 1e-4 | 12.2 (11-13) | 98.051 % | 98.227 % | 100.091 % |
  | 1e-5 | 19.0 (16-22) | 99.757 % | 99.789 % | 100.021 % |
  | 1e-6 | 26.5 (23-33) | 99.977 % | 99.983 % | 100.005 % |
  | 1e-7 | 32.4 (29-37) | 99.9986 % | 100.0001 % | 100.0014 % |
  | 1e-8 | 36.2 (34-38) | 99.9999 % | 100.0002 % | 100.0003 % |

  Water (4 orbitals, 19 virtuals): 1e-4 12.2 LNOs, MP2 98.55 %, CCSD 98.71 %, corrected 100.09 %; 1e-5 17.0, 99.92 %,
  99.93 %, 100.013 %; from 1e-6 on all 19 are kept. The MP2 correction overshoots in both (CCSD loses less than MP2 in
  the same LNO space), at 1e-7 and 1e-8 it makes the dimer worse. Too small to say anything about larger molecules.
- Cost: no occupied domains, so one canonical-sized calculation per occupied orbital, AO integrals nbf^4 in memory
  and transformed once per cluster: slower than `dusk::cc`. All "local" + "slow-local" cases: 16 s on 2 threads.

Stage 2 (done, 2026-12-01 night; options `pair_threshold`, `domain_threshold`, both default 0 = off = stage 1):
- What it does: CIM-LNO cluster construction. Cluster of i = i + the localised orbitals j with |e_ij + e_ji| >=
  `pair_threshold` (pair energies of the full local MP2, `r.pair_energies`); LNOs of i from those pairs only; occupied
  and LNOs semicanonicalised; E_i taken with the first occupied index turned back to i. `domain_threshold` > 0: the
  atoms on which an occupied orbital of the cluster has a Mulliken gross population >= the threshold form the domain;
  the cluster orbitals are fitted in the basis functions of those atoms (least squares in S, Loewdin for the occupied,
  canonical orthogonalisation for the virtual, directions below 1e-6 dropped), Fock blocks from the AO Fock matrix (the
  occupied-virtual block is neglected), integrals from `coulomb_4c` of the sub-basis. The domain criterion first used
  the LNOs too: on butane every atom carried >= 1e-2 of some LNO, the domain never shrank; changed to occupied only
  (before any table below). No PAOs, no distant-pair prescreening: the full local MP2 is still canonical-cost.
- Anchors (asserted): pair_threshold = domain_threshold = 1e-30 (every pair kept, the projection path run with all
  atoms) and lno 0: water MP2 4.5e-15, CCSD 6.6e-15, corrected 5.9e-14 Eh; water dimer MP2 1.7e-14, CCSD 2.0e-14 Eh
  from `dusk::mp2` / `dusk::cc`. The pair energies sum to canonical MP2 (water). Tests "local: cluster construction
  ..." and "slow-local: strong pairs and atomic domains, water dimer".
- Size series (n-alkanes all-trans, idealised geometry `bench/geom/gen_alkanes.py`, def2-SVP, frozen core = n,
  Pipek-Mezey, program `dusk_local` = `bench/bench_local.cpp`; WSL, 2 threads at nice 19, one run each, SCF
  {1e-11, 1e-8, 1e-8, 1e-9, 1e-8}; the three settings were fixed before the run, % of canonical CCSD correlation
  energy, err = corrected - canonical; occ / LNO / bf = average (min-max) per cluster):

  | alkane (nbf) | lno / pair / domain | occ per cluster | LNOs | bf per cluster | CCSD % | +MP2 corr. % | err (mEh) | local (s) | canonical (s) | peak MB local |
  |---|---|---|---|---|---|---|---|---|---|---|
  | C2 (58) | 1e-6 / 0 / 0 | 7.0 (7-7) | 43.6 (42-49) | 58 | 99.978 | 100.008 | -0.03 | 3.1 | 0.8 | 288 |
  | C2 | 1e-6 / 1e-5 / 1e-3 | 7.0 | 43.6 | 58 | 99.978 | 100.008 | -0.03 | 3.2 | 0.8 | 289 |
  | C2 | 1e-5 / 1e-4 / 1e-2 | 7.0 | 32.0 (31-38) | 58 | 99.758 | 100.114 | -0.39 | 1.5 | 0.8 | 262 |
  | C3 (82) | 1e-6 / 0 / 0 | 10.0 | 54.6 (51-62) | 82 | 99.967 | 100.013 | -0.07 | 16.8 | 4.0 | 948 |
  | C3 | 1e-6 / 1e-5 / 1e-3 | 10.0 | 54.6 | 82 | 99.967 | 100.013 | -0.07 | 16.7 | 4.0 | 948 |
  | C3 | 1e-5 / 1e-4 / 1e-2 | 10.0 | 37.2 (35-44) | 82 | 99.675 | 100.148 | -0.73 | 7.7 | 4.0 | 830 |
  | C4 (106) | 1e-6 / 0 / 0 | 13.0 | 62.4 (55-75) | 106 | 99.957 | 100.019 | -0.12 | 55.8 | 14.4 | 2415 |
  | C4 | 1e-6 / 1e-5 / 1e-3 | 13.0 | 62.4 | 106 | 99.957 | 100.019 | -0.12 | 56.1 | 14.4 | 2424 |
  | C4 | 1e-5 / 1e-4 / 1e-2 | 11.6 (10-13) | 39.5 (35-49) | 99.1 (91-106) | 99.543 | 100.196 | -1.27 | 19.7 | 14.4 | 2035 |
  | C5 (130) | 1e-6 / 0 / 0 | 16.0 | 67.1 (57-83) | 130 | 99.947 | 100.025 | -0.20 | 153.3 | 41.7 | 5175 |
  | C5 | 1e-6 / 1e-5 / 1e-3 | 15.0 (13-16) | 66.9 (55-83) | 130 | 99.943 | 100.026 | -0.21 | 145.6 | 41.7 | 5190 |
  | C5 | 1e-5 / 1e-4 / 1e-2 | 12.6 (10-16) | 41.4 (35-53) | 115.0 (105-130) | 99.479 | 100.217 | -1.75 | 42.0 | 41.7 | 4244 |
  | C6 (154) | 1e-5 / 1e-4 / 1e-2 | 13.3 (10-19) | 42.6 (35-56) | 125.9 (105-154) | - | - | - | 76.1 | not run | 7228 |
  | C6 | 1e-6 / 1e-5 / 1e-3 | 16.4 (13-19) | 70.6 (55-91) | 150.8 (139-154) | - | - | - | 298.9 | not run | 8670 (!) |

  Canonical C6 was not run: canonical CCSD needs about 11 GB there (5.45 GB at C5, nbf^4 scaling). C6 at
  1e-6/0/0 was killed at 8.4 GB resident (a full-basis nbf^4 AO tensor per cluster); C6 at 1e-6/1e-5/1e-3 peaked at
  8.7 GB, above the PC's budget (noted, not repeated).
- Plainly: NO speed-up over canonical CCSD at any reachable size. At the loosest setting the local run equals the
  canonical time at C5 (42.0 vs 41.7 s) with -1.75 mEh error; at the settings that keep 99.95 % it is 3.5 to 4 times
  slower. The cluster sizes have not saturated by C6 (occupied 10-19, basis functions 105-154 of 154): butane to
  hexane are too short for the 1e-4 Eh pairs and 1e-2 domains to cut much. Cost per cluster is dominated by the AO
  integrals of the cluster basis and their N^5 transformation (C5 loose: 12.4 + 12.5 of 42 s) and the cluster CCSD.
  The MP2 correction overshoots in every case (100.01 to 100.22 %), more with looser LNOs and longer chains.
- Open: PAO-based prescreening of the full local MP2 (it is canonical MP2 cost and needs the nbf^4 AO tensor),
  domains for the LNO construction, a better domain criterion than Mulliken populations (IAO/Boughton-Pulay), and
  sizes where the clusters saturate (needs stage 4's density fitting to get past ~150 functions).

Stage 3 (done; option `triples`, default off, needs `ccsd`; result `e_triples`, `e_triples_lmo`):
- (T) of each cluster in its semicanonical orbitals with the first occupied index turned to the central localised
  orbital: E_i = 1/3 sum_jk sum_abc (sum_k' V_ik' R_k'jk^abc)(sum_k' V_ik' Y_k'jk^abc), R and Y the two factors of
  the closed-shell (T) summand of `triples()` (Rendell, Lee, Komornicki 1991), V the occupied semicanonical rotation
  (`triples_central` in `src/post/cc_rhf.cpp`; the W construction is now one function shared with `triples()`). For
  an orthogonal V the E_i add up to the canonical (T); the summand's symmetry under (j b)(k c) halves the work (j <= k).
  The same partitioning as the CCSD energy; no claim that it is the partitioning of Kallay's LNO-CCSD(T).
- Anchors (asserted): water (fc 1) 4.3e-19 Eh without domain, 7.9e-16 with the all-atom projection path; water dimer
  (fc 2) 1.6e-17 Eh from `dusk::cc` (T). Tests "local: per-cluster (T) without truncation reproduces canonical (T),
  water" (also refuses triples without ccsd) and "slow-local: per-cluster (T), water dimer". Water dimer with pair 1e-5:
  lno 1e-5 / 1e-6 / 1e-7 -> (T) 95.22 / 99.06 / 99.91 %, CCSD(T) with MP2 correction 99.951 / 99.991 / 100.000 %.
- Alkanes (same set-up as the stage-2 table, flag t; canonical = `dusk::cc` with (T); settings fixed before the run;
  "corr. err" = e_ccsd_corrected + e_triples minus canonical CCSD(T) correlation; (T) not MP2-corrected):

  | alkane | lno / pair / domain | (T) % | (T) err (mEh) | CCSD(T) corr. err (mEh) | local (s) | of it (T) | canonical (s) | of it (T) | peak MB local |
  |---|---|---|---|---|---|---|---|---|---|
  | C2 | 1e-6 / 1e-5 / 1e-3 | 99.29 | 0.059 | 0.033 | 3.7 | 0.8 | 0.9 | 0.07 | 293 |
  | C2 | 1e-5 / 1e-4 / 1e-2 | 94.51 | 0.456 | 0.069 | 1.8 | 0.3 | 0.9 | 0.07 | 263 |
  | C3 | 1e-6 / 1e-5 / 1e-3 | 98.94 | 0.140 | 0.075 | 25.0 | 8.5 | 4.8 | 0.8 | 957 |
  | C3 | 1e-5 / 1e-4 / 1e-2 | 93.36 | 0.874 | 0.143 | 9.5 | 1.9 | 4.8 | 0.8 | 832 |
  | C4 | 1e-6 / 1e-5 / 1e-3 | 98.69 | 0.237 | 0.114 | 98.7 | 43.6 | 19.2 | 4.9 | 2428 |
  | C4 | 1e-5 / 1e-4 / 1e-2 | 92.11 | 1.424 | 0.151 | 26.0 | 6.5 | 19.2 | 4.9 | 2069 |
  | C5 | 1e-6 / 1e-5 / 1e-3 | 98.43 | 0.360 | 0.151 | 277.3 | 134.2 | 62.6 | 21.0 | 5217 |
  | C5 | 1e-5 / 1e-4 / 1e-2 | 91.57 | 1.934 | 0.187 | 56.3 | 15.0 | 62.6 | 21.0 | 4246 |

  Canonical E_(T): C2 -0.008298, C3 -0.013157, C4 -0.018044, C5 -0.022952 Eh. The first run of this table (before
  the j <= k symmetry) had the same energies and (T) times about twice as long (C5: 393 / 70 s total).
- Plainly: the only case faster than canonical is C5 at the loose setting, 56 vs 63 s (1.1x), where the cluster (T)
  recovers only 91.6 % of the (T) energy (-1.9 mEh) and the total is close (0.19 mEh) because that error and the
  overshooting MP2 correction of CCSD cancel. At the tight setting (98.4 % of (T)) it is 4.4 times slower. The (T)
  error grows with chain length at fixed settings; no MP2-like correction exists for it.

Stage 4 (done; `dusk::df_correlation` in `include/dusk/df_corr.hpp`, option `LocalCorrelationOptions::aux_basis`):
- DUSK had no density-fitted correlation path, so the anchor came first: `df_correlation` = RI-MP2, DF-CCSD, DF-(T)
  energies on an exact-integral RHF (B = (pq|Q) J^-1/2 from BITE's `coulomb_3c` / `coulomb_2c`, J^-1/2 by eigh;
  `src/post/df_ints.*`; DF-CCSD feeds the n^4 fitted integrals to the closed-shell solver). Against pyscf 2.15.1
  (`tools/gen_df_refs.py`, DUSK's own `def2-svp-rifit.gbs` read by pyscf's Gaussian94 parser, output
  `tests/ref/df_corr_pyscf.txt`), DUSK minus pyscf: water (fc 1, 76 aux) DF-MP2 -2.4e-11, DF-CCSD 4.2e-12, DF-(T)
  -2.0e-12 Eh; water dimer (fc 2, 152 aux) 5.8e-12, -5.7e-12, 6.0e-13 Eh. Fitting error (DF minus exact MP2): water
  8.4e-5, dimer 1.5e-4 Eh. The reference script was run three times: pyscf's SCF (1e-13) and then its dimer DF-CCSD
  (50 cycles) did not converge, the settings were loosened (SCF 1e-12 / 1e-8, 200 cycles); the water values of the
  second and third run differ from the first by 2e-11 (SCF tolerance), the stored ones are the third run's.
- Local with fitting: the full-molecule (ia|jb) and every cluster fitted; with a domain the cluster uses the auxiliary
  shells on its domain atoms with their own metric (local fitting domain). The full-molecule MP2 is now the canonical
  MP2 turned to the localised orbitals (= the converged local MP2 of stages 1-3, without iterations or DIIS memory).
- Anchors (asserted): zero thresholds with and without the all-atom projection path minus `df_correlation`: water
  MP2 3.8e-15, CCSD 6.0e-15, (T) 7.7e-16; water dimer 1.4e-14, 1.9e-14, 3.0e-15 Eh. Tests "local: density-fitted MP2 /
  CCSD / (T) match pyscf and the local ones reproduce them, water" and "slow-local: density-fitted correlation, water
  dimer". The exact-integral anchors of stages 1-3 still pass (full local MP2 now 3e-15 from canonical).
- Size series with fitting (def2-svp-rifit, otherwise as the stage-2 table, flags `td`; settings fixed before the run;
  errors against canonical DF-CCSD(T) from `df_correlation`; the tight setting was stopped for C7-C10 by a watcher
  because a run would take more than 10 minutes - C6 already took 490 s):

  | alkane (nbf) | lno / pair / domain | occ | LNOs | bf | CCSD+MP2corr err (mEh) | (T) % | CCSD(T) err (mEh) | local (s) | s per cluster | canonical DF (s) | peak MB |
  |---|---|---|---|---|---|---|---|---|---|---|---|
  | C2 (58) | 1e-5 / 1e-4 / 1e-2 | 7.0 | 32.0 | 58 | -0.38 | 94.49 | 0.08 | 1.1 | 0.2 | 0.5 | 125 |
  | C2 | 1e-6 / 1e-5 / 1e-3 | 7.0 | 43.6 | 58 | -0.03 | 99.29 | 0.03 | 3.1 | 0.4 | 0.5 | 233 |
  | C3 (82) | 1e-5 / 1e-4 / 1e-2 | 10.0 | 37.2 | 82 | -0.72 | 93.34 | 0.16 | 6.1 | 0.6 | 3.2 | 292 |
  | C3 | 1e-6 / 1e-5 / 1e-3 | 10.0 | 54.6 | 82 | -0.06 | 98.93 | 0.08 | 21.5 | 2.1 | 3.2 | 660 |
  | C4 (106) | 1e-5 / 1e-4 / 1e-2 | 11.6 | 39.5 | 99.1 | -1.26 | 92.09 | 0.17 | 16.6 | 1.3 | 14.5 | 580 |
  | C4 | 1e-6 / 1e-5 / 1e-3 | 13.0 | 62.4 | 106.0 | -0.12 | 98.68 | 0.12 | 82.8 | 6.4 | 14.5 | 1501 |
  | C5 (130) | 1e-5 / 1e-4 / 1e-2 | 12.6 | 41.4 | 115.0 | -1.73 | 91.56 | 0.21 | 33.7 | 2.1 | 49.1 | 1000 |
  | C5 | 1e-6 / 1e-5 / 1e-3 | 15.0 | 67.1 | 130.0 | -0.20 | 98.46 | 0.15 | 231.3 | 14.5 | 49.1 | 2517 |
  | C6 (154) | 1e-5 / 1e-4 / 1e-2 | 13.3 | 42.6 | 125.9 | - | - | - | 54.8 | 2.9 | not run | 1552 |
  | C6 | 1e-6 / 1e-5 / 1e-3 | 16.4 | 70.6 | 150.8 | - | - | - | 489.5 | 25.8 | not run | 3965 |
  | C7 (178) | 1e-5 / 1e-4 / 1e-2 | 13.8 | 43.6 | 133.8 | - | - | - | 76.7 | 3.5 | - | 1958 |
  | C8 (202) | 1e-5 / 1e-4 / 1e-2 | 14.2 | 44.4 | 139.8 | - | - | - | 97.4 | 3.9 | - | 2399 |
  | C9 (226) | 1e-5 / 1e-4 / 1e-2 | 14.5 | 44.9 | 144.6 | - | - | - | 120.0 | 4.3 | - | 2968 |
  | C10 (250) | 1e-5 / 1e-4 / 1e-2 | 14.7 | 45.4 | 148.4 | - | - | - | 141.2 | 4.6 | - | 3628 |

  Canonical DF-CCSD(T) (s / peak MB): C2 0.5 / 227, C3 3.2 / 843, C4 14.5 / 2268, C5 49.1 / 5064; C6 would need about
  9 GB (n^4 fitted integrals plus the solver's blocks) and was not run. Occ / LNO / bf are averages per cluster
  (min-max in the raw output: occupied 10-19 from C6 on, LNOs 35-57, basis functions 105-200).
- Plainly: with fitting the loose setting is faster than canonical from C5 on (33.7 vs 49.1 s, 1.5x, CCSD(T) error
  0.21 mEh of which (T) alone is -1.9 mEh). From C6 to C10 the local time grows linearly, about 21-22 s per CH2, and
  the cost per cluster flattens (2.9 -> 4.6 s; still rising because the domains grow to 200 functions). Canonical
  DF-CCSD(T) at C10 was not measured; extrapolated with its C4-C5 growth it would be in the thousands of seconds, so
  the cross-over is real at the loose setting, but only there. The tight setting (98.5 % of (T)) stays 4-5 times slower
  than canonical up to C5 and has no measured cross-over. Accuracy beyond C5 is NOT verified (no canonical reference).
  No default thresholds are proposed from this: the (T) recovery of the loose setting is too low.
- Where the time goes (C10 loose, 141 s): cluster (T) 70 s, cluster CCSD about 60 s, fitted integrals 9 s, the
  full-molecule MP2 0.6 s.
- Open: distant pairs still enter the full-molecule MP2 (O(N^5), cheap at these sizes), the LNO
  density per orbital is O(o v^3); `df_b_tensor` recomputes the 3c integrals per cluster; DF-CCSD with B directly (no
  n^4); a local-fitting test with domains that actually exclude atoms has no anchor other than the trend.

Stage 5 (done 2026-12-01, commits c19e810 (a), 2710c7b (b), d1b7914 (c); every new option defaults to off, existing
behaviour and tests unchanged; all numbers below are DUSK local minus the named reference, def2-SVP):

(a) Unrelaxed densities, closed shell (`LocalCorrelationOptions::density`; results `D_mp2`, `D_ccsd`, AO spin
densities with the HF part):
- Partition (decision): the density is dL/df of each cluster's Lagrangian L = E + lam . Omega (CCSD: the tape of
  `cc_rhf.cpp`; MP2: lam = 2t - t^T, explicit formulae in `mp2_central_density`), with the FIRST OCCUPIED INDEX OF
  lam (and of t1 in the 2 f_ia t_ia term of E) projected on the cluster's central localised orbital: lam_k... ->
  c_k sum_k' c_k' lam_k'.... L is linear in lam, so the shares add up to the canonical density when nothing is
  truncated. Each share's correlation part is traceless for any lam (Omega depends on f only through commutators, E
  only through f_ov), so the electron count is exact also with truncation. Shares are taken to AO through the
  cluster's semicanonical orbitals (domain basis embedded into the full one) and added to the HF density. This is
  NOT the plan's "occupied rows turned back" (which has no partition of the vv block); not compared with any published
  LNO density scheme.
- Anchors (asserted, tolerances fixed before the run: element 1e-9, dipole 1e-8 au, electrons 1e-10): water (fc 1)
  largest AO element MP2 1.1e-16 / CCSD 3.9e-16 against `dusk::mp2` (unrelaxed) / `dusk::cc` (CCSD density), with the
  all-atom domain path 3.8e-15 / 1.1e-14; dipole 4.4e-16 / 5.6e-16 au (domain path 9e-15 / 4.4e-14); water dimer (fc
  2) 4.4e-16 / 6.7e-16, domain path 1.4e-14 / 4.8e-14. Electron count within 7.5e-14 in every run, truncated included.
- Truncation (printed): water lno 1e-4 / 1e-5: dipole z error MP2 -7.4e-4 / -6.4e-5 au, CCSD -8.9e-3 / -2.0e-4 au.
  Water dimer (canonical CCSD dipole (1.0849, 0.0296, 0) au):

  | lno / pair / domain | MP2 max element | MP2 dipole err (au) | CCSD max element | CCSD dipole err (au) | CCSD error in MOs oo / ov / vv |
  |---|---|---|---|---|---|
  | 1e-6 / 0 / 0 | 8.6e-6 | 7.8e-6 | 9.1e-4 | 1.1e-3 | 2.3e-5 / 7.5e-4 / 1.5e-5 |
  | 1e-6 / 1e-5 / 1e-3 | 8.6e-6 | 7.8e-6 | 9.1e-4 | 1.1e-3 | same |
  | 1e-5 / 1e-4 / 1e-2 | 3.4e-4 | 1.9e-4 | 1.8e-3 | 6.8e-4 | 1.8e-4 / 1.7e-3 / 1.1e-4 |

  Plainly: the CCSD occupied-virtual block (t1 and Lambda1 terms) converges far more slowly with the LNO threshold than
  the oo / vv blocks: the LNOs come from the MP2 pair density, which knows nothing about singles. The CCSD dipole is off
  by 1e-3 au at lno 1e-6, worse than the MP2 one; the dipole error is not monotonic in the threshold (1e-5 is closer
  than 1e-6 on the dimer, by cancellation). Not done: a (T) density, densities with `aux_basis` (refused: no canonical
  fitted density to anchor it), open-shell densities (refused).
- Bug or truncation? (2026-12-02, branch `issue-10-local-cc-main`; water dimer def2-SVP, fc 2, Pipek-Mezey, no pair
  / domain truncation; errors = local minus canonical `dusk::mp2` / `dusk::cc`; "ov" etc. = largest alpha-density
  error in canonical MOs). Decision: INHERENT TRUNCATION ERROR, not a bug. Evidence:

  | lno | LNOs | E MP2 err (Eh) | E CCSD err (Eh) | MP2 dipole err (au) | CCSD dipole err (au) | CCSD oo / ov / vv |
  |---|---|---|---|---|---|---|
  | 1e-4 | 12.25 | 7.9e-3 | 7.5e-3 | 4.8e-4 | 4.1e-3 | 4.3e-4 / 3.9e-3 / 2.4e-4 |
  | 1e-5 | 19.0 | 9.8e-4 | 8.9e-4 | 4.7e-5 | 1.5e-3 | 8.7e-5 / 1.7e-3 / 5.7e-5 |
  | 1e-6 | 26.5 | 9.3e-5 | 7.2e-5 | 7.8e-6 | 1.1e-3 | 2.3e-5 / 7.5e-4 / 1.5e-5 |
  | 1e-7 | 32.4 | 5.5e-6 | -5.2e-7 | 7.8e-7 | 1.6e-4 | 4.4e-6 / 2.9e-4 / 5.9e-6 |
  | 1e-8 | 36.25 | 4.3e-7 | -6.6e-7 | 2.5e-7 | 2.0e-5 | 1.1e-6 / 2.9e-5 / 8.0e-7 |

  (1) The error is exactly zero without truncation (6.7e-16) and falls monotonically to zero with the threshold; the
  oo / vv blocks of the CCSD density track the MP2 ones. (2) The unrelaxed MP2 density has no ov block at all, so "MP2
  7.8e-6 au" is no like-for-like comparison: the ov block is what only CCSD has. (3) Split of the ov error at lno 1e-6
  by Lagrangian term (each term's local sum minus its own untruncated sum; the partition is linear, so the terms add):
  t1 term of E 4.2e-4 (dipole 4.1e-4), Lambda1 terms 3.4e-4 (7.0e-4), Lambda2 terms 7.3e-6 (4.5e-5): the singles,
  not the doubles, and no term is doubly counted (each sums to its canonical value untruncated). (4) Adding the exact
  canonical CCSD t1 direction of orbital i to its LNOs leaves the ov error at 3.9e-4 (dipole 9.8e-4): it is not the span
  of t1_i but its value - t1_i in the cluster depends on the singles of the other orbitals and on pairs kl without i
  (hole term of the T1 equation, singles-singles coupling), which the LNOs of i describe poorly. The energy needs only
  the pairs ij, hence its fast convergence.
  Remedies tried (dipole error at lno 1e-6 unless stated; the reference is 1.13e-3 au):
  (a) LNOs of i plus the second-order singles direction of i: 9.3e-4, but worse at 1e-5 (2.0e-3) and 1e-7 (2.1e-4); not
  kept. (b) Plus the singles directions of all cluster orbitals: 2.3e-4 at 33.75 LNOs, no better than plain lno 1e-7 at
  the same size (32.4 LNOs, 1.6e-4); not kept. (c) Second-order singles correction (t1(2) whole molecule minus
  cluster, factor 2): 1.08e-3; not kept. (d) Kept, opt-in (`LocalCorrelationOptions::density_singles_correction` ->
  `D_ccsd_corrected`): the same with model singles that include the linear singles coupling (T1 equation with T2 =
  MP2, terms linear in T1; `model_singles` in `src/post/local_corr.cpp`), factor 2 (t1 + Lambda1 at second order;
  factor 1 gave 7.0e-4). Results (dipole / ov, D_ccsd -> D_ccsd_corrected): dimer lno 1e-6 1.13e-3 -> 2.8e-4 / 7.5e-4 ->
  1.4e-4 (same with pair 1e-5 and domain 1e-3); 1e-7 1.55e-4 -> 4.2e-5 / 2.9e-4 -> 5.1e-5; but dimer 1e-5 / 1e-4 /
  1e-2 6.8e-4 -> 9.5e-4 (ov 1.7e-3 -> 7.5e-4) and water (fc 1) lno 1e-5 2.0e-4 -> 1.2e-3 (max AO element 5.6e-4 ->
  1.8e-3), water lno 1e-4 8.9e-3 -> 4.6e-3. So: 4 times better at the tight settings, worse at some loose ones;
  experimental, off by default, `D_ccsd` unchanged. Untruncated it equals the canonical density (7.5e-15 water, 2.5e-14
  dimer). The truncation error even with it stays 35-55 times the MP2 dipole error at the same threshold. Pinned in
  "slow-local: unrelaxed local densities, water dimer": D_ccsd dipole < 1.25e-3 (lno 1e-6) and < 1.7e-4 (1e-7),
  D_ccsd_corrected < 3.0e-4 and < 4.6e-5 (measured 1.13e-3, 1.55e-4, 2.76e-4, 4.19e-5). The practical advice for
  densities stays: a tighter lno_threshold (1e-7 or below) than for energies.

(b) Open shell (`LocalCorrelationOptions::open_shell`, `LocalizeOptions::spin`; results `lmo_spin`, `orbitals_beta`):
- Decision: opt-in flags instead of accepting UHF automatically, because the existing test "local: unsupported
  references are refused" asserts that a UHF reference throws; with the flags it still does.
- Alpha and beta occupied localised separately; spin-orbital pair energies e_IJ = 1/4 sum <IJ||AB> t (pair_threshold
  compares |e_IJ + e_JI| of spin-orbital pairs); D(I) = 1/2 sum_J sum_C T_IJAC T_IJBC split into its alpha and beta
  blocks, each diagonalised: LNOs of both spins; cluster = strong spin orbitals of both spins + LNOs, semicanonical per
  spin; cluster CCSD = the spin-orbital equations of `cc.cpp` made callable (`ccdetail::ccsd_spin_orbital_amplitudes`,
  cc.cpp's constant loading / amplitude loop / (T) triple block factored out and shared with `cc()`); E_I with the
  first occupied index turned back; (T) partitioned by a spin-orbital `triples_central` (1/36 sum_jk sum_abc of the
  rotated C and (C+V)/d). Not the spin-blocked UHF equations of issue #12 (b): every cluster builds all of its
  antisymmetrised integrals, (2n)^4 memory.
- Anchors (asserted, 1e-9 Eh; canonical = `dusk::mp2` / `dusk::cc` on the same UHF, one frozen core orbital per
  spin): OH Pipek-Mezey MP2 8.3e-17, CCSD -2.8e-17, (T) -1.5e-17 Eh; pair energies sum to UMP2; CH3 Pipek-Mezey
  -5.6e-17 / -5.6e-17 / -1.4e-17, CH3 Foster-Boys -1.4e-16 / -1.4e-16 / -2.2e-17 Eh. Per-spin localisation leaves each
  spin density unchanged (OH, 2.2e-16).
- Truncation (printed, CH3, 7 clusters, 49 virtual spin orbitals; canonical CCSD -0.1483916312, (T) -0.0026290358 Eh;
  "corr." = with the MP2 correction):

  | lno | LNOs per cluster | MP2 err | CCSD err | CCSD corr. err | (T) err | CCSD(T) corr. err (Eh) |
  |---|---|---|---|---|---|---|
  | 1e-4 | 16.1 | 1.6e-2 | 1.4e-2 | -2.1e-3 | 2.0e-3 | -8.0e-5 |
  | 1e-5 | 28.9 | 2.1e-3 | 1.7e-3 | -4.0e-4 | 7.0e-4 | 3.1e-4 |
  | 1e-6 | 44.7 | 7.0e-5 | 1.1e-5 | -5.9e-5 | 6.5e-5 | 6.7e-6 |
  | 1e-7 | 48.6 | 4.8e-7 | -1.5e-6 | -1.9e-6 | 4.3e-6 | 2.3e-6 |

  OH lno 1e-5 (23 of 29): MP2 7.6e-4, CCSD corr. -4.3e-5, (T) 3.1e-4, CCSD(T) corr. 2.7e-4 Eh. The spin-orbital LNO
  occupations are smaller than the closed-shell spin-summed ones, so the same lno_threshold keeps fewer LNOs (thresholds
  of the two paths are not comparable). pair 1e-5 drops no pair on CH3: no truncated-pair case was measured.
- Fixed 2026-12-02 (branch `issue-10-local-cc-main`): Foster-Boys on the OH alpha orbitals threw "did not converge"
  (conv 1e-12; F rose by 1.9e-11 per sweep, gain_max 6e-12, for 2000 sweeps). Cause, measured with the whole orbital
  Hessian (formulae at the top of `src/post/localize.cpp`): the Jacobi sweeps had stalled at a SADDLE POINT, F =
  1.9475124542, Hessian eigenvalues -7.5 ... -2.1 and one +8.5e-5 (the three lone-pair-like orbitals turning about
  the bond axis, nearly a symmetry because UHF splits the two pi orbitals only slightly). Its unstable direction mixes
  three pairs, so no single 2x2 rotation sees it and the sweeps creep away at a rate of about 1e-4 per sweep. Not a
  rounding or angle problem (every pair had A < 0, a well-defined angle). Fix: when the pair gains stop halving near a
  stationary point, and always before declaring convergence, a second-order step on the whole Hessian (Newton in the
  negative-curvature directions with backtracking; line search along the top eigenvector if an eigenvalue is >= 0;
  gains at rounding level along exactly flat directions are not taken). Convergence now means: no pair rotation and no
  such step raises F by more than conv max(1, F). OH alpha: 33 sweeps, F 1.9475172899 (+4.8e-6 over the saddle), all
  Hessian eigenvalues negative at the end (largest -8.9e-5): a maximum. Against pyscf 2.15.1
  (`tools/gen_local_uhf_refs.py`, "+stability" lines, the same from the canonical and the atomic start; pyscf's
  optimiser alone stops at F 0.1155 from the canonical start): DUSK minus pyscf Boys alpha -1.4e-9, beta 1.9e-9, spread
  sums -1.2e-9 / 1.2e-9 bohr^2; Pipek-Mezey alpha 1.7e-10, beta -6.6e-11. Closed shell unchanged: water, water dimer and
  ethane give the same F (10 digits) and sweep counts as before; the dimer PM spread sum moved by 3.8e-9 (a nearly flat
  PM direction; F unchanged). Fast test "local: per-spin Foster-Boys and Pipek-Mezey of OH match pyscf" (0.01 s).
  Cost: the Hessian is (n(n-1)/2)^2 and is diagonalised at least once per call; negligible here, it would dominate from
  about 100 active orbitals (not measured).
- Refused (tests): UHF without open_shell, open_shell with domain_threshold > 0 or density, `spin` 0/1 on an RHF,
  `spin` 2. Domains for open shell are not implemented.

(c) Density fitting for open shell:
- Anchor first: `DFCorrelationOptions::open_shell` (default off): fitted UMP2, and DF-UCCSD / DF-(T) with the
  spin-orbital solver fed with fitted <pq||rs> (`src/post/spin_ints.hpp`). Against pyscf 2.15.1 `dfump2.DFUMP2`,
  `dfuccsd.UCCSD` + `ccsd_t` with DUSK's def2-svp-rifit file (`tools/gen_df_uhf_refs.py` -> `tests/ref/df_uhf_pyscf.txt`,
  one run; its exact UHF values equal DUSK's existing canonical ones to the printed digits): OH (62 aux) DF-UMP2
  -4.8e-12, DF-UCCSD 3.9e-12, DF-(T) 9.3e-14 Eh; CH3 (90 aux) 5.2e-11, -6.9e-12, 1.3e-12 Eh. Fitting error (DF minus
  exact UMP2): OH 7.8e-5, CH3 8.1e-5 Eh.
- Local with `aux_basis` and open_shell: all integrals fitted with the whole auxiliary basis (no local fitting domains:
  no domains in the open-shell path). Zero thresholds minus `df_correlation`: OH MP2 -5.6e-17, CCSD -1.4e-16, (T)
  -5.5e-17 Eh; CH3 2.5e-16, -8.3e-17, -1.3e-16 Eh. Truncated (printed): lno 1e-5 gives the same errors as the exact path
  within 3e-5 Eh (CH3 CCSD(T) corr. 3.2e-4 Eh).

Tests: fast "local: unrelaxed local MP2 and CCSD densities without truncation equal the canonical ones, water",
"local: open-shell local MP2 / CCSD / (T) without truncation reproduce canonical UHF, OH", "local: density-fitted
open-shell correlation matches pyscf and the local one reproduces it, OH" (together 2.07-2.11 s wall, three repeats,
each including process start and SCF); slow "slow-local: unrelaxed local densities, water dimer" (21 s, single run),
"slow-local: open-shell truncation, CH3" (18 s, single run), "slow-local: density-fitted open-shell correlation, CH3".
Not verified: anything larger than the water dimer (densities) or CH3 (open shell); open shell with truncated pairs;
timings of the open-shell path against canonical (not measured: no claim of speed); ROHF references (refused).
No BITE request came up.

The plan as written after stage 1 (kept for reference; its numbering differs: its 2 = stage 2, 3 = stage 4, 5 =
stage 3, 6 = stage 5 above; its 4 was not needed):
2. Cluster construction (occupied domains, pair prescreening): per orbital i the strong pairs j (MP2 pair energies
   from a cheap estimate, then the LMP2 ones), cluster occupied set = i + strong partners, occupied LNOs; LMP2
   amplitudes for the prescreening computed in a domain of projected atomic orbitals (PAOs, from S and the occupied
   density) instead of all canonical virtuals. Anchor: all thresholds 0 and domains = whole molecule give stage 1's
   numbers (= canonical) to 1e-10; then error vs threshold on a chain (water hexamer, alkanes C4-C8). BITE main
   suffices (overlap, `coulomb_4c` / shell quartets).
3. Integrals: replace the nbf^4 AO tensor by density fitting (3-index (ia|P) per cluster, local fitting domains).
   Needs a canonical DF-MP2/DF-CCSD in DUSK first as the anchor (local with all aux functions and domains = whole
   molecule equals it to 1e-10; DF error itself against pyscf DF-MP2/DF-CCSD with the same aux basis to 1e-9).
   BITE main has the 2- and 3-centre Coulomb integrals DUSK's RI-JK already uses; no request needed.
4. PNO-CCSD residuals: not needed on the CIM route (each cluster calls the closed-shell solver). Only if a DLPNO
   variant is wanted later: pair-specific virtual spaces, PNO overlap matrices in the residual; anchor = canonical
   CCSD at zero thresholds, as here.
5. (T): per-cluster (T) in the semicanonical cluster orbitals with the triples energy partitioned to the central
   orbital (needs W/V or the triples amplitudes rotated to the localised basis for one index); anchor: zero
   thresholds = canonical (T) from `dusk::cc` to 1e-9. BITE main suffices.
6. Open shell: UHF-based (localise alpha and beta separately), clusters through a spin-unrestricted CCSD callable on
   any orbital set (cc.cpp or the spin-blocked UHF code); anchor: zero thresholds = canonical UCCSD. Densities (what
   NoSpherA2 ultimately uses) are a further step: per-cluster Lambda and density assembled by central orbital; anchor
   again the canonical density at zero thresholds.

## What is verified (numbers are differences DUSK minus reference)

- Against pyscf and ORCA (53 cases, `docs/crosscheck.md`, asserted by the test "reference: pyscf and ORCA ..."):
  HF with exact integrals and RI-JK, RHF/UHF/ROHF, ECP, field and point charges within 2e-11 Eh of pyscf and
  5e-10 Eh of ORCA (AgH 5e-9); DFT (LDA to wB97X, exact and RI) within 5e-7 Eh of pyscf and 5e-6 Eh of ORCA;
  also the energy components, dipoles, HOMO/LUMO energies and <S^2> against pyscf. r2SCAN agrees with pyscf to
  7e-8 Eh, which answers the r2SCAN question in the occ line below: occ's grid, not DUSK's. NOT verified: SCAN
  (item 10 of the open work).
- VV10 (2026-12-01, `docs/user-guide.md` section 4, tests "dft: VV10 ..." and "slow-dft: VV10 ..."): water totals
  of VV10, LC-VV10, wB97X-V, wB97M-V, B97M-V within 2.3e-8 Eh of pyscf (B97M-V 4e-9 on pyscf's (200, 1454)
  grid), Ar2/def2-TZVP interaction energies within 1.1e-7 Eh (3e-8 on that grid). Laplacian meta-GGAs: E_xc of
  the HF density against libxc on pyscf's grid, BR89 2e-8 Eh, r2SCAN-L 2.6e-6 and SCAN-L 1.2e-5 (grids of both
  sides); NOT verified: their SCF energies against another program (pyscf refuses them), open-shell cases.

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

Newest numbers (2026-12-02, cluster, `docs/performance.md` first section): sucrose def2-SVP RI at 23 threads HF 5.8 s,
PBE 6.1 s, B3LYP 10.4 s, r2SCAN 13.2 s, wB97X 16.1 s; RI is 6.2x direct and 1.7x stored for HF; thread scaling to 46
HF 7.7x, PBE 11.2x (not the same sitting as the 2026-11-28 numbers above, so not a comparison).
Converged runs: `bench/results/2026-12-01_cluster_bite-78931c4/bench_loop.py` with its job script.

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
   per-block bound, which needs a shell-pair envelope max|chi_mu chi_nu|. BITE has `ao_shell_radii` (per-shell
   radius for a threshold, with derivative order), from which
   a pair envelope per block can be formed; the BITE session counts the request as delivered (2026-12-14).
   The Becke partition is still O(N_atom^2) per point; the AO cache budget is a fixed `memory_mb / 4`.
2. **RI-K**: dgemm/dsyrk are 69 % of density-fitted HF on sucrose (`src/integrals/ri_jk.cpp`). BITE has two
   requests in its `docs/optimization-backlog.md` (a half-transform over shell pairs; a Q range for the tensor).
   The second-order solver's response builds use occupied-orbital factors (`JKBuilder::build_response`, #29).
   Both requests were delivered in BITE 808ff6a (2026-11-29). `half_transform_pairs` in the direct path was
   about 6 times slower than the present code and is not used (`docs/performance-cluster.md`, section 4, local
   branch `rik-pairs`); Lukas asked BITE on 2026-11-29 to delete that function, so the branch is dead. The Q
   range saves memory only. The 69 % of the in-core path are untouched by either.
3. **Thread scaling**: nothing gains beyond 8 threads; `ri_j` gains 1.4x from 1 to 8, Fock diagonalisation does
   not scale. Per-section, per-thread-count data: group c in `bench/results/2026-11-26_overnight.csv`.
4. **Small-molecule HF** is slower than occ (fixed costs: guess, B-tensor set-up, diagonalisation).
5. **XCW**: the P1 energy jitters by about +-2e-8 Eh within a run (source, 2026-12-18: NoSpherA2's single-precision
   XCW grid, `-cpu_itensor_fp32` on by default; DUSK's Fock build is bit-identical, CHANGES.md 2026-12-18),
   which costs iterations at tight convergence; the 115-vs-104 build gap is mostly that. NoSpherA2 settings
   without a DUSK equivalent: damp, shift, diis_damping, diis_shift, slow/fast_conv, check_hessian,
   hessian_df_basis, GPU Fock. The GPU build of the branch was never compiled.
6. **Robustness**: two centres 0.05 A apart (forced linear dependence) do not converge in 100 iterations;
   UHF has no instability following (stretched water lands on a saddle, lowest Hessian eigenvalue -0.61).
7. **Review leftovers** (`docs/review-round2.md`, section "left"): exceptions inside OpenMP regions terminate the
   process (done: `src/core/omp_exceptions.hpp`); per-thread RI-K buffers are not counted against `memory_mb`; the SAD density cache is keyed by Z
   only (done: keyed by Z, shells and ECP, `src/guess/sad.cpp` 203-207); `set_basis_directory` races with `load_basis` (done: `basis_dir_mutex`, `src/core/molecule.cpp` 74-89); under the second-order solver `level_shift`, `damping`
   and the DIIS options are ignored silently; `electric_field`/`point_charges` created before `set_ecp` use Z
   instead of the effective charge.
8. **Not implemented**, with what BITE already offers for it: nuclear gradients of ROHF, of a run with a
   perturbation other than a field or point charges, of a linearly dependent orbital or auxiliary basis, and of density-fitted exchange whose tensor
   is not in core (the exact four-index and the density-fitted RI-J / RI-K gradients exist: `SCF::gradient`,
   `dusk_nuclear_gradient`, `src/scf/gradient.cpp`, `XC::gradient`, user guide section 12; BITE calls
   `coulomb_4c_gradient`, `coulomb_3c_gradient`, `coulomb_2c_gradient`, `DerivEngine::coulomb` for (mu nu|P),
   `coulomb_2c_deriv`), gradients of laplacian functionals and of a run with `set_jk_builder` (both throw; VV10 gradients exist
   since 2026-12-18, `XC::Impl::nl_gradient`),
   (second derivatives: analytic Hessians exist since 2026-12-19 for RHF/RKS/UHF/UKS with exact or RI-JK integrals, also range-separated hybrids and (V9) meta-GGAs of tau; not for laplacian meta-GGAs, VV10, X2C, PCM, COSX), analytic X2C gradients (the sfX2C-1e energy exists since 2026-12-18, its gradient with a finite-difference X2C term since 2026-12-19: docs/x2c.md; BITE has no `pnucp` derivative), semi-numerical exchange/COSX (`contract_point_potential`),
   double hybrids (energy only: no gradient, Hessian or response; they are detected and refused), Fortran bindings (`nl_grid_level` is in the C API options).
   Stale parts of this item, corrected 2026-12-19 (Y4): gradients with fields and point charges, C-PCM, COSX without the overlap fit and
   X2C (finite-difference term) exist; COSX exchange exists (opt-in `jk = COSX`); the shared-library build (`DUSK_SHARED`, python ctypes
   example) and install rules with `find_package(dusk)` exist (docs/building.md); the current list is the table "What is supported" in
   docs/user-guide.md, section 3.
9. **Formerly not verified** (issue #17, checked 2026-12-01 in `tests/test_unverified.cpp` and
   `tests/test_convergence.cpp`, references in `tests/ref/pyscf_unverified.json` from pyscf 2.15.1):
   - def2-TZVP with ECP: HI, AgH, AuH RHF within 4e-12 Eh of pyscf (its own copy of the ECP), HI PBE 3e-8.
   - Lanthanides (def2-SVP): Yb RHF, Gd3+ octet UHF, LuF RHF within 1.2e-11 Eh, Yb PBE 1.4e-7. pyscf has no
     def2 ECP for La-Lu, so it got DUSK's ECP data: the integrals and the SCF are checked, the data are not.
   - Molden `[Pseudo]`: written as "symbol index Z-ncore", which is what the Molden2AIM documentation gives.
     Not read back by Molden or any other program.
   - I2 PBE: DUSK at grid level 5 is 2e-8 Eh from pyscf (300, 1454); occ is 3.8e-5 from both. occ's number is
     the one that is off (probably its grid; occ was not rerun).
   - Unrestricted and density-fitted scans with the second-order warm start: within 4e-13 Eh of cold DIIS runs.
   - Meta-GGA response: TPSS, SCAN, M06-L, TPSSh, r2SCAN, restricted and unrestricted, 1e-8 or better against
     finite differences.
   - 150 atoms (50 water molecules, STO-3G): RHF 1.5e-10 Eh from pyscf. PBE RI-J against pyscf (99, 590):
     -2.6e-5 / -4.1e-5 / -5.9e-6 Eh at grid levels 3 / 4 / 5, i.e. up to 2.7e-7 Eh per atom of grid error.
     Nothing larger and no basis larger than STO-3G at this size was run.
   - ECP timings: one iodine centre in up to 49 water molecules (1207 functions): 1.0 s for the ECP matrix
     against 0.39 s for S + T + V, 0.35 % of the elements above 1e-12. Many ECP centres were not timed.
10. **SCAN on the grid** (found 2026-11-29, `docs/crosscheck.md`): water/def2-SVP SCAN is -76.3273727 in DUSK
   (grid levels 4 and 5 agree to 7e-7 Eh), -76.3273498 in pyscf on its two largest grids, -76.3273610 in ORCA
   on a fine grid: 2.3e-5 Eh apart, no reference. A radial grid denser than level 5 would tell whether DUSK's
   value is the unconverged one; the test reports the case and does not assert it. r2SCAN is fine.
11. **Found by the tests of 2026-11-29, left as they are** (from the reports of the agents that wrote the tests;
   the numbers were not re-measured): `la::eigh` of a matrix with NaN returns NaN
   eigenvalues without an error (now throws, `src/core/linalg.cpp` 55); single-precision storage of the RI tensor is
   switched on only by the environment variable `DUSK_RI_SINGLE`, not by an option (now also `Options::ri_single_precision`, `options.hpp` 170; 1.4e-6 Eh on water PBE);
   `JKBuilder::build_occ`'s base version (`src/integrals/jk.hpp` 28-31), `scf.cpp` 296 and
   `Soscf::last_gradient` are never called; TiO triplet from a core guess with ADIIS off and no rescue converges
   to -923.0223 Eh, 0.07 Eh above the ground state (-923.0940). Measured: N2 at 2.2 A, UHF with
   `stability_check`, ends after its two follows on a third saddle on Windows (lowest eigenvalue -0.42) and in a
   minimum on Linux (+0.013); the test "solver: stability analysis follows a saddle point at most twice ..." pins
   only the two follows and the lower energy. Whether the two platforms end at the same energy was not compared.
   **Measured 2026-12-01 on Linux (issue #20; table in `docs/conventions.md`, `stability_check`):** the TiO value is a
   saddle point (lowest eigenvalue -0.083), `stability_check` follows it to the ground state, which is pyscf's
   (-923.0939506922, difference below 1e-10 Eh); nothing changed in the solver. N2: a saddle and a minimum cannot have
   the same energy, and they do not: the Linux build of 2026-12-01 (BITE e74ca0e) itself ends on the third saddle
   (-108.4645005764, eigenvalue -0.493) and reaches the +0.013 minimum (-108.5453106422, a pyscf minimum too) only in a
   second `run()`, 0.0808 Eh lower; pyscf's lowest UHF solution is another 0.1191 Eh down (-108.6643743014) and DUSK
   reaches it with `second_order = Auto`. Open: the Windows energy was not measured (no Windows toolchain on that PC; the
   test prints it); whether the -0.42 seen there is the same saddle as Linux's -0.493 (the Davidson stops early on a
   saddle, the value is an upper bound) is not known. Owner's call, not changed: the limit of two follows per run.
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
- libxc's HSE functionals (`gga_x_wpbeh`) are discontinuous at reduced gradient s = 1 (`s_scaling_2`): HSE06
  energies carry ~1e-8 Eh noise along a geometry scan in DUSK and in pyscf alike (details in NEXT above).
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

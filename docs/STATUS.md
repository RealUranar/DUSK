# molscf / DUSK status (resume point for the coordinating session)

## STATE 2026-11-27 ~21:00 (Johannes' run: "implement the interface in NoSpherA2_DUSK, then improve DUSK or BITE, push,
## keep track, add tests, work until 50 % of the weekly token limit")

DUSK branch `nosphera2-solver` (pushed to origin), newest first in `docs\CHANGES.md` (every change, its numbers and test).
Defaults changed today at Johannes' request: NoSpherA2's ladder Roothaan < DIIS < SOSCF < TRAH (`soscf` true) and its
dynamic damping (`damping_eases` true). Also: fresh hand-overs, serial eigensolvers up to nbf 1000 (a scaled L-BFGS seed
for SOSCF was tried and reverted: it broke CH3 UKS/LDA grid 5 RI-J), the level shift from the orbitals, Becke grid nearest-first cut (gly15 grid 3.1x faster), exceptions in OpenMP loops
reach the caller, SAD cache per element+shells+ECP, C API strength index error code.
NoSpherA2_DUSK branch `dusk-xcw` (pushed to origin AK-Kleemiss/NoSpherA2): `SCF_stability` merged in; `scf_backend dusk`
builds dusk through `dusk::Input` (`dusk_occ::input`, `dusk_occ::scf_options` maps every SCF setting), the XCW term
evaluates incrementally in DIIS/SOSCF iterations, `-tune NOSPHERA2_DUSK_VERBOSE=1`. ctest 1522/1522 (2 disabled).
NoSpherA2_DUSK\.mambaenv = junctions to NoSpherA2\.mambaenv\env and BITE\.mambaenv\llvm (same specs, no download).
P1 XCW (sto-3g, lambda 0..0.05): occ 37 it / 82 Fock builds, dusk 44 it / 45 Fock + 35 response, same final model.
Lambda 0 iterations dusk / occ: normal_conv 18 / 15, slow_conv 26 / 25, fast_conv 15 / 13 (dusk counts its confirmation).
Also since: C API `dusk_create_shells`, basis directory mutex. DUSK -Test -Slow 14/14.
Measured cost of the ladder against DIIS alone (DUSK): alanine PBE 23 / 16, B3LYP 19 / 14; HF hard cases +1..+4.
Timing caveat: a 12-thread XCW job of Johannes' (Olex2 NoSpherA2, Fe_phen, since 2026-11-18) loads this machine;
wall times are not comparable, counts are. Not done: BITE (build_jk thread scaling needs an idle machine), the ROHF level
shift (same density-based form as the fixed RHF/UHF one; the ROHF warning asks for Johannes' go-ahead before any change).

## NOSPHERA2 SOLVER FEATURES PORTED (2026-11-27, superseded where the state above differs)

Ported from NoSpherA2 `SCF_stability` (f4477090) `Src\core\xcw\SCF_solver.*` into `src\scf\scf.cpp`, `trah.*`, new
`soscf.*`, `rohf.*`: stability analysis + instability following, confirmation iteration, SOSCF, rescue, shift/damping
switch-off, TRAH stall give-up, natural-orbital hand-over start (also SOSCF -> TRAH), trust radius across runs, Hessian
check, broken-symmetry guess, <S^2>, NoSpherA2 convergence measures (`Convergence::nosphera2()`), commutator-drop full
rebuild, `Perturbation::exact_evaluation`, and ROHF/ROKS as `Reference::RestrictedOpen` (HIGHLY EXPERIMENTAL, NoSpherA2's
warning carried in `src\scf\rohf.hpp`). Options, C API fields and the NoSpherA2 -> DUSK mapping: `docs\conventions.md`.
Not ported: Hessian-only DF, GPU. Linkage to XCW_wrapper NOT started (the dusk-xcw prototype converter
`dusk_occ::scf_options` maps only reference, thresholds, max_iterations, guess basis).
Machine C:\Users\Johannes: toolchain from BITE's `cmake -P cmake/Bootstrap.cmake` (C:\Users\Johannes\source\BITE\.mambaenv),
BITE 5914ed0 installed to `extern\bite`, git-ignored `CMakeUserPresets.json` presets local-release / local-debug.
`tools\build.ps1 -Preset local-release -Test -Slow`: 13/13 (fast 12 incl. new `solver`, slow 333 s).
Committed on branch `nosphera2-solver` (65e1d48). Then: a host-independent input interface (`include\dusk\input.hpp`,
`src\io\input.cpp`: Input as plain data incl. model terms, make_scf; suite `input`; it replaced a first NoSpherA2-specific
version at Johannes' request, NoSpherA2 maps its parsed XCW settings onto Options itself) and
tests against ORCA 6.1.0 (`tools\orca_solver_refs.py`, `tests\ref\orca_solver.json`): ROHF methyl, UHF O2, stability
following of stretched H2 / water agree < 1e-9 Eh. ROHF O2 triplet: ORCA's solution (-149.470329982) is a saddle
point; DUSK agrees there and its stability analysis finds the ROHF minimum, -149.470593945 (Johannes: test passes on the
saddle-point agreement, ORCA not finding the minimum is not a DUSK problem).
NoSpherA2 side (filling dusk::Input and Options from its parsed settings, calling make_scf) not written.

## OVERNIGHT TIMING RUN (Lukas, 2026-11-26: "extensive timing tests overnight, starting at 21:00" local, UTC+1)

PUSHED (Lukas: "Push it", 2026-11-27): `main` at ca1dbdc is on github.com/RealUranar/DUSK (first push,
upstream set). Later pushes still need Lukas's word. NoSpherA2 branch `dusk-xcw` (D:\nos_xcw) PUBLISHED on
Lukas's request: github.com/AK-Kleemiss/NoSpherA2, branch `dusk-xcw` at a4876e68 (3 commits on top of
0781070b; master has moved to f6834f19 since; no pull request opened).
Performance report committed (00c7a2d); notes-vault note written (vault commit c5a4bd7). No cron active.

STATE AT 02:30 (2026-11-27): OVERNIGHT TIMING RUN IS OVER. Convergence check passed at 02:16 (pass 1
complete: 544 runs 22:36-01:49; pass 2 partial: 151 runs); benchmark stopped, lock marked RELEASED, BITE
told the machine is free, all timing crons deleted (30-min check, 06:40 collection, hourly check-in).
NO CRON IS ACTIVE NOW. Results copied to `bench\results\2026-11-26_overnight.*` and
`2026-11-27_overnight2.*` (uncommitted until the write-up agent commits them).
Headline (def2-SVP, def2-universal-jkfit, medians, n = 7, intervals about +-1 %): sucrose 8 threads SCF
time occ / DUSK: HF 7.61 / 7.08 s, PBE 12.20 / 8.91 s, B3LYP 18.71 / 14.79 s; 24 threads r2SCAN 25.60 /
21.55 s; alanine 8 threads HF 0.098 / 0.111 s, PBE 0.82 / 0.59 s, r2SCAN 1.73 / 1.16 s. 24 threads are not
faster than 8 for either program on sucrose.
RUNNING since 02:20: write-up agent (sonnet): `docs\performance.md`, `bench\analyse_overnight.py`, README
paragraph, notes-vault note, commits these and the result files.
NEXT (nothing blocked, no quiet window needed any more): report to Lukas; push question (remote `origin`
set, nothing pushed); delete `build\wt-bench` worktree when the report is done; open items: review-round2
"left" list, P1 energy jitter (+-2e-8) that costs XCW iterations, duplicate-centre non-convergence, UHF
instability following, ECP timing, BITE share of the profile to the BITE session.

STATE AT 23:10 (superseded where it differs): BITE ended its run at 22:26 (Lukas: variance low). DUSK run STARTED 22:36 via
`build\overnight_chain.ps1` (hidden powershell, pid 63992): pass 1 = `--table overnight --tag overnight`,
then pass 2 = same table, tag `overnight2`, both stop at 06:25. CSV/log in `build\wt-bench\bench\results\`.
The lock file D:\bench_running.lock cannot be deleted from this session's shell (drive-root protection);
convention with BITE: first word RELEASED = no lock.
Lukas (23:05): "periodically check whether the timings are converging; if nothing more is to gain, stop the
benchmark and both sessions continue with their further work."
C. Convergence check (cron every 30 min): `python -I D:\Claude_SCF\build\conv_check.py
   D:\Claude_SCF\build\wt-bench\bench\results` prints per group the bootstrap 95 % half-width of the
   median run time per case and a VERDICT. Rule: converged = pass 1 finished AND >= 90 % of the cases with
   n >= 3 have a half-width <= 3 % AND group a (occ comparison) median half-width <= 2 %.
   - "pass 1 running" or "not yet": do nothing, one line.
   - "converged" (or it is 06:25, or pass 2 has ended): STOP = kill the chain powershell (pid 63992), the
     python process running run_bench.py and a dusk_bench.exe / NoSpherA2.exe child it started (only
     those); overwrite the lock with `Set-Content D:\bench_running.lock "RELEASED by DUSK <time> - run
     ended, stale file"`; delete the 30-min cron and the 06:40 cron; then do B2-B5 right away (summary
     of both CSVs, copy to main bench\results, tell BITE the machine is free, write-up agent, commit,
     report to Lukas) and continue with the morning list.

STATE AT 20:10 (superseded where it differs): BITE started its run early at 20:03 (Lukas allowed it) and holds the lock
until 01:00 at the latest. My driver was RE-ARMED: new pid 57364, start 01:05 + lock absent, stop 06:25;
same log `build\wt-bench\bench\results\2026-11-26_overnight.log`. START NOTHING until 06:40 (no builds, no
tests, no agents): BITE is timing right now. The 20:10 cron has nothing left to do.

STATE AT 20:05 (superseded where it differs): `extern\bite` re-installed at BITE eb8e903 (faster DensityFitter set-up, no
API change) and `build\wt-bench` relinked: TIMED BINARIES = DUSK e85d50d + BITE eb8e903, fast tests 11/11.
Backup of the previous binary: `build\dusk_bench_backup_e85d50d_bite_eeed330.exe`. BITE session told; it
is quiet since 20:02 and holds the lock 21:00-01:25. My side quiet from 20:05. A5 is done except a CPU
check at 20:45 (the 20:10 cron may do it; nothing else).

STATE AT 19:30 (superseded where it differs): ALL AGENTS FINISHED, nothing of this job is running except the sleeping
benchmark driver (pid 54776). TRAH preconditioner DONE (DUSK main e85d50d; dusk-xcw a4876e68): CG on a
cheap model Hessian with a J/K memory, ~1.8 response builds per macro step (was ~13);
`warm_start_second_order` now defaults to true; new `Options::warm_start_eigenvalue_check` (default false).
P1 scan J/K builds: occ 104, DUSK second-order warm 115 (was 446), DUSK DIIS warm 149 (was 367); iterations
54 vs occ 55. Remaining gap: lambda = 0.03 waits on the energy criterion (P1 energy jitters +-2e-8 within a
run). Not met: second-order vs DIIS on P1 agree to 2.4e-8, not 1e-8. Not verified: UHF/RI scans, NH3 cases.
`build\wt-bench` re-checked-out at e85d50d and rebuilt at 19:26 (fast tests 11/11): this is what gets timed.
At 20:10 only A5 remains (confirm quiet at 20:45, tell the BITE session).
Morning list after B1-B4: push question to Lukas (remote `origin` set, nothing pushed), notes-vault
write-up (lab-notes skill), delete the hourly cron when done, open items in docs\review-round2.md.

STATE AT 19:15 (superseded where it differs): XCW follow-ups DONE and committed (DUSK main 429c81c, f0370e1, 0bfd2bd;
D:\nos_xcw `dusk-xcw` 8252b016, now on the renamed library at D:\Claude_SCF main): builders/grid kept across
run(), `Perturbation::strength_changed`, `SCF::set_iteration_callback`, `set_guess_basis`,
`Options::eri_file`, `warm_start_second_order` (default false), `Result::fock_builds/response_builds`.
P1 very_tight scan: dusk 103 it / 367 J/K builds vs occ 53 / 102; wall 7.1 s vs 6.4 s (indicative; was
15.4 vs 8.9). NoSpherA2 ctest 1513/1513, DUSK -Test -Slow 12/12. `build\wt-idle` and `extern\gtoint` are
DELETED (nothing refers to them). `build\wt-bench` was re-checked-out at main 0bfd2bd and rebuilt (fast
tests 11/11); driver pid 54776 still sleeping. occ finding: occ puts the unpaired electron of a doublet into
beta (n_alpha < n_beta), real occ behaviour.
RUNNING since 19:10: TRAH preconditioner agent (opus; main checkout + D:\nos_xcw), told to be silent by
20:30. 22 idle leftover NoSpherA2.exe from today's occ reference runs could not be killed (0 CPU): check
total CPU at 20:45.

STATE AT 18:40 (superseded where it differs): A3 and A4 are DONE EARLY. Timing worktree `build\wt-bench` (commit 665dec6,
renamed DUSK/BITE code, fast tests 11/11) is built; the occ arm was smoke-tested (alanine PBE: works); the
detached driver is running as pid 54776 and sleeping until 01:30 + lock absent; its log is
`build\wt-bench\bench\results\2026-11-26_overnight.log` (CSV `2026-11-26_overnight.csv`). At 20:10 only A2
and A5 remain: the XCW follow-up agent (opus, started 18:36, works in main checkout + D:\nos_xcw) was told
to stop all CPU work by 20:35 and hand back; check it has, and that the machine is quiet at 20:45.
Do not rebuild `build\wt-bench` and do not delete `build\wt-idle` / `extern\gtoint` (D:\nos_xcw still uses
them until that agent reports otherwise). `--only` filters on the case id (e.g. "alanine|def2-svp|pbe-ri|t8").
Usage at 18:36: weekly 82 %, 5-hour window 97 % (resets 19:00 local): agents may stall until then.

DONE TODAY (all on main, HEAD 665dec6): round 2 (45ec864), rename to DUSK + BITE (e5a6f15; remote `origin`
= github.com/RealUranar/DUSK.git added, NOTHING pushed: Lukas has not said which branch), subproject CMake
(665dec6). XCW port: D:\nos_xcw, branch `dusk-xcw`, commit 6885c10c: dusk backend matches occ (<= 7.6e-8 Eh
tight; lambda = 0 P1 energy -1961.925585145), ctest 1512/1512, pytest 4/4; slower in scans (iterations
17/22/27/10/9/29 vs occ 18/8/8/9/5/7) -> follow-up agent.

The night is SPLIT with the BITE (libgtoint) session, which got the same instruction: BITE 21:00-01:30
(hard stop 01:25), DUSK 01:30-06:30. Both sides quiet from 20:45. Lock file D:\bench_running.lock (one
line "<owner> <start time>"): a driver waits for its start time AND for the file to be absent (10 min
grace), creates it, deletes it at the end. From 20:45 until 06:40: START NOTHING (the hourly check-in only
reports): no builds, no agents, no re-installs. One-shot crons: 20:10 (prepare) and 06:40 (collect).

A. Preparation at 20:10 (everything CPU-heavy must be over by 20:30, the machine quiet by 20:45):
A1. Commit whatever is finished and verified in main (round-2 work, bench table). If the DUSK/BITE rename is
    not already done and verified, do NOT start it now: tonight's run uses the current names.
A2. ListAgents. Every agent of this job still running: send "stop all CPU work now (no builds, tests, runs),
    hand back an interim report, you will be resumed tomorrow morning"; wait for the hand-backs; TaskStop
    any that has not stopped by 20:40. Kill only processes that are mine (molscf_tests, molscf_bench,
    orca, NoSpherA2.exe started today by my agents).
A3. Timing worktree from main HEAD, built before 20:30: `git worktree add --detach build\wt-bench HEAD`,
    then in it `powershell -ExecutionPolicy Bypass -File tools\build.ps1 -Preset win-clang-release -Test`
    (fast tests must pass). If main does not build, use the already built `build\wt-idle` (f256f6b) with
    the bench\ directory copied from main.
A4. `python -I bench\run_bench.py --table overnight --dry` in the worktree: check the budget fits 01:30-
    06:30 (prepared table: 4.72 h estimated; groups a occ 1.85 h, c scaling 1.64 h, b 0.39 h, d 0.40 h,
    e 0.44 h). Then launch the driver DETACHED from the WORKTREE (W = D:\Claude_SCF\build\wt-bench):
    `Start-Process -FilePath (Get-Command python).Source -WorkingDirectory W -WindowStyle Hidden
     -ArgumentList '-I','-u','W\bench\run_bench.py','--table','overnight','--tag','overnight'
     -RedirectStandardOutput W\bench\results\overnight_stdout.txt
     -RedirectStandardError W\bench\results\overnight_stderr.txt`
    It sleeps until 01:30 and the lock is absent, stops by 06:30; progress in
    `W\bench\results\<date>_overnight.log`; `--resume` after an interruption. The driver uses
    `build\win-clang-release\molscf_bench.exe` of its own tree (must exist, must not be rebuilt during the
    run) and the NoSpherA2.exe path hard-coded in the script (check it exists). A killed driver leaves its
    DUSK lock behind: delete by hand. Not in the table: ECP cases (bench binary never calls set_ecp).
    The occ arm of the new table is untested: check the log shortly after 01:30 is NOT possible unattended,
    so run ONE occ-arm smoke case before 20:30 (`--only` with an alanine occ case, `--repeats 1`,
    `--start-at` now, `--stop-at` soon) to make sure it works. Fallback if `--table overnight` does not exist: a scheduled 01:30 start is impossible
    with the old script, so create a one-shot cron at 01:32 that runs
    `--table full --tag overnight --repeats 5` in the background. NEVER use `--list` on the old script.
A5. 20:45: confirm quiet (total CPU < 5 % over a minute; name the top processes otherwise). Tell the BITE
    session: quiet, driver waiting for 01:30 and the lock.
B. Collection at 06:40:
B1. Driver ended? (process gone, log says finished, D:\bench_running.lock absent or not ours). If it still
    runs past 06:40, let the current case finish, then stop it.
B2. `--summary` on each CSV (markdown file); copy CSVs, log and summary to main `bench\results\`.
B3. Tell the BITE session the machine is free.
B4. Sonnet agent writes `docs\performance.md` from the summary (median, 95 % interval, n, load; occ ratios;
    thread scaling; memory; size scaling; dropped cases; what was not measured). Commit.
B5. Resume paused agents (round 2, XCW port), then the rename, then report to Lukas.

Plan: `C:\Users\Lukas\.claude\plans\pasted-content-id-92e3-i-want-enchanted-pelican.md`
Rules: every integral comes from libgtoint (session "libgtoint", `D:\Claude_Integration`); stop at 85 % weekly usage;
local commits per verified milestone, staged by name, no push.

## Steps

| Step | State | Notes |
|---|---|---|
| 0 Setup (CMake, presets, libgtoint install, libxc, doctest) | in progress | started 2026-11-26 |
| 0 Integral requests to libgtoint | sent 2026-11-26 | AO-on-grid, RI-JK B tensor, non-symmetric K, ECP + pnucp, COSX potentials, 4c gradients |
| 1 Literature review -> `docs/literature.md` | in progress | |
| 2a HF core (adapter, guess, RHF/UHF, CDIIS) | open | needs nothing new from libgtoint |
| 2b RI-J, RI-JK, AutoAux, stored ERI | open | RI-JK waits for libgtoint item 2 |
| 2c DFT | open | waits for libgtoint item 1 (AO on grid) |
| 2d ADIIS/EDIIS, incremental Fock, TRAH, guesses | open | |
| 2e Perturbation layer, C ABI, output | open | |
| 3 Tests vs occ | open | refs via `NoSpherA2_TEST\build\release-windows\bin\NoSpherA2.exe -occ` |
| 4 Speed and memory | open | |
| 5 Second test/fix round | open | |
| 6 XCW port in NoSpherA2_TEST (new local branch) | open | |

## Delivered by libgtoint

- 2026-11-26 item 1 AO-on-grid ready in its working tree (uncommitted): `gtoint/grid.hpp`, `ao_values`
  (out[comp][point][bf], comps 1|x y z|xx xy xz yy yz zz), shell-subset form, `ao_shell_radii`. Free, serial,
  re-entrant functions. NOT yet in `extern\gtoint`: rebuild `build\scf-install` + re-install once the HF-core
  agent has finished (do not swap the library under a running build).

- 2026-11-26 item 3 non-symmetric K ready (uncommitted there): `ExecOptions::nonsymmetric_k` (trailing field,
  so everything must be recompiled after re-install). NOT yet re-installed: do it when the DFT and
  perturbation agents have finished.
- 2026-11-26 item 2 B tensor ready (uncommitted there): `DensityFitter::b_tensor_packed(orb)` ->
  `[packed_pair_index(mu,nu)][Q]`, `b_tensor_pairs`, `inverse_root`. Installed to `extern\gtoint-next` (NOT
  `extern\gtoint`, which running agents use). RI-K agent (sonnet, worktree) builds against gtoint-next.
  TODO when all running agents are merged: install the same build to `extern\gtoint`, delete gtoint-next.
- 2026-11-26 items 5 (COSX: `gtoint/point_potential.hpp`, `contract_point_potential`), 6 (J/K gradient:
  `coulomb_4c_gradient`) and pnucp (`gtoint/relativistic.hpp`) merged on libgtoint main. ECP in progress.
  2026-11-26 ECP merged too (fede1d9): `gtoint/ecp.hpp` (`ecp`, `ecp_gradient`, `EcpCenter`),
  `load_gaussian94_ecp`, `make_ecp`; ncore subtracted by us; no screening, slow (quadrature). All six
  requests are in libgtoint main. Next step here: ECP in the driver + occ check (HI, AgH, RbH def2-SVP,
  1e-7 Eh) and send numbers to libgtoint. def2 ECP parameters: convert from occ's local
  `NoSpherA2_TEST\occ\share\basis` JSON (no download). A faster ao_values (2-4x) comes with its next merge.
  NOT yet re-installed here: wait until the benchmark agent has finished (a re-install mid-benchmark
  invalidates its A/B runs). None of the three is optimised (see its docs/optimization-backlog.md).

libgtoint works in order: AO-on-grid, non-symmetric K, B tensor `[pair(mu>=nu)][Q]`
(blocked over pair ranges), COSX potentials, ECP/pnucp (scope to be confirmed by Lukas there), 4c gradients.
It messages this session per item. Hourly check-in cron 6080d387 (session-only, expires after 7 days).

## Running agents (2026-11-26, each in its own git worktree, commits on its own branch; coordinator merges)

- occ references: DONE, committed (04c7513). 24/24 exact HF cases agree with occ within 1e-7 Eh (incl.
  alanine/cc-pVTZ). All 80 DFT refs are density-fitted (RI-J; RI-K for hybrids): tight DFT comparison needs
  RI-J on (pure functionals, possible after merging DFT) and RI-K (hybrids, after libgtoint item 2).
  occ SCF thresholds are fixed (refs good to ~2e-9). Leftover idle NoSpherA2.exe processes from the ref runs
  (hang in exit() on the MP2 path): told Lukas, not force-killed.
- Perturbations/scan/Molden/JSON: DONE, merged (c56485e). XCW notes for step 6: perturbation cannot see its
  own strength; save/restore unused until TRAH; per-point hook = `keep_going`.
- DFT: DONE, merged (1cdce7f). RKS/UKS, LDA/GGA/meta-GGA/hybrid/range-separated; grid levels 1-5
  (Mura-Knowles radial, Lebedev, Becke + Treutler-Ahlrichs adjustment). vs occ (exact J/K here, DF there):
  2.5e-5..9e-5 Eh, consistent across pure functionals; r2scan stands out on ethane (+3.4e-5), under test.
  `extern\gtoint` re-installed with `nonsymmetric_k` (caught libgtoint mid-edit on item 2; builds and passes).
- C interface: DONE, merged (a400add). Python ctypes sketch untested (no shared build).
- Tight DFT comparison: DONE, merged (63f25bf). With RI-J, level 5 vs occ fine: lda/pbe/blyp/tpss within
  1.8e-6 Eh on all 5 cases (asserted 5e-6). r2scan up to 3.2e-5 (ethane): molscf converged to 2e-6 across
  levels 4-5, occ moves 8e-5 between its grids -> most likely occ's grid, not proven (asserted 5e-5).
  Hybrids still loose (3e-4) until RI-K is merged. `examples\dft_vs_occ` is the CSV driver.
- RI-K: DONE, merged (efbc513). In-core B (packed), K via eigen-factorised density + dgemm/dsyrk; range-
  separated K through its own fitter. vs occ DF refs: HF water -9e-11, ethane -8e-11, alanine -1.4e-9 Eh;
  water b3lyp +4e-8, pbe0 -2e-8, wb97x +1.1e-6. Indicative alanine/def2-SVP RHF: Direct 1.31 s, Stored
  0.69 s, RI-JK 0.60 s. If B does not fit memory: RI-J + exact K (upgrade: `b_tensor_pairs`).
  Speed-phase notes: driver should pass occupied orbitals; ask libgtoint for `[Q][pair]` layout or a
  half-transform primitive. `extern\gtoint` now = libgtoint with items 1-3; `gtoint-next` deleted.
- Convergence: DONE, merged (ce7af41). `src\scf\fock.*` (FockModel), `trah.*`, ADIIS+CDIIS, dynamic damping,
  `Guess::SmallBasis`, `XC::response` (fxc; meta-GGA by finite difference of Vxc). Hessian-vector vs FD
  <= 1.2e-8 relative. Full suite incl. slow: 10/10 on main (2026-11-26).
  Round-2 items: `lowest_hessian_eigenvalue` sits in `Result::components` (move to its own field);
  UHF stretched water lands on a saddle (eigenvalue -0.61): no instability following; RI-JK under second
  order untested; UHF RI-K with two densities and thread-count independence untested; no diffuse basis
  bundled; debug preset never built; Molden sign convention unchecked by a third-party reader.

RENAME (Lukas, 2026-11-26): this library is now DUSK (DFT and Unrestricted/restricted SCF Kernel),
GitHub https://github.com/RealUranar/DUSK.git (no remote configured yet, nothing pushed: ask Lukas which
branch before the first push). libgtoint is being renamed to BITE (namespace `bite`, `<bite/...>`,
`find_package(bite)`, `bite::bite`, options `BITE_*`). Plan: (1) round-2 agent finishes against the current
install (gtoint 9ae8fb1 with the ECP quadrature fix) and is committed; (2) ONE mechanical commit
molscf -> dusk and gtoint -> bite after libgtoint confirms BITE is verified (do not rebuild from
D:\Claude_Integration before that message); (3) idle-window timing run on the renamed code.
Timing worktree `build\wt-idle` (detached at f256f6b) exists and is built: delete it after the rename and
build a fresh one. CAUTION: `run_bench.py --table full --list` RUNS benchmarks; use `--dry`.

BUDGET UPDATE (Lukas, 2026-11-26 ~17:35 UTC, weekly at 78 %): "Just go for it, you can start it. Going over
is worth it" -> step 6 (XCW port) starts now and the 85 % cap no longer stops the job; keep reporting usage.
The hourly check-in prompt still mentions 85 %: treat that as report-only from now on.
Step 6 RUNNING (opus): XCW port in a git worktree of NoSpherA2_TEST on local branch `dusk-xcw`; it consumes
the library snapshot `D:\Claude_SCF\build\wt-idle` (f256f6b) and `extern\gtoint` (9ae8fb1). DO NOT delete
or re-install either while it runs: install BITE to a NEW prefix `extern\bite`.

BUDGET (2026-11-26 16:30 UTC): weekly 75 % (cap 85 %; the libgtoint session draws on the same account),
resets 2026-11-28 10:00 UTC. Plan for the remaining ~10 points: merge the two running opus agents, one lean
round-2 test/fix agent (sonnet), idle-window timing run. Step 6 (XCW port in NoSpherA2_TEST) starts only
after the reset unless usage stays below ~80 % after round 2. At >= 85 %: stop, delete the cron job.

TIMING PROTOCOL with libgtoint (agreed 2026-11-26): the machine is shared; its agents compile and benchmark.
No timing result counts unless taken in a coordinated idle window. Sequence: libgtoint says its agents are
stopped -> tell it the expected duration -> run `bench\run_bench.py` full table -> tell it when finished ->
it runs its ao_values A/B (~10 min) -> no builds from this side during its window.
libgtoint request 7 DELIVERED (its main 27d1df5): `gtoint/stored_jk.hpp`, `StoredJK::bytes_needed`,
`create(basis, opt, budget, &reason)`, `contract(ndens, D, J, K, opt)`, `save`/`load` with stale-file check.
~nbf^4 bytes. TODO (round 2, after the RI-K agent is merged since it owns `src\integrals\`): replace molscf's
`StoredJK` by a thin wrapper over it and delete `stored_jk.cpp`. DO NOT rebuild libgtoint until its next
message: its working tree holds the unverified ECP quadrature fix.

PROTOTYPE COMPLETE (steps 2 and 3). Weekly usage 65 % at this point (cap 85 %).
- Step 4a DONE (a0c3ef9): timers, `molscf_bench`, `bench\run_bench.py`, geometries, INDICATIVE profile in
  `docs\performance-baseline.md` (machine was loaded). Full table for the idle window:
  `python -I bench\run_bench.py --table full --tag idle` (never run end to end yet).
  Findings: DFT XC ~1.2 s/pass for alanine (far too slow); alanine PBE RI-J energy rises 8.6 Eh at
  iteration 2 and trips Auto into second order (defect); RI-K dominated by dgemm/dsyrk/unpack; gly15 RI
  26 GB; direct HF = gtoint build_jk (sucrose 8.9 s/build). gtoint share sent to libgtoint.
- `extern\gtoint` = libgtoint main b6bbdf1 (all six requests incl. ECP, COSX, J/K gradient, pnucp).
- ECP: DONE, merged (8bf47f4), fast suite 10/10 on main. `load_ecp`, `SCF::set_ecp`, def2 ECP data Rb-Rn
  converted from occ's JSON, SAD for ECP atoms to Rn. Three-way exact RHF/def2-SVP: molscf-ORCA <= 7.9e-9 Eh
  on HI, AgH, RbH, AuH, I2, CH3I, ICl, RbCl; molscf-occ <= 7e-8 (occ's I2 at 2.666 A is an excited
  closed-shell state). libgtoint withdrew its suspicion against libecpint. Table sent to libgtoint.
  BLOCKER at libgtoint (being fixed, top priority there): `gtoint::ecp` throws "radial quadrature did not
  converge" for many pair distances (iodobenzene unusable); `ecp` test for 2 x HI at 10 A is `may_fail`
  until it reports the fix. The `ecp` suite takes 88 s under the fast label: move long cases to slow.
  Unverified: def2-tzvp ECP numerics, lanthanide SCF, Molden [Pseudo] meaning, I2 PBE +3.8e-5 vs occ.
- RI-K rework: DONE, merged (ecb532c -> 800fb32), fast suite 10/10 on main. Sparse shell-pair B, orbital
  path (`build_occ`, full rebuild from C_occ for RI), per-function gather + dgemm, batched direct RI-K when
  B does not fit. Loaded-machine A/B (n=5): K per build alanine 0.14x, sucrose SVP 0.48x [0.37, 0.58],
  TZVP 0.51x, gly15 0.44x; gly15 peak 25.9 -> 7.0 GB; max |dE| 8e-11 Eh. Details `docs\performance-rijk.md`.
  Round-2 items: per-thread K is not bit-reproducible run to run (< 1e-10): make deterministic; direct-RI
  crossover calibrated on sucrose only; TRAH response stays on the density path. Wishes for libgtoint:
  `b_tensor_pairs` with a Q range, `half_transform_pairs(orb, pairs, nvec, C, Z)`.
- XC rewrite + DFT convergence fix: DONE, merged (9235e38 -> f256f6b). Full suite incl. slow 11/11 on main.
  Root cause of the 8.6 Eh rise: bare Roothaan step at iteration 2 with a 1.1 eV gap (alanine zwitterion);
  fix = optimal damping of the first step from E's second-order model (one response build per run).
  Alanine PBE wall 12.9 -> 1.69 s (10.2x [5.1, 20.4], loaded machine, n=5); XC itself only 1.4x on sucrose
  (AO cache); grid build sucrose 7.6 -> 1.4 s. XC results bit-identical for 1/8 threads. Details
  `docs\performance-xc.md`. Left: incremental XC (needs a rigorous shell-pair envelope from libgtoint),
  Becke partition still O(N^2) per point, AO cache budget fixed at memory_mb/4.
  Merge note: `d_from_c` is set false when the first-step damping mixes densities (coordinator's fix).
- STEP 4 code work DONE; idle-window timing run still owed (ask libgtoint after round 2).
- RUNNING since 2026-11-26 ~19:15 (main checkout): round-2 review/test/fix agent (sonnet). Not in its scope:
  switching to gtoint's StoredJK (needs a libgtoint re-install, blocked until its ECP fix is announced).
  After merging: ask libgtoint for the idle window, run the full table, send ECP numbers to libgtoint.
- libgtoint: items 1-3 committed on its main (9874f79); 4 (ECP+pnucp), 5 (COSX), 6 (J/K gradient) in
  progress in its worktrees. Promised to it: occ HF energies for def2-ECP molecules (HI, AgH, RbH) once ECP
  lands. `build.ps1 -Test` is fast-only now; `-Slow` adds the slow label.
- JK back-ends: DONE, merged (eb9ad42). RI-J error water/def2-SVP -2.93e-5 Eh (jkfit), AutoAux -2.22e-5 Eh.
  RI-K still exact direct K (waits for libgtoint item 2). Finding for Lukas: NoSpherA2's `gen_auto_aux` uses
  `gaussian_int(2l+2)`, which makes a_eff constant; the port uses 2l+3 (radial <r>). Possible NoSpherA2 bug.

After merging: 2d (ADIIS, dynamic damping, TRAH, small-basis guess) on the merged driver; C ABI last.
Open idea from the literature review: batched Fourier integrals <mu|exp(ih.r)|nu> from libgtoint for step 6.
Note: `extern\gtoint` was re-installed from libgtoint's working tree while its item 3 (non-symmetric K) was
mid-edit; all tests passed afterwards, re-install again when item 3 is announced.

## Log

- 2026-11-26: steps 0, 1, 2a done and committed (95701ee, 41d9bdd). Water RHF/STO-3G -74.9631468000,
  RHF/def2-SVP -75.9609698336 (not yet compared with occ).

- 2026-11-26: plan approved, repo initialised, requests sent.

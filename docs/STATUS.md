# molscf status (resume point for the coordinating session)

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
- RUNNING since 2026-11-26 ~17:00 (worktree): XC speed + DFT convergence defect (opus; `src\dft\`, iteration
  logic in `scf.cpp`). ECP and RI-K both changed `scf.cpp`/`fock.cpp` since it branched: expect merge work.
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

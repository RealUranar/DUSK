# TODO

Postponed work with a date and an owner. Longer-term open work is the list in `docs/HANDOVER.md`.
Since 2026-11-30 every open item of this file and of that list is also a GitHub issue (RealUranar/DUSK #3 to #35;
NoSpherA2's features are #3 to #11): close the issue when an item is done.

## A flat transition state is not found from itself (2027-01-02, no owner)

`task=saddle` gives up although it starts on the transition state, when that is flat and the soft motions of two molecules lie beside it. The water dimer with a mirror plane is one in
B3LYP-D4/def2-SVP: one imaginary frequency, 88 cm^-1, 0.4 kcal/mol above the minimum. Both ways uphill end "no transition state near its top" after 81 evaluations, exit code 1:

    K="method=b3lyp dispersion=d4 basis=def2-svp aux_basis=def2-universal-jkfit convergence=tight freq_method=analytic"
    dusk_cli xyz=tests/ref/geom/water_dimer.xyz task=opt+freq opt_convergence=tight $K opt_xyz=flat.xyz out=a.json    # a transition state
    dusk_cli xyz=flat.xyz task=saddle+freq path_workers=4 $K out=b.json                                               # NOT FOUND

Expected: that transition state and the two minima beside it (src/opt/path.cpp).

## Memory limit without failures (Lukas, 2026-12-02; branch `claude/memory-limits-9fa714` did the first part)

Rule: `memory_mb` never makes a run fail; data that does not fit goes to disk (`scratch_dir`) when reading it back is
measured cheaper than recomputing it (`spill`, `keep_on_disk`), else it is recomputed. Done: RI-K's tensor B, the stored
four-centre integrals (`SpilledJK` on bite's streaming StoredJK; DUSK moved to BITE f3438fc). Open:
- Post-HF (2026-12-03): MP2 blocks (pq|jb) on disk, CPHF from AO J/K builds; closed-shell CCSD with (ac|bd) and
  (ia|bc) on disk (residual, Lambda, (T)); UHF CC and the spin-orbital path without nmo^4 / (2 nmo)^4 tensors when they
  do not fit, main's route when they do; UHF <ab||cd>, and below that also ovvv, vovv, vvvo, streamed from disk
  (`Tape::stream_leaf`); closed-shell (ia|bc) read once per residual (`Tape::ein_streamed`, benchmark 0.85 of the time);
  the CC DIIS history on disk when the ovvv blocks are. Open: the spin-orbital blocks stay in memory; the rest of the
  CC working set (amplitudes, residuals, tape intermediates, about 15 o^2 v^2) stays in memory (MP2's amplitudes are
  made per occupied j and never stored since P4, 2026-12-19); UHF (T) holds its vovv blocks whole (read from disk after
  CCSD); the UHF streamed blocks are read once per use (no fusion yet); blocks on disk that share C3 C4 come from one
  integral pass (`MOBlock::on_disk`, P4); closed-shell CC cuts its blocks from grouped passes (U4: 2 mo_eri passes
  instead of 7 with the blocks in memory, 1 + 1 half transform instead of 5 + 2 with them on disk), but UHF CC's
  in-memory blocks still make one pass per block (`MOSource`; UHF propane at memory_mb 900: 3.5 x of in memory
  before P4, mostly those passes); local and DF correlation not checked. BITE has what
  the rest needs since f3438fc (`mo_eri`, `mo_eri_half`; BITE #36 / DUSK #45, BITE #37 / DUSK #44).
- Closed-shell CC peak RSS over memory_mb (U4 review; Lambda part fixed in U12, iterations in V2, 2026-12-19): the CCSD
  amplitude iterations are tape passes that give each intermediate back after its last read (recorded, keeping what
  backward reads, only when Lambda follows), and the pool cap counts the residual's intermediates held at once
  (`Tape::planned_peak_bytes`). Peak with density now: benzene def2-SVP 2.48 GB at memory_mb 1600 (2.07 GB without
  density), alanine 1.68 GB at 1600 and 3.17 GB at 3000. Left: (a) with density the peak is the Lambda / density phase
  (kept forward values plus gradients; the "half" of the pool rule for them is a guess); at the default memory_mb the
  pool's free buffers (1.1-1.9 GB, under its cap) dominate; the spin-orbital route (cc.cpp) still records every
  iteration; (b) glibc keeps freed o^2 v^2 buffers (below its 32 MB dynamic mmap threshold): MALLOC_MMAP_THRESHOLD_=1 MB
  gave benzene 1600 2.50 GB instead of 2.84 (before V2) but 62 % more wall time; malloc_trim not tried.
- Relaxed CC density (Y1, 2026-12-19; Z2, 2026-12-20): since Z2 an RHF reference without the (T) density takes the
  closed-shell route below (steps 1-5; relaxed CCSD(T) since AA4); UHF takes CCSD, (T) and Lambda from the spin blocks
  since AC1 (2026-12-20; allyl def2-SVP relaxed CCSD 72 -> 18 s) but its orbital response, and all of `spin_adapted =
  false`, still run the spin-orbital equations (integral blocks (2 nmo)^4 in size, plus their derivatives from the reverse pass with the integrals on, plus
  all nmo^4 MO integrals); since Y1 that route never forms the dense (2 nmo)^4 two-particle derivative or <tq||rs>
  (chunks of q). Either route refuses a job whose estimate exceeds twice `memory_mb` up front with the memory it needs (an
  exception to the rule above; the closed-shell estimate counts only what cannot go to disk). Plan for the closed-shell relaxed route (size L; steps 1-2 done by Z1, 2026-12-20, internal only:
  `ccdetail::closed_shell_relaxed_pieces` gives gamma and W (`ccrelax::Pieces`), equal to the spin-orbital ones to
  1e-12 for water and CH3CHO def2-SVP, test "cc: closed-shell Lagrangian derivatives (gamma, W) equal the spin-orbital
  ones"; what differs from the plan: the pass re-records one residual at the converged t (the Lambda passes keep no
  values for the integral derivatives), (ia|bc) on disk is read whole for it, and (ac|bd) gives its derivative as the
  two factors Y, tau (dL/d(ac|bd) = sum_ij Y_ijab tau_ijcd) from the vvvv map's adjoint, contracted per chunk of q
  with (q t|r s) rows from `MOBlock` (`ccrelax::closed_shell_w`); steps 3 and 5 done by Z2, 2026-12-20: cc() routes
  relaxed CCSD of an RHF reference there, `ccrelax::closed_shell_relaxed_density` solves the frozen-core and Z-vector
  conditions in spatial orbitals from AO J/K builds; equal to the spin-orbital route to 2e-13 (water) and to pyscf's
  relaxed CCSD density, tests "cc: closed-shell relaxed CCSD density equals the spin-orbital route (frozen core too)" and
  "cc: closed-shell relaxed CCSD density equals pyscf's (water, frozen core 0 and 1)"; open: step 4, relaxed CCSD(T)
  stays on the spin-orbital route, and UHF; review of Z2, 2026-12-20: peak within max(estimate, memory_mb) + 0.38 GB, CHANGES):
  1. cc_rhf.cpp: one more reverse pass over the closed-shell tape with the integral leaves differentiable, as cc.cpp
     does; the streamed leaves ((ia|bc), (ac|bd): `Tape::ein_streamed` / `stream_leaf`) hand their derivative slices to
     a callback instead of storing them (no v^4 derivative in memory).
  2. The callback contracts each slice with the integrals that have one general index, W_tp = sum (tq|rs) Gamma_pqrs in
     spatial orbitals ((t b|c d) from `mo_eri` with all nmo columns for the first index, on disk via `MOBlock` when it
     does not fit), so W (nmo x nmo) is the only result kept; the small blocks (o^2 v^2, o^3 v) as now.
  3. Z-vector and R[X] from AO J/K builds on the densities (as mp2.cpp), not from the nmo^4 MO integrals of ccrelax.
  4. (T): the closed-shell (T) with derivatives with respect to t, f and (ia|bc), (ia|jk), (ia|jb) (the spin-orbital
     `triples_energy` gradient as the reference); before that, relaxed CCSD(T) stays on the spin-orbital route.
     Done for t and f (AA1, 2026-12-20: `ccdetail::triples_closed_shell_grad`, the unrelaxed CCSD(T) density of an RHF
     reference runs closed-shell); the integral derivatives (the adjoint of `triples_w` in (ia|bc) and (ia|jk), V in
     (ia|jb)) into Z1/Z2's W and gamma: done by AA4, 2026-12-20 (`ClosedShellTriplesGrad::ints`; cc() routes relaxed
     CCSD(T) of an RHF reference to the closed-shell path; test "cc: closed-shell relaxed CCSD(T) density equals the
     spin-orbital route (frozen core too)"). Open: the (T) step of the relaxed density plans within all of memory_mb
     (0.43 GB above the estimate for benzene at memory_mb = estimate, as the unrelaxed one); the adjoint in (ia|bc) could
     pair the two terms of triples_w_adjoint that share the occupied index x (half the writes of its v^3 output). Possible speed-ups of the (T) density when the triples do not fit
     memory_mb: keep as many as fit and recompute the rest; or fuse the first loop into the occupied-block pass
     (saves the first loop's W build, about a sixth of the (T) part).
  5. Tests: equal to the spin-orbital relaxed density (water, CH3CHO def2-SVP, <= 1e-10) and the field-derivative checks
     of test_cc_relaxed.cpp; the UHF spin-blocked route (cc_uhf.cpp) the same way afterwards. UHF part 1 done by AC1
     (2026-12-20): amplitudes, (T) derivatives and lambda from cc_uhf.cpp, one spin-orbital residual and reverse pass
     at them. Open (UHF): the reverse pass with the integrals on and ccrelax still hold the spin-orbital blocks, their
     derivatives and all nmo^4 MO integrals (peak unchanged: allyl 7.3 GB, 1-methylallyl estimate 24.6 GB); a spin-blocked
     pass with the integral leaves on (Blocks of cc_uhf.cpp) plus a UHF Z-vector from AO J/K builds (as Z2) would remove them.
- RI gradient (2026-12-03): no throw; B streamed for (ij|P) (the exact-K gradient branch went with the exact-K substitution, 2026-12-19).
  Its Y (nocc nbf naux) is always held.
- A same-sitting cluster A/B of `spill` Never vs Always on gly15 HF RI with a small `memory_mb` and `scratch_dir` on
  node-local `/scratch`, to see where the measured rule lands on a real disk.

## CI on GitHub (postponed by Lukas on 2026-11-28, planned for Monday 2026-11-30)

State: `.github/workflows/ci.yml` (Windows, Linux, macOS; fast tests; toolchain, BITE and object files cached)
is written and has never run (its triggers are `push` to main, `pull_request` and the manual one; BITE is the submodule `extern/bite-src`, no separate checkout).

1. Create the secret `BITE_DEPLOY_KEY` (BITE is private; needs admin rights on both repositories), in PowerShell:

       ssh-keygen -t ed25519 -N "" -C "dusk-ci" -f $env:TEMP\bite_deploy
       gh repo deploy-key add $env:TEMP\bite_deploy.pub --repo RealUranar/BITE --title dusk-ci
       Get-Content -Raw $env:TEMP\bite_deploy | gh secret set BITE_DEPLOY_KEY --repo RealUranar/DUSK
       Remove-Item $env:TEMP\bite_deploy, $env:TEMP\bite_deploy.pub

2. (Done: the `push` and `pull_request` triggers are in `ci.yml`.) Let the three jobs run on a pull request.
3. Expect fixes on the first runs. Never executed so far: the `toolchain` and `bite` steps of `tools/build.sh`
   from scratch, the whole Windows job (Git Bash inside the Visual Studio environment, ccache with clang-cl),
   everything on macOS. Check the cache sizes against GitHub's 10 GB per repository (static MKL is large).
4. The BITE commit is the one the submodule `extern/bite-src` points to (`BITE_REF` is gone); read BITE's `docs/breaking-changes.md` before
   moving it.

## macOS with Accelerate (wish of Lukas, 2026-11-28; goes with the CI work, macOS is only tested there)

First build on 2026-11-30 on the AKL Mac (M2, Apple clang 21, Accelerate, Homebrew libomp, BITE 0265d29): 0
warnings, 14/14 at 4 threads, no change needed (`docs/HANDOVER.md`, "Building on a fresh machine"). Still
untested: the macOS branch of `tools/build.sh` (micromamba toolchain), which is what the CI job runs.

- Done and tested on Linux and Windows: DUSK no longer uses LAPACKE (Accelerate has none). The three LAPACK
  routines go through the Fortran symbols in `src/core/blas.hpp` (`syevd`, `gelss`, `gesv`, row-major in and
  out), the same code for MKL, OpenBLAS and Accelerate.
- Written, untested: `tools/build.sh` builds BITE with `-DBITE_BLAS=ACCELERATE` on macOS, `CMakeLists.txt`
  accepts it (`DUSK_BLAS_ACCELERATE`, `ACCELERATE_NEW_LAPACK`, the framework), `blas.hpp` includes
  `<Accelerate/Accelerate.h>`, OpenBLAS is out of `tools/env/llvm-osx-arm64.yaml`. OpenMP stays the compiler's.
- Open: the two thread-count setters do nothing with Accelerate, so BLAS calls inside OpenMP regions may
  oversubscribe. Look at it with the first macOS timing.
- Fallback if Accelerate fails: BITE with `BITE_BLAS=NONE` plus conda-forge's OpenBLAS still works in
  `CMakeLists.txt` (14/14 on Linux).

## What NoSpherA2 needs when occ goes (asked by the NoSpherA2 session on 2026-11-30; Lukas: basic versions first, speed later)

NoSpherA2 (branch `dusk-bite`) takes DUSK and BITE as git submodules and removes occ. The CMake side is done
(`docs/HANDOVER.md`, "As a subproject"). Features, in the order they are taken; "basic" means correct on small
molecules, tested, no tuning:

1. MP2 on a DUSK RHF/UHF: energy, unrelaxed and relaxed one-particle density. Brings the MO integral layer the
   next items use. DONE 2026-11-30 (`include/dusk/mp2.hpp`, `src/post/`, tests "mp2: ..."): total energies of water,
   CH3 and OH (def2-SVP, with and without a frozen core) equal pyscf's to all 10 printed decimals; the dipole of
   the relaxed density equals dE/dF to 1e-9 a.u. Everything in memory with plain loops (`shortcut:` comments).
2. CCSD energy, (T) energy and the unrelaxed CCSD density (Lambda): DONE 2026-11-30 (`include/dusk/cc.hpp`,
   `src/post/cc.cpp`, `src/post/tape.hpp`, tests "cc: ..."): water and OH in def2-SVP against pyscf, energies
   within 4e-11 Eh, dipoles of the density within 3e-9 a.u. The Lambda equations and the density come from
   reverse-mode differentiation of the CCSD Lagrangian (`tape.hpp`), not from separately typed equations.
   Unrelaxed CCSD(T) density: DONE 2026-12-01 (issue #3, `CCOptions::triples_density`, RHF and UHF, frozen core;
   pyscf `make_rdm1` definition, see `docs/HANDOVER.md`).
   MP3 / MP4(SDQ) / MP4 energies and unrelaxed densities: DONE 2026-12-02 (530aece, issue #4, ORCA AutoCI
   references in `tests/ref/orca_mpn.json`). Frozen-core density check: DONE (field-derivative tests with `.frozen_core = nfc` in `tests/test_mpn.cpp`, RHF water and UHF OH, both to 1e-13).
   Relaxed CCSD and CCSD(T) densities: DONE 2026-12-01 (`CCOptions::relaxed_density`, `src/post/cc_relaxed.cpp`,
   finite-field check 2e-9 a.u., see `docs/HANDOVER.md`).
3. The SCF settings of the XCW input: mostly covered already (NoSpherA2 session, 2026-11-30). Its backend maps
   damp, shift, diis_damping and diis_shift to `Options::damping`, `level_shift`, `damping_off` and
   `level_shift_off`; the presets slow/normal/fast_conv only set those. Missing in DUSK: `hessian_df_basis`
   (density fitting only in the second-order solver's Hessian-vector products, Fock builds exact). No NoSpherA2
   test sets it: low priority.
3b. An external J/K builder for `dusk::SCF` (asked by the NoSpherA2 session, 2026-11-30; after MP2/CC): with occ
   gone NoSpherA2's GPU Fock build (`gpu_eri` in the XCW settings) has no way in. Wanted: something like
   `set_jk_builder(std::function<void(const Matrix* D, int nd, Matrix& J, Matrix* K)>)`, used instead of DUSK's own
   J/K when set (nd = 1 restricted, 2 unrestricted; also for the response products), screening left to the host.
   `src/integrals/jk.hpp` already has the `JKBuilder` base class this would wrap. Tell that session the commit.
4. EEQ charges, CE-model polarisation energy, D4 dispersion. These need parameter tables (EEQ: four numbers per
   element; D4: the reference C6 data). Lukas, 2026-11-30: take them from the source with the most permissive
   licence. Known: occ is GPL-3, dftd4 LGPL-3. Candidates to check FIRST, licences from memory and not verified:
   grimme-lab's `multicharge` (EEQ) and `tad-dftd4` / `tad-multicharge`, thought to be Apache-2.0. Record source,
   commit and licence next to the tables. No code is copied from occ; it is the numerical reference.
5. Local (cluster-in-molecule) CCSD: not in the basic round. Branch `issue-10-local-cc`: closed-shell LNO-MP2 /
   CCSD / (T) with strong pairs, atomic domains and density fitting (stages 1-4, exact at zero thresholds); open shell
   and densities (stage 5) only planned; tables and plan in `docs/HANDOVER.md`, "Local correlation".
6. Optional, later: a reader for occ-style .toml input; exceptions inside OpenMP regions; `set_basis_directory`
   racing with `load_basis` (open work item 7 in the handover).

Integrals for these, checked by the BITE session against its headers on 2026-11-30: the shell-quartet block
`Engine::coulomb(a, b, c, d, omega)` and the whole-tensor driver `bite::mo_eri` (`drivers.hpp` 195) for the MO transformation;
`bite::nuclear_charge_deriv(basis, charges, D, out)` gives the density-contracted derivative of the point
potential with respect to the point, i.e. the electric field for the CE polarisation (check the sign once against
a finite difference). Also in BITE (corrected 2026-12-14; the line said "not in BITE"): Fourier integrals
(`bite/fourier.hpp`), field gradients at points (`point_potential_hessian`, `contract_point_potential_hessian`) and
per-shell radii for a threshold (`ao_shell_radii`, with derivative order).

References for 1 and 2: pyscf on the cluster (`~/source/dusk-pyscf/env`; MP2, CCSD and CCSD(T) densities) and
finite differences of the energy in an electric field for the relaxed density. Tolerances are set before the
numbers are seen.

## DFT grid for heavy elements (from NoSpherA2 PR 256, noted 2026-11-30; nothing measured in DUSK)

Details and source: open work item 12 in `docs/HANDOVER.md`.

1. Measure: energy of grid level 3 against level 5 for an all-electron Fe, Rh or Hg case next to a light
   molecule. `make_grid` (`src/dft/grid.cpp` 236) treats every element from Na on alike. Only if the heavy case
   is clearly worse: try Florian's per-row increments of radial shells and Lebedev orders.
2. Weight cutoff `wt[k] < 1e-15` (`grid.cpp` 291): estimated to drop about 4e-6 Eh of core density for Hg at
   level 5 (4e-7 Rh, 4e-8 Fe; below 1e-9 at level 3). Check the electron count of a heavy atom at level 5 with
   the cutoff on and off; if it shows, divide the cutoff by max(1, Z^3).
3. `dusk-xcw`: NoSpherA2 moves to the static CRT (/MT) on Windows with that PR; a separately built /MD DUSK or
   BITE will not link into it.

## Decision on `nosphera2-solver` (open since 2026-11-29)

Not merged. Its default `soscf = true` costs 17 to 31 % SCF time for PBE and B3LYP (`docs/performance-cluster.md`).
Direction given by Lukas on 2026-11-29: keep it in, with the slower solver behind an optional keyword. To do:
(Done: merged with `soscf = false`, `include/dusk/options.hpp` 103.) Merge into `main` with `soscf = false` as the default (`Options::soscf` exists), adjust the tests that pin the
iteration counts of the new default, 14/14 on the cluster and on Windows. The review is the local file
`docs/review-nosphera2-solver.md` (not committed: it should not reach GitHub without Lukas's word).

## Benchmarks on the cluster (first runs 2026-11-28 and 29: `docs/performance-cluster.md`)

Still open: larger molecules (gly15), the `stored` and `direct` modes, the OpenBLAS build, the comparison with occ
(no NoSpherA2 binary on the cluster), and the 1 to 2 % that `nosphera2-solver` with `soscf` off lost on sucrose
on one node and not on the other. RI-K on BITE's `half_transform_pairs` (open work item 2 in `docs/HANDOVER.md`) was tried on 2026-11-29 against
BITE 808ff6a and needs 4.5 to 5.2 times the SCF time of the present direct path (`docs/performance-cluster.md`, section 4;
branch `rik-pairs`, not merged and deleted since, `docs/HANDOVER.md` 334). Lukas asked BITE on 2026-11-29 to delete that function. The Q-range `b_tensor_pairs` saves memory only.
The Windows install of BITE is still the old one; DUSK passes 14/14 against 808ff6a on Linux.

Do not delete or change `~/source/dusk-linux/llvm` and `~/source/dusk-linux/env` on AKL007: BITE's Linux build
(`~/source/bite-linux`) uses them too.

The bench programs build on Linux (`~/source/dusk-linux` on AKL007, see `docs/HANDOVER.md`), but the driver
`bench/run_bench.py` is Windows-only (ctypes on kernel32, the path of the occ reference executable).

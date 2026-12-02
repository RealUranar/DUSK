> Superseded in part: the newest cluster numbers (2026-12-01, DUSK 530aece, BITE 78931c4) are in `docs/performance.md`, section "Newest".

# KS convergence defect and XC speed (2026-11-26)

**Status: measured on a LOADED machine.** Other sessions compiled and benchmarked on all cores throughout (the "other
load" column: CPU time of the rest of the machine during each run, in % of the 32 logical CPUs, typically 40-80 %).
Absolute times are indicative; the paired, interleaved ratios are the evidence. Idle-window numbers: `python -I
bench\run_bench.py` (coordinator).

Setup for everything below unless stated: def2-SVP, RI with def2-universal-jkfit (J only for pure functionals, J and K
for B3LYP), grid level 3, default `Options` (SecondOrder::Auto, SAD guess, default Convergence), 8 threads,
`dusk_bench` built `win-clang-release`.

## (A) Convergence defect: the second iteration was a bare Roothaan step

Observation: alanine PBE rose 8.6 Eh at iteration 2 and SecondOrder::Auto handed over to TRAH ("energy rose").

Diagnosis (measured, `bench_scf` `BENCH_OPTS`, and the test below):
- Not RI, not incremental J (RI vs direct J and `incremental_fock=0` give the same +8.6 Eh), not the guess kind
  (core guess: +65 Eh), not E/F inconsistency: along the step D(t) = D1 + t (D2 - D1) the analytic slope 2 Tr(F dD) =
  -1.38074 equals the central finite difference to 6 digits.
- HF rises nowhere (iteration 2 is 0.14 Eh lower). PBE and LDA rise 8.6 / 8.3 Eh, B3LYP 4.5 Eh.
- The system is a gas-phase zwitterion: the KS gap at the first SCF density is 1.1 eV (HOMO +0.007 Eh); E along the
  Roothaan step is a parabola with slope -1.38 and curvature 20 Eh, minimum at t = 0.07: the step is 14x too long
  (charge sloshing: one-electron energy +43 Eh, Coulomb -38 Eh at t = 1).
- Cause: with a one-vector DIIS history the second iteration is a bare Roothaan step, and nothing controls its
  length; dynamic damping only reacts one iteration later, by which time Auto has seen a 1-Eh rise.
- Tried and rejected: putting the guess Fock into the DIIS history (as PySCF/occ do). With ADIIS the non-idempotent SAD
  density wins the ADIIS model, the step reproduces D1 for 7 iterations until the guess vector drops out; with CDIIS
  only, iteration 2 still rises 7.6 Eh.
- occ (same geometry, PBE, RI-J, its own SOAD guess) rises 1.0 Eh at its iteration 2 and converges in 14 iterations;
  dusk with DIIS only (`second_order=off`) converged in 15 after the 8.6 Eh rise.

Fix (`SCF::Impl::run`, DIIS branch): when the DIIS history holds one vector (the first step, or the first after a
fallback from TRAH) and no fixed or dynamic damping is active, D_new = D + lambda (D_Roothaan - D) with lambda =
min(1, -slope/curvature) of E's second-order model along the step (optimal damping, Cances & Le Bris 2000): one
`FockModel::response` build (J/K of the step plus the XC kernel). Exact for HF; alanine HF gets lambda = 0.977.
Cost: one response build per run (and per DIIS restart).

Iteration counts (iterations / of which TRAH; E2 - E1 in Eh), single runs, before -> after:

| molecule | PBE before | PBE after | B3LYP before | B3LYP after |
|---|---|---|---|---|
| water | 8 (0), +0.22 | 7 (0), -0.04 | 8 (0), +0.09 | 7 (0), -0.04 |
| methyl (UKS) | 8 (0), +0.04 | 8 (0), -0.03 | 8 (0), -0.002 | 7 (0), -0.02 |
| CH3F | 8 (0), +0.03 | 8 (0), -0.03 | 8 (0), +0.003 | 8 (0), -0.02 |
| ethane | 8 (0), +0.26 | 7 (0), -0.08 | 7 (0), +0.06 | 7 (0), -0.06 |
| alanine | 9 (7), +8.61 | 16 (0), -0.05 | 9 (7), +4.47 | 14 (0), -0.04 |
| sucrose | 8 (6), +1.10 | 12 (0), -0.28 | 11 (0), +0.43 | 11 (0), -0.25 |

Final energies unchanged (alanine PBE -323.08287820805 both; largest difference over the table 1.1e-10 Eh, sucrose PBE,
convergence noise). Wall time alanine PBE 12.9 s -> 1.7 s (see the A/B table, 7-10x): the TRAH run spent 11.0 s in
28 XC response passes.

The Auto trigger (kLostRise = 1 Eh above the best energy) is not loosened. Evidence that it was not too eager in
itself: with the fix no run of the table reaches it; the largest later rise is +0.115 Eh (alanine PBE iteration 3).

Regression test: `convergence: alanine PBE and B3LYP with RI converge by DIIS, no rise at the first step` (E/F
finite-difference check along the first step; E2 - E1 < 1e-3; converged; <= 20 iterations; no TRAH).

## (B) XC build

### What was done (`src/dft/xc.cpp`, `src/dft/grid.cpp`)

1. Per block: compact density block gathered once, X = phi D for value and (meta-GGA) gradient components in one
   dgemm; Vxc as one `dsyr2k` over the stacked components into a compact upper triangle (exactly symmetric).
2. Accumulation without per-thread nbf^2 matrices: blocks are processed in chunks (64 MB of triangles, dynamic
   schedule); after each chunk every thread adds the rows it owns (row % nthreads) of every block's triangle in block
   order. Every matrix element sees the same summation order whatever the thread count; E and N are summed per block,
   then in block order. Result: bit-identical for 1, 8 threads and with/without cache (test).
3. Blocks whose total density is below the smallest libxc `dens_threshold` of the functional (and its components) are
   skipped: libxc returns exact zeros there, so this is exact, not a threshold of ours.
4. AO values (and gradients) cached per block across all evaluate/response calls when they fit `memory_mb / 4`
   (estimate before the first pass; otherwise recomputed). Alanine 403 MB, sucrose 2964 MB, gly15 5268 MB (def2-SVP,
   level 3). With the default memory_mb = 8000 the sucrose cache does NOT fit (2000 MB budget); run_bench uses 100000.
5. Response (TRAH): the D-dependent part of the kernel (grad rho, vsigma, v2rho2, v2rhosigma, v2sigma2) per block kept
   while D is unchanged (all micro-iterations of one macro-iteration use one reference density).
6. Grid: Becke weights computed in parallel over candidate points (same arithmetic per point, identical grid).

Measured and NOT done:
- Spatial ordering: blocks already come from a recursive median bisection (k-d tree, 128-256 points), i.e. spatially
  compact. Block size 128 / 256 / 512 on sucrose PBE (4 interleaved rounds, XC seconds for 7 passes): 128: 8.8, 8.3,
  8.8, 7.3; 256: 8.9, 5.7, 8.2, 8.1; 512: 8.6, 8.7, 8.2, 7.8 -> no difference, 256 kept. Mean shell-list size per
  point barely depends on it (sucrose nb = 194 / 202 / 214 / 229 / 246 of 432 for 64 / 128 / 256 / 512 / 1024).
- A posteriori AO screening (drop functions whose max |chi|, |grad chi| on the block is below eps): nb^2 shrinks by
  only 0.85 (alanine) / 0.75 (sucrose) at eps = 1e-10 (sucrose nb 214 -> 184 at 1e-10, 204 at 1e-12): not worth a
  threshold. The a-priori radii (1e-12) are already close to tight for def2-SVP: the diffuse s/p shells reach the
  whole of a 13-45 atom molecule.
- Incremental XC (rebuild only blocks whose density change is bounded below a tolerance): not done. After 1-4 the
  remaining cost is two BLAS-3 products per block (4 np nb^2 flops: 5 GFLOP per pass for alanine, 87 for sucrose); an
  incremental scheme needs the per-block bound sum |dD_munu| max_block |chi_mu chi_nu| (and its gradient version) with
  drift accounting and a full rebuild every N calls (NoSpherA2 XCW X4). It would cut late iterations, where dD is small,
  but changes results by up to the tolerance; left as the next step.

### A/B tables (interleaved, rotated order, fresh process per run, n = 5 per variant)

Variants: `base` = before (A) and (B); `oldxc` = (A) fix, old XC; `nocache` = new XC, AO cache off (memory_mb 1000 for
alanine, 3000 for sucrose: RI tensor still in core); `cache` = new XC with memory_mb 100000. Median [95 % t-interval
of the mean]; speed-ups are geometric means of per-round paired ratios with 95 % t-intervals.

Alanine PBE (other load median 40-42 %, max 89 %):

| variant | iterations | wall_run s | XC s (all passes) | grid s |
|---|---|---|---|---|
| base | 9 (7 TRAH) | 12.86 [0.80, 37.5] | 1.01 + 11.0 response | 0.22 |
| oldxc | 16 | 2.18 [1.66, 2.86] | 1.68 [1.25, 2.03] | 0.22 |
| nocache | 16 | 2.01 [1.57, 2.38] | 1.57 [1.28, 1.87] | 0.086 |
| cache | 16 | 1.69 [1.28, 1.93] | 1.19 [0.90, 1.36] | 0.083 |

wall speed-up vs base: oldxc 7.3x [4.2, 12.7], cache 10.2x [5.1, 20.4].

Alanine B3LYP (other load 39-49 %): base 16.06 s (9 it, 7 TRAH), oldxc 2.89 [2.18, 3.45], nocache 2.84 [2.22, 3.32],
cache 2.58 [2.27, 2.72]; XC 1.49 / 1.56 / 1.16 s; wall speed-up vs base: oldxc 6.8x [4.2, 11.2], cache 7.6x [4.8, 11.9].

Sucrose PBE (other load 62-65 %, max 81 %):

| variant | iterations | wall_run s | XC s | grid s |
|---|---|---|---|---|
| oldxc | 12 | 34.2 [30.6, 38.3] | 14.7 [12.9, 16.2] | 7.58 |
| nocache | 12 | 25.0 [21.1, 30.0] | 12.8 [10.9, 16.0] | 1.50 |
| cache | 12 | 22.3 [19.6, 24.4] | 9.7 [8.8, 11.6] | 1.40 |

paired: nocache vs oldxc wall 1.36x [1.21, 1.52], XC 1.09x [0.95, 1.25] (no difference); cache vs oldxc wall 1.56x
[1.33, 1.84], XC 1.43x [1.24, 1.65]. XC thread-seconds 123 / 101 / 73.

Sucrose B3LYP (other load 44-58 %): wall 62.9 [55.1, 67.7] / 57.2 [50.7, 65.1] / 51.9 [43.4, 61.5]; XC 14.3 / 13.4 / 9.7;
paired cache vs oldxc wall 1.17x [1.06, 1.30], XC 1.38x [1.21, 1.57]; nocache vs oldxc: no difference.

XC seconds per evaluate pass (8 threads, loaded; i_xc over iterations + guess build): alanine 0.099 -> 0.070 (17
passes), sucrose 1.13 -> 0.75 (13 passes). The "1.2 s per XC pass" of the baseline profile were response passes inside TRAH; an
ordinary alanine pass cost 0.09 s before this work.

Reading: the large effect is (A) (7-10x on alanine, TRAH gone on sucrose PBE). In (B), the AO cache (1.4x on XC) and
the parallel grid (sucrose 7.6 -> 1.4 s) are clear; the compact/ordered accumulation is no faster than the old
per-thread accumulators at 8 threads (inside the noise), its value is determinism across thread counts, exact symmetry
and no nbf^2 matrix per thread (gly15 at 24 threads: 228 MB less). Single-thread profile (alanine PBE, cache): 0.5 s per pass, of it density 0.22 s and Vxc 0.16 s
for 2.5 GFLOP each, i.e. ~12 GFLOP/s per thread under load: the remaining cost is the two BLAS-3 products.

### Response passes (TRAH), alanine PBE, `SecondOrder::On`, 3 interleaved rounds

XC response seconds (7 iterations, same energy to 1e-13): old 12.3 / 14.6 / 16.6, new 4.2 / 8.0 / 7.8 (AO cache plus
the kept kernel of the reference density): about 2x, every round.

### Grid construction

Becke weights in parallel: sucrose 7.6 -> 1.4 s (8 threads, n = 5 per variant above); gly15 (108 atoms, 1.12 M
points), one run each: 88.7 s -> 12.7 s at 8 threads. The O(N_atom^2) Becke product remains (shortcut comment in
grid.cpp); at gly15 size a neighbour cutoff is the next step.

### Thread scaling (indicative: one machine shared with two other sessions)

Sucrose PBE, 4 iterations, AO cache on, 2 interleaved rounds:

| threads | wall_run s | XC s (5 passes) | grid s |
|---|---|---|---|
| 1 | 72.0 / 121.3 | 22.6 / 28.2 | 7.7 / 8.2 |
| 8 | 9.5 / 9.8 | 2.72 / 2.75 | 0.86 / 0.92 |
| 24 | 24.3 / 35.7 | 8.6 / 10.1 | 1.35 / 1.12 |

8 threads: 8.3-10x on XC. 24 threads is slower than 8 here, for the whole process (RI-J and setup too), i.e. the
oversubscribed machine; old against new at 24 threads (3 interleaved rounds, XC s): old 6.5 / 4.8 / 3.5, new 5.2 /
5.1 / 2.6, grid old 10.0 / 9.0 / 4.3, new 0.9 / 0.9 / 0.7. Scaling beyond 8 threads must be re-measured idle.

Memory: peak commit of the sucrose PBE run 4.8-5.6 GB with the cache (AO cache 2.96 GB, RI tensor about 1.6 GB);
alanine cache 403 MB. The per-block response kernel adds 7 doubles per grid point (restricted GGA; sucrose 25 MB).

## Energy differences (pure reordering, no thresholds introduced)

Final SCF energies, new XC build minus (A)-only build, same options, grid 3, 8 threads (identical iteration counts):

| molecule | LDA | PBE | r2SCAN | B3LYP |
|---|---|---|---|---|
| water (7 it) | -2.1e-13 | -2.1e-13 | 1.4e-14 | 0 |
| alanine (16/16/15/14 it) | -4.5e-12 | 0 | -5.6e-12 | 1.1e-12 |
| sucrose (12/12/11/11 it) | -5.0e-12 | 5.6e-11 | -2.3e-11 | 2.1e-11 |
| methyl UKS (PBE 8 it, B3LYP 7 it) | | -5.7e-14 | | -8.0e-15 |

(default memory_mb 8000: AO cache on for water, alanine and methyl, off for sucrose.)

Every difference is below 1e-10 Eh (requirement for reordering: 1e-9). The 1-thread vs 8-thread and cached vs uncached
paths are bit-identical (E, Vxc and response for lda/pbe/r2scan, RKS and UKS: test `dft: AO cache and thread count do
not change E_xc, Vxc or the response`). The density-skip of 3. is exact by construction (libxc's own threshold).

## Needed from bite

- A per-block shell-pair envelope max_{r in block} |chi_mu(r) chi_nu(r)| (and with one gradient), rigorous, for the
  incremental-XC bound and for screening D blocks; the point_potential code already has the pair envelope.
- Optional: `ao_values` writing into a caller-given row stride (so a block's components could be packed with padding
  for aligned BLAS), and a variant returning only the value for the subset of functions significant above a threshold
  (a posteriori screening was measured not worth it for def2-SVP, see above, so low priority).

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

## (C) Incremental Vxc with a rigorous bound (issue #28, 2026-12-04)

What it does (`XC::evaluate(D, Vxc, incremental)`, called with `incremental = true` by `FockModel::build` on the SCF's
incremental iterations, i.e. the `incremental_fock` / `full_rebuild_every` schedule of J/K):

- The density, E_xc and the potential at the grid points (vrho, g = 2 vsigma grad rho, vtau, vlapl) are computed in
  full every pass, so E_xc of a given density is bit-identical to a full pass (test).
- Vxc = Vxc of the last pass + the change: per block, dv = v - vref (vref = the potential the stored Vxc holds for that
  block's points). A rigorous bound on what basis function m adds to any element of the block's change:
  |dV_mn| <= sum_p u_p b_m(p) b_n(p) <= q_m q_n, u_p = w_p (|dvrho| + 2 |dg|_1 + 1.5 |dvtau| + 8 |dvlapl|) (the factors
  of the assembly), b_m(p) = max over value and derivatives of |chi_m(p)|, and
  q_m^2 <= min(sum_p u_p max_p b_m^2, max_p u_p sum_p b_m^2) from two profiles per block computed once. Functions with
  q_m max_n q_n <= 1e-12 are left out of that block's dsyr2k (the kept AO columns are gathered when that saves at
  least a fifth of the product). A block where every function is left out is skipped and keeps its vref (its error is
  re-bounded next pass, nothing accumulates); in an updated block the left-out bound is accumulated per function.
- `XC::incremental_bound()` = 2 max_m (accumulated + current bound of m) bounds max |Vxc - exact Vxc|; once it exceeds
  1e-9 the next pass is full. Full passes also come from the SCF schedule (every 8 iterations, second order, SOSCF,
  confirmation and stability builds). Final code, 16 threads, RI, default convergence unless noted (probe print of
  the bound after every XC pass, not committed): it grows by about 1e-10 per incremental pass and the largest value
  before a full pass was 8.5e-10 (sucrose PBE), 8.0e-10 (sucrose r2SCAN), 4.4e-10 (alanine def2-TZVP B3LYP), 1.06e-9
  (gly15 PBE) and 1.09e-9 (sucrose PBE tight): the cap is checked before a pass, so one pass can end past 1e-9.
  Where compared (gly15 PBE, sucrose PBE tight), the probe build's energies equal the committed build's bit for bit.

Why the density side is not incremental: an error delta rho in the density enters E_xc at first order (sum_p w v delta
rho), an error in Vxc only through the converged density, i.e. at second order. A rigorous density-side screen at an
energy error of 1e-10 Eh per pass leaves 4e-14 Eh per block of sucrose, which only functions with |chi| ~ 1e-11 meet:
nothing to gain. Incremental Vxc therefore saves at most the assembly half of the XC work (density and assembly are
both 2 np nb^2 flops per pass).

Why not `bite::AOShellPairBounds` (BITE f3438fc): the quadrature only touches the grid points, so maxima over the
block's own points (from the AO values that are computed anyway) are rigorous for the integral and tighter than an
envelope over the enclosing box; and the envelope bounds the values only, while the GGA, meta-GGA and laplacian terms
need the derivatives.

Share of the assembly work (sum of np nk^2 over np nb^2) per XC pass, first version of the bound (Cauchy-Schwarz over
the points, no fifth rule), 8 threads: sucrose PBE 1, 1, 0.64, 0.61, 0.58, 0.53, 0.47, 0.43, 0.39, 1, 0.30, 0.27, 0.22
(bound at the end 6.3e-10); sucrose r2SCAN 0.66 to 0.26 from the fifth pass on; alanine def2-TZVP B3LYP 0.72 to 0.41.
That version read all AO values of a block once more per pass for the bound and once for the gather: on alanine TZVP
B3LYP it was no faster than main (assembly/density CPU ratio, below, 0.98x [0.92, 1.05]); the profile bound and the
fifth rule fixed that (1.12x [1.07, 1.16]; sucrose PBE 1.19x -> 1.26x; n = 4, `bench/results/2026-12-04_xc_incremental/ab_var*`).

### A/B (interleaved, fresh process per run, arm order alternating, n = 6 per arm)

A = main build (D:/Claude_SCF/build/win-clang-release, 9c28911), B = this branch; RI (def2-universal-jkfit), grid 3,
8 threads, memory_mb 100000 (AO cache on), default convergence. The machine was fully loaded by other sessions
(Windows CPU load 100 % before most runs), so absolute times swing by 2-5x between rounds. Mean +- 95 % t half-width;
ratios are geometric means of the per-round paired A/B ratios with 95 % t-intervals. "asm/dens" = CPU seconds of the
Vxc assembly over those of the density in the same run: the density work is the same in both arms, so this ratio
divides out most of the load and is the cleanest measure of the change.

| case | wall_run A / B s | A/B wall | XC A / B s | A/B XC | A/B assembly CPU | asm/dens A / B | A/B asm/dens |
|---|---|---|---|---|---|---|---|
| sucrose def2-SVP PBE | 20.0 +- 10.1 / 17.4 +- 7.7 | 1.13 [1.03, 1.24] | 12.2 / 10.0 | 1.18 [1.04, 1.33] | 1.31 [1.16, 1.47] | 0.853 / 0.695 | 1.23 [1.20, 1.25] |
| sucrose def2-SVP r2SCAN | 47.9 +- 13.7 / 40.6 +- 8.5 | 1.17 [0.97, 1.40] | 33.8 / 30.2 | 1.14 [1.01, 1.27] | 1.38 [1.25, 1.53] | 1.096 / 0.837 | 1.31 [1.29, 1.33] |
| alanine def2-TZVP B3LYP | 3.44 +- 0.57 / 3.73 +- 1.11 | 0.94 [0.83, 1.07] | 2.12 / 2.34 | 0.93 [0.79, 1.09] | 1.03 [0.90, 1.17] | 0.802 / 0.745 | 1.08 [1.06, 1.09] |

Energies (every run of an arm identical; iterations equal): sucrose PBE A -1295.4956561747601, B -1295.4956561747508
(+9.3e-12); sucrose r2SCAN A -1296.2777854057701, B -1296.2777854058456 (-7.6e-11; main itself moves by 3e-10 between
8 and 16 threads); alanine TZVP B3LYP A -323.84041738486439, B -323.8404173848603 (+4.1e-12).

Reading: the assembly is 1.2-1.4x faster on sucrose (where it is half of the XC time), so XC is 1.14-1.18x faster and
the PBE run 1.13x; on alanine def2-TZVP B3LYP the assembly gains 8 % of the density time, which is inside the noise of
the XC and wall times (no difference). Expected and found: the gain grows with the molecule (more functions far from a
block) and with the share of incremental iterations; it cannot exceed the assembly half of XC.

### Energies of the existing tests

Final energies, main build against this branch, same options and threads (`esweep.py`, `esweep_H.txt` there): water
def2-SVP RI with lda, pbe, blyp, b3lyp, pbe0, tpss, r2scan, scan-l, wb97x-v; direct J/K with tight convergence for pbe,
b3lyp, r2scan; UKS water cation for the same three; alanine def2-SVP with default and tight convergence: every
iteration count equal, max |dE| 3.6e-12 Eh (alanine B3LYP tight). The numbers printed by the `dft:` test cases differ
by at most 3e-13. The new test `dft: incremental Vxc has the same E_xc and stays within its bound` checks E_inc ==
E_full and max |Vinc - Vfull| <= bound (lda, pbe, r2scan, scan-l; RKS and UKS; water): measured errors 4e-16 to 7e-13
against bounds of 0 (nothing left out) to 1.1e-11.

After the review (final code: state only with `incremental_fock`, counted against the AO cache budget), main against
this branch, 16 threads, RI unless noted, same options (`bound_probe_and_sweep_final.txt` there): gly15 def2-SVP PBE
default +5.09e-10 Eh (14/14 iterations), tight +7.8e-11; sucrose PBE tight +6.1e-11; sucrose r2SCAN default -1.1e-11;
sucrose cation UKS r2SCAN tight -5.8e-11; alanine def2-TZVP B3LYP +5.1e-12; alanine def2-SVP wb97x-v tight -4.4e-12;
alanine scan-l direct tight +1.2e-12. Every iteration count is equal. The 5e-10 on gly15 at the default convergence
comes from the convergence path (at tight it is 8e-11), so the claim is < 1e-9 Eh, < 1e-10 at tight. New tests: the
fall-back to a full pass once the bound passes 1e-9 (water PBE, steps of 1e-7: after 436 passes), and SCF energies
with `incremental_fock` true against false (RI and stored J/K; RKS water PBE, UKS methyl r2SCAN; tolerance 1e-9 Eh,
measured <= 1.1e-13, equal iterations).

## Needed from bite

- (2026-12-04: not needed any more for incremental XC, see (C): the a posteriori maxima over the block's own points
  are tighter.) A per-block shell-pair envelope max_{r in block} |chi_mu(r) chi_nu(r)| (and with one gradient),
  rigorous, for screening D blocks; the point_potential code already has the pair envelope.
- Optional: `ao_values` writing into a caller-given row stride (so a block's components could be packed with padding
  for aligned BLAS), and a variant returning only the value for the subset of functions significant above a threshold
  (a posteriori screening was measured not worth it for def2-SVP, see above, so low priority).

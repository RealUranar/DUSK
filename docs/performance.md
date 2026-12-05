# DUSK performance report

The first section is the newest measurement (small-molecule fixed costs, 2026-12-05). Below it the cluster timing of 2026-12-01 and the older reports, kept as they were written, each with its date and commit.

## Small-molecule fixed costs and thread scaling (2026-12-05, issue #30, BITE f3438fc)

Question: where do small molecules spend the time that occ does not, and why does nothing gain beyond 8 threads?
`dusk_bench` (RI-JK, def2-universal-jkfit, grid 3, default convergence), Windows i9 machine, A = the main build
(`D:/Claude_SCF/build/win-clang-release`, 4e296a2), B = this branch; A and B alternated run by run, the arm order
flipped every round, n = 5 pairs per case, B/A = geometric mean of the paired ratios with a 95 % t-interval. The
machine was loaded by other agents' builds and tests the whole time (others' CPU share 97 % in a parallel log), so
runs at 8 and 16 threads competed for cores; see "Limits" below. Files, scripts and the raw CSVs (columns: round, case,
arm, then `dusk_bench --header`, in `header.txt`): `bench/results/2026-12-05_small_fixed_costs/`.

### What was slow

Per-section times of main at 16 threads, alanine def2-SVP HF (0.36 s in all): the SAD guess 0.09 s was the largest
part, then RI-K 0.09 s, the B tensor 0.04 s, RI-J 0.03 s, the Fock diagonalisation 0.02 s. The guess ran every atomic
SCF (tens of damped iterations each) integral-direct, one kind after the other, each with all threads on a 5 to 30
function problem. With DFT the `xc` section itself (allocating and freeing the block buffers of every XC call) took
0.11 to 0.26 s per run at every thread count (alanine, 14 to 17 iterations).

### Changes (B)

1. SAD guess (`src/guess/sad.cpp`): the atomic SCFs of the different kinds run in parallel, one thread each, with
   stored atomic integrals (over its share, integral-direct, never a file). In the measured B binary each worker got
   `memory_mb`/workers; after review the atoms together get 1/16 of `memory_mb` on top of the molecule's J/K builder
   (`dusk_bench` sets 100000 MB, so 6250 MB shared: every atom of these runs still stores its integrals, same timing).
2. XC (`src/dft/xc.cpp`): the block-triangle buffers of `over_blocks` are kept in the XC object across calls.
3. RI-K (`src/integrals/ri_jk.cpp`): Z and the per-thread K triangles are zeroed by the threads that fill them instead
   of serial fills before the parallel parts (same sums, same order).

### Results

Time per run (wall_total, whole process, s) and the exclusive time of the guess section. Medians of A and B; the
ratio is the paired one, so it can disagree with the ratio of the medians when one pair had a load spike.

| case | n | wall_total A / B (s) | B/A [95 %] | guess A / B (s) | B/A [95 %] | max abs dE (Eh) |
|---|---|---|---|---|---|---|
| alanine def2-svp hf 1 | 5 | 1.398 / 1.376 | 0.99 [0.95, 1.03] | 0.065 / 0.016 | 0.25 [0.22, 0.30] | 1.4e-12 |
| alanine def2-svp pbe 1 | 5 | 13.605 / 10.351 | 0.92 [0.72, 1.19] | 0.066 / 0.015 | 0.24 [0.20, 0.29] | 2.5e-12 |
| alanine def2-svp b3lyp 1 | 5 | 12.382 / 10.944 | 0.96 [0.83, 1.11] | 0.071 / 0.017 | 0.28 [0.17, 0.45] | 0.0e+00 |
| alanine def2-tzvp hf 1 | 5 | 3.300 / 3.950 | 0.96 [0.80, 1.16] | 0.501 / 0.122 | 0.22 [0.19, 0.27] | 1.5e-12 |
| alanine def2-tzvp pbe 1 | 5 | 31.113 / 29.628 | 0.94 [0.91, 0.97] | 0.496 / 0.119 | 0.25 [0.23, 0.28] | 1.1e-12 |
| alanine def2-tzvp b3lyp 1 | 5 | 36.206 / 38.936 | 0.99 [0.83, 1.19] | 0.534 / 0.110 | 0.20 [0.17, 0.24] | 2.7e-12 |
| alanine def2-svp hf 4 | 5 | 0.499 / 0.547 | 0.73 [0.50, 1.06] | 0.081 / 0.008 | 0.07 [0.03, 0.16] | 0.0e+00 |
| alanine def2-svp pbe 4 | 5 | 3.075 / 2.106 | 0.78 [0.70, 0.88] | 0.097 / 0.007 | 0.08 [0.05, 0.11] | 4.0e-13 |
| alanine def2-svp b3lyp 4 | 5 | 3.185 / 2.401 | 0.76 [0.60, 0.95] | 0.085 / 0.006 | 0.08 [0.05, 0.14] | 5.7e-14 |
| alanine def2-tzvp hf 4 | 5 | 1.754 / 1.488 | 0.92 [0.81, 1.04] | 0.255 / 0.046 | 0.18 [0.11, 0.28] | 1.3e-12 |
| alanine def2-tzvp pbe 4 | 5 | 8.622 / 8.057 | 0.88 [0.76, 1.03] | 0.254 / 0.045 | 0.16 [0.11, 0.23] | 1.2e-12 |
| alanine def2-tzvp b3lyp 4 | 5 | 8.773 / 8.020 | 0.94 [0.66, 1.33] | 0.214 / 0.047 | 0.22 [0.19, 0.24] | 6.5e-12 |
| alanine def2-svp hf 8 | 5 | 0.499 / 0.352 | 0.70 [0.47, 1.06] | 0.089 / 0.008 | 0.07 [0.04, 0.14] | 8.5e-13 |
| alanine def2-svp pbe 8 | 5 | 1.826 / 1.545 | 0.85 [0.78, 0.93] | 0.104 / 0.007 | 0.07 [0.06, 0.09] | 1.6e-12 |
| alanine def2-svp b3lyp 8 | 5 | 2.026 / 1.753 | 0.85 [0.77, 0.95] | 0.129 / 0.007 | 0.06 [0.03, 0.12] | 1.2e-12 |
| alanine def2-tzvp hf 8 | 5 | 1.365 / 1.075 | 0.83 [0.76, 0.90] | 0.191 / 0.044 | 0.24 [0.18, 0.33] | 5.7e-14 |
| alanine def2-tzvp pbe 8 | 5 | 5.400 / 4.631 | 0.89 [0.83, 0.96] | 0.190 / 0.050 | 0.31 [0.22, 0.43] | 3.0e-12 |
| alanine def2-tzvp b3lyp 8 | 5 | 5.831 / 5.168 | 0.86 [0.78, 0.95] | 0.173 / 0.048 | 0.30 [0.23, 0.39] | 3.6e-12 |
| alanine def2-svp hf 16 | 5 | 0.611 / 0.370 | 0.93 [0.38, 2.25] | 0.105 / 0.007 | 0.07 [0.04, 0.11] | 1.6e-12 |
| alanine def2-svp pbe 16 | 5 | 1.602 / 1.148 | 0.78 [0.61, 1.01] | 0.095 / 0.007 | 0.06 [0.02, 0.15] | 5.7e-14 |
| alanine def2-svp b3lyp 16 | 5 | 1.717 / 1.341 | 0.86 [0.63, 1.19] | 0.106 / 0.007 | 0.06 [0.02, 0.17] | 1.9e-12 |
| alanine def2-tzvp hf 16 | 5 | 1.411 / 1.107 | 1.01 [0.71, 1.42] | 0.255 / 0.053 | 0.15 [0.06, 0.36] | 2.1e-12 |
| alanine def2-tzvp pbe 16 | 5 | 4.280 / 3.250 | 0.86 [0.73, 1.02] | 0.177 / 0.048 | 0.13 [0.04, 0.46] | 1.8e-12 |
| alanine def2-tzvp b3lyp 16 | 5 | 4.454 / 4.046 | 0.84 [0.74, 0.95] | 0.230 / 0.047 | 0.17 [0.09, 0.33] | 0.0e+00 |
| sucrose def2-svp hf 1 | 5 | 76.296 / 78.401 | 1.00 [0.87, 1.16] | 0.074 / 0.032 | 0.49 [0.37, 0.65] | 2.4e-11 |
| sucrose def2-svp hf 4 | 5 | 41.545 / 28.120 | 0.95 [0.58, 1.57] | 0.133 / 0.015 | 0.09 [0.01, 0.61] | 4.1e-11 |
| sucrose def2-svp hf 8 | 5 | 54.057 / 23.842 | 0.75 [0.38, 1.46] | 5.148 / 0.033 | 0.03 [0.00, 0.28] | 1.8e-11 |
| sucrose def2-svp hf 16 | 5 | 13.558 / 26.808 | 1.32 [0.80, 2.18] | 0.217 / 0.043 | 0.17 [0.04, 0.83] | 3.4e-11 |

Pooled over the 24 alanine cases (120 pairs; 80 for the DFT and RI-K sections; normal interval, `pool.py`):

| quantity | B/A [95 %] |
|---|---|
| wall_total | 0.872 [0.838, 0.908] |
| guess (exclusive) | 0.140 [0.123, 0.159] |
| xc (exclusive: the buffer allocation) | 0.055 [0.052, 0.058] |
| xc_blocks | 0.938 [0.911, 0.967] |
| ri_k_dgemm (now with the zeroing of Z) | 0.875 [0.835, 0.917] |
| ri_k_dsyrk (now with the zeroing of the K triangles) | 1.049 [0.993, 1.108] |
| ri_k (exclusive) | 0.959 [0.932, 0.987] |
| ri_j (code unchanged: control) | 1.005 [0.949, 1.063] |
| fock_diag (code unchanged: control) | 0.933 [0.884, 0.986] |

Two sections whose code is the same in A and B are the controls: ri_j shows no difference, fock_diag moved by 7 %
with an interval that excludes 1. So in this loaded sitting unchanged code shifted by up to about 7 %, and the pooled
normal intervals understate the run-to-run and load bias: wall-time differences below about 10 % are not
distinguishable from load or order effects.

Headline: the guess is no longer the largest part of a small run. Per basis: about 4x faster at 1 thread
(B/A 0.20 to 0.28); at 8 to 16 threads about 15x for def2-SVP (0.06 to 0.08) and 3 to 8x for def2-TZVP (0.13 to 0.31);
sucrose def2-SVP 2x at 1 thread, 6x at 16. Alanine runs are 13 % faster on average (0.87 [0.84, 0.91]), 11 to 17 % in
the five 8-thread cases whose intervals exclude 1; that is close to the 7 % shift of the control above, so only
the guess and xc gains (factors, not percent) are firm. Sucrose: no difference in wall time at any thread count (the guess is 0.1 % of it); its 8- and 16-thread
rows are dominated by load (see "Limits"). Energies: all within 4.1e-11 Eh of main (sucrose; alanine 6.5e-12),
the scale of the convergence threshold, since the stored atomic integrals give the same atomic densities to round-off.
B also carried a fourth change, the grid bisection as OpenMP tasks and the block copy in parallel loops: grid_build
B/A 1.000 [0.927, 1.078] pooled over the 16 DFT cases (80 pairs), so it was not taken (`git show cd1668d -- src/dft/grid.cpp`).

### Thread scaling and what was not changed

After the change, alanine HF stops gaining at 8 threads (def2-SVP 0.35 s at 8, 0.37 at 16; def2-TZVP 1.08 and 1.11 s);
DFT still gains from 8 to 16 threads in `xc_blocks` (def2-SVP PBE 1.17 -> 0.79 s), the rest does not. Medians of B at
16 threads, alanine def2-SVP HF: RI-K 0.11 s (dgemm 0.055, dsyrk 0.036, rest 0.018), B tensor 0.053, RI-J 0.043, Fock
diagonalisation 0.032, fitter 0.029, one-electron 0.018: no section above a third of the run, each a few ms per call.

- RI-J (`coulomb_rows`): two dgemv over B per call, already threaded by MKL. Sucrose def2-SVP (432 functions, 2143
  auxiliary, working set 1.65 GB, nearly all of it B): 2.4 s at 1 thread and 0.76 s at 16 for about 12 calls (main,
  medians of this run), i.e. about 0.06 s per call for twice the tensor: roughly 50 GB/s, the memory bandwidth of the
  machine. More threads cannot help; less data can (`ri_single_precision` halves B).
- Fock diagonalisation: dsyevd runs on one thread below 1000 functions (`kSerialDim`, `src/core/linalg.cpp`).
  Threaded MKL dsyevd measured again (same B binary, `DUSK_SERIAL_DENSE=0` against the default, interleaved, n = 5):
  fock_diag B/A 3.98 [1.52, 10.41] alanine def2-SVP 16 threads, 8.17 [1.99, 33.53] def2-TZVP 16 threads, 5.91
  [0.97, 35.89] def2-TZVP 8 threads, 7.36 [2.55, 21.23] sucrose 16 threads (`ab2_eig.csv`): threaded is slower, the
  serial default stays. dsyevr in place of dsyevd (a build of the earlier part of this work, not kept; `evr_earlier_run.csv`):
  fock_diag 1.19 [1.01, 1.40] alanine def2-TZVP, 1.23 [0.68, 2.20] def2-SVP, 1.09 [0.96, 1.25] sucrose, 16 threads:
  no gain.
- SAD caching across SCF objects: the guess is now 7 to 50 ms; not worth a cache.

### Limits

- The 8- and 16-thread runs shared the 32 cores with other agents' jobs. Sections whose code is the same in A and B
  moved with the load: in the sucrose 16-thread pairs, RI-J 1.31 [1.05, 1.64] and the fitter 0.6 -> 3.8 s (median), so
  those rows, and any thread-scaling statement above 8 threads from this run, are not interpretable. A quiet-node run
  (cluster, `bench/cluster_time.sbatch`) is open.
- The guess column is the exclusive time of the `guess` section; in A the atoms' J/K builds may also have been booked
  to other sections. wall_total is the number to trust.
- The B binary of the tables still had the grid change of the paragraph above; HF runs do not build a grid, and the
  grid build showed no difference, so the DFT totals stand for the final code within their intervals.
## MP2, MPn and coupled cluster: speed (2026-12-05, issue #12, BITE f3438fc)

A = main 4ccd8a4 (with the `dusk_post` of this branch, so that it can run `mpn`), B = b9f8a1f. Windows, 32 cores,
`bench/ab_post.py`: per thread count and round each case runs once with A and once with B in its own process, the order
alternating by round; `OMP_NUM_THREADS` = `MKL_NUM_THREADS` = the thread count. Speed-up = geometric mean of the paired
ratios A/B, 95 % t-interval, n = 5 pairs. Other agents built and tested on the machine the whole time (CPU at 100 %
during the 1-thread and the second 8-thread sitting), so the absolute times are of a loaded machine: 8 and 16 threads
are often not faster than 1, and the 16-thread intervals are wide. Raw lines, summary and stage timers:
`bench/results/2026-12-05_post_ab/` (`python bench/stages_post.py raw.jsonl <threads>` prints the stages). def2-SVP
unless noted; CCSD(T) "+ density" = CCSD, (T), Lambda and the unrelaxed density; no frozen core.

| case (basis functions) | threads | A s | B s | A/B [95 %] | peak MB A / B |
|---|---|---|---|---|---|
| MP2 relaxed density, benzene (114) | 1 | 7.35 | 3.11 | **2.38** [2.33, 2.44] | 2928 / 1876 |
| | 8 | 5.07 | 1.16 | **4.19** [3.93, 4.46] | 2931 / 1880 |
| | 16 | 7.78 | 1.64 | **4.70** [3.75, 5.89] | 2940 / 1887 |
| MP3 + density, water dimer (48) | 1 | 2.18 | 2.05 | 1.06 [1.04, 1.08] | 1188 / 1206 |
| | 8 | 1.05 | 0.92 | 1.16 [1.09, 1.24] | 1204 / 1222 |
| | 16 | 1.44 | 1.19 | 1.18 [1.11, 1.25] | 1385 / 1402 |
| MP4, water dimer (48) | 1 | 17.04 | 7.31 | **2.33** [2.32, 2.35] | 1338 / 1395 |
| | 8 | 15.92 | 2.91 | **6.35** [4.50, 8.97] | 1353 / 1510 |
| | 16 | 24.48 | 3.92 | **6.21** [5.54, 6.95] | 1534 / 1805 |
| CCSD(T) + density, CH3CHO (62) | 1 | 7.88 | 5.22 | **1.51** [1.50, 1.52] | 378 / 370 |
| | 8 | 5.02 | 2.31 | **2.23** [1.97, 2.53] | 399 / 381 |
| | 16 | 6.87 | 2.87 | 2.28 [0.73, 7.19]: no difference resolved | 390 / 382 |
| CCSD(T) energy, benzene (114) | 8 | 43.58 | 31.43 | **1.52** [1.17, 1.99] | 2987 / 3373 |
| UHF CCSD(T) + density, CH3 def2-TZVP (49) | 1 | 2.42 | 1.79 | **1.34** [1.32, 1.36] | 310 / 310 |
| | 8 | 2.08 | 1.41 | **1.57** [1.46, 1.68] | 314 / 314 |
| | 16 | 2.58 | 1.66 | **1.92** [1.13, 3.27] | 318 / 318 |
| UHF CCSD(T) + density, allyl (67) | 8 | 38.34 | 16.25 | **2.07** [1.69, 2.52] | 1800 / 1837 |
| | 16 | 36.71 | 15.58 | **2.89** [1.36, 6.14] | 1790 / 1828 |
| under a memory limit (`BENCH_MEMORY_MB`, post-HF only): | | | | | |
| MP2 relaxed, benzene, 100 MB: (pq\|jb) blocks on disk | 8 | 9.14 | 6.15 | **1.48** [1.45, 1.51] | 377 / 377 |
| CCSD(T) + density, CH3CHO, 10 MB: (ac\|bd), (ia\|bc) on disk | 8 | 6.90 | 4.65 | **1.48** [1.45, 1.50] | 265 / 266 |
| UHF CCSD(T) + density, CH3, 20 MB: blocks streamed | 8 | 6.41 | 6.12 | **1.05** [1.04, 1.05] | 152 / 153 |

After the review (B = 2bc2a3c: `memory_mb` caps the threads of the (T) gradient, the MP2 Lagrangian holds one
reordered amplitude copy instead of two), a second sitting with the same A, 8 threads, n = 5 pairs,
`bench/results/2026-12-05_post_ab_r2/`. "(T) density" = flag `T`: CCSD(T) with the (T) part of the density, the
path whose (T) gradient is now threaded (the "+ density" rows above use the Lambda density only):

| case (basis functions) | threads | A s | B s | A/B [95 %] | peak MB A / B |
|---|---|---|---|---|---|
| CCSD(T) (T) density, CH3CHO (62) | 8 | 388.40 | 116.66 | **3.37** [3.24, 3.51] | 5682 / 5871 |
| CCSD(T) (T) density, water dimer (48), `memory_mb` 1 | 8 | 90.85 | 58.28 | **1.54** [1.50, 1.58] | 2222 / 2295 |
| MP2 relaxed density, benzene (114) | 8 | 4.70 | 1.14 | **4.10** [3.99, 4.22] | 2932 / 1880 |
| MP2 relaxed, benzene, 100 MB | 8 | 9.05 | 6.16 | **1.47** [1.45, 1.48] | 377 / 377 |

At `memory_mb` 1 (below what `cc()` already holds) the (T) gradient now runs on one thread and holds no copy of the
derivatives; at the default 8000 MB it takes all threads. Single runs of the water dimer (8 threads, n = 1 each,
`(T)` stage timer / process peak): A 71 s / 2223 MB at 1 MB and 73 s / 2229 MB at 8000 MB; b9f8a1f 17 s / 2302 MB
and 17 s / 2309 MB (the limit changed nothing); 2bc2a3c 47 s / 2295 MB and 17 s / 2309 MB. The process peak of these
runs falls outside the (T) phase, so it does not show the per-thread copies; the remaining +73 MB against A is
there at one thread as well (the buffer pool, see below). The MP2 rows did not change against b9f8a1f (4.19 and 1.48
in the first sitting). Not measured: the canonical (T) density (`triples_semicanonical = false`), now threaded as far
as `memory_mb` allows (before the fix always one thread), and the relaxed CCSD(T) density (integral derivatives per
thread), which `bench_post` cannot run; both are covered by the tests.

Same results: in every pair the printed energies (14 digits) and the density checksum of A and B differ by at most
1.0e-12 (mostly 0); the tests below pass. Not run: allyl and benzene CCSD(T) at 1 thread (several minutes per arm),
water trimer.

Where the time went (A, 8 threads, medians of the stage timers) and what was done:
- Tensor permutations (`t_tn_permute`) were the largest single cost of coupled cluster: allyl 14.8 of 38.3 s, CH3CHO
  1.9 of 5.0 s, benzene 8.4 of 43.6 s. Most of it were fresh multi-MB buffers, which Windows hands out zeroed one 4 KB
  page fault at a time, made again in every iteration, and the element-wise transpose when the last axis moves. Now:
  a buffer pool for the tape's tensors inside `cc()` and `mpn()` (`tn::PoolScope`, `src/post/tape.hpp`), a tiled 2-D
  transpose in `tn::permute`, and the reverse pass skips derivatives of nodes that depend on the integrals only
  (`t_tn_backward` allyl 4.5 -> 0.8 s, the pool included). Permutations B: allyl 2.2 s, CH3CHO 0.3 s, benzene 2.1 s.
- The closed-shell particle-particle ladder (one dgemm with the whole (ac|bd), o^2 v^4) was the largest dgemm of the
  CCSD iterations; it now uses the parts of (ac|bd) symmetric and antisymmetric in (c, d) (`vvvv_packed` in
  `src/post/cc_rhf.cpp`): half the flops and half the memory of the stored block (in-memory route only; the disk
  route is unchanged). Benzene CCSD iterations (`s_cc_amplitudes`) 26.2 -> 14.3 s.
- MP4 triples and the CCSD(T) density in spin orbitals (`src/post/cc.cpp`): the (T) energy and gradient loops ran on
  one thread (MP4 water dimer 17 s at 1 thread, 16 s at 8). Now threaded over the occupied triples with dgemm straight
  into the sums and P(a/bc) applied once per triple; the t3 t3 density blocks in `mpn.cpp` by dgemm. Every thread
  after the first holds its own copy of the derivatives (o^2 v^2, relaxed also o v^3): in `cc()` only as many threads
  as `memory_mb` leaves room for (one when nothing is left), in `mpn()` all (it has no memory limit).
- MP2: the density, the Lagrangian and the transformation. A spent 3.6 of 5.1 s (8 threads) outside the timed
  integral steps, mostly in plain loops (density, Lagrangian; the Z-vector had no timer in A, 0.26 s in B); the loops
  are dgemm now (B: amplitudes, density, Lagrangian and Z-vector 0.34 s together, round 1). `transform_eri` contracts the
  cheaper index pair first (MP2's (pq|jb): about four times fewer flops; `t_post_transform` 1.04 -> 0.39 s); the
  process peak went from 2.9 to 1.9 GB.
- Under a memory limit the disk reads (`t_post_mo_block_disk`) and the integral passes did not change, so the gain is
  only that of the in-memory work around them (UHF CH3 at 20 MB: 1.05).

What is left (B, 8 threads):
- Benzene CCSD(T): (T) 14.7 of 31.4 s, unchanged. It is already dgemm-bound (closed-shell Rendell-Lee-Komornicki, one
  i <= j <= k triple per task, two dgemm per permutation): about 1.4e12 flops by a count by hand. Faster only with
  fewer flops or a less loaded machine.
- UHF allyl: dgemm 6.4 of 16.3 s, permutations 2.2 s, (T) 2.4 s; the spin-block chain is still ordered for
  spin-orbital tensors (see the spin-block notes in `docs/HANDOVER.md`).
- MP3: 1.06 to 1.18, dominated by dgemm (`t_tn_gemm` 0.4 of 0.9 s) on tensors this small.
- Memory-limited routes: the disk passes themselves (MP2 benzene at 100 MB: 4.7 of 6.2 s in `post_mo_block_disk`,
  one integral pass per block; UHF CH3 at 20 MB: 3.0 of 6.1 s integrals and 2.0 s streaming). Several blocks per BITE
  pass would be the next step.
- Peak memory grew in some cases: benzene CCSD(T) 2987 -> 3373 MB, MP4 water dimer 1338 -> 1395 MB (1 thread) and
  1534 -> 1805 MB (16 threads): the buffer pool keeps freed tensors until the call ends, and the threaded (T) holds
  per-thread work arrays. The pool is not counted against `memory_mb`; the per-thread copies of the (T) gradient are,
  in `cc()` (since 2bc2a3c), not in `mpn()`. The memory-limited runs above did not grow, except the (T)-density water
  dimer at 1 MB (+73 MB, also at one thread, so the pool). Not measured which of the two dominates elsewhere.

## CCSD(T) density: triples kept for the occupied block (2026-12-04, issue #46 follow-up, BITE f3438fc)

The occupied-occupied block of the invariant (T) density (`triples_density`) needs, per pair j<k, the t and z of all
triples (i, j, k). Before: recomputed in a second pass, three times per triple. Now: t and z kept from the energy loop
(2 v^3 doubles per occupied triple i<j<k in spin orbitals) when they fit `memory_mb` less what the path holds (8 nso^4 bytes at the time of this timing; since then counted from
the live tensors), else the old
pass. Same numbers: e_t and the density checksum identical in every pair below, the test "cc: triples density with
the triples kept equals the recomputed one" 1.5e-21. `dusk_post ... cc <nfc> new T`, Windows, 8 threads
(`OMP_NUM_THREADS` = `MKL_NUM_THREADS` = 8), BENCH_MEMORY_MB 16000, old (9c28911) and new binaries alternated, n = 5
pairs each, ratios new/old per pair with a 95 % t-interval. The machine was fully loaded by other agents' tests the
whole time (CPU 100 %), so the intervals are wide; files in `bench/results/2026-12-04_t_density_keep/`.

| Case | s_cc_triples old -> new (median) | triples new/old | wall new/old | peak memory |
|---|---|---|---|---|
| water dimer cc-pVDZ, 2 frozen (o 16, v 76 spin orbitals; (T) is 70 % of the old run) | 150 -> 81 s | 0.57 [0.34, 0.79] | 0.68 [0.45, 0.91] | 1.6 -> 4.9 GB |
| water cc-pVDZ (o 10, v 38) | 4.5 -> 2.0 s | 0.50 [0.42, 0.58] | 0.78 [0.69, 0.87] | 154 -> 208 MB |

The expected ratio from the work count is about 4/7 (the energy loop with its gradient products costs about four
C/V constructions per triple, the old pass three more). Amplitudes: no difference (1.00 [0.78, 1.22], 1.19 [0.77,
1.61]). The kept triples cost memory: 2 o^3 v^3 / 6 doubles (3.9 GB = 3.66 GiB for the dimer); when they do not fit, nothing is
faster than before.

## Memory limits (2026-12-03, branch `claude/memory-limits-9fa714`, BITE f3438fc)

AKL007 head node (2 x Xeon 8160; others' load about 5, so a head-node run, not a quiet node; Lukas: "just do the work on
the main node" for the night), 23 threads pinned to one socket, one process per run, n = 5 rounds, A and B interleaved
(order alternating). Ratios are paired by round, mean with the half-width of the 95 % t-interval. Scratch files on
`/home.old/lukas/dusk-scratch` (local XFS; not the NFS home). Script, raw lines and table: `bench/results/
2026-12-03_memory_limits/` (`memlimit2.sbatch`, `memlimit_scf.sbatch`, `memlimit_stored.sbatch`, `summary.py`,
`runs-head*.txt`). Peak memory is the process peak, the SCF included (it runs at the default memory_mb in the post-HF
cases), so it hides the post-HF savings.

Default memory_mb, main f51d3a4 (A) against the branch at d109f27 (B), def2-SVP:

| case | A s | B s | B / A | energies |
|---|---|---|---|---|
| MP2 relaxed, alanine (frozen core 6) | 19.74 +- 0.90 | 11.06 +- 0.29 | **0.561 +- 0.029** | equal (all printed digits) |
| CCSD(T) + density, butane (fc 4) | 14.96 +- 0.26 | 14.91 +- 0.15 | 0.996 +- 0.019: no difference | equal |
| UHF CCSD(T), propane triplet (fc 3) | 15.04 +- 0.19 | 15.06 +- 0.28 | 1.001 +- 0.008: no difference | equal |
| HF integral-direct, sucrose | 37.74 +- 0.56 | 37.06 +- 0.68 | 0.982 +- 0.030: no difference | equal |

MP2 is faster because its CPHF now uses AO J/K builds instead of contracting the stored MO integrals.

Under a memory limit (branch only; reference = everything in memory):

| case (memory_mb) | route | time / reference | peak MB | energy |
|---|---|---|---|---|
| MP2 relaxed alanine (150, post-HF only) | (pq\|jb) blocks on disk | 0.992 +- 0.052: no difference | 501 vs 3560 | identical; density checksum 1.0e-12 of 54.4 |
| CCSD(T) + density butane (800) | per-block integrals, (ac\|bd) on disk | 1.762 +- 0.007; after cycle 6: 1.591 +- 0.055 | 2120 vs 2419 | equal |
| CCSD(T) + density butane (450) | (ia\|bc) on disk too | 2.792 +- 0.021; after cycle 6: 2.134 +- 0.075; fused reads: 1.437 +- 0.062 | 1672 vs 2419 | equal |
| HF RI-JK sucrose (1000) | Never: B recomputed, K exact (> 2 passes) | 7.36 +- 0.10 | 859 vs 2133 | RI-J + exact K, 1.5e-3 Eh off RI |
| | Always: B on disk | 3.78 +- 0.05 | 1015 | RI-K (1.1e-12) |
| | Auto (after the fix below) | 3.79 +- 0.05 | 1017 | RI-K (1.1e-12) |
| HF stored sucrose (1000; 14.5 GB tensor) | Never: integral-direct | 3.46 +- 0.06 | 834 vs 14923 | equal (4e-12) |
| | Always: streamed from disk | 2.74 +- 0.11 | 1058 | identical |
| | Auto (after the fix below; runs-head6) | 3.22 +- 0.19 (Always 2.69 +- 0.07, Never 3.41 +- 0.03 in that run) | 1092 | identical |

The first run of these arms (d109f27) showed the Auto rule as the worst arm in both SCF cases: RI 7.57 +- 0.04 (it
dropped the disk and the exact K took over, so the timing also changed the method and the energy by 1.5e-3 Eh), stored
5.12 +- 0.20 (it decided on the first build, a guess density, where the direct build took 0.54 s against 3.6 s later).
Cycle 6 (runs-head7): (ac|bd) is reordered once into a file of [a][b][c][d] rows, so every application is one dgemm per
batch (the per-row reordering was most of `t_cc_vvvv`: 9.1 s -> 7.1 s, the rest is reading 500 MB from the page cache
about 60 times); (T) over ovvv on disk takes occupied blocks of at least (24 threads)^(1/3) (with one or two orbitals per
block most threads were idle: 6.3 s -> 2.1 s, in memory 1.8 s).
Benchmark 6 (runs-head8, `memlimit_fuse.sbatch`): (ia|bc) on disk read once per residual and once per Lambda backward
pass (`Tape::ein_streamed`) instead of six times: butane CCSD(T) + density at memory_mb 450, 55dbde0 against 6d76cf3 in
the same sitting **0.848 +- 0.003**; against everything in memory 1.437 +- 0.062 (was 1.694 +- 0.074 in that run;
2.13 in runs-head7, a busier node). Energies equal.
Benchmark 7 (runs-head9, `memlimit_uhf.sbatch`; the node got busier during the run, so wide intervals, ratios paired):
- DIIS history on disk (91935df) against 55dbde0, butane at 450: 1.047 +- 0.032 of the time (a small cost), peak
  1644 -> 1452 MB (the peak includes the SCF at the default memory_mb).
- UHF CCSD(T) propane triplet (fc 3), new build, against everything in memory (17.8 s, peak 2309 MB): memory_mb 1600
  (per-block route, <ab||cd> streamed) 2.65 +- 0.24, peak 1918 MB; memory_mb 900 (ovvv, vovv, vvvo streamed too)
  3.46 +- 0.43, peak 1554 MB. Energies equal. Where the time goes (round 3): the per-block route's integral passes
  (`t_post_mo_eri` 14 s at 1600; at 900 `mo_eri` 9 s + `post_mo_block_disk` 15 s, one integral pass per row block)
  and `t_tn_streamed` 13 / 18 s, mostly the per-slice reordering on one thread (threaded afterwards, benchmark 8).
Benchmark 8 (runs-head10, `memlimit_uhf2.sbatch`): the streamed UHF slices reordered on all threads, against 91935df in
the same sitting, n = 5: memory_mb 1600 **0.887 +- 0.046** (`t_tn_streamed` 14.2 -> 9.6 s), 900 **0.930 +- 0.038**
(21.4 -> 16.2 s). Energies equal. Still open: one integral pass per UHF block or row block on the per-block route
(would need several blocks per pass from BITE).

Fixed: with a usable disk K stays RI-K (the spill choice never changes the result; the exact K only without a usable
disk, by memory, as before); the stored rule decides on the second build. Its remaining cost against Always is the one
measuring direct build per run (about 5 s here); deciding on both of the first two builds cost the same (3.21 +- 0.11).

## Cluster timing of 2026-12-01 (DUSK 530aece, BITE 78931c4)

### Setup

- Slurm job 1995583, one exclusive AKL007 compute node (AKL043), 2.49 h in one sitting.
- DUSK `main` at 530aece, BITE 78931c4 (head of the BITE branch `codex/open-issues`). RelWithDebInfo, clang, MKL, Intel OpenMP.
- Driver `bench/bench_loop.py`: 79 cases, case order shuffled in every round, a fresh process per run. A case is converged at 5 or more runs and a 95 % t half-width of at most 2 % of the mean (at most 0.02 s for means under 1 s). A converged case leaves the later rounds.
- 76 of 79 cases converged. The other three failed (see the anomalies below); they have no numbers.
- Time in the tables: wall of the SCF run (`wall_run` of `dusk_bench`) for SCF cases, wall of the post step for post cases. Setup, basis and integral set-up are not in it.
- SCF cases use `dusk_bench` with the default convergence, grid level 3, `memory_mb` 100000, def2-universal-jkfit for RI. 23 threads unless the table says otherwise.
- n = number of runs, mean and 95 % half-width (Student t) over those n runs. Peak MB = largest peak working set over the runs.
- Files: `bench/results/2026-12-01_cluster_bite-78931c4/` (`summary.md` is the driver's own table with energies and iterations, `times.csv` one line per run, `raw.csv` the full program line per run, `bench_loop.py` and `bench_full.sbatch` as run). How to repeat it: `bench/README.md`.
- Ratios and speedups: a difference is quoted only when the 95 % intervals of the two means do not overlap, otherwise the table says "no difference". Uncertainties of ratios are propagated roughly, relative half-widths added in quadrature. That treats the two means as independent and ignores that a t half-width at n = 5 is itself uncertain.
- One sitting, interleaved rounds, so the rows of one table can be compared with each other. They are not comparable with the Windows numbers below (other machine, other commit).

### Results

#### Table 1. RI-JK, 23 threads: molecule, basis, functional

| molecule | basis | method | n | mean s | CI half-width s | peak MB | iterations |
|---|---|---|---|---|---|---|---|
| water | def2-svp | HF | 5 | 0.024 | 0.001 | 57 | 9 |
| water | def2-svp | PBE | 5 | 0.050 | 0.001 | 102 | 7 |
| water | def2-svp | B3LYP | 5 | 0.056 | 0.006 | 114 | 7 |
| water | def2-svp | r2SCAN | 5 | 0.061 | 0.001 | 110 | 7 |
| water | def2-svp | wB97X | 5 | 0.057 | 0.001 | 126 | 8 |
| alanine | def2-svp | HF | 5 | 0.216 | 0.002 | 310 | 11 |
| alanine | def2-svp | PBE | 5 | 0.531 | 0.006 | 666 | 16 |
| alanine | def2-svp | B3LYP | 5 | 0.642 | 0.005 | 815 | 14 |
| alanine | def2-svp | r2SCAN | 5 | 0.959 | 0.017 | 662 | 15 |
| alanine | def2-svp | wB97X | 5 | 0.654 | 0.004 | 872 | 12 |
| sucrose | def2-svp | HF | 5 | 5.848 | 0.051 | 2131 | 10 |
| sucrose | def2-svp | PBE | 5 | 6.145 | 0.022 | 5024 | 12 |
| sucrose | def2-svp | B3LYP | 5 | 10.412 | 0.023 | 5376 | 11 |
| sucrose | def2-svp | r2SCAN | 5 | 13.219 | 0.029 | 5046 | 11 |
| sucrose | def2-svp | wB97X | 5 | 16.141 | 0.084 | 7024 | 11 |
| gly15 | def2-svp | HF | 5 | 93.466 | 0.780 | 7602 | 12 |
| gly15 | def2-svp | PBE | 5 | 20.241 | 0.045 | 12590 | 14 |
| gly15 | def2-svp | B3LYP | 5 | 99.989 | 0.388 | 13181 | 12 |
| gly15 | def2-svp | r2SCAN | 5 | 29.345 | 0.081 | 12651 | 13 |
| gly15 | def2-svp | wB97X | 5 | 200.2 | 0.767 | 19943 | 12 |
| water | def2-tzvp | HF | 5 | 0.046 | 0.002 | 108 | 8 |
| water | def2-tzvp | PBE | 5 | 0.077 | 0.003 | 147 | 7 |
| water | def2-tzvp | B3LYP | 5 | 0.084 | 0.002 | 190 | 8 |
| water | def2-tzvp | r2SCAN | 5 | 0.099 | 0.002 | 166 | 7 |
| water | def2-tzvp | wB97X | 5 | 0.089 | 0.001 | 203 | 8 |
| alanine | def2-tzvp | HF | 5 | 0.551 | 0.003 | 496 | 11 |
| alanine | def2-tzvp | PBE | 5 | 1.417 | 0.009 | 1242 | 17 |
| alanine | def2-tzvp | B3LYP | 5 | 1.625 | 0.009 | 1453 | 14 |
| alanine | def2-tzvp | r2SCAN | 5 | 37.390 | 0.092 | 1365 | 9 |
| alanine | def2-tzvp | wB97X | 5 | 1.681 | 0.004 | 1613 | 12 |
| sucrose | def2-tzvp | HF | 5 | 21.786 | 0.069 | 5782 | 11 |
| sucrose | def2-tzvp | PBE | 5 | 22.474 | 0.083 | 11391 | 13 |
| sucrose | def2-tzvp | B3LYP | 5 | 37.589 | 0.322 | 11841 | 12 |
| sucrose | def2-tzvp | r2SCAN | 5 | 48.231 | 0.118 | 11435 | 12 |
| sucrose | def2-tzvp | wB97X | 5 | 57.171 | 0.277 | 16870 | 12 |

#### Table 2. Direct, stored and RI, 23 threads (HF, PBE, B3LYP)

`x direct` = time(direct) / time(this row), with the uncertainty propagated in quadrature from the two relative half-widths (a rough propagation). It is quoted only when the 95 % intervals of the two means do not overlap. RI rows use def2-universal-jkfit, so their energies differ from direct and stored by about 1e-4 to 1e-3 Eh (the RI error).

| molecule | basis | method | JK | n | mean s | CI half-width s | peak MB | x direct |
|---|---|---|---|---|---|---|---|---|
| water | def2-svp | HF | direct | 5 | 0.025 | 0.000 | 12 | - |
| water | def2-svp | HF | stored | 5 | 0.023 | 0.001 | 12 | 1.09 +- 0.05 |
| water | def2-svp | HF | ri | 5 | 0.024 | 0.001 | 57 | no difference |
| water | def2-svp | PBE | direct | 5 | 0.050 | 0.002 | 93 | - |
| water | def2-svp | PBE | stored | 5 | 0.048 | 0.001 | 86 | no difference |
| water | def2-svp | PBE | ri | 5 | 0.050 | 0.001 | 102 | no difference |
| water | def2-svp | B3LYP | direct | 5 | 0.055 | 0.001 | 90 | - |
| water | def2-svp | B3LYP | stored | 5 | 0.051 | 0.002 | 86 | 1.08 +- 0.05 |
| water | def2-svp | B3LYP | ri | 5 | 0.056 | 0.006 | 114 | no difference |
| water | def2-tzvp | HF | direct | 5 | 0.062 | 0.002 | 14 | - |
| water | def2-tzvp | HF | stored | 5 | 0.045 | 0.002 | 18 | 1.38 +- 0.08 |
| water | def2-tzvp | HF | ri | 5 | 0.046 | 0.002 | 108 | 1.35 +- 0.07 |
| water | def2-tzvp | PBE | direct | 5 | 0.090 | 0.002 | 119 | - |
| water | def2-tzvp | PBE | stored | 5 | 0.076 | 0.003 | 122 | 1.18 +- 0.05 |
| water | def2-tzvp | PBE | ri | 5 | 0.077 | 0.003 | 147 | 1.17 +- 0.05 |
| water | def2-tzvp | B3LYP | direct | 5 | 0.108 | 0.003 | 117 | - |
| water | def2-tzvp | B3LYP | stored | 5 | 0.087 | 0.002 | 120 | 1.24 +- 0.04 |
| water | def2-tzvp | B3LYP | ri | 5 | 0.084 | 0.002 | 190 | 1.29 +- 0.05 |
| alanine | def2-svp | HF | direct | 19 | 0.920 | 0.020 | 45 | - |
| alanine | def2-svp | HF | stored | 5 | 0.266 | 0.002 | 221 | 3.46 +- 0.08 |
| alanine | def2-svp | HF | ri | 5 | 0.216 | 0.002 | 310 | 4.26 +- 0.10 |
| alanine | def2-svp | PBE | direct | 6 | 1.504 | 0.029 | 566 | - |
| alanine | def2-svp | PBE | stored | 5 | 0.634 | 0.008 | 716 | 2.37 +- 0.05 |
| alanine | def2-svp | PBE | ri | 5 | 0.531 | 0.006 | 666 | 2.83 +- 0.06 |
| alanine | def2-svp | B3LYP | direct | 5 | 1.516 | 0.018 | 561 | - |
| alanine | def2-svp | B3LYP | stored | 5 | 0.686 | 0.003 | 723 | 2.21 +- 0.03 |
| alanine | def2-svp | B3LYP | ri | 5 | 0.642 | 0.005 | 815 | 2.36 +- 0.03 |
| alanine | def2-tzvp | HF | direct | 5 | 6.859 | 0.029 | 404 | - |
| alanine | def2-tzvp | HF | stored | 5 | 1.757 | 0.022 | 2563 | 3.90 +- 0.05 |
| alanine | def2-tzvp | HF | ri | 5 | 0.551 | 0.003 | 496 | 12.4 +- 0.1 |
| alanine | def2-tzvp | PBE | direct | 5 | 9.436 | 0.121 | 1178 | - |
| alanine | def2-tzvp | PBE | stored | 5 | 2.478 | 0.022 | 3557 | 3.81 +- 0.06 |
| alanine | def2-tzvp | PBE | ri | 5 | 1.417 | 0.009 | 1242 | 6.66 +- 0.10 |
| alanine | def2-tzvp | B3LYP | direct | 39 | 9.595 | 0.189 | 1120 | - |
| alanine | def2-tzvp | B3LYP | stored | 5 | 2.971 | 0.036 | 3586 | 3.23 +- 0.07 |
| alanine | def2-tzvp | B3LYP | ri | 5 | 1.625 | 0.009 | 1453 | 5.90 +- 0.12 |
| sucrose | def2-svp | HF | direct | 5 | 36.459 | 0.635 | 1433 | - |
| sucrose | def2-svp | HF | stored | 5 | 10.144 | 0.065 | 14886 | 3.59 +- 0.07 |
| sucrose | def2-svp | HF | ri | 5 | 5.848 | 0.051 | 2131 | 6.23 +- 0.12 |
| sucrose | def2-svp | PBE | direct | 5 | 40.442 | 0.549 | 3690 | - |
| sucrose | def2-svp | PBE | stored | 5 | 11.828 | 0.071 | 18217 | 3.42 +- 0.05 |
| sucrose | def2-svp | PBE | ri | 5 | 6.145 | 0.022 | 5024 | 6.58 +- 0.09 |
| sucrose | def2-svp | B3LYP | direct | 5 | 44.009 | 0.771 | 3808 | - |
| sucrose | def2-svp | B3LYP | stored | 5 | 14.519 | 0.124 | 18364 | 3.03 +- 0.06 |
| sucrose | def2-svp | B3LYP | ri | 5 | 10.412 | 0.023 | 5376 | 4.23 +- 0.07 |

#### Table 3. Thread scaling, sucrose def2-SVP, RI-JK

Speedup = time(1 thread) / time(t); efficiency = speedup / t. Uncertainty by quadrature of the relative half-widths. Threads are set by OMP_NUM_THREADS and MKL_NUM_THREADS with OMP_PLACES=cores and OMP_PROC_BIND=close; the 23-thread rows are the ones of Table 1.

| method | threads | n | mean s | CI half-width s | peak MB | speedup | efficiency |
|---|---|---|---|---|---|---|---|
| HF | 1 | 7 | 39.111 | 0.733 | 1668 | 1 | 1 |
| HF | 8 | 5 | 7.691 | 0.055 | 1819 | 5.1 +- 0.1 | 0.64 +- 0.01 |
| HF | 23 | 5 | 5.848 | 0.051 | 2131 | 6.7 +- 0.1 | 0.29 +- 0.01 |
| HF | 46 | 6 | 5.100 | 0.087 | 2636 | 7.7 +- 0.2 | 0.17 +- 0.00 |
| PBE | 1 | 5 | 50.719 | 0.191 | 4532 | 1 | 1 |
| PBE | 8 | 5 | 8.784 | 0.140 | 4702 | 5.8 +- 0.1 | 0.72 +- 0.01 |
| PBE | 23 | 5 | 6.145 | 0.022 | 5024 | 8.3 +- 0.0 | 0.36 +- 0.00 |
| PBE | 46 | 5 | 4.526 | 0.011 | 5518 | 11.2 +- 0.1 | 0.24 +- 0.00 |

#### Table 4. Post-HF, 23 threads

Time is the wall of the post step (MP2 relaxed density, or CCSD + (T) + unrelaxed density), on a tightly converged HF reference. Water uses frozen core 0, alanine frozen core 5. `uhf3` = UHF triplet, `uhf1` = UHF closed-shell singlet.

| molecule | basis | reference | method | n | mean s | CI half-width s | peak MB | result |
|---|---|---|---|---|---|---|---|---|
| water | def2-tzvp | rhf1 | MP2 | 5 | 0.105 | 0.002 | 132 | converged |
| water | def2-tzvp | rhf1 | CCSD(T) | 5 | 0.356 | 0.003 | 178 | converged |
| water | def2-tzvp | uhf3 | MP2 | 5 | 0.170 | 0.003 | 190 | converged |
| water | def2-tzvp | uhf3 | CCSD(T) | 5 | 6.398 | 0.036 | 976 | converged |
| alanine | def2-svp | rhf1 | MP2 | 0 | - | - | - | FAILED: rc=2 error: SCF not converged |
| alanine | def2-svp | rhf1 | CCSD(T) | 0 | - | - | - | FAILED: rc=2 error: SCF not converged |
| alanine | def2-svp | uhf1 | MP2 | 5 | 28.370 | 0.384 | 6665 | converged |
| alanine | def2-svp | uhf1 | CCSD(T) | 0 | - | - | - | FAILED: timeout |

### Anomalies seen in this run

Observations only. None of them is explained.

- alanine def2-TZVP r2SCAN RI: 37.390 s (n = 5, half-width 0.092 s, 9 iterations). PBE takes 1.417 s (17 iterations) and B3LYP 1.625 s (14 iterations) on the same molecule and basis. At def2-SVP r2SCAN is 0.959 s against 0.531 s for PBE. Water and sucrose r2SCAN at def2-TZVP do not show it (sucrose 48.2 s against 22.5 s PBE).
  **Explained and fixed on branch `issue-37-r2scan-speed` (issue #37, 2026-12-02).** Breakdown of the cluster run (raw.csv, round 1): PBE 17 DIIS
  iterations, XC 0.88 s (18 evaluations), RI-J 0.05 s, first-step response 0.07 s, diagonalisation 0.12 s, no second order. r2SCAN 9 iterations,
  of which 7 second order: XC response 32.5 s (50 response builds = 100 meta-GGA XC evaluations), XC 1.5 s (10 evaluations), RI-J 0.33 s,
  other second-order work 2.9 s, diagonalisation 0.01 s. Cause: the optimal-damping first step took the local finite-difference meta-GGA kernel,
  whose curvature along the Roothaan step was -3.3 while the energy along that step has a curvature of +14..+17 (line scan t = 0.01..1); the
  whole step was taken, E rose 7.1 Eh, and `SecondOrder::Auto` handed over to TRAH. Fix: the first step's meta-GGA kernel is the secant over
  D +- 0.1 step (`XC::response(..., secant)`, same cost); LDA/GGA keep libxc's fxc. WSL, 2 threads, n = 3 each, same sitting, interleaved:
  r2SCAN 152.8-155.1 s -> 11.76-11.91 s (14 DIIS iterations, 0.081 of the first step, 1 response build); PBE 4.65-4.70 s -> 4.62-4.67 s
  (no difference, same energy to all digits). r2SCAN energy -323.66406179949718 -> -323.66406179945454 (4.3e-11 Eh). What remains:
  one r2SCAN XC evaluation costs about 3x a PBE one (0.67 against 0.21 s here; tau and its potential), not examined. Cluster not rerun.
- gly15 def2-SVP: HF RI 93.5 s, B3LYP RI 100.0 s and wB97X RI 200.2 s against PBE 20.2 s and r2SCAN 29.3 s. The cases with exact exchange are 4.6 to 9.9 times the PBE time; RI-K dominates their cost. Peak memory is 7.6 GB (HF) to 19.9 GB (wB97X).
- `dusk_post` alanine def2-SVP RHF MP2 and RHF CCSD(T) failed with `rc=2 error: SCF not converged` (both cases, round 1 and round 2; a case that fails twice is dropped). Each failed after 1.4 to 1.5 s. The plain SCF case `scf alanine def2-svp hf ...` of the same molecule and basis converges in 11 iterations. Facts from `bench_loop.py` and `bench/bench_post.cpp`:
  - `dusk_post` does not use the SCF cases' settings. It sets the convergence to `{1e-13, 1e-10, 1e-10, 1e-11, 1e-10}` (energy 1e-13; `Convergence::tight()` is `{1e-9, 1e-7, 7e-6, 1e-8, 1e-7}`) and `integral_threshold = 1e-14`. The SCF cases use the default convergence.
  - `dusk_post` gives no auxiliary basis, so `Options::jk` stays `Auto` (Stored if the integrals fit in the memory budget, else Direct). The SCF cases above use RI, direct or stored by name.
  - `max_iterations` is the default, 100. Verbosity is 0, so the iteration count of the failed runs is not in the output and the `raw.csv` lines of those runs are empty.
  - The same call with `uhf` and multiplicity 1 (`post alanine def2-svp uhf1 mp2 fc5 r`) converged in all 5 runs, energy -321.5668844174 Eh, equal to the direct HF energy of the SCF case to 1e-10 (-321.5668844173).
  - Water def2-TZVP RHF with the same settings converged (MP2 and CCSD(T) rows).
  - A failure after 1.4 s means the SCF ended early; whether that was the iteration limit or another exit is not known from this run.
- `dusk_post` alanine def2-SVP UHF (singlet) CCSD(T) hit the per-case timeout of 1500 s (`--run-timeout`, default 1500, not changed in `bench_full.sbatch`) in round 1 and round 2 and was dropped. The MP2 case of the same reference takes 28.4 s.
- Two cases ran many more rounds than the rest: alanine def2-SVP HF direct (n = 19) and alanine def2-TZVP B3LYP direct (n = 39). Their half-widths (2.2 % and 2.0 % of the mean) stayed at the edge of the rule. Alanine def2-SVP PBE direct has n = 6.

### Per-phase profile of 2026-12-02 (Slurm job 2002264, DUSK c86917d, BITE 78931c4)

Separate job, not the same sitting as the tables above: do not subtract its times from theirs. One exclusive node (AKL010),
8 cases x 3 runs, interleaved; DUSK's own phase timers (`dusk_bench`, grid 3, default convergence); `perf` is not installed on the
nodes, so there is no call-graph profile. Files: `bench/results/2026-12-02_cluster_profile/` (`profile.md` = all phases,
`raw.csv`, `prof.py`, `prof.sbatch`). The DUSK binary was c86917d, so the r2SCAN case below is still the #37 behaviour.
Phase shares are exclusive seconds as % of `wall_run`; times are mean (min-max) of n = 3.

| case | threads | wall_run s | iterations | where the time goes |
|---|---|---|---|---|
| sucrose SVP HF direct | 23 | 36.94 (36.80-37.07) | 10 | J/K build 98.6 % |
| sucrose SVP HF direct | 8 | 73.86 (73.73-74.06) | 10 | J/K build 99.5 % |
| sucrose SVP HF direct | 1 | 516.85 (516.47-517.37) | 10 | J/K build 99.9 % |
| sucrose SVP HF RI | 23 | 5.95 (5.91-6.02) | 10 | RI-K 69 % (dgemm 53 %, dsyrk 13 %), B tensor 16 %, RI-J 5 % |
| sucrose SVP HF stored | 23 | 10.33 (10.29-10.36) | 10 | ERI setup 40 %, J/K build 56 % |
| alanine TZVP r2SCAN RI | 23 | 37.89 (37.69-38.01) | 9 | XC 90 % (mostly second-order response), other second order 8 % |
| alanine TZVP PBE RI | 23 | 1.43 (1.41-1.45) | 17 | XC 67 %, diagonalisation 8 % |
| sucrose TZVP r2SCAN RI | 23 | 48.77 (48.74-48.81) | 12 | XC 84 %, B tensor 7 %, diagonalisation 4 % |

- Direct HF thread scaling (sucrose SVP): 7.0x on 8 threads (87 % efficiency), 14.0x on 23 (61 %), against 1 thread.
- Inside XC, CPU-seconds summed over threads: density on the grid and V_xc assembly dominate (sucrose TZVP r2SCAN 269 and 320 cpu-s),
  libxc itself is small (6 cpu-s), AO values 7 cpu-s. The next XC target is the density / V_xc contraction, not libxc.
- RI HF: one dgemm of RI-K is half the time; the B tensor (16 %) is built once.

### Not covered by this run

- RI-J with exact K (no case in `bench_loop.py`).
- Analytic gradients (no bench entry).
- ECP, grid levels other than 3, other molecules than water, alanine, sucrose and gly15, other thread counts than 1, 8, 23 and 46.
- Comparison with occ: not part of this run (see the older sections).

---

# Older report: overnight run of 2026-11-26/27, Windows i9-13900 (DUSK e85d50d, BITE eb8e903)

Written for the owner; all numbers come from `bench\results\2026-11-26_overnight.csv` (pass 1) and `2026-11-27_overnight2.csv` (pass 2),
recomputed by `bench\analyse_overnight.py` (`python -I bench\analyse_overnight.py`, standard library only; it prints every table below).
The driver's own summaries (`*_summary.md`) agree with it for pass 1 (checked on the group-a, c and d tables).

## Summary

1. Compared: DUSK (e85d50d, BITE eb8e903) against occ (the occ inside NoSpherA2) for SCF on alanine (119 basis functions) and sucrose (432),
   def2-SVP with def2-universal-jkfit density fitting, same thread count, HF/PBE/B3LYP/r2SCAN, on an i9-13900 that was not idle (other programs, median 8-11 % load).
2. DUSK against occ, SCF time (DUSK `SCF::run` / occ's own SCF time, ratio below 1 = DUSK faster; 95 % interval; n = 7 per arm, alanine 14):
   sucrose at 8 threads HF 0.93 [0.92, 0.94], PBE 0.72 [0.72, 0.77], B3LYP 0.79 [0.79, 0.80]; sucrose r2SCAN at 24 threads 0.84 [0.84, 0.86];
   alanine PBE 0.72, r2SCAN 0.67, B3LYP 0.91 (8 threads). DUSK is slower only for alanine HF: 1.13 [1.09, 1.15] at 8 threads, 1.56 [1.53, 1.60] at 24.
3. Iterations: DUSK needs fewer for sucrose (8-10 against 9-13); per iteration it costs 5-12 % more than occ on sucrose HF, B3LYP and r2SCAN,
   and is equal (sucrose PBE at 8 threads, 0.94 [0.93, 1.00]) or cheaper (alanine DFT, 0.67-0.91) in the other cases. With DUSK's stricter default convergence the gain shrinks (sucrose HF 1.08, B3LYP 0.91, r2SCAN 0.97).
4. Neither program gets faster beyond 8 threads on this machine; DUSK's best is 12-16 threads, about 6 % better than 8 (sucrose), and 24 or 32 threads are slower.
5. Main caveat: the machine was not idle (median other load 8-11 %, up to 21 %), the two programs use different DFT grids (r2SCAN energies differ
   by 1e-4 to 3.5e-4 Eh, so the work is not equal), and occ's SCF timer may exclude set-up that DUSK's `run` includes (section 3.3).

## 1. Method

### 1.1 Machine, load, binaries

| item | value |
|---|---|
| CPU | i9-13900: 8 P-cores with hyper-threading (16 threads) + 16 E-cores = 32 logical CPUs; 128 GB; Windows 11; power plan Balanced |
| thread control | `OMP_NUM_THREADS` = `MKL_NUM_THREADS` = t for DUSK (also set inside `dusk_bench`); occ gets t in its TOML. No affinity (`KMP_AFFINITY`, `OMP_PROC_BIND`, `OMP_PLACES` unset): where the OS put the threads is not recorded |
| DUSK | commit e85d50d (recorded in the CSV), `dusk_bench.exe` built 2026-11-26 20:01 against BITE eb8e903 (from `docs\STATUS.md`; the CSV does not record the BITE commit) |
| occ | `v0.7.5-186-g61ce962d3`, compiled into `NoSpherA2_TEST\build\release-windows\bin\NoSpherA2.exe` (`tests\ref\README.md`, `bench\run_bench.py`) |
| run discipline | one process at a time, a fresh process per run, normal priority, 5 s pause, rounds interleaved (round 1 of every case, then round 2, ...), the arms of a case run next to each other |
| pass 1 | 2026-11-26 22:36-2026-11-27 01:49, complete, 544 runs (a 336, b 40, c 90, d 64, e 14) |
| pass 2 | 2026-11-27 01:59-02:16, stopped by the convergence check, 151 runs, group a for alanine only |
| failures | none: all 695 rows have status ok, no case was dropped, no run timed out |

Both passes started 10 minutes after their start time because a stale lock file (marked RELEASED) was still present; this does not change any number.

Background load: `other_load_mean_pct` is the CPU use of other processes during each run. Percentiles over runs:

| pass | tool | runs | p5 | p25 | median | p75 | p95 | max |
|---|---|---|---|---|---|---|---|---|
| 1 | occ | 112 | 5.7 | 7.1 | 7.8 | 8.4 | 10.6 | 20.7 |
| 1 | dusk | 432 | 4.7 | 6.9 | 10.0 | 11.9 | 16.8 | 20.5 |
| 2 | occ | 51 | 4.9 | 6.8 | 8.6 | 9.4 | 11.7 | 14.1 |
| 2 | dusk | 100 | 6.1 | 8.0 | 11.1 | 15.0 | 17.2 | 19.8 |

Runs of DUSK saw 2-3 points more other load than runs of occ (the cause is not known; it may be the way the two processes are accounted).
Within a case, occ's run time correlates with the load (rank correlation 0.38), DUSK's much less (0.14-0.17). A correlation is not a size of effect; the load was not corrected for, and if it biases the ratios it works against occ.

### 1.2 What "same approximation" means

Same: basis def2-SVP (spherical; the basis files are numerically the same, `tests\ref\README.md`), density fitting with def2-universal-jkfit for J
(and for K in HF and the hybrid B3LYP; occ's default policy), same molecule geometry, same thread count. Different, and not made equal:

* Convergence. occ's rule is fixed: |dE| < 1e-6 |E_elec| and max|FDS-SDF| < 1e-5. Arm `ms-occconv` of DUSK uses that rule (E_elec taken from occ's run of the same
  round); this is the arm of all ratios below. Arm `ms-default` is DUSK's own, stricter default.
  The iteration counts are each program's own count; whether both count the guess step the same way is not verified, so "per iteration" ratios depend on that.
* DFT grids. Neither grid can be made identical. Point counts (occ from its log, DUSK level 3), and the energy difference E(DUSK default) - E(occ):

| case | occ grid points | DUSK grid points (level 3) | DUSK / occ | E(DUSK default) - E(occ), round 1 (Eh) | max abs over rounds (Eh) |
|---|---|---|---|---|---|
| alanine/pbe-ri | 132838 | 135583 | 1.021 | +1.67e-06 | 1.7e-06 |
| alanine/b3lyp-ri | 132838 | 135583 | 1.021 | -7.32e-07 | 7.3e-07 |
| alanine/r2scan-ri | 132838 | 135583 | 1.021 | +1.07e-04 | 1.1e-04 |
| sucrose/pbe-ri | 460724 | 453746 | 0.985 | -8.18e-06 | 8.2e-06 |
| sucrose/b3lyp-ri | 460724 | 453746 | 0.985 | -1.32e-05 | 1.3e-05 |
| sucrose/r2scan-ri | 460724 | 453746 | 0.985 | +3.49e-04 | 3.5e-04 |

  The point counts are within 2 %, but the grids are built differently. PBE and B3LYP energies agree to 1e-6..1.3e-5 Eh. r2SCAN differs by 1.1e-4 (alanine) and 3.5e-4 Eh (sucrose):
  the r2SCAN rows compare programs that do not solve the same problem to the same accuracy (`docs\STATUS.md`: on ethane occ's r2SCAN energy moves by 8e-5 Eh between its own grids, most likely its grid, not proven; not examined here).
* HF energies agree to 1e-9..5e-9 Eh (DUSK default convergence) and up to 2.4e-8 Eh (occ's rule); occ's own convergence error is about 2e-9 (`tests
ef\README.md`).
* Peak memory is the peak working set of the process; for occ the whole NoSpherA2 process.

### 1.3 Statistics

Every number is a median with a 95 % bootstrap percentile interval of the median (2000 resamples, fixed seed; the code is copied from `bench\run_bench.py`).
Ratios are formed per round from the two arms of the same round, and carry their own interval. A ratio whose interval contains 1 is called "no difference".
n < 3 has no interval; n = 3 has an interval that is little more than min to max. The first run of every case (a warm-up flag in the CSV) is included, as in the driver's summary;
leaving it out changes no group-a median ratio by more than 1.1 % (`--section nowarmup`). The intervals measure run-to-run spread inside one night; slow changes of the machine are not in them.

### 1.4 Convergence criterion that ended the run, and cases with too few runs

The rule (`docs\STATUS.md`, check script `build\conv_check.py`): stop when pass 1 is finished and at least 90 % of the cases with n >= 3 have a bootstrap half-width of the median run time of at most 3 %,
and the median half-width of group a is at most 2 %. Recomputed from the CSVs:

| group | cases (arms counted separately) | cases with n >= 3 | median half-width | max half-width | share <= 3 % |
|---|---|---|---|---|---|
| a | 48 | 48 | 1.00 % | 5.97 % | 98 % |
| b | 14 | 12 | 1.01 % | 8.07 % | 83 % |
| c | 30 | 30 | 0.42 % | 3.52 % | 97 % |
| d | 25 | 14 | 1.04 % | 7.46 % | 71 % |
| e | 7 | 0 | - | - | - |

all groups: 92 % of 104 cases with n >= 3 have half-width <= 3 %; group a median half-width 1.00 %.

rows per pass and group: pass 1 group a: 336, pass 1 group b: 40, pass 1 group c: 90, pass 1 group d: 64, pass 1 group e: 14, pass 2 group a: 151

rows not ok or dropped: 0

The check passed at 02:16, which ended pass 2. It does not cover the 20 cases with fewer than 3 runs (no interval): all 7 of group e, 11 of the 25 group-d arms, and 2 group-b cases (sucrose HF direct); `--section convergence` lists them. Pass 2 holds one unpaired occ run (r2SCAN, alanine, 24 threads, round 2, written when the run was stopped); the committed pass-2 summary
counts it as n = 1 for occ, the CSV has 2 occ and 1 DUSK run for that case. Alanine r2SCAN at 24 threads therefore has 8 pairs (7 + 1), not 14.

## 2. Headline

SCF time, DUSK with occ's convergence rule (`SCF::run`) divided by occ's own SCF time. n = pairs of runs from the same round.

| case | threads | occ SCF s | DUSK run s | ratio DUSK / occ | n |
|---|---|---|---|---|---|
| sucrose HF | 8 | 7.605 [7.573, 7.650] | 7.076 [7.018, 7.138] | 0.93 [0.92, 0.94] | 7 |
| sucrose PBE | 8 | 12.202 [12.131, 12.369] | 8.912 [8.755, 9.371] | 0.72 [0.72, 0.77] | 7 |
| sucrose B3LYP | 8 | 18.709 [18.503, 18.823] | 14.790 [14.743, 14.884] | 0.79 [0.79, 0.80] | 7 |
| sucrose R2SCAN | 24 | 25.599 [25.589, 25.659] | 21.553 [21.462, 22.038] | 0.84 [0.84, 0.86] | 7 |
| alanine HF | 8 | 0.099 [0.098, 0.102] | 0.112 [0.110, 0.115] | 1.13 [1.09, 1.15] | 14 |
| alanine PBE | 8 | 0.816 [0.809, 0.823] | 0.591 [0.585, 0.596] | 0.72 [0.71, 0.73] | 14 |
| alanine B3LYP | 8 | 0.716 [0.710, 0.724] | 0.651 [0.633, 0.661] | 0.91 [0.89, 0.92] | 14 |
| alanine R2SCAN | 8 | 1.728 [1.704, 1.745] | 1.160 [1.156, 1.166] | 0.67 [0.66, 0.68] | 14 |

## 3. DUSK against occ (group a)

### 3.1 What is compared

* `run / SCF`: DUSK `SCF::run` (grid build, RI B tensor, guess and iterations; construction before `run` is 0.01 s) against occ's own "SCF energy converged after" time. Used for the headline.
* `total / occ process wall`: DUSK construction + run against the whole occ process (start-up, basis and grid set-up, output, SCF).
  `DUSK process wall / occ process wall` is the same with DUSK's whole process, including its own start-up.
* `per iteration`: ratio of seconds per iteration, from each program's own iteration count.
* `default conv.`: DUSK run time with DUSK's own convergence, against occ's SCF time.

### 3.2 Tables

Pass 1 and pass 2 are pooled for alanine (both have the case, 7 + 7 pairs); sucrose is pass 1 only (7 pairs). Times are medians with intervals; "n pairs" shows pass 1 + pass 2.

**8 threads**

| case | n pairs (pass 1 + 2) | occ SCF s | DUSK run s (occ conv.) | iterations DUSK / occ | occ s/iter | DUSK s/iter | run / SCF | per iteration | total / occ process wall | DUSK process wall / occ process wall | default conv.: run / occ SCF | default conv. iterations |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| alanine/hf-ri | 14 (7+7) | 0.099 [0.098, 0.102] | 0.112 [0.110, 0.115] | 9 / 10 | 0.0099 [0.0098, 0.0102] | 0.0124 [0.0122, 0.0127] | 1.13 [1.09, 1.15] | 1.25 [1.21, 1.28] | 0.45 [0.43, 0.46] | 0.53 [0.51, 0.55] | 1.26 [1.21, 1.28] | 11 |
| alanine/pbe-ri | 14 (7+7) | 0.816 [0.809, 0.823] | 0.591 [0.585, 0.596] | 14 / 14 | 0.0583 [0.0578, 0.0588] | 0.0422 [0.0418, 0.0426] | 0.72 [0.71, 0.73] | 0.72 [0.71, 0.73] | 0.58 [0.57, 0.59] | 0.68 [0.67, 0.69] | 0.79 [0.78, 0.81] | 16 |
| alanine/b3lyp-ri | 14 (7+7) | 0.716 [0.710, 0.724] | 0.651 [0.633, 0.661] | 12 / 11 | 0.0651 [0.0646, 0.0658] | 0.0543 [0.0528, 0.0551] | 0.91 [0.89, 0.92] | 0.83 [0.82, 0.84] | 0.72 [0.70, 0.73] | 0.83 [0.82, 0.84] | 1.00 [0.98, 1.01] no difference | 14 |
| alanine/r2scan-ri | 14 (7+7) | 1.728 [1.704, 1.745] | 1.160 [1.156, 1.166] | 13 / 13 | 0.1329 [0.1311, 0.1343] | 0.0892 [0.0889, 0.0897] | 0.67 [0.66, 0.68] | 0.67 [0.66, 0.68] | 0.61 [0.60, 0.62] | 0.66 [0.65, 0.67] | 0.75 [0.74, 0.76] | 15 |
| sucrose/hf-ri | 7 (7) | 7.605 [7.573, 7.650] | 7.076 [7.018, 7.138] | 8 / 9 | 0.8450 [0.8415, 0.8500] | 0.8844 [0.8772, 0.8922] | 0.93 [0.92, 0.94] | 1.05 [1.04, 1.06] | 0.73 [0.72, 0.73] | 0.74 [0.73, 0.74] | 1.08 [1.07, 1.09] | 10 |
| sucrose/pbe-ri | 7 (7) | 12.202 [12.131, 12.369] | 8.912 [8.755, 9.371] | 10 / 13 | 0.9386 [0.9332, 0.9514] | 0.8912 [0.8755, 0.9371] | 0.72 [0.72, 0.77] | 0.94 [0.93, 1.00] | 0.57 [0.57, 0.62] | 0.62 [0.62, 0.67] | 0.82 [0.81, 0.83] | 12 |
| sucrose/b3lyp-ri | 7 (7) | 18.709 [18.503, 18.823] | 14.790 [14.743, 14.884] | 9 / 12 | 1.5591 [1.5419, 1.5686] | 1.6434 [1.6382, 1.6538] | 0.79 [0.79, 0.80] | 1.05 [1.05, 1.07] | 0.67 [0.67, 0.71] | 0.71 [0.71, 0.75] | 0.91 [0.90, 0.92] | 11 |

**24 threads**

| case | n pairs (pass 1 + 2) | occ SCF s | DUSK run s (occ conv.) | iterations DUSK / occ | occ s/iter | DUSK s/iter | run / SCF | per iteration | total / occ process wall | DUSK process wall / occ process wall | default conv.: run / occ SCF | default conv. iterations |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| alanine/hf-ri | 14 (7+7) | 0.102 [0.101, 0.104] | 0.160 [0.158, 0.161] | 9 / 10 | 0.0102 [0.0101, 0.0104] | 0.0177 [0.0176, 0.0179] | 1.56 [1.53, 1.60] | 1.74 [1.71, 1.78] | 0.61 [0.60, 0.62] | 0.71 [0.70, 0.72] | 1.70 [1.68, 1.74] | 11 |
| alanine/pbe-ri | 14 (7+7) | 0.806 [0.800, 0.815] | 0.611 [0.608, 0.618] | 14 / 14 | 0.0576 [0.0571, 0.0582] | 0.0437 [0.0434, 0.0441] | 0.76 [0.75, 0.77] | 0.76 [0.75, 0.77] | 0.62 [0.60, 0.62] | 0.72 [0.70, 0.73] | 0.85 [0.82, 0.85] | 16 |
| alanine/b3lyp-ri | 14 (7+7) | 0.705 [0.698, 0.713] | 0.696 [0.688, 0.710] | 12 / 11 | 0.0641 [0.0635, 0.0648] | 0.0580 [0.0573, 0.0591] | 0.99 [0.97, 1.00] | 0.91 [0.89, 0.92] | 0.77 [0.76, 0.78] | 0.89 [0.88, 0.90] | 1.09 [1.08, 1.11] | 14 |
| alanine/r2scan-ri | 8 (7+1) | 1.602 [1.581, 1.608] | 1.104 [1.097, 1.117] | 13 / 13 | 0.1232 [0.1216, 0.1237] | 0.0850 [0.0844, 0.0859] | 0.69 [0.68, 0.70] | 0.69 [0.68, 0.70] | 0.62 [0.61, 0.62] | 0.68 [0.67, 0.68] | 0.77 [0.77, 0.78] | 15 |
| sucrose/hf-ri | 7 (7) | 7.826 [7.761, 7.870] | 7.367 [7.349, 7.396] | 8 / 9 | 0.8696 [0.8624, 0.8744] | 0.9209 [0.9186, 0.9245] | 0.95 [0.94, 0.95] | 1.06 [1.06, 1.07] | 0.75 [0.75, 0.75] | 0.76 [0.76, 0.76] | 1.09 [1.08, 1.09] | 10 |
| sucrose/pbe-ri | 7 (7) | 11.602 [11.516, 11.631] | 9.333 [9.274, 9.405] | 10 / 13 | 0.8924 [0.8859, 0.8947] | 0.9333 [0.9274, 0.9405] | 0.81 [0.80, 0.82] | 1.05 [1.04, 1.06] | 0.67 [0.63, 0.67] | 0.72 [0.68, 0.73] | 0.91 [0.90, 0.91] | 12 |
| sucrose/b3lyp-ri | 7 (7) | 18.346 [18.244, 18.407] | 14.985 [14.937, 15.008] | 9 / 12 | 1.5288 [1.5203, 1.5339] | 1.6650 [1.6597, 1.6675] | 0.82 [0.81, 0.82] | 1.09 [1.08, 1.09] | 0.70 [0.69, 0.70] | 0.73 [0.73, 0.73] | 0.93 [0.93, 0.94] | 11 |
| sucrose/r2scan-ri | 7 (7) | 25.599 [25.589, 25.659] | 21.553 [21.462, 22.038] | 9 / 12 | 2.1333 [2.1324, 2.1382] | 2.3947 [2.3847, 2.4486] | 0.84 [0.84, 0.86] | 1.12 [1.12, 1.14] | 0.77 [0.77, 0.78] | 0.80 [0.79, 0.81] | 0.97 [0.96, 0.97] | 11 |

**32 threads**

| case | n pairs (pass 1 + 2) | occ SCF s | DUSK run s (occ conv.) | iterations DUSK / occ | occ s/iter | DUSK s/iter | run / SCF | per iteration | total / occ process wall | DUSK process wall / occ process wall | default conv.: run / occ SCF | default conv. iterations |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| sucrose/hf-ri | 7 (7) | 7.844 [7.781, 7.888] | 7.624 [7.618, 7.662] | 8 / 9 | 0.8715 [0.8646, 0.8765] | 0.9530 [0.9522, 0.9578] | 0.97 [0.97, 0.98] | 1.09 [1.09, 1.10] | 0.77 [0.77, 0.78] | 0.79 [0.79, 0.79] | 1.12 [1.12, 1.14] | 10 |

Reading the ratios, per method:

* HF, alanine: DUSK needs one iteration fewer (9 against 10) but each costs 25 % more at 8 threads and 74 % more at 24; total 13 % and 56 % slower. The run is 0.1 s long: thread start-up and the
  small-matrix parts (guess 14 %, fock_diag 13 % of DUSK's time at 24 threads, section 4) do not scale. Whole process: DUSK 0.45 [0.43, 0.46] (8 threads) of occ's wall time, because occ's process needs 0.16 s outside its SCF time.
* HF, sucrose: one iteration fewer (8 against 9); each costs 5-9 % more; SCF time 0.93 / 0.95 / 0.97 at 8 / 24 / 32 threads, all intervals below 1 but close to it (3-7 % faster). With DUSK's default convergence DUSK is 8-12 % slower
  (10 iterations). Whole process 0.73-0.77: occ spends 2.2 s outside its SCF time on sucrose.
* PBE: DUSK is 19-28 % faster on SCF time (0.72 alanine and sucrose at 8 threads; 0.76-0.81 at 24); on sucrose with 10 against 13 iterations and an equal cost per iteration (0.94 [0.93, 1.00] at 8 threads, 1.05 at 24 threads).
* B3LYP: alanine 0.91 at 8 threads, 0.99 [0.97, 1.00] at 24 threads (equal to occ, the upper end of the interval is 1.00); sucrose 0.79 / 0.82, with 9 against 12 iterations and 5-9 % more per iteration.
  DUSK default convergence: alanine 1.00 [0.98, 1.01] at 8 threads, no difference; 1.09 at 24.
* r2SCAN: alanine 0.67-0.69, sucrose (24 threads only) 0.84: 9 against 12 iterations, 12 % more per iteration. This is the case where the grids and the converged energy differ most (section 1.2).

Memory (peak working set, whole process):

| case | occ peak working set GB (whole NoSpherA2 process) | DUSK peak working set GB | DUSK / occ |
|---|---|---|---|
| alanine/hf-ri/t24 | 0.22 | 0.13 | 0.56 |
| alanine/pbe-ri/t24 | 0.20 | 0.56 | 2.86 |
| alanine/b3lyp-ri/t24 | 0.25 | 0.63 | 2.53 |
| alanine/r2scan-ri/t24 | 0.21 | 0.56 | 2.64 |
| sucrose/hf-ri/t8 | 1.49 | 1.67 | 1.12 |
| sucrose/hf-ri/t24 | 1.64 | 1.77 | 1.08 |
| sucrose/pbe-ri/t24 | 1.52 | 4.58 | 3.02 |
| sucrose/b3lyp-ri/t24 | 1.68 | 4.92 | 2.92 |
| sucrose/r2scan-ri/t24 | 1.55 | 4.58 | 2.95 |

DUSK's DFT runs hold the AO cache (3 GB on sucrose; `memory_mb` default of the bench = 100000); HF-RI is equal to occ within 12 %.

### 3.3 Passes: pooling and agreement

Pass 1 and pass 2 were pooled for alanine. Each pass separately, with the disjoint-interval test (flag only if the two 95 % intervals do not overlap):

| case | n p1 | n p2 | run/SCF p1 | run/SCF p2 | per-iter p1 | per-iter p2 | occ SCF s p1 | occ SCF s p2 | DUSK run s p1 | DUSK run s p2 | verdict (disjoint intervals) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| alanine/hf-ri | 7 | 7 | 1.15 [1.12, 1.18] | 1.12 [1.07, 1.14] | 1.27 [1.24, 1.32] | 1.24 [1.18, 1.27] | 0.098 [0.097, 0.100] | 0.102 [0.099, 0.104] | 0.111 [0.108, 0.118] | 0.112 [0.109, 0.115] | agree |
| alanine/hf-ri | 7 | 7 | 1.57 [1.53, 1.60] | 1.56 [1.50, 1.62] | 1.74 [1.71, 1.78] | 1.73 [1.67, 1.80] | 0.101 [0.101, 0.106] | 0.102 [0.101, 0.104] | 0.159 [0.158, 0.161] | 0.160 [0.158, 0.162] | agree |
| alanine/pbe-ri | 7 | 7 | 0.71 [0.70, 0.72] | 0.72 [0.72, 0.76] | 0.71 [0.70, 0.72] | 0.72 [0.72, 0.76] | 0.822 [0.820, 0.833] | 0.810 [0.805, 0.813] | 0.590 [0.581, 0.593] | 0.595 [0.585, 0.602] | occ SCF s differs |
| alanine/pbe-ri | 7 | 7 | 0.77 [0.76, 0.77] | 0.75 [0.73, 0.77] | 0.77 [0.76, 0.77] | 0.75 [0.73, 0.77] | 0.806 [0.790, 0.806] | 0.815 [0.801, 0.831] | 0.613 [0.608, 0.619] | 0.610 [0.608, 0.623] | agree |
| alanine/b3lyp-ri | 7 | 7 | 0.91 [0.90, 0.94] | 0.90 [0.88, 0.92] | 0.83 [0.83, 0.86] | 0.83 [0.81, 0.84] | 0.714 [0.698, 0.720] | 0.719 [0.711, 0.725] | 0.652 [0.647, 0.657] | 0.642 [0.633, 0.666] | agree |
| alanine/b3lyp-ri | 7 | 7 | 1.00 [0.97, 1.03] no difference | 0.97 [0.96, 1.00] | 0.91 [0.89, 0.95] | 0.89 [0.88, 0.91] | 0.704 [0.697, 0.722] | 0.705 [0.698, 0.708] | 0.715 [0.690, 0.723] | 0.688 [0.679, 0.696] | agree |
| alanine/r2scan-ri | 7 | 7 | 0.68 [0.67, 0.69] | 0.67 [0.66, 0.68] | 0.68 [0.67, 0.69] | 0.67 [0.66, 0.68] | 1.727 [1.690, 1.731] | 1.737 [1.704, 1.749] | 1.159 [1.152, 1.169] | 1.161 [1.156, 1.168] | agree |
| alanine/r2scan-ri | 7 | 2 | 0.69 [0.68, 0.69] | 0.70 (n=1, no interval) | 0.69 [0.68, 0.69] | 0.70 (n=1, no interval) | 1.605 [1.582, 1.608] | 1.591 | 1.101 [1.097, 1.117] | 1.108 | run / SCF (pass 2 n too small to judge); per iteration (pass 2 n too small to judge); DUSK process wall / occ process wall (pass 2 n too small to judge) |

Seven of the eight cases agree in all three ratios (run/SCF, per iteration, process wall). Flags:

* alanine PBE, 8 threads: the ratio agrees (0.71 [0.70, 0.72] against 0.72 [0.72, 0.76]; the intervals touch), but occ's own SCF time is 1.5 % lower in pass 2 (0.822 [0.820, 0.833] against 0.810 [0.805, 0.813]): intervals disjoint. DUSK's time is the same (0.590 / 0.595).
* alanine r2SCAN, 24 threads: pass 2 has one DUSK run; its ratio 0.70 lies 1 % above the pass-1 interval [0.68, 0.69]. Not judgeable with n = 1.

Caveat on SCF-time against process-wall: DUSK's `run` contains the grid, B-tensor and guess set-up (sections in 4). Whether occ's SCF timer contains its own equivalents is not verified here.
`run / SCF` is therefore the least favourable comparison for DUSK if occ's timer leaves set-up out, and the process-wall ratios the most favourable (they include occ's start-up). The truth is between the two columns.

## 4. Where DUSK's time goes (group b)

Median over the default-convergence runs of group a and the group-b runs (24 threads; the 8-thread rows are in `analyse_overnight.py --section b`; their shares differ by at most 3 points for sucrose and up to 10 points for alanine, e.g. `stored_eri_setup` 25 % at 8 threads, 15 % at 24).
Alanine RI cases pool both passes (n = 14). Sections are exclusive timers of DUSK (`t_*` in the CSV); `xc_blocks` is split by the CPU-time shares of its four stages
(`c_*`). "xc:density" is DUSK's own per-point loops plus an MKL dgemm, "xc:vxc_assembly" DUSK's loops plus an MKL dsyr2k, "xc:ao_values" is BITE's `ao_values`, "xc:libxc" libxc.
Shares are of total time; n and peak memory are in the table (working set; commit in the CSV).

| case | threads | nbf | n | total s | iterations | peak working set GB | peak commit GB | top 5 sections (% of total; xc_blocks split by CPU shares) |
|---|---|---|---|---|---|---|---|---|
| alanine def2-svp b3lyp-ri | 24 | 119 | 14 | 0.76 [0.76, 0.78] | 14 | 0.63 | 1.18 | xc:density 28 %, xc:vxc_assembly 13 %, xc 9 %, ri_k_dgemm 8 %, xc:libxc 7 % |
| alanine def2-svp hf-direct | 24 | 119 | 3 | 1.10 [1.10, 1.12] | 11 | 0.12 | 0.32 | jk_build 94 %, guess 2 %, fock_diag 2 %, untimed 1 %, commutator 0 % |
| alanine def2-svp hf-ri | 24 | 119 | 14 | 0.18 [0.18, 0.18] | 11 | 0.13 | 0.43 | ri_k_dgemm 21 %, guess 14 %, fock_diag 13 %, ri_btensor 13 %, ri_j 10 % |
| alanine def2-svp hf-stored | 24 | 119 | 3 | 0.34 [0.33, 0.34] | 11 | 0.23 | 0.43 | jk_build 64 %, stored_eri_setup 15 %, guess 8 %, fock_diag 7 %, untimed 2 % |
| alanine def2-svp pbe-ri | 24 | 119 | 14 | 0.68 [0.67, 0.68] | 16 | 0.56 | 0.98 | xc:density 36 %, xc:vxc_assembly 16 %, xc 11 %, xc:libxc 6 %, grid_build 6 % |
| alanine def2-svp r2scan-ri | 24 | 119 | 8 | 1.23 [1.23, 1.24] | 15 | 0.56 | 0.97 | xc:density 43 %, xc:vxc_assembly 27 %, xc:libxc 6 %, xc 6 %, grid_build 3 % |
| alanine def2-svp wb97x-ri | 24 | 119 | 3 | 0.76 [0.73, 0.76] | 12 | 0.70 | 1.11 | xc:density 26 %, ri_k_dgemm 13 %, xc:vxc_assembly 11 %, xc 7 %, ri_btensor 6 % |
| sucrose def2-svp b3lyp-ri | 24 | 432 | 7 | 17.16 [17.04, 17.18] | 11 | 4.92 | 5.31 | ri_k_dgemm 27 %, xc:density 19 %, xc:vxc_assembly 16 %, ri_k_dsyrk 13 %, ri_btensor 7 % |
| sucrose def2-svp hf-direct | 24 | 432 | 2 | 70.00 | 10 | 0.32 | 0.55 | jk_build 99 %, fock_diag 0 %, untimed 0 %, commutator 0 %, diis 0 % |
| sucrose def2-svp hf-ri | 24 | 432 | 7 | 8.50 [8.48, 8.52] | 10 | 1.77 | 2.15 | ri_k_dgemm 47 %, ri_k_dsyrk 22 %, ri_btensor 14 %, ri_j 8 %, fock_diag 4 % |
| sucrose def2-svp hf-stored | 24 | 432 | 3 | 20.37 [20.33, 20.44] | 10 | 14.41 | 14.76 | jk_build 70 %, stored_eri_setup 27 %, fock_diag 2 %, untimed 1 %, commutator 1 % |
| sucrose def2-svp pbe-ri | 24 | 432 | 7 | 10.50 [10.45, 10.55] | 12 | 4.58 | 4.97 | xc:density 33 %, xc:vxc_assembly 28 %, ri_btensor 11 %, ri_j 7 %, grid_build 5 % |
| sucrose def2-svp r2scan-ri | 24 | 432 | 7 | 24.74 [24.66, 24.92] | 11 | 4.58 | 4.97 | xc:vxc_assembly 43 %, xc:density 40 %, ri_btensor 5 %, ri_j 3 %, grid_build 2 % |
| sucrose def2-svp wb97x-ri | 24 | 432 | 3 | 26.50 [26.45, 26.67] | 11 | 6.53 | 6.94 | ri_k_dgemm 36 %, ri_k_dsyrk 17 %, xc:density 13 %, ri_btensor 12 %, xc:vxc_assembly 11 % |
| sucrose def2-tzvp hf-ri | 24 | 845 | 3 | 38.50 [37.12, 43.33] | 11 | 5.36 | 6.03 | ri_k_dgemm 47 %, ri_k_dsyrk 23 %, ri_btensor 15 %, ri_j 7 %, fock_diag 4 % |
| sucrose def2-tzvp pbe-ri | 24 | 845 | 3 | 39.44 [37.56, 40.32] | 13 | 10.60 | 11.21 | xc:density 37 %, xc:vxc_assembly 26 %, ri_btensor 17 %, ri_j 8 %, fock_diag 4 % |

Notes. The AO values are cached after the first iteration (default), so BITE's `ao_values` shows only the first fill. XC stages (CPU time summed over threads):

| case | threads | n | xc_blocks wall s | CPU s in the four stages | CPU s / (wall s x threads) | ao_values (BITE) | density (DUSK loops + dgemm) | libxc | Vxc assembly (DUSK loops + dsyr2k) |
|---|---|---|---|---|---|---|---|---|---|
| alanine b3lyp-ri | 24 | 14 | 0.40 | 6.6 | 69 % | 8.0 % | 54.5 % | 12.9 % | 24.6 % |
| alanine pbe-ri | 24 | 14 | 0.42 | 6.8 | 68 % | 7.7 % | 57.7 % | 9.7 % | 24.9 % |
| alanine r2scan-ri | 24 | 8 | 0.97 | 18.2 | 78 % | 3.3 % | 54.5 % | 7.6 % | 34.6 % |
| alanine wb97x-ri | 24 | 3 | 0.35 | 5.7 | 68 % | 9.6 % | 56.2 % | 10.2 % | 24.1 % |
| sucrose b3lyp-ri | 24 | 7 | 6.72 | 132.2 | 82 % | 4.3 % | 49.1 % | 4.7 % | 41.9 % |
| sucrose pbe-ri | 24 | 7 | 6.96 | 135.4 | 81 % | 4.4 % | 50.1 % | 3.1 % | 42.3 % |
| sucrose r2scan-ri | 24 | 7 | 21.28 | 441.7 | 86 % | 1.5 % | 46.7 % | 2.1 % | 49.7 % |
| sucrose wb97x-ri | 24 | 3 | 6.69 | 130.5 | 81 % | 4.2 % | 49.8 % | 3.8 % | 42.2 % |

At 24 threads the four XC stages occupy 68-86 % of the thread-seconds of `xc_blocks` (idle or waiting time is the rest).

### 4.1 Next optimisation targets (measured shares at 24 threads, def2-SVP, % of total time)

| owner | target | sucrose hf-ri | sucrose pbe-ri | sucrose b3lyp-ri | sucrose r2scan-ri | sucrose wb97x-ri | sucrose hf-direct | sucrose hf-stored | alanine hf-ri | alanine pbe-ri |
|---|---|---|---|---|---|---|---|---|---|---|
| DUSK | XC density + Vxc assembly (xc_blocks, DUSK loops + MKL) | 0.0 | 61.3 | 35.8 | 83.0 | 23.2 | 0.0 | 0.0 | 0.0 | 51.1 |
| DUSK | RI-K dgemm + dsyrk (MKL called by DUSK) | 68.9 | 0.0 | 39.9 | 0.0 | 52.3 | 0.0 | 0.0 | 28.3 | 0.0 |
| DUSK | grid_build | 0.0 | 5.3 | 3.0 | 2.3 | 1.9 | 0.0 | 0.0 | 0.0 | 5.8 |
| DUSK | RI-J (ri_j) | 7.7 | 7.2 | 4.1 | 2.8 | 2.6 | 0.0 | 0.0 | 10.0 | 4.0 |
| DUSK | fock_diag | 4.1 | 4.0 | 2.2 | 1.6 | 1.4 | 0.4 | 1.6 | 13.4 | 4.8 |
| DUSK | guess | 0.3 | 0.3 | 0.2 | 0.1 | 0.2 | 0.0 | 0.2 | 14.3 | 3.9 |
| DUSK | xc, xc_alloc, xc_setup, xc_reduce, xc_response | 0.0 | 2.0 | 1.1 | 0.9 | 0.7 | 0.0 | 0.0 | 0.0 | 12.1 |
| DUSK | stored-ERI contraction (jk_build, stored) | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 69.9 | 0.0 | 0.0 |
| DUSK | commutator + diis + ri_k, ri_k_factor | 3.4 | 1.9 | 2.1 | 0.7 | 2.2 | 0.2 | 0.7 | 11.5 | 1.8 |
| DUSK | untimed | 1.3 | 1.1 | 0.7 | 0.4 | 0.5 | 0.1 | 0.5 | 3.7 | 1.1 |
| BITE | direct build_jk (jk_build, direct) | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 99.2 | 0.0 | 0.0 | 0.0 |
| BITE | stored_eri_setup | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 27.0 | 0.0 | 0.0 |
| BITE | B-tensor set-up (ri_btensor) | 13.7 | 11.2 | 6.8 | 4.8 | 12.4 | 0.0 | 0.0 | 12.9 | 3.4 |
| BITE | ao_values (share of xc_blocks) | 0.0 | 2.9 | 1.7 | 1.3 | 1.1 | 0.0 | 0.0 | 0.0 | 4.7 |
| BITE | ri_fitter + one_electron | 0.7 | 0.6 | 0.4 | 0.3 | 0.5 | 0.0 | 0.0 | 5.2 | 1.2 |
| libxc | libxc (share of xc_blocks) | 0.0 | 2.1 | 1.8 | 1.8 | 0.9 | 0.0 | 0.0 | 0.0 | 6.0 |

Ranked from these shares. DUSK's own code:

1. RI-K `dgemm` + `dsyrk` (MKL called from DUSK): 69 % of sucrose HF-RI, 52 % wB97X, 40 % B3LYP, 28 % alanine HF; 70 % for def2-TZVP HF-RI (845 functions, 24 threads, n = 3).
2. XC density + Vxc assembly (DUSK loops around MKL): 83 % of r2SCAN, 61 % of PBE, 36 % of B3LYP on sucrose, 51 % of alanine PBE; the two stages are 33 / 28 % of the PBE run and use about half and 41-50 % of the CPU time of `xc_blocks`.
3. Small-molecule overhead at many threads: alanine HF-RI at 24 threads spends 14 % in `guess`, 13 % in `fock_diag` and 11 % in commutator, DIIS and RI-K bookkeeping; `fock_diag` rises from 0.12 s (8-16 threads) to 0.46 s (32) on sucrose.
4. `ri_j`: 7-8 % of sucrose HF/PBE, speeds up only 1.4x from 1 to 8 threads (section 5).
5. `grid_build`: 5 % of sucrose PBE, 6 % of alanine PBE (3 s at 1 thread, 0.5 s at 16).

BITE's functions:

1. Direct `build_jk`: 99 % of HF direct on sucrose (70 s against 8.5 s for RI-JK, 24 threads); 94-97 % on alanine.
2. `stored_eri_setup`: 27 % of HF stored on sucrose (5.5 s of 20.4 s; 14.4 GB peak).
3. B-tensor set-up (`ri_btensor`): 14 % of HF-RI, 11 % of PBE, 12 % of wB97X, 17 % of def2-TZVP PBE (n = 3); scales 5.8x from 1 to 8 threads, 1.1x beyond.
4. `ao_values`: 3 % of sucrose PBE and 5 % of alanine PBE with the cache; without the cache the total is 13 % (sucrose) and 24 % (alanine) longer (section 6), so it matters where the cache does not fit.
5. `one_electron` + `ri_fitter`: below 1 % on sucrose, 5 % on alanine HF.

libxc: 2 % (sucrose) to 6 % (alanine PBE).

## 5. Thread scaling (group c, sucrose def2-SVP)

Interleaved over thread counts, n = 3 per cell (HF direct starts at 4 threads: one thread would take about 9 minutes per run). Efficiency = speed-up x t_min / t, with the speed-up
formed per round. Interval for n = 3 is about min to max.

total time s [95 %], n = 3 per cell (n = 3 gives an interval that is little more than min to max); eff = parallel efficiency relative to the smallest thread count of the method (1; HF direct: 4)

| threads | hf-ri | pbe-ri | b3lyp-ri | hf-direct |
|---|---|---|---|---|
| 1 | 31.40 [31.32, 31.41], eff 1.00 | 39.01 [38.97, 39.04], eff 1.00 | 63.47 [63.31, 63.52], eff 1.00 | - |
| 2 | 17.55 [17.53, 17.67], eff 0.89 | 21.45 [21.34, 21.52], eff 0.91 | 36.22 [35.88, 36.28], eff 0.88 | - |
| 4 | 11.35 [11.30, 11.45], eff 0.69 | 13.94 [13.82, 13.98], eff 0.70 | 23.02 [22.90, 23.09], eff 0.69 | 113.50 [113.34, 115.05], eff 1.00 |
| 8 | 8.24 [8.22, 8.61], eff 0.48 | 10.09 [10.06, 10.11], eff 0.48 | 16.84 [16.79, 16.86], eff 0.47 | 78.46 [78.19, 78.66], eff 0.72 |
| 12 | 7.80 [7.79, 7.85], eff 0.33 | 9.54 [9.50, 9.57], eff 0.34 | 15.94 [15.92, 17.04], eff 0.33 | 71.60 [71.48, 72.83], eff 0.53 |
| 16 | 7.76 [7.72, 7.76], eff 0.25 | 9.55 [9.53, 9.73], eff 0.26 | 15.76 [15.72, 15.80], eff 0.25 | 69.27 [69.04, 72.63], eff 0.41 |
| 24 | 8.48 [8.42, 8.53], eff 0.15 | 10.42 [10.38, 10.50], eff 0.16 | 17.33 [16.96, 17.33], eff 0.15 | 71.60 [69.98, 71.74], eff 0.27 |
| 32 | 8.81 [8.80, 8.81], eff 0.11 | 10.96 [10.88, 10.97], eff 0.11 | 17.78 [17.68, 17.80], eff 0.11 | 71.29 [70.23, 71.68], eff 0.20 |

section times in s (median of 3); x = ratio of the two thread counts (above 1 = faster with more threads)

| method | section | t_min | t=8 | t=12 | t=16 | t=24 | t=32 | t_min -> 8 (x) | 8 -> 16 (x) | 8 -> 32 (x) |
|---|---|---|---|---|---|---|---|---|---|---|
| hf-ri | ri_k_dgemm | 14.87 | 3.74 | 3.54 | 3.67 | 3.96 | 4.12 | 4.0 | 1.02 | 0.91 |
| hf-ri | ri_k_dsyrk | 7.62 | 2.13 | 1.98 | 1.77 | 1.85 | 1.88 | 3.6 | 1.21 | 1.14 |
| hf-ri | ri_btensor | 7.24 | 1.24 | 1.15 | 1.14 | 1.16 | 1.18 | 5.8 | 1.09 | 1.05 |
| hf-ri | ri_j | 0.97 | 0.67 | 0.65 | 0.65 | 0.65 | 0.64 | 1.4 | 1.04 | 1.05 |
| hf-ri | fock_diag | 0.19 | 0.12 | 0.12 | 0.14 | 0.36 | 0.46 | 1.5 | 0.91 | 0.27 |
| pbe-ri | xc_blocks | 26.54 | 6.79 | 6.41 | 6.45 | 6.91 | 7.27 | 3.9 | 1.05 | 0.93 |
| pbe-ri | ri_btensor | 7.34 | 1.26 | 1.15 | 1.14 | 1.18 | 1.17 | 5.8 | 1.10 | 1.08 |
| pbe-ri | grid_build | 3.17 | 0.58 | 0.52 | 0.49 | 0.53 | 0.55 | 5.5 | 1.18 | 1.06 |
| pbe-ri | ri_j | 1.14 | 0.80 | 0.76 | 0.75 | 0.76 | 0.75 | 1.4 | 1.07 | 1.06 |
| pbe-ri | fock_diag | 0.22 | 0.16 | 0.16 | 0.17 | 0.43 | 0.54 | 1.4 | 0.95 | 0.29 |
| b3lyp-ri | xc_blocks | 25.36 | 6.54 | 6.26 | 6.32 | 6.72 | 7.00 | 3.9 | 1.03 | 0.93 |
| b3lyp-ri | ri_k_dgemm | 16.87 | 4.45 | 4.19 | 4.24 | 4.65 | 4.87 | 3.8 | 1.05 | 0.91 |
| b3lyp-ri | ri_k_dsyrk | 8.74 | 2.63 | 2.37 | 2.09 | 2.21 | 2.21 | 3.3 | 1.26 | 1.19 |
| b3lyp-ri | ri_btensor | 7.30 | 1.25 | 1.16 | 1.14 | 1.16 | 1.18 | 5.8 | 1.10 | 1.06 |
| b3lyp-ri | grid_build | 3.18 | 0.55 | 0.53 | 0.50 | 0.56 | 0.54 | 5.8 | 1.11 | 1.01 |
| b3lyp-ri | fock_diag | 0.21 | 0.14 | 0.15 | 0.15 | 0.38 | 0.49 | 1.5 | 0.92 | 0.29 |
| hf-direct | jk_build | 113.15 | 78.12 | 71.26 | 68.91 | 71.00 | 70.61 | 1.4 | 1.13 | 1.11 |

What stops scaling:

* Up to 4 threads efficiency is 0.69-0.70 for the RI methods; at 8 threads 0.47-0.48 (speed-up 3.8x). The big sections `ri_k_dgemm` (3.8-4.0x at 8 threads), `xc_blocks` (3.9x) and `ri_k_dsyrk` (3.3-3.6x)
  scale about as the whole; `ri_btensor` and `grid_build` scale best (5.5-5.8x), `ri_j` hardly (1.4x) and is then a fixed 0.65-0.80 s.
* Beyond 8 threads: 12 and 16 threads gain 5-6 % for the RI methods (HF-RI 8.24 [8.22, 8.61] s at 8, 7.76 [7.72, 7.76] s at 16; PBE 10.09 to 9.55; B3LYP 16.84 to 15.76) and 12 % for HF direct (78.5 to 69.3 s).
  24 and 32 threads are slower than 16 for the RI methods: HF-RI 8.48 [8.42, 8.53] and 8.81 [8.80, 8.81] s (HF direct: 12 to 32 threads are no difference, intervals overlap). `ri_k_dgemm` and `xc_blocks` are 0.91-0.93x as fast at 32 as at 8, `fock_diag` grows (section 4),
  `ri_k_dsyrk`, `ri_btensor`, `grid_build` stay flat or gain. 16 threads fill the 8 P-cores with both hyper-threads; 24 and 32 add E-cores. No affinity was set, so how threads were placed is not known.
* With n = 7 in group a: DUSK 24 threads against 8 threads, time ratio 1.04 [1.03, 1.04] (sucrose HF-RI), 1.06 [1.04, 1.06] (PBE), 1.01 [1.00, 1.03] (B3LYP); 32 threads 1.08 [1.06, 1.09] (HF-RI);
  alanine HF-RI 1.41 [1.37, 1.46], PBE 1.03 [1.02, 1.04], B3LYP 1.07 [1.05, 1.10].
* occ shows the same plateau, measured at 8, 24 (and 32) threads only (not at 1-4 or 12-16): 24 against 8 threads, occ SCF time ratio: sucrose HF 1.03 [1.02, 1.03], PBE 0.95 [0.94, 0.96], B3LYP 0.98 [0.97, 0.99];
  32 threads HF 1.03 [1.02, 1.04]; alanine HF 1.03 [1.01, 1.05], PBE 0.99 [0.96, 1.02] (no difference), B3LYP 0.98 [0.97, 1.00]. So occ also gains nothing beyond 8 threads (within -5 % to +3 %), and its single-thread scaling was not measured.

Practical optimum for DUSK on this machine: 12 threads for all four methods (HF-RI 7.80, PBE 9.54, B3LYP 15.94, HF direct 71.6 s: within 1-3.5 % of the fastest measured count, which was 16 for three methods and 12 for PBE);
8 threads reach 94-95 % (RI) or 88 % (HF direct) of the fastest speed and are the choice if cores are shared. More than 16 threads should not be used. For molecules of alanine size (0.1-1 s), use 8 or fewer: scaling was measured only at 8 and 24 there, 24 is slower.

## 6. Option effects (group d, 24 threads)

Interleaved A/B, first arm is the reference; ratio = arm / reference of total time and of time per iteration. Group d ran in pass 1 only: n = 3 for alanine and some sucrose blocks, n = 2 elsewhere (marked "no interval").

| block | arm | n | total s | iterations | total ratio | s/iter ratio | peak GB | max abs E difference to reference (Eh) |
|---|---|---|---|---|---|---|---|---|
| aocache/alanine/pbe-ri | cache-on | 3 | 0.70 [0.70, 0.72] | 16 | (reference) | (reference) | 0.56 | - |
| aocache/alanine/pbe-ri | cache-off | 3 | 0.86 [0.86, 0.92] | 16 | 1.24 [1.20, 1.31] | 1.24 [1.20, 1.31] | 0.19 | 0.0e+00 |
| aocache/sucrose/pbe-ri | cache-on | 3 | 11.42 [11.27, 11.50] | 12 | (reference) | (reference) | 4.59 | - |
| aocache/sucrose/pbe-ri | cache-off | 3 | 13.03 [12.83, 13.10] | 12 | 1.13 [1.12, 1.16] | 1.13 [1.12, 1.16] | 1.79 | 0.0e+00 |
| grid/sucrose/pbe-ri | grid2 | 3 | 7.43 [6.90, 7.54] | 12 | (reference) | (reference) | 3.33 | - |
| grid/sucrose/pbe-ri | grid3 | 3 | 10.53 [10.50, 10.74] | 12 | 1.44 [1.40, 1.52] | 1.45 [1.40, 1.52] | 4.59 | 3.9e-05 |
| grid/sucrose/pbe-ri | grid4 | 3 | 17.41 [17.37, 17.69] | 12 | 2.38 [2.30, 2.53] | 2.38 [2.31, 2.53] | 7.36 | 3.0e-05 |
| guess/alanine/pbe-ri | sad | 3 | 0.70 [0.68, 0.78] | 16 | (reference) | (reference) | 0.56 | - |
| guess/alanine/pbe-ri | core | 3 | 6.37 [6.36, 6.42] | 14 | 9.12 [8.13, 9.45] | 10.45 [9.31, 10.83] | 0.57 | 1.1e-11 |
| guess/alanine/pbe-ri | small | 3 | 0.93 [0.85, 0.94] | 16 | 1.33 [1.08, 1.38] | 1.33 [1.08, 1.38] | 0.57 | 6.7e-12 |
| guess/sucrose/hf-ri | sad | 2 | 8.51 | 10 | (reference) | (reference) | 1.77 | - |
| guess/sucrose/hf-ri | core | 2 | 223.67 | 29 | 26.29 (n=2, no interval) | 9.08 (n=2, no interval) | 1.79 | 4.0e-10 |
| guess/sucrose/hf-ri | small | 2 | 9.25 | 10 | 1.09 (n=2, no interval) | 1.09 (n=2, no interval) | 1.77 | 8.9e-11 |
| incremental/alanine/hf-direct | incr-on | 3 | 1.11 [1.11, 1.12] | 11 | (reference) | (reference) | 0.12 | - |
| incremental/alanine/hf-direct | incr-off | 3 | 1.18 [1.17, 1.19] | 11 | 1.06 [1.05, 1.07] | 1.06 [1.05, 1.07] | 0.12 | 1.2e-11 |
| incremental/sucrose/hf-direct | incr-on | 2 | 71.06 | 10 | (reference) | (reference) | 0.29 | - |
| incremental/sucrose/hf-direct | incr-off | 2 | 87.79 | 10 | 1.24 (n=2, no interval) | 1.24 (n=2, no interval) | 0.30 | 2.0e-10 |
| secondorder/sucrose/hf-ri | so-auto | 2 | 8.55 | 10 | (reference) | (reference) | 1.77 | - |
| secondorder/sucrose/hf-ri | so-off | 2 | 8.48 | 10 | 0.99 (n=2, no interval) | 0.99 (n=2, no interval) | 1.77 | 0.0e+00 |
| secondorder/sucrose/hf-ri | so-on | 2 | 78.23 | 6 | 9.15 (n=2, no interval) | 15.26 (n=2, no interval) | 1.79 | 3.3e-10 |
| secondorder/sucrose/pbe-ri | so-auto | 2 | 10.41 | 12 | (reference) | (reference) | 4.59 | - |
| secondorder/sucrose/pbe-ri | so-off | 2 | 10.44 | 12 | 1.00 (n=2, no interval) | 1.00 (n=2, no interval) | 4.59 | 0.0e+00 |
| secondorder/sucrose/pbe-ri | so-on | 2 | 67.75 | 6 | 6.51 (n=2, no interval) | 13.02 (n=2, no interval) | 4.61 | 1.2e-10 |
| uhf/sucrose/hf-ri | rhf | 3 | 9.30 [9.21, 9.30] | 10 | (reference) | (reference) | 1.77 | - |
| uhf/sucrose/hf-ri | uhf | 3 | 16.29 [16.22, 16.33] | 10 | 1.76 [1.75, 1.76] | 1.76 [1.75, 1.76] | 2.03 | 1.9e-11 |

* No difference: none of the n >= 3 comparisons. The n = 2 pairs SecondOrder auto against off (0.99 HF-RI, 1.00 PBE, identical iterations and energies) have no interval: not distinguishable from 1 in this data, but not proven equal.
* AO cache off: 24 % [20, 31] slower for alanine PBE, 13 % [12, 16] for sucrose PBE, for 0.34x (alanine) and 0.39x (sucrose) of the memory; energy identical.
* Grid level 2 / 3 / 4 (sucrose PBE): 1 / 1.44 [1.40, 1.52] / 2.38 [2.30, 2.53]; level 3 is 3.9e-5 Eh and level 4 3.0e-5 Eh from level 2.
* Incremental Fock (HF direct): off costs 6 % [5, 7] on alanine; 24 % on sucrose (n = 2, no interval); energies equal to 2e-10.
* SecondOrder forced on: 9.2x (HF-RI) and 6.5x (PBE) the time of auto, with 6 against 10-12 iterations (n = 2). Auto matched off in time, iterations and energy in both cases.
* Guess: core against SAD is 9.1x [8.1, 9.5] on alanine PBE (14 against 16 iterations) and 26x on sucrose HF-RI (29 against 10 iterations, n = 2); the small-basis guess 1.33x [1.08, 1.38] (alanine PBE, n = 3), 1.09x (sucrose HF-RI, n = 2): SAD is the best of the three.
* UHF instead of RHF for the closed-shell sucrose HF-RI: 1.76 [1.75, 1.76] times as long, same iterations, same energy to 2e-11 Eh, 2.03 against 1.77 GB.

## 7. Size scaling (group e, polyglycines, 24 threads)

n = 2 per size (the warm-up and one more run), so the intervals of the fits only reproduce the spread of two runs and say nothing about model error; the local exponents show the curvature.

**gly/hf-ri**

| nbf | atoms | n | total s | iterations | s/iter | local exponent of s/iter from the previous size | peak GB |
|---|---|---|---|---|---|---|---|
| 379 | 38 | 2 | 5.0 | 12 | 0.42 | - | 1.4 |
| 592 | 59 | 2 | 22.6 | 12 | 1.88 | 3.37 | 2.5 |
| 805 | 80 | 2 | 64.2 | 12 | 5.35 | 3.40 | 4.1 |
| 1089 | 108 | 2 | 190.5 | 12 | 15.87 | 3.60 | 7.2 |

fitted exponents against nbf (log-log slope through per-size medians; interval resamples the runs within a size, n = 2 per size):

| quantity | exponent [95 %] | sizes |
|---|---|---|
| total time | 3.43 [3.42, 3.44] | 4 |
| time per iteration | 3.43 [3.43, 3.44] | 4 |
| peak working set | 1.58 [1.58, 1.58] | 4 |
| section ri_btensor | 3.55 [3.54, 3.57] | 4 |
| section ri_k_dgemm | 3.20 [3.19, 3.21] | 4 |
| section ri_k_dsyrk | 4.11 [4.10, 4.12] | 4 |

**gly/pbe-ri**

| nbf | atoms | n | total s | iterations | s/iter | local exponent of s/iter from the previous size | peak GB |
|---|---|---|---|---|---|---|---|
| 379 | 38 | 2 | 4.6 | 13 | 0.35 | - | 2.7 |
| 592 | 59 | 2 | 12.0 | 14 | 0.86 | 1.99 | 5.0 |
| 805 | 80 | 2 | 25.2 | 15 | 1.68 | 2.19 | 7.8 |

fitted exponents against nbf (log-log slope through per-size medians; interval resamples the runs within a size, n = 2 per size):

| quantity | exponent [95 %] | sizes |
|---|---|---|
| total time | 2.25 [2.25, 2.26] | 3 |
| time per iteration | 2.06 [2.06, 2.07] | 3 |
| peak working set | 1.41 [1.41, 1.41] | 3 |
| section ri_btensor | 3.67 [3.64, 3.69] | 3 |
| section grid_build | 2.81 [2.74, 2.87] | 3 |
| section ri_j | 2.29 [2.28, 2.29] | 3 |
| section xc_blocks | 1.49 [1.48, 1.49] | 3 |
| section fock_diag | 2.22 [2.20, 2.24] | 3 |

HF RI-JK grows with about nbf^3.4 per iteration and nbf^1.6 in memory (7.2 GB at 1089 functions); the local exponent rises from 3.4 to 3.6, so it is not a pure power law; `ri_k_dsyrk` fits 4.1 and `ri_btensor` 3.6,
`ri_k_dgemm` 3.2. PBE RI-J grows more slowly (2.06 per iteration, 2.25 total, because the iteration count grows 13 to 15), with `xc_blocks` at 1.49 and `ri_btensor` at 3.67: the B tensor grows fastest.
gly15 (1089 functions) ran for HF only; PBE was run to gly11 (805 functions) by design.

## 8. Not measured

* ECP cases (HI, CH3I, I2): `dusk_bench` never calls `SCF::set_ecp`; needs a change in `bench\bench_scf.cpp` plus an occ run per case.
* gly15 against occ, and any occ timing of group e: the driver left occ out (the estimated occ time exceeded 10 minutes).
* def2-TZVP against occ (DFT or HF): only DUSK ran (sucrose def2-TZVP HF-RI 38.5 [37.1, 43.3] s, PBE-RI 39.4 [37.6, 40.3] s, n = 3). Needs occ arms for these blocks.
* Exact-integral comparison: DUSK's HF direct and stored were timed (sucrose 70 s and 20 s at 24 threads), occ's exact four-centre path exists only through the MP2 trick, which hangs in `exit()`: no occ number. Needs a kill-after-SCF occ arm and a timing from its log.
* occ at 1, 2, 4, 12, 16 threads, occ r2SCAN at 8 threads, occ for open-shell cases, wB97X against occ, sucrose r2SCAN pass 2.
* An idle machine. Background load was 8-11 % (median per run, up to 21 %), no core pinning, Balanced power plan. An idle, pinned run would narrow no interval here but could move the ratios by a few percent, and could change the thread-scaling beyond 8.
* Group d and e have n = 2-3: more rounds are needed for intervals on the SecondOrder, guess and incremental comparisons and for the size exponents; gly15 PBE was not run.
* What is inside occ's SCF time, and whether the two programs count iterations alike (section 3.3).
* BITE's internals (only the sections seen from DUSK are timed).

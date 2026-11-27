# Overnight benchmark summary: 2026-11-27_overnight2.csv

commit e85d50d, first row 2026-11-27T01:59:53, last row 2026-11-27T02:16:46; start note: started 600 s after the start time with the lock still present ('RELEASED by BITE 2026-11-26 22:26:52 - run ended, stale file, safe to delete or ')
affinity/env (inherited, default): KMP_AFFINITY=unset, OMP_PROC_BIND=unset, OMP_PLACES=unset; OMP/MKL_NUM_THREADS = thread argument; priority normal.

Statistics: median with a 95 % bootstrap percentile interval of the median (2000 resamples, seed 20261127); no interval for n < 3. n = runs used, always shown. Ratios are formed per round (both arms ran in the same round, interleaved) and carry their own interval; 'no difference' = the interval contains 1. The first run of every case is a warm-up (flagged `warmup` in the CSV): INCLUDED here; rerun with `--no-warmup` for the version without.

Machine: i9-13900, 8 P-cores with hyper-threading (16 threads) + 16 E-cores (16 threads) = 32 logical CPUs. Thread counts up to 16 can sit on P-cores alone, 24 and 32 add E-cores and hyper-thread siblings, so parallel efficiency at 12-32 threads is not comparable with the ideal 1/threads: the cores differ in speed.

## a. dusk vs occ (same basis def2-SVP, def2-universal-jkfit, same threads)

occ SCF s = occ's own 'SCF energy converged after' time; occ proc s = process wall time; dusk run = SCF::run, total = construction + run. ms-occconv = dusk with occ's convergence rule (E_elec from occ), ms-default = dusk default convergence. Ratios dusk/occ. DFT grids differ between the programs (unequal work).

| case (mol/method/threads) | occ SCF s | occ proc s | ms-occconv run s | ms-occconv total s | iterations ms/occ | ms s/iter | occ s/iter | ratio run/SCF | ratio total/proc | ratio per iteration | ms-default run s | ms-default iterations | default run / occ SCF |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| alanine/hf-ri/t8 | 0.102 [0.099, 0.104] (n=7) | 0.26 [0.25, 0.27] (n=7) | 0.112 [0.109, 0.115] (n=7) | 0.11 [0.11, 0.12] (n=7) | 9/10 | 0.0124 [0.0121, 0.0128] (n=7) | 0.0102 [0.0099, 0.0104] (n=7) | 1.12 [1.07, 1.14] (n=7) | 0.45 [0.43, 0.46] (n=7) | 1.24 [1.18, 1.27] (n=7) | 0.126 [0.125, 0.127] (n=7) | 11 | 1.22 [1.21, 1.28] (n=7) |
| alanine/pbe-ri/t8 | 0.810 [0.805, 0.813] (n=7) | 1.00 [0.99, 1.02] (n=7) | 0.595 [0.585, 0.602] (n=7) | 0.60 [0.59, 0.60] (n=7) | 14/14 | 0.0425 [0.0418, 0.0430] (n=7) | 0.0579 [0.0575, 0.0581] (n=7) | 0.72 [0.72, 0.76] (n=7) | 0.59 [0.58, 0.61] (n=7) | 0.72 [0.72, 0.76] (n=7) | 0.652 [0.644, 0.677] (n=7) | 16 | 0.81 [0.79, 0.84] (n=7) |
| alanine/b3lyp-ri/t8 | 0.719 [0.711, 0.725] (n=7) | 0.92 [0.91, 0.92] (n=7) | 0.642 [0.633, 0.666] (n=7) | 0.64 [0.63, 0.67] (n=7) | 12/11 | 0.0535 [0.0528, 0.0555] (n=7) | 0.0653 [0.0646, 0.0659] (n=7) | 0.90 [0.88, 0.92] (n=7) | 0.70 [0.70, 0.73] (n=7) | 0.83 [0.81, 0.84] (n=7) | 0.727 [0.706, 0.732] (n=7) | 14 | 1.00 [0.98, 1.03] (n=7) no difference |
| alanine/r2scan-ri/t8 | 1.737 [1.704, 1.749] (n=7) | 1.92 [1.89, 1.95] (n=7) | 1.161 [1.156, 1.168] (n=7) | 1.16 [1.16, 1.17] (n=7) | 13/13 | 0.0893 [0.0889, 0.0898] (n=7) | 0.1336 [0.1311, 0.1345] (n=7) | 0.67 [0.66, 0.68] (n=7) | 0.60 [0.60, 0.62] (n=7) | 0.67 [0.66, 0.68] (n=7) | 1.293 [1.275, 1.302] (n=7) | 15 | 0.74 [0.74, 0.76] (n=7) |
| alanine/hf-ri/t24 | 0.102 [0.101, 0.104] (n=7) | 0.27 [0.26, 0.27] (n=7) | 0.160 [0.158, 0.162] (n=7) | 0.16 [0.16, 0.16] (n=7) | 9/10 | 0.0178 [0.0176, 0.0180] (n=7) | 0.0102 [0.0101, 0.0104] (n=7) | 1.56 [1.50, 1.62] (n=7) | 0.61 [0.60, 0.62] (n=7) | 1.73 [1.67, 1.80] (n=7) | 0.174 [0.172, 0.176] (n=7) | 11 | 1.70 [1.69, 1.76] (n=7) |
| alanine/pbe-ri/t24 | 0.815 [0.801, 0.831] (n=7) | 1.00 [0.99, 2.02] (n=7) | 0.610 [0.608, 0.623] (n=7) | 0.61 [0.61, 0.63] (n=7) | 14/14 | 0.0436 [0.0434, 0.0445] (n=7) | 0.0582 [0.0572, 0.0593] (n=7) | 0.75 [0.73, 0.77] (n=7) | 0.61 [0.30, 0.63] (n=7) | 0.75 [0.73, 0.77] (n=7) | 0.673 [0.665, 0.691] (n=7) | 16 | 0.83 [0.80, 0.86] (n=7) |
| alanine/b3lyp-ri/t24 | 0.705 [0.698, 0.708] (n=7) | 0.90 [0.89, 0.91] (n=7) | 0.688 [0.679, 0.696] (n=7) | 0.69 [0.68, 0.70] (n=7) | 12/11 | 0.0573 [0.0566, 0.0580] (n=7) | 0.0641 [0.0634, 0.0644] (n=7) | 0.97 [0.96, 1.00] (n=7) | 0.77 [0.75, 0.78] (n=7) | 0.89 [0.88, 0.91] (n=7) | 0.755 [0.743, 0.767] (n=7) | 14 | 1.08 [1.05, 1.09] (n=7) |
| alanine/r2scan-ri/t24 | 1.581 (n=1) | 1.79 (n=1) | 1.108 (n=1) | 1.11 (n=1) | 13/13 | 0.0852 (n=1) | 0.1216 (n=1) | 0.70 (n=1, too few for an interval) | 0.62 (n=1, too few for an interval) | 0.70 (n=1, too few for an interval) | 1.224 (n=1) | 15 | 0.77 (n=1, too few for an interval) |

## c. thread scaling, sucrose def2-SVP

speed-up = median total(1 thread) / median total(t); efficiency = speed-up / t (threads above 8 use E-cores / siblings, see header). Sections: median seconds per thread count, the 5 sections with the largest time at 1 thread; the one whose speed-up lags is where scaling stops.

## b. method/backend matrix (dusk, default options, grid 3); includes the default arm of group a

total = construction + run; s/iter = run / iterations; sections = the 4 largest exclusive section times (s, median).

| case | threads | nbf | total s | iterations | s/iter | peak GB | sections (s) |
|---|---|---|---|---|---|---|---|
| alanine def2-svp b3lyp-ri | 8 | 119 | 0.73 [0.71, 0.73] (n=7) | 14 | 0.052 | 0.59 | xc_blocks 0.43, xc 0.06, ri_k_dgemm 0.05, grid_build 0.04 |
| alanine def2-svp b3lyp-ri | 24 | 119 | 0.76 [0.74, 0.77] (n=7) | 14 | 0.054 | 0.63 | xc_blocks 0.39, xc 0.07, ri_k_dgemm 0.06, grid_build 0.04 |
| alanine def2-svp hf-ri | 8 | 119 | 0.13 [0.13, 0.13] (n=7) | 11 | 0.011 | 0.10 | ri_k_dgemm 0.03, ri_btensor 0.02, ri_j 0.01, ri_k_dsyrk 0.01 |
| alanine def2-svp hf-ri | 24 | 119 | 0.18 [0.18, 0.18] (n=7) | 11 | 0.016 | 0.13 | ri_k_dgemm 0.04, guess 0.03, ri_btensor 0.02, fock_diag 0.02 |
| alanine def2-svp pbe-ri | 8 | 119 | 0.65 [0.65, 0.68] (n=7) | 16 | 0.041 | 0.53 | xc_blocks 0.46, xc 0.06, grid_build 0.04, ri_j 0.03 |
| alanine def2-svp pbe-ri | 24 | 119 | 0.68 [0.67, 0.69] (n=7) | 16 | 0.042 | 0.56 | xc_blocks 0.42, xc 0.07, grid_build 0.04, fock_diag 0.03 |
| alanine def2-svp r2scan-ri | 8 | 119 | 1.29 [1.28, 1.30] (n=7) | 15 | 0.086 | 0.52 | xc_blocks 1.10, xc 0.06, grid_build 0.04, ri_j 0.02 |
| alanine def2-svp r2scan-ri | 24 | 119 | 1.23 (n=1) | 15 | 0.082 | 0.56 | xc_blocks 0.97, xc 0.07, grid_build 0.04, fock_diag 0.03 |

## d. effect of options (interleaved A/B, 24 threads); first arm of each block is the reference, ratio = arm / reference

| block | arm | total s | iterations | total ratio | s/iter ratio | peak GB | energy (median) |
|---|---|---|---|---|---|---|---|

## e. size scaling (polyglycines, 24 threads)

exponent = slope of log(quantity) against log(nbf), fitted to the per-size medians; interval = bootstrap percentile resampling the runs within each size.

## Dropped, skipped, failed and timed-out cases

none

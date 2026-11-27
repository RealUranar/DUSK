# Overnight benchmark summary: 2026-11-26_overnight.csv

commit e85d50d, first row 2026-11-26T22:36:55, last row 2026-11-27T01:49:19; start note: started 600 s after the start time with the lock still present ('RELEASED by BITE 2026-11-26 22:26:52 - run ended, stale file, safe to delete or ')
affinity/env (inherited, default): KMP_AFFINITY=unset, OMP_PROC_BIND=unset, OMP_PLACES=unset; OMP/MKL_NUM_THREADS = thread argument; priority normal.

Statistics: median with a 95 % bootstrap percentile interval of the median (2000 resamples, seed 20261127); no interval for n < 3. n = runs used, always shown. Ratios are formed per round (both arms ran in the same round, interleaved) and carry their own interval; 'no difference' = the interval contains 1. The first run of every case is a warm-up (flagged `warmup` in the CSV): INCLUDED here; rerun with `--no-warmup` for the version without.

Machine: i9-13900, 8 P-cores with hyper-threading (16 threads) + 16 E-cores (16 threads) = 32 logical CPUs. Thread counts up to 16 can sit on P-cores alone, 24 and 32 add E-cores and hyper-thread siblings, so parallel efficiency at 12-32 threads is not comparable with the ideal 1/threads: the cores differ in speed.

## a. dusk vs occ (same basis def2-SVP, def2-universal-jkfit, same threads)

occ SCF s = occ's own 'SCF energy converged after' time; occ proc s = process wall time; dusk run = SCF::run, total = construction + run. ms-occconv = dusk with occ's convergence rule (E_elec from occ), ms-default = dusk default convergence. Ratios dusk/occ. DFT grids differ between the programs (unequal work).

| case (mol/method/threads) | occ SCF s | occ proc s | ms-occconv run s | ms-occconv total s | iterations ms/occ | ms s/iter | occ s/iter | ratio run/SCF | ratio total/proc | ratio per iteration | ms-default run s | ms-default iterations | default run / occ SCF |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| alanine/hf-ri/t8 | 0.098 [0.097, 0.100] (n=7) | 0.26 [0.26, 0.26] (n=7) | 0.111 [0.108, 0.118] (n=7) | 0.11 [0.11, 0.12] (n=7) | 9/10 | 0.0123 [0.0120, 0.0131] (n=7) | 0.0098 [0.0097, 0.0100] (n=7) | 1.15 [1.12, 1.18] (n=7) | 0.43 [0.42, 0.47] (n=7) | 1.27 [1.24, 1.32] (n=7) | 0.123 [0.121, 0.127] (n=7) | 11 | 1.26 [1.21, 1.29] (n=7) |
| alanine/pbe-ri/t8 | 0.822 [0.820, 0.833] (n=7) | 1.02 [1.01, 2.02] (n=7) | 0.590 [0.581, 0.593] (n=7) | 0.59 [0.58, 0.59] (n=7) | 14/14 | 0.0421 [0.0415, 0.0424] (n=7) | 0.0587 [0.0585, 0.0595] (n=7) | 0.71 [0.70, 0.72] (n=7) | 0.57 [0.29, 0.59] (n=7) | 0.71 [0.70, 0.72] (n=7) | 0.648 [0.640, 0.660] (n=7) | 16 | 0.79 [0.78, 0.80] (n=7) |
| alanine/b3lyp-ri/t8 | 0.714 [0.698, 0.720] (n=7) | 0.90 [0.90, 0.91] (n=7) | 0.652 [0.647, 0.657] (n=7) | 0.65 [0.65, 0.66] (n=7) | 12/11 | 0.0544 [0.0539, 0.0548] (n=7) | 0.0649 [0.0634, 0.0655] (n=7) | 0.91 [0.90, 0.94] (n=7) | 0.72 [0.72, 0.73] (n=7) | 0.83 [0.83, 0.86] (n=7) | 0.707 [0.691, 0.720] (n=7) | 14 | 1.00 [0.97, 1.01] (n=7) no difference |
| alanine/r2scan-ri/t8 | 1.727 [1.690, 1.731] (n=7) | 1.93 [1.87, 1.94] (n=7) | 1.159 [1.152, 1.169] (n=7) | 1.16 [1.15, 1.17] (n=7) | 13/13 | 0.0891 [0.0886, 0.0899] (n=7) | 0.1328 [0.1300, 0.1331] (n=7) | 0.68 [0.67, 0.69] (n=7) | 0.61 [0.60, 0.62] (n=7) | 0.68 [0.67, 0.69] (n=7) | 1.293 [1.290, 1.312] (n=7) | 15 | 0.76 [0.74, 0.76] (n=7) |
| alanine/hf-ri/t24 | 0.101 [0.101, 0.106] (n=7) | 0.27 [0.26, 0.27] (n=7) | 0.159 [0.158, 0.161] (n=7) | 0.16 [0.16, 0.16] (n=7) | 9/10 | 0.0177 [0.0175, 0.0179] (n=7) | 0.0101 [0.0101, 0.0106] (n=7) | 1.57 [1.53, 1.60] (n=7) | 0.61 [0.60, 0.62] (n=7) | 1.74 [1.71, 1.78] (n=7) | 0.174 [0.173, 0.179] (n=7) | 11 | 1.69 [1.65, 1.74] (n=7) |
| alanine/pbe-ri/t24 | 0.806 [0.790, 0.806] (n=7) | 0.99 [0.99, 0.99] (n=7) | 0.613 [0.608, 0.619] (n=7) | 0.62 [0.61, 0.62] (n=7) | 14/14 | 0.0438 [0.0434, 0.0442] (n=7) | 0.0576 [0.0564, 0.0576] (n=7) | 0.77 [0.76, 0.77] (n=7) | 0.62 [0.61, 0.62] (n=7) | 0.77 [0.76, 0.77] (n=7) | 0.679 [0.668, 0.683] (n=7) | 16 | 0.85 [0.84, 0.85] (n=7) |
| alanine/b3lyp-ri/t24 | 0.704 [0.697, 0.722] (n=7) | 0.91 [0.90, 0.93] (n=7) | 0.715 [0.690, 0.723] (n=7) | 0.72 [0.69, 0.72] (n=7) | 12/11 | 0.0596 [0.0575, 0.0602] (n=7) | 0.0640 [0.0634, 0.0656] (n=7) | 1.00 [0.97, 1.03] (n=7) no difference | 0.78 [0.76, 0.80] (n=7) | 0.91 [0.89, 0.95] (n=7) | 0.777 [0.760, 0.816] (n=7) | 14 | 1.10 [1.09, 1.12] (n=7) |
| alanine/r2scan-ri/t24 | 1.605 [1.582, 1.608] (n=7) | 1.80 [1.79, 1.81] (n=7) | 1.101 [1.097, 1.117] (n=7) | 1.10 [1.10, 1.12] (n=7) | 13/13 | 0.0847 [0.0844, 0.0859] (n=7) | 0.1234 [0.1217, 0.1237] (n=7) | 0.69 [0.68, 0.69] (n=7) | 0.62 [0.61, 0.62] (n=7) | 0.69 [0.68, 0.69] (n=7) | 1.234 [1.226, 1.239] (n=7) | 15 | 0.77 [0.77, 0.78] (n=7) |
| sucrose/hf-ri/t8 | 7.605 [7.573, 7.650] (n=7) | 9.78 [9.75, 9.80] (n=7) | 7.076 [7.018, 7.138] (n=7) | 7.09 [7.03, 7.15] (n=7) | 8/9 | 0.8844 [0.8772, 0.8922] (n=7) | 0.8450 [0.8415, 0.8500] (n=7) | 0.93 [0.92, 0.94] (n=7) | 0.73 [0.72, 0.73] (n=7) | 1.05 [1.04, 1.06] (n=7) | 8.184 [8.128, 8.268] (n=7) | 10 | 1.08 [1.07, 1.09] (n=7) |
| sucrose/pbe-ri/t8 | 12.202 [12.131, 12.369] (n=7) | 15.35 [15.31, 15.41] (n=7) | 8.912 [8.755, 9.371] (n=7) | 8.92 [8.76, 9.38] (n=7) | 10/13 | 0.8912 [0.8755, 0.9371] (n=7) | 0.9386 [0.9332, 0.9514] (n=7) | 0.72 [0.72, 0.77] (n=7) | 0.57 [0.57, 0.62] (n=7) | 0.94 [0.93, 1.00] (n=7) | 9.917 [9.891, 10.093] (n=7) | 12 | 0.82 [0.81, 0.83] (n=7) |
| sucrose/b3lyp-ri/t8 | 18.709 [18.503, 18.823] (n=7) | 21.90 [20.92, 22.02] (n=7) | 14.790 [14.743, 14.884] (n=7) | 14.80 [14.75, 14.89] (n=7) | 9/12 | 1.6434 [1.6382, 1.6538] (n=7) | 1.5591 [1.5419, 1.5686] (n=7) | 0.79 [0.79, 0.80] (n=7) | 0.67 [0.67, 0.71] (n=7) | 1.05 [1.05, 1.07] (n=7) | 16.902 [16.752, 17.166] (n=7) | 11 | 0.91 [0.90, 0.92] (n=7) |
| sucrose/hf-ri/t24 | 7.826 [7.761, 7.870] (n=7) | 9.87 [9.85, 9.88] (n=7) | 7.367 [7.349, 7.396] (n=7) | 7.38 [7.36, 7.41] (n=7) | 8/9 | 0.9209 [0.9186, 0.9245] (n=7) | 0.8696 [0.8624, 0.8744] (n=7) | 0.95 [0.94, 0.95] (n=7) | 0.75 [0.75, 0.75] (n=7) | 1.06 [1.06, 1.07] (n=7) | 8.488 [8.472, 8.509] (n=7) | 10 | 1.09 [1.08, 1.09] (n=7) |
| sucrose/pbe-ri/t24 | 11.602 [11.516, 11.631] (n=7) | 13.98 [13.88, 14.94] (n=7) | 9.333 [9.274, 9.405] (n=7) | 9.34 [9.28, 9.41] (n=7) | 10/13 | 0.9333 [0.9274, 0.9405] (n=7) | 0.8924 [0.8859, 0.8947] (n=7) | 0.81 [0.80, 0.82] (n=7) | 0.67 [0.63, 0.67] (n=7) | 1.05 [1.04, 1.06] (n=7) | 10.495 [10.436, 10.545] (n=7) | 12 | 0.91 [0.90, 0.91] (n=7) |
| sucrose/b3lyp-ri/t24 | 18.346 [18.244, 18.407] (n=7) | 21.53 [21.49, 21.59] (n=7) | 14.985 [14.937, 15.008] (n=7) | 14.99 [14.95, 15.02] (n=7) | 9/12 | 1.6650 [1.6597, 1.6675] (n=7) | 1.5288 [1.5203, 1.5339] (n=7) | 0.82 [0.81, 0.82] (n=7) | 0.70 [0.69, 0.70] (n=7) | 1.09 [1.08, 1.09] (n=7) | 17.153 [17.026, 17.174] (n=7) | 11 | 0.93 [0.93, 0.94] (n=7) |
| sucrose/r2scan-ri/t24 | 25.599 [25.589, 25.659] (n=7) | 28.03 [27.95, 28.11] (n=7) | 21.553 [21.462, 22.038] (n=7) | 21.56 [21.47, 22.05] (n=7) | 9/12 | 2.3947 [2.3847, 2.4486] (n=7) | 2.1333 [2.1324, 2.1382] (n=7) | 0.84 [0.84, 0.86] (n=7) | 0.77 [0.77, 0.78] (n=7) | 1.12 [1.12, 1.14] (n=7) | 24.730 [24.649, 24.909] (n=7) | 11 | 0.97 [0.96, 0.97] (n=7) |
| sucrose/hf-ri/t32 | 7.844 [7.781, 7.888] (n=7) | 9.87 [9.85, 9.87] (n=7) | 7.624 [7.618, 7.662] (n=7) | 7.63 [7.63, 7.67] (n=7) | 8/9 | 0.9530 [0.9522, 0.9578] (n=7) | 0.8715 [0.8646, 0.8765] (n=7) | 0.97 [0.97, 0.98] (n=7) | 0.77 [0.77, 0.78] (n=7) | 1.09 [1.09, 1.10] (n=7) | 8.825 [8.764, 8.836] (n=7) | 10 | 1.12 [1.12, 1.14] (n=7) |

## c. thread scaling, sucrose def2-SVP

speed-up = median total(1 thread) / median total(t); efficiency = speed-up / t (threads above 8 use E-cores / siblings, see header). Sections: median seconds per thread count, the 5 sections with the largest time at 1 thread; the one whose speed-up lags is where scaling stops.

**sucrose/b3lyp-ri** (speed-up relative to 1 thread(s))

| threads | total s | speed-up | efficiency | iterations | peak GB | xc_blocks | ri_k_dgemm | ri_k_dsyrk | ri_btensor | grid_build |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 63.47 [63.31, 63.52] (n=3) | 1.00 | 1.00 | 11 | 4.7 | 25.36 | 16.87 | 8.74 | 7.30 | 3.18 |
| 2 | 36.22 [35.88, 36.28] (n=3) | 1.75 | 0.88 | 11 | 4.7 | 14.28 | 9.68 | 5.22 | 3.72 | 1.72 |
| 4 | 23.02 [22.90, 23.09] (n=3) | 2.76 | 0.69 | 11 | 4.7 | 9.08 | 6.16 | 3.34 | 1.98 | 0.94 |
| 8 | 16.84 [16.79, 16.86] (n=3) | 3.77 | 0.47 | 11 | 4.7 | 6.54 | 4.45 | 2.63 | 1.25 | 0.55 |
| 12 | 15.94 [15.92, 17.04] (n=3) | 3.98 | 0.33 | 11 | 4.8 | 6.26 | 4.19 | 2.37 | 1.16 | 0.53 |
| 16 | 15.76 [15.72, 15.80] (n=3) | 4.03 | 0.25 | 11 | 4.8 | 6.32 | 4.24 | 2.09 | 1.14 | 0.50 |
| 24 | 17.33 [16.96, 17.33] (n=3) | 3.66 | 0.15 | 11 | 4.9 | 6.72 | 4.65 | 2.21 | 1.16 | 0.56 |
| 32 | 17.78 [17.68, 17.80] (n=3) | 3.57 | 0.11 | 11 | 5.0 | 7.00 | 4.87 | 2.21 | 1.18 | 0.54 |

**sucrose/hf-direct** (speed-up relative to 4 thread(s))

| threads | total s | speed-up | efficiency | iterations | peak GB | jk_build | fock_diag | commutator | diis | one_electron |
|---|---|---|---|---|---|---|---|---|---|---|
| 4 | 113.50 [113.34, 115.05] (n=3) | 1.00 | 1.00 | 10 | 0.1 | 113.15 | 0.12 | 0.10 | 0.03 | 0.01 |
| 8 | 78.46 [78.19, 78.66] (n=3) | 1.45 | 0.72 | 10 | 0.2 | 78.12 | 0.11 | 0.09 | 0.03 | 0.01 |
| 12 | 71.60 [71.48, 72.83] (n=3) | 1.59 | 0.53 | 10 | 0.2 | 71.26 | 0.12 | 0.09 | 0.04 | 0.01 |
| 16 | 69.27 [69.04, 72.63] (n=3) | 1.64 | 0.41 | 10 | 0.2 | 68.91 | 0.12 | 0.09 | 0.04 | 0.01 |
| 24 | 71.60 [69.98, 71.74] (n=3) | 1.59 | 0.26 | 10 | 0.3 | 71.00 | 0.31 | 0.10 | 0.04 | 0.01 |
| 32 | 71.29 [70.23, 71.68] (n=3) | 1.59 | 0.20 | 10 | 0.4 | 70.61 | 0.39 | 0.10 | 0.04 | 0.01 |

**sucrose/hf-ri** (speed-up relative to 1 thread(s))

| threads | total s | speed-up | efficiency | iterations | peak GB | ri_k_dgemm | ri_k_dsyrk | ri_btensor | ri_j | fock_diag |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 31.40 [31.32, 31.41] (n=3) | 1.00 | 1.00 | 10 | 1.6 | 14.87 | 7.62 | 7.24 | 0.97 | 0.19 |
| 2 | 17.55 [17.53, 17.67] (n=3) | 1.79 | 0.89 | 10 | 1.6 | 8.23 | 4.37 | 3.61 | 0.84 | 0.14 |
| 4 | 11.35 [11.30, 11.45] (n=3) | 2.77 | 0.69 | 10 | 1.6 | 5.28 | 2.83 | 1.99 | 0.79 | 0.12 |
| 8 | 8.24 [8.22, 8.61] (n=3) | 3.81 | 0.48 | 10 | 1.7 | 3.74 | 2.13 | 1.24 | 0.67 | 0.12 |
| 12 | 7.80 [7.79, 7.85] (n=3) | 4.02 | 0.34 | 10 | 1.7 | 3.54 | 1.98 | 1.15 | 0.65 | 0.12 |
| 16 | 7.76 [7.72, 7.76] (n=3) | 4.05 | 0.25 | 10 | 1.7 | 3.67 | 1.77 | 1.14 | 0.65 | 0.14 |
| 24 | 8.48 [8.42, 8.53] (n=3) | 3.70 | 0.15 | 10 | 1.8 | 3.96 | 1.85 | 1.16 | 0.65 | 0.36 |
| 32 | 8.81 [8.80, 8.81] (n=3) | 3.56 | 0.11 | 10 | 1.8 | 4.12 | 1.88 | 1.18 | 0.64 | 0.46 |

**sucrose/pbe-ri** (speed-up relative to 1 thread(s))

| threads | total s | speed-up | efficiency | iterations | peak GB | xc_blocks | ri_btensor | grid_build | ri_j | fock_diag |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 39.01 [38.97, 39.04] (n=3) | 1.00 | 1.00 | 12 | 4.4 | 26.54 | 7.34 | 3.17 | 1.14 | 0.22 |
| 2 | 21.45 [21.34, 21.52] (n=3) | 1.82 | 0.91 | 12 | 4.4 | 14.46 | 3.69 | 1.70 | 0.97 | 0.16 |
| 4 | 13.94 [13.82, 13.98] (n=3) | 2.80 | 0.70 | 12 | 4.4 | 9.42 | 1.98 | 0.97 | 0.92 | 0.15 |
| 8 | 10.09 [10.06, 10.11] (n=3) | 3.86 | 0.48 | 12 | 4.5 | 6.79 | 1.26 | 0.58 | 0.80 | 0.16 |
| 12 | 9.54 [9.50, 9.57] (n=3) | 4.09 | 0.34 | 12 | 4.5 | 6.41 | 1.15 | 0.52 | 0.76 | 0.16 |
| 16 | 9.55 [9.53, 9.73] (n=3) | 4.08 | 0.26 | 12 | 4.5 | 6.45 | 1.14 | 0.49 | 0.75 | 0.17 |
| 24 | 10.42 [10.38, 10.50] (n=3) | 3.74 | 0.16 | 12 | 4.6 | 6.91 | 1.18 | 0.53 | 0.76 | 0.43 |
| 32 | 10.96 [10.88, 10.97] (n=3) | 3.56 | 0.11 | 12 | 4.6 | 7.27 | 1.17 | 0.55 | 0.75 | 0.54 |

## b. method/backend matrix (dusk, default options, grid 3); includes the default arm of group a

total = construction + run; s/iter = run / iterations; sections = the 4 largest exclusive section times (s, median).

| case | threads | nbf | total s | iterations | s/iter | peak GB | sections (s) |
|---|---|---|---|---|---|---|---|
| alanine def2-svp b3lyp-ri | 8 | 119 | 0.71 [0.69, 0.72] (n=7) | 14 | 0.051 | 0.59 | xc_blocks 0.42, ri_k_dgemm 0.05, xc 0.05, grid_build 0.04 |
| alanine def2-svp b3lyp-ri | 24 | 119 | 0.78 [0.76, 0.82] (n=7) | 14 | 0.056 | 0.63 | xc_blocks 0.42, xc 0.07, ri_k_dgemm 0.06, grid_build 0.04 |
| alanine def2-svp hf-direct | 8 | 119 | 1.03 [1.01, 1.03] (n=3) | 11 | 0.093 | 0.03 | jk_build 0.99, guess 0.01, fock_diag 0.01, commutator 0.00 |
| alanine def2-svp hf-direct | 24 | 119 | 1.10 [1.10, 1.12] (n=3) | 11 | 0.100 | 0.12 | jk_build 1.04, guess 0.03, fock_diag 0.02, commutator 0.00 |
| alanine def2-svp hf-ri | 8 | 119 | 0.12 [0.12, 0.13] (n=7) | 11 | 0.011 | 0.10 | ri_k_dgemm 0.03, ri_btensor 0.02, ri_j 0.01, ri_k_dsyrk 0.01 |
| alanine def2-svp hf-ri | 24 | 119 | 0.18 [0.18, 0.18] (n=7) | 11 | 0.016 | 0.13 | ri_k_dgemm 0.04, fock_diag 0.03, guess 0.03, ri_btensor 0.02 |
| alanine def2-svp hf-stored | 8 | 119 | 0.26 [0.26, 0.27] (n=3) | 11 | 0.024 | 0.21 | jk_build 0.16, stored_eri_setup 0.07, guess 0.01, fock_diag 0.01 |
| alanine def2-svp hf-stored | 24 | 119 | 0.34 [0.33, 0.34] (n=3) | 11 | 0.030 | 0.23 | jk_build 0.22, stored_eri_setup 0.05, guess 0.03, fock_diag 0.02 |
| alanine def2-svp pbe-ri | 8 | 119 | 0.65 [0.64, 0.66] (n=7) | 16 | 0.040 | 0.53 | xc_blocks 0.45, xc 0.06, grid_build 0.04, ri_j 0.03 |
| alanine def2-svp pbe-ri | 24 | 119 | 0.68 [0.67, 0.69] (n=7) | 16 | 0.042 | 0.56 | xc_blocks 0.42, xc 0.08, grid_build 0.04, fock_diag 0.03 |
| alanine def2-svp r2scan-ri | 8 | 119 | 1.29 [1.29, 1.31] (n=7) | 15 | 0.086 | 0.52 | xc_blocks 1.10, xc 0.06, grid_build 0.04, ri_j 0.02 |
| alanine def2-svp r2scan-ri | 24 | 119 | 1.24 [1.23, 1.24] (n=7) | 15 | 0.082 | 0.56 | xc_blocks 0.97, xc 0.07, grid_build 0.04, fock_diag 0.03 |
| alanine def2-svp wb97x-ri | 8 | 119 | 0.68 [0.68, 0.68] (n=3) | 12 | 0.056 | 0.64 | xc_blocks 0.36, ri_k_dgemm 0.08, xc 0.04, ri_btensor 0.04 |
| alanine def2-svp wb97x-ri | 24 | 119 | 0.76 [0.73, 0.76] (n=3) | 12 | 0.063 | 0.70 | xc_blocks 0.35, ri_k_dgemm 0.10, xc 0.06, ri_btensor 0.05 |
| sucrose def2-svp b3lyp-ri | 8 | 432 | 16.91 [16.76, 17.18] (n=7) | 11 | 1.537 | 4.75 | xc_blocks 6.55, ri_k_dgemm 4.46, ri_k_dsyrk 2.65, ri_btensor 1.25 |
| sucrose def2-svp b3lyp-ri | 24 | 432 | 17.16 [17.04, 17.18] (n=7) | 11 | 1.559 | 4.92 | xc_blocks 6.72, ri_k_dgemm 4.62, ri_k_dsyrk 2.21, ri_btensor 1.18 |
| sucrose def2-svp hf-direct | 8 | 432 | 75.13 (n=2) | 10 | 7.512 | 0.18 | jk_build 74.80, fock_diag 0.11, commutator 0.09, diis 0.03 |
| sucrose def2-svp hf-direct | 24 | 432 | 70.00 (n=2) | 10 | 6.999 | 0.32 | jk_build 69.42, fock_diag 0.31, commutator 0.10, diis 0.04 |
| sucrose def2-svp hf-ri | 8 | 432 | 8.19 [8.14, 8.28] (n=7) | 10 | 0.818 | 1.67 | ri_k_dgemm 3.72, ri_k_dsyrk 2.09, ri_btensor 1.22, ri_j 0.67 |
| sucrose def2-svp hf-ri | 24 | 432 | 8.50 [8.48, 8.52] (n=7) | 10 | 0.849 | 1.77 | ri_k_dgemm 3.97, ri_k_dsyrk 1.88, ri_btensor 1.16, ri_j 0.65 |
| sucrose def2-svp hf-ri | 32 | 432 | 8.84 [8.77, 8.85] (n=7) | 10 | 0.883 | 1.82 | ri_k_dgemm 4.13, ri_k_dsyrk 1.87, ri_btensor 1.17, ri_j 0.64 |
| sucrose def2-svp hf-stored | 8 | 432 | 23.53 [23.49, 23.71] (n=3) | 10 | 2.352 | 14.32 | jk_build 16.30, stored_eri_setup 6.91, fock_diag 0.12, commutator 0.09 |
| sucrose def2-svp hf-stored | 24 | 432 | 20.37 [20.33, 20.44] (n=3) | 10 | 2.036 | 14.41 | jk_build 14.22, stored_eri_setup 5.51, fock_diag 0.32, commutator 0.10 |
| sucrose def2-svp pbe-ri | 8 | 432 | 9.93 [9.90, 10.10] (n=7) | 12 | 0.826 | 4.47 | xc_blocks 6.72, ri_btensor 1.23, ri_j 0.78, grid_build 0.58 |
| sucrose def2-svp pbe-ri | 24 | 432 | 10.50 [10.45, 10.55] (n=7) | 12 | 0.875 | 4.58 | xc_blocks 6.96, ri_btensor 1.17, ri_j 0.76, grid_build 0.56 |
| sucrose def2-svp r2scan-ri | 24 | 432 | 24.74 [24.66, 24.92] (n=7) | 11 | 2.248 | 4.58 | xc_blocks 21.28, ri_btensor 1.19, ri_j 0.69, grid_build 0.56 |
| sucrose def2-svp wb97x-ri | 8 | 432 | 26.25 [26.18, 26.27] (n=3) | 11 | 2.386 | 6.30 | ri_k_dgemm 9.03, xc_blocks 6.43, ri_k_dsyrk 5.28, ri_btensor 3.40 |
| sucrose def2-svp wb97x-ri | 24 | 432 | 26.50 [26.45, 26.67] (n=3) | 11 | 2.408 | 6.53 | ri_k_dgemm 9.42, xc_blocks 6.69, ri_k_dsyrk 4.45, ri_btensor 3.28 |
| sucrose def2-tzvp hf-ri | 24 | 845 | 38.50 [37.12, 43.33] (n=3) | 11 | 3.498 | 5.36 | ri_k_dgemm 18.28, ri_k_dsyrk 8.87, ri_btensor 5.62, ri_j 2.57 |
| sucrose def2-tzvp pbe-ri | 24 | 845 | 39.44 [37.56, 40.32] (n=3) | 13 | 3.032 | 10.60 | xc_blocks 25.81, ri_btensor 6.53, ri_j 2.96, fock_diag 1.63 |

## d. effect of options (interleaved A/B, 24 threads); first arm of each block is the reference, ratio = arm / reference

| block | arm | total s | iterations | total ratio | s/iter ratio | peak GB | energy (median) |
|---|---|---|---|---|---|---|---|
| aocache/alanine/pbe-ri | cache-on | 0.70 [0.70, 0.72] (n=3) | 16 | (reference) | (reference) | 0.56 | -323.08287821 |
| aocache/alanine/pbe-ri | cache-off | 0.86 [0.86, 0.92] (n=3) | 16 | 1.24 [1.20, 1.31] (n=3) | 1.24 [1.20, 1.31] (n=3) | 0.19 | -323.08287821 |
| aocache/sucrose/pbe-ri | cache-on | 11.42 [11.27, 11.50] (n=3) | 12 | (reference) | (reference) | 4.59 | -1295.49565617 |
| aocache/sucrose/pbe-ri | cache-off | 13.03 [12.83, 13.10] (n=3) | 12 | 1.13 [1.12, 1.16] (n=3) | 1.13 [1.12, 1.16] (n=3) | 1.79 | -1295.49565617 |
| grid/sucrose/pbe-ri | grid2 | 7.43 [6.90, 7.54] (n=3) | 12 | (reference) | (reference) | 3.33 | -1295.49561696 |
| grid/sucrose/pbe-ri | grid3 | 10.53 [10.50, 10.74] (n=3) | 12 | 1.44 [1.40, 1.52] (n=3) | 1.45 [1.40, 1.52] (n=3) | 4.59 | -1295.49565617 |
| grid/sucrose/pbe-ri | grid4 | 17.41 [17.37, 17.69] (n=3) | 12 | 2.38 [2.30, 2.53] (n=3) | 2.38 [2.31, 2.53] (n=3) | 7.36 | -1295.49564646 |
| guess/alanine/pbe-ri | sad | 0.70 [0.68, 0.78] (n=3) | 16 | (reference) | (reference) | 0.56 | -323.08287821 |
| guess/alanine/pbe-ri | core | 6.37 [6.36, 6.42] (n=3) | 14 | 9.12 [8.13, 9.45] (n=3) | 10.45 [9.31, 10.83] (n=3) | 0.57 | -323.08287821 |
| guess/alanine/pbe-ri | small | 0.93 [0.85, 0.94] (n=3) | 16 | 1.33 [1.08, 1.38] (n=3) | 1.33 [1.08, 1.38] (n=3) | 0.57 | -323.08287821 |
| guess/sucrose/hf-ri | sad | 8.51 (n=2) | 10 | (reference) | (reference) | 1.77 | -1289.64404626 |
| guess/sucrose/hf-ri | core | 223.67 (n=2) | 29 | 26.29 (n=2, too few for an interval) | 9.08 (n=2, too few for an interval) | 1.79 | -1289.64404626 |
| guess/sucrose/hf-ri | small | 9.25 (n=2) | 10 | 1.09 (n=2, too few for an interval) | 1.09 (n=2, too few for an interval) | 1.77 | -1289.64404626 |
| incremental/alanine/hf-direct | incr-on | 1.11 [1.11, 1.12] (n=3) | 11 | (reference) | (reference) | 0.12 | -321.56688442 |
| incremental/alanine/hf-direct | incr-off | 1.18 [1.17, 1.19] (n=3) | 11 | 1.06 [1.05, 1.07] (n=3) | 1.06 [1.05, 1.07] (n=3) | 0.12 | -321.56688442 |
| incremental/sucrose/hf-direct | incr-on | 71.06 (n=2) | 10 | (reference) | (reference) | 0.29 | -1289.64500821 |
| incremental/sucrose/hf-direct | incr-off | 87.79 (n=2) | 10 | 1.24 (n=2, too few for an interval) | 1.24 (n=2, too few for an interval) | 0.30 | -1289.64500821 |
| secondorder/sucrose/hf-ri | so-auto | 8.55 (n=2) | 10 | (reference) | (reference) | 1.77 | -1289.64404626 |
| secondorder/sucrose/hf-ri | so-off | 8.48 (n=2) | 10 | 0.99 (n=2, too few for an interval) | 0.99 (n=2, too few for an interval) | 1.77 | -1289.64404626 |
| secondorder/sucrose/hf-ri | so-on | 78.23 (n=2) | 6 | 9.15 (n=2, too few for an interval) | 15.26 (n=2, too few for an interval) | 1.79 | -1289.64404626 |
| secondorder/sucrose/pbe-ri | so-auto | 10.41 (n=2) | 12 | (reference) | (reference) | 4.59 | -1295.49565617 |
| secondorder/sucrose/pbe-ri | so-off | 10.44 (n=2) | 12 | 1.00 (n=2, too few for an interval) | 1.00 (n=2, too few for an interval) | 4.59 | -1295.49565617 |
| secondorder/sucrose/pbe-ri | so-on | 67.75 (n=2) | 6 | 6.51 (n=2, too few for an interval) | 13.02 (n=2, too few for an interval) | 4.61 | -1295.49565617 |
| uhf/sucrose/hf-ri | rhf | 9.30 [9.21, 9.30] (n=3) | 10 | (reference) | (reference) | 1.77 | -1289.64404626 |
| uhf/sucrose/hf-ri | uhf | 16.29 [16.22, 16.33] (n=3) | 10 | 1.76 [1.75, 1.76] (n=3) | 1.76 [1.75, 1.76] (n=3) | 2.03 | -1289.64404626 |

## e. size scaling (polyglycines, 24 threads)

exponent = slope of log(quantity) against log(nbf), fitted to the per-size medians; interval = bootstrap percentile resampling the runs within each size.

**gly/hf-ri**

| nbf | atoms | total s | iterations | s/iter | peak GB |
|---|---|---|---|---|---|
| 379 | 38 | 5.0 (n=2) | 12 | 0.42 (n=2) | 1.4 |
| 592 | 59 | 22.6 (n=2) | 12 | 1.88 (n=2) | 2.5 |
| 805 | 80 | 64.2 (n=2) | 12 | 5.35 (n=2) | 4.1 |
| 1089 | 108 | 190.5 (n=2) | 12 | 15.87 (n=2) | 7.2 |

exponent of total vs nbf: 3.43 [3.42, 3.44] (4 sizes)

exponent of s/iter vs nbf: 3.43 [3.43, 3.44] (4 sizes)

exponent of peak memory vs nbf: 1.58 [1.58, 1.58] (4 sizes)

**gly/pbe-ri**

| nbf | atoms | total s | iterations | s/iter | peak GB |
|---|---|---|---|---|---|
| 379 | 38 | 4.6 (n=2) | 13 | 0.35 (n=2) | 2.7 |
| 592 | 59 | 12.0 (n=2) | 14 | 0.86 (n=2) | 5.0 |
| 805 | 80 | 25.2 (n=2) | 15 | 1.68 (n=2) | 7.8 |

exponent of total vs nbf: 2.25 [2.25, 2.26] (3 sizes)

exponent of s/iter vs nbf: 2.06 [2.06, 2.07] (3 sizes)

exponent of peak memory vs nbf: 1.41 [1.41, 1.41] (3 sizes)

## Dropped, skipped, failed and timed-out cases

none

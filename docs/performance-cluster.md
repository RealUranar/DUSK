> Superseded in part: the newest cluster numbers (2026-12-01, DUSK 530aece, BITE 78931c4) are in `docs/performance.md`, section "Newest".

# Timing on the AKL cluster, 2026-11-28

One exclusive node (AKL034, 2 x 24 cores, 92 CPUs usable), Slurm job 1942113, 34 minutes, one sitting.
Script `bench/cluster_time.sbatch`, tables by `bench/cluster_summary.py`, raw data
`bench/results/2026-11-28_cluster_ab_scaling.csv`. def2-SVP, RI-JK with def2-universal-jkfit, grid 3, MKL build
with clang 22, BITE as installed in `~/source/dusk-linux/bite-install`. `OMP_PLACES=cores`, `OMP_PROC_BIND=close`:
up to 23 threads stay on one socket, 46 threads are both sockets with one thread per core.

runs 212, failed or unreadable 0, not converged 0. Every value is the mean with the half-width of its 95 % t-interval over n runs.

## 1. `portable-build` (A) against `nosphera2-solver` merged onto it (B), 23 threads

A = `portable-build` at 1daa58a. B = Johannes's `nosphera2-solver` (d552b4f) merged with `portable-build` (local
branch `ns2-portable`, 1f3d1e2), with its new defaults. 6 rounds, A and B in alternating order within each round.

| molecule method | n | A | B | B - A | B - A in % of A | iterations A / B | max abs(E_B - E_A) in Eh |
|---|---|---|---|---|---|---|---|
| alanine b3lyp | 6 | 0.65 ± 0.01 s | 0.76 ± 0.01 s | 0.11 ± 0.01 s | 17.16 ± 1.26 % | 14 / 19 | 4.7e-11 |
| alanine hf | 6 | 0.22 ± 0.00 s | 0.21 ± 0.00 s | -0.01 ± 0.00 s | -3.67 ± 1.45 % | 11 / 12 | 8.8e-11 |
| alanine pbe | 6 | 0.54 ± 0.00 s | 0.65 ± 0.00 s | 0.12 ± 0.00 s | 21.42 ± 0.70 % | 16 / 23 | 5.6e-12 |
| sucrose b3lyp | 6 | 11.72 ± 0.06 s | 13.76 ± 0.08 s | 2.05 ± 0.04 s | 17.47 ± 0.30 % | 11 / 14 | 5.4e-11 |
| sucrose hf | 6 | 5.77 ± 0.03 s | 5.79 ± 0.04 s | 0.02 ± 0.02 s | 0.33 ± 0.36 % | 10 / 10 | 8.7e-11 |
| sucrose pbe | 6 | 7.59 ± 0.03 s | 9.92 ± 0.03 s | 2.33 ± 0.01 s | 30.66 ± 0.19 % | 12 / 18 | 4.0e-10 |

- HF: no difference for sucrose; alanine is 0.01 s faster in B.
- PBE and B3LYP: B is 17 to 31 % slower. The time follows the iteration count (PBE 16 -> 23 and 12 -> 18, B3LYP
  14 -> 19 and 11 -> 14). One iteration is not slower (sucrose PBE: 0.63 s in A, 0.55 s in B).
- The iteration counts of B are the ones `docs/CHANGES.md` of the branch gives as the cost of the new default
  `soscf = true` (alanine PBE 23 against 16, B3LYP 19 against 14). Not confirmed here by a run of B with
  `soscf = false`.
- The energies of A and B agree to 4e-10 Eh.
- By the rule set before the run (a slowdown beyond the interval blocks the merge) the branch was not merged into
  `main`. Whether the slower default is wanted for its robustness is a decision, not a measurement.

## 2. Thread scaling of `portable-build`

5 rounds. Speed-up is against the 1-thread mean. The three sections are means per run and do not add up to the SCF
time (other sections are in the CSV).

| molecule method threads | n | SCF time | speed-up | i_jk_build | i_xc | t_fock_diag | iterations |
|---|---|---|---|---|---|---|---|
| alanine hf 1 | 5 | 0.58 ± 0.02 s | 1.00 | 0.34 | 0.00 | 0.01 | 11 |
| alanine hf 2 | 5 | 0.34 ± 0.01 s | 1.70 | 0.20 | 0.00 | 0.01 | 11 |
| alanine hf 4 | 5 | 0.23 ± 0.00 s | 2.52 | 0.12 | 0.00 | 0.01 | 11 |
| alanine hf 8 | 5 | 0.19 ± 0.00 s | 3.07 | 0.09 | 0.00 | 0.01 | 11 |
| alanine hf 16 | 5 | 0.20 ± 0.00 s | 2.92 | 0.08 | 0.00 | 0.02 | 11 |
| alanine hf 23 | 5 | 0.22 ± 0.00 s | 2.65 | 0.08 | 0.00 | 0.02 | 11 |
| alanine hf 46 | 5 | 0.25 ± 0.01 s | 2.34 | 0.08 | 0.00 | 0.02 | 11 |
| alanine pbe 1 | 5 | 4.81 ± 0.06 s | 1.00 | 0.09 | 4.00 | 0.02 | 16 |
| alanine pbe 2 | 5 | 2.63 ± 0.05 s | 1.83 | 0.05 | 2.16 | 0.02 | 16 |
| alanine pbe 4 | 5 | 1.40 ± 0.01 s | 3.42 | 0.03 | 1.11 | 0.02 | 16 |
| alanine pbe 8 | 5 | 0.82 ± 0.01 s | 5.84 | 0.02 | 0.60 | 0.02 | 16 |
| alanine pbe 16 | 5 | 0.60 ± 0.01 s | 7.97 | 0.01 | 0.40 | 0.02 | 16 |
| alanine pbe 23 | 5 | 0.54 ± 0.01 s | 8.97 | 0.01 | 0.32 | 0.03 | 16 |
| alanine pbe 46 | 5 | 0.40 ± 0.00 s | 12.09 | 0.01 | 0.19 | 0.03 | 16 |
| sucrose hf 1 | 5 | 40.90 ± 0.51 s | 1.00 | 30.64 | 0.00 | 0.23 | 10 |
| sucrose hf 2 | 5 | 21.64 ± 0.07 s | 1.89 | 16.26 | 0.00 | 0.16 | 10 |
| sucrose hf 4 | 5 | 12.36 ± 0.07 s | 3.31 | 9.27 | 0.00 | 0.12 | 10 |
| sucrose hf 8 | 5 | 7.78 ± 0.03 s | 5.26 | 5.76 | 0.00 | 0.11 | 10 |
| sucrose hf 16 | 5 | 6.01 ± 0.01 s | 6.80 | 4.42 | 0.00 | 0.13 | 10 |
| sucrose hf 23 | 5 | 5.73 ± 0.03 s | 7.14 | 4.21 | 0.00 | 0.15 | 10 |
| sucrose hf 46 | 5 | 4.94 ± 0.10 s | 8.27 | 3.69 | 0.00 | 0.17 | 10 |
| sucrose pbe 1 | 5 | 72.44 ± 0.31 s | 1.00 | 2.52 | 48.71 | 0.25 | 12 |
| sucrose pbe 2 | 5 | 37.36 ± 0.39 s | 1.94 | 1.32 | 24.88 | 0.16 | 12 |
| sucrose pbe 4 | 5 | 20.50 ± 0.26 s | 3.53 | 0.72 | 13.47 | 0.12 | 12 |
| sucrose pbe 8 | 5 | 11.89 ± 0.02 s | 6.09 | 0.42 | 7.67 | 0.12 | 12 |
| sucrose pbe 16 | 5 | 8.50 ± 0.01 s | 8.53 | 0.35 | 5.37 | 0.17 | 12 |
| sucrose pbe 23 | 5 | 7.56 ± 0.02 s | 9.58 | 0.35 | 4.72 | 0.16 | 12 |
| sucrose pbe 46 | 5 | 5.25 ± 0.02 s | 13.79 | 0.45 | 2.93 | 0.19 | 12 |

- Sucrose HF: 5.3x at 8 threads, 7.1x at 23 (one socket), 8.3x at 46. From 8 to 23 threads the run gets 1.36 times
  faster. The JK build limits it: 5.76 s at 8 threads, 4.21 s at 23.
- Sucrose PBE: 6.1x at 8 threads, 9.6x at 23, 13.8x at 46. From 8 to 23 threads 1.57 times faster. The XC part alone
  scales 10.3x at 23 threads and 16.6x at 46.
- Alanine HF (0.2 s) is fastest at 8 threads and gets slower with more.
- The Fock diagonalisation does not gain from threads (sucrose: 0.11 to 0.25 s at every count).
- Not corrected for turbo: a single thread runs at a higher clock, so the speed-ups understate the parallel
  efficiency.

## 3. Control on 2026-11-29: B with `soscf` off, second node

Same script, job 1943147 on AKL010, B run with `BENCH_OPTS=soscf=0` (switch added to `bench/bench_scf.cpp` on
`ns2-portable`, ce6dfa8). Raw data `bench/results/2026-11-29_cluster_ab_soscf_off.csv`. runs 212, failed or unreadable 0, not converged 0.

| molecule method | n | A | B | B - A | B - A in % of A | iterations A / B | max abs(E_B - E_A) in Eh |
|---|---|---|---|---|---|---|---|
| alanine b3lyp | 6 | 0.65 ± 0.01 s | 0.65 ± 0.00 s | 0.00 ± 0.01 s | 0.63 ± 1.51 % | 14 / 14 | 3.1e-12 |
| alanine hf | 6 | 0.22 ± 0.00 s | 0.22 ± 0.00 s | -0.00 ± 0.00 s | -1.03 ± 1.02 % | 11 / 11 | 1.4e-12 |
| alanine pbe | 6 | 0.53 ± 0.00 s | 0.53 ± 0.00 s | 0.00 ± 0.01 s | 0.13 ± 1.44 % | 16 / 16 | 1.0e-12 |
| sucrose b3lyp | 6 | 12.03 ± 0.03 s | 12.14 ± 0.06 s | 0.10 ± 0.04 s | 0.87 ± 0.31 % | 11 / 11 | 5.6e-11 |
| sucrose hf | 6 | 6.00 ± 0.06 s | 6.13 ± 0.05 s | 0.13 ± 0.03 s | 2.14 ± 0.43 % | 10 / 10 | 4.6e-11 |
| sucrose pbe | 6 | 7.69 ± 0.03 s | 7.76 ± 0.03 s | 0.07 ± 0.01 s | 0.95 ± 0.15 % | 12 / 12 | 6.6e-12 |

- With `soscf` off the iteration counts are those of A and the 17 to 31 % are gone: the default is the whole cause.
- Alanine: no difference. Sucrose: B is 0.9 to 2.1 % slower, beyond the interval of this sitting. In section 1 sucrose
  HF (same iteration count there too) showed no difference, so the two nodes disagree on this last 1 to 2 %. The
  intervals cover the noise within a sitting, not what changes between two binaries or two nodes; this size cannot
  be called real or not from these two runs.

Thread scaling of A repeated on the second node. Largest change of a speed-up against section 2: 4 %
(sucrose hf 23 threads). Sucrose, speed-up on AKL034 and on AKL010:

| molecule method threads | AKL034 | AKL010 |
|---|---|---|
| sucrose hf 8 | 5.26 | 5.23 |
| sucrose hf 23 | 7.14 | 6.88 |
| sucrose hf 46 | 8.27 | 8.05 |
| sucrose pbe 8 | 6.09 | 6.07 |
| sucrose pbe 23 | 9.58 | 9.45 |
| sucrose pbe 46 | 13.79 | 13.86 |

## 4. Direct RI-K through BITE's `half_transform_pairs` (2026-11-29): slower, not kept

Job 1947450, one exclusive node, both arms built against BITE 808ff6a. A = `portable-build`, B = local branch
`rik-pairs` (d9615ed): in the direct RI-K path (B tensor does not fit `memory_mb`) one call of
`DensityFitter::half_transform_pairs` replaces `b_tensor_pairs` per batch plus DUSK's gather and dgemm, and the
batch's quarter of the memory budget goes to Z. Sucrose HF, def2-SVP, 23 threads, 6 interleaved rounds per memory
limit, SCF time, 10 iterations in every run. Files and the job script: `bench/results/2026-11-29_cluster_rik/`.

| memory_mb | A | B | B - A in % of A | K path of A | K path of B | max abs(E_B - E_A) in Eh |
|---|---|---|---|---|---|---|
| 600 | 41.62 ± 0.24 s | 119.93 ± 0.30 s | 188.1 ± 0.9 % | exact K | direct RI-K | 1.5e-03 |
| 1000 | 24.97 ± 0.08 s | 113.24 ± 0.19 s | 353.6 ± 0.6 % | direct RI-K | direct RI-K | 2.6e-11 |
| 1200 | 25.45 ± 0.10 s | 132.51 ± 0.19 s | 420.7 ± 0.4 % | direct RI-K | direct RI-K | 1.1e-10 |
| 8000 | 5.70 ± 0.03 s | 5.71 ± 0.01 s | no difference | in core | in core | 0 |

- At 1000 MB both arms run the same direct RI-K with the same energy. Integrals plus half transform take 14.6 s
  (`b_tensor_pairs`) + 2.0 s (dgemm) per run in A and 105.2 s in B: BITE's call is about 6 times slower than
  BITE's B tensor followed by DUSK's own half transform.
- At 600 MB the larger Z share moves B from the exact K to the direct RI-K, which is slower here; the energies
  differ by the RI-K fitting error, as they do between those two paths in A.
- In core (8000 MB) the change does not touch anything.
- The Q-range `b_tensor_pairs` was not tried: by BITE's documentation every Q slice pays the integrals again, so
  it saves memory, not time.
- Result: `rik-pairs` is not merged. Both trees pass 14/14 against BITE 808ff6a on Linux, so `portable-build`
  works with that BITE unchanged.

## 5. BITE 808ff6a (A) against BITE 38a2474 (B), same DUSK (2026-11-29)

Job 1950057, one exclusive node (AKL043), DUSK b8082ab built twice: A against BITE 808ff6a (on GitHub), B against
BITE 38a2474 (BITE's state of the evening of 2026-11-29, not on GitHub then). def2-SVP, 23 threads, grid 3, one SCF
per process, interleaved rounds, SCF time, mean ± half-width of the 95 % t-interval. Files and the job script:
`bench/results/2026-11-29_cluster_bite_ab/`. Both builds pass 14/14 (ctest in the same job).

| mode | case | n | A | B | B - A in % of A | iterations A / B | max abs(E_B - E_A) in Eh |
|---|---|---|---|---|---|---|---|
| RI-JK in core | alanine HF | 6 | 0.22 ± 0.00 s | 0.21 ± 0.00 s | -3.3 ± 1.8 % | 11 / 11 | 9.7e-13 |
| RI-JK in core | alanine PBE | 6 | 0.53 ± 0.00 s | 0.53 ± 0.00 s | no difference (-0.3 ± 1.2 %) | 16 / 16 | 3.6e-12 |
| RI-JK in core | alanine B3LYP | 6 | 0.64 ± 0.00 s | 0.63 ± 0.00 s | -1.5 ± 0.9 % | 14 / 14 | 2.5e-12 |
| RI-JK in core | sucrose HF | 6 | 5.99 ± 0.02 s | 5.85 ± 0.03 s | -2.3 ± 0.5 % | 10 / 10 | 1.1e-10 |
| RI-JK in core | sucrose PBE | 6 | 7.42 ± 0.02 s | 7.14 ± 0.02 s | -3.8 ± 0.3 % | 12 / 12 | 2.3e-11 |
| RI-JK in core | sucrose B3LYP | 6 | 11.69 ± 0.04 s | 11.33 ± 0.03 s | -3.1 ± 0.1 % | 11 / 11 | 8.2e-11 |
| RI-JK in core (`memory_mb` 100000) | gly15 HF | 4 | 97.48 ± 0.46 s | 93.70 ± 0.25 s | -3.9 ± 0.6 % | 12 / 12 | 1.7e-10 |
| RI-JK in core (`memory_mb` 100000) | gly15 PBE | 4 | 23.91 ± 0.08 s | 20.14 ± 0.03 s | -15.8 ± 0.4 % | 14 / 14 | 1.1e-10 |
| direct RI-K (`memory_mb` 1000) | sucrose HF | 6 | 25.93 ± 0.13 s | 22.82 ± 0.07 s | -12.0 ± 0.6 % | 10 / 10 | 5.5e-11 |
| stored integrals (`memory_mb` 100000) | sucrose HF | 6 | 11.35 ± 0.05 s | 10.82 ± 0.00 s | -4.7 ± 0.4 % | 10 / 10 | 0 |

Where the time went (mean seconds per run, sections whose means differ by more than 0.05 s):

- B tensor (`t_ri_btensor`): sucrose 1.07 -> 0.92 s, gly15 11.3 -> 7.6 s. On gly15 this is all of the gain
  (3.8 s of 3.8 s), for HF and for PBE alike; the K contraction itself (`t_ri_k_dsyrk`, 31.9 s) is DUSK's and
  did not move.
- Direct RI-K: the batched B tensor (`t_ri_btensor_direct`) 15.19 -> 11.77 s; DUSK's dgemm 2.06 -> 2.31 s.
- Stored integrals: the contraction (`t_jk_build`) 6.84 -> 6.27 s, energies identical to the last bit.
- XC (`t_xc_blocks`, sucrose): PBE 4.99 -> 4.85 s, B3LYP 4.73 -> 4.55 s.
- Alanine runs take 0.2 to 0.6 s; their differences are 0.01 s or less.

### `ao_shell_radii` with the derivative order: slower, not taken

Part `radii` of the same job: A = the B build above, B = the same with `bite::ao_shell_radii(basis, 1e-12, deriv)`
in `src/dft/xc.cpp` (BITE's new third argument; the radius then bounds the gradients too, the threshold is unchanged).

| case | n | without | with `deriv` | difference in % | iterations | max abs(dE) in Eh |
|---|---|---|---|---|---|---|
| alanine PBE | 6 | 0.53 ± 0.00 s | 0.54 ± 0.00 s | +2.0 ± 0.4 % | 16 / 16 | 5.7e-14 |
| alanine B3LYP | 6 | 0.64 ± 0.01 s | 0.65 ± 0.01 s | +2.1 ± 0.6 % | 14 / 14 | 1.6e-12 |
| sucrose PBE | 6 | 7.14 ± 0.01 s | 7.48 ± 0.01 s | +4.8 ± 0.2 % | 12 / 12 | 4.4e-11 |
| sucrose B3LYP | 6 | 11.35 ± 0.02 s | 11.67 ± 0.01 s | +2.9 ± 0.2 % | 11 / 11 | 7.3e-12 |

The longer shell lists cost 2 to 5 % and move the energy by 4e-11 Eh or less, so the threshold of 1e-12 without
`deriv` already covers the gradients at this accuracy. The call is unchanged. Not tried: `deriv` together with a
looser threshold, which is what BITE's note proposes.

ctest of that build: 13/14. The failed check is `REQUIRE(std::filesystem::exists(file))` in "jk: Options::eri_file
computes, saves, reuses, and rejects a stale or corrupt file" (`tests/test_interface.cpp:171`). The three test runs
of the job ran at the same time and that test writes the fixed name `dusk_test_eri.bin` in the temporary directory,
so one run can delete the file of another. This explanation was not confirmed by a run of that build alone.

## Not measured

The OpenBLAS build, thread counts other than 23 for section 5, and the comparison
with occ (no NoSpherA2 binary on the cluster).

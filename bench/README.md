# molscf benchmarks (`bench\`)

Python 3.12, standard library only. Always run with `python -I`. One benchmark process at a time, normal priority, 5 s pause
between runs, a fresh process per run, rounds interleaved (round 1 of every case of a block, then round 2, ...).

## Tonight (overnight table, window 01:30-06:30)

Detached launch at about 20:30 (the driver only sleeps until its start condition and writes its log):

```powershell
Start-Process -FilePath (Get-Command python).Source -WorkingDirectory D:\Claude_SCF -WindowStyle Hidden `
  -ArgumentList '-I','-u','D:\Claude_SCF\bench\run_bench.py','--table','overnight','--tag','overnight' `
  -RedirectStandardOutput D:\Claude_SCF\bench\results\overnight_stdout.txt -RedirectStandardError D:\Claude_SCF\bench\results\overnight_stderr.txt
```

Check progress without parsing CSVs: `Get-Content D:\Claude_SCF\bench\results\<date>_overnight.log -Tail 20`.

Plain commands (foreground):

```powershell
python -I bench\run_bench.py --table overnight --dry                      # plan + time budget per group, runs nothing
python -I bench\run_bench.py --table overnight --tag overnight            # waits for 01:30 and for D:\bench_running.lock to be absent
python -I bench\run_bench.py --table overnight --tag overnight --resume   # continue after a stop or crash, skips (case, round) pairs in the CSV
python -I bench\run_bench.py --summary bench\results\<date>_overnight.csv # tables -> stdout and <date>_overnight_summary.md
python -I bench\run_bench.py --summary bench\results\<date>_overnight.csv --no-warmup   # same without the first run of every case
python -I bench\run_bench.py --list --table overnight                     # prints the cases only
```

Options: `--start-at HH:MM|now` (default 01:30, a time already passed today means tomorrow), `--stop-at HH:MM` (default 06:25: no new
run after it; a running one may finish within its timeout), `--end-by HH:MM` (default 06:30: a run whose estimated end is later is
not started, the next case is tried), `--allow-early` (start as soon as the lock is absent, never before 21:15), `--bench-exe PATH`,
`--only SUBSTRING` (case id filter), `--max-reps N`.

### Start and lock protocol
The driver sleeps (polling every 30 s) until the start time has come AND `D:\bench_running.lock` does not exist. If the lock still
exists 10 minutes after the start time it starts anyway and notes this in the log, `<stem>.meta.txt` and the `start_note` column. On
start it writes `DUSK <ISO time>` to the lock (a foreign lock is never overwritten) and deletes it at the end (normal end, stop time,
exception, Ctrl-C) only if its first word is DUSK and it is exactly the line it wrote. A killed process (`Stop-Process`, power loss)
cannot clean up: delete a stale DUSK lock by hand.

### Output (all in `bench\results\`, stem `<date>_<tag>`)
`<stem>.csv` (every run: timestamp, group, block, arm, round, `warmup` = 1 for the first run of each case, status, `drop_reason`,
`reps_target`, whole-machine load before and during the run, other-process load, threads, peak memory, iterations, energy, converged,
all `t_*` section times of molscf_bench, occ columns, `commit`, `env_*`, `start_note`), `<stem>.log` (timestamped progress),
`<stem>.meta.txt` (commit, binary size/mtime, affinity variables, power plan, arguments), `<stem>_summary.md`.
Threads: the driver sets `OMP_NUM_THREADS` = `MKL_NUM_THREADS` = the thread argument for molscf (molscf_bench also calls
`omp_set_num_threads` / `mkl_set_num_threads`); for occ both are removed from the environment and the thread count goes into its TOML.
`KMP_AFFINITY`, `OMP_PROC_BIND`, `OMP_PLACES` are left at whatever the environment has (default: unset) and recorded.
`BENCH_*` variables of the calling shell are removed; per-case `BENCH_OPTS` is set by the driver.

## What each group measures (priority order, most important first)

| group | measures | cases |
|---|---|---|
| a | **molscf vs occ**: same basis def2-SVP, same density fitting (def2-universal-jkfit), same threads; arms in every round: occ, molscf with occ's convergence rule (E_elec taken from occ's run of the same round), molscf default convergence. HF, PBE, B3LYP, r2SCAN (r2SCAN sucrose at 24 threads only; if occ does not support it the block is dropped after round 1 and listed) for alanine and sucrose at 8 and 24 threads, sucrose HF also at 32. Time of the SCF, total, and per iteration. gly15 is left out: the estimated occ time is above 10 min | 16 blocks |
| c | **thread scaling** of sucrose def2-SVP, threads 1, 2, 4, 8, 12, 16, 24, 32 (hf-direct from 4 threads: 1 thread would take 9 min per run): HF RI-JK, HF direct, PBE RI-J, B3LYP RI-JK, with per-section times | 4 blocks |
| b | **method/backend matrix** (molscf alone): alanine and sucrose def2-SVP HF direct, HF stored, wB97X RI (the RI-JK/RI-J methods PBE, B3LYP, r2SCAN, HF-RI come from the molscf default arm of group a, they are not run twice), sucrose def2-TZVP HF RI-JK and PBE RI-J at 24 threads; peak memory and section breakdown | 5 blocks |
| d | **options**, interleaved A/B at 24 threads: AO cache on/off (`memory_mb` 100000 vs 3000 sucrose / 1000 alanine, the RI tensor still fits), incremental Fock on/off (HF direct), grid level 2/3/4 (PBE), SecondOrder auto/off/on (HF-RI, PBE sucrose), guess SAD/core/small basis (sucrose HF-RI, alanine PBE), UHF vs RHF (sucrose HF-RI, closed shell) | 10 blocks |
| e | **size scaling**: polyglycines gly5, 8, 11, 15 (37-107 atoms; the generator `geom\gen_polyglycine.py` writes them into `build\bench_scratch\geom`), HF RI-JK (PBE RI-J: gly5-11), 24 threads; sizes ascending, a size whose first run takes over 15 min stops the larger ones | 2 blocks |

Repeats (the first run is a warm-up that stays in the table): a 7 / 5 / 3 for a first run under 60 s / under 10 min / longer;
c 3 / 3 / 2; b 3 / 2 / 2; d 3 / 2 / 2; e 2. A case whose first run is longer than its limit (a 20 min, c 15 min, b and d 10 min, e 15 min)
or fails gets no repeats; the row stays and the reason is in `drop_reason`.

## Not measurable with the current binary
- **ECP** (HI, CH3I, I2 with def2-SVP + ECP): `molscf_bench` never calls `SCF::set_ecp`, there is no option or environment variable for it.
  Needs a change in `bench_scf.cpp` (not allowed tonight): left out.
- wB97X with RI: the library has the functional, but the run may refuse range separation with RI; the case then shows as an error in the dropped list.
- occ DFT grid differs from molscf's level 3 (unequal work in the DFT ratios).

## How to read the summary tables
- Every number is a median with a 95 % bootstrap percentile interval of the median (2000 resamples, fixed seed) and n. n < 3: no interval.
  Ratios are formed per round from the two arms of the same round (interleaved), with their own interval; "no difference" means the interval contains 1.
- a: ratio = molscf / occ; below 1 means molscf is faster. `run/SCF` compares `SCF::run` with occ's own SCF time, `total/proc` the whole
  process (construction + run vs occ process wall time), `per iteration` divides by the iteration counts (the two programs may need different numbers).
- c: speed-up = time at the smallest thread count / time at t; efficiency = speed-up / (t / t_min). 8 P-cores have 2 threads each (16
  threads), the 16 E-cores add 16 more: beyond 8 threads the cores differ in speed, so efficiency below 1 is expected and 24/32 threads
  are not 3x/4x of 8. The section columns show which part stops scaling.
- b: one row per case; `sections` are the largest exclusive section times in seconds.
- d: the first arm is the reference; ratios arm / reference of total time and of time per iteration (iterations can differ, e.g. guess, second order).
- e: time per iteration, total and peak memory against nbf, with fitted exponents and intervals.
- The last table lists dropped, skipped, failed and timed-out cases with the reason and the tail of the output.
- Estimated durations printed by `--dry` come from the indicative timings in `docs\performance-*.md` (taken on a loaded machine) and are rough;
  occ times are a guess (1.5x / 2.5x the molscf RI time at 8 / 24 threads).

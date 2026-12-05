Small-molecule fixed costs and thread scaling (issue #30), 2026-12-05. Write-up: docs/performance.md, first section.

ab1_alanine.csv, ab1_sucrose.csv  A = main build D:/Claude_SCF/build/win-clang-release/dusk_bench.exe (4e296a2),
                                  B = this branch at cd1668d (with the grid change that was later reverted).
                                  Run by ab1.ps1 (ab_env.py, 5 rounds, arms alternated run by run).
ab2_eig.csv                       A = B binary, B = same binary with DUSK_SERIAL_DENSE=0 (threaded dsyevd). ab2.ps1.
evr_earlier_run.csv               dsyevd ("evd") against dsyevr ("evr"), from the earlier part of this work; the dsyevr
                                  build is not kept.
CSV columns: round, case (molecule:basis:method:threads), arm, then the columns of `dusk_bench --header` (header.txt).
table.py <dusk_bench> q1,q2 file.csv...   per-case medians and paired B/A with a 95 % t-interval (tab_main.md)
pool.py <dusk_bench> file.csv q1,q2 [filter]   pooled paired B/A (pooled_alanine.txt)
The machine was loaded by other agents during all runs; see "Limits" in the write-up.

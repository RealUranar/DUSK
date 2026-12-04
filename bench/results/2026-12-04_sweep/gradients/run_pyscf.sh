#!/bin/bash
# Runs every pyscf case of cases.py, 3 at a time with 4 threads each, niced; ends with DONE in run_pyscf.log.
cd "$(dirname "$0")"
PY=~/source/dusk-pyscf/env/bin/python
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
$PY -I -c 'import sys; sys.path.insert(0, "."); import cases; [print(c["id"]) for c in sorted(cases.CASES, key=lambda c: "alanine" not in c["id"]) if c["pyscf"]]' > ids.txt
xargs -P 3 -I{} sh -c "nice -n 10 $PY -I pyscf_ref.py {} > log_{}.txt 2>&1" < ids.txt
echo DONE >> run_pyscf.log

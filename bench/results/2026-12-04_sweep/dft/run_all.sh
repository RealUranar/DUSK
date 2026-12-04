#!/bin/bash
# run every pyscf and ORCA case of the sweep on the head node (nice, 4 threads per run); writes DONE when finished
cd /home/lukas/agent-work/dusk/2026-12-04_sweep_dft
P=~/source/dusk-pyscf/env/bin/python
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
module load orca/6.1.1-avx2
ORCA=/work/software/bin/orca/6.1.1-avx2/orca
$P -c "import sys; sys.path.insert(0, '.'); import cases; [print(c[0]) for c in cases.cases()]" | sort -r > pyscf_ids.txt
$P -c "import sys; sys.path.insert(0, '.'); import cases; [print(c[0]) for c in cases.orca_cases()]" > orca_ids.txt
( xargs -P 2 -I{} sh -c "nice $P -I run_orca.py {} 4 $ORCA >> orca_log.txt 2>&1" < orca_ids.txt ) &
xargs -P 6 -I{} sh -c "[ -f pyscf_{}.json ] || nice $P -I run_pyscf.py {} 4 >> pyscf_log.txt 2>&1" < pyscf_ids.txt
wait
date > DONE

#!/bin/bash
# start the pyscf reference runs, each limited to 4 threads, niced, detached; usage: launch_refs.sh "<--only args>" log
cd /home/lukas/agent-work/dusk/2026-12-04_sweep_special || exit 1
mkdir -p tmp; export TMPDIR=$PWD/tmp PYSCF_TMPDIR=$PWD/tmp OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
P=~/source/dusk-pyscf/env/bin/python
(nohup nice $P -I ref_pyscf.py . $1 --threads 4 > $2 2>&1; echo DONE >> $2) > /dev/null 2>&1 &

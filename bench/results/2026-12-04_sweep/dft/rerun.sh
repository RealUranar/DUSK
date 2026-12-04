#!/bin/bash
# rerun cases whose json is missing or whose ORCA run did not terminate normally (/tmp of the head node was full);
# scratch goes to ./tmp. Usage: bash -l rerun.sh  -> RERUN_DONE
cd /home/lukas/agent-work/dusk/2026-12-04_sweep_dft
mkdir -p tmp && export TMPDIR=$PWD/tmp
P=~/source/dusk-pyscf/env/bin/python
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
module load orca/6.1.1-avx2
ORCA=/work/software/bin/orca/6.1.1-avx2/orca
for c in $(cat orca_ids.txt); do
  grep -q '"normal_termination": true' orca_$c.json 2>/dev/null || echo $c
done > orca_rerun.txt
( xargs -P 2 -I{} sh -c "rm -rf orca_{}; nice $P -I run_orca.py {} 4 $ORCA >> orca_log2.txt 2>&1" < orca_rerun.txt ) &
# pyscf: wait for run_all.sh to finish, then run what is missing
while [ ! -f DONE ]; do sleep 30; done
for c in $(cat pyscf_ids.txt); do [ -f pyscf_$c.json ] || echo $c; done > pyscf_rerun.txt
xargs -P 6 -I{} sh -c "nice $P -I run_pyscf.py {} 4 >> pyscf_log2.txt 2>&1" < pyscf_rerun.txt
wait
date > RERUN_DONE

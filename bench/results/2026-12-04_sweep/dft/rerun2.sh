#!/bin/bash
# second pass: BP86 with VWN5 local part (ORCA's BP86) and ORCA's PBE family with libxc's constants -> RERUN2_DONE
cd /home/lukas/agent-work/dusk/2026-12-04_sweep_dft
mkdir -p tmp && export TMPDIR=$PWD/tmp
P=~/source/dusk-pyscf/env/bin/python
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
module load orca/6.1.1-avx2
ORCA=/work/software/bin/orca/6.1.1-avx2/orca
nice $P -I run_pyscf.py water_bp86vwn 4 >> pyscf_log2.txt 2>&1 &
for c in water_pbe water_pbe0 water_revpbe water_bp86vwn; do
  rm -rf orca_$c; nice $P -I run_orca.py $c 4 $ORCA >> orca_log3.txt 2>&1
done
while [ ! -f RERUN_DONE ]; do sleep 30; done
for c in alanine_pbe_d4 alanine_pbe0_d4; do
  rm -rf orca_$c; nice $P -I run_orca.py $c 4 $ORCA >> orca_log3.txt 2>&1
done
wait
date > RERUN2_DONE

#!/bin/bash
# Rerun every ORCA reference with tight SCF convergence and Z_Tol 1e-10, in two streams of 4 MPI processes each.
# (the first ORCA pass with default convergence is kept in orca_ref_defaultconv.json / orca_runs_defaultconv)
cd /home/lukas/agent-work/dusk/2026-12-04_sweep_densities || exit 1
rm -rf orca_runs orca_ref_a.json orca_ref_b.json
mkdir -p orca_runs tmp
export TMPDIR=$PWD/tmp  # / on the head node ran full (OpenMPI session dir: "No space left on device")
module load orca/6.1.1-avx2
O=/work/software/bin/orca/6.1.1-avx2/orca
P=/home/lukas/source/dusk-pyscf/env/bin/python
nohup nice $P -I ref_orca.py $O orca_ref_a.json h2o_mp2rel_fc0 h2o_mp2rel_fc1 nh2_mp2rel_fc1 h2o_mp3_fc0 h2o_mp4sdq_fc0 h2o_mp4_fc0 h2o_mp3_fc1 > orca_a.log 2>&1 < /dev/null &
nohup nice $P -I ref_orca.py $O orca_ref_b.json nh2_mp3_fc0 nh2_mp4sdq_fc0 nh2_mp4_fc0 nh2_ccsdt_fc1 h2o_ccsd_fc0 h2o_ccsdt_fc0 > orca_b.log 2>&1 < /dev/null &
echo launched

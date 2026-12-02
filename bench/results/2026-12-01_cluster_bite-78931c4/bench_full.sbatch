#!/bin/bash
#SBATCH --job-name=dusk-bench
#SBATCH --partition=Active
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=92
#SBATCH --exclusive
#SBATCH --mem=160G
#SBATCH --time=14:00:00
#SBATCH --output=slurm-%j.out
# Comprehensive DUSK timing on one exclusive node. Submit from the run dir under /work:  sbatch bench_full.sbatch
# Loop budget = --time minus 30 min = 13.5 h = 48600 s. Everything is written to ./results (times.csv, raw.csv, summary.md, DONE).
source /etc/profile.d/modules.sh
source /etc/profile.d/zz-akl.sh
R=/home/lukas/source/dusk-linux
export PATH=$R/llvm/bin:$PATH
cd "$SLURM_SUBMIT_DIR"
echo "job $SLURM_JOB_ID on $(hostname)"
python3 "$R/bench_loop.py" --tree "$R/dusk-bench-530aece" --out "$PWD/results" --matrix full --budget-s 48600
echo "loop exit $?; $(cat results/DONE 2>/dev/null)"

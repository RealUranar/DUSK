#!/bin/bash
#SBATCH --job-name=dusk-prof
#SBATCH --partition=Active
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=92
#SBATCH --exclusive
#SBATCH --mem=160G
#SBATCH --time=02:30:00
#SBATCH --output=slurm-%j.out
source /etc/profile.d/modules.sh
source /etc/profile.d/zz-akl.sh
export PATH=/home/lukas/source/dusk-linux/llvm/bin:$PATH
cd "$SLURM_SUBMIT_DIR"
echo "job $SLURM_JOB_ID on $(hostname)"
python3 prof.py
echo "exit $?"

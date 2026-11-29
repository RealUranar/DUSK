#!/bin/bash
#SBATCH --job-name=dusk-refs
#SBATCH --partition=Active
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=03:00:00
#SBATCH --output=slurm-%j.out
# pyscf and ORCA references for tests/ref/pyscf_orca.json (tools/gen_pyscf_orca_refs.py). Argument 1: DUSK source tree.
# Submit from a directory under /work; the JSON lands there, ORCA's files come back with the job directory.
source /etc/profile.d/modules.sh
source /etc/profile.d/zz-akl.sh
module load orca/6.1.1-avx2
S=${1:-/home/lukas/source/dusk-linux/dusk}
export OMP_NUM_THREADS=$SLURM_NTASKS
/home/lukas/source/dusk-pyscf/env/bin/python -I "$S/tools/gen_pyscf_orca_refs.py" --out "$SLURM_SUBMIT_DIR/pyscf_orca.json" "${@:2}"
echo "JOB FINISHED rc=$?"

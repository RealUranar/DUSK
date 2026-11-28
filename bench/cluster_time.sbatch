#!/bin/bash
#SBATCH --job-name=dusk-time
#SBATCH --partition=Active
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=92
#SBATCH --exclusive
#SBATCH --mem=160G
#SBATCH --time=08:00:00
#SBATCH --output=slurm-%j.out
# Timing on one exclusive AKL node (2 x 24 cores, hyper-threading on, 1 core per socket kept by the system): thread scaling of tree A and an interleaved
# A/B of two source trees. Submit from the run directory:  sbatch cluster_time.sbatch <tree A> <tree B>
# Output there: time-<job>.csv (one line per SCF), result-<job>.txt (the table of cluster_summary.py).
# Threads are pinned to cores of one socket first (OMP_PROC_BIND=close), so 46 is the first count on two sockets.
source /etc/profile.d/modules.sh
source /etc/profile.d/zz-akl.sh
R=/home/lukas/source/dusk-linux
A=${1:?tree A}
B=${2:?tree B}
J=$SLURM_JOB_ID
AUX=def2-universal-jkfit
export OMP_PLACES=cores OMP_PROC_BIND=close
echo "job $J on $(hostname): A=$A B=$B"

# Compute nodes have no network: a tree that was never configured must be configured on the login node first
# (libxc is downloaded at configure time), with the cmake line below.
build() {
  (
    export PATH=$R/llvm/bin:$PATH
    C=$R/llvm/bin/x86_64-conda-linux-gnu
    [ -f "$1/build/linux/build.ninja" ] || cmake -S "$1" -B "$1/build/linux" -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo \
      -DCMAKE_C_COMPILER=$C-clang -DCMAKE_CXX_COMPILER=$C-clang++ -DCMAKE_AR=$C-ar -DCMAKE_RANLIB=$C-ranlib -DDUSK_ENV_PREFIX=$R/env -DDUSK_BITE_PREFIX=$R/bite-install
    cmake --build "$1/build/linux" -j 46
  ) > "build-$(basename "$1")-$J.log" 2>&1 || { echo "BUILD FAILED $1" > result-$J.txt; tail -20 "build-$(basename "$1")-$J.log" >> result-$J.txt; exit 1; }
}
build "$A"
build "$B"

echo "part,arm,round,$("$A/build/linux/dusk_bench" --header)" > time-$J.csv
run() {  # part arm round tree molecule method threads
  local line
  line=$("$4/build/linux/dusk_bench" "$A/bench/geom/$5.xyz" def2-svp "$6" ri $AUX "$7" 3 1 2>> err-$J.log | tail -1)
  echo "$1,$2,$3,${line:-FAILED $5 $6 $7}" >> time-$J.csv
}

run warm A 0 "$A" alanine pbe 23
run warm B 0 "$B" alanine pbe 23
for round in 1 2 3 4 5 6; do   # A/B first: it decides a merge
  for mol in alanine sucrose; do
    for method in hf pbe b3lyp; do
      if [ $((round % 2)) = 1 ]; then run ab A $round "$A" $mol $method 23; run ab B $round "$B" $mol $method 23
      else run ab B $round "$B" $mol $method 23; run ab A $round "$A" $mol $method 23; fi
    done
  done
done
for round in 1 2 3 4 5; do
  for mol in alanine sucrose; do
    for method in hf pbe; do
      for t in 1 2 4 8 16 23 46; do run scale A $round "$A" $mol $method $t; done
    done
  done
done

{
  python3 "$A/bench/cluster_summary.py" time-$J.csv
  echo
  echo "ctest of tree B:"
  PATH=$R/llvm/bin:$PATH ctest --test-dir "$B/build/linux" --timeout 1800 2>&1 | grep -E 'tests passed|\*\*\*|Total Test time'
} > result-$J.txt 2>&1
echo "JOB FINISHED"

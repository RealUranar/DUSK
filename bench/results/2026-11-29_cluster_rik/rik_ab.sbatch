#!/bin/bash
#SBATCH --job-name=dusk-rik
#SBATCH --partition=Active
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=92
#SBATCH --exclusive
#SBATCH --mem=160G
#SBATCH --time=04:00:00
#SBATCH --output=slurm-%j.out
# Direct RI-K through BITE's half_transform_pairs: builds BITE 808ff6a (configured on the login node), DUSK
# portable-build (A) and rik-pairs (B) against it, ctest of both, then an interleaved A/B of sucrose HF with the
# memory limit as the variable (it decides between in-core, direct RI-K and exact K, and the number of passes).
source /etc/profile.d/modules.sh
source /etc/profile.d/zz-akl.sh
R=/home/lukas/source/dusk-linux
A=$R/dusk
B=$R/dusk-rik
P=$R/bite-install-808ff6a
J=$SLURM_JOB_ID
AUX=def2-universal-jkfit
C=$R/llvm/bin/x86_64-conda-linux-gnu
export PATH=$R/llvm/bin:$PATH
unset CFLAGS CXXFLAGS LDFLAGS CPPFLAGS
echo "job $J on $(hostname)"
fail() { { echo "FAILED: $1"; grep -n -E 'error|FAILED' "$2" | cut -c1-300 | head -20; tail -15 "$2" | cut -c1-300; } > result-$J.txt; exit 1; }

(cmake --build $R/bite-808ff6a/build/dusk-install -j 46 && cmake --install $R/bite-808ff6a/build/dusk-install --prefix $P) \
  > bite-$J.log 2>&1 || fail "BITE 808ff6a build" bite-$J.log
for T in $A $B; do
  L=build-$(basename $T)-$J.log
  (cmake -S $T -B $T/build/b808 -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo -DCMAKE_C_COMPILER=$C-clang \
     -DCMAKE_CXX_COMPILER=$C-clang++ -DCMAKE_AR=$C-ar -DCMAKE_RANLIB=$C-ranlib -DDUSK_ENV_PREFIX=$R/env \
     -DDUSK_BITE_PREFIX=$P -DFETCHCONTENT_SOURCE_DIR_LIBXC=$R/dusk/build/linux/_deps/libxc-src \
   && cmake --build $T/build/b808 -j 46) > $L 2>&1 || fail "DUSK build $T against BITE 808ff6a" $L
done

{
  for T in $A $B; do
    echo "ctest of $T against BITE 808ff6a:"
    ctest --test-dir $T/build/b808 --timeout 1800 2>&1 | grep -E 'tests passed|\*\*\*|Total Test time'
  done
} > result-$J.txt 2>&1

export OMP_PLACES=cores OMP_PROC_BIND=close
run() {  # csv part arm round tree memory_mb
  local line
  line=$("$5/build/b808/dusk_bench" "$A/bench/geom/sucrose.xyz" def2-svp hf ri $AUX 23 3 1 default "$6" 2>> err-$J.log | tail -1)
  echo "$2,$3,$4,${line:-FAILED $6}" >> "$1"
}
for M in 600 1000 1200 8000; do
  F=time-$J-m$M.csv
  echo "part,arm,round,$("$A/build/b808/dusk_bench" --header)" > $F
  run $F warm A 0 $A $M
  run $F warm B 0 $B $M
  for round in 1 2 3 4 5 6; do
    if [ $((round % 2)) = 1 ]; then run $F ab A $round $A $M; run $F ab B $round $B $M
    else run $F ab B $round $B $M; run $F ab A $round $A $M; fi
  done
  {
    echo
    echo "== memory_mb $M"
    python3 "$A/bench/cluster_summary.py" $F | sed -n '1p;/^molecule method | n | A/,/^$/p'
    python3 rik_diag.py $F
  } >> result-$J.txt 2>&1
done
echo "JOB FINISHED"

#!/bin/bash
#SBATCH --job-name=dusk-bite-ab
#SBATCH --partition=Active
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=92
#SBATCH --exclusive
#SBATCH --mem=160G
#SBATCH --time=06:00:00
#SBATCH --output=slurm-%j.out
# DUSK b8082ab against BITE 808ff6a (A) and against BITE 38a2474 (B), interleaved, 23 threads on one exclusive node.
# Part radii: A = the B build, B = the same with ao_shell_radii(basis, 1e-12, deriv) in src/dft/xc.cpp (tree dusk-ns2-radii).
# BITE 38a2474 is configured on the login node (bite-build-38a2474, out of the source tree). Submit from the run
# directory, which holds sections.py. Output: time-<job>-<part>.csv (one line per SCF), result-<job>.txt.
source /etc/profile.d/modules.sh
source /etc/profile.d/zz-akl.sh
R=/home/lukas/source/dusk-linux
S=$R/dusk-ns2
X=$R/dusk-ns2-radii
PA=$R/bite-install-808ff6a
PB=$R/bite-install-38a2474
J=$SLURM_JOB_ID
AUX=def2-universal-jkfit
C=$R/llvm/bin/x86_64-conda-linux-gnu
export PATH=$R/llvm/bin:$PATH
unset CFLAGS CXXFLAGS LDFLAGS CPPFLAGS
echo "job $J on $(hostname)"
fail() { { echo "FAILED: $1"; grep -n -E 'error|FAILED' "$2" | cut -c1-300 | head -20; tail -15 "$2" | cut -c1-300; } >> result-$J.txt; exit 1; }

(cmake --build $R/bite-build-38a2474 -j 46 && cmake --install $R/bite-build-38a2474 --prefix $PB) > bite-$J.log 2>&1 \
  || fail "BITE 38a2474 build" bite-$J.log
dusk() {  # arm, tree, build directory, BITE prefix
  (cmake -S $2 -B $2/build/$3 -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo -DCMAKE_C_COMPILER=$C-clang \
     -DCMAKE_CXX_COMPILER=$C-clang++ -DCMAKE_AR=$C-ar -DCMAKE_RANLIB=$C-ranlib -DDUSK_ENV_PREFIX=$R/env \
     -DDUSK_BITE_PREFIX=$4 -DFETCHCONTENT_SOURCE_DIR_LIBXC=$R/dusk/build/linux/_deps/libxc-src \
   && cmake --build $2/build/$3 -j 46) > build-$1-$J.log 2>&1 || fail "DUSK build $1" build-$1-$J.log
}
dusk A $S b808 $PA
dusk B $S b38a $PB
dusk C $X b38a $PB
EA=$S/build/b808 EB=$S/build/b38a EC=$X/build/b38a

# The three test runs at the same time, before the node is needed quiet (tests never compare wall time).
for a in A:$EA B:$EB C:$EC; do
  OMP_NUM_THREADS=30 ctest --test-dir ${a#*:} --timeout 3600 --output-on-failure > ctest-${a%%:*}-$J.log 2>&1 &
done
wait
for a in A B C; do
  echo "ctest of arm $a:"; grep -E 'tests passed|\*\*\*|Total Test time' ctest-$a-$J.log | cut -c1-200 | head -20
done >> result-$J.txt

export OMP_PLACES=cores OMP_PROC_BIND=close
H=$($EA/dusk_bench --header)
run() {  # csv part arm round build molecule method jk [conv memory_mb]
  local line aux=$AUX
  [ $8 = ri ] || aux=-
  line=$($5/dusk_bench $S/bench/geom/$6.xyz def2-svp $7 $8 $aux 23 3 1 ${@:9} 2>> err-$J.log | tail -1)
  echo "$2,$3,$4,${line:-FAILED $6 $7 $8}" >> $1
}
pair() {  # csv part round buildA buildB molecule method jk [conv memory_mb]; the order alternates by round
  local f=$1 p=$2 r=$3 a=$4 b=$5
  shift 5
  if [ $((r % 2)) = 1 ]; then run $f $p A $r $a "$@"; run $f $p B $r $b "$@"
  else run $f $p B $r $b "$@"; run $f $p A $r $a "$@"; fi
}
ab() {  # part name, rounds, buildA, buildB, cases ("molecule method jk [conv memory_mb]")
  local f=time-$J-$1.csv n=$2 a=$3 b=$4 r c
  local name=$1
  shift 4
  echo "part,arm,round,$H" > $f
  pair $f warm 0 $a $b alanine hf ri
  for r in $(seq 1 $n); do for c in "$@"; do pair $f ab $r $a $b $c; done; done
  {
    echo; echo "== $name"
    python3 $S/bench/cluster_summary.py $f | sed -n '1p;/^molecule method | n | A/,/^$/p'
    python3 sections.py $f
  } >> result-$J.txt 2>&1
}
ab ri 6 $EA $EB "alanine hf ri" "alanine pbe ri" "alanine b3lyp ri" "sucrose hf ri" "sucrose pbe ri" "sucrose b3lyp ri"
ab direct 6 $EA $EB "sucrose hf ri default 1000"
ab stored 6 $EA $EB "sucrose hf stored default 100000"
ab radii 6 $EB $EC "alanine pbe ri" "alanine b3lyp ri" "sucrose pbe ri" "sucrose b3lyp ri"
ab gly15 4 $EA $EB "gly15 hf ri default 100000" "gly15 pbe ri default 100000"   # last: its run time is not known
echo "JOB FINISHED"

#!/bin/bash
#SBATCH --job-name=dusk-memlim2
#SBATCH --partition=Active
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=92
#SBATCH --exclusive
#SBATCH --mem=160G
#SBATCH --time=05:00:00
#SBATCH --output=slurm-%j.out
# Memory limits, benchmark 2 (2026-12-03, after cycles 1 and 2): sbatch memlimit.sbatch <tree A = main> <tree B = branch> [rounds]
# Both trees built beforehand on the head node (no build here). One line per process in runs-<job>.txt:
#   <part> <case> <arm> <round> <driver output>
# part "ab": default memory_mb, main against the branch, interleaved (order alternates per round).
# part "disk": branch only, the routes under a memory limit, scratch on node-local disk ($TMP_JOBDIR).
source /etc/profile.d/modules.sh
source /etc/profile.d/zz-akl.sh
A=${1:?tree A}
B=${2:?tree B}
ROUNDS=${3:-5}
J=$SLURM_JOB_ID
G=$B/bench/geom
AUX=def2-universal-jkfit
export OMP_PLACES=cores OMP_PROC_BIND=close OMP_NUM_THREADS=23 MKL_NUM_THREADS=23
SCR=${TMP_JOBDIR:-/tmp}
OUT=runs-$J.txt
echo "job $J on $(hostname): A=$A B=$B rounds=$ROUNDS scratch=$SCR" | tee $OUT
df -h "$SCR" >> $OUT

# line <part> <case> <arm> <round> <command...>
line() {
  local p=$1 c=$2 a=$3 r=$4; shift 4
  local out
  out=$("$@" 2>> err-$J.log | tail -1)
  echo "$p $c $a $r ${out:-FAILED}" >> $OUT
  ls "$SCR" | grep -q dusk- && echo "LEFTOVER $p $c $a $r: $(ls $SCR)" >> $OUT && rm -f "$SCR"/dusk-*
}
post() {  # tree xyz ref mult method nfc flags [env...]
  local t=$1 x=$2 ref=$3 m=$4 meth=$5 nfc=$6 fl=$7; shift 7
  env "$@" "$t/build/linux/dusk_post" "$G/$x.xyz" def2-svp "$ref" "$m" "$meth" "$nfc" new "$fl"
}
scf() {  # tree xyz method jk memory [BENCH_OPTS]
  BENCH_OPTS="$6" "$1/build/linux/dusk_bench" "$G/$2.xyz" def2-svp "$3" "$4" "$( [ "$4" = ri ] && echo $AUX || echo - )" 23 3 1 default "$5"
}

# warm-up (page cache of the binaries and basis files)
line warm mp2 A 0 post "$A" alanine rhf 1 mp2 6 r
line warm mp2 B 0 post "$B" alanine rhf 1 mp2 6 r

for round in $(seq 1 $ROUNDS); do
  if [ $((round % 2)) = 1 ]; then ORDER="A B"; else ORDER="B A"; fi
  for arm in $ORDER; do
    T=$A; [ $arm = B ] && T=$B
    line ab mp2_alanine $arm $round post "$T" alanine rhf 1 mp2 6 r
    line ab ccsdtd_butane $arm $round post "$T" alkane_c4 rhf 1 cc 4 td
    line ab direct_sucrose $arm $round scf "$T" sucrose hf direct 8000 ""
    line ab uccsdt_propane_t $arm $round post "$T" alkane_c3 uhf 3 cc 3 t
  done
  # the routes of the branch under a memory limit (order rotated per round)
  line disk ri_sucrose core $round scf "$B" sucrose hf ri 100000 ""
  line disk ri_sucrose never $round scf "$B" sucrose hf ri 1000 "spill=never scratch=$SCR"
  line disk ri_sucrose always $round scf "$B" sucrose hf ri 1000 "spill=always scratch=$SCR"
  line disk ri_sucrose auto $round scf "$B" sucrose hf ri 1000 "spill=auto scratch=$SCR"
  line disk stored_sucrose memory $round scf "$B" sucrose hf stored 100000 ""
  line disk stored_sucrose never $round scf "$B" sucrose hf stored 1000 "spill=never scratch=$SCR"
  line disk stored_sucrose always $round scf "$B" sucrose hf stored 1000 "spill=always scratch=$SCR"
  line disk stored_sucrose auto $round scf "$B" sucrose hf stored 1000 "spill=auto scratch=$SCR"
  line disk mp2_alanine memory $round post "$B" alanine rhf 1 mp2 6 r
  line disk mp2_alanine disk $round post "$B" alanine rhf 1 mp2 6 r BENCH_MEMORY_MB=150 BENCH_SCRATCH=$SCR
  line disk ccsdtd_butane memory $round post "$B" alkane_c4 rhf 1 cc 4 td
  line disk ccsdtd_butane limited $round post "$B" alkane_c4 rhf 1 cc 4 td BENCH_MEMORY_MB=800 BENCH_SCRATCH=$SCR
  line disk ccsdtd_butane ovvv_disk $round post "$B" alkane_c4 rhf 1 cc 4 td BENCH_MEMORY_MB=450 BENCH_SCRATCH=$SCR
done
echo "JOB FINISHED" | tee -a $OUT

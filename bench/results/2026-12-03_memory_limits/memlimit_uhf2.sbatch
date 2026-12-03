#!/bin/bash
# Memory limits, benchmark 8 (2026-12-03): UHF streamed slices reordered on all threads; 91935df (A) against the new build (B).
# Head node: bash memlimit_uhf2.sbatch <A dusk_post (91935df)> <B dusk_post> <geom dir> [rounds]
# One line per process in runs-<job>.txt: <part> <case> <arm> <round> <driver output>
# arms: A and B at 1600 (vvvv streamed) and 900 (ovvv, vovv, vvvo too), order alternating per round.
OLD=${1:?A binary}
NEW=${2:?B binary}
G=${3:?geom dir}
ROUNDS=${4:-5}
J=$SLURM_JOB_ID
export OMP_PLACES=cores OMP_PROC_BIND=close OMP_NUM_THREADS=23 MKL_NUM_THREADS=23
SCR=${TMP_JOBDIR:-/tmp}
OUT=runs-$J.txt
echo "job $J on $(hostname): A=$OLD B=$NEW rounds=$ROUNDS scratch=$SCR" | tee $OUT
df -h "$SCR" >> $OUT

line() {  # <part> <case> <arm> <round> <command...>
  local p=$1 c=$2 a=$3 r=$4; shift 4
  local out
  out=$("$@" 2>> err-$J.log | tail -1)
  echo "$p $c $a $r ${out:-FAILED}" >> $OUT
  ls "$SCR" | grep -q dusk- && echo "LEFTOVER $p $c $a $r: $(ls $SCR)" >> $OUT && rm -f "$SCR"/dusk-*
}
rcc() { local b=$1; shift; env "$@" "$b" "$G/alkane_c4.xyz" def2-svp rhf 1 cc 4 new td; }
ucc() { local b=$1; shift; env "$@" "$b" "$G/alkane_c3.xyz" def2-svp uhf 3 cc 3 new t; }

for round in $(seq 1 $ROUNDS); do
  if [ $((round % 2)) = 1 ]; then first=$OLD; fa=A; second=$NEW; sa=B; else first=$NEW; fa=B; second=$OLD; sa=A; fi
  line uhf uccsdt_propane 1600_$fa $round ucc "$first" BENCH_MEMORY_MB=1600 BENCH_SCRATCH=$SCR
  line uhf uccsdt_propane 1600_$sa $round ucc "$second" BENCH_MEMORY_MB=1600 BENCH_SCRATCH=$SCR
  line uhf uccsdt_propane 900_$fa $round ucc "$first" BENCH_MEMORY_MB=900 BENCH_SCRATCH=$SCR
  line uhf uccsdt_propane 900_$sa $round ucc "$second" BENCH_MEMORY_MB=900 BENCH_SCRATCH=$SCR
done
echo "JOB FINISHED" | tee -a $OUT

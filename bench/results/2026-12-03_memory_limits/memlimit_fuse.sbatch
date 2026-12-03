#!/bin/bash
# Memory limits, benchmark 6 (2026-12-03): (ia|bc) on disk read once per residual (Tape::ein_streamed) instead of six times.
# Run on the head node: bash memlimit_fuse.sbatch <old dusk_post> <new dusk_post> <geom dir> [rounds]
# One line per process in runs-<job>.txt: <part> <case> <arm> <round> <driver output>
# arms: old / new = ovvv+vvvv on disk (memory_mb 450), order alternating per round; memory = new binary, default memory.
OLD=${1:?old binary}
NEW=${2:?new binary}
G=${3:?geom dir}
ROUNDS=${4:-5}
J=$SLURM_JOB_ID
export OMP_PLACES=cores OMP_PROC_BIND=close OMP_NUM_THREADS=23 MKL_NUM_THREADS=23
SCR=${TMP_JOBDIR:-/tmp}
OUT=runs-$J.txt
echo "job $J on $(hostname): old=$OLD new=$NEW rounds=$ROUNDS scratch=$SCR" | tee $OUT
df -h "$SCR" >> $OUT

line() {  # <part> <case> <arm> <round> <command...>
  local p=$1 c=$2 a=$3 r=$4; shift 4
  local out
  out=$("$@" 2>> err-$J.log | tail -1)
  echo "$p $c $a $r ${out:-FAILED}" >> $OUT
  ls "$SCR" | grep -q dusk- && echo "LEFTOVER $p $c $a $r: $(ls $SCR)" >> $OUT && rm -f "$SCR"/dusk-*
}
cc() {  # binary [env...]
  local b=$1; shift
  env "$@" "$b" "$G/alkane_c4.xyz" def2-svp rhf 1 cc 4 new td
}

for round in $(seq 1 $ROUNDS); do
  if [ $((round % 2)) = 1 ]; then first=$OLD; fa=old; second=$NEW; sa=new; else first=$NEW; fa=new; second=$OLD; sa=old; fi
  line disk ccsdtd_butane $fa $round cc "$first" BENCH_MEMORY_MB=450 BENCH_SCRATCH=$SCR
  line disk ccsdtd_butane $sa $round cc "$second" BENCH_MEMORY_MB=450 BENCH_SCRATCH=$SCR
  line disk ccsdtd_butane memory $round cc "$NEW"
done
echo "JOB FINISHED" | tee -a $OUT

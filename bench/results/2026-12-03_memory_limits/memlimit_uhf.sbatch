#!/bin/bash
# Memory limits, benchmark 7 (2026-12-03): UHF CC with <ab||cd> and then also ovvv, vovv, vvvo streamed (8c60230), and the
# DIIS history on disk (91935df). Head node: bash memlimit_uhf.sbatch <fused dusk_post (55dbde0)> <new dusk_post> <geom dir> [rounds]
# One line per process in runs-<job>.txt: <part> <case> <arm> <round> <driver output>
# rhf: butane CCSD(T)+density at memory_mb 450 (ovvv, vvvv and now DIIS on disk), fused against new, alternating order.
# uhf: propane triplet UHF CCSD(T), new binary: default memory, 1600 (vvvv streamed), 900 (ovvv, vovv, vvvo too).
OLD=${1:?fused binary}
NEW=${2:?new binary}
G=${3:?geom dir}
ROUNDS=${4:-5}
J=$SLURM_JOB_ID
export OMP_PLACES=cores OMP_PROC_BIND=close OMP_NUM_THREADS=23 MKL_NUM_THREADS=23
SCR=${TMP_JOBDIR:-/tmp}
OUT=runs-$J.txt
echo "job $J on $(hostname): fused=$OLD new=$NEW rounds=$ROUNDS scratch=$SCR" | tee $OUT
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
  if [ $((round % 2)) = 1 ]; then first=$OLD; fa=fused; second=$NEW; sa=new; else first=$NEW; fa=new; second=$OLD; sa=fused; fi
  line rhf ccsdtd_butane_450 $fa $round rcc "$first" BENCH_MEMORY_MB=450 BENCH_SCRATCH=$SCR
  line rhf ccsdtd_butane_450 $sa $round rcc "$second" BENCH_MEMORY_MB=450 BENCH_SCRATCH=$SCR
  line uhf uccsdt_propane memory $round ucc "$NEW"
  line uhf uccsdt_propane vvvv_1600 $round ucc "$NEW" BENCH_MEMORY_MB=1600 BENCH_SCRATCH=$SCR
  line uhf uccsdt_propane ovvv_900 $round ucc "$NEW" BENCH_MEMORY_MB=900 BENCH_SCRATCH=$SCR
done
echo "JOB FINISHED" | tee -a $OUT

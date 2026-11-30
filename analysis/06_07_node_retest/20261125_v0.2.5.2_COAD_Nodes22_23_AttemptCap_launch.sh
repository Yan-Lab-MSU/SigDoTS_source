#!/bin/bash
# 20261125_v0.2.5.2_COAD_Nodes22_23_AttemptCap_launch.sh (jsb1: scripts/)
# Re-tests COAD nodes 22 and 23 with the attempt cap at 10 x B (Guanao, 25 Nov: "A rerun the two domains").
# One BLAS thread per worker, 40 workers as published (expected load about 40 on 255 cores).
cd /home/guanao/Projects/spaSigClust || exit 1
OUT=results/20261125_v0.2.5.2_COAD_Nodes22_23_AttemptCap
S=scripts/20261125_v0.2.5.2_COAD_Nodes22_23_AttemptCap.R
mkdir -p "$OUT/logs"
LOG="$OUT/logs/launch.out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export R_LIBS=/home/guanao/R/x86_64-pc-linux-gnu-library/4.2
echo "start $(date) (OPENBLAS_NUM_THREADS=$OPENBLAS_NUM_THREADS; load $(cut -d' ' -f1-3 /proc/loadavg))" >> "$LOG"
for M in dryrun subtree; do
  /usr/bin/time -v -o "$OUT/logs/$M.time" Rscript "$S" "$M" > "$OUT/logs/$M.log" 2>&1
  rc=$?
  echo "$M exit $rc $(date) (load $(cut -d' ' -f1-3 /proc/loadavg))" >> "$LOG"
  if [ "$rc" != "0" ]; then echo "stopped after $M" >> "$LOG"; break; fi
done
echo "done $(date)" >> "$LOG"

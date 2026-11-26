#!/bin/bash
# 20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget_launch.sh (jsb1: scripts/)
# Runs the valid-replicate floor rerun (Guanao, 19 Nov: "go"), one dataset at a time, one BLAS thread per worker,
# 40 workers as published (expected load about 40 on 255 cores).
# Per dataset: check v024 (gate: same decision as published; otherwise this dataset is skipped), check v0252
# (engine rule: v0252 only if it reproduces the published node exactly, else v024), then the subtree with that engine.
cd /home/guanao/Projects/spaSigClust || exit 1
OUT=results/20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget
S=scripts/20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget.R
mkdir -p "$OUT/logs"
LOG="$OUT/logs/launch.out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export R_LIBS=/home/guanao/R/x86_64-pc-linux-gnu-library/4.2
echo "start $(date) (OPENBLAS_NUM_THREADS=$OPENBLAS_NUM_THREADS; load $(cut -d' ' -f1-3 /proc/loadavg))" >> "$LOG"
run() {
  /usr/bin/time -v -o "$OUT/logs/$1_$2_$3.time" Rscript "$S" "$1" "$2" "$3" > "$OUT/logs/$1_$2_$3.log" 2>&1
  echo "$1 $2 $3 exit $? $(date) (load $(cut -d' ' -f1-3 /proc/loadavg))" >> "$LOG"
}
flag() { Rscript -e "f <- '$OUT/$1/check_$2.csv'; cat(file.exists(f) && isTRUE(read.csv(f)[['$3']]))" 2>/dev/null; }
for D in COAD HD; do
  run "$D" check v024
  g=$(flag "$D" v024 same_decision)
  if [ "$g" != "TRUE" ]; then echo "$D gate FAILED: check v024 does not give the published decision; $D skipped" >> "$LOG"; continue; fi
  run "$D" check v0252
  p=$(flag "$D" v0252 pass)
  if [ "$p" = "TRUE" ]; then E=v0252; else E=v024; fi
  echo "$D engine $E (v024 same decision = $g, exact = $(flag "$D" v024 pass); v0252 exact = $p)" >> "$LOG"
  run "$D" subtree "$E"
done
echo "done $(date)" >> "$LOG"

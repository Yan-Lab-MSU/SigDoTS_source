#!/bin/bash
# Usage: bash 20261019_run_null_shards.sh <v0.2.5.1|v0.2.5.2> <first_rep> <last_rep> <n_shards>
cd "$(dirname "$0")"
VER=$1
FIRST=$2
LAST=$3
NSHARD=$4
SCRIPT=20261019_spaSigClustHC_${VER}_SimulationPoisson_NULL_DifferentUpstreamTools_Rep100_wDRSC_NLarge.R
N=$((LAST - FIRST + 1))
for ((s = 0; s < NSHARD; s++)); do
  a=$((FIRST + s * N / NSHARD))
  b=$((FIRST + (s + 1) * N / NSHARD - 1))
  [ "$a" -gt "$b" ] && continue
  tag=null_${VER}_reps_$(printf %03d "$a")-$(printf %03d "$b")
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 REP_START=$a REP_END=$b \
    setsid nohup Rscript "$SCRIPT" > "logs/${tag}.out" 2> "logs/${tag}.err" < /dev/null &
done

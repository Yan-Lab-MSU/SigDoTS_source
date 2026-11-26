#!/bin/bash
# 20261119_v0.2.5.2_OVSemiSyn_Layer1b_gate.sh  (run with bash -l)
# Runs the layer-1b gate; on GATE PASS submits all 190 layer-1b tasks to the scavenger queue (finished steps are skipped).
set -uo pipefail
cd /mnt/research/Yan_Lab/Projects/SigDoTS
module load R-bundle-Bioconductor/3.18-foss-2023a-R-4.3.2 >/dev/null 2>&1
LOG=results/20261118_v0.2.5.2_OVSemiSyn/logs/20261119_Layer1b_gate.log
out=$(Rscript scripts/20261119_v0.2.5.2_OVSemiSyn_Layer1b_gate.R 2>&1); echo "$out"; echo "$out" > "$LOG"
if [[ "$(echo "$out" | tail -1)" == "GATE PASS" ]]; then
  sbatch -p scavenger -q scavenger -A scavenger --requeue --array=1-190 scripts/20261119_v0.2.5.2_OVSemiSyn_Layer1b_array.sbatch 2>&1 | grep Submitted | sed "s/^/full layer 1b (scavenger): /" | tee -a "$LOG"
else
  echo "full layer 1b NOT submitted" | tee -a "$LOG"
fi

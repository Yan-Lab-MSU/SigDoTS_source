#!/bin/bash
# 20261119_v0.2.5.2_OVSemiSyn_PrepSelect.sh
# Usage: PrepSelect.sh [candidates...] (default round 1). Runs the development selection; if a candidate is selected, submits it on the 190 evaluation datasets (at most 50 at a time).
set -uo pipefail
cd /mnt/research/Yan_Lab/Projects/SigDoTS
module load R-bundle-Bioconductor/3.18-foss-2023a-R-4.3.2 >/dev/null 2>&1
LOG=results/20261118_v0.2.5.2_OVSemiSyn/logs/20261119_PrepSelect${1:+_$(echo "$@" | tr " " "_")}.log
out=$(Rscript scripts/20261119_v0.2.5.2_OVSemiSyn_PrepSelect.R "$@" 2>&1); echo "$out"; echo "$out" > "$LOG"
sel=$(echo "$out" | tail -1)
if [[ "$sel" =~ ^SELECT\ (PR15|PRsnr10|LOGsnr10|PR5|PRsp)$ ]]; then
  P=${BASH_REMATCH[1]}
  sbatch --array=1-190%50 scripts/20261119_v0.2.5.2_OVSemiSyn_Prep_array.sbatch "$P" eval 2>&1 | grep Submitted | sed "s/^/$P evaluation: /" | tee -a "$LOG"
else
  echo "evaluation NOT submitted" | tee -a "$LOG"
fi

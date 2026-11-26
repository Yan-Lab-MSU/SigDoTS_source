#!/bin/bash
# 20261120_LiverBaseline_submit.sh
# Healthy liver baseline. Chain on scavenger: prepare -> smoke (GSE236424_Sample16A, K0 8, <= 20 replicates) -> 18 runs.
# Run from the project root: bash scripts/20261120_LiverBaseline_submit.sh
set -euo pipefail
cd /mnt/research/Yan_Lab/Projects/SigDoTS
mkdir -p results/20261120_v0.2.5.2fast_LiverBaseline/logs/slurm
SB=scripts/20261120_LiverBaseline_array.sbatch
Q="-p scavenger -q scavenger -A scavenger --requeue"
j1=$(sbatch --parsable $Q --job-name=20261120_Baseline_prepare --export=ALL,LIVER_STEP=prepare $SB)
j2=$(sbatch --parsable $Q --job-name=20261120_Baseline_smoke --dependency=afterok:$j1 --export=ALL,LIVER_STEP=smoke $SB)
j3=$(sbatch --parsable $Q --dependency=afterok:$j2 --array=1-18 --export=ALL,LIVER_STEP=run $SB)
echo "prepare $j1; smoke $j2; runs $j3 (array 1-18)" | tee -a results/20261120_v0.2.5.2fast_LiverBaseline/logs/submitted.txt

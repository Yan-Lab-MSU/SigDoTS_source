#!/bin/bash
# 20261119_LiverAPAP_submit.sh
# Chain on the scavenger queue (short, restart-safe jobs): prepare -> smoke (24h_m1, K0 4, <= 20 replicates) -> 18 runs.
# Run from the project root: bash scripts/20261119_LiverAPAP_submit.sh
set -euo pipefail
cd /mnt/research/Yan_Lab/Projects/SigDoTS
mkdir -p results/20261119_v0.2.5.2fast_LiverAPAP/logs/slurm
SB=scripts/20261119_LiverAPAP_array.sbatch
Q="-p scavenger -q scavenger -A scavenger --requeue"
j1=$(sbatch --parsable $Q --job-name=20261119_Liver_prepare --export=ALL,LIVER_STEP=prepare $SB)
j2=$(sbatch --parsable $Q --job-name=20261119_Liver_smoke --dependency=afterok:$j1 --export=ALL,LIVER_STEP=smoke $SB)
j3=$(sbatch --parsable $Q --dependency=afterok:$j2 --array=1-18 --export=ALL,LIVER_STEP=run $SB)
echo "prepare $j1; smoke $j2; runs $j3 (array 1-18)" | tee -a results/20261119_v0.2.5.2fast_LiverAPAP/logs/submitted.txt

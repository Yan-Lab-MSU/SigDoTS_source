#!/bin/bash
# 20261119_v0.2.5.2_OVSemiSyn_Layer1_array.sbatch
# Layer 1 (log-normal scale) of the ovarian semisynthetic study: one array task = one dataset.
# Task -> (gamma, replicate):
#     1-50   gamma 0     reps 51-100  (d1 bridge nulls, continuing reps 1-50 of 20261118_v0.2.5.2_OVSemiSyn_Diag)
#    51-80   gamma 0.25  reps 1-30
#    81-110  gamma 0.5   reps 1-30
#   111-140  gamma 1     reps 1-30
# Submit from the project root:  sbatch --array=1-140%50 scripts/20261119_v0.2.5.2_OVSemiSyn_Layer1_array.sbatch
# A finished task (runs/<set>/rep_NNN.csv exists) is skipped, so resubmitting is safe.
#SBATCH --job-name=20261119_OVSemiSyn_Layer1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --constraint="amd20|amd22|amd24"
#SBATCH --output=/mnt/research/Yan_Lab/Projects/SigDoTS/results/20261118_v0.2.5.2_OVSemiSyn/logs/slurm/%x_%A_%a.out
#SBATCH --error=/mnt/research/Yan_Lab/Projects/SigDoTS/results/20261118_v0.2.5.2_OVSemiSyn/logs/slurm/%x_%A_%a.err

set -euo pipefail
PROJECT=/mnt/research/Yan_Lab/Projects/SigDoTS
T=${SLURM_ARRAY_TASK_ID:?run as an array job}
if   (( T >= 1   && T <= 50  )); then G=0;    R=$((T + 50))
elif (( T >= 51  && T <= 80  )); then G=0.25; R=$((T - 50))
elif (( T >= 81  && T <= 110 )); then G=0.5;  R=$((T - 80))
elif (( T >= 111 && T <= 140 )); then G=1;    R=$((T - 110))
else echo "task $T outside 1-140" >&2; exit 2; fi

module load R-bundle-Bioconductor/3.18-foss-2023a-R-4.3.2
export OPENBLAS_NUM_THREADS=1 FLEXIBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "task $T: layer 1, gamma $G, rep $R, host $(hostname), start $(date)"
cd "$PROJECT"
/usr/bin/time -v Rscript scripts/20261119_v0.2.5.2_OVSemiSyn_Layer1.R "$G" "$R" "$R"
echo "end $(date)"

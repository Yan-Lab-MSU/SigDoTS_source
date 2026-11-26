#!/bin/bash
# 20261118_v0.2.5.2_OVSemiSyn_array.sbatch
# Ovarian semisynthetic study on HPCC: one array task = one dataset (generate, save, then SigDoTS + HC-Wald + scSHC).
# Task -> (gamma, replicate):
#     1-100  gamma 0     (null), reps 1-100
#   101-130  gamma 0.25, reps 1-30
#   131-160  gamma 0.5,  reps 1-30
#   161-190  gamma 1,    reps 1-30
# Submit from the project root, choosing the tasks on the command line, e.g.
#   smoke test:  sbatch --array=1,161 scripts/20261118_v0.2.5.2_OVSemiSyn_array.sbatch
#   nulls:       sbatch --array=1-100%50 scripts/20261118_v0.2.5.2_OVSemiSyn_array.sbatch
#   power:       sbatch --array=101-190%50 scripts/20261118_v0.2.5.2_OVSemiSyn_array.sbatch
# A finished task (runs/g<gamma>/rep_NNN.csv exists) is skipped, so resubmitting is safe.
#SBATCH --job-name=20261118_OVSemiSyn
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --constraint="amd20|amd22|amd24"
#SBATCH --output=/mnt/research/Yan_Lab/Projects/SigDoTS/results/20261118_v0.2.5.2_OVSemiSyn/logs/slurm/%x_%A_%a.out
#SBATCH --error=/mnt/research/Yan_Lab/Projects/SigDoTS/results/20261118_v0.2.5.2_OVSemiSyn/logs/slurm/%x_%A_%a.err

set -euo pipefail
PROJECT=/mnt/research/Yan_Lab/Projects/SigDoTS
T=${SLURM_ARRAY_TASK_ID:?run as an array job}
if   (( T >= 1   && T <= 100 )); then G=0;    R=$T
elif (( T >= 101 && T <= 130 )); then G=0.25; R=$((T - 100))
elif (( T >= 131 && T <= 160 )); then G=0.5;  R=$((T - 130))
elif (( T >= 161 && T <= 190 )); then G=1;    R=$((T - 160))
else echo "task $T outside 1-190" >&2; exit 2; fi

module load R-bundle-Bioconductor/3.18-foss-2023a-R-4.3.2
export OPENBLAS_NUM_THREADS=1 FLEXIBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "task $T: gamma $G, rep $R, host $(hostname), start $(date)"
cd "$PROJECT"
/usr/bin/time -v Rscript scripts/20261118_v0.2.5.2_OVSemiSyn_Run.R "$G" "$R" "$R"
echo "end $(date)"

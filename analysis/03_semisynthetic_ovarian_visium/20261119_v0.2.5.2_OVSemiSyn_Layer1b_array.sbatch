#!/bin/bash
# 20261119_v0.2.5.2_OVSemiSyn_Layer1b_array.sbatch
# Layer 1b (paper log-normal latent at real Visium depth): one array task = one dataset, three steps:
#   generate (Layer1b.R gen) -> PRsp analysis (RunPrep.R PRsp L1b_gNNN) -> log-CPM analysis (Layer1b.R log).
# Task -> (gamma, replicate):   1-100 gamma 0 reps 1-100 | 101-130 gamma 0.25 | 131-160 gamma 0.5 | 161-190 gamma 1 (reps 1-30)
# Runs on the scavenger queue (Guanao, 19 Nov); preempted tasks are requeued and finished steps are skipped:
#   sbatch -p scavenger -q scavenger -A scavenger --requeue --array=1-190 scripts/20261119_v0.2.5.2_OVSemiSyn_Layer1b_array.sbatch
#SBATCH --job-name=20261119_OVSemiSyn_Layer1b
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=08:00:00
#SBATCH --constraint="amd20|amd22|amd24"
#SBATCH --output=/mnt/research/Yan_Lab/Projects/SigDoTS/results/20261118_v0.2.5.2_OVSemiSyn/logs/slurm/%x_%A_%a.out
#SBATCH --error=/mnt/research/Yan_Lab/Projects/SigDoTS/results/20261118_v0.2.5.2_OVSemiSyn/logs/slurm/%x_%A_%a.err

set -euo pipefail
PROJECT=/mnt/research/Yan_Lab/Projects/SigDoTS
T=${SLURM_ARRAY_TASK_ID:?run as an array job}
if   (( T >= 1   && T <= 100 )); then G=0;    S=L1b_g000; R=$T
elif (( T >= 101 && T <= 130 )); then G=0.25; S=L1b_g025; R=$((T - 100))
elif (( T >= 131 && T <= 160 )); then G=0.5;  S=L1b_g050; R=$((T - 130))
elif (( T >= 161 && T <= 190 )); then G=1;    S=L1b_g100; R=$((T - 160))
else echo "task $T outside 1-190" >&2; exit 2; fi

module load R-bundle-Bioconductor/3.18-foss-2023a-R-4.3.2
export OPENBLAS_NUM_THREADS=1 FLEXIBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "task $T: layer 1b, gamma $G ($S), rep $R, host $(hostname), start $(date)"
cd "$PROJECT"
Rscript scripts/20261119_v0.2.5.2_OVSemiSyn_Layer1b.R "$G" "$R" "$R" gen
echo "== PRsp $(date)"
/usr/bin/time -v Rscript scripts/20261119_v0.2.5.2_OVSemiSyn_RunPrep.R PRsp "$S" "$R" "$R"
echo "== log-CPM $(date)"
/usr/bin/time -v Rscript scripts/20261119_v0.2.5.2_OVSemiSyn_Layer1b.R "$G" "$R" "$R" log
echo "end $(date)"

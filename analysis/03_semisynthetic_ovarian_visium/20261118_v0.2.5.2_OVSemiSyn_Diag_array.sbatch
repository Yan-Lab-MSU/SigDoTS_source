#!/bin/bash
# 20261118_v0.2.5.2_OVSemiSyn_Diag_array.sbatch
# The three pre-specified null diagnostics of the ovarian semisynthetic study (one array task = one dataset).
# Task -> (diagnostic, replicate):
#     1-50   d1 bridge       (paper Poisson log-normal generator on the ovarian coordinates), reps 1-50
#    51-100  d2 deep counts  (study generator, library x100), reps 1-50
#   101-150  d3 fixed depth  (study generator, every spot at the median library 24,555), reps 1-50
#   151-200  d2 deep counts, reps 51-100 (added 19 Nov: d2 gave 6/50, inside the pre-set 5-7 band -> extend to 100)
# Submit from the project root:  sbatch --array=1-150%50 scripts/20261118_v0.2.5.2_OVSemiSyn_Diag_array.sbatch
# A finished task (runs/<diag>/rep_NNN.csv exists) is skipped, so resubmitting is safe.
#SBATCH --job-name=20261118_OVSemiSyn_Diag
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
if   (( T >= 1   && T <= 50  )); then D=1; R=$T
elif (( T >= 51  && T <= 100 )); then D=2; R=$((T - 50))
elif (( T >= 101 && T <= 150 )); then D=3; R=$((T - 100))
elif (( T >= 151 && T <= 200 )); then D=2; R=$((T - 100))
else echo "task $T outside 1-200" >&2; exit 2; fi

module load R-bundle-Bioconductor/3.18-foss-2023a-R-4.3.2
export OPENBLAS_NUM_THREADS=1 FLEXIBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "task $T: diagnostic $D, rep $R, host $(hostname), start $(date)"
cd "$PROJECT"
/usr/bin/time -v Rscript scripts/20261118_v0.2.5.2_OVSemiSyn_Diag.R "$D" "$R" "$R"
echo "end $(date)"

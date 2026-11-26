#!/bin/bash
# 20261119_v0.2.5.2_OVSemiSyn_Prep_array.sbatch  <PREP> <dev|eval>
# One array task = one dataset for scripts/20261119_v0.2.5.2_OVSemiSyn_RunPrep.R.
#   dev:  tasks 1-30 -> dev_g000 reps 1-30; tasks 31-40 -> dev_g100 reps 1-10     (PREP = GEN generates them)
#   eval: tasks 1-100 -> g000; 101-130 -> g025; 131-160 -> g050; 161-190 -> g100  (main-study datasets, read only)
#   layer1: tasks 1-100 -> d1_bridge; 101-130 -> L1_g025; 131-160 -> L1_g050; 161-190 -> L1_g100  (layer-1 datasets, read only; 19 Nov)
# e.g.  sbatch --array=1-40 scripts/20261119_v0.2.5.2_OVSemiSyn_Prep_array.sbatch GEN dev
#       sbatch --array=1-40%40 --dependency=afterok:<gen job> scripts/20261119_v0.2.5.2_OVSemiSyn_Prep_array.sbatch PRsnr10 dev
#       sbatch --array=1-190%50 scripts/20261119_v0.2.5.2_OVSemiSyn_Prep_array.sbatch <chosen PREP> eval
#SBATCH --job-name=20261119_OVSemiSyn_Prep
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
PREP=${1:?PREP}; MODE=${2:?dev or eval}
T=${SLURM_ARRAY_TASK_ID:?run as an array job}
if [[ "$MODE" == dev ]]; then
  if   (( T >= 1  && T <= 30 )); then S=dev_g000; R=$T
  elif (( T >= 31 && T <= 40 )); then S=dev_g100; R=$((T - 30))
  else echo "dev task $T outside 1-40" >&2; exit 2; fi
elif [[ "$MODE" == eval ]]; then
  if   (( T >= 1   && T <= 100 )); then S=g000; R=$T
  elif (( T >= 101 && T <= 130 )); then S=g025; R=$((T - 100))
  elif (( T >= 131 && T <= 160 )); then S=g050; R=$((T - 130))
  elif (( T >= 161 && T <= 190 )); then S=g100; R=$((T - 160))
  else echo "eval task $T outside 1-190" >&2; exit 2; fi
elif [[ "$MODE" == layer1 ]]; then
  if   (( T >= 1   && T <= 100 )); then S=d1_bridge; R=$T
  elif (( T >= 101 && T <= 130 )); then S=L1_g025; R=$((T - 100))
  elif (( T >= 131 && T <= 160 )); then S=L1_g050; R=$((T - 130))
  elif (( T >= 161 && T <= 190 )); then S=L1_g100; R=$((T - 160))
  else echo "layer1 task $T outside 1-190" >&2; exit 2; fi
else echo "mode must be dev, eval or layer1" >&2; exit 2; fi
module load R-bundle-Bioconductor/3.18-foss-2023a-R-4.3.2
export OPENBLAS_NUM_THREADS=1 FLEXIBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "task $T: $PREP $S rep $R, host $(hostname), start $(date)"
cd "$PROJECT"
/usr/bin/time -v Rscript scripts/20261119_v0.2.5.2_OVSemiSyn_RunPrep.R "$PREP" "$S" "$R" "$R"
echo "end $(date)"

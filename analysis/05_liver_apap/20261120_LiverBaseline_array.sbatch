#!/bin/bash
# 20261120_LiverBaseline_array.sbatch
# Healthy liver Visium baseline (plan fixed 20 Nov): prepare / smoke / 18 runs (9 sections x K0 {8, 12}).
# Submitted by 20261120_LiverBaseline_submit.sh.
#SBATCH --job-name=20261120_LiverBaseline
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --constraint=amd24
#SBATCH --output=/mnt/research/Yan_Lab/Projects/SigDoTS/results/20261120_v0.2.5.2fast_LiverBaseline/logs/slurm/%x_%A_%a.out
#SBATCH --error=/mnt/research/Yan_Lab/Projects/SigDoTS/results/20261120_v0.2.5.2fast_LiverBaseline/logs/slurm/%x_%A_%a.err

module --force purge
module load R-bundle-CRAN/2025.10-foss-2025a
export OPENBLAS_NUM_THREADS=1 FLEXIBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /mnt/research/Yan_Lab/Projects/SigDoTS
if [ "${LIVER_STEP:-run}" = "prepare" ]; then
  /usr/bin/time -v Rscript scripts/20261120_LiverBaseline_Prepare.R
elif [ "${LIVER_STEP:-run}" = "smoke" ]; then
  SIGDOTS_B_MAX=20 /usr/bin/time -v Rscript scripts/20261120_LiverBaseline_Run.R GSE236424_Sample16A 8
else
  /usr/bin/time -v Rscript scripts/20261120_LiverBaseline_Run.R
fi

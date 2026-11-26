#!/bin/bash
# 20261120_LiverAPAP_Competitors_array.sbatch
# Liver injury Visium: HC-Wald + scSHC (tasks 1-12, 6 sections x K0 8/12) and CHOIR (tasks 13-18, one per section).
# Submit from the project root (scavenger: short, restart-safe tasks; finished tasks are skipped):
#   sbatch -p scavenger -q scavenger -A scavenger --requeue --array=1-18 scripts/20261120_LiverAPAP_Competitors_array.sbatch
#SBATCH --job-name=20261120_LiverAPAP_Competitors
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --constraint=amd24
#SBATCH --output=/mnt/research/Yan_Lab/Projects/SigDoTS/results/20261119_v0.2.5.2fast_LiverAPAP/logs/slurm/%x_%A_%a.out
#SBATCH --error=/mnt/research/Yan_Lab/Projects/SigDoTS/results/20261119_v0.2.5.2fast_LiverAPAP/logs/slurm/%x_%A_%a.err

module --force purge
module load R-bundle-CRAN/2025.10-foss-2025a
export R_LIBS_USER=/mnt/research/Yan_Lab/Projects/SigDoTS/software/R-4.5.1_library
export OPENBLAS_NUM_THREADS=1 FLEXIBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /mnt/research/Yan_Lab/Projects/SigDoTS
/usr/bin/time -v Rscript scripts/20261120_LiverAPAP_Competitors_Run.R

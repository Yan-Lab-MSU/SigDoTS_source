#!/bin/bash
# 20261119_v0.2.5.2_OVSemiSyn_FigData.sbatch: runs scripts/20261119_v0.2.5.2_OVSemiSyn_FigData.R once (figure tables).
#SBATCH --job-name=20261119_OVSemiSyn_FigData
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --constraint="amd20|amd22|amd24"
#SBATCH --output=/mnt/research/Yan_Lab/Projects/SigDoTS/results/20261118_v0.2.5.2_OVSemiSyn/logs/slurm/%x_%j.out
#SBATCH --error=/mnt/research/Yan_Lab/Projects/SigDoTS/results/20261118_v0.2.5.2_OVSemiSyn/logs/slurm/%x_%j.err
set -euo pipefail
module load R-bundle-Bioconductor/3.18-foss-2023a-R-4.3.2
export OPENBLAS_NUM_THREADS=1 FLEXIBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /mnt/research/Yan_Lab/Projects/SigDoTS
Rscript scripts/20261119_v0.2.5.2_OVSemiSyn_FigData.R

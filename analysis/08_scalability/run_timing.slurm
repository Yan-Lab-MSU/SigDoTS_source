#!/bin/bash --login
#SBATCH --job-name=fig2i_onecore
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --constraint=amd24
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
# One array element = one dataset (manifests/design.csv). Stages generate -> sigdots -> hcwald -> scshc, each in its
# own srun step on one core. --array, --mem and --time are set by submit.sh.

module purge
module load R-bundle-CRAN/2025.10-foss-2025a
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 FLEXIBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
OUT="${SCALABILITY_OUT:-$SLURM_SUBMIT_DIR/output}"
TRACE_DIR="$OUT/accounting/memtrace"
mkdir -p "$TRACE_DIR"
step() {
  srun --cpus-per-task="$SLURM_CPUS_PER_TASK" \
    bash step.sh "$SLURM_ARRAY_TASK_ID" "$1" \
      "logs/${SLURM_JOB_NAME}_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}_$1.mempeak" "$TRACE_DIR"
}
echo "host $(hostname); array job $SLURM_ARRAY_JOB_ID task $SLURM_ARRAY_TASK_ID; cpus $SLURM_CPUS_PER_TASK; $(date)"
# Every method needs the data; HC-Wald and scSHC need SigDoTS's candidate tree.
status=0
step generate || exit 1
step sigdots || exit 1
step hcwald || status=1
step scshc || status=1
echo "done $(date); status $status"
exit "$status"

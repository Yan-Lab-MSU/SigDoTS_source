#!/bin/bash --login
#SBATCH --job-name=fig2i_onecore_summary
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Starts after both arrays have ended (submit.sh); a failed or missing element marks the tables PROVISIONAL.

set -e
module purge
module load R-bundle-CRAN/2025.10-foss-2025a
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 FLEXIBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
OUT="${SCALABILITY_OUT:-$SLURM_SUBMIT_DIR/output}"
mkdir -p "$OUT/accounting"
echo "===== sacct of the arrays ====="
for J in $(cat logs/array_job_ids.txt); do
  sacct -j "$J" --parsable2 --format=JobID,JobName,NodeList,State,ExitCode,Elapsed,MaxRSS,AllocCPUS,Start,End \
    >> "$OUT/accounting/sacct_steps.psv"
done
echo "===== collect ====="
Rscript --vanilla collect.R
echo "===== memory traces and checks ====="
Rscript --vanilla summarize_traces.R
echo "===== figure ====="
Rscript --vanilla makeplot_panel_i.R
echo "===== SUMMARY COMPLETE ====="

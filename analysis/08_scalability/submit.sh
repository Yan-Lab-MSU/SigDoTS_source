#!/bin/bash
# Submits the 12 datasets as two Slurm arrays (by memory need) and the summary job. Run prepare.R first.
#   bash submit.sh
set -euo pipefail
cd "$(dirname "$0")"
OUT="${SCALABILITY_OUT:-$PWD/output}"
test -f "$OUT/manifests/design.csv"
mkdir -p logs
J1=$(sbatch --parsable --array=1-10 --mem=8G --time=06:00:00 run_timing.slurm)
J2=$(sbatch --parsable --array=11-12 --mem=24G --time=12:00:00 run_timing.slurm)
printf "%s\n%s\n" "$J1" "$J2" > logs/array_job_ids.txt
J3=$(sbatch --parsable --dependency=afterany:${J1}:${J2} run_summary.slurm)
echo "arrays $J1 (400-5,041 units) and $J2 (10,000 units); summary $J3"
echo "$(date '+%Y-%m-%d %H:%M:%S %Z') submitted arrays $J1 $J2 summary $J3" >> logs/submissions.txt

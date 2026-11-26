#!/bin/bash
# The two new 2,000-unit experiments (20261117_v0.2.5.2_Sim2000.R), single-core workers as in the paper's runs
# (n_cores = 1). Existing rep files (the smoke tests) are skipped. On jsb1 as /tmp/sigdots_prof/launch_sim2000.sh.
#   Phase A (accuracy, 79 workers):
#     experiment 1, K0 sweep: global null reps 1-100 (20 workers x 5 reps), three domains reps 2-10 (9 x 1; rep 1 = smoke test);
#     experiment 2, normal-adaptive: null 1-100 (20 x 5), three domains 1-40 (10 x 4), five domains 1-40 (10 x 4),
#                   delta sweep 0.9-1.7 reps 1-10 (2 workers x 5 reps per delta).
#   Phase B (timing, starts when phase A has finished so the node is quieter, 15 workers):
#     null reps 1-20 (5 x 4), three domains 1-10 (5 x 2), five domains 1-10 (5 x 2); each dataset runs bootstrap
#     B 10-50, bootstrap B 20-120 and normal-adaptive 10/50 back to back in one process.
cd ~/Projects/spaSigClust || exit 1
export R_LIBS=/home/guanao/R/x86_64-pc-linux-gnu-library/4.2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset SPASIGCLUST_SMOKE PANEL_SOURCE_ONLY
OUT=results/20261117_v0.2.5.2_Sim2000
mkdir -p $OUT/logs
run() {  # experiment scenario first last
  /usr/bin/time -v -o $OUT/logs/$1_$2_reps_$3-$4.time \
    Rscript scripts/20261117_v0.2.5.2_Sim2000.R $1 $2 $3 $4 > $OUT/logs/$1_$2_reps_$3-$4.log 2>&1 &
}
echo "phase A (accuracy) start $(date)" >> $OUT/logs/launch.out
for r in $(seq 1 5 96); do run k0sweep null $r $((r + 4)); done
for r in $(seq 2 10); do run k0sweep three $r $r; done      # rep 1 runs as a smoke test
for r in $(seq 1 5 96); do run pvalcmp null $r $((r + 4)); done
for r in $(seq 1 4 37); do run pvalcmp three $r $((r + 3)); run pvalcmp five $r $((r + 3)); done
for d in 0.90 1.10 1.30 1.50 1.70; do run pvalcmp delta$d 1 5; run pvalcmp delta$d 6 10; done
wait
echo "phase A (accuracy) done $(date)" >> $OUT/logs/launch.out
echo "phase B (timing) start $(date)" >> $OUT/logs/launch.out
for r in 1 5 9 13 17; do run timing null $r $((r + 3)); done
for r in 1 3 5 7 9; do run timing three $r $((r + 1)); run timing five $r $((r + 1)); done
wait
echo "phase B (timing) done $(date)" >> $OUT/logs/launch.out

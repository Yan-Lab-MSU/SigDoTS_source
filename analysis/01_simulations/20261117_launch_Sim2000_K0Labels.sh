#!/bin/bash
# Experiment 1 three-domain runs again with labels, boundary F1 and oracle ARI (k0labels mode of
# 20261117_v0.2.5.2_Sim2000.R), for the paper's K0-sweep plot script (Figure 3 h). 10 single-core workers, one
# replicate each (K0 4, 6, 9, 12, 18 in turn). On jsb1 as /tmp/sigdots_prof/launch_sim2000_k0labels.sh.
cd ~/Projects/spaSigClust || exit 1
export R_LIBS=/home/guanao/R/x86_64-pc-linux-gnu-library/4.2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset SPASIGCLUST_SMOKE PANEL_SOURCE_ONLY
OUT=results/20261117_v0.2.5.2_Sim2000
mkdir -p $OUT/logs
echo "k0labels start $(date)" >> $OUT/logs/launch.out
for r in $(seq 1 10); do
  /usr/bin/time -v -o $OUT/logs/k0labels_three_reps_$r-$r.time \
    Rscript scripts/20261117_v0.2.5.2_Sim2000.R k0labels three $r $r > $OUT/logs/k0labels_three_reps_$r-$r.log 2>&1 &
done
wait
echo "k0labels done $(date)" >> $OUT/logs/launch.out

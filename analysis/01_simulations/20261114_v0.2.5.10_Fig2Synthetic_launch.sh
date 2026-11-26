#!/bin/bash
# 20261114_v0.2.5.10_Fig2Synthetic_launch.sh
# Runs 20261114_v0.2.5.10_Fig2Synthetic.R for Figure 2 a-i with nulls v02510 and prototype (fast).
#   phase 1  panels a-h: null (100 units), alt3 (40), alt5 (40), delta (50) on every lattice in
#            FIG2_LATTICES, default "fig2 50x40": the paper's lattices, i.e. Figure 2's (12x12; alt5
#            20x20) and the supplement's n = 2,000 (50x40). One lattice at a time, 12 workers x 6 cores
#   data     first, every dataset of phases 1 and 2 is simulated and saved, one process at a time,
#            with the BLAS thread variables unset: the paper's data depend on OpenBLAS's thread
#            count, and only the default reproduces them (see the runner's header)
#   phase 2  panel i: one run at a time (each dataset x each null) on 10 cores, as the paper timed it, with a 1-second sampler
#            of the memory of all processes of the run (RSS and PSS summed over the R process and
#            its forked workers). Phase 2 starts only after phase 1, so nothing else of ours runs
#            beside the timed runs.
# Usage: nohup bash 20261114_v0.2.5.10_Fig2Synthetic_launch.sh [data|phase1|phase2|all] > <log> 2>&1 < /dev/null &
# Set FIG2_PVALUE=normal_adaptive in the environment for the paper's p-value method (default bootstrap).
cd ~/Projects/spaSigClust || exit 1
WHAT=${1:-all}
S=scripts/20261114_v0.2.5.10_Fig2Synthetic.R
R=results/20261114_v0.2.5.10_Fig2Synthetic
mkdir -p $R/logs
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
NULLS=v02510,prototype
LATTICES=${FIG2_LATTICES:-"fig2 50x40"}   # "fig2" = each scenario's Figure 2 lattice (12x12; alt5 20x20)
spec() { [ "$2" = fig2 ] && echo $1 || echo $1:$2; }   # scenario lattice -> runner argument

worker() { # scenario[:lattice] first last cores nulls
  local tag=${1/:/_}
  /usr/bin/time -v -o $R/logs/${tag}_$2-$3.time Rscript $S $1 $2 $3 $4 $5 > $R/logs/${tag}_$2-$3.log 2>&1 < /dev/null
}
descendants() { # pid -> the pid and all its descendants
  ps -eo pid=,ppid= | awk -v root=$1 '{ kids[$2] = kids[$2] " " $1 }
    END { q = root; out = root; while (q != "") { split(q, a, " "); q = "";
          for (i in a) { n = split(kids[a[i]], c, " "); for (j = 1; j <= n; j++) { out = out " " c[j]; q = q " " c[j] } } }
          print out }'
}
mem_peak() { # pid outfile: sample every second until the process ends; write the peaks in MiB
  local pid=$1 out=$2 max_rss=0 max_pss=0 rss pss r s q
  while kill -0 $pid 2>/dev/null; do
    rss=0; pss=0
    for q in $(descendants $pid); do
      r=$(awk '/^VmRSS:/ {print $2}' /proc/$q/status 2>/dev/null); rss=$((rss + ${r:-0}))
      s=$(awk '/^Pss:/ {print $2}' /proc/$q/smaps_rollup 2>/dev/null); pss=$((pss + ${s:-0}))
    done
    [ $rss -gt $max_rss ] && max_rss=$rss
    [ $pss -gt $max_pss ] && max_pss=$pss
    sleep 1
  done
  printf "peak_rss_mib,peak_pss_mib\n%d,%d\n" $((max_rss / 1024)) $((max_pss / 1024)) > $out
}

data_step() { # scenario[:lattice] n_units -- the paper's BLAS setting: thread variables unset
  local tag=${1/:/_}
  env -u OMP_NUM_THREADS -u OPENBLAS_NUM_THREADS -u MKL_NUM_THREADS \
    Rscript $S $1 1 $2 1 none > $R/logs/${tag}_data.log 2>&1 < /dev/null
}

if [ "$WHAT" = all ] || [ "$WHAT" = data ]; then
  # One process at a time: each uses OpenBLAS's default (all-core) threads, as the paper's runs did.
  for lat in $LATTICES; do
    for x in null:100 alt3:40 alt5:40 delta:50; do
      IFS=: read s n <<< "$x"
      data_step $(spec $s $lat) $n
    done
  done
  data_step size 12
  echo "data step done $(date)"
fi

if [ "$WHAT" = all ] || [ "$WHAT" = phase1 ]; then
  # One lattice at a time (12 workers x 6 cores = 72 cores), every scenario on every lattice.
  for lat in $LATTICES; do
    for x in null:1:25 null:26:50 null:51:75 null:76:100 alt3:1:20 alt3:21:40 \
             alt5:1:10 alt5:11:20 alt5:21:30 alt5:31:40 delta:1:25 delta:26:50; do
      IFS=: read s a b <<< "$x"
      worker $(spec $s $lat) $a $b 6 $NULLS &
    done
    wait
    echo "phase 1, lattice $lat done $(date)"
  done
fi

if [ "$WHAT" = all ] || [ "$WHAT" = phase2 ]; then
  for u in $(seq 1 12); do
    for nl in v02510 prototype; do
      f=$R/size/unit_$(printf %03d $u)_$nl
      [ -e $f.csv ] && continue
      /usr/bin/time -v -o $f.time Rscript $S size $u $u 10 $nl > $R/logs/size_${u}_$nl.log 2>&1 < /dev/null &
      pid=$!
      mem_peak $pid $f.mem
      wait $pid
    done
  done
  echo "phase 2 done $(date)"
fi

#!/bin/bash
# Runs one stage of one dataset in its own process while memsampler.sh reads the step's cgroup memory every 0.01 s.
#   bash step.sh <index> <stage> <peakfile> <trace_dir>
ulimit -c 0
cg=/sys/fs/cgroup$(awk -F: '$1=="0"{print $3}' /proc/self/cgroup)
peakfile=$3
tracefile="$4/$(basename "${3%.mempeak}").memtrace.csv"
bash memsampler.sh "$cg" "$peakfile" "$tracefile" 0.01 &
sampler=$!
Rscript --vanilla run_step.R "$1" "$2"; rc=$?
kill "$sampler" 2>/dev/null; wait "$sampler" 2>/dev/null
echo "cgroup $cg" >> "$peakfile"
exit "$rc"

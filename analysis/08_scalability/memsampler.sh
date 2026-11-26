#!/bin/bash
# Reads <cgroup_dir>/memory.current every <interval_s> seconds. Every reading goes to <tracefile>
# ("t_epoch_s,bytes,nprocs"); the largest value goes to <peakfile>. Stop it with SIGTERM.
#   bash memsampler.sh <cgroup_dir> <peakfile> <tracefile> <interval_s>
cg=$1; peakfile=$2; tracefile=$3; dt=$4
[ -r "$cg/memory.current" ] || { echo "memsampler: cannot read $cg/memory.current" >&2; exit 1; }
peak=0
trap 'echo "$peak" > "$peakfile"; exit 0' TERM INT
exec 8>>"$tracefile"
echo "t_epoch_s,bytes,nprocs" >&8
exec 9<> <(:)   # empty pipe: "read -t" on it waits <interval_s> without starting a process
echo 0 > "$peakfile"
while :; do
  read -r v < "$cg/memory.current" || v=0
  mapfile -t procs < "$cg/cgroup.procs"
  printf '%s,%s,%s\n' "$EPOCHREALTIME" "$v" "${#procs[@]}" >&8
  if (( v > peak )); then peak=$v; echo "$peak" > "$peakfile"; fi
  read -r -t "$dt" -u 9 _ || :
done

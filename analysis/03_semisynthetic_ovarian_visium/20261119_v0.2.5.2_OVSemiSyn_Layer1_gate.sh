#!/bin/bash
# 20261119_v0.2.5.2_OVSemiSyn_Layer1_gate.sh
# Technical gate after the layer-1 smoke (array tasks 1 = gamma 0 rep 51, 111 = gamma 1 rep 1). Passes when both
# result rows exist with SigDoTS, HC-Wald and scSHC all run without error (no rule on the results themselves);
# then submits all 140 layer-1 tasks to the scavenger queue (finished tasks are skipped).
set -uo pipefail
cd /mnt/research/Yan_Lab/Projects/SigDoTS
R=results/20261118_v0.2.5.2_OVSemiSyn
LOG=$R/logs/20261119_Layer1_gate.log
ok=1
for f in $R/runs/d1_bridge/rep_051.csv $R/runs/L1_g100/rep_001.csv; do
  if [[ ! -f $f ]]; then echo "missing $f" | tee -a $LOG; ok=0; continue; fi
  echo "== $f" | tee -a $LOG
  python3 - "$f" <<'PY' | tee -a $LOG
import csv, sys
r = next(csv.DictReader(open(sys.argv[1])))
keys = ["gamma", "rep", "sigdots_ok", "sigdots_error", "root_p", "K_candidate", "K_sigdots", "ari_sigdots",
        "K_wald", "ari_wald", "wald_error", "K_scshc", "ari_scshc", "scshc_error", "sigdots_s", "wald_s", "scshc_s"]
print("  ".join(f"{k}={r.get(k, '')}" for k in keys))
bad = r.get("sigdots_ok") != "TRUE" or any(r.get(k, "NA") not in ("", "NA") for k in ("sigdots_error", "wald_error", "scshc_error")) \
      or any(r.get(k, "NA") in ("", "NA") for k in ("K_sigdots", "K_wald", "K_scshc"))
print("ROW BAD" if bad else "ROW OK")
PY
  grep -q "ROW OK" <(tail -1 $LOG) || ok=0
done
if (( ok )); then
  # scavenger queue (Guanao, 19 Nov: tasks are short): idle nodes, preempted jobs are requeued (PreemptMode REQUEUE);
  # safe here because each task saves its dataset first, writes its row last and uses a fixed SigDoTS seed
  sbatch -p scavenger -q scavenger -A scavenger --requeue --array=1-140 scripts/20261119_v0.2.5.2_OVSemiSyn_Layer1_array.sbatch 2>&1 | grep Submitted | sed "s/^/GATE PASS, full layer 1 (scavenger): /" | tee -a $LOG
else
  echo "GATE FAIL: full layer 1 NOT submitted" | tee -a $LOG
fi

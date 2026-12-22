#!/bin/bash
# Step (0) of the queue in exp34/PLAN.md ("Cost and order on GPU 7"): 3 epochs of SeaMoon's own
# training loop through run_train_ext.py, seed 8, released ProstT5 settings, 4 GB limit each.
#   Phase 1: one run alone (single): monitor on, weight 0, as the baselines will run.
#   Phase 2: three runs side by side:
#     par_same     the same config as single (timing pair; also same-seed repeatability)
#     par_plain    weight 0, monitor off: the upstream loss with no extra operation
#                  (3-epoch form of the weight-0 test: its training loss should equal single's)
#     par_penalty  weight 0.95, monitor on: the penalty's time and memory per epoch
# Rule, fixed in the plan before this run: three side by side if their epoch time is under
# 1.5 times the single run's; else two, or one.
# Epoch time = mean of epochs 2 and 3 (the first epoch includes loading).
source "$(dirname "$0")/../common.sh"
export CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=7
W=$P/runs/timing34
mkdir -p $W
mkcfg() {  # name coeff monitor
  mkdir -p $W/$1
  $PY -I - "$P/scripts/cfg/train_timing.json" "$W/$1" "$2" "$3" <<'PY'
import json, sys
base, out, coeff, mon = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4] == "true"
c = json.load(open(base))
c["Data"]["log_dir"] = f"{out}/logs"
c["Training_Configuration"]["nb_epochs"] = 3
c["Misc"]["seed"] = 8
c["Loss"]["coeff_elastic"] = coeff
c["Loss"]["elastic_monitor"] = mon
c["Loss"]["elastic_cutoff"] = 10.0
json.dump(c, open(f"{out}/cfg.json", "w"), indent=1)
PY
}
run() {  # name
  (cd $W/$1 && $PY -I $P/scripts/exp34/run_train_ext.py "$CODE" $W/$1/cfg.json 4 > $W/$1/train.log 2>&1)
  echo "$1 rc $? $(grep 'TRAIN RESULT' $W/$1/train.log | cut -c1-400)"
  grep -E 'Error|Traceback' $W/$1/train.log | head -3
}
summ() { echo "== $1"; $PY -I $P/scripts/summarise.py tb $W/$1/logs/runs; }
mkcfg single 0 true; mkcfg par_same 0 true; mkcfg par_plain 0 false; mkcfg par_penalty 0.95 true
echo "phase 1 start $(date -Is) load $(cut -d' ' -f1-3 /proc/loadavg)"
run single
echo "phase 2 start $(date -Is) load $(cut -d' ' -f1-3 /proc/loadavg)"
run par_same & A=$!
run par_plain & B=$!
run par_penalty & C=$!
wait $A $B $C
echo "phase 2 end $(date -Is) load $(cut -d' ' -f1-3 /proc/loadavg)"
for R in single par_same par_plain par_penalty; do summ $R; done
echo "TIMING34 DONE $(date -Is)"

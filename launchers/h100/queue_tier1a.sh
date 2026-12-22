#!/bin/bash
# Steps (1) to (3) of the queue in exp34/PLAN.md, one run at a time on GPU 7 (the user's choice,
# 10 December, after the timing test: three side by side ran 3.3 times slower per epoch).
#   (1) baselines, full list, seeds 8, 9, 10, 500 epochs (train_run.sh, weight 0, monitor on)
#   (2) experiment 4 pilots, plain and gated, 100 epochs, seed 8 (train_modes.py)
#   (3) penalty control, lambda_E = 0.95, full list, seeds 8, 9, 10, 500 epochs
# Before each run it waits until GPU 7 has at least 6 GB free (each run is limited to 4 GB).
# A run that already finished is skipped, so the queue can be relaunched after a stop.
source "$(dirname "$0")/../common.sh"
FULL=lists/train_list_5ref.txt
waitgpu() {
  while :; do
    F=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i 7)
    [[ $F -ge 6000 ]] && { echo "GPU 7 free ${F} MiB $(date -Is)"; return; }
    echo "GPU 7 free ${F} MiB, waiting $(date -Is)"; sleep 300
  done
}
base() {  # name seed coeff
  [[ -e $P/runs/exp34/$1/run_summary.json ]] && { echo "$1 done before, skipped"; return; }
  waitgpu
  bash $P/scripts/exp34/train_run.sh $1 $2 $3 $FULL
}
pilot() {  # variant
  O=$P/runs/exp34/pilot_$1
  [[ -e $O/summary.json ]] && { echo "pilot_$1 done before, skipped"; return; }
  mkdir -p $O
  GATE=false; [[ $1 == gated ]] && GATE=true
  cat > $O/cfg.json <<JSON
{"data": "$P/data/precomputed_emb", "modes": "$P/data/modes_rc10", "train_list": "$P/$FULL",
 "val_list": "$P/lists/val_list.txt", "out_dir": "$O", "epochs": 100, "seed": 8, "cap_GB": 4, "gate": $GATE}
JSON
  waitgpu
  echo "== pilot_$1 start $(date -Is)"
  CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=7 $PY -I scripts/exp34/train_modes.py train "$CODE" $O/cfg.json \
    > $O/train.log 2>&1
  echo "pilot_$1 rc $? $(date -Is) $(grep 'TRAIN MODES' $O/train.log | cut -c1-300)"
}
base base_full_s8 8 0
base base_full_s9 9 0
base base_full_s10 10 0
pilot plain
pilot gated
base pen095_full_s8 8 0.95
base pen095_full_s9 9 0.95
base pen095_full_s10 10 0.95
echo "QUEUE TIER1A DONE $(date -Is)"

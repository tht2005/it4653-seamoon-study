#!/bin/bash
# Plumbing check of the experiment 4 training script on GPU 7 under a 4 GB limit: 2 epochs on
# the validation list as if it were a training list (1,099 samples), once per variant, then
# the eval mode on the same list. No test protein is read; the numbers mean nothing.
source "$(dirname "$0")/../common.sh"
export CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=7
for V in plain gated; do
  O=$P/runs/modes_smoke/$V
  mkdir -p $O
  GATE=false; [[ $V == gated ]] && GATE=true
  cat > $O/cfg.json <<JSON
{"data": "$P/data/precomputed_emb", "modes": "$P/data/modes_rc10", "train_list": "$P/lists/val_list.txt",
 "val_list": "$P/lists/val_list.txt", "out_dir": "$O", "epochs": 2, "seed": 8, "cap_GB": 4, "gate": $GATE}
JSON
  $PY -I scripts/exp34/train_modes.py train "$CODE" $O/cfg.json 2>&1 | grep -E 'TRAIN MODES|Error|error|Traceback' | cut -c1-400
  cat $O/log.jsonl
  $PY -I scripts/exp34/train_modes.py eval "$CODE" $O/cfg.json $O/best.pt $P/lists/val_list.txt $O/eval_val.csv 2>&1 | grep -E 'EVAL MODES|Error|error|Traceback' | cut -c1-300
done
echo "ALL DONE $(date -Is)"

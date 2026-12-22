#!/bin/bash
# Step (5) of the queue in exp34/PLAN.md, then experiment 1, one run at a time on GPU 7, written
# 11 December after queue_tier1a.sh ended (all 8 runs rc 0).
#   Per seed (8, 9, 10), alternating between experiments 3 and 4 as the plan orders:
#     base_seqp      SeaMoon, sequence-pruned list (experiment 1's pruned arm; experiment 3's
#                    pruned baseline, "0 runs, from experiment 1" in the plan's table)
#     gated_full     experiment 4 main model (the pilot's winner, gated), full list, 500 epochs
#     noperm_seqp    experiment 3 ablation, pruned list, no permutation
#     gated_seqp     experiment 4 main model, pruned list
#     nosign_seqp    experiment 3 ablation, no sign flip
#     free_full      experiment 4 free-field control (no projection, no gate), full list
#     norefl_seqp    experiment 3 ablation, no reflection
#   Then experiment 1's other three lists, three seeds each: base_seqr, base_strp, base_strr.
# Each run is evaluated on the 1,121 test proteins as soon as it ends: SeaMoon runs with
# eval_run.sh, mode models with train_modes.py eval (runs/exp34/<run>/test_eval.csv).
# Before each run it waits until GPU 7 has at least 6 GB free (each run is limited to 4 GB).
# A run that already finished is skipped, so the queue can be relaunched after a stop.
source "$(dirname "$0")/../common.sh"
FULL=lists/train_list_5ref.txt
SEQP=lists/train_5ref_seqpruned.txt
waitgpu() {
  while :; do
    F=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i 7)
    [[ $F -ge 6000 ]] && { echo "GPU 7 free ${F} MiB $(date -Is)"; return; }
    echo "GPU 7 free ${F} MiB, waiting $(date -Is)"; sleep 300
  done
}
seamoon() {  # name seed list ablation
  O=$P/runs/exp34/$1
  if [[ ! -e $O/run_summary.json ]]; then
    waitgpu
    bash $P/scripts/exp34/train_run.sh $1 $2 0 $3 $4
  else
    echo "$1 done before, skipped"
  fi
  [[ -e $O/run_summary.json && ! -e $O/eval/eval_summary.json ]] && \
    bash $P/scripts/exp34/eval_run.sh $1
}
modes() {  # name seed list gate project
  O=$P/runs/exp34/$1
  if [[ ! -e $O/summary.json ]]; then
    mkdir -p $O
    cat > $O/cfg.json <<JSON
{"data": "$P/data/precomputed_emb", "modes": "$P/data/modes_rc10", "train_list": "$P/$3",
 "val_list": "$P/lists/val_list.txt", "out_dir": "$O", "epochs": 500, "seed": $2, "cap_GB": 4,
 "gate": $4, "project": $5}
JSON
    waitgpu
    echo "== $1 start $(date -Is)"
    CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=7 $PY -I scripts/exp34/train_modes.py train "$CODE" $O/cfg.json \
      > $O/train.log 2>&1
    echo "$1 rc $? $(date -Is) $(grep 'TRAIN MODES' $O/train.log | cut -c1-300)"
  else
    echo "$1 done before, skipped"
  fi
  if [[ -e $O/summary.json && ! -e $O/test_eval.csv ]]; then
    CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=7 $PY -I scripts/exp34/train_modes.py eval "$CODE" $O/cfg.json \
      $O/best.pt $P/lists/test_list.txt $O/test_eval.csv > $O/test_eval.log 2>&1
    echo "$1 eval rc $? $(date -Is) $(grep 'EVAL MODES' $O/test_eval.log)"
  fi
}
for s in 8 9 10; do
  seamoon base_seqp_s$s $s $SEQP none
  modes gated_full_s$s $s $FULL true true
  seamoon noperm_seqp_s$s $s $SEQP noperm
  modes gated_seqp_s$s $s $SEQP true true
  seamoon nosign_seqp_s$s $s $SEQP nosign
  modes free_full_s$s $s $FULL false false
  seamoon norefl_seqp_s$s $s $SEQP norefl
done
echo "TIER 1 DONE $(date -Is)"
for s in 8 9 10; do
  seamoon base_seqr_s$s $s lists/train_5ref_seqrand.txt none
  seamoon base_strp_s$s $s lists/train_5ref_structpruned_0.8.txt none
  seamoon base_strr_s$s $s lists/train_5ref_structrand_0.8.txt none
done
echo "QUEUE TIER1B DONE $(date -Is)"

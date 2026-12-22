#!/bin/bash
# Step 0.2 of exp34/PLAN.md on the 1,099 validation proteins. Part 1 uses GPU 7 for about a
# minute under a 4 GB memory limit (the repository's loss needs CUDA); part 2 is CPU only,
# 8 processes at nice 19. Usage: bash scripts/exp34/stiff_check.sh
source "$(dirname "$0")/../common.sh"
OUT=runs/stiff_val
M=ProstT5_5ref_2024-06-18_22-46-27
if [[ ! -s $OUT/joint.pt ]]; then
  CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=7 $PY -I scripts/exp34/stiff_pred.py "$CODE" \
    data/precomputed_emb lists/val_list.txt $OUT 4 2>&1 | grep -E 'STIFF PRED|total samples|Error|error' || exit 1
fi
[[ -s $OUT/joint.pt ]] || { echo "part 1 failed"; exit 1; }
export CUDA_VISIBLE_DEVICES= OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
nice -n 19 $PY -I scripts/exp34/stiff_check.py data/precomputed_emb lists/val_list.txt $OUT/$M $OUT/joint.pt \
  10 8 results/stiff_check_val.csv results/stiff_check_val.json || exit 1
echo "ALL DONE $(date -Is)"

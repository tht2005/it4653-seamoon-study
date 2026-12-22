#!/bin/bash
# Step 4. Evaluate the released ProstT5 weights on the 1,121 test proteins on GPU 7.
source "$(dirname "$0")/common.sh"
export CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=7
mkdir -p runs/eval
$PY -I scripts/eval_released.py "$CODE" "$P/data/precomputed_emb" "$P/lists/test_list.txt" "$P/runs/eval"
rc=$?
cp runs/eval/compare_*.csv runs/eval/eval_summary.json results/ 2>/dev/null
echo "eval rc $rc"

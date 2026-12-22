#!/bin/bash
# One training epoch per batch size on GPU 7, each capped at 12 GB, to see how the 26.6 GB
# peak of a batch-64 run scales with the batch size.
# Usage: [EPOCHS=n] [WORK=dir] bash scripts/mem_probe.sh [batch sizes]   (default: 8 16; 1 epoch)
# With EPOCHS above 1 it also prints the per-epoch times from the TensorBoard log.
source "$(dirname "$0")/common.sh"
export CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=7
for BS in ${@:-8 16}; do
  $PY -I scripts/mem_probe.py "$CODE" scripts/cfg/train_timing.json $BS 12 "$P/${WORK:-runs/memprobe}" ${EPOCHS:-1} 2>&1 \
    | grep -E 'MEM RESULT|Error|error' | tail -3
done
[[ ${EPOCHS:-1} -gt 1 ]] && $PY -I scripts/summarise.py tb "$P/${WORK:-runs/memprobe}/logs/runs"
echo "PROBE DONE $(date -Is)"

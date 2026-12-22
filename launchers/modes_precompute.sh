#!/bin/bash
# The 20 softest modes at 10 angstrom for all training, validation and test samples
# (17,177 ids), CPU only, 8 processes at nice 19. Writes data/modes_rc10 (about 1.2 GB).
source "$(dirname "$0")/../common.sh"
export CUDA_VISIBLE_DEVICES= OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
nice -n 19 $PY -I scripts/exp34/modes_precompute.py data/precomputed_emb data/modes_rc10 10 8 \
  lists/train_list_5ref.txt lists/val_list.txt lists/test_list.txt || exit 1
du -sh data/modes_rc10
echo "ALL DONE $(date -Is)"

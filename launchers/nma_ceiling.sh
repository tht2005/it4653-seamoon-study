#!/bin/bash
# Ceiling check: how much of each test protein's true motion lies in the span of its k softest
# elastic-network modes (explore/nma_ceiling.py). CPU only, 8 processes at nice 19.
# Usage: bash scripts/nma_ceiling.sh [id list] [tag] [cart|torsion]   (default: full test list, cart)
source "$(dirname "$0")/common.sh"
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
LIST=${1:-lists/test_list.txt}
TAG=${2:-test}
SPACE=${3:-cart}
SUF=""; [[ $SPACE == cart ]] || SUF="_$SPACE"
for RC in 15 10; do
  nice -n 19 $PY -I scripts/nma_ceiling.py data/precomputed_emb $LIST \
    results/nma_ceiling_${TAG}${SUF}_rc$RC.csv $RC 8 $SPACE || exit 1
done
echo "ALL DONE"

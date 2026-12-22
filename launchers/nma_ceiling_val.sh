#!/bin/bash
# Step 0.1 of exp34/PLAN.md: spring-cutoff sweep on the 1,099 validation proteins.
# Runs the unchanged ceiling script (scripts/nma_ceiling.py, Cartesian modes) once per cutoff,
# CPU only, 8 processes at nice 19. A cutoff whose CSV exists is skipped, so a rerun resumes.
#
# Selection rule, fixed on 10 December before this run (exp34/PLAN.md, "Step 0.1"):
#   score(rc) = number of validation proteins whose best mix of the 20 softest modes has an
#               error below 0.6 (column comb_min at k = 20).
#   Take the cutoff with the highest score. If other cutoffs score within 11 proteins (1% of
#   1,099) of it, take among those the one with the fewest proteins that have extra
#   zero-energy modes. No test protein is read.
source "$(dirname "$0")/common.sh"
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
for RC in 15 10 12 8 18; do
  OUT=results/nma_ceiling_val_rc$RC.csv
  [[ -s $OUT ]] && { echo "have $OUT"; continue; }
  echo "cutoff $RC start $(date -Is)"
  nice -n 19 $PY -I scripts/nma_ceiling.py data/precomputed_emb lists/val_list.txt $OUT $RC 8 cart || exit 1
done
echo "ALL DONE $(date -Is)"

#!/bin/bash
# Restart queue_abl_mi250.sh if a run dies without an evaluation (an MI250 node was wiped by another
# user's lab harness on 17 December; this costs minutes instead of the whole run).
W=${ROOT:?set ROOT to the working folder, see README.md}
CL=$W/runs/exp34/_claims
MAXATT=${MAXATT:-20}
NAMES=(norefl_seqp_s10)
for att in $(seq 1 "$MAXATT"); do
  left=()
  for n in "${NAMES[@]}"; do
    [[ -e $W/runs/exp34/$n/eval/eval_summary.json ]] && continue
    left+=("$n"); rm -rf "$CL/$n"          # unfinished run, stale claim
  done
  [[ ${#left[@]} -eq 0 ]] && { echo "== DONE $(date -Is)"; exit 0; }
  echo "== attempt $att of $MAXATT, ${#left[@]} unfinished: ${left[*]} $(date -Is)"
  bash "$W/scripts/queue_abl_mi250.sh"
  echo "== attempt $att pool exited rc $? $(date -Is)"; sleep 20
done

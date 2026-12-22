#!/bin/bash
# Restart queue_tier2_mi250.sh if a run dies without an evaluation. Another user's lab harness
# wiped every GPU process on an MI250 node in one second on 17 December; there is no resume code, so a
# wipe costs the time since the last start instead of the whole set. Same shape as
# supervise_abl_mi250.sh and supervise_exp2_mi250.sh.
W=${ROOT:?set ROOT to the working folder, see README.md}
CL=$W/runs/exp34/_claims
MAXATT=${MAXATT:-20}
NAMES=()
for s in 8 9 10; do NAMES+=("norefl_full_s$s" "nosign_full_s$s" "noperm_full_s$s"); done
for s in 8 9 10; do NAMES+=("gated_rand_full_s$s" "plain_full_s$s"); done

finished() {  # a SeaMoon run ends with eval/eval_summary.json, a mode run with test_eval.csv
  [[ -e $W/runs/exp34/$1/eval/eval_summary.json || -e $W/runs/exp34/$1/test_eval.csv ]]
}

for att in $(seq 1 "$MAXATT"); do
  left=()
  for n in "${NAMES[@]}"; do
    finished "$n" && continue
    left+=("$n"); rm -rf "$CL/$n"          # unfinished run, stale claim
  done
  [[ ${#left[@]} -eq 0 ]] && { echo "== DONE $(date -Is)"; exit 0; }
  echo "== attempt $att of $MAXATT, ${#left[@]} unfinished: ${left[*]} $(date -Is)"
  bash "$W/scripts/queue_tier2_mi250.sh"
  echo "== attempt $att pool exited rc $? $(date -Is)"; sleep 20
done
echo "== GAVE UP after $MAXATT attempts $(date -Is)"; exit 1

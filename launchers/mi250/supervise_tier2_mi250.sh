#!/bin/bash
# Restart queue_tier2_mi250.sh if a run dies without an evaluation. Another user's lab harness
# wiped every GPU process on an MI250 node in one second on 17 December; there is no resume code,
# so a wipe costs the time since the last start instead of the whole set. Same shape as
# supervise_abl_mi250.sh and supervise_exp2_mi250.sh.
#
# THE SWEEP ONLY TAKES CLAIMS THAT ARE DEAD. Until 22 December it deleted the claim of every
# unfinished run when it started, which is right for one pool restarting after a crash and wrong
# beside a running pool: two pools on two nodes ran at once, the second wiped the first's four
# live claims, and four runs trained twice into one folder. A claim now carries a heartbeat
# (claim_lib.sh) and this sweep leaves a live one alone. A run held elsewhere is also not a
# reason to give up, so waiting for one does not consume an attempt.
W=${ROOT:?set ROOT to the working folder, see README.md}
CL=$W/runs/exp34/_claims
MAXATT=${MAXATT:-20}       # attempts that actually start a pool
WAIT=${WAIT:-300}          # seconds between checks while another node holds every unfinished run
NAMES=()
for s in 8 9 10; do NAMES+=("norefl_full_s$s" "nosign_full_s$s" "noperm_full_s$s"); done
for s in 8 9 10; do NAMES+=("gated_rand_full_s$s" "plain_full_s$s"); done

. "${CLAIM_LIB:-$W/scripts/claim_lib.sh}"   # claim_live, claim_owner: one definition of a live claim

finished() {  # a SeaMoon run ends with eval/eval_summary.json, a mode run with test_eval.csv
  [[ -e $W/runs/exp34/$1/eval/eval_summary.json || -e $W/runs/exp34/$1/test_eval.csv ]]
}

att=0
while :; do
  left=(); held=()
  for n in "${NAMES[@]}"; do
    finished "$n" && continue
    if claim_live "$CL" "$n"; then
      held+=("$n($(claim_owner "$CL" "$n" | cut -d" " -f1,2 | tr " " ":"))")
      continue                             # a live worker holds it, here or on another node
    fi
    left+=("$n"); rm -rf "$CL/$n"          # unfinished run, and its claim is dead
  done

  if [[ ${#left[@]} -eq 0 && ${#held[@]} -eq 0 ]]; then
    echo "== DONE $(date -Is)"; exit 0
  fi
  if [[ ${#left[@]} -eq 0 ]]; then
    # Nothing here to start, but runs are still going. Not an attempt: there is nothing to retry.
    echo "== waiting ${WAIT}s, ${#held[@]} run(s) held by live workers: ${held[*]} $(date -Is)"
    sleep "$WAIT"; continue
  fi

  att=$((att + 1))
  if (( att > MAXATT )); then
    echo "== GAVE UP after $MAXATT attempts $(date -Is)"; exit 1
  fi
  echo "== attempt $att of $MAXATT, ${#left[@]} to start: ${left[*]}${held[*]:+ | held elsewhere: ${held[*]}} $(date -Is)"
  bash "$W/scripts/queue_tier2_mi250.sh"
  rc=$?
  echo "== attempt $att pool exited rc $rc $(date -Is)"; sleep 20
done

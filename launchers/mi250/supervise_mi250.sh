#!/bin/bash
# Supervisor for the 9 experiment 1 controls on an MI250 node.
# an MI250 node lost all nine at once on 17 December 22:58:39 +0700, when another user's
# lab harness cleared the cards (SIGTERM to every one of our trainings in the same
# second). This loop notices runs that died without a run_summary.json, drops their
# claims and starts them again, so a wipe costs only the time since the last start.
W=${ROOT:?set ROOT to the working folder, see README.md}
CL=$W/runs/exp34/_claims
MAXATT=${MAXATT:-20}
NAMES=()
for s in 8 9 10; do
  for k in seqr strp strr; do NAMES+=("base_${k}_s$s"); done
done
echo "== supervise start $(date -Is) host $(hostname) tag ${JOB_TAG:-none}"
for att in $(seq 1 "$MAXATT"); do
  left=()
  for n in "${NAMES[@]}"; do
    [[ -e $W/runs/exp34/$n/eval/eval_summary.json ]] && continue
    left+=("$n")
    rm -rf "$CL/$n"          # the run is unfinished, so its claim is stale
  done
  if [[ ${#left[@]} -eq 0 ]]; then
    echo "== ALL NINE DONE $(date -Is)"; exit 0
  fi
  echo "== attempt $att of $MAXATT, ${#left[@]} unfinished: ${left[*]} $(date -Is)"
  bash "$W/scripts/queue_mi250.sh"
  echo "== attempt $att pool exited rc $? $(date -Is)"
  sleep 20
done
echo "== supervise gave up after $MAXATT attempts $(date -Is)"

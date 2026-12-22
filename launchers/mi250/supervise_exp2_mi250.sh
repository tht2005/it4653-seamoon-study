# Restart the experiment 2 pool until every run has its eval/eval_summary.json, or MAXATT
# attempts are spent. Same shape as supervise_abl_mi250.sh. A run that stopped leaves its
# claim behind, so the stale claim is dropped before the pool is started again.
W=${ROOT:?set ROOT to the working folder, see README.md}
CL=$W/runs/exp34/_claims
NAMES=(rand_full_s8 rand_full_s9 rand_full_s10)
MAXATT=${MAXATT:-20}

for ((a = 1; a <= MAXATT; a++)); do
  left=()
  for n in "${NAMES[@]}"; do
    [[ -e $W/runs/exp34/$n/eval/eval_summary.json ]] || left+=("$n")
  done
  if [[ ${#left[@]} -eq 0 ]]; then
    echo "== DONE, all ${#NAMES[@]} runs evaluated $(date -Is)"
    exit 0
  fi
  echo "== attempt $a of $MAXATT, ${#left[@]} unfinished: ${left[*]}"
  for n in "${left[@]}"; do rm -rf "$CL/$n"; done
  bash "$W/scripts/queue_exp2_mi250.sh"
  sleep 20
done

echo "== GAVE UP after $MAXATT attempts $(date -Is)"
exit 1

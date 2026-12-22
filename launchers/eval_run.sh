#!/bin/bash
# Evaluate a finished run on the 1,121 test proteins on GPU ${GPU:-7} under a 4 GB limit (eval_run.py).
# Usage: bash scripts/exp34/eval_run.sh <run name>
# The settings of common.sh, with a single-copy guard per run name.
NAME=$1
P=${ROOT:?set ROOT to the working folder, see README.md}
cd "$P" || exit 1
export PIP_CACHE_DIR=$P/cache/pip XDG_CACHE_HOME=$P/cache TMPDIR=$P/tmp
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
PY=$P/venv/bin/python
CODE=$P/code/seamoon
PIDF=$P/logs/eval_$NAME.pid
if [[ -f $PIDF ]] && kill -0 "$(cat "$PIDF")" 2>/dev/null; then
  echo "eval $NAME is already running as PID $(cat "$PIDF")"; exit 1
fi
echo $$ > "$PIDF"
trap 'rm -f "$PIDF"' EXIT
O=$P/runs/exp34/$NAME
[[ -e $O/run_summary.json ]] || { echo "$NAME has not finished"; exit 1; }
echo "== eval $NAME start $(date -Is) tag ${JOB_TAG:-none} gpu ${GPU:-7}"
# GPU (13 December): the queue sets it from the grant windows (queue_tier1c.sh); 7 when unset.
export CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=${GPU:-7}
$PY -I $P/scripts/exp34/eval_run.py "$CODE" "$O" "$P/data/precomputed_emb" "$P/lists/test_list.txt" \
  "$P/results/compare_5ref.csv" 4 > $O/eval.log 2>&1
echo "eval $NAME rc $? $(date -Is) $(grep 'EVAL RESULT' $O/eval.log | cut -c1-400)"

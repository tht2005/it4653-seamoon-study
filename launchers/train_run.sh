#!/bin/bash
# One 500-epoch training run of experiment 1 or 3 (exp34/PLAN.md) on GPU ${GPU:-7} under a 4 GB limit,
# through run_train_ext.py with SeaMoon's released ProstT5 settings (scripts/cfg/train_timing.json
# with nb_epochs 500; the paper trained 500).
# Usage: bash scripts/exp34/train_run.sh <run name> <seed> <coeff_elastic> <train list> [ablation]
#   e.g. train_run.sh base_full_s8 8 0 lists/train_list_5ref.txt
#   ablation (experiment 3, optional, 11 December): noperm, nosign or norefl turns off one of the
#   loss's allow_permutations, allow_sign_flip, allow_reflections; none (default) keeps all three.
# Writes runs/exp34/<run name>/ (cfg.json, train.log, weights/, logs/, run_summary.json).
# elastic_monitor is on for every run, so each records the validation stiffness of its predictions.
NAME=$1 SEED=$2 COEFF=$3 LIST=$4 ABL=${5:-none}
# The settings of common.sh, with a single-copy guard per run name (common.sh keys it on the
# script name, which would refuse a second seed).
P=${ROOT:?set ROOT to the working folder, see README.md}
cd "$P" || exit 1
export PIP_CACHE_DIR=$P/cache/pip XDG_CACHE_HOME=$P/cache TMPDIR=$P/tmp
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
PY=$P/venv/bin/python
CODE=$P/code/seamoon
PIDF=$P/logs/train_$NAME.pid
if [[ -f $PIDF ]] && kill -0 "$(cat "$PIDF")" 2>/dev/null; then
  echo "$NAME is already running as PID $(cat "$PIDF")"; exit 1
fi
echo $$ > "$PIDF"
trap 'rm -f "$PIDF"' EXIT
echo "== train $NAME seed $SEED coeff $COEFF list $LIST ablation $ABL start $(date -Is) tag ${JOB_TAG:-none} gpu ${GPU:-7}"
# GPU (13 December): the queue sets it from the grant windows (queue_tier1c.sh); 7 when unset.
export CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=${GPU:-7}
O=$P/runs/exp34/$NAME
[[ -e $O/run_summary.json ]] && { echo "$NAME already finished"; exit 1; }
mkdir -p $O
$PY -I - "$P/scripts/cfg/train_timing.json" "$O" "$SEED" "$COEFF" "$P/$LIST" "$ABL" <<'PY' || exit 1
import json, sys
base, out, seed, coeff, lst, abl = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), sys.argv[5], sys.argv[6]
c = json.load(open(base))
c["Data"]["log_dir"] = f"{out}/logs"
c["Data"]["training_split_path"] = lst
c["Training_Configuration"]["nb_epochs"] = 500
c["Misc"]["seed"] = seed
c["Loss"].update(coeff_elastic=coeff, elastic_monitor=True, elastic_cutoff=10.0)
switch = {"none": None, "noperm": "allow_permutations", "nosign": "allow_sign_flip", "norefl": "allow_reflections"}
if abl not in switch:
    sys.exit(f"unknown ablation {abl}")
if switch[abl]:
    assert c["Loss"][switch[abl]] is True
    c["Loss"][switch[abl]] = False
json.dump(c, open(f"{out}/cfg.json", "w"), indent=1)
PY
cd $O || exit 1
$PY -I $P/scripts/exp34/run_train_ext.py "$CODE" $O/cfg.json 4 > $O/train.log 2>&1
echo "$NAME rc $? $(date -Is) $(grep 'TRAIN RESULT' $O/train.log | cut -c1-400)"

# One control run on a named GCD. Usage: bash run_one_mi250.sh <name> <seed> <list> <gcd>
# The name must already be claimed in runs/exp34/_claims/ so the worker pool skips it.
W=${ROOT:?set ROOT to the working folder, see README.md}
cd "$W" || exit 1
export PIP_CACHE_DIR=$W/cache/pip XDG_CACHE_HOME=$W/cache TMPDIR=$W/tmp
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 MIOPEN_ENABLE_LOGGING=0
PY=$W/venv/bin/python
CODE=$W/code/seamoon
n=$1; s=$2; l=$3; g=$4; O=$W/runs/exp34/$n
mkdir -p "$O"
$PY -I - "$W/scripts/cfg/train_timing.json" "$O" "$s" "$W/$l" "$W" <<'PY' || exit 1
import json, sys
base, out, seed, lst, root = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4], sys.argv[5]
c = json.load(open(base)); old = "$ROOT"
def fix(o):
    if isinstance(o, dict): return {k: fix(v) for k, v in o.items()}
    if isinstance(o, list): return [fix(v) for v in o]
    if isinstance(o, str) and o.startswith(old): return o.replace(old, root, 1)
    return o
c = fix(c)
c["Data"]["log_dir"] = f"{out}/logs"
c["Data"]["training_split_path"] = lst
c["Training_Configuration"]["nb_epochs"] = 500
c["Misc"]["seed"] = seed
c["Loss"].update(coeff_elastic=0.0, elastic_monitor=True, elastic_cutoff=10.0)
json.dump(c, open(f"{out}/cfg.json", "w"), indent=1)
PY
echo "== train $n seed $s list $l start $(date -Is) gcd $g tag ${JOB_TAG:-none}"
( cd "$O" && HIP_VISIBLE_DEVICES=$g CUDA_VISIBLE_DEVICES=$g \
    $PY -I "$W/scripts/exp34/run_train_ext.py" "$CODE" "$O/cfg.json" 4 > "$O/train.log" 2>&1 )
echo "$n train rc $? $(date -Is) $(grep -a 'TRAIN RESULT' "$O/train.log" | cut -c1-300)"
[[ -e $O/run_summary.json ]] || { echo "$n did not finish, no evaluation"; exit 1; }
HIP_VISIBLE_DEVICES=$g CUDA_VISIBLE_DEVICES=$g \
  $PY -I "$W/scripts/exp34/eval_run.py" "$CODE" "$O" "$W/data/precomputed_emb" \
     "$W/lists/test_list.txt" "$W/results/compare_5ref.csv" 4 > "$O/eval.log" 2>&1
echo "$n eval rc $? $(date -Is) gcd $g $(grep -a 'EVAL RESULT' "$O/eval.log" | cut -c1-300)"

# The 2 experiment 3 seed-10 ablations on an MI250 node, one worker per GCD.
# Same shape as queue_mi250.sh (the nine experiment 1 controls, 17 December), with one
# addition: the ablation switch of an H100 node's scripts/exp34/train_run.sh, which turns off
# one of the loss's allow_permutations / allow_sign_flip / allow_reflections.
# MIOpen's database must sit on local disk: $HOME and the workspace are on the ceph mount,
# whose locking MIOpen cannot use ("Db lock has failed to lock", an MI250 node, 17 December).
W=${ROOT:?set ROOT to the working folder, see README.md}
cd "$W" || exit 1
export PIP_CACHE_DIR=$W/cache/pip XDG_CACHE_HOME=$W/cache TMPDIR=$W/tmp
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 MIOPEN_ENABLE_LOGGING=0
PY=$W/venv/bin/python
CODE=$W/code/seamoon
CL=$W/runs/exp34/_claims; mkdir -p "$CL" "$W/logs"

# name seed list ablation
# nosign_seqp_s10 finished on an H100 node on 19 December (285 successes), so only norefl is left.
JOBS=("norefl_seqp_s10 10 lists/train_5ref_seqpruned.txt norefl")

claim() { mkdir "$CL/$1" 2>/dev/null; }

miopen_db() {  # name -> a private MIOpen db on local disk, one per run
  local d=/tmp/miopen_${USER}/$1
  mkdir -p "$d"; echo "$d"
}

train_one() {  # name seed list ablation gcd
  local n=$1 s=$2 l=$3 a=$4 g=$5 O=$W/runs/exp34/$1
  mkdir -p "$O"
  [[ -e $O/run_summary.json ]] && { echo "$n already trained, evaluation only"; return 0; }
  $PY -I - "$W/scripts/cfg/train_timing.json" "$O" "$s" "$W/$l" "$W" "$a" <<'PY' || return 1
import json, sys
base, out, seed, lst, root, abl = sys.argv[1:7]
seed = int(seed)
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
# the switch of an H100 node's train_run.sh, copied exactly so the two machines build one config
switch = {"none": None, "noperm": "allow_permutations", "nosign": "allow_sign_flip",
          "norefl": "allow_reflections"}
if abl not in switch:
    sys.exit(f"unknown ablation {abl}")
if switch[abl]:
    assert c["Loss"][switch[abl]] is True
    c["Loss"][switch[abl]] = False
json.dump(c, open(f"{out}/cfg.json", "w"), indent=1)
PY
  local MDB; MDB=$(miopen_db "$n")
  echo "== train $n seed $s list $l ablation $a start $(date -Is) gcd $g miopen $MDB tag ${JOB_TAG:-none}"
  ( cd "$O" && HIP_VISIBLE_DEVICES=$g CUDA_VISIBLE_DEVICES=$g \
      MIOPEN_USER_DB_PATH=$MDB MIOPEN_CUSTOM_CACHE_DIR=$MDB \
      $PY -I "$W/scripts/exp34/run_train_ext.py" "$CODE" "$O/cfg.json" 4 > "$O/train.log" 2>&1 )
  echo "$n train rc $? $(date -Is) $(grep -a 'TRAIN RESULT' "$O/train.log" | cut -c1-300)"
}

eval_one() {  # name gcd
  local n=$1 g=$2 O=$W/runs/exp34/$1
  [[ -e $O/run_summary.json ]] || { echo "$n did not finish, no evaluation"; return 1; }
  local MDB; MDB=$(miopen_db "$n")
  HIP_VISIBLE_DEVICES=$g CUDA_VISIBLE_DEVICES=$g \
  MIOPEN_USER_DB_PATH=$MDB MIOPEN_CUSTOM_CACHE_DIR=$MDB \
    $PY -I "$W/scripts/exp34/eval_run.py" "$CODE" "$O" "$W/data/precomputed_emb" \
       "$W/lists/test_list.txt" "$W/results/compare_5ref.csv" 4 > "$O/eval.log" 2>&1
  echo "$n eval rc $? $(date -Is) gcd $g $(grep -a 'EVAL RESULT' "$O/eval.log" | cut -c1-300)"
}

worker() {
  local g=$1
  for j in "${JOBS[@]}"; do
    read -r n s l a <<<"$j"
    [[ -e $W/runs/exp34/$n/eval/eval_summary.json ]] && continue
    claim "$n" || continue
    train_one "$n" "$s" "$l" "$a" "$g" && eval_one "$n" "$g"
  done
  echo "worker gcd $g has nothing left $(date -Is)"
}

echo "== queue_abl_mi250 start $(date -Is) host $(hostname) tag ${JOB_TAG:-none}"
# GCDs 0 to 3 hold another users vLLM workers (20 December); GCDs 4 to 7 are free.
for g in 4; do worker "$g" & sleep 2; done
wait
echo "== queue_abl_mi250 done $(date -Is)"

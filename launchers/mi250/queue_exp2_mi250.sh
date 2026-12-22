# Experiment 2, the random-input control: 3 runs (seeds 8, 9, 10) on an MI250 node, one
# worker per GCD. Same shape as queue_abl_mi250.sh (the seed-10 ablations), with the loss
# switches left alone and one key added instead: Data.random_emb, which replaces every
# protein's embedding with a fixed random matrix matched to the real per-channel moments
# (scripts/exp34/exp2_random_emb.py; tests in test_exp2_random_emb.py, 16 of 16 pass).
# The arm this is compared against is base_full (450/444/432 at the same seeds), so these
# runs use the FULL training list, not the pruned one.
# MIOpen's database must sit on local disk: $HOME and the workspace are on the ceph mount,
# whose locking MIOpen cannot use ("Db lock has failed to lock", an MI250 node, 17 December).
W=${ROOT:?set ROOT to the working folder, see README.md}
cd "$W" || exit 1
export PIP_CACHE_DIR=$W/cache/pip XDG_CACHE_HOME=$W/cache TMPDIR=$W/tmp
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 MIOPEN_ENABLE_LOGGING=0
PY=$W/venv/bin/python
CODE=$W/code/seamoon
STATS=$W/data/emb_channel_stats.pt
# The random matrices are precomputed per seed (10.2 GB each): reading one costs 0.48 ms a
# sample against 2.45 ms to draw it. Built by scripts/exp34/exp2_precompute_rand.py; the
# config builder below refuses to start if a seed's folder is missing.
CL=$W/runs/exp34/_claims; mkdir -p "$CL" "$W/logs"

# name seed list
JOBS=("rand_full_s8  8  lists/train_list_5ref.txt"
      "rand_full_s9  9  lists/train_list_5ref.txt"
      "rand_full_s10 10 lists/train_list_5ref.txt")

claim() { mkdir "$CL/$1" 2>/dev/null; }

miopen_db() {  # name -> a private MIOpen db on local disk, one per run
  local d=/tmp/miopen_${USER}/$1
  mkdir -p "$d"; echo "$d"
}

train_one() {  # name seed list gcd
  local n=$1 s=$2 l=$3 g=$4 O=$W/runs/exp34/$1
  mkdir -p "$O"
  [[ -e $O/run_summary.json ]] && { echo "$n already trained, evaluation only"; return 0; }
  $PY -I - "$W/scripts/cfg/train_timing.json" "$O" "$s" "$W/$l" "$W" "$STATS" "$W/data/rand_emb_s$s" <<'PY' || return 1
import json, os, sys
base, out, seed, lst, root, stats, cache = sys.argv[1:8]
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
# Experiment 2's only change. Every loss switch stays as released.
assert c["Loss"]["allow_permutations"] is True
assert c["Loss"]["allow_sign_flip"] is True
assert c["Loss"]["allow_reflections"] is True
assert "random_emb" not in c["Data"]
c["Data"]["random_emb"] = True
c["Data"]["random_emb_stats"] = stats
if not os.path.isdir(cache):
    sys.exit(f"{cache} is missing; run scripts/exp34/exp2_precompute_rand.py first")
c["Data"]["random_emb_cache"] = cache
json.dump(c, open(f"{out}/cfg.json", "w"), indent=1)
PY
  local MDB; MDB=$(miopen_db "$n")
  echo "== train $n seed $s list $l RANDOM INPUT start $(date -Is) gcd $g miopen $MDB tag ${JOB_TAG:-none}"
  ( cd "$O" && HIP_VISIBLE_DEVICES=$g CUDA_VISIBLE_DEVICES=$g \
      MIOPEN_USER_DB_PATH=$MDB MIOPEN_CUSTOM_CACHE_DIR=$MDB \
      $PY -I "$W/scripts/exp34/run_train_ext.py" "$CODE" "$O/cfg.json" 4 > "$O/train.log" 2>&1 )
  local rc=$?
  echo "$n rc $rc $(date -Is)"
  return $rc
}

eval_one() {  # name gcd
  local n=$1 g=$2 O=$W/runs/exp34/$1
  [[ -e $O/eval/eval_summary.json ]] && { echo "$n already evaluated"; return 0; }
  local MDB; MDB=$(miopen_db "$n")
  ( cd "$O" && HIP_VISIBLE_DEVICES=$g CUDA_VISIBLE_DEVICES=$g \
      MIOPEN_USER_DB_PATH=$MDB MIOPEN_CUSTOM_CACHE_DIR=$MDB \
      $PY -I "$W/scripts/exp34/eval_run.py" "$CODE" "$O" "$W/data/precomputed_emb" \
        "$W/lists/test_list.txt" "$W/results/compare_5ref.csv" 4 > "$O/eval.log" 2>&1 )
  local rc=$?
  echo "eval $n rc $rc $(date -Is)"
  [[ $rc -eq 0 ]] && /usr/bin/grep -o 'EVAL RESULT.*' "$O/eval.log" | tail -n 1
  return $rc
}

worker() {  # gcd
  local g=$1 j n s l
  for j in "${JOBS[@]}"; do
    read -r n s l <<<"$j"
    claim "$n" || continue
    echo "worker $$ claims $n on gcd $g"
    train_one "$n" "$s" "$l" "$g" && eval_one "$n" "$g"
  done
  echo "worker on gcd $g: NOTHING UNCLAIMED LEFT"
}

echo "== experiment 2 queue start $(date -Is) host $(hostname) tag ${JOB_TAG:-none}"
# GCDs 0 to 3 hold another user's vLLM workers (20 December); HIP 4 to 7 are the free ones.
for g in 4 5 6; do worker "$g" & sleep 2; done
wait
echo "== experiment 2 queue end $(date -Is)"

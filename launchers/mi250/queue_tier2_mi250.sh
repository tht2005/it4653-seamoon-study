# The 15 second-tier runs of exp34/PLAN.md on an MI250 node, as one pool of workers, one per GCD.
#
#   experiment 3 tier 2 (9 runs, SeaMoon's own training on the FULL list, one loss switch off
#     each): noperm_full, nosign_full, norefl_full x seeds 8, 9, 10. The paper's own ablations
#     are on the full list, so these are the like-for-like comparison with its "6 to 15%", and
#     beside the pruned-list nine they give the interaction score_exp3.py prints.
#   experiment 4 tier 2 (6 runs, the mode model): plain_full (gate off, projection on: how much
#     of experiment 4's result is the gate) and gated_rand_full (the main gated model on
#     experiment 2's random matrices: what the embedding is worth inside the restricted model)
#     x seeds 8, 9, 10.
#
# Shape: queue_abl_mi250.sh (the seed-10 ablation) plus queue_exp2_mi250.sh's random-input key,
# plus the mode-model branch of an H100 node's queue_tier1d.sh. Atomic claims in runs/exp34/_claims,
# one private MIOpen database per run on local disk ($HOME and the workspace are on the ceph
# mount, whose locking MIOpen cannot use: "Db lock has failed to lock", an MI250 node, 17 December),
# train then evaluate, a finished run skipped and an unevaluated one evaluated, so the pool can
# be restarted by its supervisor.
#
# ORDER: longest job first. Measured on 18 and 20 December: a full-list SeaMoon epoch is about
# 34 s, with `norefl` about 86 s (turning reflections off costs 2.5x), a mode-model epoch about
# 27 s and the random-input path about 35 s. So norefl is the critical path at roughly 12 h for
# 500 epochs and everything else fits around it; with 8 workers the whole set is about 12 h,
# against about 16 h if the two experiments ran one batch after the other.
W=${ROOT:?set ROOT to the working folder, see README.md}
export PIP_CACHE_DIR=$W/cache/pip XDG_CACHE_HOME=$W/cache TMPDIR=$W/tmp
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 MIOPEN_ENABLE_LOGGING=0
PY=$W/venv/bin/python
CODE=$W/code/seamoon
STATS=$W/data/emb_channel_stats.pt
FULL=lists/train_list_5ref.txt
CL=$W/runs/exp34/_claims
GCDS=${GCDS:-"0 1 2 3 4 5 6 7"}
# Three knobs, so that a smoke test runs THIS code and not a copy of it (a copy of the ablation
# queue had a `local a=$1` bug on 18 December that sent two runs to one folder). The production
# launch leaves all three unset: 500 epochs, the real names, every job.
EP=${EPOCHS:-500}          # epochs per run
SUF=${SUF:-}               # name suffix, e.g. _smoke, which also moves the run folder and claim
ONLY=${ONLY:-}             # extended-regex filter on the run name

# name kind seed list arg
JOBS=()
for s in 8 9 10; do JOBS+=("norefl_full_s$s$SUF seamoon $s $FULL norefl"); done
for s in 8 9 10; do JOBS+=("nosign_full_s$s$SUF seamoon $s $FULL nosign"); done
for s in 8 9 10; do JOBS+=("noperm_full_s$s$SUF seamoon $s $FULL noperm"); done
for s in 8 9 10; do JOBS+=("gated_rand_full_s$s$SUF modes $s $FULL gated_rand"); done
for s in 8 9 10; do JOBS+=("plain_full_s$s$SUF modes $s $FULL plain"); done
if [[ -n $ONLY ]]; then
  KEEP=(); for j in "${JOBS[@]}"; do [[ ${j%% *} =~ $ONLY ]] && KEEP+=("$j"); done
  JOBS=("${KEEP[@]}")
fi

. "${CLAIM_LIB:-$W/scripts/claim_lib.sh}"   # claim_take, claim_heartbeat, claim_live

miopen_db() {  # name -> a private MIOpen db on local disk, one per run
  local d=/tmp/miopen_${USER}/$1
  mkdir -p "$d"; echo "$d"
}

clean_restart() {  # out_dir name -> clear what a killed attempt left behind
  # Called only when there is no run_summary.json, so any weights/ here are from an attempt that
  # was killed. SeaMoon names its weights folder weights/<config>_<start timestamp> and makes a
  # NEW one every time it starts, so a restart would leave two and eval_run.py's
  # `assert len(w) == 1` would fire on every attempt until MAXATT ran out. Nothing in there is
  # reusable: there is no resume code, so the attempt starts from epoch 0 either way.
  local O=$1 n=$2
  [[ -d $O/weights || -d $O/logs ]] || return 0
  echo "$n restart: clearing a killed attempt's weights/ and logs/ $(date -Is)"
  rm -rf "$O/weights" "$O/logs"
}

done_p() {  # name kind
  if [[ $2 == seamoon ]]; then [[ -e $W/runs/exp34/$1/eval/eval_summary.json ]]
  else [[ -e $W/runs/exp34/$1/test_eval.csv ]]; fi
}

cfg_seamoon() {  # out seed list ablation
  $PY -I - "$W/scripts/cfg/train_timing.json" "$1" "$2" "$W/$3" "$W" "$4" "$EP" <<'PY'
import json, sys
base, out, seed, lst, root, abl, epochs = sys.argv[1:8]
c = json.load(open(base)); old = "$ROOT"
def fix(o):
    if isinstance(o, dict): return {k: fix(v) for k, v in o.items()}
    if isinstance(o, list): return [fix(v) for v in o]
    if isinstance(o, str) and o.startswith(old): return o.replace(old, root, 1)
    return o
c = fix(c)
c["Data"]["log_dir"] = f"{out}/logs"
c["Data"]["training_split_path"] = lst
c["Training_Configuration"]["nb_epochs"] = int(epochs)
c["Misc"]["seed"] = int(seed)
c["Loss"].update(coeff_elastic=0.0, elastic_monitor=True, elastic_cutoff=10.0)
# the switch of an H100 node's train_run.sh, copied exactly so the two machines build one config
switch = {"noperm": "allow_permutations", "nosign": "allow_sign_flip",
          "norefl": "allow_reflections"}
if abl not in switch:
    sys.exit(f"unknown ablation {abl}")
assert c["Loss"][switch[abl]] is True
c["Loss"][switch[abl]] = False
assert "random_emb" not in c["Data"]      # these nine are the released input path
json.dump(c, open(f"{out}/cfg.json", "w"), indent=1)
PY
}

cfg_modes() {  # out seed list arg(plain|gated_rand)
  local out=$1 s=$2 l=$3 a=$4 gate project extra=""
  case $a in
    plain)      gate=false; project=true ;;
    gated_rand) gate=true;  project=true
                [[ -d $W/data/rand_emb_s$s ]] || { echo "missing $W/data/rand_emb_s$s"; return 1; }
                extra=",
 \"random_emb\": true, \"random_emb_stats\": \"$STATS\",
 \"random_emb_cache\": \"$W/data/rand_emb_s$s\"" ;;
    *) echo "unknown mode arm $a"; return 1 ;;
  esac
  cat > "$out/cfg.json" <<JSON
{"data": "$W/data/precomputed_emb", "modes": "$W/data/modes_rc10",
 "train_list": "$W/$l", "val_list": "$W/lists/val_list.txt",
 "out_dir": "$out", "epochs": $EP, "seed": $s, "cap_GB": 4,
 "gate": $gate, "project": $project$extra}
JSON
}

train_one() {  # name kind seed list arg gcd
  local n=$1 k=$2 s=$3 l=$4 a=$5 g=$6 O=$W/runs/exp34/$1
  mkdir -p "$O"
  if [[ $k == seamoon ]]; then
    [[ -e $O/run_summary.json ]] && { echo "$n already trained, evaluation only"; return 0; }
    clean_restart "$O" "$n"
    cfg_seamoon "$O" "$s" "$l" "$a" || return 1
  else
    [[ -e $O/summary.json ]] && { echo "$n already trained, evaluation only"; return 0; }
    cfg_modes "$O" "$s" "$l" "$a" || return 1
  fi
  local MDB; MDB=$(miopen_db "$n")
  echo "== train $n kind $k seed $s arm $a start $(date -Is) gcd $g miopen $MDB tag ${JOB_TAG:-none}"
  if [[ $k == seamoon ]]; then
    ( cd "$O" && HIP_VISIBLE_DEVICES=$g CUDA_VISIBLE_DEVICES=$g \
        MIOPEN_USER_DB_PATH=$MDB MIOPEN_CUSTOM_CACHE_DIR=$MDB \
        $PY -I "$W/scripts/exp34/run_train_ext.py" "$CODE" "$O/cfg.json" 4 > "$O/train.log" 2>&1 )
    local rc=$?
    echo "$n train rc $rc $(date -Is) $(/usr/bin/grep -a 'TRAIN RESULT' "$O/train.log" | cut -c1-300)"
  else
    ( cd "$O" && HIP_VISIBLE_DEVICES=$g CUDA_VISIBLE_DEVICES=$g \
        MIOPEN_USER_DB_PATH=$MDB MIOPEN_CUSTOM_CACHE_DIR=$MDB \
        $PY -I "$W/scripts/exp34/train_modes.py" train "$CODE" "$O/cfg.json" > "$O/train.log" 2>&1 )
    local rc=$?
    echo "$n train rc $rc $(date -Is) $(/usr/bin/grep -a 'TRAIN MODES' "$O/train.log" | cut -c1-300)"
  fi
  return $rc
}

eval_one() {  # name kind gcd
  local n=$1 k=$2 g=$3 O=$W/runs/exp34/$1
  local MDB; MDB=$(miopen_db "$n")
  if [[ $k == seamoon ]]; then
    [[ -e $O/run_summary.json ]] || { echo "$n did not finish, no evaluation"; return 1; }
    [[ -e $O/eval/eval_summary.json ]] && { echo "$n already evaluated"; return 0; }
    HIP_VISIBLE_DEVICES=$g CUDA_VISIBLE_DEVICES=$g \
    MIOPEN_USER_DB_PATH=$MDB MIOPEN_CUSTOM_CACHE_DIR=$MDB \
      $PY -I "$W/scripts/exp34/eval_run.py" "$CODE" "$O" "$W/data/precomputed_emb" \
         "$W/lists/test_list.txt" "$W/results/compare_5ref.csv" 4 > "$O/eval.log" 2>&1
    echo "$n eval rc $? $(date -Is) gcd $g $(/usr/bin/grep -a 'EVAL RESULT' "$O/eval.log" | cut -c1-300)"
  else
    [[ -e $O/summary.json ]] || { echo "$n did not finish, no evaluation"; return 1; }
    [[ -e $O/test_eval.csv ]] && { echo "$n already evaluated"; return 0; }
    HIP_VISIBLE_DEVICES=$g CUDA_VISIBLE_DEVICES=$g \
    MIOPEN_USER_DB_PATH=$MDB MIOPEN_CUSTOM_CACHE_DIR=$MDB \
      $PY -I "$W/scripts/exp34/train_modes.py" eval "$CODE" "$O/cfg.json" "$O/best.pt" \
         "$W/lists/test_list.txt" "$O/test_eval.csv" > "$O/test_eval.log" 2>&1
    echo "$n eval rc $? $(date -Is) gcd $g $(/usr/bin/grep -a 'EVAL MODES' "$O/test_eval.log")"
  fi
}

worker() {  # gcd
  local g=$1 j n k s l a hb
  for j in "${JOBS[@]}"; do
    read -r n k s l a <<<"$j"
    done_p "$n" "$k" && continue
    claim_take "$CL" "$n" || continue
    # The heartbeat is what lets a supervisor on ANOTHER node tell this live claim from a stale
    # one. It dies with this worker's process group, so a kill needs no cleanup.
    hb=$(claim_heartbeat "$CL" "$n")
    echo "worker $$ claims $n on gcd $g $(date -Is) heartbeat pid $hb"
    train_one "$n" "$k" "$s" "$l" "$a" "$g" && eval_one "$n" "$k" "$g"
    kill "$hb" 2>/dev/null; wait "$hb" 2>/dev/null
  done
  echo "worker gcd $g has nothing left $(date -Is)"
}

# A test sources this file to call the functions above against temporary directories, so that it
# checks THIS code and not a copy of it (a copy of the ablation queue had a `local a=$1` bug on
# 18 December that sent two runs to one folder). Nothing below here runs then.
[[ ${QUEUE_LIB_ONLY:-0} == 1 ]] && return 0

# Everything below touches the workspace, so it is here and not at the top of the file.
cd "$W" || exit 1
mkdir -p "$CL" "$W/logs" || exit 1

echo "== queue_tier2_mi250 start $(date -Is) host $(hostname) tag ${JOB_TAG:-none}"
echo "== ${#JOBS[@]} runs, $EP epochs each, workers on GCDs: $GCDS${SUF:+, name suffix $SUF}${ONLY:+, filter $ONLY}"
for g in $GCDS; do worker "$g" & sleep 2; done
wait
echo "== queue_tier2_mi250 done $(date -Is)"

# 3-epoch smoke of the two experiment 3 ablations on two MI250 GCDs, under scratch run names.
W=${ROOT:?set ROOT to the working folder, see README.md}
cd "$W" || exit 1
export PIP_CACHE_DIR=$W/cache/pip XDG_CACHE_HOME=$W/cache TMPDIR=$W/tmp
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 MIOPEN_ENABLE_LOGGING=0
PY=$W/venv/bin/python
CODE=$W/code/seamoon
EP=${EP:-3}

one() {  # ablation gcd
  local a=$1 g=$2
  local n=smoke_${a}_s10
  local O=$W/runs/smoke/$n
  rm -rf "$O"; mkdir -p "$O"
  $PY -I - "$W/scripts/cfg/train_timing.json" "$O" 10 "$W/lists/train_5ref_seqpruned.txt" "$W" "$a" "$EP" <<'PY' || return 1
import json, sys
base, out, seed, lst, root, abl, ep = sys.argv[1:8]
c = json.load(open(base)); old = "$ROOT"
def fix(o):
    if isinstance(o, dict): return {k: fix(v) for k, v in o.items()}
    if isinstance(o, list): return [fix(v) for v in o]
    if isinstance(o, str) and o.startswith(old): return o.replace(old, root, 1)
    return o
c = fix(c)
c["Data"]["log_dir"] = f"{out}/logs"
c["Data"]["training_split_path"] = lst
c["Training_Configuration"]["nb_epochs"] = int(ep)
c["Misc"]["seed"] = int(seed)
c["Loss"].update(coeff_elastic=0.0, elastic_monitor=True, elastic_cutoff=10.0)
switch = {"none": None, "noperm": "allow_permutations", "nosign": "allow_sign_flip",
          "norefl": "allow_reflections"}
if abl not in switch: sys.exit(f"unknown ablation {abl}")
if switch[abl]:
    assert c["Loss"][switch[abl]] is True
    c["Loss"][switch[abl]] = False
json.dump(c, open(f"{out}/cfg.json", "w"), indent=1)
PY
  local MDB=/tmp/miopen_${USER}/$n; mkdir -p "$MDB"
  echo "== smoke $a gcd $g epochs $EP start $(date -Is)"
  ( cd "$O" && HIP_VISIBLE_DEVICES=$g CUDA_VISIBLE_DEVICES=$g \
      MIOPEN_USER_DB_PATH=$MDB MIOPEN_CUSTOM_CACHE_DIR=$MDB \
      $PY -I "$W/scripts/exp34/run_train_ext.py" "$CODE" "$O/cfg.json" 4 > "$O/train.log" 2>&1 )
  echo "$a rc $? $(date -Is) $(grep -a 'TRAIN RESULT' "$O/train.log" | cut -c1-400)"
}

one nosign 0 & one norefl 1 & wait
echo "== smoke done $(date -Is)"

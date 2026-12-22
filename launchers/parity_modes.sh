# Numerical parity of the MODE MODEL (experiment 4) between an MI250 node and the H100 node.
# The 17 December check covered SeaMoon's own training and evaluation only; no mode model had
# ever run on ROCm. Thresholds, fixed before this run (same as 17 December): test success count
# within 1 of 1,121, max per-protein |delta| <= 1e-3, mean |delta| <= 1e-5, training losses
# within 2% over 5 epochs.
W=${ROOT:?set ROOT to the working folder, see README.md}
cd "$W" || exit 1
export PIP_CACHE_DIR=$W/cache/pip XDG_CACHE_HOME=$W/cache TMPDIR=$W/tmp
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 MIOPEN_ENABLE_LOGGING=0
PY=$W/venv/bin/python
CODE=$W/code/seamoon
G=${G:-0}
MDB=/tmp/miopen_${USER}/parity_modes; mkdir -p "$MDB"
P=$W/runs/parity_modes
rm -rf "$P"; mkdir -p "$P/eval_s8" "$P/train5"
cp "$W/weights_parity/gated_full_s8_best.pt" "$P/eval_s8/best.pt" || exit 1
echo "== parity_modes start $(date -Is) host $(hostname) gcd $G tag ${JOB_TAG:-none}"

mkcfg() {  # out epochs
cat > "$1/cfg.json" <<JSON
{"data": "$W/data/precomputed_emb", "modes": "$W/data/modes_rc10",
 "train_list": "$W/lists/train_list_5ref.txt", "val_list": "$W/lists/val_list.txt",
 "out_dir": "$1", "epochs": $2, "seed": 8, "cap_GB": 4, "gate": true, "project": true}
JSON
}

mkcfg "$P/eval_s8" 500
echo "---- evaluation of the stored H100 weights on this card"
t0=$(date +%s)
HIP_VISIBLE_DEVICES=$G CUDA_VISIBLE_DEVICES=$G MIOPEN_USER_DB_PATH=$MDB MIOPEN_CUSTOM_CACHE_DIR=$MDB \
  $PY -I "$W/scripts/exp34/train_modes.py" eval "$CODE" "$P/eval_s8/cfg.json" "$P/eval_s8/best.pt" \
  "$W/lists/test_list.txt" "$P/eval_s8/test_eval.csv" > "$P/eval_s8/test_eval.log" 2>&1
echo "eval rc $? in $(( $(date +%s) - t0 )) s: $(/usr/bin/grep -a 'EVAL MODES' "$P/eval_s8/test_eval.log")"

mkcfg "$P/train5" 5
echo "---- 5 epochs of training, seed 8, full list, same config as gated_full_s8"
t0=$(date +%s)
HIP_VISIBLE_DEVICES=$G CUDA_VISIBLE_DEVICES=$G MIOPEN_USER_DB_PATH=$MDB MIOPEN_CUSTOM_CACHE_DIR=$MDB \
  $PY -I "$W/scripts/exp34/train_modes.py" train "$CODE" "$P/train5/cfg.json" > "$P/train5/train.log" 2>&1
echo "train rc $? in $(( $(date +%s) - t0 )) s: $(/usr/bin/grep -a 'TRAIN MODES' "$P/train5/train.log" | cut -c1-240)"
echo "---- per-epoch log"
cat "$P/train5/log.jsonl"
echo "== parity_modes end $(date -Is)"

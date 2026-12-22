# Re-evaluate the stored gated_full_s8 weights on the H100 twice: with cuDNN's TF32 path as it
# was used for every result so far, and with NVIDIA_TF32_OVERRIDE=0 (exact fp32). The MI250
# mode-model eval agrees with the stored H100 numbers to mean |delta| 2.1e-5, which is the
# signature the 17 December check already traced to TF32; this says whether the same holds for
# the mode model.
P=${ROOT:?set ROOT to the working folder, see README.md}
cd "$P" || exit 1
export PIP_CACHE_DIR=$P/cache/pip XDG_CACHE_HOME=$P/cache TMPDIR=$P/tmp
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 CUDA_DEVICE_ORDER=PCI_BUS_ID
G=${G:-4}
O=$P/tmp/parity_modes_tf32
rm -rf "$O"; mkdir -p "$O"
R=$P/runs/exp34/gated_full_s8
echo "== tf32 modes eval start $(date -Is) host $(hostname) gpu $G tag ${JOB_TAG:-none}"
for m in on off; do
  if [ "$m" = off ]; then export NVIDIA_TF32_OVERRIDE=0; else unset NVIDIA_TF32_OVERRIDE; fi
  t0=$(date +%s)
  CUDA_VISIBLE_DEVICES=$G $P/venv/bin/python -I "$P/scripts/exp34/train_modes.py" eval \
    "$P/code/seamoon" "$R/cfg.json" "$R/best.pt" "$P/lists/test_list.txt" \
    "$O/test_eval_tf32$m.csv" > "$O/eval_tf32$m.log" 2>&1
  echo "tf32=$m rc $? in $(( $(date +%s) - t0 )) s: $(/usr/bin/grep -a 'EVAL MODES' "$O/eval_tf32$m.log")"
done
echo "== tf32 modes eval end $(date -Is)"
du -sh "$O"

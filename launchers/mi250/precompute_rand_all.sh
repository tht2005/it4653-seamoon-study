W=${ROOT:?set ROOT to the working folder, see README.md}
cd "$W" || exit 1
export PIP_CACHE_DIR=$W/cache/pip XDG_CACHE_HOME=$W/cache TMPDIR=$W/tmp
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
PY=$W/venv/bin/python
L="$W/lists/train_list_5ref.txt $W/lists/val_list.txt $W/lists/test_list.txt"
echo "== precompute start $(date -Is) host $(hostname) tag ${JOB_TAG:-none}"
for s in 8 9 10; do
  ( $PY -I "$W/scripts/exp34/exp2_precompute_rand.py" "$W" "$W/data/emb_channel_stats.pt" \
      "$s" "$W/data/rand_emb_s$s" $L > "$W/logs/precompute_rand_s$s.log" 2>&1
    echo "seed $s rc $? $(date -Is)" ) &
  sleep 2
done
wait
echo "== precompute end $(date -Is)"
for s in 8 9 10; do
  n=$(ls "$W/data/rand_emb_s$s" 2>/dev/null | wc -l)
  sz=$(du -sh "$W/data/rand_emb_s$s" 2>/dev/null | cut -f1)
  echo "seed $s: $n files, $sz"
  tail -n 2 "$W/logs/precompute_rand_s$s.log"
done

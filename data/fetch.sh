#!/bin/bash
# Fetch everything this study reads. Nothing is bundled in the repository.
#
#   ROOT=<a folder with 60 GB free> bash data/fetch.sh [lists|weights|emb|all]
#
# Source: Zenodo record 13833309, "Data for SeaMoon: from protein language models to
# continuous structural heterogeneity", Lombard, V., CC BY 4.0 (see NOTICE).
#
#   lists    the four split lists, a few hundred kB
#   weights  the released ProstT5 checkpoints (five-reference and one-reference)
#   emb      precomputed_emb.tar.gz, 33.8 GB compressed and about 50 GB unpacked
#
# The embeddings are fetched as 64 byte ranges, 16 at a time, because a single 33.8 GB
# transfer did not survive the network this study ran on; a rerun resumes.
set -e
ROOT=${ROOT:?set ROOT to the working folder, the same one env/setup.sh used}
WHAT=${1:-all}
ZEN=https://zenodo.org/api/records/13833309/files
cd "$ROOT"
mkdir -p lists data downloads/parts weights

get_lists() {
  for l in train_list.txt train_list_5ref.txt val_list.txt test_list.txt; do
    [ -s "lists/$l" ] || curl -sS -L --retry 5 -o "lists/$l" "$ZEN/$l/content"
  done
  wc -l lists/*.txt
}

get_weights() {
  for w in ProstT5_x5.ckpt ProstT5.ckpt; do
    [ -s "weights/$w" ] || curl -sS -L --retry 5 -o "weights/$w" "$ZEN/$w/content" || {
      echo "note: $w is not under that exact name in the record; open"
      echo "      https://doi.org/10.5281/zenodo.13833309 and take the checkpoint files"; }
  done
  ls -la weights/
}

get_emb() {
  local SIZE=33806407508 N=64 PS URL free
  PS=$(( (SIZE + N - 1) / N ))
  URL=$ZEN/precomputed_emb.tar.gz/content
  free=$(df -BG --output=avail "$ROOT" | tail -1 | tr -dc 0-9)
  echo "free at ROOT: ${free} GB"
  [ "$free" -lt 60 ] && { echo "STOP: under 60 GB free"; exit 2; }
  fetch_one() {
    local i=$1 start end want have f code
    start=$(( i * PS )); end=$(( start + PS - 1 )); [ "$end" -ge "$SIZE" ] && end=$(( SIZE - 1 ))
    want=$(( end - start + 1 )); f=downloads/parts/p$(printf %02d "$i")
    for _ in $(seq 1 30); do
      have=$(stat -c %s "$f" 2>/dev/null || echo 0)
      [ "$have" -eq "$want" ] && { echo "piece $i done"; return 0; }
      [ "$have" -gt "$want" ] && { rm -f "$f"; have=0; }
      rm -f "$f.try"
      code=$(curl -sS -L --connect-timeout 30 --speed-limit 20000 --speed-time 120 \
             -w '%{http_code}' -r "$(( start + have ))-$end" -o "$f.try" "$URL" || true)
      [ "$code" = 206 ] && cat "$f.try" >> "$f"
      rm -f "$f.try"
    done
    echo "piece $i FAILED"; return 1
  }
  for i in $(seq 0 $(( N - 1 ))); do
    fetch_one "$i" & while [ "$(jobs -rp | wc -l)" -ge 16 ]; do wait -n; done
  done
  wait
  cat downloads/parts/p?? > downloads/precomputed_emb.tar.gz
  tar -xzf downloads/precomputed_emb.tar.gz -C data/
  echo "unpacked: $(ls data/precomputed_emb | wc -l) files, $(du -sh data/precomputed_emb | cut -f1)"
}

case "$WHAT" in
  lists) get_lists ;;
  weights) get_weights ;;
  emb) get_emb ;;
  all) get_lists; get_weights; get_emb ;;
  *) echo "argument must be lists, weights, emb or all"; exit 2 ;;
esac
echo "FETCH DONE"

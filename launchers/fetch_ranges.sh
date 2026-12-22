#!/bin/bash
# Step 2a. Download precomputed_emb.tar.gz from Zenodo record 13833309 as 64 byte ranges,
# 16 at a time. A piece that already has its full size is skipped and a partial piece is
# continued, so a rerun resumes. Each attempt goes to <piece>.try and is appended only when
# the server answered 206 (a range reply); a cut-off 206 reply is still a valid prefix.
source "$(dirname "$0")/common.sh"
SIZE=33806407508
N=64
PS=$(( (SIZE + N - 1) / N ))
URL=$ZEN/precomputed_emb.tar.gz/content
FREE_GB=$(df -BG --output=avail /data | tail -1 | tr -dc 0-9)
echo "free on /data: ${FREE_GB} GB"
if (( FREE_GB < 60 )); then echo "STOP: under 60 GB free on /data"; exit 2; fi
mkdir -p downloads/parts

fetch_one() {
  local i=$1 start end want have f code
  start=$(( i * PS )); end=$(( start + PS - 1 )); (( end >= SIZE )) && end=$(( SIZE - 1 ))
  want=$(( end - start + 1 )); f=downloads/parts/p$(printf %02d "$i")
  for try in $(seq 1 30); do
    have=$(stat -c %s "$f" 2>/dev/null || echo 0)
    (( have == want )) && { echo "piece $i done ($want bytes)"; return 0; }
    (( have > want )) && { rm -f "$f"; have=0; }
    rm -f "$f.try"
    code=$(curl -sS -L --connect-timeout 30 --speed-limit 20000 --speed-time 120 \
           -r $(( start + have ))-$end -w '%{http_code}' -o "$f.try" "$URL" \
           2>>"logs/fetch_p$i.err")
    if [[ $code == 206 && -s $f.try ]]; then
      cat "$f.try" >> "$f"
    else
      echo "piece $i try $try: HTTP $code, waiting"; sleep $(( 20 + RANDOM % 40 ))
    fi
    rm -f "$f.try"
  done
  echo "piece $i FAILED after 30 tries"; return 1
}
export -f fetch_one; export PS SIZE URL
t0=$(date +%s)
seq 0 $(( N - 1 )) | xargs -P 16 -I{} bash -c 'fetch_one {}'
t1=$(date +%s)
total=0
for f in downloads/parts/p[0-9][0-9]; do total=$(( total + $(stat -c %s "$f") )); done
echo "bytes on disk: $total of $SIZE; wall $(( t1 - t0 )) s"
if (( total == SIZE )); then echo "FETCH COMPLETE"; else echo "FETCH INCOMPLETE"; exit 1; fi

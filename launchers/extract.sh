#!/bin/bash
# Step 2b. Check the archive's md5 against Zenodo's, then one pass that lists every member
# (for the disk figure of a full extraction) and extracts only the ProstT5 files.
# The pieces are deleted only when the md5 matches and every listed id has its file.
source "$(dirname "$0")/common.sh"
set -o pipefail
MD5_ZENODO=d2d23823c7792ed57209a27bd92b1ee4
parts=(downloads/parts/p[0-9][0-9])
echo "pieces: ${#parts[@]}"
t0=$(date +%s)
md5=$(cat "${parts[@]}" | md5sum | cut -d' ' -f1)
echo "md5 $md5 (Zenodo $MD5_ZENODO), $(( $(date +%s) - t0 )) s"
[[ $md5 == "$MD5_ZENODO" ]] || { echo "STOP: md5 mismatch"; exit 1; }

mkdir -p data
rm -f tmp/members.fifo; mkfifo tmp/members.fifo
tar -tvf - < tmp/members.fifo > logs/members.txt &
LPID=$!
t0=$(date +%s)
cat "${parts[@]}" | pigz -dc | tee -p tmp/members.fifo \
  | tar -xf - --no-same-owner --no-same-permissions -C data --wildcards '*_ProstT5_data.pt'
rc=$?
wait $LPID; lrc=$?
rm -f tmp/members.fifo
echo "extract rc $rc, list rc $lrc, $(( $(date +%s) - t0 )) s"
(( rc == 0 && lrc == 0 )) || { echo "STOP: extraction failed"; exit 1; }

# Member types, counts and bytes per embedding model, from the full listing.
awk '{t=substr($1,1,1); types[t]++}
     $1 ~ /^-/ {n=$NF; sub(/.*\//,"",n); m=n; sub(/_data\.pt$/,"",m); sub(/.*_/,"",m);
                cnt[m]++; by[m]+=$3; tot+=$3}
     END {for (t in types) printf "type %s: %d\n", t, types[t];
          for (m in cnt) printf "model %s: %d files, %.2f GB\n", m, cnt[m], by[m]/1e9;
          printf "all files: %.2f GB\n", tot/1e9}' logs/members.txt | tee results/extract_members.txt
ok=1
for l in train_list_5ref.txt val_list.txt test_list.txt; do
  miss=0; n=0
  while read -r id; do [[ -z $id ]] && continue; n=$((n+1))
    [[ -f data/precomputed_emb/${id}_ProstT5_data.pt ]] || { miss=$((miss+1)); echo "missing $l $id"; }
  done < lists/$l
  echo "$l: $n ids, $miss missing" | tee -a results/extract_members.txt
  (( miss == 0 )) || ok=0
done
nf=$(find data/precomputed_emb -type f | wc -l)
nl=$(find data -type l | wc -l)
echo "extracted files: $nf, symlinks: $nl; $(du -sh data | cut -f1) on disk" | tee -a results/extract_members.txt
if (( ok == 1 && nl == 0 )); then
  rm -rf downloads/parts; echo "pieces deleted"; echo "EXTRACT DONE"
else
  echo "STOP: pieces kept, see missing ids above"; exit 1
fi

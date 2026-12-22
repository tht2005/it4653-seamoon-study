#!/bin/bash
# Full train-test structural search: every test protein (1,121) against every training
# sample (14,957) with US-align, 48 processes at nice 19. One gzipped TSV per test protein
# in runs/search/out; a query whose file holds all 14,957 rows is skipped, so a rerun
# resumes. Longest proteins go first so the tail of the run is short.
source "$(dirname "$0")/common.sh"
T=runs/search
PDB=runs/tm/pdb
mkdir -p $T/out
sed -e '$a\' lists/test_list.txt | awk 'NF' > $T/test_ids.txt
echo "test ids: $(wc -l < $T/test_ids.txt)"
nice -n 19 $PY -I scripts/write_ca_pdb.py data/precomputed_emb $T/test_ids.txt $PDB || exit 1
# Reuse the 10 queries already aligned in the cost run.
while read -r q; do
  [[ -s $T/out/$q.tsv.gz ]] || { gzip -c runs/tm/out/$q.tsv > $T/out/$q.tsv.gz; cp runs/tm/out/$q.time $T/out/$q.time; }
done < runs/tm/queries.txt
while read -r q; do echo "$(wc -l < $PDB/$q.pdb) $q"; done < $T/test_ids.txt | sort -k1,1nr | cut -d' ' -f2 > $T/order.txt

one_query() {
  local q=$1 out=$T/out/$1.tsv.gz n
  if [[ -s $out ]]; then
    n=$(zcat "$out" | grep -vc '^#'); (( n == 14957 )) && return 0
  fi
  TIMEFORMAT='%R %U %S'
  { time tools/USalign $PDB/$q.pdb -dir2 $PDB/ runs/tm/targets.txt -outfmt 2 2> $T/out/$q.err \
      | gzip > "$out.tmp" ; } 2> $T/out/$q.time
  n=$(zcat "$out.tmp" | grep -vc '^#')
  if (( n == 14957 )); then mv "$out.tmp" "$out"; else echo "INCOMPLETE $q: $n rows"; fi
}
export -f one_query; export T PDB
t0=$(date +%s)
nice -n 19 xargs -P 48 -I{} bash -c 'one_query {}' < $T/order.txt
done_n=$(ls $T/out/*.tsv.gz | wc -l)
echo "queries complete: $done_n of $(wc -l < $T/order.txt); wall $(( $(date +%s) - t0 )) s"
nice -n 19 $PY -I scripts/search_summary.py $T code/seamoon/utils/splits/struct_sim_max_train_test.csv \
  lists/train_list.txt results || exit 1
echo "SEARCH DONE"

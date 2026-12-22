"""Summarise the full train-test structural search.
Usage: python -I search_summary.py <runs/search> <published struct_sim csv> <base train list> <results dir>
Writes:
  struct_sim_test_best.csv  per test protein: best hit in the base list and among all 14,957
                            samples (TM-score normalised by the test protein, as the authors did),
                            and the published best hit
  struct_sim_train_max.csv  per training sample: its highest TM-score to any test protein, under
                            the test-length normalisation and under max(TM1, TM2)
  search_summary.json       cost and agreement with the published column
"""
import csv
import glob
import gzip
import json
import os
import sys

T, pub_csv, base_list, res = sys.argv[1:5]
pub = {r["id_ligne"]: (r["id_col_max"], float(r["valeur_max"])) for r in csv.DictReader(open(pub_csv))}
base = {x.strip() for x in open(base_list) if x.strip()}
tests = [x.strip() for x in open(f"{T}/test_ids.txt") if x.strip()]
train_max = {}   # sample -> [best TM1, test, best max(TM1,TM2), test]
rows_out, cpu, n_aln, missing = [], 0.0, 0, []
for q in tests:
    f = f"{T}/out/{q}.tsv.gz"
    if not os.path.exists(f):
        missing.append(q)
        continue
    _, u, s = (float(x) for x in open(f"{T}/out/{q}.time").read().split())
    cpu += u + s
    bx = bb = (None, -1.0)
    L = None
    with gzip.open(f, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.split("\t")
            t = os.path.basename(c[1].split(":")[0]).removesuffix(".pdb")
            tm1, tm2 = float(c[2]), float(c[3])
            L = c[8]
            n_aln += 1
            if tm1 > bx[1]:
                bx = (t, tm1)
            if t in base and tm1 > bb[1]:
                bb = (t, tm1)
            m = train_max.setdefault(t, [-1.0, None, -1.0, None])
            if tm1 > m[0]:
                m[0], m[1] = tm1, q
            if max(tm1, tm2) > m[2]:
                m[2], m[3] = max(tm1, tm2), q
    p = pub.get(q, (None, None))
    rows_out.append([q, L, bb[0], f"{bb[1]:.4f}", bx[0], f"{bx[1]:.4f}", p[0], p[1],
                     int(bb[0] == p[0]), int(p[1] is not None and abs(bb[1] - p[1]) < 2e-3)])
with open(f"{res}/struct_sim_test_best.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["test", "length", "best_base_hit", "best_base_tm", "best_x5_hit", "best_x5_tm",
                "published_hit", "published_tm", "same_hit_as_published", "same_tm_as_published"])
    w.writerows(rows_out)
with open(f"{res}/struct_sim_train_max.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["train_sample", "max_tm_test_norm", "test_at_max", "max_tm_either_norm", "test_at_max_either"])
    for t in sorted(train_max):
        m = train_max[t]
        w.writerow([t, f"{m[0]:.4f}", m[1], f"{m[2]:.4f}", m[3]])
n = len(rows_out)
same_hit = sum(r[8] for r in rows_out)
same_tm = sum(r[9] for r in rows_out)
x5_higher = sum(float(r[5]) > float(r[3]) + 1e-9 for r in rows_out)
summary = {
    "queries_done": n, "queries_missing": missing, "alignments": n_aln,
    "cpu_hours": cpu / 3600, "cpu_s_per_alignment": cpu / max(n_aln, 1),
    "base_best_same_hit_as_published": same_hit, "base_best_same_tm_as_published": same_tm,
    "x5_best_higher_than_base_best": x5_higher,
    "train_samples_with_max_tm_ge": {thr: sum(m[0] >= thr for m in train_max.values())
                                     for thr in (0.5, 0.6, 0.7, 0.8, 0.9)},
}
json.dump(summary, open(f"{res}/search_summary.json", "w"), indent=1)
print(json.dumps(summary, indent=1))

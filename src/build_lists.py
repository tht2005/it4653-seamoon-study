"""Experiment 1: pruned training lists and random-removal controls.

Usage: python -I build_lists.py <inputs dir> <lists out dir> <results dir> [struct threshold] [struct column]

A training row is ID1_ID2; ID1 names the collection (one protein), ID2 its reference structure.
Rules work on whole collections, so no reference of a pruned protein stays in training.

Sequence rule (proposal, experiment 1): drop every collection that is a target in the authors'
seq_sim_train_test.m8 (any detectable sequence match to a test protein).

Structure rule: drop every collection with at least one row whose highest TM-score to any test
protein (struct_sim_train_max.csv, from our full search) is >= the threshold. Without a threshold
the script only prints the table of candidate thresholds and writes no structural list.

Random control for a rule: stratified by the number of reference structures per collection
(1 to 5). For each k, as many k-reference collections as the rule drops are drawn at random from
all k-reference collections (random.Random(0)), so the control drops the same number of
collections and of rows as the rule. A plain draw cannot match the rows for the structure rule:
its collections hold more references than average.

Writes <lists>/train_5ref_seqpruned.txt, train_5ref_seqrand.txt, and with a threshold
train_5ref_structpruned_<thr>.txt and train_5ref_structrand_<thr>.txt, each in the order of
train_list_5ref.txt; and <results>/exp1_lists.json with the counts.
"""
import collections
import csv
import json
import random
import sys

inp, out, res = sys.argv[1:4]
thr = float(sys.argv[4]) if len(sys.argv) > 4 else None
col = sys.argv[5] if len(sys.argv) > 5 else "max_tm_test_norm"

rows = [x.strip() for x in open(f"{inp}/train_list_5ref.txt") if x.strip()]
assert len(rows) == len(set(rows)) == 14957
coll = lambda x: x.split("_")[0]
by_coll = collections.defaultdict(list)
for r in rows:
    by_coll[coll(r)].append(r)
colls = sorted(by_coll)
test = {x.strip() for x in open(f"{inp}/test_list.txt") if x.strip()}
assert not {coll(r) for r in rows} & {coll(t) for t in test}


def keep_rows(drop):
    return [r for r in rows if coll(r) not in drop]


def random_match(drop):
    rng = random.Random(0)
    pick = set()
    for k in sorted({len(v) for v in by_coll.values()}):
        pool = [c for c in colls if len(by_coll[c]) == k]
        n = sum(len(by_coll[c]) == k for c in drop)
        pick |= set(rng.sample(pool, n))
    assert len(pick) == len(drop) and sum(map(len, (by_coll[c] for c in pick))) == sum(map(len, (by_coll[c] for c in drop)))
    return pick, 0


def write(name, kept):
    with open(f"{out}/{name}", "w") as fh:
        fh.write("\n".join(kept) + "\n")


summary = {"rows": len(rows), "collections": len(colls)}

# Sequence rule
m8_targets = {l.split("\t")[1] for l in open(f"{inp}/seq_sim_train_test.m8") if l.strip()}
seq_drop = {coll(t) for t in m8_targets} & set(by_coll)
seq_kept = keep_rows(seq_drop)
n_rows_drop = len(rows) - len(seq_kept)
rand_drop, seed = random_match(seq_drop)
write("train_5ref_seqpruned.txt", seq_kept)
write("train_5ref_seqrand.txt", keep_rows(rand_drop))
summary["seq"] = {"collections_dropped": len(seq_drop), "rows_dropped": n_rows_drop,
                  "rows_kept": len(seq_kept), "random_seed": seed,
                  "random_overlap_with_rule_collections": len(rand_drop & seq_drop)}

# Structure table
tm = {r["train_sample"]: r for r in csv.DictReader(open(f"{inp}/struct_sim_train_max.csv"))}
assert set(tm) == set(rows)
table = []
for c_name in ("max_tm_test_norm", "max_tm_either_norm"):
    cmax = {c: max(float(tm[r][c_name]) for r in by_coll[c]) for c in colls}
    for t in [0.5, 0.6, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95]:
        drop = {c for c in colls if cmax[c] >= t}
        table.append({"column": c_name, "threshold": t, "collections_dropped": len(drop),
                      "rows_dropped": sum(len(by_coll[c]) for c in drop),
                      "collections_also_seq": len(drop & seq_drop)})
summary["struct_table"] = table
print(f"sequence rule: drop {len(seq_drop)} collections, {n_rows_drop} rows, keep {len(seq_kept)}; "
      f"random control seed {seed}, overlap {len(rand_drop & seq_drop)} collections")
print(f"{'column':20s} thr   colls  rows  colls-also-seq")
for t in table:
    print(f"{t['column']:20s} {t['threshold']:.2f} {t['collections_dropped']:5d} {t['rows_dropped']:5d} "
          f"{t['collections_also_seq']:5d}")

if thr is not None:
    cmax = {c: max(float(tm[r][col]) for r in by_coll[c]) for c in colls}
    drop = {c for c in colls if cmax[c] >= thr}
    kept = keep_rows(drop)
    rd, sd = random_match(drop)
    write(f"train_5ref_structpruned_{thr}.txt", kept)
    write(f"train_5ref_structrand_{thr}.txt", keep_rows(rd))
    summary["struct"] = {"column": col, "threshold": thr, "collections_dropped": len(drop),
                         "rows_dropped": len(rows) - len(kept), "rows_kept": len(kept),
                         "random_seed": sd,
                         "random_overlap_with_rule_collections": len(rd & drop)}
json.dump(summary, open(f"{res}/exp1_lists.json", "w"), indent=1)

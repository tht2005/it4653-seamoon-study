"""The extra values that the slide figures draw (exp34/figures_slides/), beside figure_values.py.

The slide figures only draw, as the paper-size ones do. They need three things that
figure_values.py does not write, and this script writes them to exp34/results/figure_values/:

  slides_counts.csv     the test success count of EVERY arm, per seed and as the mean, READ OUT of
                        the four scorers' "successes per seed" lines (nothing recomputed), with the
                        fixed references copied from arms.csv and the published SeaMoon count
                        (released five-reference results file, best error below 0.6).
  slides_tm_groups.csv  the success rate by closest-training TM-score for arms that tm_groups.csv
                        does not hold: SeaMoon as published, and the two random-cut controls and
                        the structure-pruned list of experiment 1. Same columns, same bootstrap
                        (percentile, over the group's proteins, 10,000 draws, RNG seed 0). The
                        counts are CHECKED against the scorer's printed table and against
                        explore/seamoon_strat.out.txt.
  slides_published_lead.csv   SeaMoon as published minus normal mode analysis as published, by
                        group, in percentage points, with a paired bootstrap interval over the
                        group's proteins (new here; no scorer prints it).

Pure Python. Usage, from the project root, after figure_values.py (same optional arguments):
  python3 -I exp34/scripts/figure_values_slides.py [results dir] [utils dir] [ceiling csv] [out dir]
"""
import csv
import os
import random
import re
import sys

RES = sys.argv[1] if len(sys.argv) > 1 else "exp34/results"
UTILS = sys.argv[2] if len(sys.argv) > 2 else "external/seamoon/utils"
CEIL = sys.argv[3] if len(sys.argv) > 3 else "explore/results/nma_ceiling_test_rc10.csv"
OUT = sys.argv[4] if len(sys.argv) > 4 else os.path.join(RES, "figure_values")
STAMP = "2026-12-27"
LINE, SEEDS, B, RNG_SEED = 0.6, (8, 9, 10), 10000, 0
ROT, FRAME = "after a fitted rotation", "in the structure's frame"


def rows(p):
    with open(p, newline="") as f:
        return list(csv.DictReader(f))


def write(name, header, body):
    with open(os.path.join(OUT, name), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(body)
    print(f"wrote {OUT}/{name} ({len(body)} rows)")


# ------------------------------------------------------------------ counts, read from the scorers
text = {i: open(os.path.join(RES, f"score_exp{i}_{STAMP}.txt")).read() for i in (1, 2, 3, 4)}
counts = {}
for i in (1, 2, 3, 4):
    m = re.search(r"^successes per seed: (.+)$", text[i], re.M)
    if not m:
        raise SystemExit(f"score_exp{i}: no 'successes per seed' line")
    for part in m.group(1).split("; "):
        arm, vals = part.rsplit(" ", 1)
        v = [int(x) for x in vals.split("/")]
        assert len(v) == 3, part
        assert counts.setdefault(arm, v) == v, f"{arm}: the scorers disagree"

LABELS = {  # arm: (words for a slide, scoring terms)
    "base_full": ("SeaMoon, full training list", ROT),
    "base_seqr": ("SeaMoon, random cut the size of the sequence rule", ROT),
    "base_seqp": ("SeaMoon, relatives by sequence removed", ROT),
    "base_strr": ("SeaMoon, random cut the size of the structure rule", ROT),
    "base_strp": ("SeaMoon, relatives by structure removed", ROT),
    "rand_full": ("SeaMoon on random input", ROT),
    "noperm_full": ("SeaMoon, permutation off, full list", ROT),
    "nosign_full": ("SeaMoon, sign flip off, full list", ROT),
    "norefl_full": ("SeaMoon, reflection off, full list", ROT),
    "noperm_seqp": ("SeaMoon, permutation off, pruned list", ROT),
    "nosign_seqp": ("SeaMoon, sign flip off, pruned list", ROT),
    "norefl_seqp": ("SeaMoon, reflection off, pruned list", ROT),
    "gated_full": ("restricted model, full list", FRAME),
    "gated_seqp": ("restricted model, relatives by sequence removed", FRAME),
    "free_full": ("same network, output not restricted", FRAME),
    "plain_full": ("restricted model without its gate", FRAME),
    "gated_rand_full": ("restricted model on random input", FRAME),
}
assert sorted(LABELS) == sorted(counts), sorted(set(LABELS) ^ set(counts))

# ------------------------------------------------------------------ per-protein files
ceil_rows = rows(CEIL)
prots = sorted(r["protein"] for r in ceil_rows if r["k"] == "3")
tm = {r["id_ligne"]: float(r["valeur_max"])
      for r in rows(os.path.join(UTILS, "splits", "struct_sim_max_train_test.csv"))}
assert len(prots) == 1121 and all(p in tm for p in prots)


def best_below(path):
    best = {}
    for r in rows(path):
        best[r["prot"]] = min(best.get(r["prot"], 9.0), float(r["err"]))
    return {p: best.get(p, 9.0) < LINE for p in prots}


def seamoon_arm(name):
    out = []
    for s in SEEDS:
        d = {r["protein"]: float(r["run_best_nsse"]) < LINE
             for r in rows(os.path.join(RES, f"eval_{name}_s{s}_per_protein.csv"))}
        assert sorted(d) == prots, (name, s)
        out.append(d)
    assert [sum(d.values()) for d in out] == counts[name], name
    return out


published = best_below(os.path.join(UTILS, "results", "t5_test_3v3_5ref.csv"))
nma = best_below(os.path.join(UTILS, "results", "nolb_hopma.csv"))
assert sum(published.values()) == 452 and sum(nma.values()) == 303

arms_csv = {r["arm"]: r for r in rows(os.path.join(OUT, "arms.csv"))}
body = [[a, LABELS[a][0], LABELS[a][1], 3] + counts[a] + [f"{sum(counts[a]) / 3:.1f}"]
        for a in LABELS]
for a in ("nma_published", "phys_single3", "phys_single3_rot"):
    r = arms_csv[a]
    body.append([a, r["label"], r["scored"], 1, r["seed8"], "", "", r["mean"]])
body.append(["seamoon_published", "SeaMoon as published (released results file)", ROT, 1,
             sum(published.values()), "", "", f"{sum(published.values()):.1f}"])
write("slides_counts.csv", ["arm", "label", "scored", "n_seeds", "seed8", "seed9", "seed10", "mean"],
      body)

# ------------------------------------------------------------------ by closest-training TM-score
BINS = [("below 0.5", 0.0, 0.5), ("0.5 to 0.7", 0.5, 0.7), ("0.7 to 0.9", 0.7, 0.9),
        ("0.9 and above", 0.9, 1.01), ("all", 0.0, 1.01)]


def scorer_table(arm):
    """The count that score_exp1 prints for this arm in each of the four groups, or None."""
    cols = re.search(r"^group\s+n\s+(.+)$", text[1], re.M).group(1).split()
    if arm not in cols:
        return None
    out = []
    for lab in ("TM below 0.5", "0.5 to 0.7", "0.7 to 0.9", "0.9 and above"):
        line = re.search(rf"^{re.escape(lab)}\s+(\d+)\s+(.+)$", text[1], re.M)
        out.append(float(line.group(2).split()[cols.index(arm)].rstrip("%")))
    return out


GROUP_ARMS = [
    ("seamoon_published", "SeaMoon as published", ROT, [published] * 3, 1, [53, 121, 193, 85]),
    ("base_seqr", LABELS["base_seqr"][0], ROT, seamoon_arm("base_seqr"), 3, scorer_table("base_seqr")),
    ("base_strp", LABELS["base_strp"][0], ROT, seamoon_arm("base_strp"), 3, scorer_table("base_strp")),
    ("base_strr", LABELS["base_strr"][0], ROT, seamoon_arm("base_strr"), 3, scorer_table("base_strr")),
]
body = []
for a, label, terms, runs, n_seeds, printed in GROUP_ARMS:
    assert printed is not None, a
    for gi, (glab, lo_, hi_) in enumerate(BINS):
        idx = [p for p in prots if lo_ <= tm[p] < hi_]
        per_seed = [sum(r[p] for p in idx) for r in runs]
        mean = sum(per_seed) / 3
        if gi < 4:                       # the scorer's table, or explore/seamoon_strat.out.txt
            assert abs(mean - printed[gi]) < 0.06, (a, glab, mean, printed[gi])
        vals = [sum(r[p] for r in runs) / 3 for p in idx]
        rng = random.Random(RNG_SEED)
        n = len(idx)
        draws = sorted(sum(rng.choices(vals, k=n)) / n for _ in range(B))
        body.append([a, label, terms, glab, n, f"{mean:.1f}", f"{100 * mean / n:.2f}",
                     f"{100 * draws[int(0.025 * B)]:.2f}", f"{100 * draws[int(0.975 * B) - 1]:.2f}"]
                    + (per_seed if n_seeds == 3 else ["", "", ""]))
write("slides_tm_groups.csv", ["arm", "label", "scored", "tm_group", "n_proteins", "successes_mean",
                               "rate_pct", "ci_low_pct", "ci_high_pct", "seed8", "seed9", "seed10"],
      body)

# ------------------------------------------------------------------ the published lead, by group
body = []
for glab, lo_, hi_ in BINS:
    idx = [p for p in prots if lo_ <= tm[p] < hi_]
    n = len(idx)
    diff = [int(published[p]) - int(nma[p]) for p in idx]
    rng = random.Random(RNG_SEED)
    draws = sorted(sum(rng.choices(diff, k=n)) / n for _ in range(B))
    s, m = sum(published[p] for p in idx), sum(nma[p] for p in idx)
    body.append([glab, n, s, f"{100 * s / n:.1f}", m, f"{100 * m / n:.1f}",
                 f"{100 * (s - m) / n:.1f}", f"{100 * draws[int(0.025 * B)]:.1f}",
                 f"{100 * draws[int(0.975 * B) - 1]:.1f}"])
write("slides_published_lead.csv",
      ["tm_group", "n_proteins", "seamoon_successes", "seamoon_pct", "physics_successes",
       "physics_pct", "lead_pp", "lead_ci_low_pp", "lead_ci_high_pp"], body)

# ------------------------------------------------------------------ the loss to pruning, per model
m = re.search(r"^drop full to pruned: gated ([\d.]+) proteins, SeaMoon ([\d.]+) proteins", text[4], re.M)
if not m:
    raise SystemExit("score_exp4: no 'drop full to pruned' line")
body = []
for model, full, pruned, printed, terms in (("SeaMoon", "base_full", "base_seqp", float(m.group(2)), ROT),
                                            ("restricted model", "gated_full", "gated_seqp", float(m.group(1)), FRAME)):
    f, p = sum(counts[full]) / 3, sum(counts[pruned]) / 3
    assert abs((f - p) - printed) < 0.06, (model, f - p, printed)       # the scorer's own line
    body.append([model, terms, full, f"{f:.1f}", pruned, f"{p:.1f}", f"{-printed:.1f}"]
                + [counts[pruned][k] - counts[full][k] for k in range(3)])
write("slides_pruning_loss.csv",
      ["model", "scored", "full_arm", "full_mean", "pruned_arm", "pruned_mean", "loss_proteins",
       "loss_seed8", "loss_seed9", "loss_seed10"], body)

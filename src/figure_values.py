"""Every value that the R figures draw, written once as plain CSV (exp34/results/figure_values/).

The R scripts in exp34/figures_r/tex/ only draw: they compute no count, no mean and no interval.
This script is the study's side of that split. It takes

  - each effect and its 95% interval READ OUT of the four scorers' dated outputs, by a strict
    pattern that fails loudly if a line is missing (nothing is recomputed);
  - the per-seed counts from the same scorer lines, and from them the effect at each seed number
    (seed 8 of one arm against seed 8 of the other, and so on);
  - the counts by closest-training TM-score, computed from the stored per-protein files with the
    scorers' own definitions and CHECKED against the tables the scorers print;
  - the ceiling counts from the 10 A ceiling table.

New here, and in no scorer output: the 95% interval of each arm's success rate inside one
TM-score group (percentile bootstrap over that group's proteins, 10,000 draws, RNG seed 0, the
three seeds kept together), and the row of the three softest modes scored WITH a fitted rotation
(the ceiling table's single_rot, k = 3), which is the physics baseline on SeaMoon's scoring terms.

Pure Python. Usage, from the project root:
  python3 -I exp34/scripts/figure_values.py [results dir] [utils dir] [ceiling csv] [out dir]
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
os.makedirs(OUT, exist_ok=True)


def rows(p):
    with open(p, newline="") as f:
        return list(csv.DictReader(f))


def write(name, header, body):
    with open(os.path.join(OUT, name), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(body)
    print(f"wrote {OUT}/{name} ({len(body)} rows)")


# ------------------------------------------------------------------ effects, read from the scorers
DIFF = re.compile(r"difference\s+([-+][\d.]+) proteins \(([-+][\d.]+) pp\), "
                  r"95% CI \[([-+][\d.]+), ([-+][\d.]+)\] pp")
INTER = re.compile(r"interaction\s+([-+][\d.]+) proteins \(([-+][\d.]+) pp\), "
                   r"95% CI \[([-+][\d.]+), ([-+][\d.]+)\] pp")
score = {i: os.path.join(RES, f"score_exp{i}_{STAMP}.txt") for i in (1, 2, 3, 4)}
text = {i: open(p).read() for i, p in score.items()}


def grab(i, header, pat=DIFF):
    m = re.search(header, text[i], re.M)
    if not m:
        raise SystemExit(f"{score[i]}: no line matching {header!r}")
    m2 = pat.search(text[i], m.end())
    if not m2:
        raise SystemExit(f"{score[i]}: no effect line after {header!r}")
    return [float(m2.group(k)) for k in (1, 2, 3, 4)]


def seed_counts(i):
    """The scorer's own 'successes per seed' line: arm -> [seed 8, seed 9, seed 10]."""
    m = re.search(r"^successes per seed: (.+)$", text[i], re.M)
    if not m:
        raise SystemExit(f"{score[i]}: no 'successes per seed' line")
    out = {}
    for part in m.group(1).split("; "):
        arm, vals = part.rsplit(" ", 1)
        out[arm] = [int(v) for v in vals.split("/")]
        assert len(out[arm]) == 3, (score[i], part)
    return out


counts = {}
for i in (1, 2, 3, 4):
    for arm, v in seed_counts(i).items():
        assert counts.setdefault(arm, v) == v, f"{arm}: the scorers disagree on the per-seed counts"
m = re.search(r"best single mode of 3 \(10 A\): (\d+); published NMA: (\d+)", text[4])
PHYS, NMA = int(m.group(1)), int(m.group(2))
N_TEST = int(re.search(r"^test proteins (\d+)", text[4], re.M).group(1))

# id, experiment, short label, scorer, header, pattern, terms (sign, arm) for the per-seed effect
EFFECTS = [
    ("e1_seq", 1, "sequence-pruned list minus its random control", 1, r"^SEQUENCE RULE:", DIFF,
     [(1, "base_seqp"), (-1, "base_seqr")]),
    ("e1_str", 1, "structure-pruned list minus its random control", 1, r"^STRUCTURE RULE:", DIFF,
     [(1, "base_strp"), (-1, "base_strr")]),
    ("e2_drop", 2, "random input minus the real embedding", 2, r"^THE DROP:", DIFF,
     [(1, "rand_full"), (-1, "base_full")]),
    ("e3_noperm_full", 3, "permutation off, full list", 3, r"^noperm_full \(", DIFF,
     [(1, "noperm_full"), (-1, "base_full")]),
    ("e3_noperm_seqp", 3, "permutation off, pruned list", 3, r"^noperm_seqp \(", DIFF,
     [(1, "noperm_seqp"), (-1, "base_seqp")]),
    ("e3_nosign_full", 3, "sign flip off, full list", 3, r"^nosign_full \(", DIFF,
     [(1, "nosign_full"), (-1, "base_full")]),
    ("e3_nosign_seqp", 3, "sign flip off, pruned list", 3, r"^nosign_seqp \(", DIFF,
     [(1, "nosign_seqp"), (-1, "base_seqp")]),
    ("e3_norefl_full", 3, "reflection off, full list", 3, r"^norefl_full \(", DIFF,
     [(1, "norefl_full"), (-1, "base_full")]),
    ("e3_norefl_seqp", 3, "reflection off, pruned list", 3, r"^norefl_seqp \(", DIFF,
     [(1, "norefl_seqp"), (-1, "base_seqp")]),
    ("e3_inter_noperm", 3, "permutation: pruned-list drop minus full-list drop", 3,
     r"^noperm \(allow_permutations = False\): pruned drop", INTER,
     [(1, "noperm_seqp"), (-1, "base_seqp"), (-1, "noperm_full"), (1, "base_full")]),
    ("e3_inter_nosign", 3, "sign flip: pruned-list drop minus full-list drop", 3,
     r"^nosign \(allow_sign_flip = False\): pruned drop", INTER,
     [(1, "nosign_seqp"), (-1, "base_seqp"), (-1, "nosign_full"), (1, "base_full")]),
    ("e3_inter_norefl", 3, "reflection: pruned-list drop minus full-list drop", 3,
     r"^norefl \(allow_reflections = False\): pruned drop", INTER,
     [(1, "norefl_seqp"), (-1, "base_seqp"), (-1, "norefl_full"), (1, "base_full")]),
    ("e4_pass", 4, "restricted model minus the best single soft mode", 4, r"^PASS:", DIFF,
     [(1, "gated_full"), (-1, "PHYS")]),
    ("e4_restriction", 4, "restricted model minus the same network unrestricted", 4,
     r"^RESTRICTION HELPS:", DIFF, [(1, "gated_full"), (-1, "free_full")]),
    ("e4_gate", 4, "with the gate minus without it", 4, r"^GATE IS WORTH IT:", DIFF,
     [(1, "gated_full"), (-1, "plain_full")]),
    ("e4_embedding", 4, "restricted model: real embedding minus random input", 4,
     r"^EMBEDDING INSIDE THE RESTRICTION:", DIFF, [(1, "gated_full"), (-1, "gated_rand_full")]),
    ("e4_dependence", 4, "SeaMoon's loss to pruning minus the restricted model's", 4,
     r"^DEPENDENCE:", DIFF,
     [(1, "base_full"), (-1, "base_seqp"), (-1, "gated_full"), (1, "gated_seqp")]),
]
body = []
for eid, exp, label, i, header, pat, terms in EFFECTS:
    prot, pp, lo, hi = grab(i, header, pat)
    by_seed = [sum(sg * (PHYS if a == "PHYS" else counts[a][k]) for sg, a in terms) for k in range(3)]
    assert abs(sum(by_seed) / 3 - prot) < 0.06, (eid, by_seed, prot)   # the scorer's mean, to 0.1
    # experiment 3 only: the scorer's own second reading, the drop as a share of the baseline
    sh = re.search(r"as a share of the baseline's ([\d.]+): ([-+][\d.]+)%",
                   text[i][re.search(header, text[i], re.M).end():][:400]) if pat is DIFF and exp == 3 else None
    body.append([eid, exp, label, prot, pp, lo, hi] + by_seed
                + [f"{100 * v / N_TEST:.2f}" for v in by_seed]
                + [sh.group(2) if sh else "", sh.group(1) if sh else "", os.path.basename(score[i])])
write("effects.csv", ["id", "experiment", "label", "proteins", "pp", "ci_low_pp", "ci_high_pp",
                      "seed8_proteins", "seed9_proteins", "seed10_proteins",
                      "seed8_pp", "seed9_pp", "seed10_pp",
                      "share_of_baseline_pct", "baseline_proteins", "source"], body)

# ------------------------------------------------------------------ per-protein files
def seamoon_arm(name):
    return [{r["protein"]: float(r["run_best_nsse"]) < LINE
             for r in rows(os.path.join(RES, f"eval_{name}_s{s}_per_protein.csv"))} for s in SEEDS]


def mode_arm(name):
    return [{r["protein"]: float(r["nsse_min"]) < LINE
             for r in rows(os.path.join(RES, f"{name}_s{s}_test_eval.csv"))} for s in SEEDS]


ceil_rows = rows(CEIL)
k3 = {r["protein"]: r for r in ceil_rows if r["k"] == "3"}
prots = sorted(k3)
nma = {}
for r in rows(os.path.join(UTILS, "results", "nolb_hopma.csv")):
    nma[r["prot"]] = min(nma.get(r["prot"], 9.0), float(r["err"]))
tm = {r["id_ligne"]: float(r["valeur_max"])
      for r in rows(os.path.join(UTILS, "splits", "struct_sim_max_train_test.csv"))}
assert all(p in tm for p in prots)

# arm id, label, scoring terms, three per-seed dicts (a fixed reference is the same dict 3 times)
ROT, FRAME = "after a fitted rotation", "in the structure's frame"
fixed = lambda d: [d, d, d]                                                    # noqa: E731
ARMS = [
    ("base_full", "SeaMoon, full training list", ROT, seamoon_arm("base_full"), 3),
    ("base_seqp", "SeaMoon, sequence-pruned list", ROT, seamoon_arm("base_seqp"), 3),
    ("rand_full", "SeaMoon on random input", ROT, seamoon_arm("rand_full"), 3),
    ("gated_full", "restricted model, full list", FRAME, mode_arm("gated_full"), 3),
    ("gated_seqp", "restricted model, pruned list", FRAME, mode_arm("gated_seqp"), 3),
    ("gated_rand_full", "restricted model on random input", FRAME, mode_arm("gated_rand_full"), 3),
    ("nma_published", "published normal mode analysis", FRAME,
     fixed({p: nma.get(p, 9.0) < LINE for p in prots}), 1),
    ("phys_single3", "best of the 3 softest modes", FRAME,
     fixed({p: float(k3[p]["single_min"]) < LINE for p in prots}), 1),
    ("phys_single3_rot", "best of the 3 softest modes, fitted rotation", ROT,
     fixed({p: float(k3[p]["single_rot"]) < LINE for p in prots}), 1),
]
for a, _l, _s, runs, _n in ARMS:
    for r in runs:
        assert sorted(r) == prots, a
for a, _l, _s, runs, n_seeds in ARMS:                      # the scorers' per-seed counts, again
    if n_seeds == 3:
        assert [sum(r.values()) for r in runs] == counts[a], a
assert sum(ARMS[6][3][0].values()) == NMA and sum(ARMS[7][3][0].values()) == PHYS

BINS = [("below 0.5", 0.0, 0.5), ("0.5 to 0.7", 0.5, 0.7), ("0.7 to 0.9", 0.7, 0.9),
        ("0.9 and above", 0.9, 1.01), ("all", 0.0, 1.01)]


def scorer_table(i, arm):
    """The count the scorer prints for this arm in each of the four groups, or None."""
    m = re.search(r"^group\s+n\s+(.+)$", text[i], re.M)
    cols = m.group(1).split()
    if arm not in cols:
        return None
    out = []
    for lab in ("TM below 0.5", "0.5 to 0.7", "0.7 to 0.9", "0.9 and above"):
        line = re.search(rf"^{re.escape(lab)}\s+(\d+)\s+(.+)$", text[i], re.M)
        out.append(float(line.group(2).split()[cols.index(arm)].rstrip("%")))
    return out


body, arms_body = [], []
for a, label, terms, runs, n_seeds in ARMS:
    printed = next((t for t in (scorer_table(i, {"nma_published": "NMA"}.get(a, a))
                                for i in (1, 2, 3, 4)) if t), None)
    for gi, (glab, lo_, hi_) in enumerate(BINS):
        idx = [p for p in prots if lo_ <= tm[p] < hi_]
        per_seed = [sum(r[p] for p in idx) for r in runs]
        mean = sum(per_seed) / 3
        if printed and gi < 4:
            assert abs(mean - printed[gi]) < 0.06, (a, glab, mean, printed[gi])
        vals = [sum(r[p] for r in runs) / 3 for p in idx]            # per protein, mean over seeds
        rng = random.Random(RNG_SEED)
        n = len(idx)
        draws = sorted(sum(rng.choices(vals, k=n)) / n for _ in range(B))
        body.append([a, label, terms, glab, n, f"{mean:.1f}", f"{100 * mean / n:.2f}",
                     f"{100 * draws[int(0.025 * B)]:.2f}", f"{100 * draws[int(0.975 * B) - 1]:.2f}"]
                    + (per_seed if n_seeds == 3 else ["", "", ""]))
    per_seed = [sum(r.values()) for r in runs]
    arms_body.append([a, label, terms, n_seeds] + (per_seed if n_seeds == 3 else [per_seed[0], "", ""])
                     + [f"{sum(per_seed) / 3:.1f}"])
write("tm_groups.csv", ["arm", "label", "scored", "tm_group", "n_proteins", "successes_mean",
                        "rate_pct", "ci_low_pct", "ci_high_pct", "seed8", "seed9", "seed10"], body)
write("arms.csv", ["arm", "label", "scored", "n_seeds", "seed8", "seed9", "seed10", "mean"],
      arms_body)

# ------------------------------------------------------------------ the ceiling
ks = sorted({int(r["k"]) for r in ceil_rows})
cnt = lambda k, col: sum(1 for r in ceil_rows if int(r["k"]) == k and float(r[col]) < LINE)  # noqa: E731
write("ceiling.csv", ["k", "n_proteins", "best_mix", "best_single", "best_single_fitted_rotation",
                      "random_directions"],
      [[k, len(prots), cnt(k, "comb_min"), cnt(k, "single_min"), cnt(k, "single_rot"),
        cnt(k, "rand_min")] for k in ks])

# ------------------------------------------------------------------ constants the drawings name
import math  # noqa: E402
write("constants.csv", ["name", "value", "what"],
      [["success_line", LINE, "a test protein succeeds when its best error is below this"],
       ["cone_angle_deg", f"{math.degrees(math.acos(math.sqrt(1.0 - LINE))):.2f}",
        "the same line as an angle: error = 1 - cos^2(angle)"],
       ["n_test", len(prots), "test proteins"],
       ["one_pp_in_proteins", f"{len(prots) / 100:.2f}", "one percentage point, in proteins"],
       ["paper_range_low", 6, "the paper's '6 to 15%' for a loss freedom turned off (saved text, line 157)"],
       ["paper_range_high", 15, "the same"]])

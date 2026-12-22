"""Experiment 1 scorer, on the 1,121 test proteins.

The rule it applies is the proposal's, fixed before any of these runs: "Remove from
training every protein with a detectable sequence match to a test protein, retrain, and
compare with a run that removes the same counts at random. ... Repeat with structural
similarity as the pruning rule. Each setting runs with three seeds, with bootstrap
intervals paired on the test proteins." The statistic is the one exp34/PLAN.md fixes for
experiments 3 and 4 and exp34/scripts/score_exp4.py computes: success = error below 0.6;
per protein, an arm's success is averaged over the seeds present (0, 1/3, 2/3 or 1 with
3 seeds); the reported number is the mean over proteins of the paired difference; the
interval is a 95% percentile bootstrap resampling the 1,121 proteins (10,000 draws, fixed
seed), keeping each protein's pairing across arms and seeds. An arm differs from its
control when the interval excludes 0.

Arms (all SeaMoon trainings, released configuration, 500 epochs, seeds 8/9/10):
  base_full  the full training list (14,957 rows)
  base_seqp  sequence-pruned list (9,881 rows)      base_seqr  random control, same size
  base_strp  structure-pruned list, TM >= 0.80 (9,856 rows)
                                                    base_strr  random control, same size

Comparisons:
  SEQUENCE RULE   base_seqp minus base_seqr   (negative = the sequence match carried
                  more than the same number of rows removed at random)
  STRUCTURE RULE  base_strp minus base_strr
  RULES DIFFER    (base_seqp - base_seqr) minus (base_strp - base_strr)
Descriptive: every arm against base_full, and the four closest-training-TM groups with
the published NMA count.

A verdict is printed only when all 3 seeds of both arms are present; otherwise PROVISIONAL.
Pure Python (no numpy). Reads small CSV files only.
Usage: python3 -I score_exp1.py <exp34/results dir> <seamoon utils dir>
"""
import csv
import os
import random
import sys

LINE = 0.6
SEEDS = (8, 9, 10)
B = 10000
RNG_SEED = 0
ARMS = ("base_full", "base_seqp", "base_seqr", "base_strp", "base_strr")


def rows(p):
    with open(p, newline="") as f:
        return list(csv.DictReader(f))


def seamoon_run(res, name, seed):
    p = os.path.join(res, f"eval_{name}_s{seed}_per_protein.csv")
    return {r["protein"]: float(r["run_best_nsse"]) for r in rows(p)} if os.path.exists(p) else None


def arm(res, name):
    runs = {s: seamoon_run(res, name, s) for s in SEEDS}
    return {s: r for s, r in runs.items() if r is not None}


def rate(runs, prots):
    """Per-protein success averaged over the seeds present."""
    n = len(runs)
    return [sum(runs[s][p] < LINE for s in runs) / n for p in prots]


def boot(d, rng):
    n = len(d)
    m = sum(d) / n
    draws = sorted(sum(rng.choices(d, k=n)) / n for _ in range(B))
    return m, draws[int(0.025 * B)], draws[int(0.975 * B) - 1]


def fmt_ci(m, lo, hi, n):
    return f"{m * n:+.1f} proteins ({100 * m:+.2f} pp), 95% CI [{100 * lo:+.2f}, {100 * hi:+.2f}] pp"


def main():
    res, utils = sys.argv[1:3]
    arms = {a: arm(res, a) for a in ARMS}
    missing = [a for a in ARMS if not arms[a]]
    if missing:
        sys.exit(f"no run found for {missing}")
    prots = sorted(next(iter(arms["base_full"].values())))
    n = len(prots)
    for a, runs in arms.items():
        for s, r in runs.items():
            if sorted(r) != prots:
                sys.exit(f"{a} seed {s}: protein set differs ({len(r)} vs {n})")

    nma = {}
    for r in rows(os.path.join(utils, "results", "nolb_hopma.csv")):
        nma[r["prot"]] = min(nma.get(r["prot"], 9.0), float(r["err"]))
    tm = {r["id_ligne"]: float(r["valeur_max"])
          for r in rows(os.path.join(utils, "splits", "struct_sim_max_train_test.csv"))}

    print(f"test proteins {n}; published NMA: {sum(nma.get(p, 9) < LINE for p in prots)}")
    print("seeds present: " + "; ".join(f"{a} {sorted(r)}" for a, r in arms.items()))
    print("successes per seed: " + "; ".join(
        f"{a} " + "/".join(str(sum(r[s][p] < LINE for p in prots)) for s in sorted(r))
        for a, r in arms.items()))

    rng = random.Random(RNG_SEED)
    r = {a: rate(arms[a], prots) for a in ARMS}

    def compare(title, need, diff):
        complete = all(len(arms[a]) == len(SEEDS) for a in need)
        m, lo, hi = boot(diff, rng)
        if complete:
            v = "DIFFERS, the pruned arm scores higher (interval excludes 0, above)" if lo > 0 else (
                "DIFFERS, the pruned arm scores lower (interval excludes 0, below)" if hi < 0
                else "NO DIFFERENCE (interval includes 0)")
        else:
            v = "PROVISIONAL (not all 3 seeds present)"
        print(f"\n{title}\n  difference {fmt_ci(m, lo, hi, n)}\n  verdict: {v}")

    print("\nmean successes over the seeds present: " + "; ".join(
        f"{a} {sum(r[a]):.1f}" for a in ARMS))

    for lab, pr, ct in (("SEQUENCE RULE", "base_seqp", "base_seqr"),
                        ("STRUCTURE RULE", "base_strp", "base_strr")):
        compare(f"{lab}: {pr} minus {ct} (negative = the match carried more than the same "
                f"number of random rows)", [pr, ct],
                [x - y for x, y in zip(r[pr], r[ct])])

    compare("RULES DIFFER: the sequence rule's effect minus the structure rule's",
            ["base_seqp", "base_seqr", "base_strp", "base_strr"],
            [(a - b) - (c - d) for a, b, c, d in
             zip(r["base_seqp"], r["base_seqr"], r["base_strp"], r["base_strr"])])

    print("\nagainst the full list (descriptive, the control also loses rows)")
    for a in ARMS[1:]:
        m, lo, hi = boot([x - y for x, y in zip(r[a], r["base_full"])], rng)
        print(f"  {a:10s} minus base_full: {fmt_ci(m, lo, hi, n)}")

    bins = [(0, 0.5, "TM below 0.5"), (0.5, 0.7, "0.5 to 0.7"), (0.7, 0.9, "0.7 to 0.9"),
            (0.9, 1.01, "0.9 and above")]
    print("\nsuccesses by closest training TM-score (mean over the seeds present)")
    print(f"{'group':14s} {'n':>5s} " + " ".join(f"{a:>10s}" for a in ARMS) + f" {'NMA':>7s}")
    for lo_, hi_, lab in bins:
        idx = [i for i, p in enumerate(prots) if p in tm and lo_ <= tm[p] < hi_]
        nm = sum(nma.get(prots[i], 9) < LINE for i in idx)
        print(f"{lab:14s} {len(idx):5d} " +
              " ".join(f"{sum(r[a][i] for i in idx):10.1f}" for a in ARMS) + f" {nm:7d}")
    miss = sum(p not in tm for p in prots)
    if miss:
        print(f"(no TM value for {miss} proteins)")


if __name__ == "__main__":
    main()

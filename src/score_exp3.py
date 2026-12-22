"""Experiment 3 scorer, question (b): do the loss's freedoms still matter without relatives?

The rule it applies is exp34/PLAN.md's, fixed before any of these runs ("Rules, fixed now",
PLAN lines 118-124): the unit is the test protein; an arm's rate is its per-protein success
averaged over its 3 seeds; "an arm differs from its baseline on the same training list when
the 95% interval of the paired difference excludes 0", from 10,000 bootstrap resamples of
the 1,121 test proteins. Success = the best of the 3 predicted motions has normalised error
below 0.6. The statistic, the draw count and the fixed RNG seed are those of
exp34/scripts/score_exp4.py and exp1/scripts/score_exp1.py, so the three experiments are
scored the same way.

Arms (all SeaMoon trainings, released configuration, 500 epochs, seeds 8/9/10), on each of
the two training lists - the sequence-pruned one of 9,881 rows (tier 1) and the full one of
14,957 rows (tier 2):
  base_<list>    the baseline on that list (no switch changed); base_seqp is shared with
                 experiment 1, base_full with experiments 1, 2 and 4
  noperm_<list>  Loss.allow_permutations = False
  nosign_<list>  Loss.allow_sign_flip    = False
  norefl_<list>  Loss.allow_reflections  = False

Each ablation is compared against its own list's baseline at the same seeds. The drop is
printed in proteins, in percentage points of the success rate, and as a percentage of the
baseline's own count, because the paper's "degraded the performance by 6 to 15%" can be read
either way; PLAN's Caveats and STATUS.md record that we read it as points (the paper's "from
40 to 25%" goes with that quote). The paper's own ablations are on the full list, so the
full-list block is the like-for-like comparison with it and the pruned one is ours.

INTERACTION, the question the two lists together answer: does a freedom matter MORE when the
training list holds no relative of the test protein? For each switch it is
    (ablation - baseline) on the pruned list  minus  (ablation - baseline) on the full list,
paired per protein. Negative means the freedom costs more once the relatives are gone.

A verdict is printed only when all 3 seeds of both arms are present; otherwise PROVISIONAL.
The pruned-list block is required; the full-list block is skipped if its runs are absent.
Pure Python (no numpy). Reads small CSV files only.
Usage: python3 -I score_exp3.py <exp34/results dir> <seamoon utils dir>
"""
import csv
import os
import random
import sys

LINE = 0.6
SEEDS = (8, 9, 10)
B = 10000
RNG_SEED = 0
LISTS = (("seqp", "sequence-pruned (experiment 1's rule, 9,881 of 14,957 rows)"),
         ("full", "full (all 14,957 rows, the paper's own setting)"))
SWITCH = {"noperm": "allow_permutations", "nosign": "allow_sign_flip",
          "norefl": "allow_reflections"}
ABL = ("noperm", "nosign", "norefl")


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
    names = [f"{a}_{l}" for l, _ in LISTS for a in ("base",) + ABL]
    arms = {name: arm(res, name) for name in names}
    if not arms["base_seqp"]:
        sys.exit("no run found for base_seqp")
    present = [name for name in names if arms[name]]
    prots = sorted(next(iter(arms["base_seqp"].values())))
    n = len(prots)
    for a in present:
        for s, r in arms[a].items():
            if sorted(r) != prots:
                sys.exit(f"{a} seed {s}: protein set differs ({len(r)} vs {n})")

    nma = {}
    for r in rows(os.path.join(utils, "results", "nolb_hopma.csv")):
        nma[r["prot"]] = min(nma.get(r["prot"], 9.0), float(r["err"]))
    tm = {r["id_ligne"]: float(r["valeur_max"])
          for r in rows(os.path.join(utils, "splits", "struct_sim_max_train_test.csv"))}

    print(f"test proteins {n}; published NMA: {sum(nma.get(p, 9) < LINE for p in prots)}")
    print("500 epochs, seeds 8/9/10, the released configuration but one loss switch each")
    print("seeds present: " + "; ".join(f"{a} {sorted(arms[a])}" for a in names))
    print("successes per seed: " + "; ".join(
        f"{a} " + "/".join(str(sum(arms[a][s][p] < LINE for p in prots)) for s in sorted(arms[a]))
        for a in present))

    rng = random.Random(RNG_SEED)
    r = {a: rate(arms[a], prots) for a in present}
    print("\nmean successes over the seeds present: " + "; ".join(
        f"{a} {sum(r[a]):.1f}" for a in present))

    drops = {}          # (switch, list) -> per-protein paired difference
    for l, label in LISTS:
        base = f"base_{l}"
        if not arms[base]:
            print(f"\n== {l.upper()} LIST, {label}: not available (no {base})")
            continue
        print(f"\n== {l.upper()} LIST, {label}")
        print("ABLATIONS against that list's baseline "
              "(negative = turning the freedom off costs successes)")
        for a in ABL:
            name = f"{a}_{l}"
            if not arms[name]:
                print(f"\n{name}: not available")
                continue
            common = sorted(set(arms[name]) & set(arms[base]))
            ra = rate({s: arms[name][s] for s in common}, prots)
            rb = rate({s: arms[base][s] for s in common}, prots)
            d = [x - y for x, y in zip(ra, rb)]
            drops[(a, l)] = d
            m, lo, hi = boot(d, rng)
            complete = len(common) == len(SEEDS)
            if complete:
                v = ("DIFFERS, the ablation scores lower (interval excludes 0, below)" if hi < 0
                     else "DIFFERS, the ablation scores higher (interval excludes 0, above)"
                     if lo > 0 else "NO DIFFERENCE (interval includes 0)")
            else:
                v = f"PROVISIONAL (seeds {common}, not all 3)"
            rel = 100 * (m * n) / sum(rb) if sum(rb) else float("nan")
            print(f"\n{name} ({SWITCH[a]} = False) minus {base}, seeds {common}"
                  f"\n  difference {fmt_ci(m, lo, hi, n)}"
                  f"\n  as a share of the baseline's {sum(rb):.1f}: {rel:+.1f}%"
                  f"\n  verdict: {v}")
        print("\npairwise, which freedom matters most on this list (descriptive)")
        for i, a in enumerate(ABL):
            for b in ABL[i + 1:]:
                if (a, l) in drops and (b, l) in drops:
                    m, lo, hi = boot([x - y for x, y in zip(drops[(a, l)], drops[(b, l)])], rng)
                    print(f"  {a + '_' + l:14s} minus {b + '_' + l:14s}: {fmt_ci(m, lo, hi, n)}")

    print("\n== INTERACTION: does the freedom cost more once the relatives are gone?")
    print("(drop on the pruned list) minus (drop on the full list), paired per protein;")
    print("negative = the ablation costs MORE on the pruned list, which is the plan's question")
    for a in ABL:
        if (a, "seqp") not in drops or (a, "full") not in drops:
            print(f"\n{a}: not available (needs both lists)")
            continue
        d = [x - y for x, y in zip(drops[(a, "seqp")], drops[(a, "full")])]
        m, lo, hi = boot(d, rng)
        complete = all(len(arms[f"{a}_{l}"]) == len(SEEDS) and len(arms[f"base_{l}"]) == len(SEEDS)
                       for l in ("seqp", "full"))
        if complete:
            v = ("MATTERS MORE without relatives (interval excludes 0, below)" if hi < 0
                 else "MATTERS LESS without relatives (interval excludes 0, above)" if lo > 0
                 else "NO DIFFERENCE between the lists (interval includes 0)")
        else:
            v = "PROVISIONAL (not all 3 seeds present)"
        print(f"\n{a} ({SWITCH[a]} = False): pruned drop {sum(drops[(a, 'seqp')]):+.1f} proteins, "
              f"full drop {sum(drops[(a, 'full')]):+.1f} proteins"
              f"\n  interaction {fmt_ci(m, lo, hi, n)}"
              f"\n  verdict: {v}")

    bins = [(0, 0.5, "TM below 0.5"), (0.5, 0.7, "0.5 to 0.7"), (0.7, 0.9, "0.7 to 0.9"),
            (0.9, 1.01, "0.9 and above")]
    print("\nsuccesses by closest training TM-score (mean over the seeds present)")
    print(f"{'group':14s} {'n':>5s} " + " ".join(f"{a:>15s}" for a in present) + f" {'NMA':>7s}")
    for lo_, hi_, lab in bins:
        idx = [i for i, p in enumerate(prots) if p in tm and lo_ <= tm[p] < hi_]
        nm = sum(nma.get(prots[i], 9) < LINE for i in idx)
        print(f"{lab:14s} {len(idx):5d} " +
              " ".join(f"{sum(r[a][i] for i in idx):15.1f}" for a in present) + f" {nm:7d}")
    miss = sum(p not in tm for p in prots)
    if miss:
        print(f"(no TM value for {miss} proteins)")


if __name__ == "__main__":
    main()

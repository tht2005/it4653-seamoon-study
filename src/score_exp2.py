"""Experiment 2 scorer, the random-input control, on the 1,121 test proteins.

Written on 20 December while the three runs were still training, so the rule is fixed
before the numbers exist.

The question, from the proposal (line 50): "Random-input control. Train the same network on
random embeddings. The authors report that this already succeeds on over 100 proteins, so it
sets the floor." The paper's words (saved text, line 157): "Inputting random matrices instead
of pre-trained pLM embeddings or using only positional encoding had the most drastic impacts.
Still, we observed that the network can produce accurate predictions for over 100 proteins in
this extreme situation."

The arm `rand_full` is SeaMoon's released configuration, the full training list and 500
epochs, with every protein's embedding replaced by a fixed random matrix matched to the real
per-channel moments (exp2_random_emb.py). Only the input changes: the labels, the loss and
all three loss freedoms are those of `base_full`, which is the arm it is compared against.

The statistic is the one exp34/PLAN.md fixes and score_exp4.py, score_exp1.py and
score_exp3.py compute, so all four experiments are scored alike: success = best error below
0.6; per protein, an arm's success is averaged over the seeds present; the reported number is
the mean over proteins of the paired difference; the interval is a 95% percentile bootstrap
resampling the 1,121 test proteins (10,000 draws, fixed seed 0), keeping each protein's
pairing across arms and seeds.

Experiment 2 asks about an ABSOLUTE level as well as a difference, which no other experiment
here does, so two things are reported and the rule for each is fixed now:

  THE FLOOR     the random arm's own success count, with a 95% bootstrap interval over the
                same 1,121 proteins. Our reading of the paper's "over 100 proteins" is that
                it is reproduced when the whole interval lies above 100. This is a
                comparison with a number the authors state in passing about their own
                ablation, not a pre-registered threshold of theirs, so the verdict is
                printed as our reading and the interval is what matters.
  THE DROP      rand_full minus base_full, paired as above. This is the cost of the
                embedding, and it is the one tested in the usual way: the arms differ when
                the interval excludes 0.

Also printed, descriptively: the floor as a share of base_full and of the published NMA, and
all arms by closest training TM-score, because the floor should be flat across those groups
if it comes from length and coverage alone rather than from any sequence information.

A verdict is printed only when all 3 seeds of both arms are present; otherwise PROVISIONAL.
Pure Python (no numpy). Reads small CSV files only.
Usage: python3 -I score_exp2.py <exp34/results dir> <seamoon utils dir>
"""
import csv
import os
import random
import sys

LINE = 0.6
SEEDS = (8, 9, 10)
B = 10000
RNG_SEED = 0
PAPER_FLOOR = 100  # "over 100 proteins", the authors' words about their own ablation
RAND = "rand_full"
BASE = "base_full"
ARMS = (BASE, RAND)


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
    if not arms[BASE]:
        sys.exit(f"no run found for {BASE}")
    if not arms[RAND]:
        sys.exit(f"no run found for {RAND}: experiment 2 has not produced a result yet")
    prots = sorted(next(iter(arms[BASE].values())))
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
    nma_count = sum(nma.get(p, 9) < LINE for p in prots)

    complete = all(len(arms[a]) == len(SEEDS) for a in ARMS)
    print(f"test proteins {n}; published NMA: {nma_count}; released weights: 449")
    print("arm rand_full: released configuration, full training list, 500 epochs, "
          "embeddings replaced by fixed random matrices")
    print("seeds present: " + "; ".join(f"{a} {sorted(r)}" for a, r in arms.items()))
    print("successes per seed: " + "; ".join(
        f"{a} " + "/".join(str(sum(r[s][p] < LINE for p in prots)) for s in sorted(r))
        for a, r in arms.items()))
    if not complete:
        print("** PROVISIONAL: not all 3 seeds of both arms are present **")

    rng = random.Random(RNG_SEED)
    r = {a: rate(arms[a], prots) for a in ARMS}
    floor_mean = sum(r[RAND])
    base_mean = sum(r[BASE])
    print(f"\nmean successes over the seeds present: {BASE} {base_mean:.1f}; {RAND} {floor_mean:.1f}")

    # --- THE FLOOR: the random arm's own level ---------------------------------------
    fm, flo, fhi = boot(r[RAND], rng)
    lo_c, hi_c = flo * n, fhi * n
    if complete:
        if lo_c > PAPER_FLOOR:
            v = (f"REPRODUCED as we read it: the whole interval is above {PAPER_FLOOR}, "
                 f"so the floor is over {PAPER_FLOOR} proteins")
        elif hi_c < PAPER_FLOOR:
            v = (f"NOT REPRODUCED: the whole interval is below {PAPER_FLOOR}; our floor is "
                 f"lower than the authors' remark")
        else:
            v = (f"CANNOT BE TOLD APART from {PAPER_FLOOR}: the interval spans it")
    else:
        v = "PROVISIONAL (not all 3 seeds present)"
    print(f"\nTHE FLOOR: {RAND} on its own")
    print(f"  {fm * n:.1f} proteins ({100 * fm:.2f}% of {n}), "
          f"95% CI [{lo_c:.1f}, {hi_c:.1f}] proteins = [{100 * flo:.2f}, {100 * fhi:.2f}]%")
    print(f"  the authors' remark about their own ablation: over {PAPER_FLOOR} proteins")
    print(f"  verdict (our reading): {v}")
    print(f"  descriptive: {100 * floor_mean / base_mean:.1f}% of {BASE}'s {base_mean:.1f}, "
          f"{100 * floor_mean / nma_count:.1f}% of the published NMA's {nma_count}")

    # --- THE DROP: what the embedding is worth ---------------------------------------
    dm, dlo, dhi = boot([x - y for x, y in zip(r[RAND], r[BASE])], rng)
    if complete:
        dv = ("DIFFERS, the random input scores lower (interval excludes 0, below)" if dhi < 0
              else "DIFFERS, the random input scores higher (interval excludes 0, above)" if dlo > 0
              else "NO DIFFERENCE (interval includes 0)")
    else:
        dv = "PROVISIONAL (not all 3 seeds present)"
    print(f"\nTHE DROP: {RAND} minus {BASE} (what the pLM embedding is worth)")
    print(f"  difference {fmt_ci(dm, dlo, dhi, n)}")
    print(f"  verdict: {dv}")

    # --- descriptive: against NMA ------------------------------------------------------
    nma_rate = [1.0 if nma.get(p, 9) < LINE else 0.0 for p in prots]
    am, alo, ahi = boot([x - y for x, y in zip(r[RAND], nma_rate)], rng)
    print(f"\nagainst the published NMA (descriptive, NMA is one run, not 3 seeds)")
    print(f"  {RAND} minus NMA: {fmt_ci(am, alo, ahi, n)}")

    # --- the floor should be flat across similarity groups ------------------------------
    bins = [(0, 0.5, "TM below 0.5"), (0.5, 0.7, "0.5 to 0.7"), (0.7, 0.9, "0.7 to 0.9"),
            (0.9, 1.01, "0.9 and above")]
    print("\nsuccesses by closest training TM-score (mean over the seeds present).")
    print("The floor should be roughly flat as a RATE if it comes from length and coverage")
    print("alone; a rise with TM would mean the random arm still exploits relatives.")
    print(f"{'group':14s} {'n':>5s} " + " ".join(f"{a:>10s}" for a in ARMS)
          + f" {'NMA':>7s} {'rand rate':>10s}")
    for lo_, hi_, lab in bins:
        idx = [i for i, p in enumerate(prots) if p in tm and lo_ <= tm[p] < hi_]
        nm = sum(nma.get(prots[i], 9) < LINE for i in idx)
        rr = sum(r[RAND][i] for i in idx) / len(idx) if idx else float("nan")
        print(f"{lab:14s} {len(idx):5d} "
              + " ".join(f"{sum(r[a][i] for i in idx):10.1f}" for a in ARMS)
              + f" {nm:7d} {100 * rr:9.1f}%")
    miss = sum(p not in tm for p in prots)
    if miss:
        print(f"(no TM value for {miss} proteins)")


if __name__ == "__main__":
    main()

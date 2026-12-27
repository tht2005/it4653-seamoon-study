"""Experiment 4 scorer: the rules of exp34/PLAN.md ("Rules, fixed now"), on the 1,121 test proteins.

Success = error below 0.6. Per protein, a model's success is averaged over the seeds present
(so it is 0, 1/3, 2/3 or 1 with 3 seeds), and the statistic is the mean over proteins of the
paired difference. The interval is a 95% percentile bootstrap that resamples proteins
(10,000 draws, fixed seed), keeping each protein's pairing across arms and seeds.

Comparisons:
  pass        gated_full against the best single mode of the 3 softest (10 A, no rotation; 289)
  restriction gated_full against free_full (the same network without the projection)
  dependence  SeaMoon's drop (base_full - base_seqp) minus the gated model's drop
              (gated_full - gated_seqp); positive = the gated model depends less on relatives;
              plus counts by closest training TM-score (the four similarity groups)
  gate        gated_full against plain_full (the same network, gate off, projection on): how
              much of the result is the gate rather than the restriction to the 20 modes
  embedding   gated_full against gated_rand_full (the same restricted model on experiment 2's
              random matrices): what the pLM embedding is worth inside the restricted model,
              the number to set beside experiment 2's -290.7 proteins for SeaMoon itself
  published   gated_full against the PUBLISHED normal mode analysis (the authors' per-protein
              file, 303 successes), not our own baseline. Added on 27 December 2026, after every
              run was in: no rule was fixed for it before the runs, so it prints an interval and
              NO verdict. It is drawn last from the bootstrap stream, so no line above it moves.

A verdict is printed only when all 3 seeds of every arm used are present; otherwise PROVISIONAL.
Pure Python (no numpy). Reads small CSV files only.
Usage: python3 -I score_exp4.py <exp34/results dir> <seamoon utils dir> <ceiling csv rc10>
"""
import csv
import os
import random
import sys

LINE = 0.6
SEEDS = (8, 9, 10)
B = 10000
RNG_SEED = 0


def rows(p):
    with open(p, newline="") as f:
        return list(csv.DictReader(f))


def mode_run(res, name, seed):
    p = os.path.join(res, f"{name}_s{seed}_test_eval.csv")
    return {r["protein"]: float(r["nsse_min"]) for r in rows(p)} if os.path.exists(p) else None


def seamoon_run(res, name, seed):
    p = os.path.join(res, f"eval_{name}_s{seed}_per_protein.csv")
    return {r["protein"]: float(r["run_best_nsse"]) for r in rows(p)} if os.path.exists(p) else None


def arm(res, name, loader):
    runs = {s: loader(res, name, s) for s in SEEDS}
    runs = {s: r for s, r in runs.items() if r is not None}
    return runs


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
    res, utils, ceil = sys.argv[1:4]
    single3 = {r["protein"]: float(r["single_min"]) for r in rows(ceil) if r["k"] == "3"}
    prots = sorted(single3)
    n = len(prots)
    nma = {}
    for r in rows(os.path.join(utils, "results", "nolb_hopma.csv")):
        nma[r["prot"]] = min(nma.get(r["prot"], 9.0), float(r["err"]))
    tm = {r["id_ligne"]: float(r["valeur_max"])
          for r in rows(os.path.join(utils, "splits", "struct_sim_max_train_test.csv"))}

    arms = {
        "gated_full": arm(res, "gated_full", mode_run),
        "gated_seqp": arm(res, "gated_seqp", mode_run),
        "free_full": arm(res, "free_full", mode_run),
        "plain_full": arm(res, "plain_full", mode_run),
        "gated_rand_full": arm(res, "gated_rand_full", mode_run),
        "base_full": arm(res, "base_full", seamoon_run),
        "base_seqp": arm(res, "base_seqp", seamoon_run),
    }
    for a, runs in arms.items():
        for s, r in runs.items():
            if sorted(r) != prots:
                sys.exit(f"{a} seed {s}: protein set differs from the ceiling table ({len(r)} vs {n})")
    ref = [float(single3[p] < LINE) for p in prots]
    print(f"test proteins {n}; best single mode of 3 (10 A): {int(sum(ref))}; "
          f"published NMA: {sum(nma.get(p, 9) < LINE for p in prots)}")
    print("seeds present: " + "; ".join(f"{a} {sorted(r)}" for a, r in arms.items()))
    print("successes per seed: " + "; ".join(
        f"{a} " + "/".join(str(sum(r[s][p] < LINE for p in prots)) for s in sorted(r))
        for a, r in arms.items() if r))

    rng = random.Random(RNG_SEED)

    def compare(title, need, diff):
        if any(not arms[a] for a in need):
            print(f"\n{title}: not available (missing {[a for a in need if not arms[a]]})")
            return
        complete = all(len(arms[a]) == len(SEEDS) for a in need)
        m, lo, hi = boot(diff, rng)
        if complete:
            v = "YES (interval excludes 0, above)" if lo > 0 else (
                "NO (interval excludes 0, below)" if hi < 0 else "NO (interval includes 0)")
        else:
            v = "PROVISIONAL (not all 3 seeds present)"
        print(f"\n{title}\n  difference {fmt_ci(m, lo, hi, n)}\n  verdict: {v}")

    if arms["gated_full"]:
        g = rate(arms["gated_full"], prots)
        compare("PASS: gated_full minus best single mode of the 3 softest",
                ["gated_full"], [a - b for a, b in zip(g, ref)])
        if arms["free_full"]:
            f = rate(arms["free_full"], prots)
            compare("RESTRICTION HELPS: gated_full minus free_full",
                    ["gated_full", "free_full"], [a - b for a, b in zip(g, f)])
        # tier 2: how much of the result is the gate, and what the embedding is worth inside
        # the restricted model. Each uses only the seeds its two arms share.
        for other, title in (
                ("plain_full",
                 "GATE IS WORTH IT: gated_full minus plain_full (gate off, projection on)"),
                ("gated_rand_full",
                 "EMBEDDING INSIDE THE RESTRICTION: gated_full minus gated_rand_full "
                 "(the same model on experiment 2's random matrices)")):
            if not arms[other]:
                print(f"\n{title}: not available (missing ['{other}'])")
                continue
            common = sorted(set(arms["gated_full"]) & set(arms[other]))
            if not common:
                print(f"\n{title}: gated_full and {other} share no seed")
                continue
            gg = rate({s: arms["gated_full"][s] for s in common}, prots)
            oo = rate({s: arms[other][s] for s in common}, prots)
            print(f"\n{other}: compared over seeds {common}")
            compare(title, ["gated_full", other], [a - b for a, b in zip(gg, oo)])

    need = ["gated_full", "gated_seqp", "base_full", "base_seqp"]
    if all(arms[a] for a in need):
        # each drop uses only the seeds its two arms share, so a drop is never across seeds
        r = {}
        for full, pr in (("gated_full", "gated_seqp"), ("base_full", "base_seqp")):
            common = sorted(set(arms[full]) & set(arms[pr]))
            if not common:
                print(f"\nDEPENDENCE: {full} and {pr} share no seed")
                return
            print(f"\n{full}/{pr}: drop over seeds {common}")
            for a in (full, pr):
                r[a] = rate({s: arms[a][s] for s in common}, prots)
        dg = [x - y for x, y in zip(r["gated_full"], r["gated_seqp"])]
        ds = [x - y for x, y in zip(r["base_full"], r["base_seqp"])]
        print(f"\ndrop full to pruned: gated {sum(dg):.1f} proteins, SeaMoon {sum(ds):.1f} proteins")
        compare("DEPENDENCE: SeaMoon's drop minus the gated model's drop (positive = gated depends less)",
                need, [s - g for s, g in zip(ds, dg)])
        bins = [(0, 0.5, "TM below 0.5"), (0.5, 0.7, "0.5 to 0.7"), (0.7, 0.9, "0.7 to 0.9"),
                (0.9, 1.01, "0.9 and above")]
        print("\nsuccesses by closest training TM-score (mean over the seeds each pair shares)")
        print(f"{'group':14s} {'n':>5s} " + " ".join(f"{a:>11s}" for a in need))
        for lo_, hi_, lab in bins:
            idx = [i for i, p in enumerate(prots) if p in tm and lo_ <= tm[p] < hi_]
            print(f"{lab:14s} {len(idx):5d} " + " ".join(f"{sum(r[a][i] for i in idx):11.1f}" for a in need))
        miss = sum(p not in tm for p in prots)
        if miss:
            print(f"(no TM value for {miss} proteins)")
    else:
        print(f"\nDEPENDENCE: not available (missing {[a for a in need if not arms[a]]})")

    # Descriptive, and last in the stream (see the docstring): against the published NMA.
    if arms["gated_full"]:
        g = rate(arms["gated_full"], prots)
        pub = [float(nma.get(p, 9.0) < LINE) for p in prots]
        d = [a - b for a, b in zip(g, pub)]
        print(f"\nDESCRIPTIVE (added after every run was in; no rule was fixed before the runs, "
              f"so no verdict):\ngated_full minus the published NMA ({int(sum(pub))})")
        m, lo, hi = boot(d, rng)
        print(f"  difference {fmt_ci(m, lo, hi, n)}")
        print(f"  the interval {'excludes' if lo > 0 or hi < 0 else 'includes'} 0")
        print("  per seed: " + ", ".join(
            f"seed {s} {sum(arms['gated_full'][s][p] < LINE for p in prots) - int(sum(pub)):+d}"
            for s in sorted(arms["gated_full"])))
        for lo_, hi_, lab in ((0, 0.7, "closest training TM-score below 0.7"),
                              (0.7, 1.01, "closest training TM-score 0.7 and above")):
            idx = [i for i, p in enumerate(prots) if p in tm and lo_ <= tm[p] < hi_]
            m, lo, hi = boot([d[i] for i in idx], rng)
            print(f"  {lab} ({len(idx)} proteins): difference {fmt_ci(m, lo, hi, len(idx))}")


if __name__ == "__main__":
    main()

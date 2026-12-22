"""What does SeaMoon's "best of 3 predictions against 3 true motions" actually buy?

Every count in this study, ours and the paper's, comes from a 3 x 3 match: the network emits
three motions, the data gives up to three true ones, and a protein succeeds when the best of
the nine pairings has an error below 0.6. That rule is the paper's and we kept it, but it is
worth knowing how much of the headline count rests on it. This reads the stored 3 x 3 error
matrices and asks three things, with no model re-run and no GPU:

  1. how many proteins ONE predicted motion would reach, against the best of three;
  2. whether the three predictions succeed on the SAME proteins (near-duplicates, so the
     freedom is cosmetic) or on DIFFERENT ones (genuinely complementary);
  3. which of the three TRUE motions the winning pairing lands on, since the freedom to pick
     among the truths is the other half of the rule.

Pure Python, reads the small per-protein CSVs only.
Usage: python3 -I score_best_of_three.py <exp34/results dir> [arm ...]
"""
import csv
import os
import sys

LINE = 0.6
SEEDS = (8, 9, 10)
DEFAULT_ARMS = ("gated_full", "gated_seqp", "free_full", "plain_full", "gated_rand_full")


def matrices(path):
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            yield r["protein"], [[float(r[f"pred{j}_truth{t}"]) for t in range(3)]
                                 for j in range(3)]


def main():
    res = sys.argv[1] if len(sys.argv) > 1 else "exp34/results"
    arms = sys.argv[2:] or list(DEFAULT_ARMS)
    print("What the 3 x 3 best-match buys, on the 1,121 test proteins")
    print(f"success = best of the 9 pairings below {LINE}; nothing is re-run\n")
    for arm in arms:
        head = False
        for seed in SEEDS:
            p = os.path.join(res, f"{arm}_s{seed}_test_eval.csv")
            if not os.path.exists(p):
                continue
            if not head:
                print(f"== {arm}")
                print(f"{'seed':>4s} {'one motion':>11s} {'best of 3':>10s} {'gain':>7s} "
                      f"{'each alone':>18s} {'all three':>10s} {'Jaccard':>22s} "
                      f"{'lands on truth 1/2/3':>22s}")
                head = True
            S = [set(), set(), set()]
            win_j = [0, 0, 0]
            win_t = [0, 0, 0]
            n = 0
            for name, e in matrices(p):
                n += 1
                for j in range(3):
                    if min(e[j]) < LINE:
                        S[j].add(name)
                best = min((e[j][t], j, t) for j in range(3) for t in range(3))
                if best[0] < LINE:
                    win_j[best[1]] += 1
                    win_t[best[2]] += 1
            union = len(S[0] | S[1] | S[2])
            tri = len(S[0] & S[1] & S[2])
            jac = [len(S[a] & S[b]) / max(len(S[a] | S[b]), 1) for a, b in ((0, 1), (0, 2), (1, 2))]
            sizes = [len(x) for x in S]
            print(f"{seed:4d} {sizes[0]:11d} {union:10d} {union - sizes[0]:+7d} "
                  f"{str(sizes):>18s} {tri:10d} "
                  f"{'/'.join(f'{x:.2f}' for x in jac):>22s} "
                  f"{'/'.join(str(x) for x in win_t):>22s}")
        if head:
            print(f"     (of {n} test proteins; 'each alone' is how many each single predicted "
                  f"motion reaches,\n      'all three' how many all three reach, and the "
                  f"Jaccard figures how much those sets overlap)\n")


if __name__ == "__main__":
    main()

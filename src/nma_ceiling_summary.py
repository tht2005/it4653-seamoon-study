"""Tables from the ceiling check (explore/nma_ceiling.py), all on the 1,121 test proteins.
Success = error below 0.6, SeaMoon's line. Reads small CSV files only.
Usage: python3 -I nma_ceiling_summary.py <ceiling csv> <seamoon utils dir> <our compare_5ref.csv>
"""
import csv
import sys
from collections import defaultdict

ceil_csv, utils, ours_csv = sys.argv[1:4]
LINE = 0.6
MEAS = ["comb_min", "comb_gt1", "single_min", "single_rot", "rand_min", "stiff_min"]


def rows(p):
    with open(p, newline="") as f:
        return list(csv.DictReader(f))


c = defaultdict(dict)
meta = {}
for r in rows(ceil_csv):
    c[r["protein"]][int(r["k"])] = {m: float(r[m]) for m in MEAS}
    meta[r["protein"]] = r
prots = sorted(c)
ks = sorted(next(iter(c.values())))
n = len(prots)
print(f"proteins {n}; residues median {sorted(int(meta[p]['n_res']) for p in prots)[n // 2]}; "
      f"with fewer than 3 true motions {sum(int(meta[p]['n_gt']) < 3 for p in prots)}; "
      f"with extra zero-energy modes {sum(int(meta[p]['extra_zero_modes']) > 0 for p in prots)}; "
      f"largest rigid share of a true motion {max(float(meta[p]['gt_rigid_share_max']) for p in prots):.1e}")

if "gt1_share_inside_space" in meta[prots[0]]:
    sh = sorted(float(meta[p]["gt1_share_inside_space"]) for p in prots)
    shm = sorted(float(meta[p]["gt_share_inside_space_min"]) for p in prots)
    nm = sorted(int(meta[p]["n_modes"]) for p in prots)
    print(f"modes in the space: median {nm[n // 2]}; share of the largest true motion inside the space: "
          f"median {sh[n // 2]:.3f}, 10th percentile {sh[n // 10]:.3f}, lowest {sh[0]:.3f}; "
          f"lowest of the 3 motions: median {shm[n // 2]:.3f}; proteins with a chain break "
          f"{sum(int(meta[p]['n_dist_constraints']) < int(meta[p]['n_res']) - 1 for p in prots) if int(meta[prots[0]]['n_dist_constraints']) else 'n/a'}")

print("\n-- successes out of", n, "by number of softest modes k")
print(f"{'k':>4s} " + " ".join(f"{m:>16s}" for m in MEAS))
for k in ks:
    out = []
    for m in MEAS:
        s = sum(c[p][k][m] < LINE for p in prots)
        out.append(f"{s:5d} ({100 * s / n:5.1f}%)")
    print(f"{k:4d} " + "   ".join(out))

print("\n-- median error by k")
for k in ks:
    print(f"{k:4d} " + " ".join(f"{sorted(c[p][k][m] for p in prots)[n // 2]:16.3f}" for m in MEAS))


def best(p):
    d = {}
    with open(p, newline="") as f:
        for r in csv.DictReader(f):
            d[r["prot"]] = min(d.get(r["prot"], 9.0), float(r["err"]))
    return d


nma_pub = best(f"{utils}/results/nolb_hopma.csv")
sm = {r["protein"]: float(r["ours_best_nsse"]) for r in rows(ours_csv)}
tm = {}
with open(f"{utils}/splits/struct_sim_max_train_test.csv", newline="") as f:
    for r in list(csv.reader(f))[1:]:
        tm[r[0]] = float(r[2])
print(f"\npublished NMA successes {sum(v < LINE for v in nma_pub.values())}; "
      f"SeaMoon (our evaluation, five-reference) {sum(v < LINE for v in sm.values())}; "
      f"TM values for {sum(p in tm for p in prots)} proteins")
for k in (3,):
    a = {p for p in prots if c[p][k]["single_min"] < LINE}
    b = {p for p in prots if nma_pub.get(p, 9) < LINE}
    print(f"our best single mode of 3 (no rotation) {len(a)}, published NMA {len(b)}, both {len(a & b)}")

BINS = [(0, 0.5, "below 0.5"), (0.5, 0.7, "0.5 to 0.7"), (0.7, 0.9, "0.7 to 0.9"), (0.9, 1.01, "0.9 and above")]
print("\n-- by closest training TM-score: successes (%)")
kk = [k for k in (3, 5, 10, 20) if k in ks]
print(f"{'bin':14s} {'n':>4s} {'SeaMoon':>8s} {'NMA pub':>8s} " +
      " ".join(f"{'comb k=' + str(k):>10s}" for k in kk) + f" {'rand k=20':>10s}")
for lo, hi, lab in BINS + [(0, 1.01, "all")]:
    g = [p for p in prots if lo <= tm[p] < hi]
    pc = lambda s: f"{100 * s / len(g):7.1f}%"
    print(f"{lab:14s} {len(g):4d} {pc(sum(sm[p] < LINE for p in g))} {pc(sum(nma_pub.get(p, 9) < LINE for p in g))} " +
          " ".join(f"{pc(sum(c[p][k]['comb_min'] < LINE for p in g)):>10s}" for k in kk) +
          f" {pc(sum(c[p][20]['rand_min'] < LINE for p in g)):>10s}")

print("\n-- SeaMoon outcome against the k=10 combination ceiling")
k = 10
for lab, cond in (("SeaMoon succeeds", lambda p: sm[p] < LINE), ("SeaMoon fails", lambda p: sm[p] >= LINE)):
    g = [p for p in prots if cond(p)]
    s = sum(c[p][k]["comb_min"] < LINE for p in g)
    print(f"{lab:18s} {len(g):5d} proteins; inside the ceiling {s} ({100 * s / len(g):.1f}%)")

print("\n-- by protein length: k=10 combination ceiling and the random control")
for lo, hi in ((0, 100), (100, 200), (200, 400), (400, 2000)):
    g = [p for p in prots if lo <= int(meta[p]["n_res"]) < hi]
    print(f"{lo:4d} to {hi:4d} residues: {len(g):4d} proteins; ceiling "
          f"{100 * sum(c[p][10]['comb_min'] < LINE for p in g) / len(g):5.1f}%; random k=10 "
          f"{100 * sum(c[p][10]['rand_min'] < LINE for p in g) / len(g):5.1f}%; random k=100 "
          f"{100 * sum(c[p][100]['rand_min'] < LINE for p in g) / len(g):5.1f}%")

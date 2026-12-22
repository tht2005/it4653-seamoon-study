"""Step 0.1 of exp34/PLAN.md: table of the spring-cutoff sweep and the cutoff the fixed rule picks.

Reads the per-protein CSVs that explore/nma_ceiling.py wrote for the validation proteins, one
per cutoff (nma_ceiling_val_rc<RC>.csv). Success = error below 0.6, SeaMoon's line.

Rule (fixed before the run, exp34/scripts/nma_ceiling_val.sh): the score of a cutoff is the
number of proteins whose best mix of the 20 softest modes succeeds (comb_min at k = 20). The
highest score wins; among cutoffs within TIE proteins of it, the one with the fewest proteins
that have extra zero-energy modes wins.

Usage: python3 -I cutoff_sweep_summary.py <dir with the CSVs> [out json]
"""
import csv
import glob
import json
import os
import re
import sys

LINE = 0.6
K_RULE = 20
TIE = 11  # 1% of 1,099
COLS = ("comb_min", "single_min", "single_rot", "rand_min")


def load(path):
    per_k = {}
    zero = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            per_k.setdefault(int(r["k"]), {})[r["protein"]] = {c: float(r[c]) for c in COLS}
            zero[r["protein"]] = int(r["extra_zero_modes"])
    return per_k, zero


def main():
    d = sys.argv[1]
    files = {}
    for p in glob.glob(os.path.join(d, "nma_ceiling_val_rc*.csv")):
        m = re.search(r"_rc(\d+)\.csv$", p)
        files[int(m.group(1))] = p
    assert files, "no nma_ceiling_val_rc*.csv in " + d
    table = {}
    names = None
    for rc in sorted(files):
        per_k, zero = load(files[rc])
        prots = sorted(zero)
        if names is None:
            names = prots
        assert prots == names, f"cutoff {rc}: protein set differs"
        row = {"n": len(prots), "zero_mode_proteins": sum(v > 0 for v in zero.values())}
        for k in sorted(per_k):
            assert len(per_k[k]) == len(prots), (rc, k)
            for c in COLS:
                row[f"{c}_k{k}"] = sum(per_k[k][p][c] < LINE for p in prots)
        errs = sorted(per_k[K_RULE][p]["comb_min"] for p in prots)
        row["median_err_k20"] = errs[len(errs) // 2]
        table[rc] = row
    n = len(names)
    print(f"validation proteins {n}; success line {LINE}")
    print(f"{'cutoff':>6s} {'mix k=20':>14s} {'mix k=10':>10s} {'mix k=3':>9s} {'best single of 3':>17s} "
          f"{'same, rotated':>14s} {'random k=20':>12s} {'zero-mode proteins':>19s} {'median err k=20':>16s}")
    for rc, r in table.items():
        print(f"{rc:6d} {r['comb_min_k20']:6d} ({100 * r['comb_min_k20'] / n:4.1f}%) {r['comb_min_k10']:10d} "
              f"{r['comb_min_k3']:9d} {r['single_min_k3']:17d} {r['single_rot_k3']:14d} "
              f"{r['rand_min_k20']:12d} {r['zero_mode_proteins']:19d} {r['median_err_k20']:16.3f}")
    top = max(r["comb_min_k20"] for r in table.values())
    tied = [rc for rc, r in table.items() if top - r["comb_min_k20"] <= TIE]
    pick = min(tied, key=lambda rc: (table[rc]["zero_mode_proteins"], -table[rc]["comb_min_k20"]))
    print(f"\nhighest score {top}; cutoffs within {TIE} proteins of it: {tied}; picked cutoff: {pick}")
    if len(sys.argv) > 2:
        with open(sys.argv[2], "w") as f:
            json.dump({"n": n, "line": LINE, "k_rule": K_RULE, "tie": TIE, "table": table,
                       "tied": tied, "picked_cutoff": pick}, f, indent=1)


if __name__ == "__main__":
    main()

"""Compare per-protein NSSE between two evaluations of the same weights.
Thresholds fixed before the MI250 run (17 December):
  identical success count within +-1 of 1121; max |delta| <= 1e-3; mean |delta| <= 1e-5.
Usage: python3 -I compare_parity.py <h100.csv> <mi250.csv>
"""
import csv, sys, statistics

def load(p):
    with open(p, newline="") as f:
        return {r["protein"]: float(r["run_best_nsse"]) for r in csv.DictReader(f)}

a, b = load(sys.argv[1]), load(sys.argv[2])
common = sorted(set(a) & set(b))
print(f"proteins: h100 {len(a)}, mi250 {len(b)}, common {len(common)}")
assert common, "no common proteins"
d = [abs(a[n] - b[n]) for n in common]
sa = sum(1 for n in common if a[n] < 0.6)
sb = sum(1 for n in common if b[n] < 0.6)
mx, mean = max(d), statistics.fmean(d)
med = statistics.median(d)
flips = [n for n in common if (a[n] < 0.6) != (b[n] < 0.6)]
print(f"successes: h100 {sa}, mi250 {sb}, difference {sb - sa}")
print(f"|delta| max {mx:.3e}  mean {mean:.3e}  median {med:.3e}")
print(f"proteins whose success flips: {len(flips)}{' ' + ', '.join(flips[:8]) if flips else ''}")
worst = sorted(common, key=lambda n: -abs(a[n] - b[n]))[:5]
for n in worst:
    print(f"  worst {n}: h100 {a[n]:.6f}  mi250 {b[n]:.6f}  delta {a[n]-b[n]:+.3e}")
ok_cnt, ok_mx, ok_mean = abs(sb - sa) <= 1, mx <= 1e-3, mean <= 1e-5
print(f"\nsuccess count within 1: {'PASS' if ok_cnt else 'FAIL'}")
print(f"max |delta| <= 1e-3:     {'PASS' if ok_mx else 'FAIL'}")
print(f"mean |delta| <= 1e-5:    {'PASS' if ok_mean else 'FAIL'}")
print("VERDICT:", "PARITY OK" if (ok_cnt and ok_mx and ok_mean) else "PARITY FAILED")
sys.exit(0 if (ok_cnt and ok_mx and ok_mean) else 1)

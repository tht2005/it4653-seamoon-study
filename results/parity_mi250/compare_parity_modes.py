"""Compare two evaluations of the SAME mode-model weights (experiment 4), per protein, and
the first epochs of two trainings of the same config.

Sibling of compare_parity.py, which does the same for SeaMoon's own runs; the only differences
are the column (`nsse_min`, written by train_modes.py eval, against `run_best_nsse` written by
eval_run.py) and the training part, which reads the two log.jsonl files instead of event files.

Thresholds, fixed before the MI250 mode-model run (22 December), the same as the 17 December
check: test success count within 1 of 1,121; max per-protein |delta| <= 1e-3; mean |delta| <=
1e-5; per-epoch training and validation loss within 2% relative over 5 epochs.

Usage: python3 -I compare_parity_modes.py eval <h100 test_eval.csv> <mi250 test_eval.csv>
       python3 -I compare_parity_modes.py train <h100 log.jsonl> <mi250 log.jsonl> [epochs]
"""
import csv
import json
import statistics
import sys


def load_eval(p):
    with open(p, newline="") as f:
        return {r["protein"]: float(r["nsse_min"]) for r in csv.DictReader(f)}


def eval_part(pa, pb):
    a, b = load_eval(pa), load_eval(pb)
    common = sorted(set(a) & set(b))
    print(f"proteins: h100 {len(a)}, mi250 {len(b)}, common {len(common)}")
    assert common, "no common proteins"
    d = [abs(a[n] - b[n]) for n in common]
    sa = sum(1 for n in common if a[n] < 0.6)
    sb = sum(1 for n in common if b[n] < 0.6)
    mx, mean, med = max(d), statistics.fmean(d), statistics.median(d)
    flips = [n for n in common if (a[n] < 0.6) != (b[n] < 0.6)]
    print(f"successes: h100 {sa}, mi250 {sb}, difference {sb - sa}")
    print(f"|delta| max {mx:.3e}  mean {mean:.3e}  median {med:.3e}")
    print(f"proteins whose success flips: {len(flips)}"
          f"{' ' + ', '.join(flips[:8]) if flips else ''}")
    for n in sorted(common, key=lambda n: -abs(a[n] - b[n]))[:5]:
        print(f"  worst {n}: h100 {a[n]:.6f}  mi250 {b[n]:.6f}  delta {a[n] - b[n]:+.3e}")
    ok_cnt, ok_mx, ok_mean = abs(sb - sa) <= 1, mx <= 1e-3, mean <= 1e-5
    print(f"\nsuccess count within 1: {'PASS' if ok_cnt else 'FAIL'}")
    print(f"max |delta| <= 1e-3:     {'PASS' if ok_mx else 'FAIL'}")
    print(f"mean |delta| <= 1e-5:    {'PASS' if ok_mean else 'FAIL'}")
    ok = ok_cnt and ok_mx and ok_mean
    print("VERDICT:", "PARITY OK" if ok else "PARITY FAILED")
    return ok


def load_log(p, k):
    out = []
    with open(p) as f:
        for line in f:
            r = json.loads(line)
            if r["epoch"] < k:
                out.append(r)
    return sorted(out, key=lambda r: r["epoch"])


def train_part(pa, pb, k):
    a, b = load_log(pa, k), load_log(pb, k)
    n = min(len(a), len(b))
    assert n, "no epochs in common"
    worst = 0.0
    for key, label in (("train_loss", "Training loss (modes)"),
                       ("val_loss", "Validation loss (modes)")):
        print(f"{label}    h100 / mi250 / relative")
        for i in range(n):
            x, y = a[i][key], b[i][key]
            rel = abs(x - y) / abs(x) if x else 0.0
            worst = max(worst, rel)
            print(f"  epoch {a[i]['epoch']}   {x:.6f}  {y:.6f}   {100 * rel:.3f}%")
    ok = worst <= 0.02
    print(f"worst relative difference {100 * worst:.3f}%  ->  "
          f"{'PASS' if ok else 'FAIL'} (threshold 2%)")
    print("Dropout is 0.8 and its masks come from the GPU RNG, so the two streams are not the "
          "same draw;\nexact equality is not expected.")
    return ok


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "eval":
        sys.exit(0 if eval_part(sys.argv[2], sys.argv[3]) else 1)
    elif what == "train":
        kk = int(sys.argv[4]) if len(sys.argv) > 4 else 5
        sys.exit(0 if train_part(sys.argv[2], sys.argv[3], kk) else 1)
    raise SystemExit("first argument must be eval or train")

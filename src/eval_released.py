"""Step 4. Evaluate the two released ProstT5 weights on the 1,121 test proteins and compare
each protein's best NSSE (min over 3 predictions x 3 ground-truth motions, as eval.py counts
a success) with the published best error (utils/results/t5_test_3v3_{5ref,1ref}.csv).
Usage: python -I eval_released.py <seamoon code> <data dir> <test list> <output dir>
Pass rule (fixed in the plan before the run): our success count equals the published one
(452 and 439) and no protein changes side of 0.6; a protein that changes side with
|difference| < 0.001 counts as numerical and is listed.
"""
import csv
import json
import os
import sys
import time

root, data, lst, out = (os.path.abspath(x) for x in sys.argv[1:5])
sys.path.insert(0, root)
import torch  # noqa: E402
from seamoon.eval.eval import evaluate  # noqa: E402

RUNS = [
    ("5ref", "weights/ProstT5_5ref_2024-06-18_22-46-27/best_model_epoch_257.pt", "t5_test_3v3_5ref", 452),
    ("1ref", "weights/ProstT5_2024-06-18_13-34-36/best_model_epoch_365.pt", "t5_test_3v3_1ref", 439),
]
cfg = f"{root}/weights/config_ProstT5.json"
names = [x.strip() for x in open(lst) if x.strip()]
summary = {"torch": torch.__version__, "device": torch.cuda.get_device_name(0), "n_test": len(names)}
os.makedirs(out, exist_ok=True)
for tag, weights, pub_file, pub_expected in RUNS:
    t0 = time.time()
    evaluate(f"{root}/{weights}", cfg, lst, data, out, batch_size=1, torque_mode=False,
             infer_only=False, device="cuda")
    wall = time.time() - t0
    pub = {}
    with open(f"{root}/utils/results/{pub_file}.csv", newline="") as f:
        for r in csv.DictReader(f):
            pub[r["prot"]] = min(pub.get(r["prot"], 9.0), float(r["err"]))
    model_dir = f"{out}/{weights.split('/')[-2]}"
    rows, flips, worst = [], [], 0.0
    for n in names:
        with open(f"{model_dir}/{n}_losses.csv", newline="") as f:
            mine = min(float(x) for r in list(csv.reader(f))[1:] for x in r[1:])
        d = mine - pub[n]
        worst = max(worst, abs(d))
        rows.append((n, mine, pub[n], d))
        if (mine < 0.6) != (pub[n] < 0.6):
            flips.append((n, mine, pub[n], d))
    with open(f"{out}/compare_{tag}.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["protein", "ours_best_nsse", "published_best_nsse", "difference"])
        for n, m, p, d in rows:
            w.writerow([n, f"{m:.7f}", f"{p:.7f}", f"{d:+.3e}"])
    ours = sum(m < 0.6 for _, m, _, _ in rows)
    pubn = sum(p < 0.6 for _, _, p, _ in rows)
    numerical = [x for x in flips if abs(x[3]) < 0.001]
    other = [x for x in flips if abs(x[3]) >= 0.001]
    big = sorted(rows, key=lambda r: -abs(r[3]))[:10]
    res = {
        "weights": weights, "successes_ours": ours, "successes_published_csv": pubn,
        "successes_expected": pub_expected, "max_abs_difference": worst,
        "n_abs_difference_over_1e-3": sum(abs(r[3]) >= 1e-3 for r in rows),
        "side_changes_numerical": numerical, "side_changes_other": other,
        "largest_differences": big, "wall_seconds": wall,
        "pass": ours == pub_expected and not other,
    }
    summary[tag] = res
    print(f"\n{tag}: ours {ours}, published {pubn} (expected {pub_expected}), "
          f"max |diff| {worst:.2e}, side changes {len(numerical)} numerical / {len(other)} other, "
          f"wall {wall:.0f} s -> {'PASS' if res['pass'] else 'FAIL'}")
    for x in flips:
        print("   side change:", x)
summary["peak_gpu_mem_allocated_GB"] = torch.cuda.max_memory_allocated() / 1e9
with open(f"{out}/eval_summary.json", "w") as f:
    json.dump(summary, f, indent=1)
print("EVAL DONE")

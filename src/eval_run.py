"""Evaluate a finished training run of experiments 1 or 3 on the 1,121 test proteins, the way
weekone/scripts/eval_released.py evaluated the released weights (SeaMoon's own evaluate,
batch 1, no torque mode), under a GPU memory limit.

Each protein's best NSSE is the min over 3 predictions x 3 ground-truth motions; a success is
a best NSSE below 0.6. The run is compared protein by protein with our evaluation of the
released five-reference weights (results/compare_5ref.csv, column ours_best_nsse: 449 successes).

Usage: python -I eval_run.py <seamoon code> <run dir> <data dir> <test list> <released compare csv> <cap GB>
Uses the single best_model_epoch_*.pt under <run dir>/weights/ and the run's cfg.json.
Writes <run dir>/eval/ (evaluate's per-protein files), <run dir>/eval/per_protein.csv and
<run dir>/eval/eval_summary.json.
"""
import csv
import glob
import json
import os
import sys
import time

root, run, data, lst, ref_csv = (os.path.abspath(x) for x in sys.argv[1:6])
cap = float(sys.argv[6])
sys.path.insert(0, root)
import torch  # noqa: E402

torch.cuda.set_per_process_memory_fraction(cap * 1e9 / torch.cuda.get_device_properties(0).total_memory, 0)
from seamoon.eval.eval import evaluate  # noqa: E402

# Experiment 2: a model trained on random matrices is scored on random matrices. The key
# comes from the run's own cfg.json, so no other run is affected.
_cfg = json.load(open(f"{run}/cfg.json"))
if _cfg.get("Data", {}).get("random_emb"):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import exp2_random_emb  # noqa: E402

    print("RANDOM INPUT", json.dumps(exp2_random_emb.install(
        _cfg["Data"].get("random_emb_stats", exp2_random_emb.DEFAULT_STATS),
        _cfg["Misc"]["seed"],
        cache_dir=_cfg["Data"].get("random_emb_cache"))))

w = glob.glob(f"{run}/weights/*/best_model_epoch_*.pt")
assert len(w) == 1, w
weights = w[0]
out = f"{run}/eval"
os.makedirs(out, exist_ok=True)
names = [x.strip() for x in open(lst) if x.strip()]
t0 = time.time()
evaluate(weights, f"{run}/cfg.json", lst, data, out, batch_size=1, torque_mode=False,
         infer_only=False, device="cuda")
wall = time.time() - t0
ref = {r["protein"]: float(r["ours_best_nsse"]) for r in csv.DictReader(open(ref_csv))}
model_dir = f"{out}/{os.path.basename(os.path.dirname(weights))}"
rows = []
for n in names:
    with open(f"{model_dir}/{n}_losses.csv", newline="") as f:
        mine = min(float(x) for r in list(csv.reader(f))[1:] for x in r[1:])
    rows.append((n, mine, ref[n]))
with open(f"{out}/per_protein.csv", "w", newline="") as f:
    wr = csv.writer(f)
    wr.writerow(["protein", "run_best_nsse", "released_best_nsse"])
    wr.writerows([(n, f"{m:.7f}", f"{r:.7f}") for n, m, r in rows])
s_run = sum(m < 0.6 for _, m, _ in rows)
s_ref = sum(r < 0.6 for _, _, r in rows)
res = {"run": run, "weights": weights, "n_test": len(rows), "successes": s_run,
       "successes_released": s_ref,
       "gained": sum(m < 0.6 <= r for _, m, r in rows), "lost": sum(r < 0.6 <= m for _, m, r in rows),
       "median_best_nsse": sorted(m for _, m, _ in rows)[len(rows) // 2],
       "median_best_nsse_released": sorted(r for _, _, r in rows)[len(rows) // 2],
       "wall_seconds": round(wall, 1), "cap_GB": cap,
       "peak_gpu_mem_allocated_GB": round(torch.cuda.max_memory_allocated() / 1e9, 2)}
json.dump(res, open(f"{out}/eval_summary.json", "w"), indent=1)
print("EVAL RESULT", json.dumps(res))

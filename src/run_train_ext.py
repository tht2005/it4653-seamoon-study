"""Training driver for experiments 1 to 3: SeaMoon's own train_loop, under a GPU memory limit,
with the elastic-energy penalty switched on by the config.

Extra config key, optional, under "Data":
  random_emb       true: train on random matrices instead of the embeddings (experiment 2;
                   see exp2_random_emb.py). Absent or false gives the released input path.
  random_emb_stats path of the per-channel statistics (default data/emb_channel_stats.pt)
  random_emb_cache folder of precomputed matrices for this seed (absent: draw them)

Extra config keys, all optional, under "Loss":
  coeff_elastic    weight of the stiffness term (default 0: the released loss)
  elastic_cutoff   spring cutoff in angstrom (default 10)
  elastic_monitor  true: record the validation stiffness of the predictions (no effect on training)

Run it from the run's own folder: train_loop writes weights/<run name>/ under the current
folder. Writes run_summary.json there.

Usage: python -I run_train_ext.py <seamoon code> <config json> <cap GB>
"""
import functools
import json
import os
import sys
import time

code, cfg_path, cap = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), float(sys.argv[3])
sys.path.insert(0, code)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import torch  # noqa: E402

total = torch.cuda.get_device_properties(0).total_memory
torch.cuda.set_per_process_memory_fraction(cap * 1e9 / total, 0)
import seamoon.training.train as train  # noqa: E402

cfg = json.load(open(cfg_path))
rand_emb = None
if cfg.get("Data", {}).get("random_emb"):  # experiment 2; absent for every other run
    import exp2_random_emb  # noqa: E402

    rand_emb = exp2_random_emb.install(
        cfg["Data"].get("random_emb_stats", exp2_random_emb.DEFAULT_STATS),
        cfg["Misc"]["seed"],
        cache_dir=cfg["Data"].get("random_emb_cache"))
    print("RANDOM INPUT", json.dumps(rand_emb))
loss_cfg = cfg["Loss"]
coeff = float(loss_cfg.get("coeff_elastic", 0.0))
monitor = bool(loss_cfg.get("elastic_monitor", False))
made = []
if coeff != 0.0 or monitor:
    from elastic_loss import ElasticLoss  # noqa: E402

    def make(*a, **k):
        made.append(ElasticLoss(*a, coeff_elastic=coeff, cutoff=float(loss_cfg.get("elastic_cutoff", 10.0)),
                                monitor=monitor, **k))
        return made[-1]

    train.CustomLoss = make
t0 = time.time()
train.train_loop(cfg_path)
out = {"config": cfg_path, "cap_GB": cap, "coeff_elastic": coeff, "elastic_monitor": monitor,
       "wall_seconds": round(time.time() - t0, 1), "device": torch.cuda.get_device_name(0),
       "peak_allocated_GB": round(torch.cuda.max_memory_allocated() / 1e9, 2),
       "peak_reserved_GB": round(torch.cuda.max_memory_reserved() / 1e9, 2)}
if rand_emb is not None:
    out["random_emb"] = rand_emb
if made:
    made[-1].flush()
    out["elastic_history"] = made[-1].history
json.dump(out, open("run_summary.json", "w"), indent=1)
print("TRAIN RESULT", json.dumps({k: v for k, v in out.items() if k != "elastic_history"}))

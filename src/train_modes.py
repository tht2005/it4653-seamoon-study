"""Experiment 4 of exp34/PLAN.md: train or evaluate the mode-mixing model (modes_model.py).

Training follows SeaMoon's protocol: Adam, learning rate and batch size from the config,
batches of similar length, the epoch with the lowest validation loss is kept. The process
sets its own GPU memory limit first.

Config (json): data, modes, train_list, val_list, out_dir, epochs, seed, cap_GB and optional
  batch_size (64), learning_rate (0.01), dropout (0.8), gate (false), project (true),
  num_workers (4) and, for the random-input arm of experiment 4,
  random_emb (false), random_emb_stats (absolute path of the per-channel statistics) and
  random_emb_cache (absolute folder of the precomputed matrices for this seed).

With random_emb the input is experiment 2's control, not a path of its own: exp2_random_emb
patches CustomDataset so every protein's embedding becomes a fixed random matrix with the real
per-channel mean and standard deviation, drawn from the sample's name and the run's seed and
read from that seed's cache. Both `train` and `eval` read the same config, so a model trained
on random matrices is never scored on real embeddings.
Writes <out_dir>/log.jsonl (one line per epoch), best.pt and summary.json.

Usage: python -I train_modes.py train <seamoon code> <config json>
       python -I train_modes.py eval  <seamoon code> <config json> <weights> <id list> <out csv>
"""
import csv
import json
import os
import sys
import time

mode, code, cfg_path = sys.argv[1], os.path.abspath(sys.argv[2]), os.path.abspath(sys.argv[3])
sys.path.insert(0, code)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import torch  # noqa: E402

cfg = json.load(open(cfg_path))
total = torch.cuda.get_device_properties(0).total_memory
torch.cuda.set_per_process_memory_fraction(float(cfg["cap_GB"]) * 1e9 / total, 0)
from seamoon.data.data_loader import NoisyLengthSampler  # noqa: E402
from seamoon.utils.seeding import set_seed  # noqa: E402

import modes_model as mm  # noqa: E402

BS = int(cfg.get("batch_size", 64))

# Experiment 4's random-input arm. Installed before any dataset is built, so the training, the
# validation and the test loaders all read the same random matrices; absent for every other run,
# and then neither script imports the module.
rand_emb = None
if cfg.get("random_emb"):
    import exp2_random_emb  # noqa: E402

    rand_emb = exp2_random_emb.install(
        cfg.get("random_emb_stats", exp2_random_emb.DEFAULT_STATS),
        cfg["seed"],
        cache_dir=cfg.get("random_emb_cache"))
    print("RANDOM INPUT", json.dumps(rand_emb), flush=True)


def loader(lst, train):
    ds = mm.ModesDataset(lst, cfg["data"], cfg["modes"], remix=train and bool(cfg.get("gate", False)),
                         random_emb=bool(cfg.get("random_emb", False)))
    sampler = NoisyLengthSampler(ds, BS, noise_std=1 if train else 0)
    return torch.utils.data.DataLoader(ds, batch_size=BS, shuffle=False, sampler=sampler, collate_fn=mm.collate,
                                       num_workers=int(cfg.get("num_workers", 4)) if train else 1)


def build():
    return mm.ModeMixer(dropout=float(cfg.get("dropout", 0.8)), gate=bool(cfg.get("gate", False)),
                        project=bool(cfg.get("project", True))).cuda()


def run(model, batch):
    emb, lengths = batch["emb"].cuda().float(), batch["seq_lengths"].cuda()
    ref = batch["ref"].cuda()
    ref = ref.reshape(ref.shape[0], -1, 3)
    truth, cov = mm.truth_tensor(batch["eigvects"].cuda()), batch["coverage"].cuda()
    x, _ = model(emb, lengths, ref, batch["modes"].cuda(), batch["mode_vals"].cuda())
    return x, truth, cov


def epoch(model, dl, opt=None):
    model.train() if opt is not None else model.eval()
    losses, best = [], []
    with torch.set_grad_enabled(opt is not None):
        for batch in dl:
            x, truth, cov = run(model, batch)
            loss = mm.frame_loss(x, truth, cov)
            if opt is not None:
                loss.mean().backward()
                opt.step()
                opt.zero_grad()
            losses += loss.detach().tolist()
            best += mm.nsse_matrix(x.detach(), truth, cov).flatten(1).min(1).values.tolist()
    return sum(losses) / len(losses), sum(v < 0.6 for v in best), len(best)


if mode == "train":
    set_seed(int(cfg["seed"]))
    out = cfg["out_dir"]
    os.makedirs(out, exist_ok=True)
    model = build()
    opt = torch.optim.Adam(model.parameters(), lr=float(cfg.get("learning_rate", 0.01)))
    tr, va = loader(cfg["train_list"], True), loader(cfg["val_list"], False)
    best_loss, best_epoch, t_start = float("inf"), -1, time.time()
    with open(f"{out}/log.jsonl", "w") as log:
        for ep in range(int(cfg["epochs"])):
            t0 = time.time()
            tl, ts, tn = epoch(model, tr, opt)
            vl, vs, vn = epoch(model, va)
            rec = {"epoch": ep, "train_loss": tl, "train_success": ts, "train_n": tn, "val_loss": vl,
                   "val_success": vs, "val_n": vn, "seconds": round(time.time() - t0, 1)}
            if vl < best_loss:
                best_loss, best_epoch = vl, ep
                torch.save(model.state_dict(), f"{out}/best.pt")
                rec["kept"] = True
            log.write(json.dumps(rec) + "\n")
            log.flush()
    s = {"config": cfg, "best_epoch": best_epoch, "best_val_loss": best_loss,
         "parameters": sum(p.numel() for p in model.parameters()),
         "wall_seconds": round(time.time() - t_start, 1),
         "peak_allocated_GB": round(torch.cuda.max_memory_allocated() / 1e9, 2),
         "peak_reserved_GB": round(torch.cuda.max_memory_reserved() / 1e9, 2)}
    if rand_emb is not None:
        s["random_emb"] = rand_emb
    json.dump(s, open(f"{out}/summary.json", "w"), indent=1)
    print("TRAIN MODES DONE", json.dumps({k: v for k, v in s.items() if k != "config"}))
elif mode == "eval":
    weights, lst, out_csv = sys.argv[4], sys.argv[5], sys.argv[6]
    model = build()
    model.load_state_dict(torch.load(weights, map_location="cuda"))
    model.eval()
    rows = []
    with torch.no_grad():
        for batch in loader(lst, False):
            x, truth, cov = run(model, batch)
            e = mm.nsse_matrix(x, truth, cov)
            for name, m in zip(batch["full_name"], e.cpu().tolist()):
                rows.append([name, min(min(r) for r in m)] + [v for r in m for v in r])
    with open(out_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["protein", "nsse_min"] + [f"pred{j}_truth{t}" for j in range(3) for t in range(3)])
        for r in sorted(rows):
            w.writerow([r[0]] + [f"{v:.6f}" for v in r[1:]])
    print(f"EVAL MODES DONE proteins {len(rows)} successes {sum(r[1] < 0.6 for r in rows)}")
else:
    raise SystemExit("mode must be train or eval")

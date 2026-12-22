"""Diagnose the collapse of gated_seqp_s8 (12 December): from epoch 3 its predicted motion was
constant (validation loss 2.85550 at every epoch, 0 successes). Repeats the run's training for a few
epochs with the same config and logs, every 20 batches and at every batch where something jumps:
loss, gradient norm, trunk output size, gate pre-activation range, gate range, motion size and the
share of proteins whose predicted motion is zero. No test protein is read.

Usage: python -I diag_collapse.py <seamoon code> <config json> <epochs> <out jsonl>
"""
import json
import os
import sys

code, cfg_path, n_ep, out_path = os.path.abspath(sys.argv[1]), sys.argv[2], int(sys.argv[3]), sys.argv[4]
sys.path.insert(0, code)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import torch  # noqa: E402
import torch.nn.functional as F  # noqa: E402

cfg = json.load(open(cfg_path))
total = torch.cuda.get_device_properties(0).total_memory
torch.cuda.set_per_process_memory_fraction(float(cfg["cap_GB"]) * 1e9 / total, 0)
from seamoon.data.data_loader import NoisyLengthSampler  # noqa: E402
from seamoon.utils.seeding import set_seed  # noqa: E402

import modes_model as mm  # noqa: E402

BS = int(cfg.get("batch_size", 64))
set_seed(int(cfg["seed"]))
ds = mm.ModesDataset(cfg["train_list"], cfg["data"], cfg["modes"], remix=bool(cfg.get("gate", False)),
                     random_emb=bool(cfg.get("random_emb", False)))
dl = torch.utils.data.DataLoader(ds, batch_size=BS, shuffle=False,
                                 sampler=NoisyLengthSampler(ds, BS, noise_std=1), collate_fn=mm.collate,
                                 num_workers=4)
model = mm.ModeMixer(dropout=float(cfg.get("dropout", 0.8)), gate=bool(cfg.get("gate", False)),
                     project=bool(cfg.get("project", True))).cuda()
opt = torch.optim.Adam(model.parameters(), lr=float(cfg.get("learning_rate", 0.01)))
cap = {}
model.trunk.register_forward_hook(lambda m, i, o: cap.__setitem__("h", o[0].detach()))
if model.gate:
    model.gate_net.register_forward_hook(lambda m, i, o: cap.__setitem__("pre", o.detach()))
log = open(out_path, "w")
step, prev = 0, None
for ep in range(n_ep):
    model.train()
    for batch in dl:
        emb, lengths = batch["emb"].cuda().float(), batch["seq_lengths"].cuda()
        ref = batch["ref"].cuda().reshape(batch["ref"].shape[0], -1, 3)
        truth, cov = mm.truth_tensor(batch["eigvects"].cuda()), batch["coverage"].cuda()
        x, c = model(emb, lengths, ref, batch["modes"].cuda(), batch["mode_vals"].cuda())
        loss = mm.frame_loss(x, truth, cov)
        loss.mean().backward()
        gn = torch.nn.utils.clip_grad_norm_(model.parameters(), float("inf")).item()
        xn = x.flatten(1).norm(dim=1)
        rec = {"epoch": ep, "step": step, "loss": loss.mean().item(), "grad_norm": gn,
               "h_abs_max": cap["h"].abs().max().item(), "h_rms": cap["h"].pow(2).mean().sqrt().item(),
               "x_norm_median": xn.median().item(), "x_zero_share": (xn < 1e-8).float().mean().item(),
               "nan": bool(torch.isnan(loss).any().item())}
        if "pre" in cap:
            g = F.softplus(cap["pre"])
            rec.update(pre_min=cap["pre"].min().item(), pre_max=cap["pre"].max().item(),
                       gate_min=g.min().item(), gate_max=g.max().item())
        if c is not None:
            rec["c_abs_max"] = c.abs().max().item()
        jump = prev is not None and (gn > 10 * max(prev["grad_norm"], 1e-12) or
                                     rec["x_zero_share"] != prev["x_zero_share"])
        if step % 20 == 0 or jump:
            log.write(json.dumps(rec) + "\n")
            log.flush()
        opt.step()
        opt.zero_grad()
        prev, step = rec, step + 1
    log.write(json.dumps({"epoch_end": ep, "step": step, "last": prev}) + "\n")
    log.flush()
    print("epoch", ep, "done", json.dumps(prev), flush=True)
print("DIAG DONE")

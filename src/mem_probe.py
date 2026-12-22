"""GPU memory of one SeaMoon training epoch at a given batch size, under a hard cap.

Runs SeaMoon's own train_loop for one epoch with the released ProstT5 settings and the batch
size given, and prints the peak memory torch allocated and reserved. The process may not take
more than <cap GB> of the card (torch.cuda.set_per_process_memory_fraction), so it fails by
itself before it can crowd the other jobs on a shared card.

Usage: python -I mem_probe.py <seamoon code> <base config json> <batch size> <cap GB> <work dir> [epochs]
"""
import json
import os
import sys
import time

code, base, bs, cap, work = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
sys.path.insert(0, code)
import torch  # noqa: E402

total = torch.cuda.get_device_properties(0).total_memory
torch.cuda.set_per_process_memory_fraction(cap * 1e9 / total, 0)
cfg = json.load(open(base))
cfg["Training_Configuration"]["batch_size"] = bs
cfg["Training_Configuration"]["nb_epochs"] = int(sys.argv[6]) if len(sys.argv) > 6 else 1
cfg["Data"]["log_dir"] = f"{work}/logs"
os.makedirs(work, exist_ok=True)
path = f"{work}/cfg_b{bs}.json"
json.dump(cfg, open(path, "w"), indent=1)
os.chdir(work)
from seamoon.training.train import train_loop  # noqa: E402

t0 = time.time()
status = "ok"
try:
    train_loop(path)
except torch.cuda.OutOfMemoryError as e:
    status = "out of memory under the cap: " + str(e).split("\n")[0][:200]
print("MEM RESULT", json.dumps({
    "batch_size": bs, "cap_GB": cap, "status": status, "wall_seconds": round(time.time() - t0, 1),
    "peak_allocated_GB": round(torch.cuda.max_memory_allocated() / 1e9, 2),
    "peak_reserved_GB": round(torch.cuda.max_memory_reserved() / 1e9, 2),
}))

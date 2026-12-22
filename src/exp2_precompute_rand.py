"""Precompute experiment 2's random input matrices for one seed.

One file per sample, `<out>/<sample name>.pt`, holding the (L, 1024) float16 matrix that
exp2_random_emb.draw() makes for that sample and seed. The run reads these instead of
drawing them: 0.48 ms a sample against 2.45 ms (benchmark, an MI250 node, 20 December), about 19 s
an epoch over the 14,957 training samples. Because this calls the same draw() with the same
per-protein seed, the cached tensors are bit-identical to the drawn ones.

The length of each matrix comes from the real embedding's shape, so the real .pt is read
once per sample here and never again for its shape.

Usage: python -I exp2_precompute_rand.py <root> <stats .pt> <seed> <out dir> <list> [<list> ...]
"""
import os
import sys
import time

import torch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import exp2_random_emb  # noqa: E402

root, stats_path, seed, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
lists = sys.argv[5:]
pre = f"{root}/data/precomputed_emb"
os.makedirs(out, exist_ok=True)

mean, std, _ = exp2_random_emb.load_stats(stats_path)

names = []
seen = set()
for l in lists:
    for line in open(l):
        n = line.strip()
        if n and n not in seen:
            seen.add(n)
            names.append(n)
print(f"seed {seed}: {len(names)} samples from {len(lists)} lists -> {out}", flush=True)

t0 = time.time()
done = skipped = 0
total_bytes = 0
for i, n in enumerate(names):
    dst = f"{out}/{n}.pt"
    if os.path.exists(dst):
        skipped += 1
        total_bytes += os.path.getsize(dst)
        continue
    d = torch.load(f"{pre}/{n}_ProstT5_data.pt", map_location="cpu", weights_only=False)
    m = exp2_random_emb.draw(mean, std, d["emb"].shape, seed, n)
    tmp = f"{dst}.part"
    torch.save(m, tmp)
    os.replace(tmp, dst)  # so an interrupted run never leaves a half file behind
    total_bytes += os.path.getsize(dst)
    done += 1
    if (i + 1) % 2000 == 0:
        print(f"  {i + 1}/{len(names)}  {time.time() - t0:.0f} s", flush=True)

print(f"seed {seed}: wrote {done}, already there {skipped}, "
      f"{total_bytes / 1e9:.2f} GB, {time.time() - t0:.0f} s", flush=True)

"""Is precomputing the random matrices to disk cheaper than drawing them?

Per sample, the training loop already reads the real .pt (labels, coverage, ref are needed
either way). The question is only the extra cost of the embedding:
  A  draw it            -> randn(L,1024) + per-channel mean/std + cast to float16
  B  read it from ceph  -> one extra torch.load of an (L,1024) float16 tensor
"""
import os
import random
import shutil
import sys
import time

import torch

root, lst, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
pre = f"{root}/data/precomputed_emb"
scratch = f"{root}/tmp/bench_randemb"
os.makedirs(scratch, exist_ok=True)

st = torch.load(f"{root}/data/emb_channel_stats.pt", map_location="cpu", weights_only=False)
mean, sd = st["mean"].float(), st["std"].float()

names = [l.strip() for l in open(lst) if l.strip()]
random.Random(1).shuffle(names)
names = names[:n]

shapes = []
for nm in names:
    d = torch.load(f"{pre}/{nm}_ProstT5_data.pt", map_location="cpu", weights_only=False)
    shapes.append(tuple(d["emb"].shape))
res = sum(s[0] for s in shapes)
print(f"{len(names)} samples, {res} residues, mean length {res/len(names):.0f}")

# --- A: draw ---
t0 = time.perf_counter()
mats = []
for i, s in enumerate(shapes):
    g = torch.Generator().manual_seed(1000 + i)
    r = torch.randn(s, generator=g, dtype=torch.float32)
    mats.append((mean + sd * r).to(torch.float16))
ta = time.perf_counter() - t0

# --- B: write once, then read ---
t0 = time.perf_counter()
for nm, m in zip(names, mats):
    torch.save(m, f"{scratch}/{nm}.pt")
tw = time.perf_counter() - t0
total_bytes = sum(os.path.getsize(f"{scratch}/{nm}.pt") for nm in names)

# drop what we can of the page cache effect by reading in a different order
order = names[:]
random.Random(2).shuffle(order)
t0 = time.perf_counter()
for nm in order:
    _ = torch.load(f"{scratch}/{nm}.pt", map_location="cpu", weights_only=True)
tb = time.perf_counter() - t0

print(f"A draw            {1000*ta/len(names):6.2f} ms/sample   total {ta:5.1f} s")
print(f"B read from ceph  {1000*tb/len(names):6.2f} ms/sample   total {tb:5.1f} s")
print(f"  (write was {1000*tw/len(names):.2f} ms/sample; {total_bytes/len(names)/1e3:.0f} kB/sample, "
      f"{total_bytes/1e6:.1f} MB for {len(names)} -> {total_bytes/len(names)*17177/1e9:.1f} GB for 17,177)")
print(f"VERDICT: {'disk is cheaper' if tb < ta else 'drawing is cheaper'} "
      f"by {abs(ta-tb)/max(ta,tb)*100:.0f}%")
shutil.rmtree(scratch, ignore_errors=True)
print("scratch removed")

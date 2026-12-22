"""Per-channel statistics of the real ProstT5 embeddings, over a sample of the training list."""
import random
import sys

import torch

root, lst, n_sample = sys.argv[1], sys.argv[2], int(sys.argv[3])
pre = f"{root}/data/precomputed_emb"
names = [l.strip() for l in open(lst) if l.strip()]
random.Random(0).shuffle(names)
names = names[:n_sample]

s = torch.zeros(1024, dtype=torch.float64)
s2 = torch.zeros(1024, dtype=torch.float64)
cnt = 0
shapes = set()
dtypes = set()
glob_min, glob_max = 9e9, -9e9
for nm in names:
    d = torch.load(f"{pre}/{nm}_ProstT5_data.pt", map_location="cpu", weights_only=False)
    e = d["emb"]
    shapes.add(tuple(e.shape[:-1]) + ("D=%d" % e.shape[-1],))
    dtypes.add(str(e.dtype))
    f = e.reshape(-1, e.shape[-1]).double()
    s += f.sum(0)
    s2 += (f * f).sum(0)
    cnt += f.shape[0]
    glob_min = min(glob_min, float(f.min()))
    glob_max = max(glob_max, float(f.max()))

mean = s / cnt
var = (s2 / cnt) - mean * mean
std = var.clamp_min(0).sqrt()
print("files", len(names), "residues", cnt)
print("emb shapes seen:", sorted(shapes)[:4], "... n distinct", len(shapes))
print("dtypes:", dtypes)
print("global min %.4f max %.4f" % (glob_min, glob_max))
print("per-channel mean: min %.4f max %.4f  mean-of-means %.4f" % (mean.min(), mean.max(), mean.mean()))
print("per-channel std : min %.4f max %.4f  mean-of-stds  %.4f" % (std.min(), std.max(), std.mean()))
print("pooled over all channels: mean %.4f std %.4f" % (
    float(mean.mean()), float(((s2 / cnt) - float(mean.mean()) ** 2).clamp_min(0).sqrt().mean())))
torch.save({"mean": mean.float(), "std": std.float(), "n_residues": cnt,
            "n_files": len(names), "list": lst},
           f"{root}/data/emb_channel_stats.pt")
print("saved", f"{root}/data/emb_channel_stats.pt")

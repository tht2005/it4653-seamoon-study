"""Experiment 4 of exp34/PLAN.md: the 20 softest elastic modes of every sample, computed once.

For each id in the given lists it builds the elastic network on the sample's reference
structure (enm.soft_modes, tested against explore/nma_ceiling.py) and writes
<out dir>/<id>.npz with
  vals   (20,) float64  eigenvalues, softest first (zero-energy modes of loose pieces included)
  modes  (3n, 20) float32  orthonormal columns
  zero   number of zero-energy modes among them
A sample whose file exists is skipped, so a rerun resumes. CPU only.

Usage: python -I modes_precompute.py <data dir> <out dir> <cutoff> <procs> <id list> [<id list> ...]
"""
import os
import sys
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import torch  # noqa: E402

import enm  # noqa: E402

DATA, OUT, CUT, PROCS = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4])
K = 20


def one(name):
    path = f"{OUT}/{name}.npz"
    if os.path.exists(path):
        return 0
    d = torch.load(f"{DATA}/{name}_ProstT5_data.pt", map_location="cpu", weights_only=False)
    xyz = torch.as_tensor(d["ref"]).double().numpy().reshape(-1, 3)
    vals, modes, zero = enm.soft_modes(xyz, CUT, K)
    assert modes.shape == (3 * len(xyz), K), (name, modes.shape)
    tmp = f"{path}.{os.getpid()}.tmp.npz"
    np.savez(tmp, vals=vals, modes=modes.astype(np.float32), zero=np.int64(min(zero, K)))
    os.replace(tmp, path)
    return 1


def main():
    os.makedirs(OUT, exist_ok=True)
    names = []
    for lst in sys.argv[5:]:
        names += [x.strip() for x in open(lst) if x.strip()]
    names = sorted(set(names))
    done = 0
    with Pool(PROCS) as pool:
        for i, r in enumerate(pool.imap_unordered(one, names, chunksize=8)):
            done += r
            if i % 2000 == 0:
                print(i, "of", len(names), flush=True)
    n_files = sum(f.endswith(".npz") and ".tmp." not in f for f in os.listdir(OUT))
    print(f"MODES DONE ids {len(names)} written now {done} files {n_files} cutoff {CUT}")


if __name__ == "__main__":
    main()

"""Tests for experiment 2's random-input path (exp2_random_emb.py).

R1 only `emb` changes: coverage, eigvals, eigvects and ref are bit-identical to the
   unpatched dataset, and emb's shape and dtype are preserved.
R2 the matrix is fixed per protein: two reads of the same sample give identical values,
   so it does not change between epochs.
R3 it depends on the protein and on the run seed: different proteins differ, and the same
   protein differs between seeds 8, 9 and 10.
R4 the moments match the real embeddings' per-channel mean and standard deviation, and are
   far from N(0, 1).
R5 no sequence information survives: the random matrix is uncorrelated with the real one.
R6 the key is off by default: with no `random_emb` in the config the dataset is the
   released one.
R7 the disk cache is the same tensors, not an approximation: a matrix read from a cache
   built by exp2_precompute_rand.py is bit-identical to the drawn one, and a cached file of
   the wrong shape is refused.
R8 the mode model's random arm is this same control (experiment 4 tier 2, gated_rand_full):
   modes_model.ModesDataset refuses random_emb unless the path is installed; with a cache in
   place two reads of one sample give the same matrix, two seeds give different ones, the
   per-channel moments match the stats file, and the modes and the labels are untouched.
   Needs the modes folder; skipped when the 5th argument is absent.
Usage: python -I test_exp2_random_emb.py <seamoon code> <precomputed dir> <list> <stats .pt>
                                         [modes dir]
"""
import os
import sys

import torch

code, pre, lst, stats_path = (os.path.abspath(x) for x in sys.argv[1:5])
modes_dir = os.path.abspath(sys.argv[5]) if len(sys.argv) > 5 else None
sys.path.insert(0, code)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import seamoon.data.data_set as ds  # noqa: E402

import exp2_random_emb  # noqa: E402

fails = []

# install() wraps CustomDataset.__getitem__; clearing its flag lets another install wrap the
# wrapper, which is enough for R3, R4 and R7 but not for a read of the released path. R8 needs
# the pristine function back, so it is kept here before anything is installed.
ORIG_GETITEM = ds.CustomDataset.__getitem__


def reset_path():
    ds.CustomDataset.__getitem__ = ORIG_GETITEM
    ds.CustomDataset._exp2_random_emb = False


def check(name, ok, detail=""):
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  {detail}" if detail else ""))
    if not ok:
        fails.append(name)


def make(seed=8):
    return ds.CustomDataset(lst, pre, "ProstT5", num_modes=3, noise=0.0)


# --- R6: off by default -------------------------------------------------------------
plain = make()
check("R6 released path untouched before install",
      not getattr(ds.CustomDataset, "_exp2_random_emb", False))
real = [plain[i] for i in range(3)]
real_emb = [r["emb"].clone() for r in real]

info = exp2_random_emb.install(stats_path, 8)
check("R6 install reports the channels", info["n_channels"] == 1024, str(info))

d8 = make()
s0a, s0b, s1 = d8[0], d8[0], d8[1]

# --- R1: only emb changes -----------------------------------------------------------
same = True
detail = []
for key in ("coverage", "eigvals", "eigvects", "ref"):
    if key in real[0]:
        a, b = real[0][key], s0a[key]
        if not torch.equal(a, b):
            same = False
            detail.append(key)
check("R1 labels and coverage bit-identical", same, "differ: " + ",".join(detail) if detail else "")
check("R1 emb shape preserved", s0a["emb"].shape == real_emb[0].shape,
      f"{tuple(s0a['emb'].shape)} vs {tuple(real_emb[0].shape)}")
check("R1 emb dtype preserved", s0a["emb"].dtype == real_emb[0].dtype,
      f"{s0a['emb'].dtype} vs {real_emb[0].dtype}")
check("R1 emb actually replaced", not torch.equal(s0a["emb"], real_emb[0]))

# --- R2: fixed per protein ----------------------------------------------------------
check("R2 same sample read twice is identical", torch.equal(s0a["emb"], s0b["emb"]))

# --- R3: varies by protein and by seed ----------------------------------------------
check("R3 different proteins differ",
      not torch.equal(s0a["emb"][: min(len(s0a["emb"]), len(s1["emb"]))],
                      s1["emb"][: min(len(s0a["emb"]), len(s1["emb"]))]))
seeds = {}
for sd in (8, 9, 10):
    ds.CustomDataset._exp2_random_emb = False
    exp2_random_emb.install(stats_path, sd)
    seeds[sd] = make()[0]["emb"].clone()
check("R3 seed 8 differs from 9", not torch.equal(seeds[8], seeds[9]))
check("R3 seed 9 differs from 10", not torch.equal(seeds[9], seeds[10]))
check("R3 seed 8 differs from 10", not torch.equal(seeds[8], seeds[10]))
check("R3 seed 8 reproduces the first install", torch.equal(seeds[8], s0a["emb"]))

# --- R4: moments match the real embeddings ------------------------------------------
st = torch.load(stats_path, map_location="cpu", weights_only=False)
mean, sd_ = st["mean"].float(), st["std"].float()
ds.CustomDataset._exp2_random_emb = False
exp2_random_emb.install(stats_path, 8)
dd = make()
big = torch.cat([dd[i]["emb"].float() for i in range(min(40, len(dd)))], dim=0)
gm, gs = big.mean(0), big.std(0)
dmean = (gm - mean).abs().mean().item()
dstd = (gs - sd_).abs().mean().item()
check("R4 per-channel mean matches the real embeddings", dmean < 0.02,
      f"mean |delta| {dmean:.4f} over {big.shape[0]} residues")
check("R4 per-channel std matches the real embeddings", dstd < 0.02,
      f"mean |delta| {dstd:.4f}; real mean std {sd_.mean():.4f}, drawn {gs.mean():.4f}")
check("R4 not N(0,1)", abs(gs.mean().item() - 1.0) > 0.5,
      f"drawn mean std {gs.mean():.4f}")

# --- R5: no sequence information survives -------------------------------------------
a = real_emb[0].float().flatten()
b = s0a["emb"].float().flatten()
a = a - a.mean()
b = b - b.mean()
corr = float((a @ b) / (a.norm() * b.norm() + 1e-12))
check("R5 uncorrelated with the real embedding", abs(corr) < 0.05, f"r = {corr:+.4f}")

# --- R7: the disk cache gives the same tensors -------------------------------------
import shutil  # noqa: E402
import subprocess  # noqa: E402
import tempfile  # noqa: E402

here = os.path.dirname(os.path.abspath(__file__))
root_guess = os.path.dirname(os.path.dirname(pre))  # <root>/data/precomputed_emb -> <root>
tmpd = tempfile.mkdtemp(prefix="exp2_cache_test_")
try:
    small = os.path.join(tmpd, "list.txt")
    names = [l.strip() for l in open(lst) if l.strip()][:5]
    with open(small, "w") as f:
        f.write("\n".join(names) + "\n")
    cache = os.path.join(tmpd, "seed8")
    r = subprocess.run([sys.executable, "-I", os.path.join(here, "exp2_precompute_rand.py"),
                        root_guess, stats_path, "8", cache, small],
                       capture_output=True, text=True)
    check("R7 precompute runs", r.returncode == 0, (r.stdout + r.stderr).strip()[-200:])
    built = sorted(os.listdir(cache)) if os.path.isdir(cache) else []
    check("R7 one file per sample", len(built) == len(names), f"{len(built)} of {len(names)}")

    ds.CustomDataset._exp2_random_emb = False
    exp2_random_emb.install(stats_path, 8)
    drawn = ds.CustomDataset(small, pre, "ProstT5", num_modes=3, noise=0.0)
    drawn_emb = [drawn[i]["emb"].clone() for i in range(len(names))]

    ds.CustomDataset._exp2_random_emb = False
    exp2_random_emb.install(stats_path, 8, cache_dir=cache)
    cached = ds.CustomDataset(small, pre, "ProstT5", num_modes=3, noise=0.0)
    cached_emb = [cached[i]["emb"].clone() for i in range(len(names))]

    check("R7 cached is bit-identical to drawn",
          all(torch.equal(a, b) for a, b in zip(drawn_emb, cached_emb)),
          f"{sum(torch.equal(a, b) for a, b in zip(drawn_emb, cached_emb))} of {len(names)} equal")

    # a cached file of the wrong shape must be refused, not silently used
    bad = os.path.join(cache, names[0] + ".pt")
    torch.save(torch.zeros(7, 1024, dtype=torch.float16), bad)
    try:
        cached[0]
        check("R7 wrong-shape cache refused", False, "no error raised")
    except ValueError:
        check("R7 wrong-shape cache refused", True)
finally:
    shutil.rmtree(tmpd, ignore_errors=True)

# --- R8: the mode model's random arm is the same control ----------------------------
if modes_dir is None:
    print("SKIP  R8 the mode model's random arm (no modes folder given)")
else:
    import modes_model as mm  # noqa: E402

    tmpd = tempfile.mkdtemp(prefix="exp2_modes_test_")
    try:
        names = [l.strip() for l in open(lst) if l.strip()]
        names = [n for n in names if os.path.exists(f"{modes_dir}/{n}.npz")][:5]
        small = os.path.join(tmpd, "list.txt")
        with open(small, "w") as f:
            f.write("\n".join(names) + "\n")

        def modes_ds(random_emb=False):
            return mm.ModesDataset(small, pre, modes_dir, "ProstT5", num_modes=3,
                                   remix=False, random_emb=random_emb)

        # the released path, with the patch of R7 taken off again, as the reference
        reset_path()
        plain_modes = modes_ds()
        ref_rows = [plain_modes[i] for i in range(len(names))]
        ref_emb = [r["emb"].clone() for r in ref_rows]

        # R8a the flag alone must not silently train on real embeddings
        try:
            modes_ds(random_emb=True)
            check("R8 random_emb refused when the path is not installed", False, "no error raised")
        except RuntimeError:
            check("R8 random_emb refused when the path is not installed", True)

        caches = {}
        for sd in (8, 9):
            caches[sd] = os.path.join(tmpd, f"seed{sd}")
            r = subprocess.run([sys.executable, "-I", os.path.join(here, "exp2_precompute_rand.py"),
                                root_guess, stats_path, str(sd), caches[sd], small],
                               capture_output=True, text=True)
            check(f"R8 cache for seed {sd} built", r.returncode == 0,
                  (r.stdout + r.stderr).strip()[-200:])

        reads = {}
        for sd in (8, 9):
            reset_path()
            info8 = exp2_random_emb.install(stats_path, sd, cache_dir=caches[sd])
            if sd == 8:
                check("R8 the run summary records the disk source", info8["source"] == "disk",
                      str(info8["source"]))
            d = modes_ds(random_emb=True)
            reads[sd] = [d[i]["emb"].clone() for i in range(len(names))]
            if sd == 8:
                again = [d[i]["emb"].clone() for i in range(len(names))]
                check("R8 two reads of one sample give the same matrix",
                      all(torch.equal(a, b) for a, b in zip(reads[8], again)))
                row = d[0]
                same, differ = True, []
                for key in ("coverage", "eigvals", "eigvects", "ref", "modes", "mode_vals"):
                    if key in ref_rows[0] and not torch.equal(ref_rows[0][key], row[key]):
                        same, differ = False, differ + [key]
                check("R8 modes and labels untouched", same, "differ: " + ",".join(differ))
                check("R8 the embedding is replaced",
                      not torch.equal(row["emb"], ref_emb[0]))
                check("R8 shape and dtype preserved",
                      row["emb"].shape == ref_emb[0].shape and row["emb"].dtype == ref_emb[0].dtype,
                      f"{tuple(row['emb'].shape)} {row['emb'].dtype}")

        check("R8 two seeds give different matrices",
              not any(torch.equal(a, b) for a, b in zip(reads[8], reads[9])))

        big = torch.cat([e.float() for e in reads[8]], dim=0)
        gm, gs = big.mean(0), big.std(0)
        dmean = (gm - mean).abs().mean().item()
        dstd = (gs - sd_).abs().mean().item()
        check("R8 per-channel mean matches the stats file", dmean < 0.05,
              f"mean |delta| {dmean:.4f} over {big.shape[0]} residues")
        check("R8 per-channel std matches the stats file", dstd < 0.05,
              f"mean |delta| {dstd:.4f}; stats mean std {sd_.mean():.4f}, read {gs.mean():.4f}")
        check("R8 not N(0,1)", abs(gs.mean().item() - 1.0) > 0.5, f"read mean std {gs.mean():.4f}")
    finally:
        shutil.rmtree(tmpd, ignore_errors=True)

print()
print(f"{'ALL TESTS PASS' if not fails else 'FAILURES: ' + ', '.join(fails)}")
sys.exit(1 if fails else 0)

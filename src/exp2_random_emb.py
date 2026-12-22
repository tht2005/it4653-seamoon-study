"""Experiment 2's random-input path: the network trained on random matrices, not embeddings.

The proposal's experiment 2 (proposal.md line 50): "Random-input control. Train the same
network on random embeddings. The authors report that this already succeeds on over 100
proteins, so it sets the floor." The paper's own wording is "Inputting random matrices
instead of pre-trained pLM embeddings ... the network can produce accurate predictions for
over 100 proteins in this extreme situation" (saved text, line 157).

The released code has no such path. Its `Data.noise` option is a different thing: it
multiplies BOTH the embedding and the ground-truth eigenvectors by proportional noise
(data_set.py), so it perturbs the labels as well as the input and never replaces either.

What this module does, fixed before any run of experiment 2:

1. Only `emb` is replaced. Coverage, sequence lengths, the reference structure and the
   ground-truth motions (eigvals, eigvects) are passed through untouched, so the labels and
   the loss are exactly those of every other run. The network therefore still knows each
   protein's length and coverage; that information is the floor the control measures.
2. The replacement is drawn iid normal, matched to the REAL embeddings' per-channel mean
   and standard deviation (`data/emb_channel_stats.pt`, measured over 300 training samples,
   89,146 residues, by scripts/exp2_emb_stats.py). Not N(0, 1): the head has no input batch
   normalisation (`use_bn` false, and `embedding_bn` is commented out in neural_net.py), so
   the first convolution sees the raw input. The real channels have means -0.48 to +0.57 and
   standard deviations 0.0002 to 0.66 (mean 0.25), so N(0, 1) would be about four times too
   large and would confound "the input carries no information" with "the input is badly
   scaled". Matching the first two moments per channel leaves scale alone and destroys
   every bit of sequence information.
3. The matrix is FIXED per protein, not redrawn each epoch: it is generated from a seed
   derived from the sample's full name and the run's seed. This is the faithful reading of
   "inputting random matrices instead of embeddings" (the input dataset is replaced once),
   it is reproducible exactly, and it needs no disk - the real set is 12 GB. A protein's
   matrix differs between seeds 8, 9 and 10, so the three runs are three draws of the
   control as well as three initialisations.
4. The shape and dtype of the real tensor are preserved exactly (float16, (L, 1024)), so
   nothing downstream (the collate's squeeze, the length sampler's cache) behaves
   differently.

The matrices are precomputed to disk once per seed (`Data.random_emb_cache`, built by
scripts/exp2_precompute_rand.py, 10.2 GB a seed) because reading one costs 0.48 ms a sample
against 2.45 ms to draw it. The cache is the same tensors, not an approximation: the
precompute calls the same draw() with the same per-protein seed, so turning the cache off
gives bit-identical inputs and only costs about 19 s an epoch.

Activated by one optional config key, `Data.random_emb` (true), read by run_train_ext.py and
eval_run.py. Without the key neither script imports this module and both behave bit-identically
to every run already finished. Because the key lives in the run's own cfg.json, which eval_run.py
reads, the EVALUATION of a random-input run feeds random inputs too - a model trained on random
matrices is never scored on real embeddings.
"""
import hashlib
import os

import torch

DEFAULT_STATS = "data/emb_channel_stats.pt"  # relative: the config must make it absolute


def sample_seed(run_seed, full_name):
    """A per-protein seed, stable across epochs, runs and machines."""
    h = hashlib.blake2b(f"{int(run_seed)}:{full_name}".encode(), digest_size=8).digest()
    return int.from_bytes(h, "big") & ((1 << 63) - 1)


def draw(mean, std, shape, run_seed, full_name):
    """The one place a random matrix is made, used by the run and by the precompute alike."""
    g = torch.Generator().manual_seed(sample_seed(run_seed, full_name))
    r = torch.randn(shape, generator=g, dtype=torch.float32)
    return (mean + std * r).to(dtype=torch.float16)


def load_stats(stats_path):
    if not os.path.isabs(stats_path):
        raise ValueError(f"random_emb_stats must be an absolute path, got {stats_path!r}")
    if not os.path.exists(stats_path):
        raise FileNotFoundError(
            f"{stats_path} is missing; build it with scripts/exp2_emb_stats.py")
    stats = torch.load(stats_path, map_location="cpu", weights_only=False)
    return stats["mean"].float(), stats["std"].float(), stats


def install(stats_path, run_seed, cache_dir=None):
    """Patch CustomDataset so every sample's `emb` becomes a fixed random matrix.

    With cache_dir the matrix is read from disk instead of drawn. The two paths give
    bit-identical tensors, because the precompute calls the same draw(); reading one costs
    0.48 ms a sample against 2.45 ms to draw it (benchmark, an MI250 node, 20 December), which is
    about 19 s an epoch over the 14,957 training samples.
    """
    import seamoon.data.data_set as ds

    # The run executes with its own output folder as the working folder, so a relative path
    # would not resolve: the config must give an absolute one.
    mean, std, stats = load_stats(stats_path)
    if cache_dir is not None:
        if not os.path.isabs(cache_dir):
            raise ValueError(f"random_emb_cache must be an absolute path, got {cache_dir!r}")
        if not os.path.isdir(cache_dir):
            raise FileNotFoundError(
                f"{cache_dir} is missing; build it with scripts/exp2_precompute_rand.py")
    if getattr(ds.CustomDataset, "_exp2_random_emb", False):
        raise RuntimeError("the random-input path is already installed")

    original = ds.CustomDataset.__getitem__

    def __getitem__(self, idx):
        sample = original(self, idx)
        emb = sample["emb"]
        if emb.shape[-1] != mean.numel():
            raise ValueError(f"embedding width {emb.shape[-1]} is not {mean.numel()}")
        if cache_dir is None:
            m = draw(mean, std, emb.shape, run_seed, sample["full_name"])
        else:
            m = torch.load(f"{cache_dir}/{sample['full_name']}.pt", map_location="cpu",
                           weights_only=True)
            if tuple(m.shape) != tuple(emb.shape):
                raise ValueError(
                    f"{sample['full_name']}: cached {tuple(m.shape)} is not {tuple(emb.shape)}")
        sample["emb"] = m.to(dtype=emb.dtype)
        return sample

    ds.CustomDataset.__getitem__ = __getitem__
    ds.CustomDataset._exp2_random_emb = True
    return {"stats_path": stats_path, "run_seed": int(run_seed),
            "cache_dir": cache_dir, "source": "disk" if cache_dir else "drawn",
            "n_channels": int(mean.numel()),
            "stats_n_files": int(stats.get("n_files", -1)),
            "stats_n_residues": int(stats.get("n_residues", -1))}

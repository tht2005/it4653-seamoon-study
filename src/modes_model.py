"""Experiment 4 of exp34/PLAN.md: a network whose output is a mix of the 20 softest elastic modes.

Data flow for a protein of L residues (B proteins per batch, padded):
  embedding (B, L+2, 1024) -> SeaMoon's convolutional trunk, unchanged
      -> h (B, 3, L, 3): for each of 3 motions, 3 numbers per residue
  local frames F (B, L, 3, 3) from each residue's C-alpha and its two chain neighbours
      -> field y = F h (B, 3, L, 3), which turns with the structure
  soft modes V (B, L, 3, 20), orthonormal over (L, 3)
      -> coefficients c = V^T y (B, 3, 20), times a positive gate g (B, 3, 20) if switched on
      -> motion x = V c (B, 3, L, 3)
Flipping a mode's sign flips its coefficient, so x is unchanged; without the gate x = V V^T y
is unchanged under any re-mixing of the modes. The gate reads a mode only through sign-free
quantities: its eigenvalue relative to the stiffest of the 20, whether it has zero energy, and
the trunk's features averaged with the mode's squared amplitude per residue.

Loss and score are SeaMoon's error with the optimal scale and the coverage weights, in the
structure's frame: no rotation, no reflection. tests: exp34/scripts/test_modes_model.py.
"""
import itertools

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.nn.utils.rnn import pad_sequence

from seamoon.data.data_loader import custom_collate_fn
from seamoon.data.data_set import CustomDataset
from seamoon.model.neural_net import ConvHead

K_MODES = 20


# ----------------------------------------------------------------------------- data
class ModesDataset(CustomDataset):
    """SeaMoon's dataset plus the precomputed soft modes of each sample.

    remix: at each read, rotate the basis inside the group of zero-energy modes at random and
    flip each mode's sign at random. Both are bases of the same physics; the model without
    the gate is unchanged by them, the gate learns to be.
    random_emb: the embedding is a fixed random matrix per protein (control). The matrices are
    not made here: experiment 2's module (exp2_random_emb.py) patches CustomDataset.__getitem__,
    which this class calls through super(), so the mode model's random arm is exactly the
    control experiment 2 ran -- per-channel mean and standard deviation from the real
    embeddings, a seed from the sample name and the run seed, and the same on-disk cache.
    train_modes.py installs it from the config; the flag here only asserts that it is in place,
    so a config that asks for random inputs cannot quietly train on real ones.
    """

    def __init__(self, list_path, precomputed_path, modes_path, emb_model="ProstT5", num_modes=3,
                 remix=False, random_emb=False):
        super().__init__(list_path, precomputed_path, emb_model, num_modes=num_modes)
        self.modes_path, self.remix, self.random_emb = modes_path, remix, bool(random_emb)
        if self.random_emb:
            import seamoon.data.data_set as _ds
            if not getattr(_ds.CustomDataset, "_exp2_random_emb", False):
                raise RuntimeError(
                    "random_emb asks for experiment 2's random-input path, but it is not "
                    "installed; call exp2_random_emb.install(stats, seed, cache_dir) before "
                    "building the dataset (train_modes.py does this from the config)")

    def __getitem__(self, idx):
        s = super().__getitem__(idx)
        z = np.load(f"{self.modes_path}/{self.sample_names[idx]}.npz")
        modes, vals, zero = torch.from_numpy(z["modes"]), torch.from_numpy(z["vals"]).float(), int(z["zero"])
        if self.remix:
            if zero > 1:
                q, _ = torch.linalg.qr(torch.randn(zero, zero))
                modes = torch.cat([modes[:, :zero] @ q, modes[:, zero:]], 1)
            modes = modes * (torch.randint(0, 2, (modes.shape[1],)) * 2 - 1).float()
        s["modes"], s["mode_vals"], s["mode_zero"] = modes, vals, zero
        return s


def collate(batch):
    out = custom_collate_fn(batch)
    m = pad_sequence([b["modes"] for b in batch], batch_first=True, padding_value=0)      # (B, 3L, K)
    out["modes"] = m.reshape(m.shape[0], m.shape[1] // 3, 3, m.shape[2])                  # (B, L, 3, K)
    out["mode_vals"] = torch.stack([b["mode_vals"] for b in batch])
    out["mode_zero"] = torch.tensor([b["mode_zero"] for b in batch])
    return out


# ----------------------------------------------------------------------------- geometry
def local_frames(ref, lengths, eps=1e-6):
    """One right-handed orthonormal frame per residue, built from its C-alpha and its two
    chain neighbours, as the columns of F (B, L, 3, 3). The first and last residue of a chain
    copy their neighbour's frame; padded residues and (rare) collinear triples get the
    identity. Rotating the structure by R turns every frame into R F."""
    b, l, _ = ref.shape
    eye = torch.eye(3, dtype=ref.dtype, device=ref.device)
    frames = eye.expand(b, l, 3, 3).clone()
    if l < 3:
        return frames, torch.zeros(b, dtype=torch.long, device=ref.device)
    u1 = ref[:, 1:-1] - ref[:, :-2]
    u2 = ref[:, 2:] - ref[:, 1:-1]
    u1 = u1 / u1.norm(dim=-1, keepdim=True).clamp_min(eps)
    u2 = u2 / u2.norm(dim=-1, keepdim=True).clamp_min(eps)
    e1 = u1 - u2
    e2 = torch.cross(u1, u2, dim=-1)
    n1, n2 = e1.norm(dim=-1, keepdim=True), e2.norm(dim=-1, keepdim=True)
    ok = (n1.squeeze(-1) > 1e-4) & (n2.squeeze(-1) > 1e-4)
    e1, e2 = e1 / n1.clamp_min(eps), e2 / n2.clamp_min(eps)
    inner = torch.stack([e1, e2, torch.cross(e1, e2, dim=-1)], dim=-1)                   # (B, L-2, 3, 3)
    pos = torch.arange(1, l - 1, device=ref.device)[None, :]
    ok = ok & (pos < (lengths[:, None] - 1))
    inner = torch.where(ok[..., None, None], inner, eye.expand_as(inner))
    frames[:, 1:-1] = inner
    frames[:, 0] = frames[:, 1]
    last = (lengths - 1).clamp_min(0)
    idx = torch.arange(b, device=ref.device)
    frames[idx, last] = frames[idx, (last - 1).clamp_min(0)]
    inside = pos < (lengths[:, None] - 1)
    return frames, (inside & ~ok).sum(1)


# ----------------------------------------------------------------------------- model
class Trunk(ConvHead):
    """SeaMoon's ConvHead; forward also returns the features under the output layers."""

    def forward(self, embedding, seq_lengths):
        out = embedding.permute(0, 2, 1)
        for n, conv in enumerate(self.conv_layers):
            out = conv(out)
            if n != len(self.conv_layers) - 1:
                out = self.dropout(self.leaky(out))
        h = torch.stack([layer(out) for layer in self.mode_output_layers], dim=1)       # (B, 3, 3, L+2)
        return h.permute(0, 1, 3, 2)[:, :, 1:-1, :], out[:, :, 1:-1]                    # (B,3,L,3), (B,C,L)


class ModeMixer(nn.Module):
    def __init__(self, in_features=1024, hidden_sizes=(256, 128, 64), kernel_sizes=(1, 15, 31),
                 dropout=0.8, num_motions=3, gate=False, project=True):
        super().__init__()
        self.trunk = Trunk(in_features=in_features, num_modes=num_motions, hidden_sizes=list(hidden_sizes),
                           kernel_sizes=list(kernel_sizes), dropout_coeff=dropout, qr_reg=False, use_bn=False)
        self.gate, self.project, self.num_motions = gate, project, num_motions
        if gate:
            self.gate_net = nn.Sequential(nn.Linear(hidden_sizes[-1] + 2, 32), nn.LeakyReLU(),
                                          nn.Linear(32, num_motions))
            nn.init.zeros_(self.gate_net[2].weight)
            nn.init.constant_(self.gate_net[2].bias, 0.5413248546129181)                # softplus = 1

    def forward(self, emb, seq_lengths, ref, modes, mode_vals):
        """emb (B, L+2, C); ref (B, L, 3); modes (B, L, 3, K); mode_vals (B, K).
        Returns the motions x (B, 3, L, 3) and the coefficients c (B, 3, K) (None without projection)."""
        h, feat = self.trunk(emb, seq_lengths)
        l = h.shape[2]
        mask = (torch.arange(l, device=h.device)[None, :] < seq_lengths[:, None])
        frames, _ = local_frames(ref.to(h.dtype), seq_lengths)
        y = torch.einsum("blac,bjlc->bjla", frames, h) * mask[:, None, :, None]
        if not self.project:
            return y, None
        v = modes.to(h.dtype)
        c = torch.einsum("blak,bjla->bjk", v, y)
        if self.gate:
            amp = (v ** 2).sum(2)                                                       # (B, L, K)
            # 12 December fix: the loss ignores a motion's size, so the trunk's scale drifts (to about
            # 1e5 in gated_seqp_s8) and with it the gate's input, until softplus returns exactly 0 for
            # every mode and the motion is 0 with no gradient. The features the gate reads are now
            # divided by their root-mean-square over channels and residues of each protein.
            fm = feat * mask[:, None, :]
            n_el = (mask.sum(1) * fm.shape[1]).clamp_min(1).to(fm.dtype)
            rms = (fm.pow(2).sum((1, 2)) / n_el).clamp_min(1e-24).sqrt()
            pooled = torch.einsum("blk,bcl->bkc", amp, fm / rms[:, None, None])         # (B, K, C)
            top = mode_vals[:, -1:].clamp_min(1e-30)
            is_zero = (mode_vals < 1e-9 * top).to(h.dtype)
            logv = torch.log((mode_vals / top).clamp_min(1e-10)).to(h.dtype) / 10.0
            g = F.softplus(self.gate_net(torch.cat([pooled, logv[..., None], is_zero[..., None]], -1)))
            c = c * g.transpose(1, 2)                                                   # (B, 3, K)
        x = torch.einsum("blak,bjk->bjla", v, c)
        return x, c


# ----------------------------------------------------------------------------- loss and score
def pair_terms(x, truth, coverage, eps=1e-12):
    """x, truth (B, 3, L, 3); coverage (B, L). Returns for every pair (prediction j, truth t)
    the weighted products: gx (B, 3, 3), xx (B, 3), gg (B, 3)."""
    w = coverage[:, None, :, None].to(x.dtype)
    gx = torch.einsum("bjla,btla->bjt", x * w, truth)
    xx = (w * x * x).sum((2, 3)).clamp_min(eps)
    gg = (w * truth * truth).sum((2, 3)).clamp_min(eps)
    return gx, xx, gg


def nsse_matrix(x, truth, coverage):
    """SeaMoon's normalised error for every pair, in the frame given: (B, 3 predictions, 3 truths)."""
    gx, xx, gg = pair_terms(x, truth, coverage)
    return 1.0 - gx ** 2 / (xx[:, :, None] * gg[:, None, :])


def frame_loss(x, truth, coverage):
    """SeaMoon's loss with the rotation fixed to the identity: squared error after the optimal
    scale of each prediction, summed over the 3 matched pairs, for the best of the 6 orderings
    of the true motions, divided by the number of covered residues. Returns (B,)."""
    gx, xx, gg = pair_terms(x, truth, coverage)
    err = gg[:, None, :] - gx ** 2 / xx[:, :, None]                                     # (B, 3, 3)
    n_cov = torch.count_nonzero(coverage, dim=1).to(x.dtype)
    k = x.shape[1]
    totals = torch.stack([sum(err[:, j, p[j]] for j in range(k)) for p in itertools.permutations(range(k))], 1)
    return totals.min(1).values / n_cov


def truth_tensor(eigvects):
    """The dataset's true motions (B, 3, 3L) as (B, 3, L, 3)."""
    b, k, t = eigvects.shape
    return eigvects.reshape(b, k, t // 3, 3).float()

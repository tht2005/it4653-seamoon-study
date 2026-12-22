"""Ceiling of a motion model restricted to the softest elastic-network modes.

For each test protein: build an anisotropic network model (ANM: one node per C-alpha, a unit
spring between every pair closer than the cutoff) on the reference structure stored in the
SeaMoon data file, take its k softest non-rigid modes, and ask how well the best possible
prediction inside that span matches each of the 3 ground-truth motions. The error is
SeaMoon's NSSE (coverage-weighted squared error after the optimal scale, divided by the
error of a zero prediction; seamoon/eval/eval.py), here WITHOUT the optimal rotation for the
combination, because a structure-based prediction lives in the structure's frame.

Per protein and k it writes:
  comb_min    best linear combination of the k softest modes, lowest error over the 3 motions
  comb_gt1    the same against the first (largest) ground-truth motion only
  single_min  best single mode among the k softest, no rotation, lowest over the 3 motions
  single_rot  the same after the optimal rotation that eval.py allows
  rand_min    control: best combination of k random non-rigid directions (fixed seed)
  stiff_min   control: best combination of the k stiffest modes

Mode space "cart" (default): all non-rigid motions of the C-alpha atoms. Mode space
"torsion": only the motions that backbone torsion angles (phi, psi) can produce. For the
C-alpha atoms those are exactly the non-rigid motions that keep every consecutive
C-alpha distance fixed to first order (explore/torsion_equiv_check.py), so the modes are the
eigenvectors of the same network's stiffness matrix restricted to that space. Consecutive
residues further apart than 4.2 angstrom (a chain break) get no constraint. The random and
stiff controls are drawn inside the same space.

Usage: python -I nma_ceiling.py <data dir> <id list> <out csv> <cutoff> [procs] [cart|torsion]
"""
import csv
import os
import sys
import zlib
from multiprocessing import Pool

import numpy as np
import torch

KS = (1, 2, 3, 5, 10, 20, 50, 100)
N_GT = 3


def rigid_basis(xyz):
    """Orthonormal basis (3N x 6) of the translations and rotations of the structure."""
    n = len(xyz)
    c = xyz - xyz.mean(0)
    b = np.zeros((3 * n, 6))
    for a in range(3):
        b[a::3, a] = 1.0
    x, y, z = c[:, 0], c[:, 1], c[:, 2]
    zero = np.zeros(n)
    for a, rot in enumerate((np.stack([zero, -z, y], 1), np.stack([z, zero, -x], 1),
                             np.stack([-y, x, zero], 1))):
        b[:, 3 + a] = rot.reshape(-1)
    q, r = np.linalg.qr(b)
    return q, np.abs(np.diag(r)).min()


BREAK = 4.2


def torsion_basis(xyz, q):
    """Orthonormal basis of the non-rigid motions that keep consecutive C-alpha distances."""
    n = len(xyz)
    d = xyz[1:] - xyz[:-1]
    dist = np.linalg.norm(d, axis=1)
    keep = np.where(dist < BREAK)[0]
    con = np.zeros((len(keep), 3 * n))
    for r, i in enumerate(keep):
        u = d[i] / dist[i]
        con[r, 3 * i:3 * i + 3], con[r, 3 * i + 3:3 * i + 6] = -u, u
    a = np.vstack([con, q.T])
    _, s, vh = np.linalg.svd(a)
    rank = int((s > 1e-9 * s[0]).sum())
    return vh[rank:].T, len(keep)


def anm_modes(xyz, cutoff, space="cart"):
    """Non-rigid ANM modes, softest first. Returns (eigenvalues, modes as columns, rigid basis)."""
    n = len(xyz)
    d = xyz[:, None, :] - xyz[None, :, :]
    d2 = (d ** 2).sum(-1)
    mask = (d2 < cutoff ** 2) & (d2 > 0)
    w = np.where(mask, 1.0 / np.where(mask, d2, 1.0), 0.0)
    blocks = -np.einsum("ij,ija,ijb->ijab", w, d, d)
    idx = np.arange(n)
    blocks[idx, idx] = -blocks.sum(1)
    h = blocks.transpose(0, 2, 1, 3).reshape(3 * n, 3 * n)
    q, rmin = rigid_basis(xyz)
    leak = np.abs(h @ q).max()  # rigid motions must cost no energy
    if space == "torsion":
        b, n_con = torsion_basis(xyz, q)
        vals, v = np.linalg.eigh(b.T @ h @ b)
        return vals, b @ v, q, leak, rmin, int(mask.sum(1).min()), n_con
    shift = np.trace(h) + 1.0   # above the largest eigenvalue: sends the 6 rigid modes to the top
    vals, vecs = np.linalg.eigh(h + shift * (q @ q.T))
    return vals[:-6], vecs[:, :-6], q, leak, rmin, int(mask.sum(1).min()), 0


def nested_residual(a, gw, ks):
    """1 - (share of gw inside the span of the first k columns of a), for each k."""
    qa, _ = np.linalg.qr(a)
    cum = np.cumsum((qa.T @ gw) ** 2)
    tot = gw @ gw
    return [1.0 - cum[min(k, len(cum)) - 1] / tot for k in ks]


def one(arg):
    data, name, cutoff, space = arg
    d = torch.load(f"{data}/{name}_ProstT5_data.pt", map_location="cpu", weights_only=False)
    cov = np.asarray(d["data"][0][2], dtype=np.float64)
    xyz = torch.as_tensor(d["ref"]).double().numpy().reshape(-1, 3)
    g_all = torch.as_tensor(d["eigvects"]).double().numpy()[:, :N_GT]
    n = len(xyz)
    assert len(cov) == n and g_all.shape[0] == 3 * n, (name, len(cov), n, g_all.shape)
    n_cov = int(np.count_nonzero(cov))
    vals, modes, q, leak, rmin, min_deg, n_con = anm_modes(xyz, cutoff, space)
    m = modes.shape[1]
    kmax = min(max(KS), m)
    w = np.repeat(cov, 3)
    sw = np.sqrt(w)
    rng = np.random.default_rng(zlib.crc32(name.encode()))
    rnd = rng.standard_normal((3 * n, kmax))
    rnd -= q @ (q.T @ rnd)
    if space == "torsion":
        rnd = modes @ (modes.T @ rnd)
    soft, stiff = sw[:, None] * modes[:, :kmax], sw[:, None] * modes[:, ::-1][:, :kmax]
    rndw = sw[:, None] * rnd
    comb, rand, stf, single, single_rot, rigid_share, inside = [], [], [], [], [], [], []
    for j in range(g_all.shape[1]):
        g = g_all[:, j]
        gw = sw * g
        tot = gw @ gw
        if tot < 1e-12:
            continue
        rigid_share.append(float(((q.T @ g) ** 2).sum() / (g @ g)))
        inside.append(float(((modes.T @ g) ** 2).sum() / (g @ g)))
        comb.append(nested_residual(soft, gw, KS))
        rand.append(nested_residual(rndw, gw, KS))
        stf.append(nested_residual(stiff, gw, KS))
        p = modes[:, :kmax]
        den = (w[:, None] * p ** 2).sum(0) * tot
        e = 1.0 - ((w * g) @ p) ** 2 / den
        gm = (w * g).reshape(n, 3)
        s = np.linalg.svd(np.einsum("ra,rkb->kab", gm, p.T.reshape(kmax, n, 3).transpose(1, 0, 2)),
                          compute_uv=False)
        er = 1.0 - s.sum(-1) ** 2 / den
        single.append([e[:min(k, kmax)].min() for k in KS])
        single_rot.append([er[:min(k, kmax)].min() for k in KS])
    comb, rand, stf = np.array(comb), np.array(rand), np.array(stf)
    single, single_rot = np.array(single), np.array(single_rot)
    extra_zero = int((vals < 1e-9 * vals[-1]).sum())
    rows = []
    for i, k in enumerate(KS):
        rows.append([name, n, n_cov, len(comb), k, f"{comb[:, i].min():.6f}", f"{comb[0, i]:.6f}",
                     f"{single[:, i].min():.6f}", f"{single_rot[:, i].min():.6f}",
                     f"{rand[:, i].min():.6f}", f"{stf[:, i].min():.6f}", extra_zero,
                     f"{max(rigid_share):.3e}", f"{leak:.2e}", f"{rmin:.2e}", min_deg,
                     m, n_con, f"{inside[0]:.6f}", f"{min(inside):.6f}"])
    return rows


def main():
    data, lst, out, cutoff = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
    procs = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    space = sys.argv[6] if len(sys.argv) > 6 else "cart"
    assert space in ("cart", "torsion"), space
    names = [x.strip() for x in open(lst) if x.strip()]
    hdr = ["protein", "n_res", "n_covered", "n_gt", "k", "comb_min", "comb_gt1", "single_min",
           "single_rot", "rand_min", "stiff_min", "extra_zero_modes", "gt_rigid_share_max",
           "rigid_leak", "rigid_rank_min", "min_contacts", "n_modes", "n_dist_constraints",
           "gt1_share_inside_space", "gt_share_inside_space_min"]
    with Pool(procs) as pool, open(out + ".tmp", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(hdr)
        for i, rows in enumerate(pool.imap(one, [(data, n, cutoff, space) for n in names], chunksize=4)):
            wr.writerows(rows)
            if i % 100 == 0:
                print(i, rows[0][0], rows[0][1], flush=True)
    os.replace(out + ".tmp", out)
    print(f"CEILING DONE space {space} cutoff {cutoff} proteins {len(names)}")


if __name__ == "__main__":
    main()

"""Elastic network of a protein structure, shared by experiments 3 and 4 (exp34/PLAN.md).

The network has one node per C-alpha atom and a unit spring between every pair of atoms
closer than the cutoff. For a motion x (one 3D displacement per atom) its spring energy is

    energy(x) = sum over springs (i, j) of ((x_j - x_i) . u_ij)^2 ,   u_ij = unit vector i -> j

which equals x^T H x for the stiffness matrix H of explore/nma_ceiling.py. The stiffness of a
motion is its energy divided by its squared size (rigid part removed) and by the network's
mean eigenvalue 2 * springs / (3 * atoms): 0 for a rigid motion, 1 on average for a random
direction. It does not depend on the motion's sign or scale.

numpy functions (float64) are the reference; the torch function is the batched,
differentiable form the loss of experiment 3 uses. tests: exp34/scripts/test_enm.py.
"""
import numpy as np

try:
    import torch
except ImportError:  # the numpy half works without torch
    torch = None


# ----------------------------------------------------------------------------- numpy
def springs(xyz, cutoff, valid=None):
    """Springs between atoms closer than the cutoff. Atoms with valid False get none.
    Returns (i, j, u) with i < j and u the unit vectors from atom i to atom j."""
    xyz = np.asarray(xyz, dtype=np.float64)
    d = xyz[None, :, :] - xyz[:, None, :]            # d[i, j] = xyz[j] - xyz[i]
    d2 = (d ** 2).sum(-1)
    m = (d2 < cutoff ** 2) & (d2 > 0)
    if valid is not None:
        valid = np.asarray(valid, dtype=bool)
        m &= valid[:, None] & valid[None, :]
    i, j = np.nonzero(np.triu(m, 1))
    return i, j, d[i, j] / np.sqrt(d2[i, j])[:, None]


def energy(x, i, j, u):
    """Spring energy of the motion x (n x 3)."""
    x = np.asarray(x, dtype=np.float64).reshape(-1, 3)
    return float(((((x[j] - x[i]) * u).sum(-1)) ** 2).sum())


def rigid_basis(xyz, valid=None):
    """Orthonormal basis (3n x 6) of the translations and rotations of the valid atoms."""
    xyz = np.asarray(xyz, dtype=np.float64)
    n = len(xyz)
    v = np.ones(n, dtype=bool) if valid is None else np.asarray(valid, dtype=bool)
    c = (xyz - xyz[v].mean(0)) * v[:, None]
    b = np.zeros((3 * n, 6))
    for a in range(3):
        b[a::3, a] = v
    x, y, z = c[:, 0], c[:, 1], c[:, 2]
    zero = np.zeros(n)
    for a, rot in enumerate((np.stack([zero, -z, y], 1), np.stack([z, zero, -x], 1),
                             np.stack([-y, x, zero], 1))):
        b[:, 3 + a] = rot.reshape(-1)
    q, _ = np.linalg.qr(b)
    return q


def stiffness(x, xyz, cutoff, valid=None):
    """Stiffness of the motion x (n x 3) on the structure xyz. Returns (stiffness, springs)."""
    xyz = np.asarray(xyz, dtype=np.float64)
    n = len(xyz)
    v = np.ones(n, dtype=bool) if valid is None else np.asarray(valid, dtype=bool)
    i, j, u = springs(xyz, cutoff, v)
    xv = (np.asarray(x, dtype=np.float64).reshape(n, 3) * v[:, None]).reshape(-1)
    q = rigid_basis(xyz, v)
    xr = xv - q @ (q.T @ xv)
    lam_bar = 2.0 * len(i) / (3.0 * v.sum())
    return energy(xv, i, j, u) / (lam_bar * (xr @ xr)), len(i)


def soft_modes(xyz, cutoff, k=20):
    """The k softest non-rigid modes of the network on all atoms of xyz, softest first.
    Returns (eigenvalues (k,), modes (3n x k, orthonormal columns), number of zero-energy modes
    beyond the 6 rigid ones). Same construction as explore/nma_ceiling.py, anm_modes."""
    xyz = np.asarray(xyz, dtype=np.float64)
    n = len(xyz)
    i, j, u = springs(xyz, cutoff)
    h = np.zeros((n, n, 3, 3))
    uu = u[:, :, None] * u[:, None, :]
    h[i, j] = -uu
    h[j, i] = -uu
    idx = np.arange(n)
    h[idx, idx] = -h.sum(1)
    h = h.transpose(0, 2, 1, 3).reshape(3 * n, 3 * n)
    q = rigid_basis(xyz)
    shift = np.trace(h) + 1.0          # sends the 6 rigid modes above every other eigenvalue
    vals, vecs = np.linalg.eigh(h + shift * (q @ q.T))
    vals, vecs = vals[:-6], vecs[:, :-6]
    extra_zero = int((vals < 1e-9 * vals[-1]).sum())
    return vals[:k], vecs[:, :k], extra_zero


def nsse(pred, truth, weight):
    """SeaMoon's normalised error of one predicted motion against one true motion, in the
    frame they are given in (no rotation): squared error after the optimal scale, divided by
    the error of a zero prediction. pred, truth: (n, 3); weight: (n,) coverage."""
    w = np.repeat(np.asarray(weight, dtype=np.float64), 3)
    p = np.asarray(pred, dtype=np.float64).reshape(-1)
    g = np.asarray(truth, dtype=np.float64).reshape(-1)
    den = ((w * p) @ p) * ((w * g) @ g)
    if den <= 0:
        return 1.0
    return 1.0 - ((w * g) @ p) ** 2 / den


# ----------------------------------------------------------------------------- torch
def stiffness_torch(x, ref, valid, cutoff, eps=1e-12):
    """Batched, differentiable stiffness.

    x      (B, K, L, 3)  K motions per protein, in the frame of ref
    ref    (B, L, 3)     C-alpha coordinates (padded)
    valid  (B, L) bool   atoms that carry springs (False for padding and zero coverage)
    Returns (B, K). The gradient flows to x only.
    """
    b_, k_, l_, _ = x.shape
    ref = ref.detach().to(x.dtype)
    valid = valid.bool()
    with torch.no_grad():
        d2 = torch.cdist(ref, ref) ** 2
        m = (d2 < cutoff ** 2) & (d2 > 0) & valid[:, :, None] & valid[:, None, :]
        m = torch.triu(m, 1)
        b, i, j = m.nonzero(as_tuple=True)
        u = ref[b, j] - ref[b, i]
        u = u / u.norm(dim=-1, keepdim=True)
        n_spr = torch.zeros(b_, dtype=x.dtype, device=x.device).index_add_(
            0, b, torch.ones(len(b), dtype=x.dtype, device=x.device))
        n_val = valid.sum(1).to(x.dtype)
        lam_bar = 2.0 * n_spr / (3.0 * n_val)
        # rigid basis of the valid atoms: 3 translations and 3 rotations, orthonormalised
        vf = valid.to(x.dtype)
        c = (ref * vf[..., None]).sum(1) / n_val[:, None]
        r = (ref - c[:, None, :]) * vf[..., None]
        eye = torch.eye(3, dtype=x.dtype, device=x.device)
        trans = vf[:, None, :, None] * eye[None, :, None, :]                    # (B, 3, L, 3)
        rot = torch.cross(eye[None, :, None, :].expand(b_, 3, l_, 3),
                          r[:, None, :, :].expand(b_, 3, l_, 3), dim=-1)        # (B, 3, L, 3)
        basis = torch.cat([trans, rot], 1).reshape(b_, 6, 3 * l_).transpose(1, 2)
        q, _ = torch.linalg.qr(basis)                                           # (B, 3L, 6)
    xv = x * vf[:, None, :, None]
    dx = xv[b, :, j, :] - xv[b, :, i, :]                                        # (E, K, 3)
    s = ((dx * u[:, None, :]).sum(-1)) ** 2                                     # (E, K)
    e = torch.zeros(b_, k_, dtype=x.dtype, device=x.device).index_add_(0, b, s)
    flat = xv.reshape(b_, k_, 3 * l_)
    coef = torch.einsum("bnr,bkn->bkr", q, flat)
    size = (flat ** 2).sum(-1) - (coef ** 2).sum(-1)
    return e / (lam_bar[:, None] * size.clamp_min(eps))

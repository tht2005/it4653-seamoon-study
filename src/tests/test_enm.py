"""Tests of exp34/scripts/enm.py against the ceiling script (explore/nma_ceiling.py) on the
10 proteins bundled with SeaMoon. CPU only, float64. Exit code 1 if any test fails.

Usage: python -I test_enm.py <dir with nma_ceiling.py> <dir with the 10 *_ProstT5_data.pt> [cutoff]
"""
import glob
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.abspath(sys.argv[1]))
import numpy as np  # noqa: E402
import torch  # noqa: E402

import enm  # noqa: E402
from nma_ceiling import anm_modes  # noqa: E402

CUT = float(sys.argv[3]) if len(sys.argv) > 3 else 10.0
files = sorted(glob.glob(os.path.join(sys.argv[2], "*_ProstT5_data.pt")))
assert len(files) == 10, files
rng = np.random.default_rng(0)
fails = []
worst = {}


def check(name, value, tol):
    worst[name] = max(worst.get(name, 0.0), float(value))
    if not value <= tol:
        fails.append((name, float(value), tol))


def rand_rot():
    q, _ = np.linalg.qr(rng.standard_normal((3, 3)))
    return q * np.sign(np.linalg.det(q))


prots = []
for f in files:
    d = torch.load(f, map_location="cpu", weights_only=False)
    xyz = torch.as_tensor(d["ref"]).double().numpy().reshape(-1, 3)
    cov = np.asarray(d["data"][0][2], dtype=np.float64)
    prots.append((os.path.basename(f)[:-len("_ProstT5_data.pt")], xyz, cov))

for name, xyz, cov in prots:
    n = len(xyz)
    i, j, u = enm.springs(xyz, CUT)
    vals, vecs = anm_modes(xyz, CUT)[:2]
    scale = vals[-1]
    # T1 rigid motions cost nothing
    t = np.tile(rng.standard_normal(3), (n, 1))
    w = rng.standard_normal(3)
    r = np.cross(w, xyz - xyz.mean(0))
    check("T1 rigid energy / top eigenvalue", max(enm.energy(t, i, j, u), enm.energy(r, i, j, u)) / scale, 1e-9)
    y = rng.standard_normal((n, 3))
    s0 = enm.stiffness(y, xyz, CUT)[0]
    check("T1 adding a rigid motion changes stiffness", abs(enm.stiffness(y + 3.0 * t + 0.2 * r, xyz, CUT)[0] - s0) / s0, 1e-9)
    # T2 energy equals x^T H x, with H rebuilt from the ceiling script's eigen-decomposition
    x = rng.standard_normal((n, 3))
    ref_e = float((vals * (vecs.T @ x.reshape(-1)) ** 2).sum())
    check("T2 |energy - xHx| / xHx", abs(enm.energy(x, i, j, u) - ref_e) / ref_e, 1e-9)
    # T3 softest mode: energy = eigenvalue; mean eigenvalue = 2 springs / 3n; stiffness = ratio
    k0 = int((vals < 1e-9 * scale).sum())          # skip zero-energy modes
    v1 = vecs[:, k0].reshape(n, 3)
    check("T3 |energy(v1) - lambda1| / lambda1", abs(enm.energy(v1, i, j, u) - vals[k0]) / vals[k0], 1e-8)
    lam_bar = 2.0 * len(i) / (3.0 * n)
    check("T3 |trace/3n - lam_bar| / lam_bar", abs(vals.sum() / (3 * n) - lam_bar) / lam_bar, 1e-9)
    st, ns = enm.stiffness(v1, xyz, CUT)
    check("T3 |stiffness(v1) - lambda1/lam_bar| rel", abs(st - vals[k0] / lam_bar) / (vals[k0] / lam_bar), 1e-8)
    assert ns == len(i)
    # T4 rotating structure and motion together changes nothing; sign and scale change nothing
    rm = rand_rot()
    st_x = enm.stiffness(x, xyz, CUT)[0]
    check("T4 rotation", abs(enm.stiffness(x @ rm.T, xyz @ rm.T + 5.0, CUT)[0] - st_x) / st_x, 1e-9)
    check("T4 sign and scale", abs(enm.stiffness(-3.7 * x, xyz, CUT)[0] - st_x) / st_x, 1e-12)
    # T5 soft_modes agrees with the ceiling script: eigenvalues, and the span when it is defined
    sv, sm, zero = enm.soft_modes(xyz, CUT, 20)
    k = len(sv)
    check("T5 eigenvalues", np.abs(sv - vals[:k]).max() / scale, 1e-9)
    check("T5 orthonormal", np.abs(sm.T @ sm - np.eye(k)).max(), 1e-9)
    assert zero == k0, (name, zero, k0)
    if len(vals) > k and vals[k] - vals[k - 1] > 1e-6 * scale:
        check("T5 span", np.abs(sm @ sm.T - vecs[:, :k] @ vecs[:, :k].T).max(), 1e-6)
    # T8 a random direction has stiffness 1 on average (rigid part removed, so about 3n/(3n-6))
    mean = np.mean([enm.stiffness(rng.standard_normal((n, 3)), xyz, CUT)[0] for _ in range(200)])
    check("T8 |mean random stiffness - 3n/(3n-6)|", abs(mean - 3 * n / (3 * n - 6)), 0.05)

# T6 torch (batched, padded, with masks) equals numpy
lmax = max(len(p[1]) for p in prots)
bsz, kk = len(prots), 3
ref = torch.zeros(bsz, lmax, 3, dtype=torch.float64)
valid = torch.zeros(bsz, lmax, dtype=torch.bool)
x = torch.zeros(bsz, kk, lmax, 3, dtype=torch.float64)
expect = np.zeros((bsz, kk))
for b, (name, xyz, cov) in enumerate(prots):
    n = len(xyz)
    v = cov > 0
    if b % 2 == 0:                      # also exercise masks that drop atoms inside the chain
        v = v & (rng.random(n) > 0.1)
    ref[b, :n] = torch.from_numpy(xyz)
    valid[b, :n] = torch.from_numpy(v)
    xb = rng.standard_normal((kk, n, 3))
    x[b, :, :n] = torch.from_numpy(xb)
    x[b, :, n:] = 7.0                   # garbage in the padding must not matter
    for q in range(kk):
        expect[b, q] = enm.stiffness(xb[q], xyz, CUT, v)[0]
got = enm.stiffness_torch(x, ref, valid, CUT).numpy()
check("T6 torch vs numpy, relative", np.abs(got - expect).max() / np.abs(expect).max(), 1e-9)
got32 = enm.stiffness_torch(x.float(), ref.float(), valid, CUT).numpy()
check("T6 torch float32 vs numpy, relative", (np.abs(got32 - expect) / expect).max(), 2e-3)

# T7 gradient check on a short chain
n = 30
xs = torch.from_numpy(rng.standard_normal((1, 2, n, 3))).requires_grad_(True)
rs = torch.from_numpy(prots[0][1][:n]).unsqueeze(0)
vs = torch.ones(1, n, dtype=torch.bool)
ok = torch.autograd.gradcheck(lambda t: enm.stiffness_torch(t, rs, vs, CUT), (xs,), eps=1e-6, atol=1e-6)
check("T7 gradcheck failed", 0.0 if ok else 1.0, 0.0)

# T9 nsse: a scaled or flipped copy has error 0; an orthogonal motion has error 1
g = rng.standard_normal((50, 3))
wgt = rng.random(50)
check("T9 nsse(scaled copy)", abs(enm.nsse(-2.5 * g, g, wgt)), 1e-12)
o = rng.standard_normal((50, 3))
o -= g * ((np.repeat(wgt, 3) * g.reshape(-1)) @ o.reshape(-1)) / ((np.repeat(wgt, 3) * g.reshape(-1)) @ g.reshape(-1))
check("T9 |nsse(orthogonal) - 1|", abs(enm.nsse(o, g, wgt) - 1.0), 1e-12)

print(f"cutoff {CUT}; proteins {len(prots)}; residues {min(len(p[1]) for p in prots)} to {lmax}")
for k_, v_ in worst.items():
    print(f"  {k_:45s} worst {v_:.3e}")
if fails:
    for f_ in fails:
        print("FAIL", f_)
    sys.exit(1)
print("ALL ENM TESTS PASS")

"""Tests of exp34/scripts/modes_model.py on the 10 proteins bundled with SeaMoon. CPU only,
float64 except the overfit test. Exit code 1 if any test fails.

Usage: python -I test_modes_model.py <seamoon code> <dir with the 10 *_ProstT5_data.pt>
                                     <ceiling csv of the same 10 proteins at this cutoff> [cutoff]
"""
import copy
import csv
import glob
import os
import shutil
import sys
import tempfile

code, data, ceil_csv = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), sys.argv[3]
CUT = float(sys.argv[4]) if len(sys.argv) > 4 else 10.0
sys.path.insert(0, code)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import torch  # noqa: E402

import enm  # noqa: E402
import modes_model as mm  # noqa: E402
from seamoon.model.neural_net import ConvHead  # noqa: E402

torch.manual_seed(0)
rng = np.random.default_rng(0)
fails, worst = [], {}


def check(name, value, tol):
    worst[name] = max(worst.get(name, 0.0), float(value))
    if not value <= tol:
        fails.append((name, float(value), tol))


names = sorted(os.path.basename(f)[:-len("_ProstT5_data.pt")] for f in glob.glob(f"{data}/*_ProstT5_data.pt"))
assert len(names) == 10, names
ceil = {}
with open(ceil_csv, newline="") as f:
    for r in csv.DictReader(f):
        ceil[r["protein"], int(r["k"])] = r
tmp = tempfile.mkdtemp(dir=os.environ.get("TMPDIR"))
lst = f"{tmp}/ids.txt"
open(lst, "w").write("\n".join(names) + "\n")
zeros = {}
for n_ in names:
    d = torch.load(f"{data}/{n_}_ProstT5_data.pt", map_location="cpu", weights_only=False)
    xyz = torch.as_tensor(d["ref"]).double().numpy().reshape(-1, 3)
    vals, modes, zero = enm.soft_modes(xyz, CUT, 20)
    zeros[n_] = zero
    np.savez(f"{tmp}/{n_}.npz", vals=vals, modes=modes, zero=np.int64(zero))       # float64 modes for the tests
ds = mm.ModesDataset(lst, data, tmp)
batch = mm.collate([ds[i] for i in range(len(ds))])
shutil.rmtree(tmp)
emb, lengths = batch["emb"].double(), batch["seq_lengths"]
ref = batch["ref"].double().reshape(len(names), -1, 3)
V, vals = batch["modes"].double(), batch["mode_vals"].double()
truth, cov = batch["eigvects"].reshape(len(names), 3, -1, 3).double(), batch["coverage"].double()
B, L = ref.shape[:2]

# M1 the scorer, fed the 3 softest modes, reproduces the ceiling table (best single mode, k = 3)
x3 = V[..., :3].permute(0, 3, 1, 2)                                                 # (B, 3, L, 3)
got = mm.nsse_matrix(x3, truth, cov).flatten(1).min(1).values.numpy()
skipped = 0
for i, n_ in enumerate(names):
    if zeros[n_] > 1:          # the basis of several zero-energy modes is arbitrary: single modes differ
        skipped += 1
        continue
    check("M1 |best single of 3 - ceiling table|", abs(got[i] - float(ceil[n_, 3]["single_min"])), 2e-5)
# M2 fed the coefficients fitted to the truth, it reproduces the ceiling of 20 modes
for i, n_ in enumerate(names):
    n = int(lengths[i])
    v = V[i, :n].reshape(3 * n, 20).numpy()
    sw = np.sqrt(np.repeat(cov[i, :n].numpy(), 3))
    best = 9.0
    for t in range(3):
        g = truth[i, t, :n].reshape(-1).numpy()
        c = np.linalg.lstsq(sw[:, None] * v, sw * g, rcond=None)[0]
        x = torch.from_numpy((v @ c).reshape(1, 1, n, 3))
        best = min(best, float(mm.nsse_matrix(x, truth[i:i + 1, t:t + 1, :n], cov[i:i + 1, :n])))
        check("M9 nsse_matrix vs numpy", abs(float(mm.nsse_matrix(x, truth[i:i + 1, t:t + 1, :n], cov[i:i + 1, :n]))
                                             - enm.nsse((v @ c).reshape(n, 3), truth[i, t, :n].numpy(), cov[i, :n].numpy())), 1e-10)
    check("M2 |fitted mix - ceiling table|", abs(best - float(ceil[n_, 20]["comb_min"])), 2e-5)

# M8 frames: orthonormal, right-handed, and they turn with the structure
fr, fallback = mm.local_frames(ref, lengths)
eye = torch.eye(3, dtype=torch.float64)
check("M8 frames orthonormal", float((fr.transpose(-1, -2) @ fr - eye).abs().max()), 1e-10)
check("M8 |det - 1|", float((torch.linalg.det(fr) - 1).abs().max()), 1e-10)
q, _ = torch.linalg.qr(torch.randn(3, 3, dtype=torch.float64))
R = q * torch.sign(torch.linalg.det(q))
mask = (torch.arange(L)[None, :] < lengths[:, None])
ref_r = (ref @ R.T + torch.tensor([3.0, -2.0, 7.0], dtype=torch.float64)) * mask[..., None]
fr_r, _ = mm.local_frames(ref_r, lengths)
check("M8 frames(R ref) = R frames(ref)", float(((fr_r - R @ fr) * mask[..., None, None]).abs().max()), 1e-9)

plain = mm.ModeMixer(dropout=0.8, gate=False).double().eval()
gated = mm.ModeMixer(dropout=0.8, gate=True).double().eval()
gated.trunk.load_state_dict(plain.trunk.state_dict())
free = mm.ModeMixer(dropout=0.8, project=False).double().eval()
free.trunk.load_state_dict(plain.trunk.state_dict())
with torch.no_grad():
    # M0 the trunk is SeaMoon's ConvHead
    head = ConvHead(in_features=1024, num_modes=3, hidden_sizes=[256, 128, 64], kernel_sizes=[1, 15, 31],
                    dropout_coeff=0.8).double().eval()
    head.load_state_dict(plain.trunk.state_dict())
    check("M0 trunk vs ConvHead", float((plain.trunk(emb, lengths)[0] - head(emb, lengths)).abs().max()), 0.0)
    x0, c0 = plain(emb, lengths, ref, V, vals)
    scale = float(x0.abs().max())
    # M6 a fresh gate is the identity
    xg0, _ = gated(emb, lengths, ref, V, vals)
    # the bias that makes softplus equal 1 is set in float32, so the identity holds to about 1e-8
    check("M6 fresh gate changes the output", float((xg0 - x0).abs().max()) / scale, 1e-7)
    # M5 the coefficient path is the projection of the free field
    y, _ = free(emb, lengths, ref, V, vals)
    proj = torch.einsum("blak,bjk->bjla", V, torch.einsum("blak,bjla->bjk", V, y))
    check("M5 x vs V V^T y", float((x0 - proj).abs().max()) / scale, 1e-12)
    check("M5 padding is not zero", float((x0 * (~mask)[:, None, :, None]).abs().max()), 0.0)
    # give the gate non-trivial weights for the remaining tests
    torch.nn.init.normal_(gated.gate_net[2].weight, std=0.5)
    xg, cg = gated(emb, lengths, ref, V, vals)
    check("M6 gate with weights still the identity", float(float((xg - x0).abs().max()) / scale < 1e-3), 0.0)
    for tag, model, xr, cr in (("plain", plain, x0, c0), ("gated", gated, xg, cg)):
        # M3 rotating the structure (with its modes) leaves the coefficients and turns the motion
        V_r = torch.einsum("ac,blck->blak", R, V)
        x1, c1 = model(emb, lengths, ref_r, V_r, vals)
        check(f"M3 {tag}: coefficients after rotation", float((c1 - cr).abs().max()) / float(cr.abs().max()), 1e-9)
        check(f"M3 {tag}: motion turns with the structure", float((x1 - xr @ R.T).abs().max()) / scale, 1e-9)
        # M4 flipping and reordering the modes leaves the motion
        perm = torch.randperm(20)
        sign = (torch.randint(0, 2, (20,)) * 2 - 1).double()
        x2, _ = model(emb, lengths, ref, V[..., perm] * sign, vals[:, perm] if tag == "plain" else vals[:, perm])
        if tag == "plain":
            check("M4 plain: flipped and reordered modes", float((x2 - xr).abs().max()) / scale, 1e-9)
        x2s, _ = model(emb, lengths, ref, V * sign, vals)
        check(f"M4 {tag}: flipped modes", float((x2s - xr).abs().max()) / scale, 1e-9)
        qm, _ = torch.linalg.qr(torch.randn(20, 20, dtype=torch.float64))
        x3_, _ = model(emb, lengths, ref, V @ qm, vals)
        d = float((x3_ - xr).abs().max()) / scale
        if tag == "plain":
            check("M4 plain: re-mixed modes", d, 1e-9)
        else:
            remix_gated = d
    # the gate under a reordering: the eigenvalues move with the modes; the last one is its scale
    perm = torch.cat([torch.randperm(19), torch.tensor([19])])
    x4, _ = gated(emb, lengths, ref, V[..., perm], vals[:, perm])
    check("M4 gated: reordered modes (stiffest kept last)", float((x4 - xg).abs().max()) / scale, 1e-9)
    # M9 the loss ignores the order, sign and scale of the predictions
    l0 = mm.frame_loss(x0, truth, cov)
    l1 = mm.frame_loss(x0[:, [2, 0, 1]] * torch.tensor([-1.0, 2.0, 0.3], dtype=torch.float64)[None, :, None, None], truth, cov)
    check("M9 loss under reorder, flip, rescale", float((l0 - l1).abs().max()), 1e-10)
    e = mm.nsse_matrix(x0, truth, cov)
    n_cov = torch.count_nonzero(cov, dim=1).double()
    gg = (cov[:, None, :, None] * truth ** 2).sum((2, 3))
    diag = sum(e[:, j, j] * gg[:, j] for j in range(3)) / n_cov
    check("M9 loss above the identity ordering", float((l0 - diag).clamp_min(0).max()), 1e-10)

# M10 (12 December) the gate ignores the scale of the trunk's features: scaling them by 1e6 leaves the motion unchanged
_fwd = gated.trunk.forward
xg_ref, _ = gated(emb, lengths, ref, V, vals)
gated.trunk.forward = lambda e, l: (lambda r: (r[0], r[1] * 1e6))(_fwd(e, l))
xg_big, _ = gated(emb, lengths, ref, V, vals)
gated.trunk.forward = _fwd
check("M10 gate depends on the trunk features' scale", float((xg_big - xg_ref).abs().max()) / scale, 1e-9)

# M6b a fresh gate receives a gradient, so it can leave the identity
fresh = mm.ModeMixer(dropout=0.0, gate=True).double()
mm.frame_loss(fresh(emb, lengths, ref, V, vals)[0], truth, cov).mean().backward()
gnorm = float(fresh.gate_net[2].weight.grad.norm())
check("M6b gate gradient is zero", float(gnorm == 0.0), 0.0)

# M7 the network can fit these 10 proteins (float32, no dropout, 300 Adam steps)
for tag, gate in (("plain", False), ("gated", True)):
    torch.manual_seed(1)
    net = mm.ModeMixer(dropout=0.0, gate=gate)
    opt = torch.optim.Adam(net.parameters(), lr=1e-3)
    args = (emb.float(), lengths, ref.float(), V.float(), vals.float())
    tr32, cov32 = truth.float(), cov.float()
    first = None
    for step in range(300):
        loss = mm.frame_loss(net(*args)[0], tr32, cov32).mean()
        first = float(loss) if first is None else first
        loss.backward()
        opt.step()
        opt.zero_grad()
    with torch.no_grad():
        succ = int((mm.nsse_matrix(net(*args)[0], tr32, cov32).flatten(1).min(1).values < 0.6).sum())
    ceil20 = sum(float(ceil[n_, 20]["comb_min"]) < 0.6 for n_ in names)
    extra = f"; gate weights moved to norm {float(net.gate_net[2].weight.norm()):.3f}" if gate else ""
    print(f"  M7 {tag}: loss {first:.4f} -> {float(loss):.4f}; successes {succ} of 10 (ceiling of 20 modes: {ceil20}){extra}")
    check(f"M7 {tag}: loss not halved", float(float(loss) > 0.5 * first), 0.0)

print(f"cutoff {CUT}; proteins {B}; padded length {L}; frame fallbacks {int(fallback.sum())}; "
      f"M1 skipped {skipped} proteins with several zero-energy modes; "
      f"parameters plain {sum(p.numel() for p in plain.parameters())}, gated {sum(p.numel() for p in gated.parameters())}")
print(f"  (reported) gradient norm of a fresh gate's output weights: {gnorm:.3e}")
print(f"  (reported, no rule) gated model under a random re-mixing of all 20 modes: motion changes by {remix_gated:.3e} of its size")
for k_, v_ in worst.items():
    print(f"  {k_:52s} worst {v_:.3e}")
if fails:
    for f_ in fails:
        print("FAIL", f_)
    sys.exit(1)
print("ALL MODES MODEL TESTS PASS")

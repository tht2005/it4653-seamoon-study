"""Tests of exp34/scripts/elastic_loss.py on the 10 proteins bundled with SeaMoon. Needs a GPU,
because the upstream loss calls .cuda(); it runs under a memory limit. Exit code 1 on failure.

Usage: python -I test_elastic_loss.py <seamoon code> <dir with the 10 *_ProstT5_data.pt> <cap GB> [cutoff]
"""
import glob
import os
import sys

code, data, cap = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), float(sys.argv[3])
CUT = float(sys.argv[4]) if len(sys.argv) > 4 else 10.0
sys.path.insert(0, code)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import torch  # noqa: E402

total = torch.cuda.get_device_properties(0).total_memory
torch.cuda.set_per_process_memory_fraction(cap * 1e9 / total, 0)
import enm  # noqa: E402
from elastic_loss import ElasticLoss  # noqa: E402
from seamoon.data.data_loader import custom_collate_fn  # noqa: E402
from seamoon.data.data_set import CustomDataset  # noqa: E402
from seamoon.model.loss import CustomLoss  # noqa: E402

names = sorted(os.path.basename(f)[:-len("_ProstT5_data.pt")] for f in glob.glob(f"{data}/*_ProstT5_data.pt"))
assert len(names) == 10, names
lst = f"{os.environ.get('TMPDIR', '/tmp')}/test_elastic_ids_{os.getpid()}.txt"
open(lst, "w").write("\n".join(names) + "\n")
ds = CustomDataset(list_path=lst, precomputed_path=data, emb_model="ProstT5", num_modes=3)
batch = custom_collate_fn([ds[i] for i in range(len(ds))])
os.remove(lst)
eigvects, eigvals = batch["eigvects"].cuda(), batch["eigvals"].cuda().float()
ref, coverage, seq_lengths = batch["ref"].cuda(), batch["coverage"].cuda(), batch["seq_lengths"].cuda()
b, k, t = eigvects.shape
L = t // 3
gen = torch.Generator(device="cuda").manual_seed(0)
# predictions: the truth in an arbitrary frame plus noise, so the fitted rotation is well defined
gt = eigvects.reshape(b, k, L, 3).float()
q, _ = torch.linalg.qr(torch.randn(b, 3, 3, device="cuda", generator=gen))
pred0 = torch.einsum("bij,bklj->bkli", q, gt) + 0.7 * torch.randn(b, k, L, 3, device="cuda", generator=gen)
fails, worst = [], {}


def check(name, value, tol):
    worst[name] = max(worst.get(name, 0.0), float(value))
    if not value <= tol:
        fails.append((name, float(value), tol))


def call(fn, pred, **kw):
    return fn(pred.clone(), eigvects, eigvals, ref, coverage, seq_lengths, 1.0, 0.0, **kw)


base = call(CustomLoss(num_modes=3), pred0)
# E1 coeff 0, monitor off: the upstream loss, exactly
off = call(ElasticLoss(num_modes=3, coeff_elastic=0.0, cutoff=CUT), pred0)
check("E1 |total(coeff 0) - upstream|", abs(float(off["total_loss"]) - float(base["total_loss"])), 0.0)
check("E1 extra keys with coeff 0", float("loss_elastic" in off), 0.0)
# E2 total = upstream + coeff * mean stiffness; stiffness equals the numpy reference
coeff = 0.37
fn = ElasticLoss(num_modes=3, coeff_elastic=coeff, cutoff=CUT)
on = call(fn, pred0)
check("E2 |total - (upstream + coeff * penalty)| rel",
      abs(float(on["total_loss"]) - float(base["total_loss"]) - coeff * float(on["loss_elastic"])) / float(base["total_loss"]), 1e-6)
check("E2 SeaMoon part unchanged", abs(float(on["loss_modes"]) - float(base["loss_modes"])), 0.0)
with torch.no_grad():
    n_cov = torch.count_nonzero(coverage, dim=1)
    mask = (coverage != 0)[:, None, :, None]
    m = pred0.masked_fill(~mask, 0)
    m = m - m.sum(2, keepdim=True) / n_cov[:, None, None, None]
    m = m.masked_fill(~mask, 0)
    rot = fn.find_best_rotation(gt, m, coverage[:, None, :, None].float())[0]
    x_ref = torch.einsum("bji,bklj->bkli", rot, m).double().cpu().numpy()     # R^T x: reference frame
expect = np.zeros(b)
for i in range(b):
    n = int(seq_lengths[i])
    xyz = ref[i].double().cpu().numpy().reshape(-1, 3)[:n]
    v = coverage[i, :n].cpu().numpy() != 0
    expect[i] = np.mean([enm.stiffness(x_ref[i, j, :n], xyz, CUT, v)[0] for j in range(k)])
got = on["individual_loss_elastic"].double().cpu().numpy()
check("E2 stiffness vs numpy in the reference frame, rel", (np.abs(got - expect) / expect).max(), 1e-3)
# E3 gradients: finite, and the penalty contributes
p1 = pred0.clone().requires_grad_(True)
# the upstream loss masks its input in place, so it must not be a leaf
fn(p1 * 1.0, eigvects, eigvals, ref, coverage, seq_lengths, 1.0, 0.0)["total_loss"].backward()
p2 = pred0.clone().requires_grad_(True)
CustomLoss(num_modes=3)(p2 * 1.0, eigvects, eigvals, ref, coverage, seq_lengths, 1.0, 0.0)["total_loss"].backward()
check("E3 non-finite gradient", float(~torch.isfinite(p1.grad).all()), 0.0)
check("E3 penalty gradient missing", float((p1.grad - p2.grad).abs().max() == 0), 0.0)
check("E3 gradient on padding or uncovered residues", float((p1.grad * (~mask)).abs().max()), 0.0)
# E4 the penalty ignores the prediction's frame, sign and order
q2, _ = torch.linalg.qr(torch.randn(b, 3, 3, device="cuda", generator=gen))
ref_pen = on["individual_loss_elastic"]
for name, pred in (("E4 rotated prediction", torch.einsum("bij,bklj->bkli", q2, pred0)),
                   ("E4 one motion's sign flipped", pred0 * torch.tensor([1.0, -1.0, 1.0], device="cuda")[None, :, None, None]),
                   ("E4 motions reordered", pred0[:, [2, 0, 1]]),
                   ("E4 all motions rescaled together", 0.2 * pred0)):
    pen = call(fn, pred)["individual_loss_elastic"]
    check(name + ", rel", float(((pen - ref_pen).abs() / ref_pen).max()), 2e-3)
# Not an invariance: rescaling the motions against each other changes the rotation that the
# SeaMoon loss fits jointly to the three, and with it the frame of the springs. Reported only.
pen = call(fn, pred0 * torch.tensor([0.2, 3.0, 1.0], device="cuda")[None, :, None, None])["individual_loss_elastic"]
rel_rescale = float(((pen - ref_pen).abs() / ref_pen).max())
# E5 monitor: no change to the loss, recorded only outside training
mon = ElasticLoss(num_modes=3, coeff_elastic=0.0, cutoff=CUT, monitor=True)
tr = call(mon, pred0, is_training=True)
va = call(mon, pred0, is_training=False)
mon.flush()
check("E5 monitor changes the loss", abs(float(va["total_loss"]) - float(call(CustomLoss(num_modes=3), pred0, is_training=False)["total_loss"])), 0.0)
check("E5 monitor ran in training", float("loss_elastic" in tr), 0.0)
check("E5 history length is not 1", abs(len(mon.history) - 1), 0.0)
check("E5 |monitored stiffness - penalty|, rel", abs(mon.history[0]["mean_stiffness"] - float(on["loss_elastic"])) / float(on["loss_elastic"]), 1e-5)

print(f"cutoff {CUT}; batch {b} proteins, padded length {L}; upstream loss {float(base['total_loss']):.5f}; "
      f"mean stiffness of the noisy predictions {float(on['loss_elastic']):.4f}; "
      f"peak GPU GB {torch.cuda.max_memory_allocated() / 1e9:.2f}")
print(f"  (reported, no rule) motions rescaled against each other: stiffness changes by up to {rel_rescale:.3e}")
for k_, v_ in worst.items():
    print(f"  {k_:55s} worst {v_:.3e}")
if fails:
    for f_ in fails:
        print("FAIL", f_)
    sys.exit(1)
print("ALL ELASTIC LOSS TESTS PASS")

"""Step 0.2 of exp34/PLAN.md, part 1 (GPU, under a memory limit): predictions of the released
five-reference ProstT5 weights for a list of proteins, in the reference structure's frame.

(a) Runs the repository's own `evaluate`, the path that gave 449 on the test proteins. It
    writes, per protein, the 3 x 3 errors and each prediction rotated onto each true motion.
(b) Runs the repository's training loss on each protein and keeps the rotation the loss fits
    jointly to the 3 predictions. With R the loss's rotation (truth -> prediction frame), the
    prediction in the reference frame is R^T x. Saved to <out>/joint.pt as
    {name: {"x_joint": (3, L, 3) float32, "loss_modes": float, "perm": tuple}}.

Usage: python -I stiff_pred.py <seamoon code> <data dir> <id list> <out dir> <cap GB>
"""
import os
import sys

code, data, lst, out = (os.path.abspath(x) for x in sys.argv[1:5])
cap = float(sys.argv[5])
sys.path.insert(0, code)
import torch  # noqa: E402

total = torch.cuda.get_device_properties(0).total_memory
torch.cuda.set_per_process_memory_fraction(cap * 1e9 / total, 0)
from seamoon.data.data_loader import create_data_loader  # noqa: E402
from seamoon.data.data_set import CustomDataset  # noqa: E402
from seamoon.eval.eval import evaluate  # noqa: E402
from seamoon.model.loss import CustomLoss  # noqa: E402
from seamoon.model.neural_net import HEADS  # noqa: E402
from seamoon.utils.params import load_params  # noqa: E402

W = f"{code}/weights/ProstT5_5ref_2024-06-18_22-46-27/best_model_epoch_257.pt"
CFG = f"{code}/weights/config_ProstT5.json"
os.makedirs(out, exist_ok=True)
evaluate(W, CFG, lst, data, out, batch_size=1, torque_mode=False, infer_only=False, device="cuda")

p = load_params(CFG)
k = p["Model_Configuration"]["num_modes_pred"]
head = HEADS[p["Head"]["head_selection"]](
    in_features=p["Head"]["in_features"], kernel_sizes=p["Head"]["kernel_sizes"], num_modes=k,
    dropout_coeff=p["Training_Configuration"]["dropout"], hidden_sizes=p["Head"]["hidden_sizes"],
    qr_reg=p["Head"]["qr_reg"], use_bn=p["Head"]["use_bn"]).cuda()
head.load_state_dict(torch.load(W, map_location="cuda", weights_only=False))
head.eval()
ds = CustomDataset(list_path=lst, precomputed_path=data, emb_model=p["Model_Configuration"]["emb_model"], num_modes=k)
dl = create_data_loader(ds, batch_size=1, num_workers=1, pin_memory=False, noise_std=0)
loss_fn = CustomLoss(num_modes=k)
res = {}
with torch.no_grad():
    for batch in dl:
        emb, seq_lengths = batch["emb"].cuda().float(), batch["seq_lengths"].cuda()
        eigvects, eigvals = batch["eigvects"].cuda(), batch["eigvals"].cuda().float()
        ref, coverage = batch["ref"].cuda(), batch["coverage"].cuda()
        modes = head(emb, seq_lengths)
        ld = loss_fn(modes.clone(), eigvects, eigvals, ref, coverage, seq_lengths, 1.0, 0.0, is_training=False)
        # the same preparation as CustomLoss.__call__, then the rotation it fits
        n_cov = torch.count_nonzero(coverage, dim=1)
        mask = (coverage != 0)[:, None, :, None]
        m = modes.float().masked_fill(~mask, 0)
        m = m - m.sum(2, keepdim=True) / n_cov[:, None, None, None]
        m = m.masked_fill(~mask, 0)
        b, kk, t = eigvects.shape
        gt = eigvects.reshape(b, kk, t // 3, 3).float()
        rot, _, perms, _ = loss_fn.find_best_rotation(gt, m, coverage[:, None, :, None].float())
        xj = torch.einsum("bji,bklj->bkli", rot, m)
        res[batch["full_name"][0]] = {"x_joint": xj[0].cpu().numpy().astype("float32"),
                                      "loss_modes": float(ld["individual_loss_modes"][0]),
                                      "perm": tuple(int(v) for v in perms[0])}
torch.save(res, f"{out}/joint.pt")
print(f"STIFF PRED DONE proteins {len(res)} peak allocated GB {torch.cuda.max_memory_allocated() / 1e9:.2f} "
      f"reserved GB {torch.cuda.max_memory_reserved() / 1e9:.2f}")

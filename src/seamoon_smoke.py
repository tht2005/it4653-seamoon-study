# Smoke test of the released SeaMoon weights on the 10 precomputed test proteins that
# ship in the repository, on CPU. Compares each protein's best NSSE (minimum over the
# 3 predictions x 3 ground-truth motions) with the authors' published value.
#   git clone https://github.com/PhyloSofS-Team/seamoon.git   (commit 57ff0b5, 2025-06-07)
#   uv venv --python 3.11 <venv>
#   uv pip install --python <venv>/bin/python --index-url https://download.pytorch.org/whl/cpu torch==2.3.1
#   uv pip install --python <venv>/bin/python numpy==2.1.1 tqdm==4.66.4
#   <venv>/bin/python -I explore/seamoon_smoke.py <path-to>/seamoon <output-dir>
# The repository's .pt files are pickles; their referenced globals were listed with
# pickletools first (torch and numpy rebuild functions only).
import csv, glob, os, sys

root, out = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
sys.path.insert(0, root)
import torch
from seamoon.eval.eval import evaluate
from seamoon.model.neural_net import HEADS
from seamoon.utils.params import load_params

RUNS = [
    ("ProstT5 x5", "weights/ProstT5_5ref_2024-06-18_22-46-27/best_model_epoch_257.pt", "t5_test_3v3_5ref"),
    ("ProstT5 x1", "weights/ProstT5_2024-06-18_13-34-36/best_model_epoch_365.pt", "t5_test_3v3_1ref"),
]
cfg = f"{root}/weights/config_ProstT5.json"
p = load_params(cfg)
head = HEADS[p["Head"]["head_selection"]](
    in_features=p["Head"]["in_features"], kernel_sizes=p["Head"]["kernel_sizes"],
    num_modes=p["Model_Configuration"]["num_modes_pred"], hidden_sizes=p["Head"]["hidden_sizes"],
    qr_reg=p["Head"]["qr_reg"], use_bn=p["Head"]["use_bn"])
print("torch", torch.__version__, "| trainable parameters:", sum(x.numel() for x in head.parameters()))
for k, v in head.state_dict().items():
    print("  ", k, tuple(v.shape))

names = [x.strip() for x in open(f"{root}/data_test/split/test_list.txt") if x.strip()]
for label, weights, pub_file in RUNS:
    evaluate(f"{root}/{weights}", cfg, f"{root}/data_test/split/test_list.txt",
             f"{root}/data_test/training_data", out, batch_size=1, torque_mode=False,
             infer_only=False, device="cpu")
    pub = {}
    with open(f"{root}/utils/results/{pub_file}.csv", newline="") as f:
        for r in list(csv.reader(f))[1:]:
            pub[r[0]] = min(pub.get(r[0], 9.0), float(r[3]))
    model_name = weights.split("/")[-2]
    print(f"\n{label}: protein, best NSSE here, published, difference")
    worst = 0.0
    for n in names:
        with open(f"{out}/{model_name}/{n}_losses.csv", newline="") as f:
            mine = min(float(x) for r in list(csv.reader(f))[1:] for x in r[1:])
        d = mine - pub[n]
        worst = max(worst, abs(d))
        print(f"  {n:16s} {mine:.6f}  {pub[n]:.6f}  {d:+.1e}  {'success' if mine < 0.6 else ''}")
    print(f"  largest absolute difference: {worst:.1e}")

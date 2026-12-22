#!/bin/bash
# Step 1. Folders, the SeaMoon code at 57ff0b5, a venv with the pins the check needs,
# the four Zenodo split lists, and the CPU smoke test on the 10 bundled proteins.
source "$(dirname "$0")/common.sh"
set -e
mkdir -p code downloads/parts data lists runs tools results
[[ -d code/seamoon/.git ]] || git clone -q https://github.com/PhyloSofS-Team/seamoon.git code/seamoon
git -C code/seamoon checkout -q 57ff0b5
git -C code/seamoon log --oneline -1
[[ -x venv/bin/python ]] || python3 -m venv venv
venv/bin/pip install -q --index-url https://download.pytorch.org/whl/cu121 torch==2.3.1
venv/bin/pip install -q numpy==2.1.1 tqdm==4.66.4 typer==0.12.5 tensorboard==2.17.0
venv/bin/python -I -c 'import torch, numpy; print("torch", torch.__version__, "cuda", torch.version.cuda, "numpy", numpy.__version__)'
for l in train_list.txt train_list_5ref.txt val_list.txt test_list.txt; do
  [[ -s lists/$l ]] || curl -sS -L --retry 5 -o lists/$l "$ZEN/$l/content"
done
wc -l lists/*.txt
md5sum lists/*.txt
CUDA_VISIBLE_DEVICES= venv/bin/python -I scripts/seamoon_smoke.py "$CODE" "$P/runs/smoke"
echo "SETUP DONE"

#!/bin/bash
# Build the working folder: the SeaMoon code at the commit this study used, a virtual
# environment with the pinned versions, and the folders every launcher expects.
#
#   ROOT=<a folder with 60 GB free> bash env/setup.sh [cuda|rocm]
#
# ROOT is the working folder. It is never this repository: runs, downloads and the 50 GB of
# inputs live there, and the repository stays small. Every script in launchers/ reads $ROOT.
set -e
ROOT=${ROOT:?set ROOT to the working folder, e.g. ROOT=<a folder with 60 GB free>}
ACC=${1:-cuda}
REPO=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$ROOT"/{code,data,lists,logs,runs,results,tmp,cache,downloads/parts}
cd "$ROOT"
export PIP_CACHE_DIR=$ROOT/cache/pip XDG_CACHE_HOME=$ROOT/cache TMPDIR=$ROOT/tmp

[ -d code/seamoon/.git ] || git clone -q https://github.com/PhyloSofS-Team/seamoon.git code/seamoon
git -C code/seamoon checkout -q 57ff0b5
echo "seamoon at $(git -C code/seamoon log --oneline -1)"

[ -x venv/bin/python ] || python3 -m venv venv
case "$ACC" in
  cuda) venv/bin/pip install -q torch==2.3.1 --index-url https://download.pytorch.org/whl/cu121 ;;
  rocm) venv/bin/pip install -q torch==2.7.1 --index-url https://download.pytorch.org/whl/rocm6.3 ;;
  cpu)  venv/bin/pip install -q torch==2.3.1 --index-url https://download.pytorch.org/whl/cpu ;;
  *) echo "argument must be cuda, rocm or cpu"; exit 2 ;;
esac
venv/bin/pip install -q -r "$REPO/env/requirements.txt"
venv/bin/python -I -c 'import torch, numpy; print("torch", torch.__version__, "numpy", numpy.__version__, "gpu", torch.cuda.is_available())'

cp -n "$REPO"/lists/*.txt lists/ 2>/dev/null || true
mkdir -p scripts && cp -r "$REPO"/src/* scripts/ && cp -r "$REPO"/launchers/* scripts/
echo
echo "ROOT is $ROOT"
echo "next: bash data/fetch.sh   (about 50 GB: embeddings, weights, lists)"
echo
echo "On an AMD (ROCm) card every launcher gives each run its own MIOpen database on local"
echo "disk. That is not a nicety: on a shared network filesystem MIOpen cannot take its lock"
echo "and every run dies in the first minute with 'Db lock has failed to lock'."

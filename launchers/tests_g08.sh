# Local-equivalent test suite for the tier-2 work, run on the MI250 node (the laptop is for
# editing only). CPU tests plus the one that needs a GPU.
W=${ROOT:?set ROOT to the working folder, see README.md}
cd "$W" || exit 1
export PIP_CACHE_DIR=$W/cache/pip XDG_CACHE_HOME=$W/cache TMPDIR=$W/tmp
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 MIOPEN_ENABLE_LOGGING=0
PY=$W/venv/bin/python
S=$W/scripts/exp34
D=$W/code/seamoon/data_test/training_data
CEIL=$W/results/nma_ceiling_test_rc10.csv
MDB=/tmp/miopen_${USER}/tests; mkdir -p "$MDB"
echo "== tests start $(date -Is) host $(hostname) tag ${JOB_TAG:-none}"
rc_all=0
echo "---- test_enm.py"
$PY -I "$S/test_enm.py" "$W/scripts" "$D" 10 2>&1 | tail -3; rc=${PIPESTATUS[0]}; echo "test_enm rc $rc"; [ "$rc" -ne 0 ] && rc_all=1
echo "---- test_modes_model.py"
$PY -I "$S/test_modes_model.py" "$W/code/seamoon" "$D" "$CEIL" 10 2>&1 | tail -3; rc=${PIPESTATUS[0]}; echo "test_modes_model rc $rc"; [ "$rc" -ne 0 ] && rc_all=1
echo "---- test_elastic_loss.py (GPU 0)"
HIP_VISIBLE_DEVICES=0 CUDA_VISIBLE_DEVICES=0 MIOPEN_USER_DB_PATH=$MDB MIOPEN_CUSTOM_CACHE_DIR=$MDB \
  $PY -I "$S/test_elastic_loss.py" "$W/code/seamoon" "$D" 4 10 2>&1 | tail -4; rc=${PIPESTATUS[0]}; echo "test_elastic_loss rc $rc"; [ "$rc" -ne 0 ] && rc_all=1
echo "== tests end $(date -Is) overall rc $rc_all"
exit $rc_all

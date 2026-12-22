# Sourced by every step script. Sets the paths, keeps caches and temp files on /data,
# and refuses a second copy of the same step (the brev gateway drops ssh at times,
# so a launch may be retried).
P=${ROOT:?set ROOT to the working folder, see README.md}
cd "$P" || exit 1
export PIP_CACHE_DIR=$P/cache/pip XDG_CACHE_HOME=$P/cache TMPDIR=$P/tmp
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
PY=$P/venv/bin/python
CODE=$P/code/seamoon
ZEN=https://zenodo.org/api/records/13833309/files
mkdir -p logs tmp cache
STEP=$(basename "$0" .sh)
PIDF=$P/logs/$STEP.pid
if [[ -f $PIDF ]] && kill -0 "$(cat "$PIDF")" 2>/dev/null; then
  echo "$STEP is already running as PID $(cat "$PIDF")"; exit 1
fi
echo $$ > "$PIDF"
trap 'rm -f "$PIDF"' EXIT
echo "== $STEP start $(date -Is) host $(hostname) tag ${JOB_TAG:-none}"

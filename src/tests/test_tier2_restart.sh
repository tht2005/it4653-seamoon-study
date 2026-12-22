#!/bin/bash
# What a restart does, tested without a GPU or a server, in a few seconds.
#
# Part A calls clean_restart from queue_tier2_mi250.sh itself, sourced with QUEUE_LIB_ONLY=1, so
# the test covers that file and not a retyped copy of it.
# Part B runs supervise_tier2_mi250.sh itself, with only its W line redirected to a temporary
# tree and its pool replaced by a stub, and checks the sweep that was wrong until 22 December:
# a live claim must survive, a dead one must be taken, and waiting for a run held on another
# node must not count as a failed attempt.
SELF=$(cd "$(dirname "$0")" && pwd)
# The release puts these tests in src/tests/ and the launchers in launchers/mi250/, while the
# working repo keeps both in one folder. Resolve rather than assume, as the scorer tests do with
# $SCORER and $RESULTS; the release dry run of 22 December found three tests that could only run
# from the working repo. $LAUNCH_DIR overrides.
find_dir() {  # file -> the directory holding it
  local n=$1 d
  for d in "$SELF" "$SELF/../../launchers/mi250" "$SELF/../launchers/mi250" \
           "$SELF/../../exp34/scripts" "$SELF/../../../exp34/scripts"; do
    [[ -e $d/$n ]] && { (cd "$d" && pwd); return 0; }
  done
  echo "test: cannot find $n next to $SELF; set LAUNCH_DIR" >&2; exit 1
}
LAUNCH_DIR=${LAUNCH_DIR:-$(find_dir claim_lib.sh)}
SRC=$LAUNCH_DIR
# $SUPERVISOR lets the test run against another copy of the supervisor, which is how the pre-fix
# version was shown to fail B1 and B3 (see STATUS.md, 22 December).
SUP=${SUPERVISOR:-$SRC/supervise_tier2_mi250.sh}
PASS=0; FAIL=0
ok()  { PASS=$((PASS+1)); printf 'PASS  %s\n' "$1"; }
bad() { FAIL=$((FAIL+1)); printf 'FAIL  %s\n' "$1"; }
has() { if /usr/bin/grep -q -- "$2" "$1"; then ok "$3"; else bad "$3 (not in log)"; fi; }
hasnt(){ if /usr/bin/grep -q -- "$2" "$1"; then bad "$3 (found in log)"; else ok "$3"; fi; }

TOP=$(mktemp -d); trap 'rm -rf "$TOP"' EXIT

############################ A. clean_restart, from the real file ############################
# In the release the queue's W line reads ${ROOT:?...}, so sourcing it needs ROOT set; in the
# working repo it is an absolute server path. Neither matters here: the functions under test are
# given the directories they work on, and nothing below touches a workspace.
export ROOT=${ROOT:-$TOP/unused-root}
CLAIM_LIB=$SRC/claim_lib.sh QUEUE_LIB_ONLY=1 . "$SRC/queue_tier2_mi250.sh"
type clean_restart >/dev/null 2>&1 && ok "A0 queue_tier2_mi250.sh sources as a library" \
  || { bad "A0 clean_restart not defined after sourcing the queue"; echo; echo "$PASS passed, $FAIL failed"; exit 1; }

O=$TOP/a1; mkdir -p "$O/weights/cfg_2026-12-22_20-43-43" "$O/logs/runs"
touch "$O/weights/cfg_2026-12-22_20-43-43/best_model_epoch_7.pt" "$O/cfg.json" "$O/train.log"
clean_restart "$O" a1 > "$TOP/a1.log"
[[ -d $O/weights ]] && bad "A1 a killed attempt's weights/ survived" || ok "A1 a killed attempt's weights/ is cleared"
[[ -d $O/logs ]]    && bad "A1 a killed attempt's logs/ survived"    || ok "A1 a killed attempt's logs/ is cleared"
[[ -e $O/cfg.json && -e $O/train.log ]] && ok "A2 the run's other files are left alone" \
  || bad "A2 clean_restart removed more than weights/ and logs/"
has "$TOP/a1.log" "restart: clearing" "A3 the restart is announced in the log"

O=$TOP/a4; mkdir -p "$O"; touch "$O/cfg.json"
clean_restart "$O" a4 > "$TOP/a4.log"
[[ -s $TOP/a4.log ]] && bad "A4 a first attempt printed a restart line" || ok "A4 a first attempt is silent"

############################ B. the sweep, from the real supervisor ############################
W=$TOP/w; CL=$W/runs/exp34/_claims
mkdir -p "$W/scripts" "$CL"
cp "$SRC/claim_lib.sh" "$W/scripts/claim_lib.sh"
sed "s|^W=.*|W=$W|" "$SUP" > "$W/scripts/supervise_tier2_mi250.sh"
/usr/bin/grep -q "^W=$W\$" "$W/scripts/supervise_tier2_mi250.sh" \
  && ok "B0 the supervisor under test is the real file with W redirected" \
  || bad "B0 could not redirect W in the supervisor"
cat > "$W/scripts/queue_tier2_mi250.sh" <<Q
echo "STUB POOL RAN \$(date -Is)" >> "$W/pool_runs"
for n in \$(cat "$W/to_finish" 2>/dev/null); do
  mkdir -p "$W/runs/exp34/\$n"; touch "$W/runs/exp34/\$n/test_eval.csv"
done
Q

NAMES=()
for s in 8 9 10; do NAMES+=("norefl_full_s$s" "nosign_full_s$s" "noperm_full_s$s"); done
for s in 8 9 10; do NAMES+=("gated_rand_full_s$s" "plain_full_s$s"); done
finish() { mkdir -p "$W/runs/exp34/$1"; touch "$W/runs/exp34/$1/test_eval.csv"; }

HB_PERIOD=1 COLD=120
. "$SRC/claim_lib.sh"

# B1/B2: thirteen runs done, one held by a live worker elsewhere, one with a dead claim.
for n in "${NAMES[@]}"; do [[ $n == norefl_full_s8 || $n == nosign_full_s8 ]] || finish "$n"; done
claim_take "$CL" norefl_full_s8 >/dev/null
hb=$(claim_heartbeat "$CL" norefl_full_s8)
claim_take "$CL" nosign_full_s8 >/dev/null
touch -d "@$(( $(date +%s) - 9999 ))" "$CL/nosign_full_s8/alive"
echo nosign_full_s8 > "$W/to_finish"
MAXATT=1 WAIT=1 timeout 60 bash "$W/scripts/supervise_tier2_mi250.sh" > "$TOP/b.log" 2>&1
has "$TOP/b.log" "held elsewhere: norefl_full_s8"      "B1 a live claim is reported as held elsewhere"
[[ -d $CL/norefl_full_s8 ]] && ok "B1 THE REGRESSION: the live claim survives the sweep" \
                            || bad "B1 THE REGRESSION: the sweep deleted a live claim"
has "$TOP/b.log" "1 to start: nosign_full_s8"          "B2 the dead claim's run is started"
has "$W/pool_runs" "STUB POOL RAN"                     "B2 the pool really ran"
kill "$hb" 2>/dev/null; wait "$hb" 2>/dev/null

# B3: with every unfinished run held elsewhere, waiting must not spend the one attempt allowed.
rm -f "$W/pool_runs" "$W/to_finish"; rm -rf "$W/runs/exp34" ; mkdir -p "$CL"
for n in "${NAMES[@]}"; do [[ $n == norefl_full_s9 ]] || finish "$n"; done
claim_take "$CL" norefl_full_s9 >/dev/null
hb=$(claim_heartbeat "$CL" norefl_full_s9)
MAXATT=1 WAIT=1 timeout 6 bash "$W/scripts/supervise_tier2_mi250.sh" > "$TOP/b3.log" 2>&1
(( $(/usr/bin/grep -c "waiting 1s" "$TOP/b3.log") >= 2 )) && ok "B3 the supervisor keeps waiting while another node works" \
  || bad "B3 the supervisor did not wait (log: $(tr '\n' '|' < "$TOP/b3.log"))"
hasnt "$TOP/b3.log" "attempt " "B3 THE REGRESSION: waiting announces no attempt at all"
[[ -e $W/pool_runs ]] && bad "B3 a pool was started for a run held elsewhere" || ok "B3 no pool is started for a run held elsewhere"
kill "$hb" 2>/dev/null; wait "$hb" 2>/dev/null

# B4: everything finished -> DONE and exit 0.
finish norefl_full_s9; rm -rf "$CL"; mkdir -p "$CL"
MAXATT=1 WAIT=1 timeout 30 bash "$W/scripts/supervise_tier2_mi250.sh" > "$TOP/b4.log" 2>&1
rc=$?
has "$TOP/b4.log" "== DONE" "B4 a finished set reports DONE"
[[ $rc -eq 0 ]] && ok "B4 a finished set exits 0" || bad "B4 a finished set exited $rc"

printf '\n%d passed, %d failed\n' "$PASS" "$FAIL"
[[ $FAIL -eq 0 ]] && { echo "ALL TESTS PASS"; exit 0; } || { echo "FAILURES"; exit 1; }

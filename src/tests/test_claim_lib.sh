#!/bin/bash
# Tests for claim_lib.sh, the shared "is this claim held by a live worker" rule. Runs in a
# temporary directory in a few seconds, no GPU and no server. The case that matters is R10: the
# supervisor's sweep must leave another pool's live claim alone, which is the bug of 22 December.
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
PASS=0; FAIL=0
ok()   { PASS=$((PASS+1)); printf 'PASS  %s\n' "$1"; }
bad()  { FAIL=$((FAIL+1)); printf 'FAIL  %s\n' "$1"; }
check(){ if [[ $1 == "$2" ]]; then ok "$3 ($1)"; else bad "$3: wanted [$2], got [$1]"; fi; }

HB_PERIOD=1 COLD=120
. "$LAUNCH_DIR/claim_lib.sh"
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
CL=$T/claims; mkdir -p "$CL"
back() { touch -d "@$(( $(date +%s) - $2 ))" "$CL/$1/alive"; }   # name age_seconds

# R1 a claim is taken once and only once
claim_take "$CL" r1 && a=taken || a=refused
claim_take "$CL" r1 && b=taken || b=refused
check "$a/$b" "taken/refused" "R1 the second claim of one run is refused"

# R2 the owner line names this host and this process
read -r h p _ < "$CL/r1/owner"
check "$h/$p" "$(claim_host)/$$" "R2 owner names host and pid"

# R3 a fresh claim is live
claim_live "$CL" r1 && check live live "R3 a fresh claim is live" || bad "R3 a fresh claim read cold"

# R4 a claim whose heartbeat went cold is not live
claim_take "$CL" r4 >/dev/null; back r4 $((COLD+60))
claim_live "$CL" r4 && bad "R4 a cold claim read live" || ok "R4 a claim older than COLD is not live"

# R5 a claim inside the window is still live
claim_take "$CL" r5 >/dev/null; back r5 $((COLD-60))
claim_live "$CL" r5 && ok "R5 a claim younger than COLD is live" || bad "R5 a live claim read cold"

# R6 an old-style claim, a bare directory with no heartbeat, is not live
mkdir "$CL/r6"
claim_live "$CL" r6 && bad "R6 a claim with no alive file read live" || ok "R6 a claim with no heartbeat is not live"

# R7 a run nobody claimed is not live
claim_live "$CL" r7 && bad "R7 an unclaimed run read live" || ok "R7 an unclaimed run is not live"

# R8 the heartbeat refreshes a claim that was about to go cold
claim_take "$CL" r8 >/dev/null; back r8 $((COLD+60))
hb=$(claim_heartbeat "$CL" r8); sleep 2
claim_live "$CL" r8 && ok "R8 the heartbeat brought a cold claim back" || bad "R8 the heartbeat did not refresh alive"

# R9 killing the worker lets the claim go cold again: no cleanup needed after a kill
kill "$hb" 2>/dev/null; wait "$hb" 2>/dev/null
back r8 $((COLD+60)); sleep 2
claim_live "$CL" r8 && bad "R9 a killed worker's claim still reads live" || ok "R9 a killed worker's claim goes cold"

# R10 THE BUG OF 22 DECEMBER: the sweep must delete a cold claim and leave a live one alone
claim_take "$CL" live_run >/dev/null; hb=$(claim_heartbeat "$CL" live_run)
claim_take "$CL" dead_run >/dev/null; back dead_run $((COLD+60))
swept=(); kept=()
for n in live_run dead_run; do
  if claim_live "$CL" "$n"; then kept+=("$n"); else swept+=("$n"); rm -rf "$CL/$n"; fi
done
check "${kept[*]}" "live_run" "R10 the sweep keeps the live claim"
check "${swept[*]}" "dead_run" "R10 the sweep deletes the cold claim"
check "$([[ -d $CL/live_run ]] && echo kept)" "kept" "R10 the live claim's directory survives"
check "$([[ -d $CL/dead_run ]] && echo kept)" "" "R10 the cold claim's directory is gone"

# R11 the heartbeat stops by itself once its claim is removed
hb2=$(claim_heartbeat "$CL" gone_run); sleep 2
kill -0 "$hb2" 2>/dev/null && bad "R11 a heartbeat for a missing claim kept running" || ok "R11 a heartbeat without a claim exits"
kill "$hb" 2>/dev/null; wait "$hb" 2>/dev/null

# R12 many workers racing for one run: exactly one wins
for i in 1 2 3 4 5 6 7 8 9 10 11 12; do ( claim_take "$CL" race && echo won >> "$T/won" ) & done
wait
check "$(wc -l < "$T/won" 2>/dev/null | tr -d ' ')" "1" "R12 exactly one of twelve racing workers wins"

printf '\n%d passed, %d failed\n' "$PASS" "$FAIL"
[[ $FAIL -eq 0 ]] && { echo "ALL TESTS PASS"; exit 0; } || { echo "FAILURES"; exit 1; }

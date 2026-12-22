# One definition of what it means for a run to be claimed by a LIVE worker, shared by the queue
# script, which takes claims, and the supervisor, which sweeps stale ones. Having two definitions
# is what went wrong on 22 December: two pools ran on two MI250 nodes at once, the second pool's
# supervisor deleted the first pool's live claims because a claim carried no sign of life, and
# four runs trained twice, concurrently, into one output folder.
#
# A claim is a directory made with mkdir, which is atomic on the shared mount, so exactly one
# worker can take one. Inside it:
#   owner  one line, "<host> <pid> <iso8601>", for the log and for whoever reads it later
#   alive  touched when the claim is taken, and every HB_PERIOD seconds while the worker holds it
#
# A claim counts as live while `alive` is younger than COLD. A claim with NO `alive` at all is
# stale: either it predates this file, or its worker died between the mkdir and the first touch.
#
# COLD must clear, with room to spare, every delay between one touch and the next as the SWEEPING
# node sees it: the heartbeat period itself, clock skew between the two nodes, and the shared
# mount's attribute caching. On this cluster the nodes run NTP and ceph is coherent within
# seconds, so the 60 s period and 1800 s threshold leave a margin of about 30x. Raising
# HB_PERIOD without raising COLD is what would break it.
#
# The heartbeat is a background child of the worker, so it is in the worker's process group: when
# the pool is stopped, or another user's harness wipes the GPU processes, the toucher dies with
# the worker and the claim goes cold on its own. Nothing has to clean up after a kill.

: "${HB_PERIOD:=60}"
: "${COLD:=1800}"

claim_host() {  # this node's name, without needing the `hostname` binary on PATH (it is absent
  # on the laptop the tests run on, which made the owner line start with an empty field)
  local h=${HOSTNAME:-}
  [[ -n $h ]] || h=$(cat /proc/sys/kernel/hostname 2>/dev/null)
  echo "${h:-unknown}"
}

claim_take() {  # claims_dir name -> 0 if this worker now holds the claim
  local cl=$1 n=$2
  mkdir "$cl/$n" 2>/dev/null || return 1
  printf '%s %s %s\n' "$(claim_host)" "$$" "$(date -Is)" > "$cl/$n/owner"
  touch "$cl/$n/alive"
}

claim_heartbeat() {  # claims_dir name -> prints the toucher's pid; kill it when the run ends
  # The `>/dev/null 2>&1` is required, not tidiness. Callers read the pid with `hb=$(...)`, and a
  # command substitution does not return until every process holding the write end of its pipe
  # has exited. Without the redirection the toucher inherits that pipe and holds it for the life
  # of the run, so `hb=$(claim_heartbeat ...)` hangs for ever. The test caught this.
  local cl=$1 n=$2
  ( while touch "$cl/$n/alive" 2>/dev/null; do sleep "$HB_PERIOD"; done ) >/dev/null 2>&1 &
  echo $!
}

claim_live() {  # claims_dir name -> 0 if a live worker holds the claim
  local cl=$1 n=$2 a=$1/$2/alive
  [[ -d $cl/$n ]] || return 1
  [[ -e $a ]] || return 1
  (( $(date +%s) - $(stat -c %Y "$a") <= COLD ))
}

claim_owner() {  # claims_dir name -> the owner line, or nothing
  cat "$1/$2/owner" 2>/dev/null
}

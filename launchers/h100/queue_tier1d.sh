#!/bin/bash
# The rest of queue_tier1b.sh (same runs, same settings), written 13 December when the user said the
# GPU 7 grant ends at the end of that day (+0700). Each run goes to the GPU whose grant window
# (<the operator's config>/CLAUDE.md, "Resource grants") is open when it starts:
#   GPU 7  until             2026-12-13 17:00 UTC (end of 13/12 +0700), whole card beside vLLM
#   GPU 6  2026-12-13 17:00 to 2026-12-15 17:00 UTC (14/12 to 15/12 +0700), in place of GPU 0
#          (60 GB booked there, but busy: 7 GB free), on the user's word of 13/12 17:05 UTC
#   GPU 1  2026-12-15 17:00 to 2026-12-20 17:00 UTC (16/12 to 20/12 +0700), 36 GB booked
# One run at a time, 4 GB limit per run, so it stays inside every share.
# A run starts only if its expected length (times past runs, times a margin) ends inside the open
# window: the first pending run in plan order that fits goes next; if none fits, the queue waits for
# the next window. A run still going at its window's end is stopped (TERM, then KILL after 60 s),
# its folder moved to runs/exp34/_stopped/, and it is queued again from scratch in the next window.
# A finished run is skipped and an unevaluated one is evaluated, so the queue can be relaunched.
# queue_tier1d.sh (13 December 18:00 UTC): queue_tier1c.sh made safe to run as two copies side by side
# (the user's word: "run two jobs at a time on GPU 6"). Each copy claims a run (or an evaluation) with an
# atomic mkdir in runs/exp34/_claims/ before it starts it, and skips runs another copy has claimed.
# A run stopped at a window end loses its claim and is queued again. Margin off GPU 7 raised from 2 to 3,
# since two runs share a card. A copy that finds nothing unclaimed left ends ("NOTHING UNCLAIMED LEFT").
# Stale claims (a copy killed mid-run) must be removed by hand: rmdir runs/exp34/_claims/<name>.
# 14 December 03:30 UTC: GPU 6 was too crowded (about 1000 s per epoch); on the user's word the
# 13/12 17:00 to 15/12 17:00 UTC window uses GPU 0 again (our 60 GB booking), beside the other users' jobs there.
# Usage: bash scripts/exp34/queue_tier1d.sh [PID to wait for first]
source "$(dirname "$0")/../common.sh"
FULL=lists/train_list_5ref.txt
SEQP=lists/train_5ref_seqpruned.txt
# window: gpu start_epoch end_epoch
WIN=("7 0 $(date -d 2026-12-13T17:00:00Z +%s)"
     "0 $(date -d 2026-12-13T17:00:00Z +%s) $(date -d 2026-12-15T17:00:00Z +%s)"
     "1 $(date -d 2026-12-15T17:00:00Z +%s) $(date -d 2026-12-20T17:00:00Z +%s)")
# Run list in plan order: name kind seed list arg (kind seamoon: arg = ablation; modes: arg = gate/project)
RUNS=()
for s in 8 9 10; do
  RUNS+=("base_seqp_s$s seamoon $s $SEQP none" "gated_full_s$s modes $s $FULL true"
         "noperm_seqp_s$s seamoon $s $SEQP noperm" "gated_seqp_s$s modes $s $SEQP true"
         "nosign_seqp_s$s seamoon $s $SEQP nosign" "free_full_s$s modes $s $FULL false"
         "norefl_seqp_s$s seamoon $s $SEQP norefl")
done
for s in 8 9 10; do
  RUNS+=("base_seqr_s$s seamoon $s lists/train_5ref_seqrand.txt none"
         "base_strp_s$s seamoon $s lists/train_5ref_structpruned_0.8.txt none"
         "base_strr_s$s seamoon $s lists/train_5ref_structrand_0.8.txt none")
done
# Expected minutes at normal speed (longest past run of the kind, queue_tier1b.log, 11-12 December).
base_min() { case $1 in base_*) echo 160;; gated_full*) echo 100;; noperm*) echo 65;; gated_seqp*) echo 70;;
  nosign*) echo 90;; free_full*) echo 95;; norefl*) echo 220;; esac; }
# Margin: SeaMoon runs on GPU 7 ran 5 times slower from 12 December 15:42 UTC (125 s per epoch
# against 25 s for seed 8), so 5 there; 2 elsewhere.
est_s() { local m; m=$(base_min $1)
  if [[ $2 == seamoon && $3 == 7 ]]; then echo $((m*60*5)); else echo $((m*60*3)); fi; }
CL=runs/exp34/_claims; mkdir -p $CL
claim() { mkdir $CL/$1 2>/dev/null; }      # 0 if this copy got it
claimed() { [[ -d $CL/$1 ]]; }
done_p() { [[ $2 == seamoon ]] && [[ -e runs/exp34/$1/run_summary.json ]] && return 0
           [[ $2 == modes ]] && [[ -e runs/exp34/$1/summary.json ]]; }
cur_win() { local now w g a b; now=$(date +%s)
  for w in "${WIN[@]}"; do read g a b <<<"$w"; (( now >= a && now < b )) && { echo "$g $b"; return; }; done; }
next_start() { local now w g a b; now=$(date +%s)
  for w in "${WIN[@]}"; do read g a b <<<"$w"; (( a > now )) && { echo $a; return; }; done; }
waitgpu() {  # gpu end: wait for 6 GB free, give up at the window's end
  local F
  while (( $(date +%s) < $2 )); do
    F=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i $1)
    [[ $F -ge 6000 ]] && { echo "GPU $1 free ${F} MiB $(date -Is)"; return 0; }
    echo "GPU $1 free ${F} MiB, waiting $(date -Is)"; sleep 300
  done; return 1
}
guarded() {  # end name cmd...: run cmd in its own session, stop it at the window's end
  local end=$1 name=$2; shift 2
  setsid "$@" & local pid=$!
  while kill -0 $pid 2>/dev/null; do
    if (( $(date +%s) >= end )); then
      echo "$name STOPPED at window end $(date -Is), pgid $pid"
      kill -TERM -- -$pid; sleep 60; kill -KILL -- -$pid 2>/dev/null
      wait $pid; mkdir -p runs/exp34/_stopped
      mv runs/exp34/$name runs/exp34/_stopped/${name}_$(date +%Y%m%dT%H%M) 2>/dev/null
      rmdir $CL/$name 2>/dev/null
      return 99
    fi
    sleep 30
  done
  wait $pid
}
start() {  # name kind seed list arg gpu end
  local n=$1 k=$2 s=$3 l=$4 a=$5 g=$6 e=$7 O=$P/runs/exp34/$1
  if [[ $k == seamoon ]]; then
    guarded $e $n env GPU=$g bash $P/scripts/exp34/train_run.sh $n $s 0 $l $a
  else
    mkdir -p $O
    cat > $O/cfg.json <<JSON
{"data": "$P/data/precomputed_emb", "modes": "$P/data/modes_rc10", "train_list": "$P/$l",
 "val_list": "$P/lists/val_list.txt", "out_dir": "$O", "epochs": 500, "seed": $s, "cap_GB": 4,
 "gate": $a, "project": $a}
JSON
    echo "== $n start $(date -Is) gpu $g"
    guarded $e $n bash -c "CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=$g exec $PY -I scripts/exp34/train_modes.py train $CODE $O/cfg.json > $O/train.log 2>&1"
    echo "$n rc $? $(date -Is) $(grep 'TRAIN MODES' $O/train.log 2>/dev/null | cut -c1-300)"
  fi
}
evaluate() {  # name kind gpu
  local O=$P/runs/exp34/$1
  if [[ $2 == seamoon ]]; then
    [[ -e $O/run_summary.json && ! -e $O/eval/eval_summary.json ]] && env GPU=$3 bash $P/scripts/exp34/eval_run.sh $1
  elif [[ -e $O/summary.json && ! -e $O/test_eval.csv ]]; then
    CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=$3 $PY -I scripts/exp34/train_modes.py eval "$CODE" $O/cfg.json \
      $O/best.pt $P/lists/test_list.txt $O/test_eval.csv > $O/test_eval.log 2>&1
    echo "$1 eval rc $? $(date -Is) gpu $3 $(grep 'EVAL MODES' $O/test_eval.log)"
  fi
}

# The run tier1b left on GPU 7: wait for it; stop it if it is still going at GPU 7's window end.
if [[ -n $1 ]]; then
  echo "waiting for PID $1 $(date -Is)"
  read g e <<<"$(cur_win)"
  while kill -0 $1 2>/dev/null; do
    if [[ $g == 7 ]] && (( $(date +%s) >= e )); then
      echo "PID $1 still running at GPU 7 window end, stopping $(date -Is)"
      pkill -TERM -P $1; kill -TERM $1; sleep 60; pkill -KILL -P $1; kill -KILL $1 2>/dev/null
      break
    fi
    sleep 30
  done
  echo "PID $1 gone $(date -Is)"
fi
while :; do
  W=$(cur_win)
  if [[ -z $W ]]; then
    N=$(next_start); [[ -z $N ]] && { echo "NO GRANT WINDOW LEFT $(date -Is)"; break; }
    echo "between windows, sleeping until $(date -u -d @$N -Is)"; sleep $(( N - $(date +%s) + 5 )); continue
  fi
  read g e <<<"$W"
  # evaluate anything finished but not evaluated (about 30 s each)
  for r in "${RUNS[@]}"; do read n k s l a <<<"$r"; done_p $n $k && claim $n.eval && evaluate $n $k $g; done
  pick=""
  left=0
  for r in "${RUNS[@]}"; do read n k s l a <<<"$r"; done_p $n $k && continue; claimed $n && continue; left=1
    (( $(date +%s) + $(est_s $n $k $g) <= e )) && { pick=$r; break; }
  done
  (( left )) || { echo "NOTHING UNCLAIMED LEFT (copy $$) $(date -Is)"; break; }
  if [[ -z $pick ]]; then
    N=$(next_start); [[ -z $N ]] && { echo "NO RUN FITS THE LAST WINDOW $(date -Is)"; break; }
    echo "no pending run fits GPU $g before $(date -u -d @$e -Is); sleeping until $(date -u -d @$N -Is)"
    sleep $(( N - $(date +%s) + 5 )); continue
  fi
  read n k s l a <<<"$pick"
  waitgpu $g $e || continue
  (( $(date +%s) + $(est_s $n $k $g) <= e )) || continue
  claim $n || continue
  echo "copy $$ claims $n $(date -Is)"
  start $n $k $s $l $a $g $e
done

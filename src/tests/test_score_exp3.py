"""Check score_exp3.py, including the tier-2 full-list arms it gained before those runs landed.

The nine full-list ablations were still queued when this was written, so the scorer's new
block is checked against arms built by hand: k proteins given an error of 0.5 (a success) and
the rest 0.9 (a failure), beside the real base_full runs (450/444/432, mean 442.0) and the
real pruned-list runs. Because the mean of a paired difference is the difference of the
means, a synthetic arm with k successes must read exactly k - 442.0 proteins against
base_full, whatever the pairing, which pins both the drop and the interaction.

Checked: the pruned-list block still reproduces the tier-1 numbers (-63.0, -67.3, -21.7);
a synthetic full-list arm reads its exact drop; the interaction is the pruned drop minus the
full drop; all three interaction branches; the PROVISIONAL path with 2 seeds; the full block
is skipped, not crashed, when its runs are absent; and a missing base_seqp exits with a
message.

Run from the project root: python3 -I exp34/scripts/test_score_exp3.py
"""
import csv
import os
import re
import shutil
import subprocess as sp
import sys
import tempfile

def _pick(*cands):
    """The same test runs from the working repository and from the release tree, whose layout
    differs (exp34/scripts + external/seamoon against src + the clone under $ROOT)."""
    for c in cands:
        if c and os.path.exists(c):
            return os.path.abspath(c)
    raise SystemExit("cannot find any of: " + ", ".join(str(c) for c in cands if c))


_ROOT = os.environ.get("ROOT", "")

SCORER = _pick(os.environ.get("SCORER"), "exp34/scripts/score_exp3.py", "src/score_exp3.py")
RES = _pick(os.environ.get("RESULTS"), "exp34/results", "results")
UTILS = _pick(os.environ.get("UTILS"), "external/seamoon/utils",
              os.path.join(_ROOT, "code/seamoon/utils") if _ROOT else None)
SEEDS = (8, 9, 10)
REAL = ["base_seqp", "noperm_seqp", "nosign_seqp", "norefl_seqp", "base_full"]
fails = []


def check(name, ok, detail=""):
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  {detail}" if detail else ""))
    if not ok:
        fails.append(name)


base_rows = list(csv.DictReader(open(f"{RES}/eval_base_full_s8_per_protein.csv")))


def write_arm(d, name, seed, k):
    """k proteins succeed (0.5), the rest fail (0.9), over the real protein set."""
    with open(f"{d}/eval_{name}_s{seed}_per_protein.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["protein", "run_best_nsse", "released_best_nsse"])
        for i, r in enumerate(base_rows):
            w.writerow([r["protein"], "0.5000000" if i < k else "0.9000000",
                        r["released_best_nsse"]])


def run(synthetic, real=REAL):
    """synthetic: {(name, seed): k}. real: which stored arms to copy in."""
    d = tempfile.mkdtemp(prefix="exp3score_")
    try:
        for a in real:
            for s in SEEDS:
                p = f"{RES}/eval_{a}_s{s}_per_protein.csv"
                if os.path.exists(p):
                    shutil.copy(p, d)
        for (name, s), k in synthetic.items():
            write_arm(d, name, s, k)
        return sp.run([sys.executable, "-I", SCORER, d, UTILS], capture_output=True, text=True)
    finally:
        shutil.rmtree(d, ignore_errors=True)


def drop_of(out, name):
    m = re.search(rf"^{name} \(allow_\w+ = False\) minus base_\w+, seeds .*?\n\s+difference "
                  r"([-+][\d.]+) proteins", out, re.S | re.M)
    return float(m.group(1)) if m else None


def interaction_of(out, switch):
    m = re.search(rf"^{switch} \(allow_\w+ = False\): pruned drop .*?\n\s+interaction "
                  r"([-+][\d.]+) proteins", out, re.S | re.M)
    return float(m.group(1)) if m else None


# --- the pruned block alone: the tier-1 numbers must not move ---------------------------
r = run({})
check("runs with the pruned block only", r.returncode == 0, r.stderr.strip()[-200:])
out = r.stdout
for name, want in (("noperm_seqp", -63.0), ("nosign_seqp", -67.3), ("norefl_seqp", -21.7)):
    got = drop_of(out, name)
    check(f"{name} reproduces its stored drop {want:+.1f}",
          got is not None and abs(got - want) < 0.05, f"got {got}")
check("the full-list block says not available",
      out.count("not available") >= 3 and "noperm_full: not available" in out)
check("the interaction needs both lists", "noperm: not available (needs both lists)" in out)

# --- a full-list arm with 400 successes: the drop must be 400 - 442.0 = -42.0 ------------
syn = {(f"{a}_full", s): k for a, k in (("noperm", 400), ("nosign", 380), ("norefl", 430))
       for s in SEEDS}
r = run(syn)
check("runs with both blocks", r.returncode == 0, r.stderr.strip()[-200:])
out = r.stdout
for name, k in (("noperm_full", 400), ("nosign_full", 380), ("norefl_full", 430)):
    got = drop_of(out, name)
    check(f"{name} reads k - 442.0 = {k - 442.0:+.1f}",
          got is not None and abs(got - (k - 442.0)) < 0.05, f"got {got}")
check("pruned numbers unchanged by the second block",
      abs((drop_of(out, "noperm_seqp") or 0) + 63.0) < 0.05,
      f"got {drop_of(out, 'noperm_seqp')}")
# interaction = pruned drop - full drop
for switch, pruned, k in (("noperm", -63.0, 400), ("nosign", -67.3, 380), ("norefl", -21.7, 430)):
    want = pruned - (k - 442.0)
    got = interaction_of(out, switch)
    check(f"{switch} interaction is {want:+.1f}", got is not None and abs(got - want) < 0.1,
          f"got {got}")
m = re.search(r"noperm \(allow_permutations = False\): pruned drop.*?\n\s+interaction "
              r"([-+][\d.]+) proteins \(([-+][\d.]+) pp\), 95% CI \[([-+][\d.]+), ([-+][\d.]+)\] pp"
              r"\n\s+verdict: (.+)", out, re.S)
check("the interaction prints an interval that brackets its estimate and a verdict",
      bool(m) and float(m.group(3)) <= float(m.group(2)) <= float(m.group(4))
      and m.group(5).startswith(("MATTERS MORE", "MATTERS LESS", "NO DIFFERENCE")),
      (m.group(0).replace("\n", " ") if m else "not parsed"))
check("no PROVISIONAL with 3 seeds everywhere", "PROVISIONAL" not in out)

# --- a full-list ablation that costs nothing: NO DIFFERENCE on that list -----------------
r = run({("noperm_full", s): 442 for s in SEEDS})
out = r.stdout
check("a full-list drop of 0 reads NO DIFFERENCE",
      re.search(r"noperm_full \(allow_permutations = False\).*?verdict: NO DIFFERENCE", out, re.S)
      is not None, f"drop {drop_of(out, 'noperm_full')}")
check("and the interaction then reads MATTERS MORE",
      re.search(r"noperm \(allow_permutations = False\).*?verdict: MATTERS MORE", out, re.S)
      is not None)

# --- a full-list ablation that costs MORE than the pruned one: MATTERS LESS --------------
r = run({("noperm_full", s): 300 for s in SEEDS})
check("a bigger full-list drop reads MATTERS LESS",
      re.search(r"noperm \(allow_permutations = False\).*?verdict: MATTERS LESS",
                r.stdout, re.S) is not None,
      f"interaction {interaction_of(r.stdout, 'noperm')}")

# --- two seeds only -> PROVISIONAL, and the drop is over those two -----------------------
r = run({("noperm_full", 8): 400, ("noperm_full", 9): 400})
out = r.stdout
check("runs with 2 seeds of a full arm", r.returncode == 0, r.stderr.strip()[-200:])
check("PROVISIONAL with 2 seeds", "PROVISIONAL" in out)
got = drop_of(out, "noperm_full")
# base_full over seeds 8 and 9 is (450 + 444) / 2 = 447.0
check("the drop uses only the shared seeds", got is not None and abs(got - (400 - 447.0)) < 0.05,
      f"got {got}")

# --- no pruned baseline at all -> a clear exit, not a crash -----------------------------
r = run({}, real=["base_full"])
check("missing base_seqp exits with a message",
      r.returncode != 0 and "no run found for base_seqp" in (r.stdout + r.stderr),
      (r.stdout + r.stderr).strip()[-120:])

print()
print("ALL TESTS PASS" if not fails else "FAILURES: " + ", ".join(fails))
sys.exit(1 if fails else 0)

"""Check score_exp4.py, including the two tier-2 arms it gained before those runs landed.

plain_full (the gate off) and gated_rand_full (the restricted model on experiment 2's random
matrices) were still queued when this was written, so the two new comparisons are checked
against arms built by hand: k proteins given an error of 0.5 (a success) and the rest 0.9 (a
failure), beside the real gated_full runs (324/319/326, mean 323.0). Because the mean of a
paired difference is the difference of the means, gated_full minus a synthetic arm with k
successes must read exactly 323.0 - k proteins, whatever the pairing.

Checked: the stored verdicts do not move (pass +34.0, restriction +269.7, dependence +63.7);
the descriptive line against the published NMA reads +20.0, prints no verdict and stands last;
each new comparison reads its exact difference and a YES verdict; a synthetic arm that ties
with gated_full reads NO; the PROVISIONAL path with 2 seeds, where the difference is taken
over the shared seeds only; and a missing arm prints "not available" instead of crashing.

Run from the project root: python3 -I exp34/scripts/test_score_exp4.py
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

SCORER = _pick(os.environ.get("SCORER"), "exp34/scripts/score_exp4.py", "src/score_exp4.py")
RES = _pick(os.environ.get("RESULTS"), "exp34/results", "results")
UTILS = _pick(os.environ.get("UTILS"), "external/seamoon/utils",
              os.path.join(_ROOT, "code/seamoon/utils") if _ROOT else None)
CEIL = _pick(os.environ.get("CEILING"), "explore/results/nma_ceiling_test_rc10.csv",
             "results/nma_ceiling_test_rc10.csv")
SEEDS = (8, 9, 10)
MODE_ARMS = ["gated_full", "gated_seqp", "free_full"]
SEAMOON_ARMS = ["base_full", "base_seqp"]
GATED_MEAN = (324 + 319 + 326) / 3  # 323.0, the stored result
fails = []


def check(name, ok, detail=""):
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  {detail}" if detail else ""))
    if not ok:
        fails.append(name)


gated_rows = list(csv.DictReader(open(f"{RES}/gated_full_s8_test_eval.csv")))
COLS = ["protein", "nsse_min"] + [f"pred{j}_truth{t}" for j in range(3) for t in range(3)]


def write_mode_arm(d, name, seed, k):
    """A mode-model test_eval.csv: k proteins succeed (0.5), the rest fail (0.9)."""
    with open(f"{d}/{name}_s{seed}_test_eval.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(COLS)
        for i, r in enumerate(gated_rows):
            v = "0.500000" if i < k else "0.900000"
            w.writerow([r["protein"], v] + [v] * 9)


def run(synthetic):
    """synthetic: {(name, seed): k}."""
    d = tempfile.mkdtemp(prefix="exp4score_")
    try:
        for a in MODE_ARMS:
            for s in SEEDS:
                p = f"{RES}/{a}_s{s}_test_eval.csv"
                if os.path.exists(p):
                    shutil.copy(p, d)
        for a in SEAMOON_ARMS:
            for s in SEEDS:
                p = f"{RES}/eval_{a}_s{s}_per_protein.csv"
                if os.path.exists(p):
                    shutil.copy(p, d)
        for (name, s), k in synthetic.items():
            write_mode_arm(d, name, s, k)
        return sp.run([sys.executable, "-I", SCORER, d, UTILS, CEIL],
                      capture_output=True, text=True)
    finally:
        shutil.rmtree(d, ignore_errors=True)


def diff_of(out, title_start):
    m = re.search(re.escape(title_start) + r".*?difference ([-+][\d.]+) proteins", out, re.S)
    return float(m.group(1)) if m else None


def verdict_of(out, title_start):
    m = re.search(re.escape(title_start) + r".*?difference .*?\n\s+verdict: ([^\n]+)", out, re.S)
    return m.group(1).strip() if m else None


# --- the stored verdicts must not move, and the new arms must be reported missing --------
r = run({})
check("runs with the stored arms only", r.returncode == 0, r.stderr.strip()[-200:])
out = r.stdout
for title, want in (("PASS: gated_full minus best single mode", 34.0),
                    ("RESTRICTION HELPS", 269.7),
                    ("DEPENDENCE", 63.7)):
    got = diff_of(out, title)
    check(f"{title.split(':')[0]} reproduces {want:+.1f}",
          got is not None and abs(got - want) < 0.05, f"got {got}")
check("plain_full reported missing", "not available (missing ['plain_full'])" in out)
check("gated_rand_full reported missing", "not available (missing ['gated_rand_full'])" in out)

# --- the descriptive line against the published NMA (added 27 December) ------------------
got = diff_of(out, "gated_full minus the published NMA (303)")
check("the published-NMA line reads 323.0 - 303 = +20.0",
      got is not None and abs(got - 20.0) < 0.05, f"got {got}")
tail = out[out.index("DESCRIPTIVE"):] if "DESCRIPTIVE" in out else "verdict"
check("the published-NMA line prints no verdict", "verdict" not in tail.replace("so no verdict", ""))
check("the published-NMA line is the last block of the output",
      out.rstrip().rsplit("\n\n", 1)[-1].startswith("DESCRIPTIVE"))
check("it says whether its interval includes 0", "the interval includes 0" in tail
      or "the interval excludes 0" in tail)

# --- both new arms present: each difference is 323.0 - k --------------------------------
r = run({("plain_full", s): 200 for s in SEEDS} | {("gated_rand_full", s): 150 for s in SEEDS})
check("runs with both new arms", r.returncode == 0, r.stderr.strip()[-200:])
out = r.stdout
for title, k in (("GATE IS WORTH IT", 200), ("EMBEDDING INSIDE THE RESTRICTION", 150)):
    got = diff_of(out, title)
    check(f"{title} reads 323.0 - {k} = {GATED_MEAN - k:+.1f}",
          got is not None and abs(got - (GATED_MEAN - k)) < 0.05, f"got {got}")
    v = verdict_of(out, title)
    check(f"{title} verdict is YES", v is not None and v.startswith("YES"), str(v))
check("the stored pass verdict is unchanged by the new arms",
      abs((diff_of(out, "PASS: gated_full minus best single mode") or 0) - 34.0) < 0.05)
check("no PROVISIONAL with 3 seeds everywhere", "PROVISIONAL" not in out)

# --- an arm that ties with gated_full -> NO -------------------------------------------
r = run({("plain_full", s): 323 for s in SEEDS})
check("a tie reads NO", (verdict_of(r.stdout, "GATE IS WORTH IT") or "").startswith("NO"),
      f"{diff_of(r.stdout, 'GATE IS WORTH IT')} -> {verdict_of(r.stdout, 'GATE IS WORTH IT')}")

# --- two seeds only -> PROVISIONAL over the shared seeds -------------------------------
r = run({("plain_full", 8): 200, ("plain_full", 9): 200})
out = r.stdout
check("runs with 2 seeds of a new arm", r.returncode == 0, r.stderr.strip()[-200:])
check("the comparison names the shared seeds", "plain_full: compared over seeds [8, 9]" in out)
got = diff_of(out, "GATE IS WORTH IT")
# gated_full over seeds 8 and 9 is (324 + 319) / 2 = 321.5
check("the difference uses only the shared seeds",
      got is not None and abs(got - (321.5 - 200)) < 0.05, f"got {got}")
check("PROVISIONAL with 2 seeds", "PROVISIONAL" in out)

print()
print("ALL TESTS PASS" if not fails else "FAILURES: " + ", ".join(fails))
sys.exit(1 if fails else 0)

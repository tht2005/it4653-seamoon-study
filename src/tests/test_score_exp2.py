"""Check score_exp2.py on synthetic arms whose success count is known exactly.

The real rand_full runs were still training when the scorer was written, so the scorer is
checked here against arms built by hand: k proteins given an error of 0.5 (a success) and
the rest 0.9 (a failure), beside the real base_full runs. That pins the counts, the
percentages, the paired drop against base_full's 450/444/432, all three branches of the
floor verdict, the PROVISIONAL path with 2 seeds, and the clean exit when no rand_full
result exists yet.

Run from the project root: python3 -I exp34/scripts/test_score_exp2.py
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

HERE = _pick(os.environ.get("SCORER"), "exp34/scripts/score_exp2.py", "src/score_exp2.py")
RES = _pick(os.environ.get("RESULTS"), "exp34/results", "results")
UTILS = _pick(os.environ.get("UTILS"), "external/seamoon/utils",
              os.path.join(_ROOT, "code/seamoon/utils") if _ROOT else None)
fails = []


def check(name, ok, detail=""):
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  {detail}" if detail else ""))
    if not ok:
        fails.append(name)


base_rows = list(csv.DictReader(open(f"{RES}/eval_base_full_s8_per_protein.csv")))
prots = [r["protein"] for r in base_rows]


def write_rand(d, seed, k):
    """k proteins succeed (0.5000000), the rest fail (0.9000000)."""
    with open(f"{d}/eval_rand_full_s{seed}_per_protein.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["protein", "run_best_nsse", "released_best_nsse"])
        for i, r in enumerate(base_rows):
            w.writerow([r["protein"], "0.5000000" if i < k else "0.9000000",
                        r["released_best_nsse"]])


def run(k_by_seed):
    d = tempfile.mkdtemp(prefix="exp2score_")
    for s in (8, 9, 10):
        shutil.copy(f"{RES}/eval_base_full_s{s}_per_protein.csv", d)
    for s, k in k_by_seed.items():
        write_rand(d, s, k)
    r = sp.run([sys.executable, "-I", HERE, d, UTILS], capture_output=True, text=True)
    shutil.rmtree(d, ignore_errors=True)
    return r


# --- all three seeds succeed on exactly 150 -> the floor is 150, above 100 --------------
r = run({8: 150, 9: 150, 10: 150})
check("runs with 3 seeds", r.returncode == 0, r.stderr.strip()[-200:])
out = r.stdout
m = re.search(r"THE FLOOR.*?\n\s+([\d.]+) proteins \(([\d.]+)% of 1121\), 95% CI \[([\d.]+), ([\d.]+)\]",
              out, re.S)
check("floor count is exactly 150", bool(m) and abs(float(m.group(1)) - 150.0) < 1e-6,
      m.group(1) if m else "not parsed")
check("floor percent is 150/1121", bool(m) and abs(float(m.group(2)) - 100 * 150 / 1121) < 0.01,
      m.group(2) if m else "")
check("interval brackets the estimate",
      bool(m) and float(m.group(3)) < 150.0 < float(m.group(4)),
      f"[{m.group(3)}, {m.group(4)}]" if m else "")
check("verdict REPRODUCED at 150", "REPRODUCED as we read it" in out)
check("per-seed line shows 150/150/150", "rand_full 150/150/150" in out, )
check("no PROVISIONAL with 3 seeds", "PROVISIONAL" not in out)
# the drop against base_full: base_full is 450/444/432, mean 442.0 -> 150 - 442 = -292
m2 = re.search(r"THE DROP.*?difference ([-+][\d.]+) proteins", out, re.S)
check("drop is 150 minus base_full's mean", bool(m2) and abs(float(m2.group(1)) + 292.0) < 0.6,
      m2.group(1) if m2 else "not parsed")
check("drop verdict is DIFFERS below", "DIFFERS, the random input scores lower" in out)

# --- a floor of 60 -> below 100 ---------------------------------------------------------
r = run({8: 60, 9: 60, 10: 60})
check("verdict NOT REPRODUCED at 60", "NOT REPRODUCED" in r.stdout, )

# --- a floor at 100 itself -> the interval should span it --------------------------------
r = run({8: 100, 9: 100, 10: 100})
check("verdict spans 100 at a floor of 100", "CANNOT BE TOLD APART" in r.stdout,
      [l for l in r.stdout.splitlines() if "verdict (our reading)" in l])

# --- only two seeds -> PROVISIONAL, and the mean is over those two ------------------------
r = run({8: 150, 9: 250})
check("runs with 2 seeds", r.returncode == 0, r.stderr.strip()[-200:])
check("PROVISIONAL with 2 seeds", "PROVISIONAL" in r.stdout)
m3 = re.search(r"THE FLOOR.*?\n\s+([\d.]+) proteins", r.stdout, re.S)
check("floor averages the seeds present", bool(m3) and abs(float(m3.group(1)) - 200.0) < 1e-6,
      m3.group(1) if m3 else "not parsed")

# --- no rand arm at all -> a clear exit, not a crash --------------------------------------
d = tempfile.mkdtemp(prefix="exp2score_")
for s in (8, 9, 10):
    shutil.copy(f"{RES}/eval_base_full_s{s}_per_protein.csv", d)
r = sp.run([sys.executable, "-I", HERE, d, UTILS], capture_output=True, text=True)
shutil.rmtree(d, ignore_errors=True)
check("missing rand arm exits with a message", r.returncode != 0 and "has not produced" in
      (r.stdout + r.stderr), (r.stdout + r.stderr).strip()[-120:])

print()
print("ALL TESTS PASS" if not fails else "FAILURES: " + ", ".join(fails))
sys.exit(1 if fails else 0)

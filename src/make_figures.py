"""The four figures of the IT4653 SeaMoon project, built from the stored result files.

Nothing here recomputes a statistic. The effect sizes and their intervals are READ OUT of the
four scorers' dated output files, by a strict pattern that fails loudly if a line is missing, so
a figure can never drift from the published number; the per-protein counts come from the stored
per-protein CSVs. That keeps one source of truth: the scorer output named in FACTS.md.

  fig1_effects      the four experiments' headline effects in percentage points, with intervals
  fig2_tm_groups    success RATE by closest-training TM-score, per arm, against NMA
  fig3_ceiling      the 10 A mode-mixing ceiling against k, with the arms marked
  fig4_ablations    experiment 3's three drops beside the paper's 6 to 15% band

Static images for a report, so: one light surface, no interaction layer, and every mark carries
a visible value label (the palette's mid-tone hues sit below 3:1 on white, which the data-viz
rule covers with direct labels). Categorical hues are the default palette's slots in their fixed
order; the diverging pair blue/red carries the sign in the two interval plots. Both palettes were
run through the validator: all checks pass but the contrast warning, which the labels answer.

Usage: python3 -I exp34/scripts/make_figures.py [results dir] [utils dir] [ceiling csv] [out dir]
Defaults: exp34/results, external/seamoon/utils, explore/results/nma_ceiling_test_rc10.csv,
exp34/results/figures. Needs matplotlib (env/requirements-figures.txt in the release).
"""
import csv
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

RES = sys.argv[1] if len(sys.argv) > 1 else "exp34/results"
UTILS = sys.argv[2] if len(sys.argv) > 2 else "external/seamoon/utils"
CEIL = sys.argv[3] if len(sys.argv) > 3 else "explore/results/nma_ceiling_test_rc10.csv"
OUT = sys.argv[4] if len(sys.argv) > 4 else os.path.join(RES, "figures")
STAMP = "2026-12-22"
os.makedirs(OUT, exist_ok=True)

LINE = 0.6
SEEDS = (8, 9, 10)
# the default categorical palette, slots in their fixed order, and the diverging poles
C = {"blue": "#257de0", "orange": "#f47230", "aqua": "#00b894", "yellow": "#f2a600",
     "magenta": "#ee7fac", "red": "#ec4647", "gray": "#efefef",
     "ink": "#191919", "ink2": "#666666"}
GAIN, COST = C["blue"], C["red"]

plt.rcParams.update({
    "figure.dpi": 110, "savefig.dpi": 200, "savefig.bbox": "tight",
    "font.size": 9, "axes.titlesize": 10.5, "axes.labelsize": 9,
    "text.color": C["ink"], "axes.labelcolor": C["ink"], "axes.edgecolor": C["ink2"],
    "xtick.color": C["ink2"], "ytick.color": C["ink2"],
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6,
    "axes.axisbelow": True, "legend.frameon": False, "figure.facecolor": "white",
    "axes.facecolor": "white",
})


# --------------------------------------------------------------- reading the stored results
def rows(p):
    with open(p, newline="") as f:
        return list(csv.DictReader(f))


DIFF = re.compile(r"difference\s+([-+][\d.]+) proteins \(([-+][\d.]+) pp\), "
                  r"95% CI \[([-+][\d.]+), ([-+][\d.]+)\] pp")


def grab(path, header):
    """The difference line that follows the first line matching `header`."""
    text = open(path).read()
    m = re.search(header, text, re.M)
    if not m:
        raise SystemExit(f"{path}: no line matching {header!r}")
    m2 = DIFF.search(text, m.end())
    if not m2:
        raise SystemExit(f"{path}: no difference line after {header!r}")
    return (float(m2.group(1)), float(m2.group(2)), float(m2.group(3)), float(m2.group(4)))


def seamoon_arm(name):
    out = {}
    for s in SEEDS:
        p = os.path.join(RES, f"eval_{name}_s{s}_per_protein.csv")
        if os.path.exists(p):
            out[s] = {r["protein"]: float(r["run_best_nsse"]) for r in rows(p)}
    return out


def mode_arm(name):
    out = {}
    for s in SEEDS:
        p = os.path.join(RES, f"{name}_s{s}_test_eval.csv")
        if os.path.exists(p):
            out[s] = {r["protein"]: float(r["nsse_min"]) for r in rows(p)}
    return out


def rate(runs, prots):
    n = len(runs)
    return [sum(runs[s][p] < LINE for s in runs) / n for p in prots]


def note_below(fig, text):
    """A caption under the axes; the figure reserves room for it and `tight` keeps it."""
    fig.text(0.01, 0.012, text, fontsize=7.5, color=C["ink2"], va="bottom", ha="left")


def interval_plot(ax, labels, vals, title, counts=None):
    """A dot-and-interval row per effect, sign carried by the diverging pair.

    Every value is labelled at the right end of its interval, which for a cost points back
    towards zero and so never runs into the axis labels."""
    y = list(range(len(labels)))[::-1]
    for i, (yy, (m, lo, hi)) in enumerate(zip(y, vals)):
        col = GAIN if m > 0 else COST
        ax.plot([lo, hi], [yy, yy], color=col, linewidth=2, solid_capstyle="round", zorder=3)
        ax.plot([m], [yy], "o", color=col, markersize=8, zorder=4,
                markeredgecolor="white", markeredgewidth=2)
        txt = f"{m:+.2f} pp" + (f"  ({counts[i]:+.1f} proteins)" if counts else "")
        ax.annotate(txt, (hi, yy), xytext=(7, 0), textcoords="offset points",
                    va="center", ha="left", color=C["ink"], fontsize=8.5)
    ax.axvline(0, color="#bdbdbd", linewidth=1, zorder=2)
    ax.set_yticks(y, labels)
    ax.set_xlabel("effect on the success rate (percentage points of 1,121 test proteins)")
    ax.set_title(title, loc="left", color=C["ink"])
    ax.grid(axis="y", visible=False)


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"))
    plt.close(fig)
    print(f"wrote {OUT}/{name}.png and .pdf")


# --------------------------------------------------------------------------- figure 1
e1 = os.path.join(RES, f"score_exp1_{STAMP}.txt")
e2 = os.path.join(RES, f"score_exp2_{STAMP}.txt")
e3 = os.path.join(RES, f"score_exp3_{STAMP}.txt")
e4 = os.path.join(RES, f"score_exp4_{STAMP}.txt")

EFFECTS = [
    ("1 \u00b7 pruning by sequence match, against its random control", e1, r"^SEQUENCE RULE:"),
    ("1 \u00b7 pruning by structure match, against its random control", e1, r"^STRUCTURE RULE:"),
    ("2 \u00b7 the pLM embedding: random input against real", e2, r"^THE DROP:"),
    ("3 \u00b7 loss freedom off: permutation (pruned list)", e3, r"^noperm_seqp \("),
    ("3 \u00b7 loss freedom off: sign flip (pruned list)", e3, r"^nosign_seqp \("),
    ("3 \u00b7 loss freedom off: reflection (pruned list)", e3, r"^norefl_seqp \("),
    ("4 \u00b7 restricted model beats the best single soft mode", e4, r"^PASS:"),
    ("4 \u00b7 the restriction to the 20 softest modes itself", e4, r"^RESTRICTION HELPS:"),
    ("4 \u00b7 restricted model depends less on training relatives", e4, r"^DEPENDENCE:"),
]
vals, labels, counts = [], [], []
for lab, path, header in EFFECTS:
    prot, pp, lo, hi = grab(path, header)
    vals.append((pp, lo, hi))
    labels.append(lab)
    counts.append(prot)

fig, ax = plt.subplots(figsize=(9.2, 4.8))
fig.subplots_adjust(bottom=0.22, left=0.34, right=0.97, top=0.90)
interval_plot(ax, labels, vals,
              "The four experiments' headline effects, with 95% bootstrap intervals", counts)
ax.set_xlim(-31, 40)
note_below(fig,
           "Blue: the change helps. Red: it costs. Each interval is a 95% percentile bootstrap "
           "over the 1,121 test proteins (10,000 draws, paired,\nRNG seed 0); an effect counts "
           "as real when its interval excludes 0, which all nine do. One percentage point is "
           "11.21 proteins.\nRead off the four scorers' output of " + STAMP + "; the nine "
           "full-list ablations and the two extra experiment 4 arms are not yet run.")
save(fig, "fig1_effects")

# --------------------------------------------------------------------------- figure 2
tm = {r["id_ligne"]: float(r["valeur_max"])
      for r in rows(os.path.join(UTILS, "splits", "struct_sim_max_train_test.csv"))}
nma = {}
for r in rows(os.path.join(UTILS, "results", "nolb_hopma.csv")):
    nma[r["prot"]] = min(nma.get(r["prot"], 9.0), float(r["err"]))

ARMS2 = [("SeaMoon, full list", seamoon_arm("base_full"), C["blue"]),
         ("SeaMoon, pruned list", seamoon_arm("base_seqp"), C["orange"]),
         ("random input (exp. 2)", seamoon_arm("rand_full"), C["aqua"]),
         ("restricted model (exp. 4)", mode_arm("gated_full"), C["yellow"])]
prots = sorted(next(iter(ARMS2[0][1].values())))
BINS = [(0, 0.5, "below 0.5"), (0.5, 0.7, "0.5 to 0.7"), (0.7, 0.9, "0.7 to 0.9"),
        (0.9, 1.01, "0.9 and above")]
idx = {lab: [i for i, p in enumerate(prots) if p in tm and lo <= tm[p] < hi]
       for lo, hi, lab in BINS}

fig, ax = plt.subplots(figsize=(8.6, 4.6))
fig.subplots_adjust(bottom=0.28, left=0.09, right=0.98, top=0.92)
w = 0.16
xs = list(range(len(BINS)))
for j, (lab, runs, col) in enumerate(ARMS2):
    r = rate(runs, prots)
    heights = [100 * sum(r[i] for i in idx[b[2]]) / len(idx[b[2]]) for b in BINS]
    pos = [x + (j - 2) * w for x in xs]
    ax.bar(pos, heights, width=w * 0.88, color=col, label=lab, zorder=3)
    for x, h in zip(pos, heights):
        ax.annotate(f"{h:.0f}", (x, h), xytext=(0, 2), textcoords="offset points",
                    ha="center", fontsize=7.5, color=C["ink"])
heights = [100 * sum(nma.get(prots[i], 9) < LINE for i in idx[b[2]]) / len(idx[b[2]])
           for b in BINS]
pos = [x + 2 * w for x in xs]
ax.bar(pos, heights, width=w * 0.88, color=C["magenta"], label="published NMA (physics)", zorder=3)
for x, h in zip(pos, heights):
    ax.annotate(f"{h:.0f}", (x, h), xytext=(0, 2), textcoords="offset points",
                ha="center", fontsize=7.5, color=C["ink"])
ax.set_xticks(xs, [f"{b[2]}\n({len(idx[b[2]])} proteins)" for b in BINS])
ax.set_xlabel("TM-score of the test protein to its closest training structure")
ax.set_ylabel("test proteins that succeed (%)")
ax.set_title("Where the lead over physics lives: success rate by training similarity",
             loc="left", color=C["ink"])
ax.grid(axis="x", visible=False)
ax.legend(ncol=3, loc="upper left", fontsize=8)
ax.set_ylim(0, 78)
note_below(fig,
           "Mean over seeds 8, 9 and 10, of 1,121 test proteins split by how similar each is "
           "to its closest training structure. The full-list\nmodel pulls away from physics "
           "only where a close relative was in training; pruning removes that lead and leaves "
           "the unfamiliar\nfolds untouched. The random-input floor is flat across the groups, "
           "so nothing leaks through it.")
save(fig, "fig2_tm_groups")

# --------------------------------------------------------------------------- figure 3
ceil_rows = rows(CEIL)
ks = sorted({int(r["k"]) for r in ceil_rows})
ceiling = {k: sum(1 for r in ceil_rows if int(r["k"]) == k and float(r["comb_min"]) < LINE)
           for k in ks}
single3 = sum(1 for r in ceil_rows if r["k"] == "3" and float(r["single_min"]) < LINE)
n_test = len({r["protein"] for r in ceil_rows})
base_full_mean = sum(rate(seamoon_arm("base_full"), prots))
gated_mean = sum(rate(mode_arm("gated_full"), prots))
nma_count = sum(nma.get(p, 9) < LINE for p in prots)

fig, ax = plt.subplots(figsize=(8.4, 4.8))
fig.subplots_adjust(bottom=0.24, left=0.10, right=0.98, top=0.92)
ax.plot(ks, [ceiling[k] for k in ks], "-o", color=C["blue"], linewidth=2, markersize=7,
        markeredgecolor="white", markeredgewidth=1.5, zorder=4,
        label="ceiling: best mix of the k softest modes")
for k in (3, 10, 20, 100):
    ax.annotate(f"{ceiling[k]}", (k, ceiling[k]), xytext=(0, 9), textcoords="offset points",
                ha="center", fontsize=8.5, color=C["ink"])
REFS = [(base_full_mean, f"SeaMoon retrained, full list  {base_full_mean:.0f}", 1.05, "left"),
        (gated_mean, f"restricted model, experiment 4  {gated_mean:.0f}", 1.05, "left"),
        (nma_count, f"published NMA  {nma_count}", 100, "right"),
        (single3, f"best single mode of the 3 softest  {single3}", 9.0, "left")]
for y, text, xa, ha in REFS:
    ax.axhline(y, color="#bdbdbd", linewidth=1, zorder=2)
    dy = -12 if y == single3 else 4          # the 289 line sits just under 303: label below it
    ax.annotate(text, (xa, y), xytext=(0, dy), textcoords="offset points", ha=ha,
                fontsize=8, color=C["ink2"], zorder=5,
                bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
ax.set_xscale("log")
ax.set_xticks(ks, [str(k) for k in ks])
ax.set_xlabel("k, the number of softest elastic modes the motion may mix (springs to 10 Å)")
ax.set_ylabel(f"test proteins that succeed (of {n_test})")
ax.set_title("What the physics basis can reach, and what the models reach inside it",
             loc="left", color=C["ink"])
ax.grid(axis="x", visible=False)
ax.set_ylim(140, 1215)
ax.legend(loc="lower right", fontsize=8)
note_below(fig,
           "The ceiling fits the mixing coefficients to the TRUE motion, so it is an upper "
           "bound and not a prediction. Experiment 4\npredicts the 20 coefficients from the "
           "sequence alone and reaches 323 of the 958 its own basis allows; 20 random "
           "directions\nreach 0. Counts from the 10 \u00c5 ceiling table and the stored "
           "per-protein files; model counts are the mean over seeds 8, 9 and 10.")
save(fig, "fig3_ceiling")

# --------------------------------------------------------------------------- figure 4
A4 = [("permutation", r"^noperm_seqp \("), ("sign flip", r"^nosign_seqp \("),
      ("reflection", r"^norefl_seqp \(")]
vals, labels, counts = [], [], []
for lab, header in A4:
    prot, pp, lo, hi = grab(e3, header)
    vals.append((pp, lo, hi))
    labels.append(lab + " turned off")
    counts.append(prot)

fig, ax = plt.subplots(figsize=(8.4, 3.0))
fig.subplots_adjust(bottom=0.36, left=0.22, right=0.97, top=0.86)
ax.axvspan(-15, -6, color=C["gray"], zorder=1)
interval_plot(ax, labels, vals,
              "Experiment 3: each loss freedom turned off, on the pruned training list", counts)
ax.annotate("the paper's \u201c6 to 15%\u201d drop,\nread as percentage points",
            (-10.5, 2.46), ha="center", va="center", fontsize=8, color=C["ink2"])
ax.set_xlim(-17, 7)
ax.set_ylim(-0.6, 2.8)
note_below(fig,
           "Our drops are against the pruned-list baseline (352.3 proteins of 1,121, three "
           "seeds). The paper's range is for its own full-list\nsetting, so the band is a "
           "landmark and not a like-for-like comparison; the nine full-list runs that would "
           "make it one are\nprepared and not yet run. Read off score_exp3 of " + STAMP + ".")
save(fig, "fig4_ablations")

print("\nfigures written to", OUT)

"""The two-panel figure that says what this project's "motion" and "trajectory" actually are.

  LEFT  the protein in ordinary space: n residues, the original conformation and the goal one,
        with the displacement of every m-th residue drawn as an arrow.
  RIGHT the same thing as ONE point in R^3n, the space the method really works in: the whole
        protein is a single configuration, the motion is the chord from the original to the
        goal, and a prediction is a direction out of the original.

Why the right panel earns its place. Flatten the n residues and every part of this study is a
statement about R^3n: the ground truth is a vector, the model's output is a vector, the 20
softest elastic modes span a 20-dimensional SUBSPACE of it, and SeaMoon's score is an angle --
its NSSE is 1 - cos^2(theta) under the coverage-weighted inner product, so

    success (NSSE < 0.6)  <=>  cos^2(theta) > 0.4  <=>  theta < 50.8 degrees

(or more than 129.2, because the loss ignores a motion's sign). The panel draws that cone. It
also explains, without a word, why 20 random directions succeed on 0 of 1,121 test proteins: in
d = 3n dimensions a random direction is almost exactly orthogonal to any fixed one -- for a
230-residue protein the typical angle is 87.8 degrees.

Honesty, built into the drawing rather than written under it:
  - The chord is NOT a path. We know two experimental conformations and nothing about the route
    between them, so the real route is drawn as a faint curve marked "not modelled".
  - Only the DIRECTION of a prediction carries information: the loss ignores its size. Every
    predicted ray is therefore drawn at the same radius, and the amplitude in the left panel is
    a display choice, stated in the caption.
  - Different rays span different 2-planes of R^3n, so the panel superimposes several exact
    2-D sections: each ray's angle to the true motion is exact, the angles BETWEEN two rays are
    not meaningful.
  - The rigid motions (3 translations, 3 rotations) are projected out before anything is
    measured, as they are everywhere else in this study; otherwise the chord would be mostly
    drift.

Usage: python3 -I make_space_figure.py [data dir] [protein or "auto"] [out dir] [cutoff]
Defaults: the 10 proteins SeaMoon bundles, "auto", exp34/results/figures, 10.0 angstrom.
Needs numpy, torch (to read the data files) and matplotlib.
"""
import math
import os
import sys
import zlib

import numpy as np
import torch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import enm  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Wedge  # noqa: E402

DATA = sys.argv[1] if len(sys.argv) > 1 else "external/seamoon/data_test/training_data"
WANT = sys.argv[2] if len(sys.argv) > 2 else "auto"
OUT = sys.argv[3] if len(sys.argv) > 3 else "exp34/results/figures"
CUT = float(sys.argv[4]) if len(sys.argv) > 4 else 10.0
K = 20
LINE = 0.6
THETA_OK = math.degrees(math.acos(math.sqrt(1.0 - LINE)))      # 50.8 degrees
C = {"blue": "#257de0", "orange": "#f47230", "aqua": "#00b894", "yellow": "#f2a600",
     "magenta": "#ee7fac", "red": "#ec4647", "ink": "#191919", "ink2": "#666666",
     "gray": "#efefef"}

plt.rcParams.update({
    "figure.dpi": 110, "savefig.dpi": 200, "savefig.bbox": "tight",
    "font.size": 9, "axes.titlesize": 10.5, "axes.labelsize": 9,
    "text.color": C["ink"], "axes.labelcolor": C["ink"], "axes.edgecolor": C["ink2"],
    "xtick.color": C["ink2"], "ytick.color": C["ink2"],
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6,
    "axes.axisbelow": True, "legend.frameon": False,
    "figure.facecolor": "white", "axes.facecolor": "white",
})


def load(name):
    d = torch.load(f"{DATA}/{name}_ProstT5_data.pt", map_location="cpu", weights_only=False)
    cov = np.asarray(d["data"][0][2], dtype=np.float64)
    xyz = torch.as_tensor(d["ref"]).double().numpy().reshape(-1, 3)
    g = torch.as_tensor(d["eigvects"]).double().numpy()[:, 0]      # ground-truth motion 1 of 3
    assert len(cov) == len(xyz) and g.shape[0] == 3 * len(xyz), name
    return xyz, g, cov


def angle_of(nsse):
    """SeaMoon's error is 1 - cos^2(theta), so an error is an angle in R^3n."""
    return math.degrees(math.acos(math.sqrt(max(0.0, min(1.0, 1.0 - nsse)))))


def measure(name):
    """Everything the right panel draws, for one protein, with the rigid part projected out."""
    xyz, g, cov = load(name)
    n = len(xyz)
    w = np.repeat(cov, 3)
    sw = np.sqrt(w)
    q = enm.rigid_basis(xyz)
    g = g - q @ (q.T @ g)                                  # the chord, rigid part removed
    _vals, v, _zero = enm.soft_modes(xyz, CUT, K)
    # the best mix of the 20 softest modes, in the coverage-weighted metric the score uses
    c, *_ = np.linalg.lstsq(sw[:, None] * v, sw * g, rcond=None)
    mix = v @ c
    e_mix = enm.nsse(mix.reshape(n, 3), g.reshape(n, 3), cov)
    singles = [enm.nsse(v[:, k].reshape(n, 3), g.reshape(n, 3), cov) for k in range(K)]
    e_single, k_single = min((e, k) for k, e in enumerate(singles))
    rng = np.random.default_rng(zlib.crc32(name.encode()))   # the ceiling script's own seed rule
    r = rng.standard_normal(3 * n)
    r -= q @ (q.T @ r)
    e_rand = enm.nsse(r.reshape(n, 3), g.reshape(n, 3), cov)
    return dict(name=name, xyz=xyz, g=g, cov=cov, n=n, mix=mix,
                e_mix=e_mix, e_single=e_single, k_single=k_single, e_rand=e_rand)


def main():
    names = sorted(f[:-len("_ProstT5_data.pt")] for f in os.listdir(DATA)
                   if f.endswith("_ProstT5_data.pt"))
    if not names:
        sys.exit(f"no *_ProstT5_data.pt under {DATA}")
    os.makedirs(OUT, exist_ok=True)

    print(f"{len(names)} proteins in {DATA}; cutoff {CUT} A, {K} softest modes, "
          f"ground-truth motion 1 of 3")
    print(f"the success line NSSE < {LINE} is an angle of {THETA_OK:.1f} degrees in R^3n\n")
    print(f"{'protein':18s} {'n':>5s} {'NSSE 20-mode mix':>17s} {'angle':>7s} "
          f"{'best single':>12s} {'random':>8s}")
    table = {}
    for nm in names:
        m = measure(nm)
        table[nm] = m
        print(f"{nm:18s} {m['n']:5d} {m['e_mix']:17.4f} {angle_of(m['e_mix']):6.1f}d "
              f"{m['e_single']:12.4f} {m['e_rand']:8.4f}")
    # The rule for picking the protein to draw, stated before the numbers are looked at:
    # the one whose true motion the 20 softest modes capture best, i.e. the clearest
    # illustration of what the restriction of experiment 4 buys. Ties go to the longer chain.
    if WANT == "auto":
        pick = min(names, key=lambda nm: (table[nm]["e_mix"], -table[nm]["n"]))
        print(f"\nrule: the protein whose motion the {K} softest modes capture best -> {pick}")
    else:
        pick = WANT
        print(f"\nprotein given on the command line: {pick}")
    m = table[pick]
    xyz, g, n = m["xyz"], m["g"], m["n"]

    # ---------------------------------------------------------------- the amplitude, a choice
    g3 = g.reshape(n, 3)
    extent = float(np.linalg.norm(xyz.max(0) - xyz.min(0)))
    amp = 0.07 * extent / float(np.abs(g3).max())        # so the largest arrow is 7% of the box
    goal = xyz + amp * g3
    rms = float(np.sqrt((amp * g3 ** 2).sum() / n))
    print(f"display amplitude: largest residue displacement {amp * np.abs(g3).max():.1f} A "
          f"(7% of the {extent:.0f} A box); this is a drawing choice, not a measurement")

    fig = plt.figure(figsize=(11.6, 5.0))
    fig.subplots_adjust(left=0.01, right=0.97, bottom=0.21, top=0.88, wspace=0.08)

    # ---------------------------------------------------------------- panel A, ordinary space
    ax = fig.add_subplot(1, 2, 1, projection="3d")
    ax.plot(*xyz.T, color="#b9b9b9", linewidth=1.3, label="original state")
    ax.plot(*goal.T, color=C["blue"], linewidth=1.3, label="goal state")
    step = max(1, n // 28)
    for i in range(0, n, step):
        a, b = xyz[i], goal[i]
        ax.plot(*np.stack([a, b]).T, color=C["orange"], linewidth=1.3, alpha=0.95)
    ax.set_title(f"A  the protein moves in ordinary space\n{pick}, n = {n} residues "
                 f"(C\u03b1 trace)", loc="left", color=C["ink"])
    ax.legend(loc="upper left", fontsize=8)
    ax.set_xticks([]), ax.set_yticks([]), ax.set_zticks([])
    ax.grid(False)
    ax.set_box_aspect((1, 1, 1))
    for pane in (ax.xaxis, ax.yaxis, ax.zaxis):
        pane.pane.set_facecolor("white")
        pane.pane.set_edgecolor("#e8e8e8")
        pane.line.set_color("#e8e8e8")
    ax.text2D(0.0, -0.06, f"every {step}th residue's displacement is drawn; the amplitude is a "
              f"drawing choice", transform=ax.transAxes, fontsize=7.5, color=C["ink2"])

    # ---------------------------------------------------------------- panel B, configuration space
    ax2 = fig.add_subplot(1, 2, 2)
    R = 1.0
    ax2.add_patch(Wedge((0, 0), R * 1.55, -THETA_OK, THETA_OK, facecolor=C["gray"],
                        edgecolor="none", zorder=1))
    ax2.annotate(f"a prediction succeeds anywhere\nin this cone: within "
                 f"{THETA_OK:.1f}\u00b0 of the truth",
                 (R * 1.38, -R * 0.74), fontsize=8, color=C["ink2"], ha="center")
    # the chord: original -> goal
    ax2.annotate("", xy=(R, 0), xytext=(0, 0),
                 arrowprops=dict(arrowstyle="-|>", color=C["orange"], lw=2.4,
                                 shrinkA=0, shrinkB=0))
    ax2.plot([0], [0], "o", color=C["blue"], markersize=11, markeredgecolor="white",
             markeredgewidth=2, zorder=5)
    ax2.plot([R], [0], "o", color=C["orange"], markersize=11, markeredgecolor="white",
             markeredgewidth=2, zorder=5)
    ax2.annotate("original state\n(the whole protein,\none point)", (0, 0), xytext=(-6, 12),
                 textcoords="offset points", ha="right", va="bottom", fontsize=8.5,
                 color=C["ink"])
    ax2.annotate("goal state", (R, 0), xytext=(12, -4), textcoords="offset points",
                 ha="left", fontsize=8.5, color=C["ink"])
    ax2.annotate("the true motion: the chord", (R * 0.52, 0), xytext=(0, -16),
                 textcoords="offset points", ha="center", fontsize=8.5, color=C["orange"])
    # the real route, which we do not model
    t = np.linspace(0, 1, 60)
    ax2.plot(R * t, -R * 0.26 * np.sin(math.pi * t), ls=(0, (3, 3)), color=C["ink2"], lw=1.2)
    ax2.annotate("the route the protein really takes:\nnot modelled, not measured",
                 (R * 0.5, -R * 0.26), xytext=(0, -8), textcoords="offset points",
                 va="top", ha="center", fontsize=8, color=C["ink2"])
    # the rays: each at its exact angle to the truth, all at one radius (the size means nothing)
    rays = [(angle_of(m["e_mix"]), C["blue"],
             f"best mix of the {K} softest modes\nNSSE {m['e_mix']:.2f}, "
             f"{angle_of(m['e_mix']):.0f}\u00b0  \u2192 the ceiling"),
            (angle_of(m["e_single"]), C["aqua"],
             f"best single soft mode (#{m['k_single'] + 1})\n"
             f"NSSE {m['e_single']:.2f}, {angle_of(m['e_single']):.0f}\u00b0"),
            (angle_of(m["e_rand"]), C["magenta"],
             f"a random direction\nNSSE {m['e_rand']:.2f}, "
             f"{angle_of(m['e_rand']):.0f}\u00b0  \u2192 nearly orthogonal")]
    for th, col, lab in rays:
        rad = math.radians(th)
        ax2.annotate("", xy=(R * math.cos(rad), R * math.sin(rad)), xytext=(0, 0),
                     arrowprops=dict(arrowstyle="-|>", color=col, lw=1.8, shrinkA=0, shrinkB=0))
        ax2.annotate(lab, (R * math.cos(rad), R * math.sin(rad)),
                     xytext=(10, 4), textcoords="offset points",
                     ha="left", va="bottom", fontsize=8, color=col)
    ax2.axhline(0, color="#d8d8d8", lw=0.8, zorder=0)
    ax2.axvline(0, color="#d8d8d8", lw=0.8, zorder=0)
    ax2.set_xlim(-1.02, 1.95)
    ax2.set_ylim(-0.95, 1.30)
    ax2.set_aspect("equal")
    ax2.set_xticks([]), ax2.set_yticks([])
    ax2.grid(False)
    ax2.set_xlabel("along the true motion", color=C["ink2"])
    ax2.set_ylabel("orthogonal to the true motion", color=C["ink2"])
    ax2.set_title(f"B  the same motion in configuration space\n"
                  f"$\\mathbb{{R}}^{{3n}}$ with 3n = {3 * n}: the protein is ONE point",
                  loc="left", color=C["ink"])

    fig.text(0.01, 0.015,
             "Left: ordinary space, one arrow per residue. Right: the same motion with the "
             "whole protein as a single point, which is the space SeaMoon's loss works in -- "
             "its error is 1 - cos\u00b2(angle), so the\nsuccess line NSSE < 0.6 is exactly a "
             f"cone of {THETA_OK:.1f}\u00b0 (mirrored, since the loss ignores sign). Every ray "
             "is drawn at its exact angle to the true motion, but different rays span different "
             "planes of\n"
             f"$\\mathbb{{R}}^{{{3 * n}}}$, so angles BETWEEN rays mean nothing; all are drawn "
             "at one radius because the loss ignores a motion's size. Rigid translations and "
             "rotations are projected out first.",
             fontsize=7.5, color=C["ink2"], va="bottom", ha="left")

    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, f"fig5_space.{ext}"))
    plt.close(fig)
    print(f"\nwrote {OUT}/fig5_space.png and .pdf")
    print(f"  the cone is {THETA_OK:.1f} degrees; random sits at {angle_of(m['e_rand']):.1f}, "
          f"the {K}-mode ceiling at {angle_of(m['e_mix']):.1f}")
    del rms


if __name__ == "__main__":
    main()

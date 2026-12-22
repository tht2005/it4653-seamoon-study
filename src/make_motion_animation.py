"""An animation of a real prediction: the protein moving, and the same move as one point.

This is a demonstration, not a diagram. It runs the trained experiment 4 model on proteins it
has never seen (the ones SeaMoon bundles with its repository are test proteins), takes the
motion it predicts, and plays it beside the movement the protein really makes.

  LEFT   the protein moving, n residues. Orange is the real movement, blue is ours.
  RIGHT  the whole protein as a single point, moving along its path. Both panels are the same
         two real vectors: the protein's measured displacement and the one the model predicts.
         The three axes are built from those two plus one more measured direction, so both
         paths lie EXACTLY in the space shown -- their lengths and the angle between them are
         the real ones. (The obvious alternative, the protein's three measured directions,
         would hide about a fifth of our prediction, and the hidden fifth is our error, so the
         two paths would look closer than they are. The script prints what it shows.)

Nothing is annotated with a score or a formula: the point is to see how close our move is.
The amplitude is a display choice and both moves are drawn at the same size, because the model
is trained to get the direction of the movement right, not its size.

Usage: python3 -I make_motion_animation.py <weights .pt> <seamoon code> [data dir]
                                           [protein or "auto"] [out dir] [frames] [cutoff]
Writes <out dir>/anim_<protein>.gif and .mp4 (mp4 only if ffmpeg is installed).
Needs numpy, torch and matplotlib; CPU only, about a minute.
"""
import math
import os
import sys

import numpy as np
import torch

WEIGHTS = os.path.abspath(sys.argv[1])
CODE = os.path.abspath(sys.argv[2])          # the SeaMoon clone: modes_model builds on its head
sys.path.insert(0, CODE)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import enm  # noqa: E402
import modes_model as mm  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import animation  # noqa: E402

DATA = sys.argv[3] if len(sys.argv) > 3 else os.path.join(CODE, "data_test/training_data")
WANT = sys.argv[4] if len(sys.argv) > 4 else "auto"
OUT = sys.argv[5] if len(sys.argv) > 5 else "exp34/results/figures"
FRAMES = int(sys.argv[6]) if len(sys.argv) > 6 else 48
CUT = float(sys.argv[7]) if len(sys.argv) > 7 else 10.0
K = 20
C = {"real": "#f47230", "ours": "#257de0", "ink": "#191919", "ink2": "#666666",
     "ghost": "#d6d6d6"}

plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 11, "text.color": C["ink"],
    "figure.facecolor": "white", "axes.facecolor": "white", "legend.frameon": False,
})


def load(name):
    d = torch.load(f"{DATA}/{name}_ProstT5_data.pt", map_location="cpu", weights_only=False)
    cov = np.asarray(d["data"][0][2], dtype=np.float64)
    xyz = torch.as_tensor(d["ref"]).double().numpy().reshape(-1, 3)
    g = torch.as_tensor(d["eigvects"]).double().numpy()[:, :3]        # (3n, 3) the real moves
    emb = torch.as_tensor(d["emb"]).float()                           # (n + 2, 1024)
    return xyz, g, cov, emb


def predict(model, xyz, emb, cov):
    """The model's three predicted moves for one protein, on the CPU."""
    n = len(xyz)
    _vals, v, _z = enm.soft_modes(xyz, CUT, K)
    vals = torch.as_tensor(_vals).float()[None]
    modes = torch.as_tensor(v).float().reshape(n, 3, K)[None]
    ref = torch.as_tensor(xyz).float()[None]
    lengths = torch.tensor([n])
    with torch.no_grad():
        x, _c = model(emb[None], lengths, ref, modes, vals)
    return x[0].double().numpy().reshape(3, 3 * n)                    # (3 moves, 3n)


def match(pred, truth, cov):
    """The pairing SeaMoon's score uses: the best of the 3 x 3 predicted-against-real pairs."""
    n = len(cov)
    best = None
    for j in range(pred.shape[0]):
        for t in range(truth.shape[1]):
            e = enm.nsse(pred[j].reshape(n, 3), truth[:, t].reshape(n, 3), cov)
            if best is None or e < best[0]:
                best = (e, j, t)
    return best


def main():
    names = sorted(f[:-len("_ProstT5_data.pt")] for f in os.listdir(DATA)
                   if f.endswith("_ProstT5_data.pt"))
    os.makedirs(OUT, exist_ok=True)
    model = mm.ModeMixer(gate=True, project=True)
    state = torch.load(WEIGHTS, map_location="cpu", weights_only=True)
    model.load_state_dict(state)
    model.eval()
    print(f"model: experiment 4's gated mode-mixing network, "
          f"{sum(p.numel() for p in model.parameters()):,} parameters, on the CPU")
    print(f"{len(names)} proteins, none of them seen in training\n")

    print(f"{'protein':18s} {'n':>5s} {'our best error':>15s} {'succeeds (<0.6)':>16s}")
    tab = {}
    for nm in names:
        xyz, g, cov, emb = load(nm)
        pred = predict(model, xyz, emb, cov)
        e, j, t = match(pred, g, cov)
        tab[nm] = dict(xyz=xyz, g=g, cov=cov, pred=pred, e=e, j=j, t=t, n=len(xyz))
        print(f"{nm:18s} {len(xyz):5d} {e:15.3f} {'yes' if e < 0.6 else 'no':>16s}")

    # The rule for which protein to show, stated before the numbers were looked at: the one the
    # model predicts best, because this is a demonstration of a prediction, not a sample of them.
    if WANT == "auto":
        pick = min(names, key=lambda nm: tab[nm]["e"])
        print(f"\nrule: the protein the model predicts best -> {pick}")
    else:
        pick = WANT
        print(f"\nprotein given on the command line: {pick}")
    m = tab[pick]
    n, cov = m["n"], m["cov"]
    w = np.repeat(cov, 3)
    real = m["g"][:, m["t"]].copy()
    ours = m["pred"][m["j"]].copy()
    q = enm.rigid_basis(m["xyz"])
    real -= q @ (q.T @ real)
    ours -= q @ (q.T @ ours)
    if (w * ours) @ real < 0:          # the model is trained without a sign; align it to look at
        ours = -ours
    ours *= math.sqrt(((w * real) @ real) / max(((w * ours) @ ours), 1e-30))   # same size
    print(f"showing {pick}: n = {n} residues, our error {m['e']:.3f} "
          f"(a success is below 0.6), prediction {m['j'] + 1} of 3 against real move "
          f"{m['t'] + 1} of 3")

    xyz = m["xyz"]
    r3, o3 = real.reshape(n, 3), ours.reshape(n, 3)
    extent = float(np.linalg.norm(xyz.max(0) - xyz.min(0)))
    amp = 0.15 * extent / float(np.abs(r3).max())
    print(f"display amplitude: the largest residue swings "
          f"{amp * np.abs(r3).max():.1f} A, 15% of the {extent:.0f} A box")

    # The right panel's three axes. They are built from the real move, our prediction and one
    # more measured direction, so that BOTH drawn vectors lie exactly in the space shown: the
    # lengths and the angle between them are the real ones, with nothing hidden off-screen.
    # (Using the protein's three measured directions instead would show all of the real move
    # but only about 80% of ours -- and the fifth that it hides is exactly our error, so the
    # two paths would look closer than they are. The capture is printed below either way.)
    other = [k for k in range(3) if k != m["t"]][0]
    sw = np.sqrt(w)
    b, _ = np.linalg.qr(np.stack([sw * real, sw * ours, sw * m["g"][:, other]], 1))
    coord = lambda vec: (b.T @ (sw * vec))                # noqa: E731
    cr, co = coord(real), coord(ours)
    shown = lambda vec: 100.0 * float(((b.T @ (sw * vec)) ** 2).sum()      # noqa: E731
                                      / ((sw * vec) @ (sw * vec)))
    print(f"the three axes show {shown(real):.1f}% of the real move and {shown(ours):.1f}% of "
          f"ours, so nothing of either is hidden")
    lim = 1.02 * max(np.abs(cr).max(), np.abs(co).max())

    fig = plt.figure(figsize=(10.4, 5.2))
    fig.subplots_adjust(left=0.0, right=1.0, bottom=0.07, top=0.93, wspace=0.0)
    axl = fig.add_subplot(1, 2, 1, projection="3d")
    axr = fig.add_subplot(1, 2, 2, projection="3d")

    pad = 0.02 * extent
    lo, hi = xyz.min(0) - pad, xyz.max(0) + pad
    mid, half = (lo + hi) / 2, float((hi - lo).max()) / 2
    for ax in (axl, axr):
        ax.set_box_aspect((1, 1, 1), zoom=1.28)
        ax.grid(False)
        ax.set_xticks([]), ax.set_yticks([]), ax.set_zticks([])
        for pane in (ax.xaxis, ax.yaxis, ax.zaxis):
            pane.pane.set_facecolor("white")
            pane.pane.set_edgecolor("#ececec")
            pane.line.set_color("#ececec")
    axl.set_xlim(mid[0] - half, mid[0] + half)
    axl.set_ylim(mid[1] - half, mid[1] + half)
    axl.set_zlim(mid[2] - half, mid[2] + half)
    axr.set_xlim(-lim, lim), axr.set_ylim(-lim, lim), axr.set_zlim(-lim, lim)

    line_r, = axl.plot(*xyz.T, color=C["real"], lw=2.0, zorder=3, label="how it really moves")
    line_o, = axl.plot(*xyz.T, color=C["ours"], lw=2.0, zorder=4, alpha=0.9,
                       label="how we predict it moves")
    axl.legend(loc="upper left", fontsize=9)
    axl.set_title(f"{pick}   {n} residues", loc="left", color=C["ink"])

    for a in range(3):
        e = np.zeros(3)
        e[a] = lim
        axr.plot(*np.stack([-e, e]).T, color="#e2e2e2", lw=1.0, zorder=1)
    trail_r, = axr.plot([], [], [], color=C["real"], lw=2.0, zorder=3)
    trail_o, = axr.plot([], [], [], color=C["ours"], lw=2.0, zorder=4)
    dot_r, = axr.plot([], [], [], "o", color=C["real"], ms=9, zorder=5,
                      markeredgecolor="white", markeredgewidth=1.5)
    dot_o, = axr.plot([], [], [], "o", color=C["ours"], ms=9, zorder=6,
                      markeredgecolor="white", markeredgewidth=1.5)
    axr.set_title("the whole protein, as one point", loc="left", color=C["ink"])

    fig.text(0.5, 0.02, "left: the protein moving.     right: the same two moves with the "
             "whole protein drawn as a single point.", ha="center", fontsize=8.5,
             color=C["ink2"])

    swing = np.sin(np.linspace(0, 2 * math.pi, FRAMES, endpoint=False))

    def frame(i):
        s = swing[i]
        pr, po = xyz + amp * s * r3, xyz + amp * s * o3
        line_r.set_data(pr[:, 0], pr[:, 1]), line_r.set_3d_properties(pr[:, 2])
        line_o.set_data(po[:, 0], po[:, 1]), line_o.set_3d_properties(po[:, 2])
        ss = swing[:i + 1]
        tr, to = np.outer(ss, cr), np.outer(ss, co)
        trail_r.set_data(tr[:, 0], tr[:, 1]), trail_r.set_3d_properties(tr[:, 2])
        trail_o.set_data(to[:, 0], to[:, 1]), trail_o.set_3d_properties(to[:, 2])
        dot_r.set_data([s * cr[0]], [s * cr[1]]), dot_r.set_3d_properties([s * cr[2]])
        dot_o.set_data([s * co[0]], [s * co[1]]), dot_o.set_3d_properties([s * co[2]])
        sway = 14.0 * math.sin(2 * math.pi * i / FRAMES)   # a gentle sway, so the eye reads
        axl.view_init(elev=16, azim=-62 + sway)            # depth without chasing the camera
        axr.view_init(elev=20, azim=-58 + sway)
        return line_r, line_o, trail_r, trail_o, dot_r, dot_o

    anim = animation.FuncAnimation(fig, frame, frames=FRAMES, interval=70, blit=False)
    gif = os.path.join(OUT, f"anim_{pick}.gif")
    anim.save(gif, writer=animation.PillowWriter(fps=14), dpi=78)
    print(f"wrote {gif}  ({os.path.getsize(gif) / 1e6:.1f} MB)")
    try:
        mp4 = os.path.join(OUT, f"anim_{pick}.mp4")
        anim.save(mp4, writer=animation.FFMpegWriter(fps=14, bitrate=2400), dpi=110)
        print(f"wrote {mp4}  ({os.path.getsize(mp4) / 1e6:.1f} MB)")
    except Exception as exc:                                   # ffmpeg is optional
        print(f"no mp4 ({type(exc).__name__}: {exc}); the gif is there")
    plt.close(fig)


if __name__ == "__main__":
    main()

"""Export, as plain CSV, everything that figure 5 and the two animations draw.

The R figure scripts (exp34/figures_r/tex/) cannot read SeaMoon's .pt files or run the trained
model, so this script does both once and writes small tables. It computes exactly what
make_space_figure.py and make_motion_animation.py computed, with the same functions (enm.py,
modes_model.py) and the same rules, and it draws nothing.

  space_table.csv            one row per bundled protein: the errors of the best 20-mode mix, of
                             the best single soft mode and of one random direction against the
                             first true motion, each also as an angle (error = 1 - cos^2 angle)
  space_<protein>.csv        the protein that the rule picks (the one whose motion the 20 softest
                             modes capture best): per residue x, y, z, coverage and the true
                             motion 1 (gx, gy, gz), rigid part removed
  motion_table.csv           one row per bundled protein: the model's best error over its 3
                             predictions x the 3 true motions, and which pair it is
  motion_<protein>.csv       per residue x, y, z, coverage and three displacement fields of the
                             same size: real_*, ours_*, phys_* (rigid part removed, sign aligned
                             to the real one)
  motion_<protein>_point.csv the same three moves as three points in the 3-dimensional space
                             they span (an orthonormal basis in the coverage-weighted metric)
  motion_picks.csv           one row per exported protein: errors of ours and of physics on the
                             matched real move, the display amplitude, and the share of each move
                             that the 3 axes show

Usage: python -I export_motion_data.py <weights .pt> <seamoon code> <data dir> <out dir>
                                       [extra protein ...] [--cutoff 10]
CPU only, about a minute. Needs numpy and torch.
"""
import csv
import math
import os
import sys
import zlib

import numpy as np
import torch

args = [a for a in sys.argv[1:] if not a.startswith("--")]
WEIGHTS, CODE, DATA, OUT = (os.path.abspath(a) for a in args[:4])
EXTRA = args[4:]
CUT = 10.0
if "--cutoff" in sys.argv:
    CUT = float(sys.argv[sys.argv.index("--cutoff") + 1])
    EXTRA = [a for a in EXTRA if a != sys.argv[sys.argv.index("--cutoff") + 1]]
sys.path.insert(0, CODE)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import enm  # noqa: E402
import modes_model as mm  # noqa: E402

K = 20
LINE = 0.6


def angle_of(nsse):
    return math.degrees(math.acos(math.sqrt(max(0.0, min(1.0, 1.0 - nsse)))))


def load(name):
    d = torch.load(f"{DATA}/{name}_ProstT5_data.pt", map_location="cpu", weights_only=False)
    cov = np.asarray(d["data"][0][2], dtype=np.float64)
    xyz = torch.as_tensor(d["ref"]).double().numpy().reshape(-1, 3)
    g = torch.as_tensor(d["eigvects"]).double().numpy()[:, :3]        # (3n, 3) the real moves
    emb = torch.as_tensor(d["emb"]).float()                           # (n + 2, 1024)
    assert len(cov) == len(xyz) and g.shape[0] == 3 * len(xyz), name
    return xyz, g, cov, emb


def write(name, header, rows):
    with open(os.path.join(OUT, name), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    print(f"wrote {name} ({len(rows)} rows)")


# ------------------------------------------------------------------ figure 5 (make_space_figure.py)
def measure(name):
    xyz, g3, cov, _emb = load(name)
    g = g3[:, 0].copy()                                    # ground-truth motion 1 of 3
    n = len(xyz)
    w = np.repeat(cov, 3)
    sw = np.sqrt(w)
    q = enm.rigid_basis(xyz)
    g = g - q @ (q.T @ g)
    _vals, v, _zero = enm.soft_modes(xyz, CUT, K)
    c, *_ = np.linalg.lstsq(sw[:, None] * v, sw * g, rcond=None)
    mix = v @ c
    e_mix = enm.nsse(mix.reshape(n, 3), g.reshape(n, 3), cov)
    singles = [enm.nsse(v[:, k].reshape(n, 3), g.reshape(n, 3), cov) for k in range(K)]
    e_single, k_single = min((e, k) for k, e in enumerate(singles))
    rng = np.random.default_rng(zlib.crc32(name.encode()))
    r = rng.standard_normal(3 * n)
    r -= q @ (q.T @ r)
    e_rand = enm.nsse(r.reshape(n, 3), g.reshape(n, 3), cov)
    return dict(name=name, xyz=xyz, g=g, cov=cov, n=n, e_mix=e_mix, e_single=e_single,
                k_single=k_single, e_rand=e_rand)


# ------------------------------------------------------------ animations (make_motion_animation.py)
def predict(model, xyz, emb):
    n = len(xyz)
    _vals, v, _z = enm.soft_modes(xyz, CUT, K)
    vals = torch.as_tensor(_vals).float()[None]
    modes = torch.as_tensor(v).float().reshape(n, 3, K)[None]
    ref = torch.as_tensor(xyz).float()[None]
    with torch.no_grad():
        x, _c = model(emb[None], torch.tensor([n]), ref, modes, vals)
    return x[0].double().numpy().reshape(3, 3 * n)


def physics(xyz, truth_t, cov, n):
    _vals, v, _z = enm.soft_modes(xyz, CUT, 3)
    e, k = min((enm.nsse(v[:, k].reshape(n, 3), truth_t.reshape(n, 3), cov), k) for k in range(3))
    return v[:, k].copy(), e, k


def physics_best_of_9(xyz, g, cov, n):
    """The project's own rule for the physics baseline: best of 3 softest modes x 3 true moves."""
    _vals, v, _z = enm.soft_modes(xyz, CUT, 3)
    return min(enm.nsse(v[:, k].reshape(n, 3), g[:, t].reshape(n, 3), cov)
               for k in range(3) for t in range(g.shape[1]))


def match(pred, truth, cov):
    n = len(cov)
    best = None
    for j in range(pred.shape[0]):
        for t in range(truth.shape[1]):
            e = enm.nsse(pred[j].reshape(n, 3), truth[:, t].reshape(n, 3), cov)
            if best is None or e < best[0]:
                best = (e, j, t)
    return best


def main():
    os.makedirs(OUT, exist_ok=True)
    names = sorted(f[:-len("_ProstT5_data.pt")] for f in os.listdir(DATA)
                   if f.endswith("_ProstT5_data.pt"))
    print(f"{len(names)} proteins in {DATA}; cutoff {CUT} A")

    # ---- figure 5
    table = {nm: measure(nm) for nm in names}
    pick5 = min(names, key=lambda nm: (table[nm]["e_mix"], -table[nm]["n"]))
    print(f"figure 5 rule: the protein whose motion the {K} softest modes capture best -> {pick5}")
    write("space_table.csv",
          ["protein", "n", "nsse_mix20", "angle_mix20", "nsse_best_single", "best_single_mode",
           "angle_best_single", "nsse_random", "angle_random", "picked"],
          [[nm, m["n"], f"{m['e_mix']:.6f}", f"{angle_of(m['e_mix']):.3f}",
            f"{m['e_single']:.6f}", m["k_single"] + 1, f"{angle_of(m['e_single']):.3f}",
            f"{m['e_rand']:.6f}", f"{angle_of(m['e_rand']):.3f}", int(nm == pick5)]
           for nm, m in table.items()])
    m = table[pick5]
    g3 = m["g"].reshape(m["n"], 3)
    write(f"space_{pick5}.csv", ["residue", "x", "y", "z", "coverage", "gx", "gy", "gz"],
          [[i + 1] + [f"{v:.5f}" for v in m["xyz"][i]] + [f"{m['cov'][i]:.5f}"]
           + [f"{v:.7f}" for v in g3[i]] for i in range(m["n"])])

    # ---- animations
    model = mm.ModeMixer(gate=True, project=True)
    model.load_state_dict(torch.load(WEIGHTS, map_location="cpu", weights_only=True))
    model.eval()
    tab = {}
    for nm in names:
        xyz, g, cov, emb = load(nm)
        pred = predict(model, xyz, emb)
        e, j, t = match(pred, g, cov)
        tab[nm] = dict(xyz=xyz, g=g, cov=cov, pred=pred, e=e, j=j, t=t, n=len(xyz),
                       e_phys9=physics_best_of_9(xyz, g, cov, len(xyz)))
    best = min(names, key=lambda nm: tab[nm]["e"])
    print(f"animation rule: the protein the model predicts best -> {best}")
    write("motion_table.csv",
          ["protein", "n", "ours_best_nsse", "ours_prediction", "real_move", "success",
           "physics_best_of_9_nsse", "picked_by_rule"],
          [[nm, m["n"], f"{m['e']:.6f}", m["j"] + 1, m["t"] + 1, int(m["e"] < LINE),
            f"{m['e_phys9']:.6f}", int(nm == best)] for nm, m in tab.items()])

    picks, rows = [best] + [p for p in EXTRA if p != best], []
    for pick in picks:
        m = tab[pick]
        n, cov, xyz = m["n"], m["cov"], m["xyz"]
        w = np.repeat(cov, 3)
        real = m["g"][:, m["t"]].copy()
        ours = m["pred"][m["j"]].copy()
        q = enm.rigid_basis(xyz)
        real -= q @ (q.T @ real)
        ours -= q @ (q.T @ ours)
        if (w * ours) @ real < 0:
            ours = -ours
        ours *= math.sqrt(((w * real) @ real) / max(((w * ours) @ ours), 1e-30))
        phys, e_phys, k_phys = physics(xyz, m["g"][:, m["t"]], cov, n)
        phys -= q @ (q.T @ phys)
        if (w * phys) @ real < 0:
            phys = -phys
        phys *= math.sqrt(((w * real) @ real) / max(((w * phys) @ phys), 1e-30))
        r3, o3, p3 = real.reshape(n, 3), ours.reshape(n, 3), phys.reshape(n, 3)
        extent = float(np.linalg.norm(xyz.max(0) - xyz.min(0)))
        amp = 0.15 * extent / float(np.abs(r3).max())
        sw = np.sqrt(w)
        b, _ = np.linalg.qr(np.stack([sw * real, sw * ours, sw * phys], 1))
        coord = lambda vec: b.T @ (sw * vec)                                   # noqa: E731
        shown = lambda vec: 100.0 * float((coord(vec) ** 2).sum() / ((sw * vec) @ (sw * vec)))  # noqa: E731
        write(f"motion_{pick}.csv",
              ["residue", "x", "y", "z", "coverage", "real_x", "real_y", "real_z",
               "ours_x", "ours_y", "ours_z", "phys_x", "phys_y", "phys_z"],
              [[i + 1] + [f"{v:.5f}" for v in xyz[i]] + [f"{cov[i]:.5f}"]
               + [f"{v:.7f}" for v in list(r3[i]) + list(o3[i]) + list(p3[i])] for i in range(n)])
        write(f"motion_{pick}_point.csv", ["move", "axis1", "axis2", "axis3"],
              [[lab] + [f"{v:.7f}" for v in coord(vec)]
               for lab, vec in (("real", real), ("ours", ours), ("phys", phys))])
        rows.append([pick, n, f"{m['e']:.6f}", m["j"] + 1, m["t"] + 1, f"{e_phys:.6f}", k_phys + 1,
                     f"{amp:.6f}", f"{extent:.3f}", f"{amp * float(np.abs(r3).max()):.3f}",
                     f"{shown(real):.2f}", f"{shown(ours):.2f}", f"{shown(phys):.2f}"])
        print(f"{pick}: n {n}, ours {m['e']:.3f} (prediction {m['j'] + 1} on real move "
              f"{m['t'] + 1}), physics on the same real move {e_phys:.3f} (mode {k_phys + 1})")
    write("motion_picks.csv",
          ["protein", "n", "ours_nsse", "ours_prediction", "real_move", "physics_nsse_same_move",
           "physics_mode", "display_amplitude", "box_diagonal_A", "largest_swing_A",
           "shown_real_pct", "shown_ours_pct", "shown_phys_pct"], rows)


if __name__ == "__main__":
    main()

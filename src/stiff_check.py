"""Step 0.2 of exp34/PLAN.md, part 2 (CPU): are the released model's predictions stiffer than
the true motions, and what does projecting them onto the 20 softest modes do?

Per protein: the best-matching pair (prediction i, true motion j) by the repository's errors;
the stiffness of that prediction (already rotated onto the truth by `evaluate`) and of that
true motion; the share of each inside the span of the 20 softest modes; the lowest error over
the 9 pairs after projecting the rotated prediction onto that span; and the mean stiffness of
the 3 predictions in the frame the training loss fits (stiff_pred.py).

Gate, fixed in the plan before this run: r = median over proteins of
stiffness(prediction) / stiffness(true motion) for the best pair. r > 1.2: the penalty block
runs in full; r <= 1.2: only the middle strength, 3 seeds, full list.
Middle strength: lambda_mid = 0.1 * mean(loss) / mean(stiffness of the 3 predictions).

Usage: python -I stiff_check.py <data dir> <id list> <evaluate's model dir> <joint.pt>
                                <cutoff> <procs> <out csv> <out json>
"""
import csv
import json
import os
import sys
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import torch  # noqa: E402

import enm  # noqa: E402

DATA, LST, EVAL, JOINT = sys.argv[1:5]
CUT, PROCS, OUT_CSV, OUT_JSON = float(sys.argv[5]), int(sys.argv[6]), sys.argv[7], sys.argv[8]
K_SOFT, LINE, GATE = 20, 0.6, 1.2
_joint = None


def one(name):
    global _joint
    if _joint is None:
        _joint = torch.load(JOINT, map_location="cpu", weights_only=False)
    d = torch.load(f"{DATA}/{name}_ProstT5_data.pt", map_location="cpu", weights_only=False)
    cov = np.asarray(d["data"][0][2], dtype=np.float64)
    xyz = torch.as_tensor(d["ref"]).double().numpy().reshape(-1, 3)
    n = len(xyz)
    valid = cov > 0
    n_cov = int(valid.sum())
    g = torch.as_tensor(d["eigvects"]).double().numpy()[:, :3].T.reshape(3, n, 3)
    with open(f"{EVAL}/{name}_losses.csv", newline="") as f:
        err = np.array([[float(v) for v in r[1:]] for r in list(csv.reader(f))[1:]])   # [pred i, truth j]
    assert err.shape == (3, 3), (name, err.shape)
    vals, v, zero = enm.soft_modes(xyz, CUT, K_SOFT)
    q = enm.rigid_basis(xyz)

    def share(x):
        x = x.reshape(-1) - q @ (q.T @ x.reshape(-1))
        return float(((v.T @ x) ** 2).sum() / (x @ x))

    proj = np.zeros((3, 3))
    dev = 0.0
    pred = {}
    for i in range(3):
        for j in range(3):
            p = np.loadtxt(f"{EVAL}/{name}_pred_{i}_aligned_on_gt_{j}.txt").reshape(n, 3)
            pred[i, j] = p
            dev = max(dev, abs(enm.nsse(p, g[j], cov) - err[i, j]))
            proj[i, j] = enm.nsse((v @ (v.T @ p.reshape(-1))).reshape(n, 3), g[j], cov)
    bi, bj = np.unravel_index(np.argmin(err), err.shape)
    s_pred = enm.stiffness(pred[bi, bj], xyz, CUT, valid)[0]
    s_gt, n_spr = enm.stiffness(g[bj], xyz, CUT, valid)
    jt = _joint[name]
    xj = jt["x_joint"].astype(np.float64)
    assert xj.shape == (3, n, 3), (name, xj.shape)
    s_joint = [enm.stiffness(xj[k], xyz, CUT, valid)[0] for k in range(3)]
    s_gt_all = [enm.stiffness(g[k], xyz, CUT, valid)[0] for k in range(3)]
    # the loss rebuilt from x_joint in the reference frame must equal the repository's loss
    w = np.repeat(cov, 3)
    loss = 0.0
    for k in range(3):
        gk = g[jt["perm"][k]].reshape(-1) * np.sqrt(n_cov)
        xk = xj[k].reshape(-1)
        loss += ((w * gk) @ gk - ((w * gk) @ xk) ** 2 / ((w * xk) @ xk)) / n_cov
    return {"protein": name, "n_res": n, "n_covered": n_cov, "springs": n_spr, "zero_modes": zero,
            "best_pred": int(bi), "best_truth": int(bj), "nsse_best": float(err.min()),
            "nsse_proj_min": float(proj.min()), "nsse_proj_best_pair": float(proj[bi, bj]),
            "stiff_pred": s_pred, "stiff_truth": s_gt, "ratio": s_pred / s_gt,
            "stiff_joint_mean": float(np.mean(s_joint)), "stiff_truth_mean": float(np.mean(s_gt_all)),
            "share_pred_soft20": share(pred[bi, bj]), "share_truth_soft20": share(g[bj]),
            "loss_modes": jt["loss_modes"], "loss_rebuilt": float(loss), "nsse_file_dev": dev}


def med(x):
    return float(np.median(x))


def main():
    names = [x.strip() for x in open(LST) if x.strip()]
    with Pool(PROCS) as pool:
        rows = pool.map(one, names, chunksize=4)
    with open(OUT_CSV, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        for r in rows:
            wr.writerow({k: (f"{v:.6f}" if isinstance(v, float) else v) for k, v in r.items()})
    a = {k: np.array([r[k] for r in rows]) for k in rows[0] if k != "protein"}
    ok = a["nsse_best"] < LINE
    r = med(a["ratio"])
    mean_loss, mean_stiff = float(a["loss_modes"].mean()), float(a["stiff_joint_mean"].mean())
    lam_mid = 0.1 * mean_loss / mean_stiff
    s = {
        "n": len(rows), "cutoff": CUT, "successes_released": int(ok.sum()),
        "successes_after_projection": int((a["nsse_proj_min"] < LINE).sum()),
        "median_stiff_pred": med(a["stiff_pred"]), "median_stiff_truth": med(a["stiff_truth"]),
        "gate_ratio_median": r, "gate_threshold": GATE,
        "gate_verdict": "full penalty block" if r > GATE else "middle strength only, as a control",
        "ratio_median_successes": med(a["ratio"][ok]), "ratio_median_failures": med(a["ratio"][~ok]),
        "share_of_proteins_with_ratio_above_1": float((a["ratio"] > 1).mean()),
        "median_stiff_pred_successes": med(a["stiff_pred"][ok]), "median_stiff_pred_failures": med(a["stiff_pred"][~ok]),
        "median_stiff_truth_successes": med(a["stiff_truth"][ok]), "median_stiff_truth_failures": med(a["stiff_truth"][~ok]),
        "median_stiff_joint_mean": med(a["stiff_joint_mean"]), "median_stiff_truth_mean": med(a["stiff_truth_mean"]),
        "median_share_pred_soft20": med(a["share_pred_soft20"]), "median_share_truth_soft20": med(a["share_truth_soft20"]),
        "mean_loss_modes": mean_loss, "mean_stiff_joint": mean_stiff, "lambda_mid": lam_mid,
        "lambda_grid": [0.3 * lam_mid, lam_mid, 3 * lam_mid],
        "check_max_loss_rebuild_rel_dev": float((np.abs(a["loss_rebuilt"] - a["loss_modes"]) / a["loss_modes"]).max()),
        "check_max_nsse_file_dev": float(a["nsse_file_dev"].max()),
        "proteins_with_uncovered_residues": int((a["n_covered"] < a["n_res"]).sum()),
        "proteins_with_zero_modes": int((a["zero_modes"] > 0).sum()),
    }
    with open(OUT_JSON, "w") as f:
        json.dump(s, f, indent=1)
    for k, val in s.items():
        print(f"{k:42s} {val}")
    print("STIFF CHECK DONE")


if __name__ == "__main__":
    main()

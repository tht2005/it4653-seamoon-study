"""Experiment 3 of exp34/PLAN.md: SeaMoon's loss with an elastic-energy penalty.

    total = SeaMoon loss + coeff_elastic * mean over proteins of
                           mean over the predicted motions of stiffness(x_k)

The stiffness (exp34/scripts/enm.py) is taken on the sample's own reference structure,
rotated into the prediction's frame by the rotation the SeaMoon loss fits. The upstream class
is not edited: this subclass calls it, then fits the same rotation again (deterministic) for
the penalty. With coeff_elastic = 0 and monitor off, the returned loss is the upstream loss
and no extra operation runs.

monitor: also compute the stiffness when the loss is called outside training (validation),
without gradient, so a baseline run records how stiff its predictions are.
"""
import os
import sys

import torch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from enm import stiffness_torch  # noqa: E402
from seamoon.model.loss import CustomLoss, to_d3  # noqa: E402


class ElasticLoss(CustomLoss):
    def __init__(self, *args, coeff_elastic=0.0, cutoff=10.0, monitor=False, **kwargs):
        super().__init__(*args, **kwargs)
        self.coeff_elastic = float(coeff_elastic)
        self.cutoff = float(cutoff)
        self.monitor = bool(monitor)
        self.history = []          # one record per phase: (phase, proteins, mean stiffness, mean SeaMoon loss)
        self._acc = None

    def stiffness_of(self, modes, modes_truth, ref_conf, coverage):
        """(B, K) stiffness of the predicted motions; the gradient flows to `modes`."""
        n_cov = torch.count_nonzero(coverage, dim=1)
        valid = coverage != 0
        mask = valid[:, None, :, None]
        m = modes.float().masked_fill(~mask, 0)
        m = m - m.sum(2, keepdim=True) / n_cov[:, None, None, None]
        m = m.masked_fill(~mask, 0)
        b, k, t = modes_truth.shape
        with torch.no_grad():
            gt = modes_truth.reshape(b, k, t // 3, 3).float()
            rot = self.find_best_rotation(gt, m.detach(), coverage[:, None, :, None].float())[0]
            ref_rot = torch.einsum("bij,bkj->bki", rot, to_d3(ref_conf).float())
        return stiffness_torch(m, ref_rot, valid, self.cutoff)

    def _record(self, phase, stiff, loss_modes):
        if self._acc is None or self._acc[0] != phase:
            self.flush()
            self._acc = [phase, 0, 0.0, 0.0]
        self._acc[1] += len(stiff)
        self._acc[2] += float(stiff.sum())
        self._acc[3] += float(loss_modes.sum())

    def flush(self):
        if self._acc is not None and self._acc[1] > 0:
            p, n, s, l = self._acc
            self.history.append({"phase": p, "proteins": n, "mean_stiffness": s / n, "mean_loss_modes": l / n})
        self._acc = None

    def __call__(self, modes, modes_truth, eigvals, ref_conf, coverage, seq_lengths,
                 coeff_modes, coeff_torque, return_modes=False, is_training=True):
        d = super().__call__(modes, modes_truth, eigvals, ref_conf, coverage, seq_lengths,
                             coeff_modes, coeff_torque, return_modes=return_modes, is_training=is_training)
        penalise = self.coeff_elastic != 0.0
        if not penalise and not (self.monitor and not is_training):
            return d
        if penalise:
            st = self.stiffness_of(modes, modes_truth, ref_conf, coverage).mean(1)
            d["total_loss"] = d["total_loss"] + self.coeff_elastic * st.mean()
        else:
            with torch.no_grad():
                st = self.stiffness_of(modes, modes_truth, ref_conf, coverage).mean(1)
        d["individual_loss_elastic"] = st.detach()
        d["loss_elastic"] = st.detach().mean()
        self._record("train" if is_training else "validation", st.detach(), d["individual_loss_modes"].detach())
        return d

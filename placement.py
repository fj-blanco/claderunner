"""Experimental placement. All arrays indexed by the same unique-site, preorder map."""

import math
from dataclasses import dataclass

import numpy as np

GT = math.log(99)
MAJORITY = 0.5 + 1e-12


def polarize(llr):
    """One polarity mixture per position, after combining independent fragments."""
    x = np.exp(-np.abs(llr))
    return np.sign(llr) * np.log((0.999 + 0.001 * x) / (0.001 + 0.999 * x))


@dataclass(frozen=True)
class Placement:
    tip: str | None
    stable: str | None


class Tree:
    def __init__(self, names, parents, sites):
        self.names = names
        self.index = {k: i for i, k in enumerate(names)}
        self.sites = np.asarray(sites)
        n = len(names)
        parents = self.parents = np.asarray(parents)
        depth = np.zeros(n, dtype=int)
        self.end = np.arange(1, n + 1)
        for i in range(1, n):
            if not 0 <= parents[i] < i:
                raise ValueError("Invalid parent")
            depth[i] = depth[parents[i]] + 1
        for i in reversed(range(1, n)):
            p = parents[i]
            self.end[p] = max(self.end[p], self.end[i])
        self.levels = []
        for d in range(1, depth.max() + 1):
            ids = np.flatnonzero(depth == d)
            if np.any(self.end[ids[:-1]] > ids[1:]):
                raise ValueError("Expected preorder")
            self.levels.append((ids, parents[ids]))

    def place(self, llr):
        from engine import placement

        if llr.shape != self.sites.shape or not np.isfinite(llr).all():
            raise ValueError("Invalid site log likelihoods")
        used = np.flatnonzero(llr)
        tip, stable = placement(self.parents, self.sites[used], polarize(llr[used]))
        return Placement(self.names[tip] if tip else None, self.names[stable] if stable else None)

    def calibration_anchor(self, llr):
        """Keep the original uniform-endpoint anchor for noise estimation."""
        if llr.shape != self.sites.shape or not np.isfinite(llr).all():
            raise ValueError("Invalid site log likelihoods")
        used = np.flatnonzero(llr)
        x = polarize(llr[used])
        nodes = self.sites[used]
        local = np.bincount(nodes, weights=x, minlength=len(self.names)).astype(float)
        score = local.copy()
        for ids, parents in self.levels:
            score[ids] += score[parents]
        prefix = np.r_[0.0, np.cumsum(np.exp(score - score.max()))]
        mass = (prefix[self.end] - prefix[:-1]) / prefix[-1]
        ok = np.flatnonzero((local > 1e-10) & (mass > MAJORITY))
        if not len(ok):
            return Placement(None, None)
        tip = self.names[ok[-1]]
        # Dropping site j multiplies the mass of its subtree by exp(-x_j).
        # Test the worst loss of direct evidence and every renormalized mass.
        change = np.expm1(-x)
        for i in ok[::-1]:
            if local[i] - x[nodes == i].max() <= 1e-10:
                continue
            if (
                mass[i] < 0.9991
            ):  # above this the bounded odds change cannot flip majority
                inside = (i <= nodes) & (nodes < self.end[i])
                above = (nodes < i) & (self.end[nodes] > i)
                joint = np.where(inside, mass[nodes], np.where(above, mass[i], 0.0))
                if np.any(
                    mass[i] + change * joint <= MAJORITY * (1 + change * mass[nodes])
                ):
                    continue
            return Placement(tip, self.names[i])
        return Placement(tip, None)

    def verify(self, name, reserve):
        """Evidence for the predicted incoming edge versus its parent, never re-place."""
        if name not in self.index or self.index[name] == 0:
            return {"status": "uncalled"}
        x = polarize(reserve[self.sites == self.index[name]])
        total = float(x.sum())
        status = (
            "unobserved"
            if not x.any()
            else "support"
            if total >= GT
            else "conflict"
            if total <= -GT
            else "uncertain"
        )
        return {
            "status": status,
            "log_lr": total,
            "positive": int((x > 0).sum()),
            "negative": int((x < 0).sum()),
        }

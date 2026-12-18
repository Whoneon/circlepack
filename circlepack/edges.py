"""Edge defects of hexagonal strips, the building blocks of free-aspect rectangle packings.

A hexagonal strip of ``s`` rows (unit circles, height ``2 + (s-1) sqrt(3)`` or a
bit more with square interfaces) is rigid in its interior, so what happens at its
left end does not depend on its length nor on the right end. Removing ``k``
circles near an end and re-packing the end region lets the side wall move in by a
*saving* ``p(profile, k) >= 0``. Once the best saving of every profile is known,
the best strip with ``n`` circles follows by arithmetic, for every ``n`` at once
(:func:`assemble`).

A profile is a tuple of 0/1: the indentation of each row at that end.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_array
from scipy.spatial import cKDTree

from .freerect import _OPT, local_relax_unit
from .neighbors import pairs_within

__all__ = ["row_heights", "edge_sites", "polish_edge", "EdgeProblem", "canonical", "strip_count", "assemble"]

_H = math.sqrt(3.0)


def row_heights(profile) -> np.ndarray:
    y = [0.0]
    for a, b in zip(profile, profile[1:]):
        y.append(y[-1] + (_H if a != b else 2.0))
    return np.array(y)


def edge_sites(profile, depth: int) -> np.ndarray:
    """``depth`` lattice sites per row, starting at the wall (x = indentation)."""
    y = row_heights(profile)
    return np.array([(2.0 * k + p, y[i]) for i, p in enumerate(profile) for k in range(depth)])


def polish_edge(X: np.ndarray, F: np.ndarray, height: float, *, xmax: float = np.inf, max_iter: int = 150,
                floor: float | None = None) -> tuple[np.ndarray, float, float]:
    """Push the wall right: maximise ``p`` with ``x_i >= p``, ``0 <= y_i <= height``, unit circles.

    ``F`` are frozen circles. Overlaps of the start are removed by an elastic
    term. Returns ``(X, p, residual overlap)``.
    """
    n = len(X)
    X = X.copy()
    X[:, 1] = np.clip(X[:, 1], 0.0, height)
    p = float(X[:, 0].min())
    delta = 0.2

    def overlap(Y):
        d = cKDTree(np.vstack([Y, F])).query(Y, k=2)[0][:, 1]
        return max(0.0, 2.0 - float(d.min()))

    ov = overlap(X)
    pen = 20.0
    merit = p - pen * ov
    hist = [merit]
    for _ in range(max_iter):
        Z = np.vstack([X, F])
        I, J = pairs_within(Z, 2.0 + 2.0 * math.sqrt(2.0) * delta * 1.0001)
        sw = I >= n
        keep = ~(sw & (J >= n))
        I, J = I[keep], J[keep]
        D = Z[I] - Z[J]
        d = np.maximum(np.sqrt((D * D).sum(1)), 1e-9)
        U = D / d[:, None]
        m = len(I)
        ro = np.arange(m)
        mi, mj = I < n, J < n
        rows = [ro[mi], ro[mi], ro[mj], ro[mj], ro]
        cols = [2 * I[mi], 2 * I[mi] + 1, 2 * J[mj], 2 * J[mj] + 1, np.full(m, 2 * n + 1)]
        vals = [-U[mi, 0], -U[mi, 1], U[mj, 0], U[mj, 1], -np.ones(m)]
        wall = np.flatnonzero(X[:, 0] < p + 4 * delta)
        k = len(wall)
        rw = m + np.arange(k)
        rows += [rw, rw]
        cols += [2 * wall, np.full(k, 2 * n)]
        vals += [-np.ones(k), np.ones(k)]
        A = csr_array((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(m + k, 2 * n + 2))
        b = np.concatenate([d - 2.0, X[wall, 0] - p]) / delta
        lo = np.full(2 * n + 2, -1.0)
        hi = np.ones(2 * n + 2)
        lo[1:2 * n:2] = np.maximum(-1.0, -X[:, 1] / delta)
        hi[1:2 * n:2] = np.minimum(1.0, (height - X[:, 1]) / delta)
        hi[0:2 * n:2] = np.maximum(-1.0, np.minimum(1.0, (xmax - X[:, 0]) / delta))
        lo[2 * n], hi[2 * n] = -3.0, 3.0
        lo[-1], hi[-1] = 0.0, np.inf
        c = np.zeros(2 * n + 2)
        c[2 * n], c[-1] = -1.0, pen
        res = linprog(c, A_ub=A, b_ub=b, bounds=np.column_stack([lo, hi]), method="highs", options=_OPT)
        if res.status != 0:
            delta *= 0.25
            if delta < 1e-12:
                break
            continue
        Y = X + delta * res.x[:2 * n].reshape(n, 2)
        py, oy = float(Y[:, 0].min()), overlap(Y)
        new = py - pen * oy
        gain = new - merit
        if gain > 0:
            X, p, ov, merit = Y, py, oy, new
        delta = min(2 * delta, 0.5) if gain > 0.3 * delta else 0.25 * delta
        hist.append(merit)
        if floor is not None and len(hist) > 10 and merit < floor and merit + 4 * (merit - hist[-8]) < floor:
            break
        if delta < 1e-12 or (gain < 1e-13 and delta < 1e-8):
            break
    return X, p, ov


class EdgeProblem:
    """Search for the best saving of one ``(profile, k)``."""

    def __init__(self, profile, k: int, depth: int = 8):
        self.profile, self.k, self.depth = tuple(profile), k, depth
        self.y = row_heights(profile)
        self.height = float(self.y[-1])
        S = edge_sites(profile, depth)
        self.sites = S
        far = edge_sites(profile, depth + 2)
        self.xmax = float(S[:, 0].max())             # movable circles stay left of the frozen ones
        self.frozen = far[far[:, 0] > S[:, 0].reshape(len(profile), depth).max(1).repeat(depth + 2) + 0.5]

    def start(self, rng: np.random.Generator) -> np.ndarray:
        """Remove ``k`` sites of the first columns and re-pack a random part of the end."""
        X = self.sites.copy()
        near = np.flatnonzero(X[:, 0] < rng.choice([1.5, 2.5, 4.5, 8.5]))
        if len(near) <= self.k:
            near = np.arange(len(X))
        X = np.delete(X, rng.choice(near, self.k, replace=False), axis=0)
        mode = rng.random()
        mov = np.flatnonzero(X[:, 0] < rng.uniform(0.5, 2 * self.depth - 3))
        if mode < 0.45 and len(mov) > 1:             # even zig-zag in the first column(s)
            first = np.flatnonzero(X[:, 0] < rng.choice([0.5, 1.5, 2.5]))
            if len(first) > 1:
                o = first[np.argsort(X[first, 1])]
                X[o, 1] = np.linspace(0, self.height, len(o))
            X[mov] += rng.normal(scale=rng.uniform(0.05, 0.4), size=(len(mov), 2))
        elif len(mov):
            X[mov] += rng.normal(scale=rng.uniform(0.1, 1.0), size=(len(mov), 2))
        return self.settle(X, mov if len(mov) else np.arange(len(X)))

    def settle(self, X, mov):
        Z = np.vstack([X, self.frozen])
        Z[:, 0] = np.maximum(Z[:, 0], 0.0)
        Z, _ = local_relax_unit(Z, mov, (self.xmax, self.height))
        return Z[:len(X)]

    def hop(self, X, rng):
        X = X.copy()
        n = len(X)
        hi = 2 * self.depth - 4.0
        if rng.random() < 0.5:                       # fill the largest hole with another circle
            P = np.column_stack([rng.uniform(X[:, 0].min(), hi, 60 * n // 2), rng.random(60 * n // 2) * self.height])
            d, _ = cKDTree(np.vstack([X, self.frozen])).query(P)
            c = P[np.argsort(-d)[int(rng.integers(10))]]
            i = int(rng.integers(n))
            old = X[i].copy()
            X[i] = c
            R = rng.uniform(2.5, 6.0)
            mov = np.flatnonzero((((X - c) ** 2).sum(1) < R * R) | (((X - old) ** 2).sum(1) < R * R))
        else:
            c = np.array([rng.uniform(0, hi), rng.random() * self.height])
            R = rng.uniform(2.5, 8.0)
            mov = np.flatnonzero(((X - c) ** 2).sum(1) < R * R)
            if len(mov) == 0:
                return X
            X[mov] += rng.normal(scale=rng.uniform(0.15, 0.9), size=(len(mov), 2))
        return self.settle(X, mov)

    def solve(self, X, floor=None):
        X, p, ov = polish_edge(X, self.frozen, self.height, xmax=self.xmax, floor=floor)
        return (X, p) if ov < 1e-9 and X[:, 0].max() <= self.xmax + 1e-9 else (X, -9.0)


def canonical(profile) -> tuple:
    """A profile and its upside-down mirror have the same savings."""
    p = tuple(profile)
    return min(p, p[::-1])


def strip_count(profile, span: int) -> tuple[int, tuple]:
    """Circles of the perfect strip whose centres span ``span``, and the profile of its right end."""
    right = tuple((span - f) % 2 for f in profile)
    return sum((span - f - g) // 2 + 1 for f, g in zip(profile, right)), right


def assemble(profile, span: int, left: np.ndarray | None, right: np.ndarray | None, depth: int) -> np.ndarray:
    """Centres of the strip whose ends are replaced by solved :class:`EdgeProblem` configurations.

    ``left``/``right`` are movable centres of the problems for the profile of
    each end (``None`` = perfect end). Needs ``span >= 4 depth``.
    """
    y = row_heights(profile)
    H = y[-1]
    _, psi = strip_count(profile, span)
    rows = [(f + 2.0 * k, y[i], i, k, (span - f - g) // 2 + 1) for i, (f, g) in enumerate(zip(profile, psi))
            for k in range((span - f - g) // 2 + 1)]
    keep = [(x, yy) for x, yy, i, k, c in rows
            if (left is None or k >= depth) and (right is None or c - 1 - k >= depth)]
    parts = [np.array(keep).reshape(-1, 2)]
    if left is not None:
        parts.append(np.asarray(left))
    if right is not None:
        R = np.asarray(right).copy()
        R[:, 0] = span - R[:, 0]
        parts.append(R)
    X = np.vstack(parts)
    assert abs(X[:, 1].max() - H) < 2.0
    return X - X.min(0)

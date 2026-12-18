"""Equal circles in a rectangle of *free* aspect ratio: maximise the packing density.

The container is whatever rectangle the circles need, so the problem has no
fixed walls. With unit circles (radius 1) and centres spanning ``a x b``, the
rectangle is ``(a + 2) x (b + 2)`` and the density ``n pi / ((a + 2)(b + 2))``.
Centres are therefore the only state; every configuration is feasible after
rescaling its smallest pair distance to 2 (:func:`normalize`).

Best known packings (Packomania ``crc_var``; Lubachevsky & Graham 2003, Specht
2013) are nearly all pieces of a hexagonal lattice, possibly with a few
vacancies, whose neighbourhood can then relax. The search mirrors this:

* :func:`families` enumerates the closed-form hexagonal arrangements that have
  at least ``n`` sites, best ideal density first;
* :func:`polish_free` is a sequential LP over centres *and* side lengths.
  Distances are convex, so each LP step is feasible by construction;
* :func:`run_family` removes the surplus sites, lets the packing relax and then
  walks the vacancies (and melts small regions) by basin hopping.
"""
from __future__ import annotations

import math
import time
from dataclasses import dataclass

import numpy as np
from scipy.optimize import linprog, minimize
from scipy.sparse import csr_array
from scipy.spatial import cKDTree

from .neighbors import pairs_within

__all__ = ["Family", "families", "family_sites", "normalize", "density", "polish_free",
           "local_relax_unit", "run_family", "FreeResult", "to_packomania"]

_H = math.sqrt(3.0)
_OPT = {"presolve": True, "primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10}


# ------------------------------------------------------------------ hexagonal families
@dataclass(frozen=True)
class Family:
    """``rows`` rows of ``w`` circles. ``wide``: every row has ``w`` (box ``2w+1``);
    otherwise ``short`` rows have ``w-1`` and the box is ``2w``, with ``square``
    interfaces where two long rows are stacked directly."""

    density: float      # with the surplus sites removed and nothing relaxed
    wide: bool
    w: int
    rows: int
    short: int
    square: int
    surplus: int        # sites - n


def families(n: int, max_surplus: int = 6) -> list[Family]:
    out = []
    for s in range(1, n + 1):
        if s > 1 and s * s > 4 * (n + max_surplus):
            break  # rows >> width: same packings turned by 90 degrees are covered by the search
        for w in range(max(1, n // s - 1), (n + max_surplus) // s + 2):
            sites = s * w
            if n <= sites <= n + max_surplus:
                area = (2 * w + (s > 1)) * (2 + (s - 1) * _H)
                out.append(Family(n * math.pi / area, True, w, s, 0, 0, sites - n))
            if w < 2:
                continue
            for q in range(1, s // 2 + 1):
                sites = s * w - q
                if n <= sites <= n + max_surplus:
                    sq = max(0, s - 2 * q - 1)
                    area = 2 * w * (2 + (s - 1) * _H + sq * (2 - _H))
                    out.append(Family(n * math.pi / area, False, w, s, q, sq, sites - n))
    return sorted(out, key=lambda f: -f.density)


def family_sites(f: Family, rng: np.random.Generator | None = None) -> np.ndarray:
    """Centres of all sites of a family, unit circles, lower-left corner at 0."""
    pts, y = [], 0.0
    if f.wide:
        for i in range(f.rows):
            pts += [(2.0 * k + (i % 2), y) for k in range(f.w)]
            y += _H
        return np.array(pts)
    long_ = f.rows - f.short
    # long rows with the short ones in distinct gaps between them (or at an end if equal)
    gaps = np.arange(long_ - 1) if long_ > f.short else np.arange(long_)
    pick = set((rng.permutation(gaps) if rng is not None else gaps)[:f.short].tolist())
    for i in range(long_):
        pts += [(2.0 * k, y) for k in range(f.w)]
        if i in pick:
            y += _H
            pts += [(2.0 * k + 1.0, y) for k in range(f.w - 1)]
            y += _H
        else:
            y += 2.0
    return np.array(pts)


# ------------------------------------------------------------------ geometry
def normalize(X: np.ndarray) -> np.ndarray:
    """Translate to the origin and scale so that the smallest pair distance is 2."""
    d, _ = cKDTree(X).query(X, k=2)
    return (X - X.min(0)) * (2.0 / float(d[:, 1].min()))


def density(X: np.ndarray) -> float:
    """Density of normalised centres."""
    a, b = np.ptp(X, axis=0)
    return len(X) * math.pi / ((a + 2.0) * (b + 2.0))


def to_packomania(X: np.ndarray) -> tuple[np.ndarray, float, float]:
    """``(centres, r, height)`` for width 1 (the longer side), centred at the origin."""
    X = normalize(X)
    if np.ptp(X[:, 1]) > np.ptp(X[:, 0]):
        X = X[:, ::-1].copy()
    a, b = np.ptp(X, axis=0)
    W = a + 2.0
    return (X - 0.5 * (X.min(0) + X.max(0))) / W, 1.0 / W, (b + 2.0) / W


# ------------------------------------------------------------------ polish
def polish_free(X: np.ndarray, *, delta0: float = 0.1, delta_max: float = 0.5, max_iter: int = 200,
                rtol: float = 1e-14, target: float | None = None, patience: int = 12) -> tuple[np.ndarray, float]:
    """Locally minimise the rectangle area by sequential LP. Returns ``(X, density)``.

    LP: minimise ``(b+2) da + (a+2) db`` subject to the linearised pair
    distances ``>= 2``, centres inside ``[0, a+da] x [0, b+db]`` and a box trust
    region. ``|x + dx| >= |x| + u.dx``, hence the step never creates overlaps.
    With ``target`` the run stops early once the recent rate of progress cannot
    plausibly reach that density.
    """
    X = normalize(X)
    n = len(X)
    delta = delta0
    dens = density(X)
    hist = [dens]
    for _ in range(max_iter):
        a, b = X.max(0)
        I, J = pairs_within(X, 2.0 + 2.0 * math.sqrt(2.0) * delta * 1.0001)
        D = X[I] - X[J]
        d = np.sqrt((D * D).sum(1))
        U = D / d[:, None]
        m = len(I)
        rx = np.flatnonzero(X[:, 0] > a - 4 * delta)
        ry = np.flatnonzero(X[:, 1] > b - 4 * delta)
        row = np.arange(m)
        rows = [row] * 4
        cols = [2 * I, 2 * I + 1, 2 * J, 2 * J + 1]
        vals = [-U[:, 0], -U[:, 1], U[:, 0], U[:, 1]]
        rhs = [(d - 2.0) / delta]
        for idx, ax, L in ((rx, 0, a), (ry, 1, b)):
            k = len(idx)
            row = m + np.arange(k)
            rows += [row, row]
            cols += [2 * idx + ax, np.full(k, 2 * n + ax)]
            vals += [np.ones(k), -np.ones(k)]
            rhs.append((L - X[idx, ax]) / delta)
            m += k
        A = csr_array((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(m, 2 * n + 2))
        c = np.zeros(2 * n + 2)
        c[-2], c[-1] = (b + 2.0) / (a + b), (a + 2.0) / (a + b)
        lo = np.full(2 * n + 2, -1.0)
        lo[:-2] = np.maximum(-1.0, -X.ravel() / delta)
        hi = np.ones(2 * n + 2)
        lo[-2:] = -3.0
        hi[-2:] = 3.0
        res = linprog(c, A_ub=A, b_ub=np.concatenate(rhs), bounds=np.column_stack([lo, hi]), method="highs",
                      options=_OPT)
        if res.status != 0:
            delta *= 0.25
            if delta < 1e-13:
                break
            continue
        Y = normalize(X + delta * res.x[:-2].reshape(n, 2))
        new = density(Y)
        gain = new / dens - 1.0
        if gain > 0:
            X, dens = Y, new
        if gain > 1e-3 * delta:
            delta = min(2.0 * delta, delta_max)
        else:
            delta *= 0.25
        hist.append(dens)
        if target is not None and len(hist) > patience and dens < target:
            if dens + 6.0 * (dens - hist[-patience]) < target:
                break
        if delta < 1e-13 or (gain <= rtol and delta < 1e-9):
            break
    return X, dens


# ------------------------------------------------------------------ local moves
def local_relax_unit(X: np.ndarray, mov: np.ndarray, box: tuple[float, float], *, size: float = 1.0,
                     maxiter: int = 200) -> tuple[np.ndarray, float]:
    """Push the circles ``mov`` apart (distance ``2 size``) with all others fixed, inside ``box``.

    Returns the new centres and the residual overlap energy.
    """
    X = X.copy()
    k = len(mov)
    mask = np.zeros(len(X), bool)
    mask[mov] = True
    ctr = X[mov].mean(0)
    rad = np.sqrt(((X[mov] - ctr) ** 2).sum(1).max()) + 4.0
    F = X[~mask & (((X - ctr) ** 2).sum(1) < rad * rad)]
    iu, ju = np.triu_indices(k, 1)
    lim = 2.0 * size
    hi = np.asarray(box, float)

    def fun(z):
        Y = z.reshape(k, 2)
        D = Y[iu] - Y[ju]
        d = np.sqrt((D * D).sum(1)) + 1e-12
        v = np.maximum(lim - d, 0.0)
        G = (-2.0 * v / d)[:, None] * D
        g = np.column_stack([np.bincount(iu, G[:, q], k) - np.bincount(ju, G[:, q], k).astype(float) for q in (0, 1)])
        e = float(v @ v)
        if len(F):
            D = Y[:, None, :] - F[None, :, :]
            d = np.sqrt((D * D).sum(2)) + 1e-12
            v = np.maximum(lim - d, 0.0)
            e += float((v * v).sum())
            g += ((-2.0 * v / d)[:, :, None] * D).sum(1)
        return e, g.ravel()

    bnd = np.empty((2 * k, 2))
    bnd[:, 0] = 0.0
    bnd[0::2, 1], bnd[1::2, 1] = hi
    z0 = np.clip(X[mov], 0.0, hi).ravel()
    res = minimize(fun, z0, jac=True, method="L-BFGS-B", bounds=bnd, options={"maxiter": maxiter, "gtol": 1e-9})
    X[mov] = res.x.reshape(k, 2)
    return X, float(res.fun)


def _holes(X: np.ndarray, rng: np.random.Generator, m: int) -> tuple[np.ndarray, np.ndarray]:
    """Random points with their distance to the nearest centre (large = hole)."""
    P = rng.random((m, 2)) * X.max(0)
    d, _ = cKDTree(X).query(P)
    return P, d


def hop(X: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """One random local move of normalised centres."""
    n = len(X)
    box = X.max(0)
    tree = cKDTree(X)
    X = X.copy()
    kind = rng.random()
    P, d = _holes(X, rng, 30 * n)
    top = np.argsort(-d)[:40]
    hole = P[top[int(rng.integers(len(top)))]]
    if kind < 0.45:                                  # vacancy jump: a circle (near or far) fills a hole
        if rng.random() < 0.5:
            near = tree.query(hole, k=min(n, 20))[1]
            i = int(near[int(rng.integers(len(near)))])
        else:
            i = int(rng.integers(n))
        old = X[i].copy()
        X[i] = hole
        for c in (hole, old):
            mov = np.asarray(tree.query_ball_point(c, rng.uniform(3.0, 6.0)), int)
            X, _ = local_relax_unit(X, np.union1d(mov, [i]), box)
    elif kind < 0.8:                                 # melt a patch, around a hole half of the time
        c = hole if rng.random() < 0.6 else rng.random(2) * box
        mov = np.asarray(tree.query_ball_point(c, rng.uniform(3.0, 8.0)), int)
        if len(mov) > 1:
            X[mov] += rng.normal(scale=rng.uniform(0.2, 1.0), size=(len(mov), 2))
            X, _ = local_relax_unit(X, mov, box)
    elif kind < 0.9:                                 # slide a run of one row by about one radius
        i = int(rng.integers(n))
        mov = np.flatnonzero((abs(X[:, 1] - X[i, 1]) < 0.5) & (X[:, 0] >= X[i, 0]))
        X[mov, 0] += rng.choice([-1.0, 1.0]) * rng.uniform(0.5, 1.2)
        X[:, 0] = np.clip(X[:, 0], 0, box[0])
        mov = np.flatnonzero(abs(X[:, 1] - X[i, 1]) < 2.2)
        if len(mov) <= 120:
            X, _ = local_relax_unit(X, mov, box)
    else:                                            # global shake
        X += rng.normal(scale=rng.uniform(0.02, 0.25), size=X.shape)
    return X


@dataclass
class FreeResult:
    X: np.ndarray
    density: float
    family: Family
    first: float        # density after the first relaxation
    hops: int
    accepted: int
    seconds: float


def _edge_defects(X: np.ndarray, k: int, rng: np.random.Generator) -> np.ndarray:
    """Remove ``k`` circles from strips along the sides and melt what is left of each strip.

    A column of ``m`` circles at a side re-packed with ``m - 1`` lets the side
    move inwards; this is the relaxed monovacancy of the published records.
    """
    sides = rng.permutation(4)[: int(rng.integers(1, 3))] if rng.random() < 0.3 else \
        rng.permutation(2)[: int(rng.integers(1, 3))]
    cut = rng.multinomial(k, np.full(len(sides), 1.0 / len(sides)))
    for side, c in zip(sides, cut):
        if c == 0:
            continue
        box = X.max(0)
        ax, depth = int(side) // 2, rng.uniform(0.5, 4.5)
        strip = np.flatnonzero(X[:, ax] < depth if side % 2 == 0 else X[:, ax] > box[ax] - depth)
        if len(strip) <= c + 1:
            continue
        if len(strip) > 60:                          # long side: only a window of the strip
            o = strip[np.argsort(X[strip, 1 - ax])]
            s0 = int(rng.integers(len(o) - 50))
            strip = o[s0:s0 + 50]
        # spread the remaining circles evenly along the strip
        keep = strip[np.argsort(X[strip, 1 - ax])]
        rm = rng.choice(keep, c, replace=False)
        left = np.setdiff1d(keep, rm)
        left = left[np.argsort(X[left, 1 - ax])]
        lo, hi = X[keep, 1 - ax].min(), X[keep, 1 - ax].max()
        if rng.random() < 0.7:
            X[left, 1 - ax] = np.linspace(lo, hi, len(left))
        X[left] += rng.normal(scale=0.2, size=(len(left), 2))
        mask = np.ones(len(X), bool)
        mask[rm] = False
        new = np.cumsum(mask) - 1
        X = X[mask]
        b = box.copy()
        X, _ = local_relax_unit(np.clip(X, 0.0, box), new[left], b)
    return X


def run_family(n: int, f: Family, seed: int, *, hops: int = 20, target: float | None = None) -> FreeResult:
    """One start: surplus sites removed at a side (re-packed), clustered or at random; relax, then hop."""
    t0 = time.perf_counter()
    rng = np.random.default_rng(seed)
    X = family_sites(f, rng)
    edge = bool(f.surplus) and rng.random() < 0.6
    if edge:
        X = _edge_defects(X, f.surplus, rng)
        if len(X) > n:
            X = np.delete(X, rng.choice(len(X), len(X) - n, replace=False), axis=0)
    elif f.surplus:
        if f.surplus > 1 and rng.random() < 0.5:
            c = X[int(rng.integers(len(X)))]
            near = cKDTree(X).query(c, k=min(len(X), 4 * f.surplus + 3))[1]
            rm = rng.choice(near, f.surplus, replace=False)
        else:
            rm = rng.choice(len(X), f.surplus, replace=False)
        X = np.delete(X, rm, axis=0)
    # break the lattice symmetry so that first-order stationary saddles are left
    if not edge:
        X = X + rng.normal(scale=10 ** rng.uniform(-3, -1), size=X.shape)
    X, best = polish_free(X, target=target)
    first = best
    acc = 0
    for _ in range(hops):
        Y = hop(X, rng)
        if float(cKDTree(Y).query(Y, k=2)[0][:, 1].min()) < 0.8:
            continue                                 # unresolved overlap: the move cannot pay off
        Y, dy = polish_free(Y, target=best)
        if dy > best * (1 + 1e-12):
            X, best = Y, dy
            acc += 1
    return FreeResult(X, best, f, first, hops, acc, time.perf_counter() - t0)

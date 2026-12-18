"""Search for large ``n`` by *local* re-computation at a fixed target radius.

The pipeline of :mod:`circlepack.search` re-relaxes all ``n`` circles after every
move, which dominates its cost beyond a hundred circles. Here the radius is held
at a target ``r_t`` slightly above the best known value and the overlap energy

    E(X) = sum (2 r_t - d_ij)_+^2 + sum (wall violation)_+^2

is driven towards zero. ``E`` is a sum of local terms, so a move (an overlapping
circle jumps to a hole, or a patch melts) only needs its neighbourhood relaxed,
with everything else frozen, and is judged by the local energy difference: the
cost of a move does not grow with ``n``. ``E = 0`` means a packing of radius
``r_t``. Periodically all circles are relaxed together and the sparse polish
turns the state into an exact local maximum of the radius.
"""
from __future__ import annotations

import math
import time

import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree

from .containers import Container, make_container
from .energy import feasible_radius
from .search import lattice_start
from .slp import polish_slp

__all__ = ["container_for", "energies", "total_energy", "relax_region", "relax_all", "anneal", "search_unit"]


def container_for(table: str) -> Container:
    """Container of a Packomania table code (radius, height or leg 1 conventions).

    The specs are those of :data:`circlepack.references.TABLE_SPECS`; any ``crc_<h>`` is the rectangle
    ``1 x h / 1000``.
    """
    from .references import TABLE_SPECS

    if table in TABLE_SPECS:
        return make_container(**TABLE_SPECS[table])
    if table.startswith("crc_"):
        return make_container("rectangle", width=1.0, height=int(table[4:]) / 1000)
    raise KeyError(f"unknown Packomania table {table!r}; known: {sorted(TABLE_SPECS)}")


def _walls(Y: np.ndarray, r: float, c: Container):
    """Wall energy per circle and its gradient."""
    e = np.zeros(len(Y))
    g = np.zeros_like(Y)
    if c.n_halfplanes:
        V = np.maximum(Y @ c.A.T + (r - c.b)[None, :], 0.0)
        e += (V * V).sum(1)
        g += 2.0 * V @ c.A
    for q, R in zip(c.C, c.R):
        D = Y - q
        d = np.sqrt((D * D).sum(1)) + 1e-300
        v = np.maximum(d + r - R, 0.0)
        e += v * v
        g += (2.0 * v / d)[:, None] * D
    return e, g


def energies(X: np.ndarray, r: float, c: Container) -> np.ndarray:
    """Overlap energy per circle (pair terms counted for both circles), in units of ``r^2``."""
    P = cKDTree(X).query_pairs(2.0 * r, output_type="ndarray")
    e, _ = _walls(X, r, c)
    if len(P):
        v2 = (2.0 * r - np.linalg.norm(X[P[:, 0]] - X[P[:, 1]], axis=1)) ** 2
        e = e + np.bincount(P[:, 0], v2, len(X)) + np.bincount(P[:, 1], v2, len(X))
    return e / (r * r)


def total_energy(X: np.ndarray, r: float, c: Container) -> float:
    """``E / r^2`` with every pair counted once."""
    P = cKDTree(X).query_pairs(2.0 * r, output_type="ndarray")
    e = float(_walls(X, r, c)[0].sum())
    if len(P):
        e += float(((2.0 * r - np.linalg.norm(X[P[:, 0]] - X[P[:, 1]], axis=1)) ** 2).sum())
    return e / (r * r)


def relax_region(X: np.ndarray, mov: np.ndarray, r: float, c: Container, *, maxiter: int = 300,
                 gtol: float = 1e-9, skin: float = 1.0) -> tuple[np.ndarray, float]:
    """Minimise the energy over the circles ``mov`` with the rest frozen.

    Works in units of ``r``. Returns the new centres of ``mov`` and the energy of
    all terms that involve them (units ``r^2``, each pair once).
    """
    k = len(mov)
    Y0 = X[mov]
    mask = np.ones(len(X), bool)
    mask[mov] = False
    lo, hi = Y0.min(0) - (2 + skin) * r, Y0.max(0) + (2 + skin) * r
    F = X[mask & np.all((X > lo) & (X < hi), axis=1)]
    Z = np.vstack([Y0, F])
    cut = (2.0 + skin) * r
    state: dict = {}

    def build(Y):
        Z[:k] = Y
        if len(Z) <= 60:
            I, J = np.triu_indices(len(Z), 1)
            D = Z[I] - Z[J]
            s = (D * D).sum(1) < cut * cut
            I, J = I[s], J[s]
        else:
            P = cKDTree(Z).query_pairs(cut, output_type="ndarray")
            I, J = P.min(1), P.max(1)
        s = I < k
        state.update(I=I[s], J=J[s], mm=J[s] < k, Y=Y.copy())

    build(Y0)

    def fun(z):
        Y = z.reshape(k, 2) * r
        if ((Y - state["Y"]) ** 2).sum(1).max() > (0.5 * skin * r) ** 2 * 0.98:
            build(Y)
        Z[:k] = Y
        I, J, mm = state["I"], state["J"], state["mm"]
        D = Z[I] - Z[J]
        d = np.sqrt(D[:, 0] ** 2 + D[:, 1] ** 2) + 1e-300
        v = np.maximum(2.0 * r - d, 0.0)
        e, g = _walls(Y, r, c)
        G = (-2.0 * v / d)[:, None] * D
        for q in (0, 1):
            g[:, q] += np.bincount(I, G[:, q], k) - np.bincount(J[mm], G[mm, q], k)
        return (float(v @ v) + float(e.sum())) / (r * r), (g / r).ravel()

    res = minimize(fun, (Y0 / r).ravel(), jac=True, method="L-BFGS-B",
                   options={"maxiter": maxiter, "gtol": gtol, "ftol": 1e-12, "maxcor": 12})
    return res.x.reshape(k, 2) * r, float(res.fun)


def relax_all(X: np.ndarray, r: float, c: Container, maxiter: int = 1500) -> tuple[np.ndarray, float]:
    return relax_region(X, np.arange(len(X)), r, c, maxiter=maxiter)


def _region_energy(X, mov, r, c):
    """Energy of all terms involving ``mov`` (each pair once), units ``r^2``."""
    Y = X[mov]
    k = len(mov)
    mask = np.ones(len(X), bool)
    mask[mov] = False
    Z = np.vstack([Y, X[mask & np.all((X > Y.min(0) - 2 * r) & (X < Y.max(0) + 2 * r), axis=1)]])
    P = cKDTree(Z).query_pairs(2.0 * r, output_type="ndarray")
    e = float(_walls(Y, r, c)[0].sum())
    if len(P):
        P = P[P.min(1) < k]
        e += float(((2.0 * r - np.linalg.norm(Z[P[:, 0]] - Z[P[:, 1]], axis=1)) ** 2).sum())
    return e / (r * r)


def anneal(X: np.ndarray, r: float, c: Container, rng: np.random.Generator, seconds: float, *,
           temp: float = 0.0, sweep: int = 60, stop: float = 1e-14) -> tuple[np.ndarray, float, dict]:
    """Local moves at fixed radius ``r`` until the time is over or the energy is below ``stop``.

    Returns ``(X, E, stats)`` of the best state. (``stop``: 1e-9 is an overlap of 3e-5 r at most, which the
    polish removes; the default keeps the original behaviour.)"""
    t0 = time.time()
    n = len(X)
    X, E = relax_all(X, r, c)
    best, bE = X.copy(), E
    st = dict(tried=0, accepted=0, sweeps=0)
    cand = c.sample(40 * n, rng, margin=0.0)
    cand = cand[c.clearance(cand) > 0.8 * r]
    fails = 0
    while time.time() - t0 < seconds and bE > stop:
        e = energies(X, r, c)
        hd, _ = cKDTree(X).query(cand)
        hd = np.minimum(hd / r, 1.0 + c.clearance(cand) / r)   # 2 = a hole that fits a circle exactly
        order = np.argsort(-hd)
        # distinct holes
        holes: list[int] = []
        for q in order[:4000]:
            if all(((cand[q] - cand[h]) ** 2).sum() > (0.8 * r) ** 2 for h in holes):
                holes.append(int(q))
                if len(holes) >= 25:
                    break
        pe = e + 1e-3 * e.mean() + 1e-12
        pe = pe / pe.sum()
        for _ in range(sweep):
            if time.time() - t0 > seconds:
                break
            st["tried"] += 1
            Y = X.copy()
            u = rng.random()
            if u < 0.6:
                h = cand[holes[min(int(rng.exponential(4.0)), len(holes) - 1)]]
                if rng.random() < 0.7:
                    i = int(rng.choice(n, p=pe))
                else:                                         # a circle near the hole: the hole diffuses
                    near = np.flatnonzero(((X - h) ** 2).sum(1) < (5 * r) ** 2)
                    i = int(rng.choice(near)) if len(near) else int(rng.integers(n))
                old = X[i].copy()
                Y[i] = h
                R = rng.uniform(3.0, 6.0) * r
                mov = np.flatnonzero((((X - h) ** 2).sum(1) < R * R) | (((X - old) ** 2).sum(1) < R * R))
                mov = np.union1d(mov, [i])
            else:
                if u < 0.85:
                    o = X[int(rng.choice(n, p=pe))]
                else:
                    o = cand[holes[int(rng.integers(len(holes)))]]
                R = rng.uniform(2.5, 7.0) * r
                mov = np.flatnonzero(((X - o) ** 2).sum(1) < R * R)
                if len(mov) == 0:
                    continue
                Y[mov] += rng.normal(scale=rng.uniform(0.15, 1.0) * r, size=(len(mov), 2))
            e0 = _region_energy(X, mov, r, c)
            Y[mov], _ = relax_region(Y, mov, r, c)
            dE = _region_energy(Y, mov, r, c) - e0            # exact, also if a circle left the region
            if dE < -1e-13 or (temp > 0 and rng.random() < math.exp(-max(dE, 0.0) / temp)):
                X = Y
                E = total_energy(X, r, c)
                st["accepted"] += 1
                fails = 0
                break                                          # holes and energies have changed
            fails += 1
        if st["accepted"] and st["accepted"] % 20 == 0 and fails == 0:
            X, E = relax_all(X, r, c, 400)
            st["sweeps"] += 1
        if E < bE - 1e-14:
            best, bE = X.copy(), E
        if temp == 0.0 and fails > 25 * sweep:
            break
    best, bE = relax_all(best, r, c)
    return best, bE, st


def _polish(X, c):
    lo, hi = c.bounding_box()
    if feasible_radius(X, c) <= 0:
        ctr = 0.5 * (lo + hi)
        for s in (0.999, 0.99, 0.97):
            Y = ctr + s * (X - ctr)
            if feasible_radius(Y, c) > 0:
                X = Y
                break
        else:
            return X, 0.0
    p = polish_slp(X, c)
    return p.X, p.r


def search_unit(table: str, n: int, seed: int, ref: float, elite: list, seconds: float) -> dict:
    """One time-boxed unit: a fresh lattice start, or an elite solution, annealed and polished."""
    c = container_for(table)
    rng = np.random.default_rng(seed)
    t0 = time.time()
    cont = bool(elite) and rng.random() < (0.75 if len(elite) >= 3 else 0.3)
    if cont:
        X = np.array(elite[int(len(elite) * rng.random() ** 2)], float)
        top = feasible_radius(np.array(elite[0], float), c)
        rt = max(ref, top) * (1 + 10 ** rng.uniform(-5, -3.3))
    else:
        rt = ref * (1 + 10 ** rng.uniform(-5, -3.3))
        S = []
        for _ in range(12):
            Y, _ = lattice_start(c, n, rng)
            Y, e = relax_region(Y, np.arange(n), rt, c, maxiter=250)
            S.append((e, Y))
            if time.time() - t0 > 0.25 * seconds:
                break
        X = min(S, key=lambda s: s[0])[1]
    temp = 0.0 if rng.random() < 0.5 else 10 ** rng.uniform(-5, -3)
    X, E, st = anneal(X, rt, c, rng, max(1.0, seconds - 1.15 * (time.time() - t0)), temp=temp)
    X, r = _polish(X, c)
    return dict(mode="cont" if cont else "fresh", count=st["tried"], sols=[(r, X.tolist())], energy=E, stats=st)

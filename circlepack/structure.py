"""Structure of a packing: local hexagonal orientation, grains, strain, defects, rows.

Everything is computed from the centres and the radius only, in units of the
diameter ``2 r``. The bond-orientational order of circle ``i`` is

    psi_i = mean_j exp(6 i phi_ij)         (j: neighbours closer than 1.35 diameters)

``arg(psi_i) / 6`` in (-30, 30] degrees is the angle of the nearest lattice row to
the x axis: 0 = rows parallel to x, +-30 = rows parallel to y, 15 = rows parallel
to the hypotenuse of the Packomania right triangle.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.sparse import coo_array
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from .containers import Container

__all__ = ["bonds", "psi6", "grains", "grain_strain", "holes", "rows", "describe", "overlap", "same_structure"]

_NB = 1.35     # neighbour cut-off in diameters (first shell 1, second shell sqrt(3))


def bonds(X: np.ndarray, r: float, cut: float = _NB) -> np.ndarray:
    """Pairs ``(i, j)``, ``i < j``, closer than ``cut`` diameters."""
    return cKDTree(X).query_pairs(2.0 * r * cut, output_type="ndarray").reshape(-1, 2)


def psi6(X: np.ndarray, r: float) -> tuple[np.ndarray, np.ndarray]:
    """``(psi, coordination)`` per circle; walls count as nothing, so wall circles have fewer neighbours."""
    P = bonds(X, r)
    n = len(X)
    D = X[P[:, 1]] - X[P[:, 0]]
    z = np.exp(6j * np.arctan2(D[:, 1], D[:, 0]))          # the same for i->j and j->i
    s = np.bincount(P[:, 0], z.real, n) + np.bincount(P[:, 1], z.real, n) + 1j * (
        np.bincount(P[:, 0], z.imag, n) + np.bincount(P[:, 1], z.imag, n))
    k = np.bincount(P.ravel(), minlength=n)
    return s / np.maximum(k, 1), k


def _angle(psi: np.ndarray) -> np.ndarray:
    return np.degrees(np.angle(psi)) / 6.0


def grains(X: np.ndarray, r: float, tol_deg: float = 6.0, order: float = 0.6) -> tuple[np.ndarray, list[dict]]:
    """Label circles by grain: connected sets of ordered circles whose orientations differ by < ``tol_deg``.

    Returns ``(label, info)``: ``label = -1`` for disordered circles; ``info`` is sorted by size and holds
    ``size``, ``angle`` (degrees, in (-30, 30]) and ``label``.
    """
    psi, _ = psi6(X, r)
    P = bonds(X, r)
    ok = np.abs(psi) > order
    a = _angle(psi)
    d = np.abs(a[P[:, 0]] - a[P[:, 1]])
    d = np.minimum(d, 60.0 - d)
    e = ok[P[:, 0]] & ok[P[:, 1]] & (d < tol_deg)
    n = len(X)
    _, lab = connected_components(coo_array((np.ones(int(e.sum())), (P[e, 0], P[e, 1])), shape=(n, n)), directed=False)
    lab = np.where(ok, lab, -1)
    info = []
    for g in np.unique(lab[lab >= 0]):
        m = lab == g
        if m.sum() >= 4:
            info.append(dict(label=int(g), size=int(m.sum()), angle=float(_angle(psi[m].mean()))))
    info.sort(key=lambda t: -t["size"])
    keep = {t["label"] for t in info}
    lab = np.where(np.isin(lab, list(keep)), lab, -1)
    return lab, info


def grain_strain(X: np.ndarray, r: float, members: np.ndarray, angle_deg: float) -> np.ndarray:
    """Mean bond length, in diameters, along the three lattice directions (0, 60, 120 degrees from ``angle``).

    1 means touching; e.g. ``(1.03, 1, 1)`` is a grain stretched along its rows.
    """
    P = bonds(X, r)
    P = P[members[P[:, 0]] & members[P[:, 1]]]
    D = X[P[:, 1]] - X[P[:, 0]]
    L = np.hypot(D[:, 0], D[:, 1]) / (2.0 * r)
    ph = (np.degrees(np.arctan2(D[:, 1], D[:, 0])) - angle_deg) % 180.0
    k = np.round(ph / 60.0).astype(int) % 3
    return np.array([L[k == q].mean() if np.any(k == q) else np.nan for q in range(3)])


def holes(X: np.ndarray, r: float, c: Container, size: float = 0.75, m: int = 60) -> np.ndarray:
    """Centres of distinct holes where a circle of radius ``size * r`` fits (vacancy-like for size > 0.9)."""
    lo, hi = c.bounding_box()
    step = r / 3.0
    gx, gy = np.arange(lo[0], hi[0], step), np.arange(lo[1], hi[1], step)
    G = np.array(np.meshgrid(gx, gy)).reshape(2, -1).T
    G = G[c.clearance(G) > size * r]
    d, _ = cKDTree(X).query(G)
    free = np.minimum(d - r, c.clearance(G))
    o = np.argsort(-free)
    out: list[np.ndarray] = []
    for q in o[:20 * m]:
        if free[q] < size * r:
            break
        if all(((G[q] - h) ** 2).sum() > r * r for h in out):
            out.append(G[q])
            if len(out) >= m:
                break
    return np.array(out).reshape(-1, 2)


def rows(X: np.ndarray, r: float, direction_deg: float, tol: float = 0.35) -> np.ndarray:
    """Sizes of the rows parallel to ``direction_deg``: clusters of the transverse coordinate (gap > tol r)."""
    t = math.radians(direction_deg)
    s = np.sort(X @ np.array([-math.sin(t), math.cos(t)]))
    cut = np.flatnonzero(np.diff(s) > tol * r)
    return np.diff(np.concatenate([[0], cut + 1, [len(s)]]))


def describe(X: np.ndarray, r: float, c: Container) -> dict:
    """Summary of a packing (grains, strain, holes, rows); also used by the seed-retention measure."""
    X = np.asarray(X, float)
    n = len(X)
    psi, k = psi6(X, r)
    lab, info = grains(X, r)
    wall = c.clearance(X) < 1.6 * r
    out = dict(n=n, ordered=float((np.abs(psi) > 0.6).mean()), n_grains=len(info), wall_fraction=float(wall.mean()),
               bulk_defects=int(((k != 6) & ~wall).sum()), grains=[])
    for g in info[:3]:
        m = lab == g["label"]
        out["grains"].append(dict(size=g["size"], angle=round(g["angle"], 2),
                                  strain=[round(float(x), 4) for x in grain_strain(X, r, m, g["angle"])]))
    out["main_fraction"] = info[0]["size"] / n if info else 0.0
    out["main_angle"] = info[0]["angle"] if info else float("nan")
    H = holes(X, r, c, 0.75)
    out["holes"] = len(H)
    out["vacancies"] = int(len(holes(X, r, c, 0.95)))
    out["hole_wall_dist"] = [round(float(x), 2) for x in np.sort(c.clearance(H) / r)[:12]] if len(H) else []
    cont = cKDTree(X).query_pairs(2.0 * r * (1 + 1e-7), output_type="ndarray")
    deg = np.bincount(cont.ravel(), minlength=n) if len(cont) else np.zeros(n, int)
    wc = (c.clearance(X) < r * (1 + 1e-7)).astype(int)
    dis = (np.abs(psi) <= 0.6) | ((k != 6) & ~wall)          # disordered or mis-coordinated: grain boundaries, faults
    out["disordered"] = int(dis.sum())
    out["disordered_near_wall"] = float((c.clearance(X[dis]) < 2.6 * r).mean()) if dis.any() else 0.0
    lo, hi = c.bounding_box()
    long_axis = int(np.argmax(hi - lo))
    end = np.minimum(X[:, long_axis] - lo[long_axis], hi[long_axis] - X[:, long_axis]) < 6.0 * r
    out["disordered_at_ends"] = float(end[dis].mean()) if dis.any() else 0.0
    out["end_fraction"] = float(end.mean())
    out["rattlers"] = int(((deg + wc) < 2).sum())
    out["contacts_per_circle"] = float((2 * len(cont) + wc.sum()) / n)
    return out


def overlap(X0: np.ndarray, X1: np.ndarray, r: float, tol: float = 0.5) -> float:
    """Fraction of circles of ``X1`` that sit within ``tol * r`` of a circle of ``X0`` (1 = same sites)."""
    d, _ = cKDTree(X0).query(X1)
    return float((d < tol * r).mean())


def same_structure(X0: np.ndarray, X1: np.ndarray, r: float, c: Container) -> dict:
    """How much of the structure of the seed ``X0`` survives in ``X1``.

    ``overlap``: shared sites. ``angle_kept``: the main grain of ``X1`` has the orientation of the main grain
    of ``X0`` within 4 degrees. ``grain_kept``: fraction of the circles of the seed's main grain region that
    still have its orientation.
    """
    l0, i0 = grains(X0, r)
    l1, i1 = grains(X1, r)
    res = dict(overlap=overlap(X0, X1, r), angle_kept=False, grain_kept=0.0)
    if not i0 or not i1:
        return res
    a0 = i0[0]["angle"]
    d = abs(i1[0]["angle"] - a0)
    res["angle_kept"] = bool(min(d, 60 - d) < 4.0)
    psi, _ = psi6(X1, r)
    a = _angle(psi)
    dd = np.abs(a - a0)
    dd = np.minimum(dd, 60 - dd)
    near, _ = cKDTree(X0).query(X1)
    _, j = cKDTree(X0).query(X1)
    in_main = l0[j] == i0[0]["label"]
    res["grain_kept"] = float(((dd < 4.0) & (np.abs(psi) > 0.6))[in_main].mean()) if in_main.any() else 0.0
    return res

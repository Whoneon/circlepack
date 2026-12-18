"""Structural fingerprints of a packing: is this state the same structure as that one?

O(n log n) numpy on the centres, independent of how the state was relaxed. Meant for whatever
sits above a single anneal (an elite pool, a race of starts): two states with the same
fingerprint differ by elastic strain or by defects sliding along their rows, and annealing both
is mostly wasted work. Background and measurements: ``docs/research/DESIGN.md``.

* :func:`family`         hashable key: circles per lattice row along the best-aligned row direction, plus
                         the number of interior coordination defects. A circle moved from one row to
                         another changes it; strain does not.
* :func:`coarse_family`  (orientation class of the lattice, number of rows): the level at which the energy
                         after a short relaxation stops being comparable between starts.
* :func:`dissimilarity`  continuous distance between two states (sorted distances from the container centre
                         and sorted coordinates, in units of r), invariant under the mirror symmetries; the
                         measure of Grosso, Locatelli & Schoen (2007) adapted to a fixed container.

Local order (orientation per circle, grains, strain, rows) is in :mod:`circlepack.structure`.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.spatial import cKDTree

from .containers import Container

__all__ = ["lattice_angle", "family", "coarse_family", "dissimilarity"]


def lattice_angle(X: np.ndarray, r: float) -> float:
    """Direction of the close-packed rows (modulo 60 degrees) from the global six-fold bond phase."""
    P = cKDTree(X).query_pairs(2.5 * r, output_type="ndarray")
    if not len(P):
        return 0.0
    V = X[P[:, 0]] - X[P[:, 1]]
    return float(np.angle(np.exp(6j * np.arctan2(V[:, 1], V[:, 0])).sum()) / 6.0)


def _rows(X, r, th):
    s = X @ np.array([-math.sin(th), math.cos(th)])
    o = np.sort(s)
    cut = np.flatnonzero(np.diff(o) > 0.7 * r)
    return np.diff(np.concatenate([[0], cut + 1, [len(o)]]))


def family(X: np.ndarray, r: float, c: Container | None = None) -> tuple:
    """Row-occupancy key of a state (see module docstring). Mirror images get the same key."""
    X = np.asarray(X, float)
    th = lattice_angle(X, r)
    best = None
    for k in range(3):
        cnt = _rows(X, r, th + k * math.pi / 3)
        if best is None or len(cnt) < len(best):
            best = cnt
    t = tuple(int(v) for v in best)
    t = min(t, t[::-1])
    # interior coordination defects: not 6 neighbours although far from every wall
    d, _ = cKDTree(X).query(X, k=min(8, len(X)))
    z = (d[:, 1:] < 2.35 * r).sum(1)
    inner = c.clearance(X) > 2.5 * r if c is not None else np.ones(len(X), bool)
    return t, int((z[inner] != 6).sum())


def coarse_family(X: np.ndarray, r: float, c: Container | None = None) -> tuple:
    """(orientation class of the lattice, number of rows).

    Two starts with the same key annealed to the same attractor in our runs; starts with different keys
    can rank one way after the relaxation and the other way after annealing (rectangle 1 x 0.7,
    n = 330: rows along the short side relax lower, rows along the long side hold the better packing).
    """
    X = np.asarray(X, float)
    th = lattice_angle(X, r)
    nrows = min(len(_rows(X, r, th + k * math.pi / 3)) for k in range(3))
    return int(round(math.degrees(th) / 10.0)) % 6, int(nrows)


def _profile(X, c):
    """Sorted profiles that do not change under x -> -x, y -> -y and x <-> y about the centre of the bounding box."""
    lo, hi = c.bounding_box()
    V = np.abs(X - 0.5 * (lo + hi))
    a, b = np.abs(V[:, 0] + V[:, 1]), np.abs(V[:, 0] - V[:, 1])
    return [np.sort(np.hypot(V[:, 0], V[:, 1])), np.sort(V.min(1)), np.sort(V.max(1)), np.sort(np.minimum(a, b)),
            np.sort(np.maximum(a, b))]


def dissimilarity(XA: np.ndarray, XB: np.ndarray, r: float, c: Container) -> float:
    """Largest mean absolute difference of the sorted radial / axial profiles of two states, in units of r.

    0 for identical or mirrored states, small for the same structure under different strain, large when
    rows hold different numbers of circles. Both states must have the same number of circles.
    """
    A, B = _profile(np.asarray(XA, float), c), _profile(np.asarray(XB, float), c)
    return float(max(np.abs(a - b).mean() for a, b in zip(A, B)) / r)

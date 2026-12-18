"""Hexagonal strips with glide faults: the fixed-rectangle analogue of the free-aspect strip arithmetic.

A strip of unstrained hexagonal rows (touching circles of radius ``rho``, row distance ``sqrt(3) rho``)
between two parallel walls a distance ``D`` apart wastes the fraction ``f`` of a row, where
``(D - 2 rho) / (sqrt(3) rho) = m - 1 + f``. One more row fits if the height ``E = (1 - f) sqrt(3) rho`` is
saved, and a *glide fault* saves it: along a close-packed line at 60 degrees the two half-lattices slip by
``2 rho s`` and move apart to stay in contact, ``h(s) = rho sqrt(4 - (1 - 2 s)^2)`` between the two lines
next to the fault. The half-lattice on the upper side comes down by ``dy`` and moves sideways by ``dx``:

    dy(s) = sqrt(3) rho s - (h(s) - sqrt(3) rho) / 2 ,   dx(s) = rho s + sqrt(3) (h(s) - sqrt(3) rho) / 2 ,

``0 <= s <= 1/2``, at most ``dy = dx = (sqrt(3) - 1) rho``. Faults of alternating direction form a zig-zag
from wall to wall: triangles standing on the lower wall keep the lattice of that wall, triangles hanging from
the upper wall are lowered by ``dy = E``. Every column then holds ``m + 1`` rows, no site is lost, and each
row pays ``dx`` per fault: ``M - 1`` sites per period ``2 rho (M - 1) + 2 dx`` in each of the ``M = m + 1``
rows, against ``M - 1`` rows of the plain strip. Since ``dx < rho`` this wins when ``f >= 0.577`` for strips
longer than about one period (shorter ones hold less than one triangle and may only tie), and the
construction is an exact packing: no search, only arithmetic (:func:`zigzag_sites`,
:func:`zigzag_capacity`, :func:`zigzag_radius`).
"""
from __future__ import annotations

import math

import numpy as np

__all__ = ["slip_for", "zigzag_sites", "zigzag_capacity", "zigzag_radius", "zigzag_best", "MAX_SAVING"]

_S3 = math.sqrt(3.0)
MAX_SAVING = _S3 - 1.0            # in radii, at slip 1/2 (square contact across the fault)


def _shift(s: float) -> tuple[float, float]:
    """``(dx, dy)`` in radii for slip ``s``."""
    h = math.sqrt(4.0 - (1.0 - 2.0 * s) ** 2)
    return s + 0.5 * _S3 * (h - _S3), _S3 * s - 0.5 * (h - _S3)


def slip_for(saving: float) -> tuple[float, float]:
    """Slip ``s`` and sideways shift ``dx`` (radii) of the fault that saves ``saving`` radii of height."""
    if saving <= 0:
        return 0.0, 0.0
    if saving > MAX_SAVING + 1e-12:
        raise ValueError("one fault saves at most sqrt(3) - 1 radii")
    lo, hi = 0.0, 0.5
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if _shift(mid)[1] < saving:
            lo = mid
        else:
            hi = mid
    return hi, _shift(hi)[0]


def zigzag_sites(L: float, D: float, rho: float, M: int | None = None, phase: int = 0, x0: float = 0.0,
                 tol: float = 1e-12, advance: float = 1.0, single: bool = False) -> np.ndarray:
    """Centres of the zig-zag fault strip in the rectangle ``[-L/2, L/2] x [-D/2, D/2]``, rows along x.

    ``M`` rows (default: one more than fit unstrained if a fault can save the difference, otherwise as many
    as fit). ``phase`` in ``0 .. M - 2`` moves the zig-zag along the strip, ``x0`` in ``[0, 2 rho)`` the
    lattice. Returns an empty array if ``M`` rows cannot be made to fit.

    ``advance = 1`` (the fault moves one radius per row, i.e. along the close-packed line) is the exact
    construction. Other values (2, 3: flatter boundaries, fewer crossings per row) and ``single = True`` (one
    boundary instead of a zig-zag) are *not* exact: they leave overlaps at the boundary and are meant as
    seeds to be repaired (:func:`circlepack.seeds.fix_count`) and relaxed.
    """
    gaps = (D - 2 * rho) / (_S3 * rho)
    m = int(math.floor(gaps + 1e-12)) + 1
    if M is None:
        M = m + 1 if (m - gaps) * _S3 <= MAX_SAVING else m          # (1 - f) sqrt(3) <= sqrt(3) - 1
    if M < 2:
        return np.zeros((0, 2))
    E = max(0.0, (2 + (M - 1) * _S3) - D / rho)                     # height to save, in radii
    if E > MAX_SAVING + 1e-12:
        return np.zeros((0, 2))
    s, dx = slip_for(E)
    B = 2 * rho * advance * (M - 1)                                 # base of a triangle = period of the zig-zag
    X0 = x0 + 2 * rho * phase - rho                                 # the fault passes between two lattice lines
    q = int(math.ceil(L / (2 * rho))) + int(advance * M) + M + 4
    out = []
    for j in range(M):
        i = np.arange(-q, q + 1)
        x = 2 * rho * (i + 0.5 * j) + x0
        if single:
            t = np.zeros(len(i), int)
            up = x >= X0 + advance * rho * j                        # lower-right grain keeps the lattice of the lower wall
            xs = np.where(up, x, x - dx * rho)
        else:
            t = np.floor((x - X0 - advance * rho * j) / B + 1e-9).astype(int)
            up = x < X0 + t * B + B - advance * rho * j - 1e-9 * rho   # inside the standing triangle t
            xs = np.where(up, x + 2 * dx * rho * t, x + 2 * dx * rho * (t + 1) - dx * rho)
        if j == M - 1 and E > 0:
            up = np.zeros(len(i), bool)                             # the top row exists only in lowered grains
            if not single:
                xs = x + 2 * dx * rho * (t + 1) - dx * rho
            else:
                xs = x - dx * rho
        ys = np.where(up, -D / 2 + rho + j * _S3 * rho, -D / 2 + rho + j * _S3 * rho - E * rho)
        keep = np.ones(len(i), bool)
        if j == 0 and E > 0:
            keep = up                                               # the bottom row exists only in standing grains
        if j == M - 1 and E > 0 and single:
            keep = x < X0 + advance * rho * j                       # ... and the top row only left of the boundary
        out.append(np.column_stack([xs[keep], ys[keep]]))
    P = np.vstack(out)
    P = P[(np.abs(P[:, 0]) <= L / 2 - rho + tol) & (np.abs(P[:, 1]) <= D / 2 - rho + tol)]
    return P


def zigzag_best(L: float, D: float, rho: float, M: int | None = None, nx: int = 12) -> np.ndarray:
    """The zig-zag strip with the most sites over the phases of the zig-zag and of the lattice."""
    gaps = (D - 2 * rho) / (_S3 * rho)
    m = int(math.floor(gaps + 1e-12)) + 1
    MM = M if M is not None else (m + 1 if (m - gaps) * _S3 <= MAX_SAVING else m)
    best = np.zeros((0, 2))
    for ph in range(max(MM - 1, 1)):
        for k in range(nx):
            P = zigzag_sites(L, D, rho, MM, ph, 2 * rho * k / nx)
            if len(P) > len(best):
                best = P
    return best


def zigzag_capacity(L: float, D: float, rho: float, nx: int = 12) -> int:
    return len(zigzag_best(L, D, rho, None, nx))


def zigzag_radius(L: float, D: float, n: int, r_lo: float, r_hi: float, steps: int = 60, nx: int = 8) -> float:
    """Largest radius in ``[r_lo, r_hi]`` (scanned on ``steps`` points, then bisected) whose strip holds ``n``."""
    grid = np.linspace(r_hi, r_lo, steps)
    prev = None
    for r in grid:
        if zigzag_capacity(L, D, float(r), nx) >= n:
            if prev is None:
                return float(r)
            lo, hi = float(r), float(prev)
            for _ in range(18):
                mid = 0.5 * (lo + hi)
                if zigzag_capacity(L, D, mid, nx) >= n:
                    lo = mid
                else:
                    hi = mid
            return lo
        prev = r
    return 0.0

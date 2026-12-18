"""Where are the published records weak?  Scores from the radii alone (no coordinates needed).

For a container ``K`` and radius ``r`` the centres live in the inner parallel body ``K_r`` and are ``2 r``
apart, so Oler's inequality bounds the number of circles:

    N_oler(r) = area(K_r) / (2 sqrt(3) r^2) + perimeter(K_r) / (4 r) + 1 .

The **defect** ``delta(n) = N_oler(r_n) - n >= 0`` counts the circles a record misses with respect to a
perfect hexagonal packing that also fits every wall. It is the container-specific law with area, perimeter
and corner terms: in units of circles it is comparable between ``n`` and between tables. Signals:

* ``mono``    : ``max_{m > n} r_m / r_n - 1 > 0``: removing circles from a larger record already beats it.
* ``flat``    : ``r_n = r_{n+1}``: the record is the next one with a hole in it.
* ``excess``  : ``delta(n)`` above a low quantile of the defect of the neighbouring ``n`` (same table),
                converted to a relative radius gain through ``d N_oler / d r``.
* ``chain``   : ``delta(n) - min_k (delta(n + k) + gamma k)``: what the removal of ``k`` circles from the
                record of ``n + k`` should give if a removed circle gives back ``1 - gamma`` of its area.
* ``aspect``  : for rectangles, defect per unit of the Oler perimeter term compared with the neighbouring
                aspect ratios at the same ``n`` range.
* ``lattice`` : ``r_env(n) / r_n - 1`` where ``r_env`` is the envelope of the strained-lattice constructions
                (:func:`rect_envelope`); positive = the record is below an explicit construction.

What they are worth (measured in December 2026 against our own campaigns): from the radii alone a logistic
model of these signals ranks cells only moderately (leave-one-table-out AUC 0.67 on the 1111 cells of a
campaign with n = 100..200, 0.63 out of sample for n > 200; the top fifth holds about twice the base rate of
beaten records). No published rectangle record is below the single-grain envelope, and a second grain with a rigid
interface (:func:`two_grain_envelope`) adds almost nothing. The strong signals are structural and come from
:mod:`circlepack.faults` and :mod:`circlepack.seeds`: the number of circles the exact fault strip misses at the
record radius (0: a better packing by arithmetic; 1: half of the cells fall to one 60 s unit) and the overlap
energy of the best constructive seed after a short relaxation.
"""
from __future__ import annotations

import csv
import json
import math
import os
from pathlib import Path

import numpy as np

__all__ = ["inner_body", "oler", "defect", "radius_for_defect", "load_references", "rect_envelope", "lattice_sites",
           "two_grain_envelope", "features"]

_S3 = math.sqrt(3.0)
_POLY = {"cpt": 5, "chx": 6, "chp": 7, "coc": 8, "cno": 9, "cdc": 10, "chd": 11, "cdd": 12, "ctd": 13, "crd": 14,
         "cpd": 15, "cxd": 16, "ced": 17}


def inner_body(table: str, r):
    """``(area, perimeter)`` of the set of admissible centres for radius ``r`` (Packomania scale of ``table``)."""
    r = np.asarray(r, float)
    if table.startswith("crc_") or table == "csq":
        h = 1.0 if table == "csq" else int(table[4:]) / 1000
        return (1 - 2 * r) * (h - 2 * r), 2 * (1 + h - 4 * r)
    if table == "crt":
        A, P, cot = 0.5, 2 + math.sqrt(2.0), 1 + 2 / math.tan(math.pi / 8)
        return A - P * r + cot * r * r, P - 2 * cot * r
    if table in _POLY:
        k = _POLY[table]
        A, P, cot = 0.5 * k * math.sin(2 * math.pi / k), 2 * k * math.sin(math.pi / k), k * math.tan(math.pi / k)
        return A - P * r + cot * r * r, P - 2 * cot * r
    if table == "cci":
        return math.pi * (1 - r) ** 2, 2 * math.pi * (1 - r)
    q = 1 - r
    if table == "ccq":
        al = np.arcsin(r / q)
        L = np.sqrt(q * q - r * r)
        return 0.5 * q * q * (math.pi / 2 - 2 * al) - r * (L - r), 2 * (L - r) + q * (math.pi / 2 - 2 * al)
    if table == "csc":
        be = np.arccos(r / q)
        return q * q * (be - np.sin(be) * np.cos(be)), 2 * q * be + 2 * q * np.sin(be)
    raise KeyError(table)


def oler(table: str, r):
    """Oler's upper bound on the number of circles of radius ``r``."""
    A, P = inner_body(table, r)
    r = np.asarray(r, float)
    return A / (2 * _S3 * r * r) + P / (4 * r) + 1


def defect(table: str, n, r):
    return oler(table, r) - np.asarray(n, float)


def radius_for_defect(table: str, n: float, d: float, r0: float) -> float:
    """Radius at which ``n`` circles have defect ``d`` (``oler`` decreases with ``r``)."""
    lo, hi = 0.5 * r0, 1.5 * r0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if oler(table, mid) - n > d:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# --------------------------------------------------------------------------- references
def load_references(cache: str | os.PathLike | None = None, manifest: str | os.PathLike | None = None,
                    big: str | os.PathLike | None = None) -> dict[str, dict[int, float]]:
    """``table -> {n: best published radius}`` from what is on this machine.

    ``cache``: directory of the downloaded Packomania tables (default: the records cache of
    ``circlepack records fetch``, see :func:`circlepack.records.cache_dir`). Optional extras, each the
    maximum with what is already there: ``manifest`` = a CSV with columns ``shelf, N, new_radius`` (claims
    published elsewhere), ``big`` = a JSON file ``{"table:n": radius}`` (the reference format of
    ``circlepack search``). Nothing is bundled with the package: without a cache the result is empty.
    """
    if cache is None:
        from .records import cache_dir
        cache = cache_dir()
    cache = Path(cache)
    R: dict[str, dict[int, float]] = {}
    for f in sorted(cache.glob("*.json")) if cache.is_dir() else []:
        d = json.loads(f.read_text())
        R[d["code"]] = {int(n): float(v) for n, v in d["radii"].items()}
    if manifest is not None and Path(manifest).exists():
        for row in csv.DictReader(Path(manifest).open()):
            t, n = row["shelf"], int(row["N"])
            if t in R and row["new_radius"]:
                R[t][n] = max(R[t].get(n, 0.0), float(row["new_radius"]))
    if big is not None and Path(big).exists():
        for k, v in json.loads(Path(big).read_text()).items():
            t, n = k.rsplit(":", 1)
            R.setdefault(t, {})[int(n)] = max(R.get(t, {}).get(int(n), 0.0), float(v))
    return R


# --------------------------------------------------------------------------- lattice constructions
def _solve(g, hi):
    """Largest ``r`` in ``(0, hi]`` with ``g(r) >= 0`` for decreasing vectorised ``g``."""
    lo = np.zeros_like(hi)
    hi = hi.copy()
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        ok = g(mid) >= 0
        lo = np.where(ok, mid, lo)
        hi = np.where(ok, hi, mid)
    return lo


def _lattice_table(L: float, D: float, nmax: int):
    """Exact strained lattices with rows along a side of length ``L``: arrays ``(count, radius, p, q, pattern)``.

    Pattern 0/1: rows of ``q`` and ``q - 1`` circles alternate (first row full / short), the full rows touch
    both end walls. Pattern 2: every row has ``q`` circles, alternately shifted by half a spacing.
    The radius is the largest with ``a >= 2 r``, diagonal neighbours ``>= 2 r`` and ``b >= r`` for the spacings
    ``a = (L - 2 r) / (q - 1)`` [``(q - 1/2)`` for pattern 2] and ``b = (D - 2 r) / (p - 1)``.
    """
    pm = int(2.2 * math.sqrt(nmax * D / L)) + 4
    qm = int(2.2 * math.sqrt(nmax * L / D)) + 4
    p, q, s = (x.ravel().astype(float) for x in np.meshgrid(np.arange(1, pm + 1), np.arange(2, qm + 1), [0, 1, 2],
                                                           indexing="ij"))
    cnt = np.where(s == 2, p * q, p * q - np.where(s == 0, np.floor(p / 2), np.ceil(p / 2)))
    den = np.where(s == 2, q - 0.5, q - 1.0)

    def g(r):
        a = (L - 2 * r) / den
        b = (D - 2 * r) / np.maximum(p - 1, 1)
        diag = np.where(p > 1, np.sqrt(a * a / 4 + b * b) - 2 * r, 1.0)
        second = np.where(p > 2, 2 * b - 2 * r, 1.0)             # rows j and j + 2 share their columns
        return np.minimum(np.minimum(np.minimum(a - 2 * r, diag), second), D - 2 * r)

    r = _solve(g, np.full(len(p), 0.5 * min(L, D)))
    ok = (cnt >= 1) & (cnt <= nmax + 4 * pm) & ~((p == 1) & (s != 0))
    return cnt[ok].astype(int), r[ok], p[ok].astype(int), q[ok].astype(int), s[ok].astype(int)


def lattice_sites(W: float, H: float, how: tuple, r: float) -> np.ndarray:
    """Centres of the construction ``how = (orientation, p, q, pattern, sites)`` of :func:`rect_envelope`."""
    o, p, q, s, _ = how
    L, D = (W, H) if o == 0 else (H, W)
    a = (L - 2 * r) / ((q - 0.5) if s == 2 else max(q - 1, 1))
    b = (D - 2 * r) / max(p - 1, 1)
    P = []
    for j in range(p):
        if s == 2:
            x = -L / 2 + r + (j % 2) * a / 2 + a * np.arange(q)
        else:
            full = (j % 2) == s
            x = -L / 2 + r + (0 if full else a / 2) + a * np.arange(q if full else q - 1)
        P.append(np.column_stack([x, np.full(len(x), -D / 2 + r + j * b if p > 1 else 0.0)]))
    P = np.vstack(P)
    return P if o == 0 else np.column_stack([-P[:, 1], P[:, 0]])


def rect_envelope(W: float, H: float, nmax: int) -> tuple[np.ndarray, list]:
    """``r_env[n]`` (index 0 unused): best strained single-grain lattice with at least ``n`` sites, rows along
    either side, and the construction ``(orientation, p, q, pattern, sites)`` that gives it."""
    best = np.zeros(nmax + 2)
    how: list = [None] * (nmax + 2)
    for o, (L, D) in enumerate(((W, H), (H, W))):
        cnt, r, p, q, s = _lattice_table(L, D, nmax)
        for i in np.argsort(-r):
            m = min(int(cnt[i]), nmax + 1)
            if r[i] > best[m]:
                best[m], how[m] = r[i], (o, int(p[i]), int(q[i]), int(s[i]), int(cnt[i]))
    for n in range(nmax, 0, -1):                       # surplus sites are simply removed
        if best[n + 1] > best[n]:
            best[n], how[n] = best[n + 1], how[n + 1]
    return best[:nmax + 1], how[:nmax + 1]


def two_grain_envelope(W: float, H: float, nmax: int, gap: float = 2.0) -> np.ndarray:
    """Envelope of two strained grains side by side along the long side, with different row counts.

    The grains have rows along x with ``p1`` and ``p2 = p1 +- 1, 2`` rows (or one of them has its rows along y);
    their facing columns are ``gap`` radii apart (2 is rigorous without interlocking). For every pair the
    radius solves ``length_1(r) + gap r + length_2(r) = W - 2 r`` by bisection, where the length of a grain
    with ``q`` columns is ``(q - 1) a(r)`` and ``a(r)`` the smallest admissible spacing at its row distance.
    This is the fixed-rectangle analogue of the free strip: the count is arithmetic in ``(p1, q1, p2, q2)``.
    """
    best = np.zeros(nmax + 2)
    pmax = int((H / (2 * math.sqrt(H / (nmax * 3.6)))) * 1.3) + 3

    def spacing(p, r, D):
        """Smallest in-row spacing of ``p`` rows across ``D`` at radius ``r`` (inf if they do not fit)."""
        b = (D - 2 * r) / np.maximum(p - 1, 1)
        a = np.where(b >= _S3 * r, 2 * r, 2 * np.sqrt(np.maximum(4 * r * r - b * b, 0.0)))
        a = np.where(p == 1, 2 * r, a)
        return np.where((b > r * 1.0) | (p == 1), a, np.inf)

    # evaluate capacity N(r) on a fine radius grid: for each r the best split is found by arithmetic
    grid = np.geomspace(math.sqrt(W * H / ((nmax + 8) * 2 * _S3)) * 0.9, min(0.25 * min(W, H), math.sqrt(W * H / 40)), 6000)
    cap = np.zeros(len(grid), int)
    for gi, r in enumerate(grid):
        Lr = W - 2 * r
        ps = np.arange(1, pmax + 1)
        a = spacing(ps, r, H)
        a = np.where(2 * r + (ps - 1) * (H - 2 * r) / np.maximum(ps - 1, 1) <= H + 1e-12, a, np.inf)
        okp = np.isfinite(a) & ((ps == 1) | ((H - 2 * r) / np.maximum(ps - 1, 1) >= r))
        a = np.where(okp, a, np.inf)
        # grain of p rows and q columns (alternating rows q, q-1 starting full): count and length
        top = 0
        cand = ps[np.isfinite(a)]
        if len(cand) == 0:
            continue
        cand = cand[-4:]                               # only the densest row counts matter
        for p1 in cand:
            a1 = a[p1 - 1]
            q1max = int(Lr / a1 + 1e-9) + 1
            single = p1 * q1max - p1 // 2
            if Lr - (q1max - 1) * a1 >= a1 / 2:        # room for the shifted rows to be full too
                single = p1 * q1max
            top = max(top, single)
            for p2 in cand:
                if p2 == p1:
                    continue
                a2 = a[p2 - 1]
                q1 = np.arange(1, q1max + 1)
                rest = Lr - (q1 - 1) * a1 - gap * r
                q2 = np.floor(rest / a2 + 1e-9).astype(int) + 1
                ok = rest >= 0
                if ok.any():
                    n12 = (p1 * q1 - p1 // 2 + p2 * q2 - p2 // 2)[ok]
                    top = max(top, int(n12.max()))
        cap[gi] = top
    for gi in range(len(grid)):                        # capacity is feasible for every smaller n
        m = min(cap[gi], nmax + 1)
        if grid[gi] > best[m]:
            best[m] = grid[gi]
    for n in range(nmax, 0, -1):
        best[n] = max(best[n], best[n + 1])
    return best[:nmax + 1]


# --------------------------------------------------------------------------- features
def _rolling_quantile(x: np.ndarray, w: int, q: float) -> np.ndarray:
    out = np.empty(len(x))
    for i in range(len(x)):
        out[i] = np.quantile(x[max(0, i - w):i + w + 1], q)
    return out


def features(table: str, radii: dict[int, float], *, window: int = 12, q: float = 0.25, gamma: float = 0.35,
             nmin: int = 30, envelope: np.ndarray | None = None) -> dict[int, dict]:
    """Per-``n`` weakness signals of one table (see the module docstring). Gains are relative radius gains."""
    ns = np.array(sorted(n for n in radii if n >= nmin))
    if len(ns) < 5:
        return {}
    r = np.array([radii[n] for n in ns])
    d = defect(table, ns, r)
    slope = -(oler(table, r * 1.0005) - oler(table, r / 1.0005)) / (0.001)       # -dN / dln r  (about 2 n)
    base = _rolling_quantile(d, window, q)
    med = _rolling_quantile(d, window, 0.5)
    out: dict[int, dict] = {}
    rmax_right = np.maximum.accumulate(r[::-1])[::-1]
    for i, n in enumerate(ns):
        f = dict(n=int(n), r=float(r[i]), defect=float(d[i]), base=float(base[i]))
        f["excess"] = float((d[i] - base[i]) / slope[i])
        f["excess_med"] = float((d[i] - med[i]) / slope[i])
        nxt = rmax_right[i + 1] if i + 1 < len(ns) else 0.0
        f["mono"] = float(max(nxt / r[i] - 1, 0.0))
        f["flat"] = bool(i + 1 < len(ns) and ns[i + 1] == n + 1 and abs(r[i + 1] / r[i] - 1) < 1e-9)
        # removal chain: the defect that k removed circles should leave
        j = np.arange(i + 1, min(i + 9, len(ns)))
        ch = d[j] + gamma * (ns[j] - n) if len(j) else np.array([np.inf])
        f["chain"] = float(max(d[i] - ch.min(), 0.0) / slope[i]) if len(j) else 0.0
        f["step"] = float((r[i] / r[i + 1] - 1) * 2 * n) if (i + 1 < len(ns) and ns[i + 1] == n + 1) else float("nan")
        if envelope is not None and n < len(envelope) and envelope[n] > 0:
            f["lattice"] = float(envelope[n] / r[i] - 1)
        out[int(n)] = f
    return out

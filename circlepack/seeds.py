"""Constructive starting points for the fixed-radius local search (:mod:`circlepack.localsearch`).

What the good packings look like (:func:`circlepack.structure.describe` on our best packings, n = 120..600): one hexagonal grain holds
85-90 % of the circles, its rows are parallel to a straight wall (never at a generic angle), it is *uniformly
strained* so that an integer number of rows spans the container, and there are **no vacancies**: the missing
density sits in the strain, in a small second grain and along the walls. Two strains occur in rectangles:

``T`` rows touching (``a = 2 r``), row distance ``b = (D - 2 r) / (p - 1) > sqrt(3) r``: the slack is across;
``S`` diagonals touching, ``b = (D - 2 r) / (p - 1) < sqrt(3) r`` and ``a = 2 sqrt(4 r^2 - b^2) > 2 r``: one
      more row than fits unstrained, paid with gaps inside the rows.

A third way to fit one more row costs less than ``S`` and is what the record-beating packings of crc_700 and
crc_800 use: glide faults along the close-packed lines, arranged as a zig-zag from wall to wall
(:mod:`circlepack.faults`, an exact construction; applies when the wasted fraction of a row is >= 0.577).

The seeds built here are therefore fault strips and strained lattices *at the target radius* (zero overlap
inside the grains) with the integer row counts that fit, completed to exactly ``n`` circles by a defect: surplus
sites are removed where the overlap energy is highest and then at the rim of the grain (never leaving a
vacancy in the bulk), missing circles are inserted in the largest holes or by compressing the rows next to
one wall, or come from a second grain. For circular walls there are also shells that follow the arc. Every
candidate is relaxed for a few L-BFGS iterations at the target radius and ranked by its overlap energy.

    seeds(table, n, r_t, rng, k)            -> list of (n, 2) centres, best first
    candidates(table, n, r_t, rng, ...)     -> the same with energies and names
    convert(X, c, n, r_t, rng)              -> a packing with another n (or another container) turned into a seed
    search(table, n, seed, ref, seconds)    -> (centres, info): one time-boxed unit (numpy anneal)
"""
from __future__ import annotations

import math
import time

import numpy as np
from scipy.spatial import cKDTree

from .containers import Container
from .localsearch import _polish, anneal, container_for, energies, relax_region
from .structure import same_structure

__all__ = ["hex_sites", "strained_rows", "remove_sites", "add_sites", "fix_count", "declash", "convert", "rect_lattices",
           "candidates", "seeds", "search", "search_unit", "baseline_search"]

_S3 = math.sqrt(3.0)


# --------------------------------------------------------------------------- lattices
def hex_sites(c: Container, origin, u, a: float, b: float, rho: float, tol: float = 1e-9) -> np.ndarray:
    """Sites ``origin + (i + (j mod 2) / 2) a u + j b v`` (``v`` = ``u`` turned by +90 degrees) whose circle of
    radius ``rho`` lies in the container."""
    u = np.asarray(u, float)
    v = np.array([-u[1], u[0]])
    origin = np.asarray(origin, float)
    lo, hi = c.bounding_box()
    ctr = 0.5 * (lo + hi) - origin
    rad = 0.5 * float(np.linalg.norm(hi - lo))
    j = np.arange(math.floor((ctr @ v - rad) / b), math.ceil((ctr @ v + rad) / b) + 1)
    i = np.arange(math.floor((ctr @ u - rad) / a) - 1, math.ceil((ctr @ u + rad) / a) + 1)
    I, J = (x.ravel() for x in np.meshgrid(i, j, indexing="ij"))
    P = origin + ((I + 0.5 * (J % 2)) * a)[:, None] * u + (J * b)[:, None] * v
    return P[c.clearance(P) >= rho - tol]


def strained_rows(D: float, rho: float, extra: int = 0) -> tuple[int, float, float, str]:
    """Rows across a gap ``D`` between parallel walls at radius ``rho``: ``(p, a, b, kind)``.

    ``extra = 0``: as many rows as fit unstrained, spread over the gap (kind ``T``, ``a = 2 rho``).
    ``extra = 1, 2``: more rows, the row distance shrinks and the rows stretch (kind ``S``).
    """
    p0 = int(math.floor((D - 2 * rho) / (_S3 * rho) + 1e-9)) + 1
    p = p0 + extra
    if p < 2:
        return 1, 2 * rho, _S3 * rho, "T"
    b = (D - 2 * rho) / (p - 1)
    if b >= _S3 * rho:
        return p, 2 * rho, b, "T"
    if b <= rho:                                   # rows closer than a radius: not a hexagonal strip any more
        return 0, 0.0, 0.0, "-"
    return p, 2.0 * math.sqrt(4 * rho * rho - b * b), b, "S"


def rect_lattices(W: float, H: float, rho: float, extras=(0, 1, 2)) -> list[dict]:
    """Strained lattices of a ``W x H`` rectangle centred at the origin, rows along x (``o = 0``) or y (``o = 1``).

    Each entry has the lattice (``origin, u, a, b``), its row count ``p``, kind and the number of sites
    ``m`` at radius ``rho``; ``shift`` tells which rows start at the wall.
    """
    out = []
    for o, (L, D) in enumerate(((W, H), (H, W))):
        for ex in extras:
            p, a, b, kind = strained_rows(D, rho, ex)
            if p < 1 or a > 2 * rho * 1.16:
                continue
            for shift in (0, 1):
                if o == 0:
                    org, u = np.array([-W / 2 + rho - shift * a / 2, -H / 2 + rho]), np.array([1.0, 0.0])
                else:
                    org, u = np.array([W / 2 - rho, -H / 2 + rho - shift * a / 2]), np.array([0.0, 1.0])
                out.append(dict(o=o, p=p, a=a, b=b, kind=kind, shift=shift, origin=org, u=u, L=L, D=D,
                                name=f"{'xy'[o]}{kind}{p}{'ab'[shift]}"))
    return out


# --------------------------------------------------------------------------- count repair
def _coordination(X: np.ndarray, rho: float) -> np.ndarray:
    P = cKDTree(X).query_pairs(2.0 * rho * 1.25, output_type="ndarray")
    return np.bincount(P.ravel(), minlength=len(X))


def remove_sites(X: np.ndarray, k: int, rho: float, c: Container, rng: np.random.Generator,
                 at: np.ndarray | None = None) -> np.ndarray:
    """Remove ``k`` sites: the highest overlap energy first; among sites without overlap those with the fewest
    neighbours (the rim of the grain, so that no vacancy is left in the bulk), close to ``at`` or to the
    previous removal (one compact defect)."""
    X = X.copy()
    last = at
    for _ in range(k):
        e = energies(X, rho, c)
        if e.max() > 1e-9:
            i = int(np.argmax(e))
        else:
            z = _coordination(X, rho).astype(float)
            z -= np.minimum(c.clearance(X) / rho, 3.0) * 1e-3          # ties: closest to a wall
            cand = np.flatnonzero(z <= z.min() + 0.5)
            if last is None:
                i = int(rng.choice(cand))
            else:
                i = int(cand[np.argmin(((X[cand] - last) ** 2).sum(1))])
        last = X[i].copy()
        X = np.delete(X, i, axis=0)
    return X


def add_sites(X: np.ndarray, k: int, rho: float, c: Container, rng: np.random.Generator,
              at: np.ndarray | None = None) -> np.ndarray:
    """Insert ``k`` circles in the largest holes, one at a time (ties and near-ties: closest to ``at``)."""
    lo, hi = c.bounding_box()
    step = 0.45 * rho
    G = np.array(np.meshgrid(np.arange(lo[0], hi[0], step), np.arange(lo[1], hi[1], step))).reshape(2, -1).T
    G = G + rng.uniform(-0.2, 0.2, 2) * step
    cl = c.clearance(G)
    G, cl = G[cl > 0.6 * rho], cl[cl > 0.6 * rho]
    d = cKDTree(X).query(G)[0] if len(X) else np.full(len(G), np.inf)
    new = []
    for _ in range(k):
        free = np.minimum(d - rho, cl)
        if at is None:
            q = int(np.argmax(free))
        else:
            top = np.flatnonzero(free >= free.max() - 0.08 * rho)
            q = int(top[np.argmin(((G[top] - at) ** 2).sum(1))])
        new.append(G[q].copy())
        d = np.minimum(d, np.linalg.norm(G - G[q], axis=1))
    return np.vstack([X] + [np.array(new)]) if new else X


def fix_count(X: np.ndarray, n: int, rho: float, c: Container, rng: np.random.Generator,
              at: np.ndarray | None = None) -> np.ndarray:
    if len(X) > n:
        return remove_sites(X, len(X) - n, rho, c, rng, at)
    if len(X) < n:
        return add_sites(X, n - len(X), rho, c, rng, at)
    return X


def convert(X: np.ndarray, c: Container, n: int, rho: float, rng: np.random.Generator,
            source: Container | None = None) -> np.ndarray:
    """Seed for ``(c, n)`` from a packing ``X`` with another number of circles and/or in another container
    ``source`` (mapped by the affine map between the bounding boxes, e.g. a neighbouring aspect ratio)."""
    X = np.asarray(X, float)
    if source is not None:
        (l0, h0), (l1, h1) = source.bounding_box(), c.bounding_box()
        X = l1 + (X - l0) / (h0 - l0) * (h1 - l1)
    X = X[c.clearance(X) > 0.3 * rho]
    return fix_count(X, n, rho, c, rng)


def declash(X: np.ndarray, rho: float, thr: float = 1.7) -> np.ndarray:
    """Drop one circle of every pair closer than ``thr * rho`` (the one with more such neighbours first)."""
    X = X.copy()
    while len(X) > 1:
        P = cKDTree(X).query_pairs(thr * rho, output_type="ndarray")
        if not len(P):
            break
        k = np.bincount(P.ravel(), minlength=len(X))
        X = np.delete(X, int(np.argmax(k)), axis=0)
    return X


def _zigzag_raw(c: Container, n: int, rho: float, rng: np.random.Generator) -> list[tuple[str, np.ndarray]]:
    """Strips with glide faults (:mod:`circlepack.faults`): the exact zig-zags with the most sites (all phases
    are tried: the count depends on where the faults meet the end walls) and flatter, approximate boundaries."""
    from .faults import MAX_SAVING, zigzag_sites

    lo, hi = c.bounding_box()
    W, H = hi - lo
    out = []
    for o, (L, D) in enumerate(((W, H), (H, W))):
        gaps = (D - 2 * rho) / (_S3 * rho)
        m = int(math.floor(gaps + 1e-12)) + 1
        if (m - gaps) * _S3 > MAX_SAVING or m < 3:
            continue
        M = m + 1
        found: list[tuple[int, str, np.ndarray]] = []
        x0s = (np.arange(6) + rng.random()) / 6 * 2 * rho
        exact = []
        for ph in range(M - 1):
            P = max((zigzag_sites(L, D, rho, M, ph, float(x0)) for x0 in x0s), key=len)
            exact.append((len(P), ph, P))
        exact.sort(key=lambda t: -t[0] + 0.5 * rng.random())
        for cnt, ph, P in exact[:8]:
            found.append((cnt, f"{'xy'[o]}Z{M}p{ph}", P))
        for adv, single in ((2.0, False), (2.0, True), (1.0, True)):
            per = max(int(round(adv * (M - 1))), 1)
            alt = []
            for ph in rng.permutation(per if not single else int(L / (2 * rho)) + 2 * M)[:10]:
                P = declash(zigzag_sites(L, D, rho, M, int(ph) - (2 * M if single else 0), float(x0s[0]),
                                         advance=adv, single=single), rho)
                alt.append((len(P), int(ph), P))
            alt.sort(key=lambda t: -t[0])
            for cnt, ph, P in alt[:3 if single and adv == 1.0 else 1]:
                found.append((cnt, f"{'xy'[o]}Z{M}{'s' if single else 'f'}{adv:g}p{ph}", P))
        for cnt, key, P in found:
            if o == 1:
                P = np.column_stack([-P[:, 1], P[:, 0]])
            if abs(cnt - n) <= max(M, 10):
                out.append((f"{key}{cnt - n:+d}", fix_count(P, n, rho, c, rng)))
    return out


def _compressed_rows(lat: dict, k: int, rho: float, side: int) -> np.ndarray | None:
    """Sites of a rectangle lattice with one more circle in each of the ``k`` rows next to one wall."""
    p, a, b, L, D = lat["p"], lat["a"], lat["b"], lat["L"], lat["D"]
    if not 0 < k <= p:
        return None
    rows = []
    order = range(p) if side == 0 else range(p - 1, -1, -1)
    chosen = set(list(order)[:k])
    for j in range(p):
        x0 = -L / 2 + rho + (((j + lat["shift"]) % 2) * a / 2)
        q = int(math.floor((L / 2 - rho - x0) / a + 1e-9)) + 1
        if j in chosen:
            x = np.linspace(-L / 2 + rho, L / 2 - rho, q + 1)
        else:
            x = x0 + a * np.arange(q)
        rows.append(np.column_stack([x, np.full(len(x), -D / 2 + rho + j * b)]))
    P = np.vstack(rows)
    return P if lat["o"] == 0 else np.column_stack([-P[:, 1], P[:, 0]])


# --------------------------------------------------------------------------- candidates per container
def _rect_raw(c: Container, n: int, rho: float, rng: np.random.Generator) -> list[tuple[str, np.ndarray]]:
    lo, hi = c.bounding_box()
    W, H = hi - lo
    out: list[tuple[str, np.ndarray]] = []
    lats = rect_lattices(W, H, rho)
    for lat in lats:
        lat["sites"] = hex_sites(c, lat["origin"], lat["u"], lat["a"], lat["b"], rho)
        lat["m"] = len(lat["sites"])
    lats.sort(key=lambda t: abs(t["m"] - n) + 0.3 * (t["m"] < n))
    for lat in lats[:8]:
        P, m = lat["sites"], lat["m"]
        end = np.array([hi[0], 0.0]) if lat["o"] == 0 else np.array([0.0, hi[1]])
        end = end * rng.choice([-1.0, 1.0])
        if abs(m - n) <= max(3 * lat["p"], 12):
            out.append((lat["name"] + f"{m - n:+d}", fix_count(P, n, rho, c, rng, end)))
        if 0 < n - m <= lat["p"]:
            Q = _compressed_rows(lat, n - m, rho, int(rng.integers(2)))
            if Q is not None and len(Q) == n:
                out.append((lat["name"] + f"{m - n:+d}c", Q))
        # one more column: the rows are compressed along their length, the surplus leaves at one end
        a2 = lat["a"] * (1 - 1.0 / max(2.0, (lat["L"] - 2 * rho) / lat["a"]))
        P2 = hex_sites(c, lat["origin"] + (lat["shift"] * (lat["a"] - a2) / 2) * lat["u"], lat["u"], a2, lat["b"], rho)
        if 0 <= len(P2) - n <= 2 * lat["p"]:
            out.append((lat["name"] + f"{len(P2) - n:+d}q", fix_count(P2, n, rho, c, rng, end)))
    # two grains: the best row lattice of each direction, split across the long side
    A = next((t for t in lats if t["o"] == 0), None)
    B = next((t for t in lats if t["o"] == 1), None)
    if A is not None and B is not None:
        for main, minor in ((A, B), (B, A)):
            for frac in (0.12, 0.25):
                t = lo[0] + (1 - frac) * W
                Pa = main["sites"][main["sites"][:, 0] <= t]
                Pb = minor["sites"][minor["sites"][:, 0] > t]
                if len(Pa) and len(Pb):
                    Pb = Pb[cKDTree(Pa).query(Pb)[0] > 1.75 * rho]
                P = np.vstack([Pa, Pb])
                if abs(len(P) - n) <= 2 * main["p"]:
                    out.append((f"2g{main['name']}|{minor['name']}@{frac}{len(P) - n:+d}",
                                fix_count(P, n, rho, c, rng, np.array([t, 0.0]))))
    return out


def _wall_lattices(c: Container, rho: float, rng: np.random.Generator, phases: int = 6):
    """Unstrained lattices at ``rho`` whose first row lies along a straight wall, for several phases."""
    for k in range(c.n_halfplanes):
        nrm = c.A[k]
        u = np.array([nrm[1], -nrm[0]])                    # u turned by +90 degrees = -nrm (inwards)
        base = nrm * (c.b[k] - rho)
        for s in (np.arange(phases) + rng.random()) / phases:
            yield f"w{k}", base + s * 2 * rho * u, u


def _shell_sites(c: Container, rho: float, shells: int, gap: float) -> np.ndarray:
    """Circles on arcs concentric with the circular wall (the first touches it), each arc filled evenly."""
    ctr, R = c.C[0], float(c.R[0])
    out = []
    for s in range(shells):
        Rs = R - rho - s * gap
        if Rs < 4 * rho:
            break
        ph = np.linspace(0, 2 * math.pi, 4000, endpoint=False)
        P = ctr + Rs * np.column_stack([np.cos(ph), np.sin(ph)])
        ok = c.clearance(P) >= rho - 1e-9
        if not ok.any():
            break
        if ok.all():
            m = int(math.floor(2 * math.pi / (2 * math.asin(rho / Rs))))
            t = 2 * math.pi * (np.arange(m) + 0.5 * (s % 2)) / m
        else:
            st = int(np.flatnonzero(ok & ~np.roll(ok, 1))[0])
            arc = ph[st] + np.array([0.0, ok.sum() * (ph[1] - ph[0])])
            dphi = 2 * math.asin(rho / Rs)
            m = int(math.floor((arc[1] - arc[0]) / dphi + 1e-9)) + 1
            t = np.linspace(arc[0], arc[1], m) if m > 1 else np.array([arc.mean()])
        out.append(ctr + Rs * np.column_stack([np.cos(t), np.sin(t)]))
    return np.vstack(out) if out else np.zeros((0, 2))


def _generic_raw(c: Container, n: int, rho: float, rng: np.random.Generator) -> list[tuple[str, np.ndarray]]:
    out: list[tuple[str, np.ndarray]] = []
    best: dict[str, tuple[int, np.ndarray, np.ndarray]] = {}
    second: dict[str, tuple[int, np.ndarray]] = {}
    for name, org, u in _wall_lattices(c, rho, rng, phases=12):
        P = hex_sites(c, org, u, 2 * rho, _S3 * rho, rho)
        if name not in best or len(P) > best[name][0]:
            if name in best:
                second[name] = best[name][:2]
            best[name] = (len(P), P, u, org)
        elif name not in second or len(P) > second[name][0]:
            second[name] = (len(P), P)
    for name, (m, P) in second.items():                    # another phase of the same lattice: another defect
        out.append((f"{name}'{m - n:+d}", fix_count(P, n, rho, c, rng)))
    for name, (m, P, u, org) in best.items():
        out.append((f"{name}{m - n:+d}", fix_count(P, n, rho, c, rng)))
        # the same lattice slightly compressed so that n sites fit: surplus removed by energy
        for eps in (0.01, 0.02):
            Q = hex_sites(c, org, u, 2 * rho * (1 - eps), _S3 * rho * (1 - eps), rho)
            if len(Q) >= n:
                out.append((f"{name}c{eps}{len(Q) - n:+d}", fix_count(Q, n, rho, c, rng)))
                break
    if c.n_disks == 1:
        R = float(c.R[0])
        for shells in (1, 2, 3):
            S = _shell_sites(c, rho, shells, _S3 * rho * 1.04)
            if not len(S):
                continue
            Rin = R - rho - (shells - 1) * _S3 * rho * 1.04
            for name, (m, P, u, org) in list(best.items())[:2]:
                core = P[np.linalg.norm(P - c.C[0], axis=1) < Rin - 1.75 * rho]
                Q = np.vstack([S, core])
                out.append((f"sh{shells}{name}{len(Q) - n:+d}", fix_count(Q, n, rho, c, rng)))
    if c.n_halfplanes >= 2 and c.n_disks == 0:
        # two grains meeting on the bisector of a corner, each with rows along its own wall
        names = list(best)
        for i in range(len(names)):
            for j in range(i + 1, len(names)):
                ni, nj = c.A[int(names[i][1:])], c.A[int(names[j][1:])]
                Pi = best[names[i]][1]
                Pj = best[names[j]][1]
                Pi = Pi[(c.b[int(names[i][1:])] - Pi @ ni) <= (c.b[int(names[j][1:])] - Pi @ nj)]
                Pj = Pj[(c.b[int(names[j][1:])] - Pj @ nj) < (c.b[int(names[i][1:])] - Pj @ ni)]
                if len(Pi) and len(Pj):
                    Pj = Pj[cKDTree(Pi).query(Pj)[0] > 1.75 * rho]
                Q = np.vstack([Pi, Pj])
                if abs(len(Q) - n) < 0.15 * n:
                    out.append((f"2g{names[i]}|{names[j]}{len(Q) - n:+d}", fix_count(Q, n, rho, c, rng)))
    return out


def candidates(table: str, n: int, r_t: float, rng: np.random.Generator, *, budget: float = 20.0,
               maxiter: int = 250, refine: int = 6, library: list | None = None,
               c: Container | None = None) -> list[dict]:
    """All constructive seeds of ``(table, n)`` at radius ``r_t``, relaxed and sorted by overlap energy.

    ``library``: optional packings ``(centres, source container or None)`` of neighbouring ``n`` or aspect
    ratios, converted with :func:`convert`. Returns dicts ``name, X, energy, X0`` (``X0`` before relaxing).
    """
    c = c or container_for(table)
    t0 = time.time()
    is_rect = c.n_disks == 0 and c.n_halfplanes == 4 and c.spec.get("type") in ("rectangle", "square")
    raw = _zigzag_raw(c, n, r_t, rng) + _rect_raw(c, n, r_t, rng) if is_rect else _generic_raw(c, n, r_t, rng)
    for q, (Y, src) in enumerate(library or []):
        raw.append((f"lib{q}", convert(Y, c, n, r_t, rng, src)))
    out = []
    for name, X0 in raw:
        if len(X0) != n:
            continue
        X, e = relax_region(X0, np.arange(n), r_t, c, maxiter=maxiter)
        out.append(dict(name=name, X=X, energy=float(e), X0=X0))
        if time.time() - t0 > budget and len(out) >= 3:
            break
    out.sort(key=lambda t: t["energy"])
    for t in out[:refine]:                                 # the leaders are relaxed further before the final ranking
        if t["energy"] > 1e-13:
            t["X"], e = relax_region(t["X"], np.arange(n), r_t, c, maxiter=4 * maxiter)
            t["energy"] = float(e)
    out.sort(key=lambda t: t["energy"])
    return out


def seeds(table: str, n: int, r_t: float, rng: np.random.Generator, k: int = 5, **kw) -> list[np.ndarray]:
    """The ``k`` best constructive starting points (centres relaxed at ``r_t``), lowest overlap energy first."""
    return [t["X"] for t in candidates(table, n, r_t, rng, **kw)[:k]]


def search(table: str, n: int, seed: int, ref: float, seconds: float, *, library: list | None = None,
           pick: str = "best", ratchet: bool = True) -> tuple[np.ndarray, dict]:
    """One time-boxed unit: constructive seed -> anneal -> polish.

    Same target radius and temperature draws as ``localsearch.search_unit``; only the start differs.
    ``pick``: ``"best"`` starts from the lowest-energy seed (the seed energy predicts the outcome: measured),
    ``"rank"`` sometimes from one of the next three if they are within a factor 1.5.
    ``ratchet``: when the target radius is reached before the time is over, polish, raise the target above the
    radius obtained and go on (the baseline stops there).
    ``info`` records the seed and how much of its structure survived (:func:`structure.same_structure`).
    """
    c = container_for(table)
    rng = np.random.default_rng(seed)
    t0 = time.time()
    rt = ref * (1 + 10 ** rng.uniform(-5, -3.3))
    C = candidates(table, n, rt, rng, budget=0.2 * seconds, library=library, c=c)
    j = 0
    if pick == "rank" and len(C) > 1:
        ok = [q for q in range(min(4, len(C))) if C[q]["energy"] <= 1.5 * C[0]["energy"] + 1e-7]
        w = np.array([2.0] + [1.0] * (len(ok) - 1))
        j = int(rng.choice(ok, p=w / w.sum()))
    s = C[j]
    temp = 0.0 if rng.random() < 0.5 else 10 ** rng.uniform(-5, -3)
    t_seed = time.time() - t0
    X, best, rbest, ratchets, tried, E = s["X"], None, 0.0, 0, 0, s["energy"]
    budget = seconds - 1.15 * t_seed
    t1 = time.time()
    stop = 1e-9 if ratchet else 1e-14                           # E = 1e-9: overlaps below 3e-5 r, a solved target
    polished = False
    st = dict(tried=0, accepted=0, sweeps=0)
    while True:
        left = budget - (time.time() - t1)
        if E >= 1e-9 or not ratchet:
            if left < 1.0 and tried:
                break
            t2 = time.time()
            X, E, st = anneal(X, rt, c, rng, max(1.0, left), temp=temp, stop=stop)
            tried += st["tried"]
            polished = False
            if temp == 0.0 and time.time() - t2 < 0.7 * left and E >= 1e-9:
                temp = 10 ** rng.uniform(-5, -3)                 # stuck at zero temperature: let it move
        if ratchet and E < 1e-9:
            Xp, r = _polish(X, c)
            polished = True
            if r > rbest:
                best, rbest = Xp, r
            if budget - (time.time() - t1) < 3.0:
                break
            X, rt = best, rbest * (1 + 10 ** rng.uniform(-4.6, -3.5))
            E = 1.0                                              # unknown at the new target
            ratchets += 1
        elif not ratchet:
            break
    if not polished or best is None:
        Xp, r = _polish(X, c)
        if r > rbest:
            best, rbest = Xp, r
    keep = same_structure(s["X"], best, rt, c)
    return best, dict(energy=E, stats=dict(st, tried=tried), seed=s["name"], seed_energy=s["energy"], seed_rank=j,
                      n_cand=len(C), t_seed=t_seed, top=[(t["name"], t["energy"]) for t in C[:4]], keep=keep, r=rbest,
                      ratchets=ratchets, rt=rt)


def search_unit(table: str, n: int, seed: int, ref: float, elite: list, seconds: float) -> dict:
    """Drop-in for :func:`circlepack.localsearch.search_unit` without the compiled engine: fresh units start
    from the constructive seeds, continuation units are those of the numpy local search."""
    from .localsearch import search_unit as base

    rng = np.random.default_rng(seed)
    if elite and rng.random() < (0.75 if len(elite) >= 3 else 0.3):
        out = base(table, n, seed, ref, elite, seconds)
        if out["mode"] == "cont":
            return out
    X, info = search(table, n, seed, ref, seconds)
    return dict(mode="seed:" + info["seed"], count=info["stats"]["tried"], sols=[(info["r"], X.tolist())],
                energy=info["energy"], stats=info["stats"])


def baseline_search(table: str, n: int, seed: int, ref: float, seconds: float) -> tuple[np.ndarray, dict]:
    """The fresh unit of ``localsearch.search_unit`` (same draws, same budget), instrumented like :func:`search`:
    it also reports how much of the structure of its lattice start survives."""
    from .search import lattice_start

    c = container_for(table)
    rng = np.random.default_rng(seed)
    t0 = time.time()
    rt = ref * (1 + 10 ** rng.uniform(-5, -3.3))
    S = []
    for _ in range(12):
        Y, _ = lattice_start(c, n, rng)
        Y, e = relax_region(Y, np.arange(n), rt, c, maxiter=250)
        S.append((e, Y))
        if time.time() - t0 > 0.25 * seconds:
            break
    e0, X0 = min(S, key=lambda t: t[0])
    temp = 0.0 if rng.random() < 0.5 else 10 ** rng.uniform(-5, -3)
    X, E, st = anneal(X0, rt, c, rng, max(1.0, seconds - 1.15 * (time.time() - t0)), temp=temp)
    X, r = _polish(X, c)
    return X, dict(energy=E, stats=st, seed="lattice_start", seed_energy=float(e0), seed_rank=0, n_cand=len(S),
                   keep=same_structure(X0, X, rt, c), r=r, ratchets=0, rt=rt)

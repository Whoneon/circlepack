"""Centres and radius to 40+ digits from the contact graph, with an exact feasibility proof.

Standard library + numpy/scipy only (no mpmath): numbers are Python integers scaled by a
power of ten (fixed point), square roots are ``math.isqrt`` (rounded down, error < 1 ulp),
proofs use ``fractions.Fraction`` / integer arithmetic only.

Pipeline of :func:`refine`
1. double precision: :func:`circlepack.fastpolish.polish_fast`, then the contact graph =
   constraints closed within ``contact_tol * r``; circles without contacts are rattlers and
   are moved to the middle of their cage (:func:`circlepack.fastpolish.centre_rattlers`).
2. extended precision: (Gauss-)Newton on ``s_k(X, r) = 0`` over the contact graph with the
   Jacobian factorised once in double precision and the residuals evaluated in fixed point
   with ``digits + 20`` decimals (iterative refinement: each sweep gains ~10 digits).
   Hyperstatic graphs (more contacts than unknowns, the rule in hexagonal grains) are solved
   in the least-squares sense; if the residual does not go to zero the listed contacts are
   not exactly compatible (``consistent = False``) and the result says at which level.
3. proof: the centres are rounded to ``digits`` decimals (exact rationals from here on) and
   the *exact feasible radius of these rational centres* is computed rounded down. That
   radius is feasible by construction and :func:`certify` re-checks it independently:
       pairs        |x_i - x_j|^2 >= (2r)^2                         (integers, no roots)
       half-planes  b_lo - max(a . x) >= r   with a, b enclosed in rational intervals
       disks        R - r >= 0  and  |x - c|^2 <= (R - r)^2
4. existence (square, non-singular contact graphs only): a Newton-Kantorovich / Krawczyk
   bound (:func:`existence_certificate`) that an exact solution of the contact equations
   lies within ``rho`` of the refined point and that no other constraint is violated there.

Irrational walls. Rectangles, squares, quadrants, semicircles and disks have rational
primitives. Unit normals of other polygons are irrational: for polygons given by rational
vertices (triangles: ``1/sqrt(2)`` ...) the normal is ``a / |a|`` with the root enclosed by
``isqrt``; for regular polygons the *ideal* polygon is used (normal ``j`` at angle
``-pi/2 + 2 pi j / k`` for the default orientation, apothem ``R cos(pi/k)``), with ``pi``
from Machin's formula and ``sin, cos`` from Taylor sums in exact rationals with explicit
remainders. Every wall coefficient is therefore a rational interval of width ``< 10^-(P+5)``
that provably contains the true value, and the proof uses the unfavourable end.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.sparse import identity
from scipy.sparse.linalg import splu

from .containers import Container
from .fastpolish import _matrix, _on_list, centre_rattlers, near_constraints, polish_fast
from .verify import exact_primitives

__all__ = ["refine", "certify", "write_pck", "read_pck", "RefineResult", "exact_walls", "existence_certificate",
           "refine_file", "add_parser"]


# ----------------------------------------------------------------------------- exact numbers
def _pi_bounds(P: int) -> tuple[Fraction, Fraction]:
    """Rational ``lo < pi < hi`` with ``hi - lo < 10^-P`` (Machin, alternating series bounds)."""
    def atan_inv(q: int, tol: Fraction):
        lo = hi = Fraction(0)
        k = 0
        s = Fraction(0)
        while True:
            t = Fraction(1, (2 * k + 1) * q ** (2 * k + 1))
            s = s + t if k % 2 == 0 else s - t
            if k % 2 == 0:
                hi = s
            else:
                lo = s
            if t < tol and k >= 1:
                return (lo, hi) if lo < hi else (hi, lo)
            k += 1
    tol = Fraction(1, 10 ** (P + 4))
    a_lo, a_hi = atan_inv(5, tol)
    b_lo, b_hi = atan_inv(239, tol)
    return _outward(16 * a_lo - 4 * b_hi, 16 * a_hi - 4 * b_lo, P + 3)


def _outward(lo: Fraction, hi: Fraction, Q: int):
    """The interval rounded outward to denominators ``10^Q`` (keeps later arithmetic small)."""
    S = 10 ** Q
    return Fraction(math.floor(lo * S), S), Fraction(math.ceil(hi * S), S)


def _round_frac(x: Fraction, P: int) -> Fraction:
    return Fraction(round(x * 10 ** P), 10 ** P)


def _sincos_bounds(t_lo: Fraction, t_hi: Fraction, P: int):
    """Rational enclosures of ``sin t`` and ``cos t`` for ``t`` in ``[t_lo, t_hi]``."""
    Q = P + 8
    t = _round_frac((t_lo + t_hi) / 2, Q)
    half = max(abs(t - t_lo), abs(t_hi - t))          # |sin'|, |cos'| <= 1
    tol = Fraction(1, 10 ** Q)
    sn = cs = Fraction(0)
    term = Fraction(1)                                # t^k / k!
    k = 0
    while True:
        if k % 2 == 0:
            cs += term if (k // 2) % 2 == 0 else -term
        else:
            sn += term if (k // 2) % 2 == 0 else -term
        k += 1
        term = term * t / k
        if abs(term) < tol and k > 2 * abs(t) + 2:    # terms now decrease by more than half
            break
    err = 2 * abs(term) + half                        # geometric tail + argument width
    return _outward(sn - err, sn + err, Q), _outward(cs - err, cs + err, Q)


def _inv_sqrt_bounds(q: Fraction, P: int):
    """Rational ``lo <= 1/sqrt(q) <= hi`` with ``hi - lo = 10^-(P+8)``."""
    S = 10 ** (P + 8)
    v = math.isqrt(S * S * q.denominator // q.numerator)
    return Fraction(v, S), Fraction(v + 1, S)


def _fr(v) -> Fraction:
    """A float read as the decimal number it prints as (``0.3 -> 3/10``), not as its binary value."""
    return Fraction(repr(float(v)))


def _spec_primitives(spec: dict):
    """As :func:`circlepack.verify.exact_primitives` but with decimal reading of the spec numbers."""
    def conv(o):
        if isinstance(o, dict):
            return {k: conv(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [conv(v) for v in o]
        return _fr(o) if isinstance(o, float) else o
    return exact_primitives(conv(spec))


@dataclass
class ExactWalls:
    """Container primitives as rational intervals: ``a . x <= b`` (unit ``a``) and exact disks."""
    hp: list            # (ax_lo, ax_hi, ay_lo, ay_hi, b_lo, b_hi)
    disks: list         # (cx, cy, R) Fractions
    note: str

    def clearance_lower(self, x: Fraction, y: Fraction, k: int) -> Fraction:
        """Rigorous lower bound of ``b - a . x`` for half-plane ``k``."""
        ax0, ax1, ay0, ay1, b0, _ = self.hp[k]
        return b0 - max(ax0 * x, ax1 * x) - max(ay0 * y, ay1 * y)


def exact_walls(container: Container, P: int = 60) -> ExactWalls:
    """Rational-interval model of the container (see the module docstring)."""
    spec = container.spec or {}
    t = spec.get("type")
    hp, disks = [], []
    if t == "regular_polygon":
        k = int(spec["k"])
        R = _fr(spec.get("circumradius", 1.0))
        rot = spec.get("rotation")
        default = -math.pi / 2 - math.pi / k
        pi_lo, pi_hi = _pi_bounds(P + 10)
        (_, _), (c_lo, c_hi) = _sincos_bounds(pi_lo / k, pi_hi / k, P)
        b_lo, b_hi = R * c_lo, R * c_hi
        ideal = rot is None or abs(rot - default) < 1e-12
        for j in range(k):
            if ideal:                                  # normal angle -pi/2 + 2 pi j / k
                f = Fraction(2 * j, k) - Fraction(1, 2)
                lo, hi = (f * pi_lo, f * pi_hi) if f >= 0 else (f * pi_hi, f * pi_lo)
            else:                                      # the stored rotation taken as an exact number
                f = Fraction(2 * j + 1, k)
                lo, hi = Fraction(rot) + f * pi_lo, Fraction(rot) + f * pi_hi
            (s_lo, s_hi), (cc_lo, cc_hi) = _sincos_bounds(lo, hi, P)
            hp.append((cc_lo, cc_hi, s_lo, s_hi, b_lo, b_hi))
        note = (f"ideal regular {k}-gon, circumradius {R}, "
                + ("edge 0 at the bottom (normal angles -pi/2 + 2 pi j/k)" if ideal else "stored rotation taken exactly")
                + f"; unit normals and apothem enclosed in rational intervals of width < 1e-{P}")
    else:
        ex = _spec_primitives(spec)
        if ex is None:
            ex = ([(_fr(a[0]), _fr(a[1]), _fr(b)) for a, b in zip(container.A, container.b)],
                  [(_fr(q[0]), _fr(q[1]), _fr(R)) for q, R in zip(container.C, container.R)])
            note = "stored float primitives read as decimal numbers"
        else:
            note = "rational primitives from the container spec (floats read as their shortest decimal: 0.3 = 3/10)"
        irr = False
        for a1, a2, b in ex[0]:
            q = a1 * a1 + a2 * a2
            rt = math.isqrt(q.numerator * q.denominator)
            if rt * rt == q.numerator * q.denominator:       # |a| rational: exact
                na = Fraction(rt, q.denominator)
                hp.append((a1 / na, a1 / na, a2 / na, a2 / na, b / na, b / na))
            else:
                irr = True
                u0, u1 = _inv_sqrt_bounds(q, P)
                e = lambda v: (min(v * u0, v * u1), max(v * u0, v * u1))
                hp.append((*e(a1), *e(a2), *e(b)))
        disks = list(ex[1])
        if irr:
            note += f"; irrational unit normals enclosed in rational intervals of width < 1e-{P}"
    # the model must describe the same container as the float primitives
    for kk, h in enumerate(hp):
        got = (float(h[0]), float(h[2]), float(h[4]))
        want = (container.A[kk, 0], container.A[kk, 1], container.b[kk])
        if max(abs(g - w) for g, w in zip(got, want)) > 1e-9:
            raise ValueError(f"exact wall {kk} does not match the float container: {got} vs {want}")
    return ExactWalls(hp, disks, note)


# ----------------------------------------------------------------------------- exact checks
def _to_scaled(v, D: int) -> int:
    """Decimal string / int / Fraction -> integer at scale 10^D (must be exact)."""
    f = Fraction(v) if not isinstance(v, Fraction) else v
    q = f * 10 ** D
    if q.denominator != 1:
        raise ValueError(f"{v!r} has more than {D} decimals")
    return q.numerator


def _dec(v: int, D: int) -> str:
    sign = "-" if v < 0 else ""
    v = abs(v)
    return f"{sign}{v // 10 ** D}.{v % 10 ** D:0{D}d}"


def certify(centres, r, container: Container, walls: ExactWalls | None = None, digits: int | None = None):
    """Exact proof that disks of radius ``r`` at ``centres`` (decimal strings) form a packing.

    Integer / rational arithmetic only; irrational walls through :func:`exact_walls`.
    Returns ``(ok, report)``; ``report["failures"]`` lists up to 20 violated constraints.
    """
    if digits is None:
        digits = max(len(str(v).split(".")[1]) if "." in str(v) else 0
                     for v in [r] + [c for p in centres for c in p])
    D = digits
    walls = walls or exact_walls(container, D + 20)
    S = 10 ** D
    P = [(_to_scaled(x, D), _to_scaled(y, D)) for x, y in centres]
    R = _to_scaled(r, D)
    fails = []
    four = 4 * R * R
    n = len(P)
    order = sorted(range(n), key=lambda i: P[i][0])        # sweep on x: exact pruning |dx| >= 2r
    for a in range(n):
        i = order[a]
        xi, yi = P[i]
        for b in range(a + 1, n):
            j = order[b]
            dx = P[j][0] - xi
            if dx >= 2 * R and dx * dx >= four:
                break
            dy = P[j][1] - yi
            if dx * dx + dy * dy < four:
                fails.append(("pair", min(i, j), max(i, j)))
    rF = Fraction(R, S)
    for i, (x, y) in enumerate(P):
        xf, yf = Fraction(x, S), Fraction(y, S)
        for k in range(len(walls.hp)):
            if walls.clearance_lower(xf, yf, k) < rF:
                fails.append(("halfplane", i, k))
        for k, (cx, cy, RR) in enumerate(walls.disks):
            m = RR - rF
            if m < 0 or (xf - cx) ** 2 + (yf - cy) ** 2 > m * m:
                fails.append(("disk", i, k))
    ok = R > 0 and not fails
    return ok, dict(n=n, digits=D, walls=walls.note, n_failures=len(fails), failures=fails[:20])


def _exact_feasible_radius(P, D: int, walls: ExactWalls) -> int:
    """Largest ``R`` (integer at scale 10^D, rounded down) for which the scaled centres ``P`` are a packing."""
    S = 10 ** D
    n = len(P)
    best2 = None                                           # smallest squared distance (exact)
    order = sorted(range(n), key=lambda i: P[i][0])
    for a in range(n):
        xi, yi = P[order[a]]
        for b in range(a + 1, n):
            xj, yj = P[order[b]]
            dx = xj - xi
            if best2 is not None and dx * dx >= best2:
                break
            d2 = dx * dx + (yj - yi) ** 2
            if best2 is None or d2 < best2:
                best2 = d2
    R = math.isqrt(best2) // 2 if best2 is not None else None
    for x, y in P:
        xf, yf = Fraction(x, S), Fraction(y, S)
        for k in range(len(walls.hp)):
            v = math.floor(walls.clearance_lower(xf, yf, k) * S)
            R = v if R is None else min(R, v)
        for cx, cy, RR in walls.disks:
            q = (xf - cx) ** 2 + (yf - cy) ** 2            # R - sqrt(q), sqrt rounded up
            sq = math.isqrt(q.numerator * S * S // q.denominator) + 1
            v = math.floor(RR * S) - sq
            R = v if R is None else min(R, v)
    return R


# ----------------------------------------------------------------------------- refinement
@dataclass
class RefineResult:
    centres: list                    # [(x, y)] decimal strings, ``digits`` decimals
    r: str                           # certified feasible radius of exactly these centres (rounded down)
    r_newton: str                    # radius solving the contact equations (before rounding the centres)
    digits: int
    certified: bool                  # exact rational proof passed for (centres, r)
    consistent: bool                 # the contact equations were solved to ~10^-digits
    residual: float                  # largest contact residual left, units of r
    agree_digits: float              # -log10(|r_newton - r| / r)
    n: int
    n_contacts: int
    n_unknowns: int
    rattlers: list
    rattler_clearance: float         # smallest slack of a rattler, units of r
    newton_sweeps: int
    walls: str
    near_contacts_dropped: int = 0   # listed within contact_tol but not closed at the refined point
    contact_tol: float = 0.0         # tolerance (units of r) that defined the contact graph (0: an LP basis)
    zoom_rounds: int = 0             # extended-precision LP rounds that were needed to find the basis
    contacts: tuple = field(repr=False, default=())
    lam: np.ndarray | None = field(repr=False, default=None)
    existence: dict | None = None
    X: np.ndarray | None = field(repr=False, default=None)   # the refined centres rounded to double
    report: dict = field(default_factory=dict)


def _hp_scaled(walls: ExactWalls, S: int):
    out = []
    for ax0, ax1, ay0, ay1, b0, b1 in walls.hp:
        out.append((round((ax0 + ax1) / 2 * S), round((ay0 + ay1) / 2 * S), round((b0 + b1) / 2 * S)))
    return out


def _residuals(xs, ys, rS, kind, I, J, hpS, dkS, S):
    """Contact slacks as integers at scale ``S`` (fixed point, roots rounded down)."""
    out = []
    for k, i, j in zip(kind, I, J):
        if k == 0:
            dx, dy = xs[i] - xs[j], ys[i] - ys[j]
            out.append(math.isqrt(dx * dx + dy * dy) - 2 * rS)
        elif k == 1:
            a, b, c = hpS[j]
            out.append(c - (a * xs[i] + b * ys[i]) // S - rS)
        else:
            cx, cy, RR = dkS[j]
            dx, dy = xs[i] - cx, ys[i] - cy
            out.append(RR - math.isqrt(dx * dx + dy * dy) - rS)
    return out


def _solve_contacts(X, r, c, kind, I, J, walls, digits, max_sweeps, greedy, cols=None, start=None):
    """Extended-precision (Gauss-)Newton on one contact list. Returns a dict (see :func:`refine`)."""
    n = len(X)
    P = digits + 20
    S = 10 ** P
    hpS = _hp_scaled(walls, S)
    dkS = [(round(cx * S), round(cy * S), round(RR * S)) for cx, cy, RR in walls.disks]
    if start is None:
        start = ([int(Fraction(float(v)) * S) for v in X[:, 0]], [int(Fraction(float(v)) * S) for v in X[:, 1]],
                 int(Fraction(r) * S))
    xs, ys, rS = list(start[0]), list(start[1]), start[2]
    target = 10.0 ** (-(digits + 8))
    dropped = 0
    lam = None
    A = None
    consistent, res, sweeps, regularised = False, np.inf, 0, False
    U = cols
    nr = np.unique(np.concatenate([I, J[kind == 0]]))
    N, m = (2 * len(nr) + 1 if cols is None else len(cols)), len(kind)
    for _round in range(60):
        nr = np.unique(np.concatenate([I, J[kind == 0]]))
        if cols is None:                 # unknowns: both coordinates of every circle on the list, and r
            U = np.concatenate([np.repeat(2 * nr, 2) + np.tile([0, 1], len(nr)), [2 * n]])
        N, m = len(U), len(kind)
        if m < N:
            break
        s0, W0 = _on_list(X, r, c, kind, I, J)
        A = _matrix(n, kind, I, J, W0, None, with_r=True)[:, U].tocsc()
        AT = A.T.tocsr()
        kl, Il, Jl = kind.tolist(), I.tolist(), J.tolist()
        sv = None
        for eps in (0.0, 1e-9):
            # eps > 0: rank-deficient graphs (rows that can shear, symmetric flexes): the
            # regularised normal equations give the nearby solution of smallest displacement
            regularised = False
            try:
                if m == N and eps == 0.0:
                    lu = splu(A)
                    solve = lu.solve
                else:
                    M = (AT @ A).tocsc()
                    if eps:
                        M = (M + eps * float(M.diagonal().max()) * identity(N, format="csc")).tocsc()
                        regularised = True
                    lu2 = splu(M, permc_spec="MMD_AT_PLUS_A")
                    solve = lambda v, lu2=lu2: lu2.solve(AT @ v)          # noqa: E731
            except RuntimeError:
                continue
            xs, ys, rS = list(start[0]), list(start[1]), start[2]
            hist = []
            for sweeps in range(1, max_sweeps + 1):
                sv = _residuals(xs, ys, rS, kl, Il, Jl, hpS, dkS, S)
                res = max(abs(v) for v in sv) / S
                hist.append(res)
                if res <= target:
                    consistent = True
                    break
                if len(hist) >= 4 and res > 0.5 * hist[-3]:       # stagnation: incompatible contacts
                    break
                dz = solve(np.array([v / S for v in sv]))
                if not np.all(np.isfinite(dz)) or np.abs(dz).max() > 0.1 * r:
                    break
                for q, g in enumerate(U[:-1].tolist()):
                    if g % 2 == 0:
                        xs[g // 2] += round(Fraction(float(dz[q])) * S)
                    else:
                        ys[g // 2] += round(Fraction(float(dz[q])) * S)
                rS += round(Fraction(float(dz[-1])) * S)
            if consistent:
                break
        if consistent or sv is None or m == N or not greedy or cols is not None:
            break
        # Last resort: the listed contacts are not exactly compatible, so some are only
        # near-contacts. In the least-squares compromise they are the rows left open the most:
        # drop them (never below a square system) and solve again.
        g = np.array([v / S for v in sv])
        top = float(g.max())
        if top <= 0:
            break
        drop = np.flatnonzero(g > 0.25 * top)
        drop = drop[np.argsort(-g[drop])][: m - N] if len(drop) > m - N else drop
        if len(drop) == 0:
            break
        keep = np.ones(m, bool)
        keep[drop] = False
        kind, I, J = kind[keep], I[keep], J[keep]
        dropped += len(drop)
    if consistent and m == N and not regularised:
        e = np.zeros(N)
        e[-1] = 1.0
        lam = lu.solve(e, trans="T")
    if not consistent:
        xs, ys, rS = list(start[0]), list(start[1]), start[2]     # keep the double-precision point
    # ---- round the centres; exact feasible radius of the rounded centres (rounded down)
    cut = 10 ** (P - digits)
    PD = [((x + cut // 2) // cut, (y + cut // 2) // cut) for x, y in zip(xs, ys)]
    RD = _exact_feasible_radius(PD, digits, walls)
    r_newton = Fraction(rS, S)
    agree = float(abs(r_newton - Fraction(RD, 10 ** digits)) / r_newton)
    return dict(xs=xs, ys=ys, rS=rS, S=S, PD=PD, RD=RD, consistent=consistent, res=res, sweeps=sweeps,
                regularised=regularised, dropped=dropped, lam=lam, kind=kind, I=I, J=J, nr=nr, m=m, N=N, A=A, U=U,
                agree=-math.log10(agree) if agree > 0 else float(digits), hpS=hpS, dkS=dkS, cut=cut)


def _zoom(X, r, c, walls, digits, max_sweeps, cand, rounds: int = 12):
    """Find the exact optimal basis by LPs on extended-precision slacks (LP iterative refinement).

    At a degenerate vertex the double-precision LP cannot tell which of the contacts closed
    within ``1e-13 r`` form the optimal basis: at 40 digits some turn out violated by
    ``1e-17 .. 1e-25``. Here the tangent LP is rebuilt around the extended-precision point with
    the slacks evaluated in fixed point and the trust region shrunk to the size of the
    violation, so that double precision resolves them; its basis is solved again in extended
    precision, until no constraint is violated and the LP predicts no gain at the target
    precision. Returns the last candidate (``optimal = True`` if that state was reached).
    """
    from .fastpolish import WarmLP
    from .slp import RowInfo, _reach

    n = len(X)
    S = cand["S"]
    kind, I, J, s, W = near_constraints(X, r, c, 1e-8 * r)
    A = _matrix(n, kind, I, J, W, None, with_r=True).tocsr()
    kl, Il, Jl = kind.tolist(), I.tolist(), J.tolist()
    lp = WarmLP(n, 2.0)
    target = 10.0 ** (-(digits + 6))
    cand["zoom_rounds"] = 0
    for rnd in range(rounds):
        sv = _residuals(cand["xs"], cand["ys"], cand["rS"], kl, Il, Jl, cand["hpS"], cand["dkS"], S)
        sf = np.array([v / S for v in sv])
        viol = max(0.0, -float(sf.min()))
        delta = max(1e4 * viol, 1e3 * target)
        ok = False
        for _attempt in range(25):
            sel = sf < _reach(delta, 2.0)
            rows = RowInfo(kind[sel], I[sel], J[sel], np.zeros(int(sel.sum())))
            res = lp.solve(A[sel], sf[sel], delta, rows)
            if res.status == 0 and res.row_nb is not None:
                cols = np.flatnonzero(res.col_basic)
                ok = (len(cols) > 0 and cols[-1] == 2 * n and int(res.row_nb.sum()) == len(cols)
                      and res.box <= 1e-9 and abs(res.x[-1]) < 2.0 * (1 - 1e-9))
            if ok or res.row_nb is None:
                break
            delta *= 100.0                 # the box, not the contacts, limited the LP: look further
        if not ok:
            break
        if viol <= target and res.x[-1] * delta <= target:
            cand["optimal"] = True
            break
        # start from the LP solution around the extended-precision point: the coordinates the
        # basis leaves out (non-basic columns) keep exactly the value the LP gave them
        sh = [round(Fraction(float(v) * delta) * S) for v in res.x]
        st = ([x + sh[2 * i] for i, x in enumerate(cand["xs"])], [y + sh[2 * i + 1] for i, y in enumerate(cand["ys"])],
              cand["rS"] + sh[-1])
        new = _solve_contacts(X, r, c, kind[sel][res.row_nb], I[sel][res.row_nb], J[sel][res.row_nb],
                              walls, digits, max_sweeps, False, cols, start=st)
        if not new["consistent"]:
            break
        new.update(rat=cand["rat"], rclear=cand["rclear"], tol=0.0, X0=X, zoom_rounds=rnd + 1)
        cand = new
    return cand


def refine(X: np.ndarray, container: Container, digits: int = 40, *, polish: bool = True,
           contact_tols: tuple = (1e-10, 1e-12, 1e-13, 1e-14), max_sweeps: int = 30,
           existence: bool = True, zoom: bool = True) -> RefineResult:
    """Refine a packing to ``digits`` decimals and prove it feasible (see the module docstring).

    ``X``: centres near a local maximum (they are polished first unless ``polish=False``).
    The contact graph is read from the double-precision point as the constraints closed within
    ``tol * r``; ``contact_tols`` are tried in turn until the contact equations are solved to
    the target precision *and* the solution is feasible to that precision (a loose tolerance
    may include near-contacts that are really open, a tight one may miss contacts); if none
    qualifies, the optimal basis is searched by LPs on extended-precision slacks (``zoom``,
    :func:`_zoom`); failing that too, the candidate with the largest certified radius is
    returned and ``consistent`` / ``agree_digits`` say how far it got.
    The certified radius ``result.r`` is exact for the rounded centres ``result.centres``;
    ``result.r_newton`` solves the contact equations and exceeds it by about ``10^-digits``.
    """
    from .energy import feasible_radius

    c = container
    X = np.array(X, dtype=float)
    n = len(X)
    info = {}
    if polish:
        X, r, info = polish_fast(X, c)
    r = feasible_radius(X, c)
    walls = exact_walls(c, digits + 20)
    best = None
    plans = [(t, False) for t in contact_tols] + [(contact_tols[0], True)]
    if info.get("kkt") and info.get("basis") is not None and info["basis"][3] is not None:
        plans.append(("basis", False))   # the optimal LP basis of the polish: square and non-singular
    for tol, greedy in plans:
        cols = None
        if tol == "basis":
            kind, I, J, cols = info["basis"]
            tol = 0.0
        else:
            kind, I, J, s, W = near_constraints(X, r, c, tol * r)
            while len(kind):             # a circle with a single contact carries no force: it is a rattler
                cnt = np.bincount(np.concatenate([I, J[kind == 0]]), minlength=n)
                lone = (cnt[I] < 2) | ((kind == 0) & (cnt[np.where(kind == 0, J, 0)] < 2))
                if not lone.any():
                    break
                kind, I, J = kind[~lone], I[~lone], J[~lone]
        nr = np.unique(np.concatenate([I, J[kind == 0]]))
        rat = np.setdiff1d(np.arange(n), nr)
        Xc, rclear = X, np.inf
        if len(rat):
            Xc, cl = centre_rattlers(X, r, c, rat)
            rclear = float(cl.min()) / r
        cand = _solve_contacts(Xc, r, c, kind, I, J, walls, digits, max_sweeps, greedy, cols)
        cand.update(rat=rat, rclear=rclear, tol=tol, X0=Xc)
        good = cand["consistent"] and cand["agree"] >= digits - 4
        if best is None or good or cand["RD"] > best["RD"]:
            best = cand
        if good:
            break
    if zoom and not (best["consistent"] and best["agree"] >= digits - 4):
        z = _zoom(best["X0"], r, c, walls, digits, max_sweeps, best)
        if (z["consistent"] and z["agree"] >= digits - 4) or z["RD"] > best["RD"]:
            best = z
    q = best
    centres = [(_dec(x, digits), _dec(y, digits)) for x, y in q["PD"]]
    r_str = _dec(q["RD"], digits)
    ok, rep = certify(centres, r_str, c, walls, digits)
    S = q["S"]
    kind, I, J, nr, m, N = q["kind"], q["I"], q["J"], q["nr"], q["m"], q["N"]
    note = walls.note + ("; rank-deficient contact graph: regularised solve" if q["regularised"] and q["consistent"] else "")
    out = RefineResult(centres=centres, r=r_str, r_newton=_dec(q["rS"] // q["cut"], digits), digits=digits,
                       certified=ok, consistent=q["consistent"],
                       residual=float(q["res"]) / r if np.isfinite(q["res"]) else np.inf, agree_digits=q["agree"],
                       n=n, n_contacts=m, n_unknowns=N, rattlers=q["rat"].tolist(), rattler_clearance=q["rclear"],
                       newton_sweeps=q["sweeps"], walls=note, contacts=(kind, I, J), lam=q["lam"],
                       near_contacts_dropped=q["dropped"], contact_tol=q["tol"],
                       zoom_rounds=q.get("zoom_rounds", 0),
                       X=np.array([[x / S, y / S] for x, y in zip(q["xs"], q["ys"])]), report=rep)
    xs, ys, rS, hpS, dkS, A, U = q["xs"], q["ys"], q["rS"], q["hpS"], q["dkS"], q["A"], q["U"]
    if existence and q["consistent"] and m >= N:
        try:
            sel = np.arange(m)
            if m > N:
                # hyperstatic: prove a square, well-conditioned subsystem (pivoted QR picks the rows);
                # the remaining contacts are then closed within ``others_closed_within`` at that solution
                from scipy.linalg import qr

                _, Rq, piv = qr(A.toarray().T, mode="economic", pivoting=True)
                if abs(Rq[N - 1, N - 1]) < 1e-9 * abs(Rq[0, 0]):
                    raise ValueError("contact graph is rank-deficient (a first-order flex exists): "
                                     "no isolated solution to enclose")
                sel = np.sort(piv[:N])
            ex = existence_certificate(xs, ys, rS, S, c, walls, kind[sel], I[sel], J[sel], U, hpS, dkS)
            ex["square_subsystem"] = bool(m > N)
            ex["contacts_proved"] = int(len(sel))
            out.existence = ex
        except Exception as e:                                    # report, never hide
            out.existence = dict(proved=False, reason=f"{type(e).__name__}: {e}")
    elif existence:
        out.existence = dict(proved=False, reason="contact graph is under-determined (m < N)" if m < N
                             else "contact equations not solved to the target precision")
    return out


# ----------------------------------------------------------------------------- existence
def existence_certificate(xs, ys, rS, S, c: Container, walls: ExactWalls, kind, I, J, cols, hpS, dkS):
    """Newton-Kantorovich bound for the square contact system ``F(z) = 0`` at the refined point.

    ``F`` is polynomial: pairs ``(|x_i - x_j|^2 - 4 r^2) / (4 r0)``, disks
    ``((R - r)^2 - |x - c|^2) / (2 (R - r0))``, half-planes ``b - a . x - r`` (constants enclosed
    in intervals). With ``Y`` an approximate inverse of the Jacobian at ``z0``,
    ``eta >= |Y F(z0)|``, ``kappa >= |I - Y J(z0)|`` and ``L >= Lipschitz(Y J)`` (infinity norm),
    the map ``z - Y F(z)`` is a contraction of the ball of radius ``rho`` around ``z0`` into
    itself when ``eta + kappa rho + L rho^2 / 2 <= rho`` and ``kappa + L rho < 1``: then ``F`` has
    exactly one zero there. ``F(z0)`` is evaluated in exact rational arithmetic; the matrix
    products are done in double precision and every rounding error is bounded a priori
    (``gamma_k = k u / (1 - k u)`` per dot product of length ``k``) and added to the bounds.
    Every constraint outside the system is then evaluated at ``z0`` in fixed point: it must
    not be violated by more than ``band = 5 rho + 3 ulp``; those within ``band`` of zero
    (the redundant contacts of a hyperstatic graph, typically closed to all digits) are counted
    in ``undecided_contacts``: whether they touch or are open by less than ``band`` cannot be
    decided numerically. So ``proved`` means: the listed square system has exactly one solution
    within ``rho`` of the refined point, and there every other constraint holds up to ``band``
    (strictly, if ``undecided_contacts == 0``: then it is a packing with exactly these contacts).
    The rigorous radius of a packing is always ``RefineResult.r`` (exact check of the rounded
    centres). Returns ``proved``, ``rho``, ``eta``, ``kappa``, ``lipschitz``, ``min_other_slack``,
    ``undecided_contacts``, ``others_closed_within``.
    """
    N = len(cols)
    m = len(kind)
    if m != N:
        return dict(proved=False, reason="system not square")
    loc = {int(g): q for q, g in enumerate(cols.tolist())}     # variable 2i / 2i+1 / 2n (= r) -> unknown
    gr = int(cols[-1])
    x0 = [Fraction(v, S) for v in xs]
    y0 = [Fraction(v, S) for v in ys]
    r0 = Fraction(rS, S)
    u = 2.0 ** -53
    Jm = np.zeros((N, N))
    Fabs = np.zeros(N)                    # upper bounds of |F_k(z0)|
    Lrow = np.zeros(N)                    # sum over columns of |dJ_k / d(unit box)|
    Jerr = np.zeros(N)                    # sum over columns of the error of the stored row
    up = lambda f: float(f) * (1 + 4 * u) + 5e-324            # noqa: E731  (float(Fraction) is correctly rounded)
    for k in range(m):
        i = int(I[k])
        if kind[k] == 0:
            j = int(J[k])
            dx, dy = x0[i] - x0[j], y0[i] - y0[j]
            sc = 4 * r0
            F = (dx * dx + dy * dy - 4 * r0 * r0) / sc
            ent = {2 * i: 2 * dx / sc, 2 * i + 1: 2 * dy / sc, 2 * j: -2 * dx / sc,
                   2 * j + 1: -2 * dy / sc, gr: Fraction(-2)}
            Lrow[k] = up((4 * 4 + 8) / sc)                    # each entry moves by <= 4 rho (r: 8 rho) / sc
            Fabs[k] = up(abs(F))
        elif kind[k] == 2:
            cx, cy, RR = walls.disks[int(J[k])]
            dx, dy = x0[i] - cx, y0[i] - cy
            sc = 2 * (RR - r0)
            F = ((RR - r0) ** 2 - dx * dx - dy * dy) / sc
            ent = {2 * i: -2 * dx / sc, 2 * i + 1: -2 * dy / sc, gr: Fraction(-1)}
            Lrow[k] = up((2 + 2 + 2) / sc)
            Fabs[k] = up(abs(F))
        else:
            ax0, ax1, ay0, ay1, b0, b1 = walls.hp[int(J[k])]
            lo = b0 - max(ax0 * x0[i], ax1 * x0[i]) - max(ay0 * y0[i], ay1 * y0[i]) - r0
            hi = b1 - min(ax0 * x0[i], ax1 * x0[i]) - min(ay0 * y0[i], ay1 * y0[i]) - r0
            ent = {2 * i: -(ax0 + ax1) / 2, 2 * i + 1: -(ay0 + ay1) / 2, gr: Fraction(-1)}
            Jerr[k] += up((ax1 - ax0) + (ay1 - ay0))
            Fabs[k] = up(max(abs(lo), abs(hi)))
        for g, v in ent.items():
            q = loc.get(g)
            if q is None:                                     # a coordinate held fixed: not an unknown
                continue
            Jm[k, q] = float(v)
            Jerr[k] += abs(Jm[k, q]) * 2 * u                  # float(v) is within u |v| of v
    Y = np.linalg.inv(Jm)
    aY = np.abs(Y)
    g = (N + 2) * u / (1 - (N + 2) * u)
    Rm = np.eye(N) - Y @ Jm
    kappa = float((np.abs(Rm).sum(1) + g * (aY @ np.abs(Jm)).sum(1) + g + (aY @ Jerr) * (1 + g)).max()) * (1 + 1e-12)
    eta = float((aY @ Fabs).max()) * (1 + g) * (1 + 1e-12)
    L = float((aY @ Lrow).max()) * (1 + g) * (1 + 1e-12)
    out = dict(proved=False, eta=eta, kappa=kappa, lipschitz=L)
    if not (kappa < 1):
        out["reason"] = "approximate inverse too poor (kappa >= 1)"
        return out
    # smallest rho with eta + kappa rho + L rho^2 / 2 <= rho
    rho = 2 * eta / (1 - kappa)
    if not (eta + kappa * rho + 0.5 * L * rho * rho <= rho and kappa + L * rho < 1):
        out["reason"] = "radii polynomial has no admissible root"
        return out
    out["rho"] = rho
    # Every other constraint, evaluated at z0 in fixed point: its slack moves by at most
    # (2 sqrt 2 + 2) rho < 5 rho between z0 and the true solution.
    Xf = np.array([[float(a), float(b)] for a, b in zip(x0, y0)])
    rf = float(r0)
    k2, I2, J2, s2, _ = near_constraints(Xf, rf, c, 1e-6 * rf)      # farther ones: float slack >> rounding
    act = set(zip(kind.tolist(), I.tolist(), J.tolist()))
    oth = [q for q, key in enumerate(zip(k2.tolist(), I2.tolist(), J2.tolist())) if key not in act]
    sv = _residuals(xs, ys, rS, k2[oth].tolist(), I2[oth].tolist(), J2[oth].tolist(), hpS, dkS, S)
    band = 5.0 * rho + 3.0 / S
    so = np.array([v / S for v in sv]) if sv else np.zeros(0)
    und = np.abs(so) <= band
    out["min_other_slack"] = float(so.min()) if len(so) else 1e-6 * rf
    out["undecided_contacts"] = int(und.sum())       # closed within `band`: open or touching, not decidable
    out["others_closed_within"] = band if und.any() else 0.0
    if len(so) and float(so.min()) < -band:
        out["reason"] = "a constraint outside the contact system is violated at its solution"
        return out
    out["proved"] = True
    return out


# ----------------------------------------------------------------------------- .pck
def write_pck(path, result_or_r, author: str, centres=None) -> Path:
    """Packomania .pck: line 1 the radius, line 2 the author, then one ``x y`` line per circle.

    Written with the full decimal strings of a :class:`RefineResult` (or an explicit radius string
    and list of centre strings).
    """
    if isinstance(result_or_r, RefineResult):
        r, centres = result_or_r.r, result_or_r.centres
    else:
        r = str(result_or_r)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join([r, author] + [f"{x} {y}" for x, y in centres]) + "\n")
    return path


def read_pck(path):
    """``(r, author, centres)`` with the numbers kept as decimal strings."""
    rows = Path(path).read_text().splitlines()
    return rows[0].strip(), rows[1], [tuple(row.split()) for row in rows[2:] if row.strip()]


# ----------------------------------------------------------------------------- command line
def refine_file(solution, author: str, digits: int = 40, out=None, name: str | None = None) -> tuple[Path, dict, bool]:
    """Refine a solution file, write ``<name>.pck`` and ``<name>.cert.json``; returns ``(pck, certificate, ok)``.

    ``ok`` is the exact check of the written file itself (radius and centres read back as decimal strings).
    """
    import json

    from .solution import load_solution

    solution = Path(solution)
    c, X, r, _ = load_solution(solution)
    R = refine(X, c, digits)
    pck = Path(out or solution.parent) / (name or solution.stem + ".pck")
    write_pck(pck, R, author)
    r_s, _, cen = read_pck(pck)
    ok, _ = certify(cen, r_s, c)
    cert = dict(file=pck.name, n=R.n, digits=R.digits, r=R.r, r_contact_equations=R.r_newton, r_input=repr(r),
                exact_check_of_the_file=ok, walls=R.walls, contact_equations_solved=R.consistent,
                digits_agreeing=round(R.agree_digits, 1), contacts=R.n_contacts, unknowns=R.n_unknowns,
                rattlers=R.rattlers, rattler_clearance_in_radii=R.rattler_clearance, existence=R.existence,
                zoom_rounds=R.zoom_rounds)
    pck.with_suffix(".cert.json").write_text(json.dumps(cert, indent=1, default=float) + "\n")
    return pck, cert, ok


def cmd_refine(a) -> int:
    rc = 0
    for f in a.solutions:
        pck, cert, ok = refine_file(f, a.author, a.digits, a.out, a.name if len(a.solutions) == 1 else None)
        print(f"{pck}: n = {cert['n']}, r = {cert['r']}")
        print(f"  exact check of the file: {'VALID' if ok else 'INVALID'}; contact equations solved: "
              f"{cert['contact_equations_solved']}; radius = solution of the contact equations to "
              f"{cert['digits_agreeing']:.1f} digits")
        ex = cert["existence"] or {}
        print("  existence: " + ("proved, rho = %.1e, undecided redundant contacts: %d"
                                  % (ex["rho"], ex["undecided_contacts"]) if ex.get("proved") else str(ex.get("reason"))))
        rc |= 0 if ok else 1
    return rc


def add_parser(sub) -> None:
    p = sub.add_parser("refine", help="refine a solution to 40+ digits, prove it exactly, write a Packomania .pck",
                       description="Centres and radius of a solution file to many digits from its contact graph, "
                                   "with an exact feasibility proof of the printed numbers. Writes NAME.pck (line 1 "
                                   "radius, line 2 author, then one 'x y' line per circle) and NAME.cert.json.")
    p.add_argument("solutions", nargs="+", type=Path, help="solution files (JSON, as written by circlepack)")
    p.add_argument("--author", required=True, help="second line of the .pck file")
    p.add_argument("--digits", type=int, default=40)
    p.add_argument("--out", type=Path, default=None, help="output directory (default: next to the solution)")
    p.add_argument("--name", default=None, help="file name of the .pck for a single solution (default: <stem>.pck)")
    p.set_defaults(func=cmd_refine)

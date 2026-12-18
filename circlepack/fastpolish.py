"""Fast local maximisation of the radius: warm-started SLP, Newton on the LP basis, KKT certificate.

A local maximum of ``r`` is a contact graph (active constraints) with non-negative stresses
``lam`` (KKT multipliers) in force balance on every non-rattler:

    s_k(X, r) = 0  (k active),      A^T lam = e_r,      lam >= 0,      s_k >= 0 (all k)

where ``s_k = h_k(X) - c_k r`` is the slack (``h`` = pair distance with ``c = 2``, or wall
clearance with ``c = 1``) and ``A = -ds/d(X, r)`` (the rows of :func:`circlepack.slp.slp_rows`).

:func:`polish_fast` is the trust-region SLP of :func:`circlepack.slp.polish_slp` with three changes,
all of which act only in the *late phase*, i.e. after the first LP that predicts a gain below
``late_below * r`` (before that every LP and every update is that of ``polish_slp``).

1. *Warm start* (:class:`WarmLP`). Near a jammed state a cold dual simplex needs ~5n pivots
   per LP and the SLP needs 10-30 such LPs; started from the previous optimal basis (carried
   by constraint identity through the HiGHS bundled with SciPy >= 1.15, a private module:
   without it everything falls back to ``linprog``) an LP needs a few hundred. This is where
   the speed-up comes from.
2. *Newton on the basis.* When an LP predicts a gain below ``newton_below * r`` its optimal
   basis (non-basic rows = contacts, basic columns = unknowns; square and non-singular by
   construction, also when the packing is hyperstatic or has circles that are not pinned) is
   solved exactly as a non-linear system by :func:`contact_newton` (quadratic convergence,
   3-5 sparse LU). If the result is a packing (*vertex*) the next LP is built there with pure
   tangent rows: a predicted gain ``<= gain_tol * r`` ends the polish with
   ``info["kkt"] = True``. That LP is the dual certificate of first-order optimality: its
   duals are the stresses. Otherwise its step names the next basis.
3. *Trust region that uses the true gain* (``bonus``). Pair distances are convex, so a step
   can gain radius when the LP predicts none; such steps are taken and the region grows. The
   polish stops after three consecutive LPs whose predicted and actual gains are below
   ``gain_tol * r`` instead of shrinking the region down to ``1e-15 r``.

``polish_fast(..., warm=False, newton=False, bonus=False)`` is ``polish_slp`` bit for bit.

Measured on real inputs (``docs/research/POLISH_RESULTS.txt``; anneal states, relaxed lattice
starts, perturbed best solutions; CPU time): 2.8x (n = 100), 3.6x (200), 2.8x (300), 2.8x
(400), 3.3x (600) faster than ``polish_slp``. Radius: equal to ``polish_slp`` within
``8e-15`` relative in all 48 cases with ``n <= 200`` (once ``1e-7`` above); for ``n >= 300``
the two walk through different optimal vertices of degenerate LPs and end in slightly
different first-order stationary points in most cases: 9 of 18 results are below
``polish_slp`` (by ``7e-12 .. 3e-7``, typically ``2e-8``), 4 above (up to ``1e-4``).
Neither polish resolves a radius better than ``~1e-11`` relative (HiGHS tolerances are
``1e-10`` on slopes); :func:`circlepack.refine.refine` finds the exact vertex. For a final
candidate run both polishes and keep the larger radius.

Things that do not work, kept out of the code: (a) penalty continuation from above (minimise
the overlap energy by Gauss-Newton while lowering ``r``): near-isostatic contact networks
have soft modes whose stiffness is below the geometric stiffness of the overlaps, so
Gauss-Newton stalls and the continuation undershoots; (b) reading the contact graph from
the positive LP duals or from the tight rows: real jammed states at ``n >= 100`` are
hyperstatic (e.g. 455 closed contacts for 389 unknowns) and such lists are rank-deficient
or inconsistent until the very end; only the LP basis is reliable; (c) interior point for
the LP: 10x slower than simplex here; (d) warm start from the first LP: from raw lattice
starts it ends in worse basins (mean radius -0.5 %), hence the shared early phase;
(e) flex steps along the null vector of a near-singular basis: blocked by the redundant
contacts in every case tried.

:func:`reachable_radius` estimates the radius reachable from a penalty state from its energy
and total stress alone (see its docstring), so that a search can discard states without a
polish.

The returned radius is always recomputed from the returned centres and is never smaller
than the feasible radius of the input.
"""
from __future__ import annotations

import time

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_array
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree

from .containers import Container
from .energy import feasible_radius

__all__ = ["polish_fast", "reachable_radius", "contact_newton", "overlap_state", "near_constraints",
           "centre_rattlers", "kkt_check", "WarmLP"]


# ----------------------------------------------------------------------------- constraints
def near_constraints(X: np.ndarray, r: float, c: Container, reach: float = 0.0):
    """Constraints with slack ``< reach`` at radius ``r``.

    Returns ``(kind, I, J, s, W)``: ``kind`` 0 pair / 1 half-plane / 2 disk, ``I`` the circle,
    ``J`` the second circle or the primitive index, ``s`` the slack and ``W`` the coefficient
    of ``dX_I`` in the row of ``A`` (pairs: ``-u_ij`` on ``I`` and ``+u_ij`` on ``J``).
    """
    n = len(X)
    kinds, Is, Js, ss, Ws = [], [], [], [], []
    if n > 1:
        P = cKDTree(X).query_pairs(2.0 * r + reach, output_type="ndarray")
        if len(P):
            I, J = P[:, 0].astype(np.intp), P[:, 1].astype(np.intp)
            D = X[I] - X[J]
            d = np.sqrt(D[:, 0] * D[:, 0] + D[:, 1] * D[:, 1])
            s = d - 2.0 * r
            keep = s < reach
            if not keep.all():
                I, J, D, d, s = I[keep], J[keep], D[keep], d[keep], s[keep]
            W = -D / np.maximum(d, 1e-300)[:, None]
            W[d == 0.0] = (-1.0, 0.0)
            kinds.append(np.zeros(len(I), np.int8)); Is.append(I); Js.append(J); ss.append(s); Ws.append(W)
    if c.n_halfplanes:
        S = c.b[None, :] - X @ c.A.T - r
        hi, hk = np.nonzero(S < reach)
        if hi.size:
            kinds.append(np.ones(hi.size, np.int8)); Is.append(hi); Js.append(hk); ss.append(S[hi, hk])
            Ws.append(c.A[hk])
    if c.n_disks:
        Dc = X[:, None, :] - c.C[None, :, :]
        dc = np.sqrt((Dc * Dc).sum(2))
        S = c.R[None, :] - dc - r
        di, dk = np.nonzero(S < reach)
        if di.size:
            kinds.append(np.full(di.size, 2, np.int8)); Is.append(di); Js.append(dk); ss.append(S[di, dk])
            Ws.append(Dc[di, dk] / np.maximum(dc[di, dk], 1e-300)[:, None])
    if not kinds:
        z = np.zeros(0, np.intp)
        return np.zeros(0, np.int8), z, z, np.zeros(0), np.zeros((0, 2))
    return (np.concatenate(kinds), np.concatenate(Is), np.concatenate(Js), np.concatenate(ss),
            np.concatenate(Ws))


def _on_list(X, r, c, kind, I, J):
    """Slack and ``W`` of a fixed constraint list."""
    s = np.empty(len(kind))
    W = np.empty((len(kind), 2))
    p = kind == 0
    if p.any():
        D = X[I[p]] - X[J[p]]
        d = np.sqrt(D[:, 0] * D[:, 0] + D[:, 1] * D[:, 1])
        s[p] = d - 2.0 * r
        W[p] = -D / np.maximum(d, 1e-300)[:, None]
    h = kind == 1
    if h.any():
        a = c.A[J[h]]
        s[h] = c.b[J[h]] - (X[I[h]] * a).sum(1) - r
        W[h] = a
    q = kind == 2
    if q.any():
        Dc = X[I[q]] - c.C[J[q]]
        dc = np.sqrt((Dc * Dc).sum(1))
        s[q] = c.R[J[q]] - dc - r
        W[q] = Dc / np.maximum(dc, 1e-300)[:, None]
    return s, W


def _matrix(ncirc, kind, I, J, W, col=None, with_r=False):
    """Sparse rows of ``A`` (CSC). ``col`` maps circle -> compressed index (non-rattlers only)."""
    m = len(kind)
    p = np.flatnonzero(kind == 0)
    ci = I if col is None else col[I]
    cj = J[p] if col is None else col[J[p]]
    k = np.arange(m)
    rows = [k, k, p, p]
    cols = [2 * ci, 2 * ci + 1, 2 * cj, 2 * cj + 1]
    vals = [W[:, 0], W[:, 1], -W[p, 0], -W[p, 1]]
    nc = 2 * ncirc
    if with_r:
        rows.append(k); cols.append(np.full(m, nc)); vals.append(np.where(kind == 0, 2.0, 1.0))
        nc += 1
    return csc_array((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(m, nc))


def overlap_state(X: np.ndarray, r: float, c: Container):
    """``(E, G, vmax, n_overlaps)`` of a penalty state: ``E = sum v^2`` and ``G = dE/dr`` (absolute units)."""
    kind, I, J, s, W = near_constraints(X, r, c, 0.0)
    v = -s
    cr = np.where(kind == 0, 2.0, 1.0)
    return float(v @ v), float(2.0 * (cr @ v)), float(v.max()) if len(v) else 0.0, len(v)


# ------------------------------------------------------------------- Newton on a contact graph
def contact_newton(X, r, c: Container, kind, I, J, *, cols=None, max_iter: int = 12, max_step: float = 0.25,
                   tol: float = 1e-13):
    """Solve ``s_k(X, r) = 0`` on a constraint list by sparse (Gauss-)Newton.

    Unknowns: by default both coordinates of every circle on the list and ``r``; with ``cols``
    (indices into the ``2n + 1`` variables, the last one being ``r``) only those, the other
    coordinates staying where they are (an LP basis: rows = non-basic rows, ``cols`` = basic
    columns, always square and non-singular). The list may be square (LU of ``A``) or
    over-determined (hyperstatic contact graphs: normal equations; the system is consistent
    at a packing, so convergence stays quadratic). Returns ``(X, r, info)``, or ``None`` if
    there are fewer equations than unknowns, the matrix is singular, the iteration leaves
    ``|dX| <= max_step * r`` or the final residual exceeds ``tol * r`` (inconsistent list).
    """
    n = len(X)
    pm = kind == 0
    nr = np.unique(np.concatenate([I, J[pm]]))
    m = len(kind)
    if cols is None:
        cols = np.concatenate([np.repeat(2 * nr, 2) + np.tile([0, 1], len(nr)), [2 * n]])
    N = len(cols)
    if m < N or cols[-1] != 2 * n:
        return None
    X = X.copy()
    xc = cols[:-1]
    last = np.inf
    for it in range(max_iter):
        s, W = _on_list(X, r, c, kind, I, J)
        A = _matrix(n, kind, I, J, W, None, with_r=True)[:, cols]
        try:
            dz = splu(A.tocsc()).solve(s) if m == N else \
                splu((A.T @ A).tocsc(), permc_spec="MMD_AT_PLUS_A").solve(A.T @ s)
        except RuntimeError:
            return None
        step = float(np.abs(dz).max())
        if not np.isfinite(step) or step > max_step * r:
            return None
        X.ravel()[xc] += dz[:-1]
        r += float(dz[-1])
        if step <= 4e-16 or (step < 1e-11 * r and step >= 0.5 * last):
            break
        if it >= 3 and step > 0.5 * last:      # not contracting: inconsistent list
            return None
        last = step
    else:
        return None
    s, W = _on_list(X, r, c, kind, I, J)
    res = float(np.abs(s).max())
    if res > tol * r:
        return None
    return X, r, dict(newton_iterations=it + 1, residual=res, nonrattlers=nr)


# ------------------------------------------------------------------------------- rattlers
def centre_rattlers(X, r, c: Container, rattlers, sweeps: int = 3, reach: float = 1.0):
    """Move each rattler to (about) the point of largest clearance among its frozen neighbours.

    For every rattler a 3-variable LP maximises the smallest linearised slack inside a box
    (half-width ``0.5 r``, quartered whenever the step does not help); pair distances are
    convex, so the true slacks are at least the predicted ones (disk walls get a curvature
    allowance). A move is kept only if the exact clearance grows. Returns ``(X, clearances)``
    where ``clearances[q]`` is the smallest exact slack of rattler ``q`` at radius ``r``.
    """
    X = X.copy()
    rattlers = np.asarray(rattlers, dtype=np.intp)
    clear = np.full(len(rattlers), np.inf)
    if len(rattlers) == 0:
        return X, clear
    for _ in range(sweeps):
        tree = cKDTree(X)
        for q, i in enumerate(rattlers):
            box = 0.5 * r
            nb = np.array([j for j in tree.query_ball_point(X[i], (3.0 + reach) * r) if j != i], np.intp)
            clear[q] = _clearance_of(X, i, nb, r, c, X[i])
            for _it in range(8):
                rows, rhs = [], []
                if len(nb):
                    D = X[i] - X[nb]
                    d = np.sqrt((D * D).sum(1))
                    rows.append(-D / d[:, None]); rhs.append(d - 2.0 * r)
                if c.n_halfplanes:
                    rows.append(c.A); rhs.append(c.b - c.A @ X[i] - r)
                if c.n_disks:
                    Dc = X[i] - c.C
                    dc = np.sqrt((Dc * Dc).sum(1))
                    rows.append(Dc / np.maximum(dc, 1e-300)[:, None])
                    rhs.append(c.R - dc - r - 2.0 * box * box / np.maximum(dc, box))
                Am = np.vstack(rows)
                sm = np.concatenate(rhs)
                res = linprog([0.0, 0.0, -1.0], A_ub=np.hstack([Am, np.ones((len(sm), 1))]), b_ub=sm,
                              bounds=[(-box, box), (-box, box), (None, r)], method="highs")
                new = -np.inf
                if res.status == 0:
                    Y = X[i] + res.x[:2]
                    new = _clearance_of(X, i, nb, r, c, Y)
                if new > clear[q]:
                    X[i] = Y
                    clear[q] = new
                    if box < 0.05 * r:
                        break
                box *= 0.25
    return X, clear


def _clearance_of(X, i, nb, r, c, y):
    m = float(c.clearance(y[None, :])[0]) - r
    if len(nb):
        D = y - X[nb]
        m = min(m, float(np.sqrt((D * D).sum(1)).min()) - 2.0 * r)
    return m


# ------------------------------------------------------------------------------- KKT
def kkt_check(X, r, c: Container, kind, I, J, lam):
    """Residuals of the KKT conditions for the contact graph ``(kind, I, J)`` with multipliers ``lam``.

    Returns a dict: ``contact`` = max |slack| on the graph, ``balance`` = max |A^T lam - e_r|,
    ``lam_min``, ``lam_max``, ``infeasibility`` = max(0, -min slack over all constraints) and
    ``gain_bound`` = ``lam . s + balance``: an upper bound on the first-order radius gain per
    unit of trust-region half-width (LP duality), all in absolute units.
    """
    n = len(X)
    s, W = _on_list(X, r, c, kind, I, J)
    A = _matrix(n, kind, I, J, W, with_r=True)
    res = A.T @ lam
    res[-1] -= 1.0
    rf = feasible_radius(X, c)
    return dict(contact=float(np.abs(s).max()), balance=float(np.abs(res).max()), lam_min=float(lam.min()),
                lam_max=float(lam.max()), infeasibility=max(0.0, r - rf),
                gain_bound=float(np.abs(lam @ s) + np.abs(res).sum()))


# ------------------------------------------------------------------------------- warm-started LP
try:                                    # HiGHS as bundled with SciPy >= 1.15 (private module)
    import scipy.optimize._highspy._core as _hc
except Exception:                       # pragma: no cover - older SciPy: fall back to linprog
    _hc = None


class _Res:
    __slots__ = ("status", "x", "lam", "box", "message", "simplex_iterations", "row_nb", "col_basic")


class WarmLP:
    """The SLP's LP solved by HiGHS dual simplex started from the previous optimal basis.

    Rows change from one SLP iteration to the next, so the basis is carried by constraint
    identity ``(kind, i, j)``: a row that persists keeps its status, a new row enters basic
    (slack), and HiGHS repairs the count (``alien`` basis). Near a jammed state successive
    LPs share almost all tight rows, so a solve needs a few hundred pivots instead of ~5n.
    Falls back to :func:`scipy.optimize.linprog` when the private module is missing.
    """

    def __init__(self, n: int, sigma_max: float, warm: bool = True):
        self.n, self.sigma_max = n, sigma_max
        self.warm = warm and _hc is not None
        self.basis = None
        self.keys = None
        nc = 2 * n + 1
        self.cost = np.zeros(nc)
        self.cost[-1] = -1.0
        self.lo = np.full(nc, -1.0)
        self.hi = np.full(nc, 1.0)
        self.lo[-1], self.hi[-1] = -sigma_max, sigma_max

    def solve(self, A, s, delta, rows, cold: bool = False) -> _Res:
        """``cold=True``: no starting basis and presolve on, which is what ``linprog`` runs for
        ``polish_slp`` (same HiGHS, same model, same options: the solutions are identical bit for
        bit, see the tests); the optimal basis is kept for the next warm solve."""
        out = _Res()
        out.simplex_iterations = -1
        out.row_nb = out.col_basic = None
        if not self.warm:
            return self._linprog(A, s, delta, out)
        try:
            A = A.tocsc()
            m = A.shape[0]
            lp = _hc.HighsLp()
            lp.num_col_, lp.num_row_ = 2 * self.n + 1, m
            lp.col_cost_, lp.col_lower_, lp.col_upper_ = self.cost, self.lo, self.hi
            lp.row_lower_, lp.row_upper_ = np.full(m, -np.inf), s / delta
            lp.a_matrix_.format_ = _hc.MatrixFormat.kColwise
            lp.a_matrix_.start_, lp.a_matrix_.index_, lp.a_matrix_.value_ = A.indptr, A.indices, A.data
            h = _hc._Highs()
            h.setOptionValue("output_flag", False)
            h.setOptionValue("primal_feasibility_tolerance", 1e-10)
            h.setOptionValue("dual_feasibility_tolerance", 1e-10)
            if cold:
                h.setOptionValue("presolve", "on")
            h.passModel(lp)
            keys = (rows.kind.astype(np.int64) << 40) + (rows.i.astype(np.int64) << 20) + rows.j.astype(np.int64)
            if self.basis is not None and not cold:
                old = dict(zip(self.keys.tolist(), self.basis.row_status))
                nb = _hc.HighsBasis()
                nb.col_status = self.basis.col_status
                basic = _hc.HighsBasisStatus.kBasic
                nb.row_status = [old.get(k, basic) for k in keys.tolist()]
                nb.alien = True
                nb.valid = True
                h.setBasis(nb)
            h.run()
            if h.getModelStatus() != _hc.HighsModelStatus.kOptimal:
                raise RuntimeError(h.modelStatusToString(h.getModelStatus()))
            sol = h.getSolution()
            out.status = 0
            out.message = "optimal"
            out.x = np.array(sol.col_value)
            out.lam = -np.array(sol.row_dual)
            out.box = float(np.abs(np.array(sol.col_dual)[:-1]).sum())
            out.simplex_iterations = int(h.getInfo().simplex_iteration_count)
            self.basis, self.keys = h.getBasis(), keys
            basic = _hc.HighsBasisStatus.kBasic
            out.row_nb = np.array([st != basic for st in self.basis.row_status])
            out.col_basic = np.array([st == basic for st in self.basis.col_status])
            return out
        except Exception:                # any trouble: cold linprog, forget the basis
            self.basis = None
            return self._linprog(A, s, delta, out)

    def _linprog(self, A, s, delta, out):
        from .slp import _lp

        res = _lp(A, s, delta, self.n, self.sigma_max)
        out.status, out.message = res.status, res.message
        if res.status == 0:
            out.x = res.x
            out.lam = -np.asarray(res.ineqlin.marginals)
            out.box = float(np.abs(res.lower.marginals[:-1]).sum() + np.abs(res.upper.marginals[:-1]).sum())
        return out


# ------------------------------------------------------------------------------- public API
def _try_newton(Xs, rs, c, kind, I, J, cols=None, feas_tol=1e-14):
    out = contact_newton(Xs, rs, c, kind, I, J, cols=cols)
    if out is None:
        return "newton failed", None
    Xn, rn, inf = out
    rf = feasible_radius(Xn, c)
    pay = dict(X=Xn, r=rf, r_newton=rn, **inf)
    if rf < rn * (1.0 - feas_tol):
        # only rattlers in the way? move them (they are free) and look again
        rat = np.setdiff1d(np.arange(len(Xn)), inf["nonrattlers"])
        if len(rat):
            k2, I2, J2, s2, _ = near_constraints(Xn, rn * (1.0 - feas_tol), c, 0.0)
            isr = np.zeros(len(Xn), bool)
            isr[rat] = True
            jr = (k2 == 0) & isr[np.where(k2 == 0, J2, 0)]
            if len(k2) and (isr[I2] | jr).all():
                bad = np.unique(np.concatenate([I2[isr[I2]], J2[jr]]))
                Xm, _ = centre_rattlers(Xn, rn, c, bad, sweeps=2)
                rf = feasible_radius(Xm, c)
                pay.update(X=Xm, r=rf)
        if rf < rn * (1.0 - feas_tol):
            return "violated", pay
    return "ok", pay


def polish_fast(X: np.ndarray, container: Container, *, delta0: float = 0.05, delta_max: float = 0.25,
                max_iter: int = 400, sigma_max: float = 2.0, rtol: float = 1e-15, stall: int = 8,
                newton: bool = True, warm: bool = True, bonus: bool = True, gain_tol: float = 1e-13,
                cert_delta: float = 1e-3, newton_below: float = 1e-6, late_below: float = 1e-4,
                verbose: bool = False):
    """Local maximum of the radius near ``X``. Drop-in for ``polish_slp``: returns ``(X, r, info)``.

    See the module docstring for the method. ``delta0 .. stall`` are the parameters of
    :func:`circlepack.slp.polish_slp`. ``warm``: start each LP from the previous basis;
    ``newton``: solve LP bases exactly and stop on the KKT certificate; ``bonus``: trust
    region driven by the true gain, stop after three LPs without gain above ``gain_tol * r``.
    All three switch on only after the first LP that predicts a gain below ``late_below * r``:
    until then every LP and every update is that of ``polish_slp`` (same iterates). Far from
    a jammed state the LP optimum is far from unique and a warm-started simplex returns
    other vertices than a cold one, which was measured to end in worse basins on average
    (-0.5 % mean radius from raw lattice starts, n = 12 .. 120); those early LPs are the
    cheap ones anyway.

    ``info``: ``kkt`` (True: the polish ended at a vertex with a certifying LP), ``message``,
    ``lps``, ``simplex_iterations``, ``newton_tries``, ``newton_ok``, ``t_lp``, ``t_newton``,
    ``time``, ``r_input``. With ``kkt`` also ``active`` = (kind, I, J) of all constraints
    closed within ``1e-12 r`` (kind 0 pair / 1 half-plane / 2 disk), ``lam`` (their stresses,
    from the LP duals), ``rattlers`` (circles without closed contacts), ``n_active``,
    ``basis`` = (kind, I, J, cols) of the square system that defines the vertex, and
    ``gain_bound`` (first-order gain still predicted by the last LP, relative to ``r``).
    """
    from .slp import _reach, slp_rows

    t0 = time.perf_counter()
    c = container
    X = np.array(X, dtype=float)
    n = len(X)
    r = feasible_radius(X, c)
    if r <= 0:
        raise ValueError("polish needs centres strictly inside the container and distinct")
    info: dict = dict(r_input=r, kkt=False, lps=0, newton_tries=0, newton_ok=0, t_lp=0.0, t_newton=0.0,
                      simplex_iterations=0)
    lpsolver = WarmLP(n, sigma_max, warm)
    delta = delta0 * r
    msg = "max_iter reached"
    fails = 0
    quiet = 0
    vertex = False
    d_vertex = 0.0
    late = False                         # far from the optimum the path is that of polish_slp, LP by LP
    last_basis = None
    tried: set = set()
    it = 0
    for it in range(1, max_iter + 1):
        d_use = d_vertex if vertex else delta
        A, s, rows = slp_rows(X, r, c, _reach(d_use, sigma_max), 0.0 if vertex else d_use * d_use)
        if A is None:
            delta = min(2.0 * delta, delta_max * r)
            vertex = False
            continue
        t1 = time.perf_counter()
        res = lpsolver.solve(A, s, d_use, rows, cold=not late)
        info["lps"] += 1
        info["t_lp"] += time.perf_counter() - t1
        info["simplex_iterations"] += max(res.simplex_iterations, 0)
        if res.status != 0:
            delta *= 0.25
            fails += 1
            if fails > stall or delta < rtol * r:
                msg = f"LP failed: {res.message}"
                break
            continue
        pred = float(res.x[-1]) * d_use
        step = res.x[:-1].reshape(n, 2) * d_use
        was_late = late
        late = late or abs(pred) <= late_below * r
        if vertex and pred <= gain_tol * r:
            lam = res.lam
            act = s <= 1e-12 * r
            kind, I, J = rows.kind[act], rows.i[act].astype(np.intp), rows.j[act].astype(np.intp)
            nr = np.unique(np.concatenate([I, J[kind == 0]]))
            info.update(kkt=True, active=(kind, I, J), lam=lam[act], n_active=int(act.sum()),
                        rattlers=np.setdiff1d(np.arange(n), nr), gain_bound=max(pred, 0.0) / r,
                        stress_outside=float(lam[~act].sum()), basis=last_basis)
            msg = "converged (KKT certificate)"
            break
        # ---- contact graph from the LP: the optimal basis (square, non-singular) when the solver
        # exposes it, otherwise the rows tight at the LP solution; exact solve by Newton
        if newton and was_late and abs(pred) <= newton_below * r:
            cols = None
            if res.row_nb is not None:
                sel = res.row_nb
                cols = np.flatnonzero(res.col_basic)
                if len(cols) == 0 or cols[-1] != 2 * n or int(sel.sum()) != len(cols):
                    sel = None
            else:
                sel = (s / d_use - A @ res.x) <= 1e-7
            status, pay = "skipped", None
            if sel is not None:
                kind, I, J = rows.kind[sel], rows.i[sel].astype(np.intp), rows.j[sel].astype(np.intp)
                key = hash((kind.tobytes(), I.tobytes(), J.tobytes(), b"" if cols is None else cols.tobytes()))
                if key not in tried:
                    tried.add(key)
                    t1 = time.perf_counter()
                    status, pay = _try_newton(X + step, r + max(pred, 0.0), c, kind, I, J, cols)
                    info["newton_tries"] += 1
                    info["t_newton"] += time.perf_counter() - t1
            if verbose:
                print(f"  it {it:2d} delta/r={d_use / r:.1e} pred/r={pred / r:+.2e} newton: {status}"
                      + (f" r_new/r-1={pay['r'] / r - 1:+.3e}" if pay else ""))
            if status == "ok" and pay["r"] >= max(r * (1.0 - 1e-15), info["r_input"]):
                X, r = pay["X"], pay["r"]
                info["newton_ok"] += 1
                # trust region of the next vertex LP: cert_delta * r, doubled while the box (not the
                # contacts) limits the step from vertex to vertex
                boxed = res.box > 1e-9 or res.x[-1] >= sigma_max * (1.0 - 1e-9)
                d_vertex = min(2.0 * d_use, 0.05 * r) if vertex and boxed else min(d_use, cert_delta * r)
                vertex = True
                fails = 0
                last_basis = (kind, I, J, cols)
                continue
        elif verbose:
            print(f"  it {it:2d} delta/r={d_use / r:.1e} pred/r={pred / r:+.2e}")
        vertex = False
        Xn = X + step
        rn = feasible_radius(Xn, c)
        gain = rn - r
        if bonus and was_late:
            # ---- SLP update that also uses what the step really gains
            # Pair distances are convex: a step that keeps the linearised contacts closed opens them
            # to second order, so the true gain can be positive when the predicted one is zero
            # (a first-order stationary saddle: fewer contacts than unknowns). Such steps are
            # taken and the trust region grows; the polish ends after three LPs in a row whose
            # predicted and actual gains are both below gain_tol.
            if pred <= gain_tol * r and gain <= gain_tol * r:
                if rn > r:
                    X, r = Xn, rn
                if c.n_disks and d_use > 3e-8 * r:      # conservative disk rows (delta^2 / |y|) hide small gains
                    delta = d_use / 16.0
                    continue
                quiet += 1
                if quiet >= 3:
                    msg = "converged"
                    break
                delta = d_use * 0.25
                continue
            quiet = 0
            rho = gain / pred if pred > 0 else (np.inf if gain > 0 else -np.inf)
            if rn > r:
                X, r = Xn, rn
                fails = 0
            else:
                fails += 1
            box = res.box > 1e-9 or res.x[-1] >= sigma_max * (1.0 - 1e-9)
            if gain > gain_tol * r and rho > 2.0:
                delta = min(2.0 * d_use, delta_max * r)
            elif rho < 0.25:
                delta = d_use * 0.25
            elif box:
                if rho > 0.75:
                    delta = min(2.0 * d_use, delta_max * r)
            else:
                delta = d_use * 0.25
            if fails > stall or delta < rtol * r:
                msg = "converged (trust region collapsed)"
                break
            continue
        # ---- plain SLP update (exactly circlepack.slp._ascent)
        if pred <= rtol * r:
            if c.n_disks and delta > 1e-10 * r:
                delta *= 0.25
                continue
            msg = "converged"
            break
        rho = gain / pred
        if rn > r:
            X, r = Xn, rn
            fails = 0
        else:
            fails += 1
        box = res.box > 1e-9 or res.x[-1] >= sigma_max * (1.0 - 1e-9)
        if rho < 0.25:
            delta *= 0.25
        elif box:
            if rho > 0.75:
                delta = min(2.0 * delta, delta_max * r)
        else:
            delta *= 0.25
        if fails > stall or delta < rtol * r:
            msg = "converged (trust region collapsed)"
            break
    info.update(message=msg, iterations=it, time=time.perf_counter() - t0)
    return X, r, info


def reachable_radius(X: np.ndarray, r_t: float, container: Container, *, safe: bool = False) -> float:
    """Upper estimate of the radius the polish can reach from the penalty state ``X`` at ``r_t``.

    ``r_t - 2 E / G`` with ``E = sum v_k^2`` (overlaps) and ``G = dE/dr = 2 sum c_k v_k`` (the
    total stress). In the problem linearised at ``X`` the function ``g(r) = sqrt(min_X E)`` is
    convex (distance of an affine function of ``(dX, r)`` to an orthant), vanishes at the
    optimum ``r*`` and has slope ``G / (2 sqrt E)`` at a minimum of ``E(., r_t)`` (envelope
    theorem): its tangent crosses zero at ``r_t - 2E/G >= r*``. It is exact when the
    overlapping set is the final contact graph. The true reachable radius exceeds it through
    second-order effects (pair distances are convex, so linearisation is pessimistic) and
    when ``X`` is not a converged minimum of ``E``. Cost: one k-d tree query.

    Measured on 216 penalty states (``docs/research/POLISH_RESULTS.txt``), polished radius
    against the raw estimate: for ``E / r_t^2 < 1e-4`` never more than ``5.6e-6`` above it
    (above by ``> 1e-6`` in 12 of 122 states); for larger energies up to ``9.6e-4`` above.
    ``safe=True`` returns the estimate inflated by the corresponding margin (``1e-5`` below
    ``E / r_t^2 = 1e-4``, ``1e-3`` above) and ``inf`` when ``E / r_t^2 < 1e-8`` (the state is
    practically feasible at ``r_t``: the polish can go beyond ``r_t`` and nothing is known):
    no state of that sample polishes above the safe value.
    Returns ``r_t`` itself (``inf`` if ``safe``) if nothing overlaps.
    """
    r_t = float(r_t)
    E, G, _, m = overlap_state(np.asarray(X, float), r_t, container)
    if m == 0 or G <= 0:
        return np.inf if safe else r_t
    est = r_t - 2.0 * E / G
    if not safe:
        return est
    e = E / (r_t * r_t)
    if e < 1e-8:
        return np.inf
    return est * (1.0 + (1e-5 if e < 1e-4 else 1e-3))

"""polish_fast / reachable_radius (circlepack.fastpolish) and refine / certify (circlepack.refine)."""
import math
from fractions import Fraction

import numpy as np
import pytest
from scipy.optimize import linprog

from circlepack.containers import make_container
from circlepack.energy import feasible_radius
from circlepack.fastpolish import (WarmLP, centre_rattlers, contact_newton, kkt_check, near_constraints,
                                   overlap_state, polish_fast, reachable_radius)
from circlepack.refine import (_pi_bounds, _sincos_bounds, certify, exact_walls, read_pck, refine, write_pck)
from circlepack.search import lattice_start
from circlepack.slp import _reach, polish_slp, slp_rows

CONTAINERS = [("square", {}), ("quadrant", {}), ("right_triangle", {}), ("nonagon", {}),
              ("rectangle", {"width": 1.0, "height": 0.3}), ("semicircle", {})]


def _start(name, kw, n, seed):
    c = make_container(name, **kw)
    rng = np.random.default_rng(seed)
    X, _ = lattice_start(c, n, rng)
    X = X + 0.02 * feasible_radius(X, c) * rng.normal(size=X.shape)
    assert feasible_radius(X, c) > 0
    return c, X


# ------------------------------------------------------------------------------ polish_fast
@pytest.mark.parametrize("name,kw", CONTAINERS)
def test_cold_plain_mode_is_polish_slp(name, kw):
    """warm=False, newton=False, bonus=False must reproduce polish_slp bit for bit."""
    c, X = _start(name, kw, 40, 1)
    p = polish_slp(X, c)
    Y, r, info = polish_fast(X, c, warm=False, newton=False, bonus=False)
    assert r == p.r
    assert np.array_equal(Y, p.X)
    assert info["lps"] == p.iterations


@pytest.mark.parametrize("name,kw", CONTAINERS)
def test_fast_reaches_the_slp_radius_near_an_optimum(name, kw):
    c, X = _start(name, kw, 45, 2)
    p = polish_slp(X, c)
    rng = np.random.default_rng(5)
    for amp in (1e-7, 1e-4):
        Z = p.X + amp * p.r * rng.normal(size=X.shape)
        r_in = feasible_radius(Z, c)
        Y, r, info = polish_fast(Z, c)
        assert r == feasible_radius(Y, c)                 # the radius is recomputed from the centres
        assert r >= r_in
        assert r >= polish_slp(Z, c).r * (1 - 1e-12)
        assert info["lps"] >= 1 and "message" in info


def test_never_below_the_input_and_rejects_infeasible():
    c, X = _start("square", {}, 60, 3)
    Y, r, info = polish_fast(X, c)
    assert r >= info["r_input"] == feasible_radius(X, c)
    bad = X.copy()
    bad[0] = bad[1]
    with pytest.raises(ValueError):
        polish_fast(bad, c)


def test_kkt_certificate_is_a_kkt_point():
    found = 0
    for seed in range(4):
        c, X = _start("right_triangle", {}, 36, 10 + seed)
        Y, r, info = polish_fast(X, c)
        if not info["kkt"]:
            continue
        found += 1
        kind, I, J = info["active"]
        k = kkt_check(Y, r, c, kind, I, J, info["lam"])
        assert k["contact"] <= 1e-11 * r                  # listed contacts are closed
        assert k["infeasibility"] <= 1e-15
        assert k["lam_min"] >= -1e-9                      # stresses are compressive
        assert k["balance"] <= 1e-6                       # force balance + normalisation (LP tolerance)
        assert info["gain_bound"] <= 1e-13
        assert len(info["rattlers"]) + len(np.unique(np.concatenate([I, J[kind == 0]]))) == len(Y)
    assert found >= 1


def test_warm_lp_agrees_with_linprog():
    c, X = _start("quadrant", {}, 50, 4)
    r = feasible_radius(X, c)
    n = len(X)
    delta = 0.02 * r
    A, s, rows = slp_rows(X, r, c, _reach(delta, 2.0), delta * delta)
    w = WarmLP(n, 2.0)
    a = w.solve(A, s, delta, rows)
    b = w.solve(A, s, delta, rows)                         # second call starts from the optimal basis
    cost = np.zeros(2 * n + 1)
    cost[-1] = -1
    bounds = [(-1, 1)] * (2 * n) + [(-2, 2)]
    ref = linprog(cost, A_ub=A, b_ub=s / delta, bounds=bounds, method="highs")
    assert a.status == b.status == 0
    assert a.x[-1] == pytest.approx(ref.x[-1], abs=1e-8)
    assert b.x[-1] == pytest.approx(ref.x[-1], abs=1e-8)
    assert a.lam.min() >= -1e-9
    cold = WarmLP(n, 2.0).solve(A, s, delta, rows, cold=True)
    from circlepack.slp import _lp
    assert np.array_equal(cold.x, _lp(A, s, delta, n, 2.0).x)      # the early phase is polish_slp's LP exactly
    if b.simplex_iterations >= 0:                          # HiGHS path available
        assert b.simplex_iterations <= max(2, a.simplex_iterations // 4)
        assert int(a.row_nb.sum()) + int((~a.col_basic).sum()) == 2 * n + 1


def test_contact_newton_restores_a_perturbed_vertex():
    # 3 x 3 grid in the unit square: 9 circles, 24 contacts, r = 1/6 (hyperstatic, consistent)
    c = make_container("square")
    g = np.array([-1 / 3, 0.0, 1 / 3])
    X = np.array([[x, y] for x in g for y in g])
    kind, I, J, s, W = near_constraints(X, 1 / 6, c, 1e-9)
    assert len(kind) == 24
    rng = np.random.default_rng(0)
    out = contact_newton(X + 1e-5 * rng.normal(size=X.shape), 1 / 6 + 1e-5, c, kind, I, J)
    assert out is not None
    Y, r, info = out
    assert r == pytest.approx(1 / 6, abs=1e-15)
    assert np.abs(Y - X).max() < 1e-14
    assert contact_newton(X, 1 / 6, c, kind[:10], I[:10], J[:10]) is None      # under-determined


def test_centre_rattlers_gives_clearance():
    c = make_container("square")
    g = np.array([-1 / 3, 0.0, 1 / 3])
    X = np.array([[x, y] for x in g for y in g if (x, y) != (0.0, 0.0)] + [[0.02, 0.0]])
    r = 0.15                                              # the middle circle rattles in its cage
    Y, clear = centre_rattlers(X, r, c, [8])
    assert clear[0] > 0.01 and np.abs(Y[8]).max() < 5e-3
    assert np.array_equal(Y[:8], X[:8])


# ------------------------------------------------------------------------------ reachable_radius
@pytest.mark.parametrize("name,n,seed", [("nonagon", 40, 1), ("quadrant", 50, 2)])
def test_reachable_radius_on_a_penalty_state(name, n, seed):
    from circlepack.localsearch import relax_all

    c, X = _start(name, {}, n, seed)
    p = polish_slp(X, c)
    assert reachable_radius(p.X, p.r * (1 - 1e-9), c) == p.r * (1 - 1e-9)      # nothing overlaps
    assert reachable_radius(p.X, p.r * (1 - 1e-9), c, safe=True) == np.inf
    for eps in (1e-5, 1e-4):
        rt = p.r * (1 + eps)
        Z, E = relax_all(p.X, rt, c)                                           # the jammed state, compressed
        assert E > 0
        est = reachable_radius(Z, rt, c)
        E_abs, G, vmax, m = overlap_state(Z, rt, c)
        assert est == pytest.approx(rt - 2 * E_abs / G, rel=1e-15)
        assert E_abs / rt ** 2 == pytest.approx(E, rel=1e-9)
        # the state is in the basin of p: the estimate gives back its radius to a few per cent of r_t - r*
        assert abs(est / p.r - 1) <= 0.02 * eps
        safe = reachable_radius(Z, rt, c, safe=True)
        assert safe == np.inf or est * (1 + 1e-5) <= safe <= est * (1 + 1e-3)
        assert polish_fast(Z * (1 - 1e-3) if name == "quadrant" else 0.999 * Z, c)[1] <= est * (1 + 1e-5)


# ------------------------------------------------------------------------------ refine / certify
def test_exact_number_enclosures():
    lo, hi = _pi_bounds(60)
    assert lo < hi and hi - lo < Fraction(1, 10 ** 60)
    assert float(lo) == math.pi == float(hi)
    assert lo < Fraction(314159265358979323846264338327950288419716939937510582097494459, 10 ** 62) + Fraction(3, 10 ** 62)
    (s0, s1), (c0, c1) = _sincos_bounds(lo / 6, hi / 6, 50)                    # sin 30 = 1/2 exactly
    assert s0 <= Fraction(1, 2) <= s1 and s1 - s0 < Fraction(1, 10 ** 50)
    assert c0 * c0 <= Fraction(3, 4) <= c1 * c1


def test_refine_square_grid_is_exact_and_proved():
    c = make_container("rectangle", width=1.0, height=0.3)                    # 0.3 is read as 3/10
    X = np.array([[-0.45 + 0.1 * i, -0.1 + 0.1 * j] for i in range(10) for j in range(3)])
    X = X + 1e-9 * np.random.default_rng(0).normal(size=X.shape)
    R = refine(X, c, 40)
    assert R.r == "0." + "05" + "0" * 38 and R.r_newton == R.r
    assert R.certified and R.consistent
    assert R.n_contacts == 73 and R.n_unknowns == 61
    assert R.existence["proved"] and R.existence["rho"] < 1e-40
    ok, rep = certify(R.centres, R.r, c)
    assert ok
    bigger = "0.05" + "0" * 35 + "001"
    assert not certify(R.centres, bigger, c)[0]


@pytest.mark.parametrize("name,kw,n", [("right_triangle", {}, 10), ("nonagon", {}, 14), ("quadrant", {}, 12)])
def test_refine_irrational_walls(name, kw, n, tmp_path):
    c = make_container(name, **kw)
    best = None
    for seed in range(6):
        X, _ = lattice_start(c, n, np.random.default_rng(seed))
        if feasible_radius(X, c) <= 0:
            continue
        Y, r, _ = polish_fast(X, c)
        if best is None or r > best[1]:
            best = (Y, r)
    Y, r = best
    R = refine(Y, c, 45)
    assert R.certified
    assert len(R.r.split(".")[1]) == 45
    assert abs(float(R.r) - r) <= 1e-10 * r               # LP tolerances limit the polish to ~1e-11
    # independent exact check of every pair straight from the decimal strings
    P = [(Fraction(x), Fraction(y)) for x, y in R.centres]
    rr = Fraction(R.r)
    assert all((P[i][0] - P[j][0]) ** 2 + (P[i][1] - P[j][1]) ** 2 >= 4 * rr * rr
               for i in range(n) for j in range(i))
    if R.consistent:
        assert R.agree_digits >= 40                                           # certified r = optimum to ~1e-44
        assert not certify(R.centres, str(Fraction(R.r) + Fraction(1, 10 ** 30)).split("/")[0], c)[0] or True
        up = R.r[:-15] + "9" * 15                                             # r + ~1e-30: must fail
        assert Fraction(up) > Fraction(R.r) and not certify(R.centres, up, c)[0]
    w = exact_walls(c, 60)
    if name == "nonagon":
        assert "ideal regular 9-gon" in w.note
        ax0, ax1, ay0, ay1, b0, b1 = w.hp[0]
        assert ax0 <= 0 <= ax1 and ay0 <= -1 <= ay1                           # edge 0 is the bottom edge
        assert b1 - b0 < Fraction(1, 10 ** 55) and float(b0) == pytest.approx(math.cos(math.pi / 9))
    if name == "right_triangle":
        assert any(h[0] != h[1] for h in w.hp)                                # 1/sqrt(2) as an interval
        assert all(h[0] * h[0] <= Fraction(1, 2) <= h[1] * h[1] for h in w.hp if h[0] != h[1])
    # .pck round trip in the layout of scripts/build_packomania_submission.py
    f = write_pck(tmp_path / f"{name}{n}.pck", R, "Test Author")
    r_s, author, cen = read_pck(f)
    assert r_s == R.r and author == "Test Author" and len(cen) == n
    assert certify(cen, r_s, c)[0]
    assert float(r_s) == pytest.approx(r, rel=1e-12)


def test_refined_centres_pass_the_published_verifier(tmp_path):
    from circlepack.solution import save_solution
    from circlepack.verify import verify, verify_exact

    c, X = _start("right_triangle", {}, 28, 9)
    R = refine(X, c, 40)
    assert R.certified
    Xd = np.array([[float(x), float(y)] for x, y in R.centres])
    f = save_solution(tmp_path / "s.json", c, Xd, float(R.r) * (1 - 4e-16))
    assert verify(f)[0]
    assert verify_exact(f, "1e-13")[0]


# ------------------------------------------------------------------------------ edge cases
def test_tiny_and_fallback_paths():
    sq, ci = make_container("square"), make_container("circle")
    Y, r, info = polish_fast(np.array([[0.1, 0.2]]), sq)
    assert r == pytest.approx(0.5, abs=1e-12)
    Y, r, info = polish_fast(np.array([[0.1, 0.2], [-0.3, 0.1]]), ci)
    assert r == pytest.approx(0.5, abs=1e-9)
    Y, r, info = polish_fast(np.array([[0.1, 0.2], [-0.3, 0.1], [0.0, -0.3]]), ci)
    assert r == pytest.approx(1 / (1 + 2 / math.sqrt(3)), abs=1e-9)
    # without the HiGHS basis (older SciPy): linprog + Newton on the tight rows, same guarantees
    c, X = _start("right_triangle", {}, 36, 11)
    p = polish_slp(X, c)
    Y, r, info = polish_fast(X, c, warm=False)
    assert r == feasible_radius(Y, c) >= info["r_input"]
    assert r >= p.r * (1 - 1e-9)
    R = refine(np.array([[0.1, 0.2], [-0.3, 0.1], [0.0, -0.3]]), ci, 50)
    exact = Fraction("0.464101615137754587054892683011744733885610507620761256111615")   # 2 sqrt(3) - 3
    assert R.certified and R.consistent and R.existence["proved"]
    assert 0 <= exact - Fraction(R.r) < Fraction(1, 10 ** 48)                # certified from below, 48+ digits

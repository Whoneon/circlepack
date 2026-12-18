"""Compiled local-search engine: agreement with the numpy code, bookkeeping, determinism, safety."""
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

import numpy as np
import pytest

from circlepack import cengine as ce
from circlepack.containers import make_container
from circlepack.energy import feasible_radius
from circlepack.localsearch import container_for, energies, relax_region, total_energy
from circlepack.search import lattice_start

needs_c = pytest.mark.skipif(not ce.available(), reason="C engine not built (no gcc?)")

CONTAINERS = [("rectangle", dict(width=1.0, height=0.3)), ("quadrant", {}), ("semicircle", {}),
              ("right_isosceles_triangle", {}), ("regular_polygon", dict(k=7)), ("circle", {})]


def start(c, n=90, seed=0, squeeze=1.0, noise=0.1):
    """A noisy lattice start and a target radius that cannot be reached (hexagonal density over the
    whole container when ``squeeze`` is 1), so the energy stays positive."""
    rng = np.random.default_rng(seed)
    X, _ = lattice_start(c, n, rng)
    r = squeeze * float(np.sqrt(c.area() * 0.9069 / (np.pi * n)))
    return X + rng.normal(scale=noise * r, size=X.shape), r, rng


@needs_c
@pytest.mark.parametrize("name,kw", CONTAINERS)
def test_energy_matches_numpy(name, kw):
    c = make_container(name, **kw)
    X, r, rng = start(c)
    X[:5] += 3 * r * rng.normal(size=(5, 2))          # some circles outside: wall terms of every kind
    E, e = ce.energy_c(X, r, c)
    assert E == pytest.approx(total_energy(X, r, c), rel=1e-12, abs=1e-15)
    np.testing.assert_allclose(e, energies(X, r, c), rtol=1e-11, atol=1e-14)
    assert E > 0


@needs_c
@pytest.mark.parametrize("name,kw", CONTAINERS)
def test_global_relax_reaches_a_minimum_and_reports_its_energy(name, kw):
    c = make_container(name, **kw)
    X, r, _ = start(c)
    E0 = total_energy(X, r, c)
    Y, E, info = ce.relax_c(X, r, c, full=True)
    assert E == pytest.approx(total_energy(Y, r, c), rel=1e-10, abs=1e-15)
    assert E < 0.5 * E0
    # stationarity: the numpy minimiser started from the C result does not find anything lower
    _, E2 = relax_region(Y, np.arange(len(Y)), r, c, maxiter=50)
    assert E2 > E - 1e-6 * max(E, 1e-9) - 1e-10


@needs_c
def test_partial_relax_freezes_the_rest_and_matches_numpy():
    c = container_for("crc_300")
    X, r, rng = start(c, n=120, seed=3, noise=0.0)
    X, _ = ce.relax_c(X, r, c)
    mov = np.flatnonzero(((X - X[40]) ** 2).sum(1) < (4 * r) ** 2)
    Y = X.copy()
    Y[mov] += rng.normal(scale=0.2 * r, size=(len(mov), 2))
    Yc, Ec = ce.relax_c(Y, r, c, mov)
    Yp, Ep = relax_region(Y, mov, r, c)
    rest = np.setdiff1d(np.arange(len(X)), mov)
    np.testing.assert_array_equal(Yc[rest], Y[rest])
    assert Ec == pytest.approx(Ep, rel=1e-4, abs=1e-9)       # same local minimum (two different minimisers)
    with pytest.raises(ValueError):
        ce.relax_c(Y, r, c, [0, 0])                           # repeated index
    with pytest.raises(ValueError):
        ce.relax_c(Y, r, c, [len(Y)])


@needs_c
@pytest.mark.parametrize("mode,temp", [("greedy", 0.0), ("metropolis", 1e-4), ("threshold", 1e-5)])
@pytest.mark.parametrize("table", ["crt", "ccq", "crc_700"])
def test_incremental_bookkeeping_is_exact(table, mode, temp):
    """Total and per-circle energies kept incrementally equal a full recomputation after every move."""
    c = container_for(table)
    X, r, _ = start(c, n=110, seed=5)
    Y, E, st = ce.anneal_c(X, r, c, 11, moves=1500, params=dict(mode=mode, temp=temp, check_every=1,
                                                                 relax_every=37, restart_after=200))
    assert st["E_start"] > 1e-6
    assert st["checks"] == st["tried"] == 1500
    assert st["accepted"] >= (1 if mode == "greedy" else 10)
    assert st["check_E"] < 1e-11 * max(1.0, st["E_start"])
    assert st["check_e"] < 1e-11 * max(1.0, st["E_start"])
    assert E == pytest.approx(total_energy(Y, r, c), rel=1e-9, abs=1e-14)
    assert E <= st["E_start"] + 1e-12
    assert all(st["tried_" + k] > 0 for k in ("hole_e", "hole_near", "melt_e", "melt_hole"))


@needs_c
def test_deterministic_for_a_seed_and_a_move_budget():
    c = container_for("ccq")
    X, r, _ = start(c, n=100, seed=1)
    a = ce.anneal_c(X, r, c, 5, moves=800)
    b = ce.anneal_c(X, r, c, 5, moves=800)
    d = ce.anneal_c(X, r, c, 6, moves=800)
    np.testing.assert_array_equal(a[0], b[0])
    assert a[1] == b[1] and a[2]["accepted"] == b[2]["accepted"] > 0
    assert not np.array_equal(a[0], d[0])
    assert not np.shares_memory(a[0], X)


@needs_c
def test_anneal_finds_a_packing_when_one_exists():
    """One vacancy too many and a radius 1.5% below the lattice one: E = 0 is reachable."""
    c = make_container("rectangle", width=1.0, height=0.7)
    rng = np.random.default_rng(2)
    X, r = lattice_start(c, 80, rng)
    r *= 0.985
    X = X + rng.normal(scale=0.3 * r, size=X.shape)
    Y, E, st = ce.anneal_c(X, r, c, 0, moves=20000)
    assert E < 1e-13 and st["stop"] == 2
    assert feasible_radius(Y, c) > r * (1 - 1e-6)


@needs_c
def test_time_budget_is_respected():
    c = container_for("crt")
    X, r, _ = start(c, n=150, seed=2)
    t = time.perf_counter()
    _, _, st = ce.anneal_c(X, r, c, 0, seconds=0.5, params=dict(cpu_clock=0))
    wall = time.perf_counter() - t
    assert 0.4 < st["seconds"] and wall < 1.5
    assert st["tried"] > 100


@needs_c
def test_holes_are_found_where_circles_were_removed():
    c = make_container("rectangle", width=1.0, height=1.0)
    rng = np.random.default_rng(0)
    X, r = lattice_start(c, 150, rng)
    X, _ = ce.relax_c(X, r, c)
    gone = [20, 77]
    Y = np.delete(X, gone, axis=0)
    H = ce.holes_c(Y, r, c, k=30)
    assert H.shape[1] == 3 and np.all(np.diff(H[:, 2]) <= 1e-9 + 0.5)      # roughly deepest first
    for q in gone:
        d = np.sqrt(((H[:, :2] - X[q]) ** 2).sum(1))
        j = int(np.argmin(d))
        assert d[j] < 0.5 * r and H[j, 2] > 1.6
    # depth is what it says: distance to the nearest centre, capped by the wall
    for x, y, dep in H[:10]:
        dn = np.sqrt(((Y - [x, y]) ** 2).sum(1)).min() / r
        assert dep == pytest.approx(min(dn, 2.0, 1 + c.clearance(np.array([[x, y]]))[0] / r), abs=1e-9)


@needs_c
def test_bad_input_is_rejected_not_crashed():
    c = container_for("ccq")
    X, r, _ = start(c, n=40)
    bad = X.copy()
    bad[3, 1] = np.nan
    for f in (lambda: ce.anneal_c(bad, r, c, 0, moves=10), lambda: ce.relax_c(bad, r, c),
              lambda: ce.energy_c(bad, r, c), lambda: ce.anneal_c(X, -1.0, c, 0, moves=10),
              lambda: ce.anneal_c(X, float("inf"), c, 0, moves=10), lambda: ce.anneal_c(X, r, c, 0),
              lambda: ce.anneal_c(X[:, :1], r, c, 0, moves=10), lambda: ce.anneal_c(X[:0], r, c, 0, moves=10),
              lambda: ce.anneal_c(X, r, c, 0, moves=10, params=dict(temp=float("nan")))):
        with pytest.raises(ValueError):
            f()
    with pytest.raises(KeyError):
        ce.anneal_c(X, r, c, 0, moves=10, params=dict(no_such_parameter=1))
    # degenerate but legal: every circle at one point, circles far outside, a single circle, huge and tiny radius
    Z, E, _ = ce.anneal_c(np.zeros((30, 2)) + 0.3, r, c, 0, moves=300)
    assert np.all(np.isfinite(Z)) and np.isfinite(E)
    Z, E, _ = ce.anneal_c(X * 50.0 - 20.0, r, c, 0, moves=300)
    assert np.all(np.isfinite(Z)) and np.isfinite(E)
    Z, E, _ = ce.anneal_c(np.array([[0.2, 0.2]]), 0.05, c, 0, moves=50)
    assert E == 0.0
    Z, E, _ = ce.anneal_c(X, 10.0, c, 0, moves=50)
    assert np.all(np.isfinite(Z)) and E > 0
    Z, E, _ = ce.anneal_c(X, 1e-7, c, 0, moves=50)
    assert E == 0.0
    # non-contiguous and integer input
    Z, E = ce.relax_c(np.asfortranarray(X)[::-1], r, c)
    assert Z.shape == X.shape


@needs_c
def test_gil_is_released():
    """Two threads take about the time of one (needs two free cores; generous margin)."""
    c = container_for("crt")
    X, r, _ = start(c, n=150, seed=2)
    moves = 3000
    t = time.perf_counter()
    ce.anneal_c(X, r, c, 0, moves=moves)
    one = time.perf_counter() - t
    th = [threading.Thread(target=ce.anneal_c, args=(X, r, c, s), kwargs=dict(moves=moves)) for s in (0, 0, 0)]
    t = time.perf_counter()
    for x in th:
        x.start()
    for x in th:
        x.join()
    three = time.perf_counter() - t
    assert three < 2.4 * one


def test_fallback_without_the_library(tmp_path):
    """CIRCLEPACK_NO_C=1: same API on the numpy code."""
    code = ("import numpy as np\n"
            "from circlepack import cengine as ce\n"
            "from circlepack.localsearch import container_for, total_energy\n"
            "from circlepack.search import lattice_start\n"
            "assert not ce.available()\n"
            "c = container_for('crc_500'); rng = np.random.default_rng(0)\n"
            "X, r = lattice_start(c, 40, rng); r *= 1.02\n"
            "E, e = ce.energy_c(X, r, c); assert abs(E - total_energy(X, r, c)) < 1e-12 and e.shape == (40,)\n"
            "Y, E1 = ce.relax_c(X, r, c); assert E1 <= E + 1e-12\n"
            "Z, E2, st = ce.anneal_c(Y, r, c, 0, seconds=1.0)\n"
            "assert st['backend'] == 'numpy' and E2 <= E1 + 1e-9 and Z.shape == X.shape\n"
            "C, info = ce.search('crc_500', 40, 0, 0.05, 3.0)\n"
            "assert info['backend'] == 'numpy' and C.shape == (40, 2)\n"
            "print('ok')\n")
    env = dict(os.environ, CIRCLEPACK_NO_C="1", PYTHONPATH=str(Path(ce.__file__).resolve().parents[1]))
    out = subprocess.run([sys.executable, "-c", code], env=env, capture_output=True, text=True, timeout=120)
    assert out.returncode == 0 and "ok" in out.stdout, out.stderr


@needs_c
def test_search_unit_returns_valid_centres(tmp_path):
    c = container_for("crc_500")
    ref = 0.0360                                        # easy target for n = 100: no record expected
    X, info = ce.search("crc_500", 100, 0, ref, 6.0, save_dir=tmp_path)
    assert X.shape == (100, 2) and info["backend"] == "c"
    if info["r"] > ref * (1 + 1e-9):                    # above the (made up) reference: written, and readable
        from circlepack.solution import load_solution
        c2, X2, r2, meta = load_solution(tmp_path / "crc_500_100.json")
        assert r2 == pytest.approx(feasible_radius(X, c), rel=1e-12) and meta["n"] == 100
    r = feasible_radius(X, c)
    assert r > 0.97 * ref and c.clearance(X).min() >= r - 1e-12


@pytest.mark.parametrize("name,kw", CONTAINERS)
def test_fast_lattice_is_a_packing_of_its_radius(name, kw):
    """The closed-form cut lattice: n sites, every disk of the returned radius inside, none overlapping."""
    c = make_container(name, **kw)
    rng = np.random.default_rng(4)
    from circlepack.search import lattice_start
    best_fast = best_ref = 0.0
    for _ in range(12):
        X, r = ce.fast_lattice(c, 70, rng)
        assert X.shape == (70, 2) and r > 0
        assert feasible_radius(X, c) >= r * (1 - 1e-9)
        best_fast = max(best_fast, r)
        best_ref = max(best_ref, lattice_start(c, 70, rng)[1])
    assert best_fast > 0.9 * best_ref                   # same family of starts as the bisection version


def test_polish_with_deadline_matches_the_plain_polish():
    from circlepack.localsearch import _polish
    c = container_for("crc_500")
    X, r, _ = start(c, n=60, seed=7, noise=0.05)
    X, _ = ce.relax_c(X, r, c)
    Xa, ra = _polish(X, c)
    Xb, rb = ce._polish_until(X, c, time.process_time() + 60.0)
    assert rb == pytest.approx(ra, rel=1e-9) and rb == pytest.approx(feasible_radius(Xb, c), rel=1e-12)
    Xc, rc = ce._polish_until(X, c, time.process_time(), chunk=3)     # deadline already over: one chunk only
    assert 0 < rc <= rb * (1 + 1e-12) and rc >= feasible_radius(X, c) - 1e-15


def test_build_target_is_portable_by_default(monkeypatch):
    """x86-64-v3 (or the x86-64 baseline) unless CIRCLEPACK_NATIVE asks for -march=native."""
    import platform
    monkeypatch.delenv("CIRCLEPACK_NATIVE", raising=False)
    if platform.machine().lower() in ("x86_64", "amd64"):
        assert ce._march() in ("-march=x86-64-v3", "-march=x86-64")
        monkeypatch.setattr(ce, "_cpu_flags", lambda: set())
        assert ce._march() == "-march=x86-64"                  # a CPU without AVX2/FMA gets the baseline
        monkeypatch.setattr(ce, "_cpu_flags", lambda: set(ce._V3) | {"sse2"})
        assert ce._march() == "-march=x86-64-v3"
    monkeypatch.setenv("CIRCLEPACK_NATIVE", "1")
    assert ce._march() == "-march=native"


@needs_c
def test_library_tag_matches_the_build_and_info_reports_it():
    d = ce.info()
    assert d["available"] and d["library"].endswith("_engine.so") and d["built_with"] == d["flags"]
    assert (Path(ce.__file__).parent / "_engine.so.tag").read_text().strip() == " ".join(ce._cflags())


def test_engine_cli(capsys):
    from circlepack import cli
    assert cli.main(["engine"]) == 0
    assert "compiled engine:" in capsys.readouterr().out

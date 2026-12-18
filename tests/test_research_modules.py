import math

import numpy as np
import pytest

from circlepack.containers import rectangle, semicircle
from circlepack.edges import EdgeProblem, assemble, edge_sites, row_heights, strip_count
from circlepack.energy import feasible_radius
from circlepack.freerect import (density, families, family_sites, local_relax_unit, normalize, polish_free,
                                 to_packomania)
from circlepack.localsearch import (_region_energy, anneal, container_for, energies, relax_region, total_energy)


# ------------------------------------------------------------------ free aspect ratio
@pytest.mark.parametrize("n", [12, 39, 150])
def test_family_formula_matches_coordinates(n):
    for f in families(n, 3)[:12]:
        X = family_sites(f)
        assert len(X) == n + f.surplus
        d = np.linalg.norm(X[:, None] - X[None], axis=2)[np.triu_indices(len(X), 1)]
        assert d.min() >= 2 - 1e-12
        a, b = np.ptp(X, axis=0)
        assert n * math.pi / ((a + 2) * (b + 2)) == pytest.approx(f.density, rel=1e-12)


def test_best_family_reproduces_published_density():
    # Packomania crc_var: n = 39 and n = 151 are perfect hexagonal strips
    assert families(151)[0].density == pytest.approx(0.870005614185, abs=1e-10)


def test_polish_free_is_monotone_and_feasible():
    rng = np.random.default_rng(1)
    X = normalize(rng.random((20, 2)) * 12)
    d0 = density(X)
    Y, d = polish_free(X)
    assert d > d0 and density(Y) == pytest.approx(d, rel=1e-13)
    C, r, h = to_packomania(Y)
    assert h <= 1 + 1e-12
    assert feasible_radius(C, rectangle(1.0, h)) == pytest.approx(r, rel=1e-12)


# ------------------------------------------------------------------ strip ends
def test_strip_count_and_perfect_assembly():
    pr = (0, 1, 0, 1, 0)
    n, psi = strip_count(pr, 40)
    assert psi == pr and n == 3 * 21 + 2 * 20
    X = assemble(pr, 40, None, None, 8)
    assert len(X) == n and np.ptp(X[:, 0]) == 40


def test_monovacancy_saving_three_rows():
    """The published relaxed vacancy (n = 49): a side moves in by 0.13879."""
    P = EdgeProblem((0, 1, 0), 1)
    rng = np.random.default_rng(0)
    best, bx = max((P.solve(P.start(rng))[::-1] for _ in range(40)), key=lambda t: t[0])
    assert best == pytest.approx(0.138790, abs=2e-5)
    X = assemble((0, 1, 0), 32, bx, None, P.depth)
    assert len(X) == strip_count((0, 1, 0), 32)[0] - 1 == 49
    assert density(normalize(X)) == pytest.approx(0.832002662, abs=2e-7)


def test_edge_sites_do_not_overlap():
    for pr in [(0, 1, 0, 1), (0, 1, 1, 0)]:
        X = edge_sites(pr, 4)
        d = np.linalg.norm(X[:, None] - X[None], axis=2)[np.triu_indices(len(X), 1)]
        assert d.min() >= 2 - 1e-12 and X[:, 1].max() == row_heights(pr)[-1]


# ------------------------------------------------------------------ local search at fixed radius
@pytest.mark.parametrize("c", [rectangle(1.0, 0.4), semicircle()], ids=["rect", "semicircle"])
def test_region_energy_accounts_for_total(c):
    rng = np.random.default_rng(3)
    X = c.sample(80, rng)
    r = 0.07 * math.sqrt(c.area())
    mov = np.arange(0, 80, 5)
    Y = X.copy()
    Y[mov] += rng.normal(scale=0.5 * r, size=(len(mov), 2))
    a = total_energy(Y, r, c) - total_energy(X, r, c)
    b = _region_energy(Y, mov, r, c) - _region_energy(X, mov, r, c)
    assert a == pytest.approx(b, rel=1e-9)
    assert energies(X, r, c).sum() >= total_energy(X, r, c)
    Z = X.copy()
    Z[mov], e = relax_region(X, mov, r, c)
    assert total_energy(Z, r, c) <= total_energy(X, r, c) + 1e-12
    assert np.array_equal(np.delete(Z, mov, 0), np.delete(X, mov, 0))


def test_anneal_lowers_energy():
    c = container_for("crc_400")
    rng = np.random.default_rng(4)
    X = c.sample(60, rng)
    r = 0.0415
    _, e0 = relax_region(X, np.arange(60), r, c)
    Y, e, st = anneal(X, r, c, rng, 3.0)
    assert e <= e0 and st["tried"] > 0
    assert e == pytest.approx(total_energy(Y, r, c), rel=1e-6, abs=1e-12)


def test_local_relax_unit_keeps_the_rest():
    rng = np.random.default_rng(5)
    X = rng.random((30, 2)) * 10
    mov = np.array([1, 4, 7])
    Y, e = local_relax_unit(X, mov, (10.0, 10.0))
    assert np.array_equal(np.delete(Y, mov, 0), np.delete(X, mov, 0)) and e >= 0

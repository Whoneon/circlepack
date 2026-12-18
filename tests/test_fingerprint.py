"""Structural fingerprints (circlepack.fingerprint): fast, a 60-circle quadrant."""
import numpy as np
import pytest

from circlepack.fingerprint import coarse_family, dissimilarity, family, lattice_angle
from circlepack.localsearch import container_for, relax_all
from circlepack.search import lattice_start

N = 60


@pytest.fixture(scope="module")
def state():
    c = container_for("ccq")
    X, rl = lattice_start(c, N, np.random.default_rng(0))
    r = rl * 1.02
    return c, r, relax_all(X, r, c)[0]


def test_identical_and_mirrored_states_are_the_same(state):
    c, r, X = state
    M = X[:, ::-1].copy()                                  # mirror in the diagonal: a symmetry of the quadrant
    assert dissimilarity(X, X, r, c) == 0.0
    assert dissimilarity(X, M, r, c) < 1e-9


def test_family_ignores_strain_and_sees_a_moved_circle(state):
    c, r, X = state
    assert family(X, r, c)[0] == family(X + 1e-4 * r, r, c)[0]
    rows, defects = family(X, r, c)
    assert sum(rows) == N and defects >= 0
    assert isinstance(coarse_family(X, r, c), tuple) and len(coarse_family(X, r, c)) == 2
    Y = X.copy()
    Y[0] = Y[1] + 0.3 * r                                  # a circle taken out of its row
    assert dissimilarity(X, Y, r, c) > 0.0


def test_lattice_angle_of_a_hexagonal_patch():
    i, j = np.meshgrid(np.arange(8), np.arange(8), indexing="ij")
    H = np.column_stack([(i + 0.5 * (j % 2)).ravel(), (j * np.sqrt(3) / 2).ravel()])
    for deg in (0.0, 10.0, 25.0):
        t = np.radians(deg)
        R = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
        a = np.degrees(lattice_angle(H @ R.T, 0.5))
        assert min(abs(a - deg) % 60, 60 - abs(a - deg) % 60) < 1e-6
    assert lattice_angle(np.array([[0.0, 0.0], [10.0, 0.0]]), 0.5) == 0.0

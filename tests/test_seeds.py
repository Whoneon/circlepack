"""Tests of the December 2026 structure work: weakness signals, fault strips, constructive seeds."""
import math

import numpy as np
import pytest
from scipy.spatial import cKDTree

from circlepack.containers import rectangle
from circlepack.energy import feasible_radius
from circlepack.faults import MAX_SAVING, slip_for, zigzag_best, zigzag_sites
from circlepack.localsearch import container_for, total_energy
from circlepack.seeds import (add_sites, candidates, convert, declash, fix_count, hex_sites, rect_lattices,
                              remove_sites, search, seeds, strained_rows)
from circlepack.structure import describe, grains, overlap, psi6, rows, same_structure
from circlepack.weakness import (defect, features, inner_body, lattice_sites, oler, radius_for_defect, rect_envelope)

S3 = math.sqrt(3.0)


# ------------------------------------------------------------------ weakness
@pytest.mark.parametrize("table", ["crc_700", "csq", "crt", "ccq", "csc", "cci", "chx"])
def test_inner_body_matches_sampling(table):
    c = container_for(table)
    r = 0.06
    lo, hi = c.bounding_box()
    rng = np.random.default_rng(0)
    P = lo + rng.random((400_000, 2)) * (hi - lo)
    area = float(np.mean(c.clearance(P) >= r) * np.prod(hi - lo))
    A, per = inner_body(table, r)
    assert A == pytest.approx(area, rel=0.01)
    A2, _ = inner_body(table, r + 1e-4)                       # dA/dr = -perimeter
    assert (A - A2) / 1e-4 == pytest.approx(per, rel=0.01)


def test_oler_bounds_real_packings():
    assert oler("csq", 0.5) == pytest.approx(1.0)
    # a perfect hexagonal strip touching all four walls has no defect beyond the half circles of the short rows
    r, p, q = 0.02, 9, 20
    W, H = 2 * r * q, 2 * r + (p - 1) * S3 * r
    n = p * q - p // 2
    A, P = (W - 2 * r) * (H - 2 * r), 2 * (W + H - 4 * r)
    bound = A / (2 * S3 * r * r) + P / (4 * r) + 1
    assert n <= bound + 1e-9 and bound - n < p / 2 + 1
    assert defect("crc_700", 100, 0.04) > 0
    r0 = radius_for_defect("crc_700", 100, 5.0, 0.04)
    assert defect("crc_700", 100, r0) == pytest.approx(5.0, abs=1e-6)


def test_rect_envelope_constructions_are_packings():
    env, how = rect_envelope(1.0, 0.7, 150)
    assert np.all(np.diff(env[1:]) <= 1e-15)                  # non-increasing in n
    c = rectangle(1.0, 0.7)
    for n in (37, 60, 100, 150):
        X = lattice_sites(1.0, 0.7, how[n], env[n])
        assert len(X) == how[n][4] >= n
        assert feasible_radius(X, c) >= env[n] * (1 - 1e-9)


def test_features_flag_a_lowered_record():
    table = "crc_700"
    radii = {n: radius_for_defect(table, n, 6.0 + 0.05 * math.sin(n), 0.5 / math.sqrt(n)) for n in range(40, 121)}
    radii[80] *= 1 - 8e-3
    F = features(table, radii)
    assert max(F, key=lambda n: F[n]["excess_med"]) == 80
    assert F[80]["excess_med"] == pytest.approx(8e-3, rel=0.35)
    assert F[80]["mono"] > 0 and F[79]["mono"] == 0          # r(81) > r(80): removing a circle beats it
    assert all(f["defect"] > 0 for f in F.values())


# ------------------------------------------------------------------ glide faults
def test_slip_limits():
    assert slip_for(0.0) == (0.0, 0.0)
    s, dx = slip_for(MAX_SAVING)
    assert s == pytest.approx(0.5, abs=1e-6) and dx == pytest.approx(S3 - 1, abs=1e-6)
    s1, dx1 = slip_for(0.3)
    assert 0 < s1 < 0.5 and 0.3 < dx1 < S3 * 0.3 + 1e-9       # cheaper than uniform strain (dx = sqrt(3) dy)
    with pytest.raises(ValueError):
        slip_for(0.8)


@pytest.mark.parametrize("L,D,rho", [(1.0, 0.8, 0.0234), (1.0, 0.7, 0.02403), (1.0, 0.8, 0.0233), (0.7, 1.0, 0.02768)])
def test_zigzag_strip_is_an_exact_packing_with_one_more_row(L, D, rho):
    gaps = (D - 2 * rho) / (S3 * rho)
    m = int(gaps) + 1
    assert (m - gaps) * S3 <= MAX_SAVING                      # a fault can save the missing height
    P = zigzag_best(L, D, rho, nx=6)
    d = cKDTree(P).query(P, k=2)[0][:, 1]
    assert d.min() >= 2 * rho * (1 - 1e-12)
    assert feasible_radius(P, rectangle(L, D)) >= rho * (1 - 1e-12)
    assert len(np.unique(np.round(P[:, 1] / rho, 6))) > m     # more levels than rows of the plain strip
    plain = sum(int((L - 2 * rho - (j % 2) * rho) / (2 * rho) + 1e-9) + 1 for j in range(m))
    assert len(P) >= plain and (len(P) > plain or L < D)       # the gain needs a strip longer than a period


def test_zigzag_reduces_to_plain_strip_when_rows_fit():
    rho = 0.02
    D = 2 * rho + 7 * S3 * rho * 1.001                        # 8 rows fit, the next one needs 1.73 radii
    P = zigzag_sites(1.0, D, rho, 8)
    assert len(np.unique(np.round(P[:, 1] / rho, 6))) == 8
    assert len(zigzag_sites(1.0, D, rho, 9)) == 0


# ------------------------------------------------------------------ structure
def _patch(theta=0.0, k=9):
    e1 = np.array([math.cos(theta), math.sin(theta)])
    e2 = np.array([math.cos(theta + math.pi / 3), math.sin(theta + math.pi / 3)])
    return np.array([i * e1 + j * e2 for i in range(-k, k + 1) for j in range(-k, k + 1)])


@pytest.mark.parametrize("deg", [0.0, 10.0, 30.0])
def test_orientation_of_a_lattice_patch(deg):
    X = _patch(math.radians(deg))
    psi, k = psi6(X, 0.5)
    assert np.abs(psi[k == 6]).min() > 0.999
    lab, info = grains(X, 0.5)
    assert len(info) == 1 and info[0]["size"] >= (k == 6).sum()
    d = abs(info[0]["angle"] - deg)
    assert min(d, 60 - d) < 0.5


def test_rows_and_overlap_and_same_structure():
    c = rectangle(1.0, 0.7)
    rho = 0.03
    X = hex_sites(c, [-0.5 + rho, -0.35 + rho], [1.0, 0.0], 2 * rho, S3 * rho, rho)
    assert list(rows(X, rho, 0.0)) == [16] * 13 and len(rows(X, rho, 90.0)) == 32
    assert overlap(X, X + 0.1 * rho, rho) == 1.0 and overlap(X, X + [rho, 0], rho) == 0.0
    k = same_structure(X, X, rho, c)
    assert k["overlap"] == 1.0 and k["angle_kept"] and k["grain_kept"] > 0.99
    d = describe(X, rho, c)
    assert d["n_grains"] == 1 and abs(d["main_angle"]) < 0.5 and d["vacancies"] == 0
    Y = np.delete(X, len(X) // 2, axis=0)
    assert describe(Y, rho, c)["vacancies"] == 1


# ------------------------------------------------------------------ seeds
def test_strained_rows_kinds():
    rho = 0.02
    D = 2 * rho + 8.4 * S3 * rho
    p, a, b, kind = strained_rows(D, rho, 0)
    assert (p, kind) == (9, "T") and a == 2 * rho and b > S3 * rho
    p, a, b, kind = strained_rows(D, rho, 1)
    assert (p, kind) == (10, "S") and a > 2 * rho and b < S3 * rho
    assert (a / 2) ** 2 + b ** 2 == pytest.approx(4 * rho * rho)
    for lat in rect_lattices(1.0, 0.7, 0.03):
        X = hex_sites(rectangle(1.0, 0.7), lat["origin"], lat["u"], lat["a"], lat["b"], 0.03)
        assert feasible_radius(X, rectangle(1.0, 0.7)) >= 0.03 * (1 - 1e-9)      # every lattice is a packing


def test_count_repair_keeps_the_bulk_intact():
    c = rectangle(1.0, 0.7)
    rho = 0.03
    rng = np.random.default_rng(0)
    X = hex_sites(c, [-0.5 + rho, -0.35 + rho], [1.0, 0.0], 2 * rho, S3 * rho, rho)
    Y = remove_sites(X, 5, rho, c, rng)
    gone = X[cKDTree(Y).query(X)[0] > 1e-9]
    assert len(Y) == len(X) - 5 and len(gone) == 5
    assert c.clearance(gone).max() < 2.5 * rho                                   # removed at the rim, not in the bulk
    hole = X[len(X) // 2]
    Z = add_sites(np.delete(X, len(X) // 2, axis=0), 1, rho, c, rng)
    assert np.linalg.norm(Z[-1] - hole) < 0.5 * rho                              # the vacancy is filled first
    assert len(fix_count(X, len(X) + 3, rho, c, rng)) == len(X) + 3
    assert len(convert(X, c, len(X) - 2, rho, rng)) == len(X) - 2
    W = convert(X, rectangle(1.0, 0.8), len(X), rho, rng, source=c)             # neighbouring aspect ratio
    assert len(W) == len(X) and rectangle(1.0, 0.8).clearance(W).min() > 0
    P = np.vstack([X, X[:3] + 0.2 * rho])
    assert len(declash(P, rho)) == len(X)
    # an overlapping circle is the first to go
    assert len(remove_sites(P, 3, rho, c, rng)) == len(X) and total_energy(remove_sites(P, 3, rho, c, rng), rho, c) < 1e-12


@pytest.mark.parametrize("table,n", [("crc_700", 90), ("crt", 70), ("ccq", 60)])
def test_seeds_api(table, n):
    c = container_for(table)
    r_t = 0.93 * math.sqrt(c.area() / (n * 2 * S3))
    rng = np.random.default_rng(1)
    C = candidates(table, n, r_t, rng, maxiter=60)
    assert len(C) >= 3 and [t["energy"] for t in C] == sorted(t["energy"] for t in C)
    S = seeds(table, n, r_t, np.random.default_rng(1), k=3, maxiter=60)
    assert len(S) == 3 and all(X.shape == (n, 2) for X in S)
    assert all(c.clearance(X).min() > 0 for X in S)
    assert total_energy(S[0], r_t, c) == pytest.approx(C[0]["energy"], rel=1e-6, abs=1e-12)


def test_zigzag_seed_is_the_best_start_of_crc_700_330():
    # crc_700, n = 330: the fault strip has 328 sites at a radius above the published record (0.0240308863...);
    # with two more circles it relaxes to (almost) no overlap, far below every strained lattice
    r_t = 0.024030886322337148 * (1 + 1e-4)
    C = candidates("crc_700", 330, r_t, np.random.default_rng(0))
    assert "Z" in C[0]["name"] and C[0]["energy"] < 1e-4
    plain = min(t["energy"] for t in C if "Z" not in t["name"])
    assert plain > 10 * C[0]["energy"]


def test_baseline_search_is_instrumented():
    from circlepack.seeds import baseline_search, search_unit

    env, _ = rect_envelope(1.0, 0.7, 60)
    X, info = baseline_search("crc_700", 60, 0, float(env[60]), 3.0)
    assert X.shape == (60, 2) and info["seed"] == "lattice_start" and "overlap" in info["keep"]
    out = search_unit("crc_700", 60, 1, float(env[60]), [], 3.0)
    assert out["mode"].startswith("seed:") and len(out["sols"][0][1]) == 60


def test_search_unit_runs_and_reports():
    env, _ = rect_envelope(1.0, 0.7, 60)
    X, info = search("crc_700", 60, 0, float(env[60]), 4.0)
    assert X.shape == (60, 2) and feasible_radius(X, rectangle(1.0, 0.7)) > 0.97 * env[60]
    assert {"seed", "seed_energy", "keep", "ratchets", "energy"} <= set(info)
    assert 0.0 <= info["keep"]["overlap"] <= 1.0


def test_two_grain_envelope_is_a_coarse_lower_bound():
    from circlepack.weakness import two_grain_envelope

    env, _ = rect_envelope(1.0, 0.7, 80)
    two = two_grain_envelope(1.0, 0.7, 80)
    assert np.all(np.diff(two[1:]) <= 1e-15) and np.all(two[30:] > 0)
    # with a rigid 2 r interface two grains hardly ever beat one (radius grid: 4e-4 resolution)
    assert np.all(two[30:] <= env[30:] * 1.02) and np.median(two[30:] / env[30:]) > 0.98


@pytest.mark.parametrize("starts", ["lattice", "seeds", "mixed"])
def test_race_of_short_arms(starts):
    from circlepack.seedrace import race

    env, _ = rect_envelope(1.0, 0.7, 60)
    X, info = race("crc_700", 60, 0, float(env[60]), 3.0, starts=starts, save_dir=None)
    assert X.shape == (60, 2) and feasible_radius(X, rectangle(1.0, 0.7)) > 0.97 * env[60]
    assert info["n_seeds"] == (0 if starts == "lattice" else info["arms"] if starts == "seeds" else info["n_seeds"])
    assert (starts == "lattice") == info["winner"].startswith("lattice") or starts == "mixed"
    assert info["cpu"] < 6.0


def test_race_unit_for_the_driver():
    from circlepack.seedrace import raw_seeds, search_unit

    c = rectangle(1.0, 0.7)
    env, _ = rect_envelope(1.0, 0.7, 90)
    R = raw_seeds(c, 90, float(env[90]) * 1.001, np.random.default_rng(0))
    assert len(R) > 5 and all(X.shape == (90, 2) for _, X in R)
    out = search_unit("crc_700", 60, 0, float(env[60]), [], 3.0)
    assert out["mode"].startswith("race:") and len(out["sols"][0][1]) == 60 and out["sols"][0][0] > 0

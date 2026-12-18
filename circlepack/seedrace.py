"""Constructive seeds as arms of the compiled engine's race (:mod:`circlepack.cengine`).

``cengine.search`` relaxes about a hundred cut lattices, anneals each for a fraction of a second, and keeps
the best quarter three times (successive halving on the energy reached), raising the target radius whenever
an arm reaches energy zero. An anneal settles in the basin of its start, so the starts decide. Here the same
race runs with other arms:

    race(table, n, seed, ref, seconds, starts="lattice")   the engine's unit (same code path, for the comparison)
    race(..., starts="seeds")                               only the constructive seeds of :mod:`circlepack.seeds`
    race(..., starts="mixed", share=0.5)                    the best seeds for a share of the arms, lattices for the rest

``race_lattice``, ``race_seeds`` and ``race_mixed`` are the same with a fixed ``starts``.
All budgets are CPU seconds of the process and include the generation of the seeds. ``info`` tells where the
winner came from (``winner``), which starts led after the first stage (``lead``) and how much of the winner's
start survives (``keep``).

Measured on 17 December 2026 (60 s units; 12 targets with n = 215..400 in crt, ccq, csc and six rectangles):
full benchmark set, 3 seeds: lattice mean best +5.3e-4 / mean median +4.4e-4 / 27 of 36 beat; seeds
+3.1e-4 / +2.5e-4 / 31 (they fail in the semicircle); mixed +6.0e-4 / +5.9e-4 / 29, better than lattice in
19 units and worse in 7, the winner being a seed in 23 of 36. On 24 random cells: mixed beats 15 references,
lattice 12 (better in 11 cells, worse in 3). Hence ``mixed`` is the default.
"""
from __future__ import annotations

import math
import os
import time

import numpy as np

from . import cengine as ce
from .containers import Container
from .localsearch import container_for
from .seeds import _generic_raw, _rect_raw, _zigzag_raw
from .structure import same_structure

__all__ = ["raw_seeds", "race", "race_lattice", "race_seeds", "race_mixed", "search_unit"]


def raw_seeds(c: Container, n: int, r_t: float, rng: np.random.Generator) -> list[tuple[str, np.ndarray]]:
    """One round of constructive seeds, not relaxed (names as in :func:`circlepack.seeds.candidates`)."""
    is_rect = c.n_disks == 0 and c.n_halfplanes == 4 and c.spec.get("type") in ("rectangle", "square")
    raw = _zigzag_raw(c, n, r_t, rng) + _rect_raw(c, n, r_t, rng) if is_rect else _generic_raw(c, n, r_t, rng)
    return [(name, X) for name, X in raw if len(X) == n]


def race(table: str, n: int, seed: int, ref: float, seconds: float, starts: str = "mixed", share: float = 0.5,
         seed_time: float = 0.12, save_dir: str | None = None, **over) -> tuple[np.ndarray, dict]:
    """One unit: successive halving of short C anneals over lattice starts, constructive seeds, or both.

    ``share``: fraction of the arms given to seeds in ``mixed``. ``seed_time``: at most this fraction of the
    budget is spent generating seeds (rounds of :func:`raw_seeds` with fresh random phases and defects).
    ``save_dir``: directory where a solution above ``ref`` is also written (default: nothing is written).
    """
    if starts not in ("lattice", "seeds", "mixed"):
        raise ValueError(starts)
    cfg = {**ce.SEARCH, **over}
    c = container_for(table)
    rng = np.random.default_rng(seed)
    t0 = time.process_time()
    elapsed = lambda: time.process_time() - t0          # noqa: E731
    rt = ref * (1.0 + cfg["delta"])
    up = cfg["delta"]
    zero = cfg["zero"]
    par = {"e_stop": zero, **cfg["anneal"]}
    iters = cfg["start_iters"]
    tpol = ce._polish_seconds(n)
    budget = max(0.3 * seconds, seconds - cfg["polishes"] * tpol - 0.3)
    shares = list(cfg["shares"])
    arm = cfg["arm_seconds"] * (n / 220.0) ** cfg["arm_exp"]
    n0 = int(min(cfg["max_arms"], max(2, shares[0] * budget / arm)))
    arms: list[tuple] = []
    first: dict[str, np.ndarray] = {}
    want = 0 if starts == "lattice" else n0 if starts == "seeds" else max(1, int(round(share * n0)))
    rounds = 0
    if want:
        S = []
        while len(S) < 1.5 * want and elapsed() < seed_time * seconds:
            for name, X0 in raw_seeds(c, n, rt, rng):
                Y, e = ce.relax_c(X0, rt, c, maxiter=iters)
                S.append((e, Y, rt, f"{name}#{rounds}"))
            rounds += 1
            if not S:
                break
        S.sort(key=lambda s: s[0])
        arms += S[:want]
    t_seeds = elapsed()
    nl = 0 if starts == "seeds" and arms else n0 - len(arms)
    if nl > 0:
        L = sorted((ce.fast_lattice(c, n, rng) for _ in range(max(1, int(cfg["pool"])) * nl)), key=lambda s: -s[1])[:nl]
        for q, (Y, _) in enumerate(L):
            Y, e = ce.relax_c(Y, rt, c, maxiter=iters)
            arms.append((e, Y, rt, f"lattice{q}"))
    first = {a[3]: a[1] for a in arms}
    info = dict(rt=rt, arms=len(arms), n_seeds=sum(not a[3].startswith("lattice") for a in arms), seed_rounds=rounds,
                t_seeds=t_seeds, backend="c" if ce.available() else "numpy", tried=0, raised=0, stages=[], starts=starts,
                best_start=min(arms, key=lambda a: a[0])[3], best_start_energy=float(min(a[0] for a in arms)))
    feas = None                                         # last state with energy 0, its radius and origin
    for k, sh in enumerate(shares):
        left = budget - elapsed()
        if left <= 0.05:
            break
        each = left * sh / sum(shares[k:]) / len(arms)
        new = []
        for q, (e, Y, rta, tag) in enumerate(arms):
            if rta != rt:                               # the target went up since this arm was last relaxed
                Y, e = ce.relax_c(Y, rt, c, maxiter=iters)
            tend = min(elapsed() + each, budget)
            while True:
                if e <= zero:                           # a packing at r_t: keep it, raise the target, go on
                    feas = (rt, Y.copy(), tag)
                    rt *= 1.0 + up
                    up = min(1.5 * up, cfg["delta_max"])
                    info["raised"] += 1
                    Y, e = ce.relax_c(Y, rt, c, maxiter=iters)
                    continue
                if tend - elapsed() <= 0.02:
                    break
                Y, e, st = ce.anneal_c(Y, rt, c, ((seed * 7919 + k) * 1009 + q) * 31 + info["raised"],
                                       seconds=tend - elapsed(), params=par)
                info["tried"] += st["tried"]
            new.append((e, Y, rt, tag))
        new = [a if a[2] == rt else (*ce.relax_c(a[1], rt, c, maxiter=iters)[::-1], rt, a[3]) for a in new]
        arms = ce._distinct(new)
        info["stages"].append((len(new), round(each, 3), float(arms[0][0]), arms[0][3]))
        if k == 0:                                      # who leads after the first short anneals
            lead = [a[3] for a in arms[:max(1, int(math.ceil(len(arms) / cfg["eta"])))]]
            info["lead"] = dict(arms=len(lead), seeds=sum(not t.startswith("lattice") for t in lead), first=lead[:5])
        if k + 1 < len(shares):
            arms = arms[:max(1, int(math.ceil(len(arms) / cfg["eta"])))]
    cands = [(arms[0][1], arms[0][3])]
    if feas is not None:
        cands.append((feas[1], feas[2]))
    cands += [(a[1], a[3]) for a in arms[1:max(1, int(cfg["polishes"]))]]
    cands = cands[:max(1, int(cfg["polishes"]))]
    best_r, best_X, winner = 0.0, cands[0][0], cands[0][1]
    for q, (Y, tag) in enumerate(cands):
        left = seconds - 0.2 - elapsed()                # what is left is shared by the candidates still to polish
        if q > 0 and left < 0.5 * tpol:
            break
        Xp, r = ce._polish_until(Y, c, t0 + elapsed() + left / (len(cands) - q))
        if r > best_r:
            best_r, best_X, winner = r, Xp, tag
    if best_r <= 0 and feas is not None:
        best_X, winner = feas[1], feas[2]
    info.update(energy=float(arms[0][0]), rt_last=rt, r=best_r, cpu=elapsed(), winner=winner,
                keep=same_structure(first[winner], best_X, rt, c) if winner in first else {})
    if save_dir and best_r > ref * (1.0 + 1e-9):
        from .energy import feasible_radius
        from .solution import save_solution
        path = os.path.join(save_dir, f"{table}_n{n}_race-{starts}-{seed}.json")
        try:
            os.makedirs(save_dir, exist_ok=True)
            save_solution(path, c, best_X, feasible_radius(best_X, c),
                          meta=dict(generator="circlepack.seedrace", table=table, reference=ref, seed=seed,
                                    starts=starts, start=winner, seconds=seconds))
            info["saved"] = path
        except OSError:
            pass
    return best_X, info


def race_lattice(table: str, n: int, seed: int, ref: float, seconds: float) -> tuple[np.ndarray, dict]:
    return race(table, n, seed, ref, seconds, starts="lattice")


def race_seeds(table: str, n: int, seed: int, ref: float, seconds: float) -> tuple[np.ndarray, dict]:
    return race(table, n, seed, ref, seconds, starts="seeds")


def race_mixed(table: str, n: int, seed: int, ref: float, seconds: float) -> tuple[np.ndarray, dict]:
    return race(table, n, seed, ref, seconds, starts="mixed")


def search_unit(table: str, n: int, seed: int, ref: float, elite: list, seconds: float) -> dict:
    """Drop-in for :func:`circlepack.localsearch.search_unit`: fresh units are mixed races, continuation
    units are those of the numpy local search. (The search driver uses :func:`race_mixed` directly and
    continues elites with the compiled anneal, see :func:`circlepack.driver.unit_local`.)"""
    from .localsearch import search_unit as base

    rng = np.random.default_rng(seed)
    if elite and rng.random() < (0.75 if len(elite) >= 3 else 0.3):
        out = base(table, n, seed, ref, elite, seconds)
        if out["mode"] == "cont":
            return out
    X, info = race(table, n, seed, ref, seconds, starts="mixed", save_dir=None)
    return dict(mode="race:" + info["winner"].split("#")[0], count=info["tried"], sols=[(info["r"], X.tolist())],
                energy=info["energy"], stats=dict(tried=info["tried"], raised=info["raised"], arms=info["arms"]))

"""Compiled engine for the fixed-radius local search (``_engine.c``, loaded with ctypes).

The C source is shipped with the package and **nothing is compiled at install time**. The shared
library is built next to this file on first use, when ``gcc`` (or ``$CC``) is there, with one command::

    gcc -O3 -march=x86-64-v3 -ffp-contract=fast -fPIC -shared -o circlepack/_engine.so circlepack/_engine.c -lm

``python -m circlepack.cengine build`` (or ``circlepack engine build``) does the same explicitly.
Without the library (no compiler, read-only package directory, ``CIRCLEPACK_NO_C=1``) every function
here falls back to the numpy code of :mod:`circlepack.localsearch`: same energy, about 100 times
fewer moves per second. ``available()`` tells which one runs.

The default target is ``x86-64-v3`` (AVX2 + FMA), as fast as ``-march=native`` on the machines we
measured but safe to copy to another one: a library built for a newer CPU than the one that loads
it dies with SIGILL instead of raising. On a CPU without AVX2/FMA the baseline ``x86-64`` is used;
``CIRCLEPACK_NATIVE=1`` restores ``-march=native`` (also the choice on other architectures). A
sidecar file ``_engine.so.tag`` records how the library was built, and a library whose tag differs
from the current target is rebuilt (or, without gcc, not loaded). Neither file belongs in a
repository or in a distribution: they are machine-specific build products.

API
---
``anneal_c(X, r, container, seed, seconds=None, moves=None, params=None) -> (X, E, stats)``
    local moves at fixed radius from any start; ``E`` in units of ``r^2`` (0 = packing of radius r).
``relax_c(X, r, container, mov=None, ...) -> (X, E)``   global (or partial) relaxation.
``energy_c(X, r, container) -> (E, e)``                 total and per-circle energy.
``holes_c(X, r, container, ...) -> (k, 3) array``       the deepest holes (x, y, depth).
``search(table, n, seed, ref, seconds) -> (centres, info)``   one whole time-boxed search unit.

ctypes releases the GIL during every call, so threads scale. A run with a move budget and no time
budget is deterministic for a given seed (on one machine and build).
"""
from __future__ import annotations

import ctypes
import os
import subprocess
import sys
import time
import warnings
from pathlib import Path

import numpy as np

from .containers import Container

__all__ = ["available", "build", "info", "anneal_c", "relax_c", "energy_c", "holes_c", "search", "DEFAULTS", "SEARCH",
           "lattice_seeds", "fast_lattice"]

_DIR = Path(__file__).resolve().parent
_SRC = _DIR / "_engine.c"
_LIB = _DIR / "_engine.so"
_V3 = {"avx2", "fma", "bmi1", "bmi2", "f16c", "abm", "movbe"}


def _cpu_flags() -> set:
    try:
        with open("/proc/cpuinfo") as fh:
            for line in fh:
                if line.startswith("flags"):
                    return set(line.split(":", 1)[1].split())
    except OSError:
        pass
    return set()


def _march() -> str:
    """Target of the build: portable by default (see the module docstring)."""
    import platform
    if os.environ.get("CIRCLEPACK_NATIVE") or platform.machine().lower() not in ("x86_64", "amd64"):
        return "-march=native"
    return "-march=x86-64-v3" if _V3 <= _cpu_flags() else "-march=x86-64"


def _cflags() -> list:
    return ["-O3", _march(), "-ffp-contract=fast", "-fPIC", "-shared"]


CFLAGS = _cflags()
_TAG = _DIR / "_engine.so.tag"
_ERR = {-1: "bad argument", -2: "non-finite input", -3: "out of memory"}

# Order = the P_* enum of _engine.c.
_PARAMS = ["mode", "temp", "temp_end", "p_hole_e", "p_hole_near", "p_melt_e", "p_melt_hole", "rh_lo", "rh_hi",
           "rm_lo", "rm_hi", "amp_lo", "amp_hi", "n_holes", "hole_exp", "hole_spacing", "hole_refine", "near_r",
           "relax_every", "relax_iters", "local_iters", "local_gtol", "local_ftol", "skin", "method", "lbfgs_m",
           "init_iters", "final_iters", "max_fails", "e_stop", "cpu_clock", "check_every", "probe_tol", "wfloor",
           "global_gtol", "global_ftol", "relax_method", "acc_eps",
           "temp_rel", "restart_after"]
_STATS = ["tried", "accepted", "sweeps", "nfev", "rebuilds", "E_start", "E_best_seen", "E", "seconds",
          "tried_hole_e", "tried_hole_near", "tried_melt_e", "tried_melt_hole", "acc_hole_e", "acc_hole_near",
          "acc_melt_e", "acc_melt_hole", "check_E", "check_e", "checks", "iters", "sum_k", "stop", "hole_builds",
          "E_last", "probes", "null", "restarts"]
_MODES = {"greedy": 0, "metropolis": 1, "threshold": 2}
_METHODS = {"lbfgs": 0, "fire": 1}

#: Parameters of :func:`anneal_c` (energies and temperatures in units of r^2, lengths in units of r).
DEFAULTS = dict(
    mode="metropolis",   # greedy | metropolis | threshold (accept dE < temp)
    temp=0.0,            # temperature (threshold) at the start of the budget
    temp_end=0.0,        # ... at the end, geometric in between; 0 = constant
    temp_rel=1.0,        # added temperature in units of the best energy so far (scale-free annealing)
    restart_after=0,     # go back to the best state after so many moves without a new best (0 = never)
    p_hole_e=0.42,       # an overlapping circle (weight = its energy) jumps into a hole
    p_hole_near=0.18,    # a circle near the hole jumps into it (the hole diffuses)
    p_melt_e=0.25,       # a patch around an overlapping circle is shaken
    p_melt_hole=0.15,    # a patch around a hole is shaken
    rh_lo=3.0, rh_hi=6.0,   # radius of the relaxed patch around hole and old site
    rm_lo=2.5, rm_hi=7.0,   # radius of a melted patch
    amp_lo=0.15, amp_hi=1.0,  # r.m.s. displacement of a melt
    n_holes=25, hole_exp=4.0,  # holes kept (deepest first) and mean of the exponential index drawn
    hole_spacing=0.4,    # probe lattice spacing
    hole_refine=1,       # centre the chosen hole by local ascent
    near_r=5.0,
    relax_every=200, relax_iters=400,   # global relaxation every so many accepted moves
    local_iters=300, local_gtol=1e-9, local_ftol=1e-12,
    skin=1.0, method="lbfgs", lbfgs_m=8,
    init_iters=1500, final_iters=1500,
    max_fails=0,         # greedy only: stop after so many consecutive rejections (0 = never)
    e_stop=1e-14, cpu_clock=1, check_every=0, probe_tol=0.05, wfloor=1e-3,
    global_gtol=1e-9, global_ftol=1e-12, relax_method="lbfgs", acc_eps=1e-13,
)

_lib = None
_tried = False
_GEOM: dict = {}


def build(force: bool = False, cc: str | None = None) -> Path | None:
    """Compile ``_engine.c`` next to this file. Returns the library path, or None if it failed."""
    flags = _cflags()
    tag = " ".join(flags)
    try:
        tag_ok = _TAG.read_text().strip() == tag
    except OSError:
        tag_ok = False
    if not force and tag_ok and _LIB.exists() and _LIB.stat().st_mtime >= _SRC.stat().st_mtime:
        return _LIB
    tmp = _LIB.with_name(f"_engine.{os.getpid()}.tmp.so")
    cmd = [cc or os.environ.get("CC", "gcc"), *flags, "-o", str(tmp), str(_SRC), "-lm"]
    try:
        subprocess.run(cmd, check=True, capture_output=True, timeout=120)
        os.replace(tmp, _LIB)              # atomic: safe when several workers build at once
        _TAG.write_text(tag + "\n")
    except (OSError, subprocess.SubprocessError) as exc:
        warnings.warn(f"circlepack: C engine not built ({exc}); using the numpy fallback", RuntimeWarning)
        tmp.unlink(missing_ok=True)
        return None
    return _LIB


def _load():
    global _lib, _tried
    if _tried:
        return _lib
    _tried = True
    if os.environ.get("CIRCLEPACK_NO_C"):
        return None
    path = build() if _SRC.exists() else (_LIB if _LIB.exists() else None)
    if path is None:
        return None
    try:
        lib = ctypes.CDLL(str(path))
    except OSError as exc:
        warnings.warn(f"circlepack: cannot load {path} ({exc}); using the numpy fallback", RuntimeWarning)
        return None
    D, I = ctypes.POINTER(ctypes.c_double), ctypes.c_int
    cont = [I, D, ctypes.c_double, I, D, D, I, D, D, D]
    lib.cp_anneal.argtypes = cont + [ctypes.c_uint64, ctypes.c_double, ctypes.c_long, D, D]
    lib.cp_relax.argtypes = cont + [ctypes.POINTER(I), I, I, ctypes.c_double, ctypes.c_double, ctypes.c_double, I,
                                    I, D]
    lib.cp_energy.argtypes = cont + [D, D]
    lib.cp_holes.argtypes = cont + [ctypes.c_double, I, I, D]
    for f in (lib.cp_anneal, lib.cp_relax, lib.cp_energy, lib.cp_holes, lib.cp_version, lib.cp_nparam, lib.cp_nstat):
        f.restype = I
    if lib.cp_nparam() < len(_PARAMS) or lib.cp_nstat() < len(_STATS):
        warnings.warn("circlepack: stale _engine.so; rebuild it", RuntimeWarning)
        return None
    _lib = lib
    return _lib


def available() -> bool:
    """True if the compiled engine is loaded (it is built on first use if gcc is present)."""
    return _load() is not None


def _dp(a: np.ndarray):
    return a.ctypes.data_as(ctypes.POINTER(ctypes.c_double))


def _cont_args(X, r: float, c: Container):
    """Validated C arguments (n, X, r, half-planes, disks, bounding box); keeps the arrays alive."""
    X = np.array(X, dtype=np.float64, order="C")          # private copy, modified in place by C
    if X.ndim != 2 or X.shape[1] != 2 or X.shape[0] < 1:
        raise ValueError("X must have shape (n, 2) with n >= 1")
    if not np.all(np.isfinite(X)):
        raise ValueError("X has non-finite entries")
    r = float(r)
    if not (r > 0 and np.isfinite(r)):
        raise ValueError("r must be positive and finite")
    A = np.ascontiguousarray(c.A, np.float64).reshape(-1, 2)
    b = np.ascontiguousarray(c.b, np.float64).reshape(-1)
    C = np.ascontiguousarray(c.C, np.float64).reshape(-1, 2)
    R = np.ascontiguousarray(c.R, np.float64).reshape(-1)
    lo, hi = c.bounding_box()
    box = np.array([lo[0], lo[1], hi[0], hi[1]], np.float64)
    keep = (X, A, b, C, R, box)
    return keep, [len(X), _dp(X), r, len(b), _dp(A), _dp(b), len(R), _dp(C), _dp(R), _dp(box)]


def _check(rc: int) -> None:
    if rc < 0:
        raise ValueError(f"C engine: {_ERR.get(rc, rc)}")


def _pack(params: dict | None) -> np.ndarray:
    p = dict(DEFAULTS)
    if params:
        unknown = set(params) - set(p)
        if unknown:
            raise KeyError(f"unknown anneal parameter(s): {sorted(unknown)}")
        p.update(params)
    p["mode"] = _MODES[p["mode"]] if isinstance(p["mode"], str) else int(p["mode"])
    for key in ("method", "relax_method"):
        p[key] = _METHODS[p[key]] if isinstance(p[key], str) else int(p[key])
    out = np.zeros(max(40, len(_PARAMS)), np.float64)
    out[:len(_PARAMS)] = [float(p[k]) for k in _PARAMS]
    if not np.all(np.isfinite(out)):
        raise ValueError("non-finite anneal parameter")
    return out


def energy_c(X, r: float, c: Container) -> tuple[float, np.ndarray]:
    """``(E, e)``: total overlap energy (each pair once) and per-circle energies, units ``r^2``."""
    lib = _load()
    if lib is None:
        from .localsearch import energies, total_energy
        X = np.asarray(X, float)
        return total_energy(X, r, c), energies(X, r, c)
    keep, args = _cont_args(X, r, c)
    E = ctypes.c_double(0.0)
    e = np.zeros(len(keep[0]))
    _check(lib.cp_energy(*args, ctypes.byref(E), _dp(e)))
    return E.value, e


def relax_c(X, r: float, c: Container, mov=None, *, maxiter: int = 1500, gtol: float = 1e-9, ftol: float = 1e-12,
            skin: float = 1.0, method: str = "lbfgs", lbfgs_m: int = 8, full: bool = False):
    """Minimise the energy over the circles ``mov`` (default: all), the rest frozen.

    Returns ``(X, E)`` with ``E`` the energy of the terms that involve the movable circles (the total
    energy when ``mov`` is None), units ``r^2``. With ``full=True`` returns ``(X, E, info)``.
    """
    lib = _load()
    if lib is None:
        from .localsearch import relax_region
        X = np.array(X, float)
        idx = np.arange(len(X)) if mov is None else np.asarray(mov, int)
        X[idx], E = relax_region(X, idx, r, c, maxiter=maxiter, gtol=gtol, skin=skin)
        return (X, E, dict(backend="numpy")) if full else (X, E)
    keep, args = _cont_args(X, r, c)
    out = np.zeros(8)
    if mov is None:
        mp, k = None, 0
    else:
        mv = np.ascontiguousarray(mov, np.int32).reshape(-1)
        mp, k = mv.ctypes.data_as(ctypes.POINTER(ctypes.c_int)), len(mv)
    _check(lib.cp_relax(*args, mp, k, int(maxiter), float(gtol), float(ftol), float(skin), _METHODS[method],
                        int(lbfgs_m), _dp(out)))
    if full:
        return keep[0], float(out[0]), dict(E_total=float(out[1]), iters=int(out[2]), nfev=int(out[3]),
                                            rebuilds=int(out[4]), backend="c")
    return keep[0], float(out[0])


def holes_c(X, r: float, c: Container, *, spacing: float = 0.4, refine: bool = True, k: int = 25) -> np.ndarray:
    """The ``k`` deepest distinct holes as rows ``(x, y, depth)``; depth 2 takes a whole circle."""
    lib = _load()
    if lib is None:
        raise RuntimeError("holes_c needs the compiled engine")
    keep, args = _cont_args(X, r, c)
    out = np.zeros((int(k), 3))
    m = lib.cp_holes(*args, float(spacing), int(bool(refine)), int(k), _dp(out))
    _check(m)
    return out[:m]


def anneal_c(X, r: float, c: Container, seed: int, seconds: float | None = None, moves: int | None = None,
             params: dict | None = None) -> tuple[np.ndarray, float, dict]:
    """Local search at fixed radius ``r`` from the start ``X``; at least one budget must be given.

    Returns ``(X, E, stats)``: the best state found (globally relaxed), its energy in units of
    ``r^2`` and counters (``tried``, ``accepted``, ``sweeps``, ``nfev``, ``seconds`` ...).
    ``params`` overrides :data:`DEFAULTS`. Falls back to :func:`circlepack.localsearch.anneal`
    without the library (``stats['backend'] == 'numpy'``; a move budget becomes ``moves / 25`` s).
    """
    if not (seconds and seconds > 0) and not (moves and moves > 0):
        raise ValueError("give a time budget (seconds) or a move budget (moves)")
    par = _pack(params)
    lib = _load()
    if lib is None:
        from .localsearch import anneal
        p = {**DEFAULTS, **(params or {})}
        X = np.array(X, float)
        if not np.all(np.isfinite(X)):
            raise ValueError("X has non-finite entries")
        temp = float(p["temp"]) if p["mode"] in ("metropolis", 1) else 0.0
        Xb, E, st = anneal(X, float(r), c, np.random.default_rng(seed), float(seconds or moves / 25.0), temp=temp)
        return Xb, E, dict(st, E=E, backend="numpy")
    keep, args = _cont_args(X, r, c)
    stats = np.zeros(32)
    _check(lib.cp_anneal(*args, ctypes.c_uint64(int(seed) & (2 ** 64 - 1)), float(seconds or 0.0), int(moves or 0),
                         _dp(par), _dp(stats)))
    st = {k: float(v) for k, v in zip(_STATS, stats)}
    for k in ("tried", "accepted", "sweeps", "nfev", "rebuilds", "iters", "stop", "checks", "hole_builds", "probes", "null", "restarts"):
        st[k] = int(st[k])
    st["backend"] = "c"
    return keep[0], st["E"], st


# ---------------------------------------------------------------------------------------- search unit
#: Parameters of :func:`search` (tuned on the small benchmark set with seeds 100+).
SEARCH = dict(
    delta=1e-4,          # r_t = ref * (1 + delta)
    delta_max=5e-4,      # each time r_t is reached it is raised by delta, 1.5 delta, ... up to this
    arm_seconds=0.2,     # first-stage anneal per lattice start, times (n / 220) ** arm_exp
    arm_exp=1.0,
    shares=(0.40, 0.25, 0.20, 0.15),   # split of the anneal budget between the halving stages
    eta=4.0,             # survivors per stage: 1 / eta of the arms (distinct energies only)
    pool=4,              # lattices generated per arm; the ones with the largest lattice radius are kept
    start_iters=300,     # global relaxation of a start
    polishes=2,          # final candidates polished (the largest radius wins)
    max_arms=400,
    zero=1e-10,          # energy (units r_t^2) counted as a packing at r_t: overlaps below 1e-5 r
    save_dir=None,       # directory where solutions above the reference are written (None: nothing is written)
    anneal={},           # overrides of DEFAULTS
)


def fast_lattice(c: Container, n: int, rng: np.random.Generator, hex_share: float = 0.8,
                 aligned: float = 0.7) -> tuple[np.ndarray, float]:
    """A cut lattice like :func:`circlepack.search.lattice_start`, without the bisection (100x faster).

    Every site ``ctr + h * a`` fits a disk of radius ``h / 2`` exactly for ``h`` up to a threshold
    that has a closed form for half-planes and disks, so the largest spacing with ``n`` sites is the
    ``n``-th largest threshold. Returns ``(X, r)`` with ``r = h / 2`` the lattice radius; sites tied
    with the ``n``-th are dropped at random.
    """
    if c.n_halfplanes and rng.random() < aligned:
        a = c.A[int(rng.integers(c.n_halfplanes))]
        theta = float(np.arctan2(a[1], a[0]) + np.pi / 2)
    else:
        theta = float(rng.uniform(0, np.pi))
    basis = np.array([[1.0, 0.0], [0.5, np.sqrt(3) / 2]]) if rng.random() < hex_share else np.eye(2)
    co, si = np.cos(theta), np.sin(theta)
    basis = basis @ np.array([[co, si], [-si, co]])
    offset = rng.random(2)
    lo, hi = c.bounding_box()
    key = (c.A.tobytes(), c.b.tobytes(), c.C.tobytes(), c.R.tobytes())
    if key not in _GEOM:                                  # an interior point and the area, once per container
        P = c.sample(256, np.random.default_rng(0))
        _GEOM[key] = (P.mean(0), c.area())
    ctr, area = _GEOM[key]
    h0 = 1.5 * float(np.sqrt(area * 0.9069 / (np.pi * n)))           # 0.75 of the dense hexagonal spacing
    for _ in range(6):
        m = int(np.ceil(float(np.linalg.norm(hi - lo)) / (h0 * 0.5))) + 2
        k = np.arange(-m, m + 1)
        I, J = np.meshgrid(k, k, indexing="ij")
        a = (I.ravel()[:, None] + offset[0]) * basis[0] + (J.ravel()[:, None] + offset[1]) * basis[1]
        a = a[(a * a).sum(1) < (float(np.linalg.norm(hi - lo)) / h0 + 1.0) ** 2]
        with np.errstate(divide="ignore", invalid="ignore"):
            H = np.full(len(a), np.inf)
            if c.n_halfplanes:                            # b - A.(ctr + h a) >= h / 2
                den = a @ c.A.T + 0.5
                H = np.minimum(H, np.where(den > 0, (c.b - c.A @ ctr)[None, :] / den, np.inf).min(1))
            for q, R in zip(c.C, c.R):                    # |ctr - q + h a| <= R - h / 2
                w = ctr - q
                A2, B2, C2 = (a * a).sum(1) - 0.25, 2.0 * (a @ w) + R, float(w @ w) - R * R
                disc = np.sqrt(np.maximum(B2 * B2 - 4.0 * A2 * C2, 0.0))
                root = np.where(np.abs(A2) > 1e-12, (-B2 + disc) / (2.0 * A2), -C2 / B2)
                H = np.minimum(H, np.minimum(root, 2.0 * R))
        if np.count_nonzero(H >= h0) >= n:                # all sites that matter are inside the range
            break
        h0 *= 0.5
    else:
        from .search import lattice_start
        return lattice_start(c, n, rng)
    order = np.argsort(-H, kind="stable")
    h = float(H[order[n - 1]])
    top = order[H[order] >= h * (1.0 - 1e-12)]
    if len(top) > n:
        top = top[rng.permutation(len(top))[:n]]
    return ctr + h * a[top[:n]], 0.5 * h


def lattice_seeds(c: Container, n: int, rt: float, rng: np.random.Generator, count: int, iters: int = 300,
                  deadline: float | None = None, fast: bool = True, keep: int | None = None,
                  ) -> list[tuple[float, np.ndarray]]:
    """Lattice starts relaxed globally at radius ``rt``, sorted by energy.

    ``count`` lattices are generated; with ``keep`` only the ``keep`` with the largest lattice radius
    are relaxed (a free first triage).
    """
    from .search import lattice_start
    gen = fast_lattice if fast else lattice_start
    L = [gen(c, n, rng) for _ in range(count)]
    if keep is not None and keep < len(L):
        L = sorted(L, key=lambda s: -s[1])[:keep]
    S = []
    for Y, _ in L:
        Y, e = relax_c(Y, rt, c, maxiter=iters)
        S.append((e, Y))
        if deadline is not None and time.process_time() > deadline:
            break
    S.sort(key=lambda s: s[0])
    return S


def _polish_seconds(n: int) -> float:
    """Rough CPU time of one SLP polish (measured: 0.7 s at n = 220, 2.5 s at n = 330)."""
    return 0.8 * (n / 220.0) ** 3


def _polish_until(X: np.ndarray, c: Container, deadline: float, chunk: int = 40) -> tuple[np.ndarray, float]:
    """The SLP polish (:func:`circlepack.slp.polish_slp`, unchanged) with a CPU deadline.

    A polish usually converges in a few seconds but can take a minute (400 LPs) from a bad state,
    which would break the time budget of a unit. Here it runs in chunks of ``chunk`` iterations,
    each continuing from the result of the previous one (the radius never decreases), until it
    converges or the next chunk would pass ``deadline`` (``time.process_time()`` scale).
    """
    from .energy import feasible_radius
    from .slp import polish_slp
    r = feasible_radius(X, c)
    if r <= 0:                                           # same rescue as localsearch._polish
        lo, hi = c.bounding_box()
        ctr = 0.5 * (lo + hi)
        for s in (0.999, 0.99, 0.97):
            Y = ctr + s * (X - ctr)
            if feasible_radius(Y, c) > 0:
                X, r = Y, feasible_radius(Y, c)
                break
        else:
            return X, 0.0
    while True:
        t = time.process_time()
        res = polish_slp(X, c, max_iter=chunk)
        dt = time.process_time() - t
        done = res.iterations < chunk or res.r <= r * (1.0 + 1e-14)
        X, r = res.X, res.r
        if done or time.process_time() + 1.5 * dt > deadline:
            return X, r


def _distinct(arms: list, tol: float = 2e-3) -> list:
    """Arms sorted by energy without those that fell into the same basin (equal energy)."""
    out = []
    for a in sorted(arms, key=lambda s: s[0]):
        if not out or a[0] <= 1e-14 or abs(a[0] - out[-1][0]) > tol * out[-1][0]:
            out.append(a)
    return out


def search(table: str, n: int, seed: int, ref: float, seconds: float, **over) -> tuple[np.ndarray, dict]:
    """One fresh time-boxed unit: many lattice starts, successive halving of short C anneals at a
    common target radius, SLP polish of the best candidates.

    A cheap anneal settles into the basin of its start within about a second, so the budget goes to
    many starts (ranked by the energy they reach, not by their energy before annealing) instead of
    one long run. The target starts at ``r_t = ref (1 + delta)``; whenever an arm reaches energy 0
    (a packing of radius ``r_t``) the state is kept and the target is raised for every arm.
    Budgets are CPU seconds of this process. Returns ``(centres, info)``.
    """
    from .localsearch import container_for
    if not available():                                 # no library: the numpy unit, same signature
        from .localsearch import search_unit
        o = search_unit(table, n, seed, ref, [], seconds)
        return np.array(o["sols"][0][1]), dict(backend="numpy", energy=o["energy"], stats=o["stats"], r=o["sols"][0][0])
    cfg = {**SEARCH, **over}
    c = container_for(table)
    rng = np.random.default_rng(seed)
    t0 = time.process_time()
    elapsed = lambda: time.process_time() - t0          # noqa: E731
    rt = ref * (1.0 + cfg["delta"])
    up = cfg["delta"]
    zero = cfg["zero"]
    par = {"e_stop": zero, **cfg["anneal"]}
    iters = cfg["start_iters"]
    tpol = _polish_seconds(n)
    budget = max(0.3 * seconds, seconds - cfg["polishes"] * tpol - 0.3)
    shares = list(cfg["shares"])
    arm = cfg["arm_seconds"] * (n / 220.0) ** cfg["arm_exp"]
    n0 = int(min(cfg["max_arms"], max(2, shares[0] * budget / arm)))
    L = sorted((fast_lattice(c, n, rng) for _ in range(max(1, int(cfg["pool"])) * n0)), key=lambda s: -s[1])[:n0]
    arms = []
    for Y, _ in L:
        Y, e = relax_c(Y, rt, c, maxiter=iters)
        arms.append((e, Y, rt))
    info = dict(rt=rt, arms=len(arms), backend="c" if available() else "numpy", tried=0, raised=0, stages=[])
    feas = None                                         # last state with energy 0 and its radius
    for k, share in enumerate(shares):
        left = budget - elapsed()
        if left <= 0.05:
            break
        each = left * share / sum(shares[k:]) / len(arms)
        new = []
        for q, (e, Y, rta) in enumerate(arms):
            if rta != rt:                               # the target went up since this arm was last relaxed
                Y, e = relax_c(Y, rt, c, maxiter=iters)
            tend = min(elapsed() + each, budget)
            while True:
                if e <= zero:                           # a packing at r_t: keep it, raise the target, go on
                    feas = (rt, Y.copy())
                    rt *= 1.0 + up
                    up = min(1.5 * up, cfg["delta_max"])
                    info["raised"] += 1
                    Y, e = relax_c(Y, rt, c, maxiter=iters)
                    continue
                if tend - elapsed() <= 0.02:
                    break
                Y, e, st = anneal_c(Y, rt, c, ((seed * 7919 + k) * 1009 + q) * 31 + info["raised"],
                                    seconds=tend - elapsed(), params=par)
                info["tried"] += st["tried"]
            new.append((e, Y, rt))
        new = [a if a[2] == rt else (*relax_c(a[1], rt, c, maxiter=iters)[::-1], rt) for a in new]
        arms = _distinct(new)
        info["stages"].append((len(new), round(each, 3), arms[0][0]))
        if k + 1 < len(shares):
            arms = arms[:max(1, int(np.ceil(len(arms) / cfg["eta"])))]
    cands = [arms[0][1]]
    if feas is not None:
        cands.append(feas[1])
    cands += [a[1] for a in arms[1:max(1, int(cfg["polishes"]))]]
    best_r, best_X = 0.0, cands[0]
    cands = cands[:max(1, int(cfg["polishes"]))]
    for q, Y in enumerate(cands):
        left = seconds - 0.2 - elapsed()                # what is left is shared by the candidates still to polish
        if q > 0 and left < 0.5 * tpol:
            break
        tp = elapsed()
        Xp, r = _polish_until(Y, c, t0 + elapsed() + left / (len(cands) - q))
        info.setdefault("polish_s", []).append(round(elapsed() - tp, 2))
        if r > best_r:
            best_r, best_X = r, Xp
    if best_r <= 0 and feas is not None:
        best_X = feas[1]
    info.update(energy=float(arms[0][0]), rt_last=rt, r=best_r, cpu=elapsed())
    if cfg["save_dir"] and best_r > ref * (1.0 + 1e-9):
        info["saved"] = _save_found(cfg["save_dir"], table, n, seed, ref, c, best_X, seconds)
    return best_X, info


def _save_found(save_dir, table: str, n: int, seed: int, ref: float, c: Container, X: np.ndarray, seconds: float):
    """Write a solution above the reference (radius recomputed from the centres); keeps the best per target."""
    import json

    from .energy import feasible_radius
    from .solution import save_solution
    r = feasible_radius(X, c)
    d = Path(save_dir)
    path = d / f"{table}_{n}.json"
    try:
        d.mkdir(parents=True, exist_ok=True)
        if path.exists() and json.loads(path.read_text())["r"] >= r:
            return None
        tmp = d / f".{table}_{n}.{os.getpid()}.tmp"
        save_solution(tmp, c, X, r, meta=dict(table=table, n=n, seed=seed, ref=ref, rel=r / ref - 1.0, seconds=seconds,
                                              method="circlepack.cengine.search"))
        os.replace(tmp, path)
    except (OSError, ValueError, KeyError):
        return None
    return str(path)


def info() -> dict:
    """How the engine stands on this machine (for ``circlepack engine``)."""
    ok = available()                                     # may build the library: ask before reading the tag
    try:
        tag = _TAG.read_text().strip()
    except OSError:
        tag = None
    return dict(available=ok, library=str(_LIB) if _LIB.exists() else None, source=str(_SRC),
                flags=" ".join(_cflags()), built_with=tag, compiler=os.environ.get("CC", "gcc"),
                disabled=bool(os.environ.get("CIRCLEPACK_NO_C")))


def cmd_engine(a) -> int:
    if a.action == "build":
        path = build(force=True)
        print(f"built {path}" if path else "build failed: the numpy fallback will be used")
        return 0 if path else 1
    d = info()
    print(f"compiled engine: {'available' if d['available'] else 'NOT available (numpy fallback)'}")
    for k in ("library", "built_with", "flags", "compiler", "source"):
        print(f"  {k:<10} {d[k]}")
    if d["disabled"]:
        print("  CIRCLEPACK_NO_C is set: the library is not loaded")
    return 0


def add_parser(sub) -> None:
    p = sub.add_parser("engine", help="compiled local-search engine: status, or build it now",
                       description="The C engine of the large-n local search is compiled on first use with gcc "
                                   "(nothing is compiled at install time); without it the numpy code runs.")
    p.add_argument("action", nargs="?", choices=["info", "build"], default="info")
    p.set_defaults(func=cmd_engine)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "build":
        print(build(force=True))
    else:
        print("available:", available(), "| library:", _LIB if _LIB.exists() else None)

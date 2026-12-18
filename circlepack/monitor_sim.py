"""The *Simulation* window of ``circlepack campaign monitor``.

An **illustrative** replay of the soft-to-rigid pipeline that always ends in
the **real** best configuration found so far for a target (read-only from
``<dir>/best/<table>/<table>_n<N>.json``). The workers' internal state is not
visible to the monitor, so phases 1-4 are a cartoon of what a start does:

1. *soft*: random centres, overlapping disks, small radius;
2. *inflate*: the radius grows, overlaps are pushed apart (interpolation from
   the random start towards the best centres plus two cheap repulsion steps);
3. *basin hopping*: one loose circle jumps into its hole;
4. *polish*: contacts snap, ``r = r_best``; then the final picture is held.

Pictures are rasterised with Unicode Braille (2x4 dots per cell) or, for
``--ascii``, with ``' . :`` (1x2 dots per cell); both give square pixels on a
terminal whose cells are about twice as tall as wide. Frames are a pure
function of time, computed lazily and memoised, so the draw loop only looks
them up. Nothing here touches curses or writes anything.
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .containers import Container, _polygon_vertices, make_container
from .references import Reference

Seg = tuple[str, str]
Line = list[Seg]

#: (name, description, seconds); one cycle is ~20 s, then the next target is shown
PHASES = (("soft", "random centres, overlapping disks, small radius", 2.5),
          ("inflate", "radius grows, overlaps pushed apart", 7.0),
          ("basin hopping", "a loose circle jumps to a hole", 2.5),
          ("polish", "contacts snap, r = r_best", 2.0),
          ("final", "best configuration found so far", 6.0))
CYCLE = sum(p[2] for p in PHASES)
R_SOFT, R_PRE = 0.55, 0.97          # radius fractions of r_best: soft phase, end of inflate/hop

# Braille dot bits of pixel (row, column) inside a 4x2 cell (Unicode order: dots 1-8)
_BRAILLE_BITS = ((0, 0, 0x01), (1, 0, 0x02), (2, 0, 0x04), (0, 1, 0x08), (1, 1, 0x10), (2, 1, 0x20),
                 (3, 0, 0x40), (3, 1, 0x80))
_ASCII_CELLS = (" ", "'", ".", ":")            # 1x2 cell: none, upper, lower, both
_ASCII_CP = np.array([ord(c) for c in _ASCII_CELLS], dtype=np.uint32)


# --------------------------------------------------------------------------- rasteriser
def braille_codes(mask: np.ndarray) -> np.ndarray:
    """``(H, W)`` bool pixels (H multiple of 4, W of 2) -> ``(H/4, W/2)`` Braille dot bits (0..255)."""
    out = np.zeros((mask.shape[0] // 4, mask.shape[1] // 2), dtype=np.uint32)
    for i, j, bit in _BRAILLE_BITS:
        out |= mask[i::4, j::2].astype(np.uint32) * bit
    return out


def _decode(cp: np.ndarray) -> list[str]:
    return [row.tobytes().decode("utf-32-le") for row in np.ascontiguousarray(cp, dtype="<u4")]


def braille_rows(mask: np.ndarray) -> list[str]:
    """Braille text (U+2800 + dot bits); empty cells are plain spaces."""
    c = braille_codes(mask)
    return _decode(np.where(c == 0, 0x20, 0x2800 + c))


def ascii_codes(mask: np.ndarray) -> np.ndarray:
    """``(H, W)`` bool pixels (H even) -> ``(H/2, W)`` codes 0..3 (upper bit 1, lower bit 2)."""
    return mask[0::2].astype(np.uint32) + 2 * mask[1::2].astype(np.uint32)


def ascii_rows(mask: np.ndarray) -> list[str]:
    return _decode(_ASCII_CP[ascii_codes(mask)])


def container_bbox(c: Container) -> tuple[np.ndarray, np.ndarray]:
    """Bounding box without scipy: polygon vertices, disk boxes refined on a grid when mixed."""
    if c.n_disks == 0:
        V = _polygon_vertices(c.A, c.b)
        return V.min(axis=0), V.max(axis=0)
    lo = np.max(c.C - c.R[:, None], axis=0)
    hi = np.min(c.C + c.R[:, None], axis=0)
    if c.n_halfplanes:
        k = 401
        gx, gy = np.meshgrid(np.linspace(lo[0], hi[0], k), np.linspace(lo[1], hi[1], k))
        P = np.stack([gx.ravel(), gy.ravel()], axis=1)
        P = P[c.clearance(P) >= -1e-12]
        lo, hi = P.min(axis=0), P.max(axis=0)
    return lo, hi


class Raster:
    """Maps container coordinates to a ``cols x rows`` character area (y up, aspect preserved)."""

    def __init__(self, cols: int, rows: int, ascii_only: bool, lo, hi):
        self.cols, self.rows, self.ascii = max(1, cols), max(1, rows), ascii_only
        self.sx, self.sy = (1, 2) if ascii_only else (2, 4)
        self.W, self.H = self.cols * self.sx, self.rows * self.sy
        lo, hi = np.asarray(lo, float), np.asarray(hi, float)
        span = np.maximum(hi - lo, 1e-12)
        # pixels are square (a cell is ~1:2), so one scale for both axes
        self.s = float(min((self.W - 1) / span[0], (self.H - 1) / span[1]))
        self.ox = (self.W - 1 - span[0] * self.s) / 2
        self.oy = (self.H - 1 - span[1] * self.s) / 2
        self.lo, self.hi = lo, hi

    def to_px(self, X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        X = np.atleast_2d(X)
        return self.ox + (X[:, 0] - self.lo[0]) * self.s, self.oy + (self.hi[1] - X[:, 1]) * self.s

    def blank(self) -> np.ndarray:
        return np.zeros((self.H, self.W), dtype=bool)

    def outline(self, c: Container) -> np.ndarray:
        """One-pixel boundary of the container (pixels inside with a 4-neighbour outside)."""
        jj, ii = np.meshgrid(np.arange(self.W), np.arange(self.H))
        P = np.stack([self.lo[0] + (jj.ravel() - self.ox) / self.s,
                      self.hi[1] - (ii.ravel() - self.oy) / self.s], axis=1)
        inside = (c.clearance(P) >= -0.35 / self.s).reshape(self.H, self.W)
        pad = np.pad(inside, 1, constant_values=False)
        allin = pad[:-2, 1:-1] & pad[2:, 1:-1] & pad[1:-1, :-2] & pad[1:-1, 2:]
        return inside & ~allin

    def circle_points(self, X: np.ndarray, r: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Pixels ``(rows, cols, circle index)`` of the outlines of circles of radius ``r``
        (one dot per circle when it is smaller than a pixel)."""
        X = np.atleast_2d(X)
        cx, cy = self.to_px(X)
        rp = r * self.s
        if rp < 1.0:
            xs, ys, owner = cx, cy, np.arange(len(X))
        else:
            m = max(8, int(math.ceil(2 * math.pi * rp * 1.3)))
            t = np.linspace(0, 2 * math.pi, m, endpoint=False)
            xs = (cx[:, None] + rp * np.cos(t)[None, :]).ravel()
            ys = (cy[:, None] + rp * np.sin(t)[None, :]).ravel()
            owner = np.repeat(np.arange(len(X)), m)
        fin = np.isfinite(xs) & np.isfinite(ys)
        xs, ys, owner = xs[fin], ys[fin], owner[fin]
        xi, yi = np.rint(xs).astype(int), np.rint(ys).astype(int)
        ok = (xi >= 0) & (xi < self.W) & (yi >= 0) & (yi < self.H)
        return yi[ok], xi[ok], owner[ok]

    def circles(self, X: np.ndarray, r: float, which: np.ndarray | None = None, pts=None) -> np.ndarray:
        """Mask of the circle outlines (only circles selected by the bool array ``which``)."""
        mask = self.blank()
        if len(np.atleast_2d(X)) == 0:
            return mask
        yi, xi, owner = self.circle_points(X, r) if pts is None else pts
        if which is not None:
            keep = np.asarray(which, bool)[owner]
            yi, xi = yi[keep], xi[keep]
        mask[yi, xi] = True
        return mask


def compose(r: Raster, layers: list[tuple[np.ndarray, str]]) -> list[Line]:
    """Merge pixel layers (first = highest style priority) into styled text lines."""
    nl = len(layers)
    prio = np.full((r.H, r.W), nl, dtype=np.int8)
    for k in range(nl - 1, -1, -1):
        prio[layers[k][0]] = k
    union = prio < nl
    total = ascii_codes(union) if r.ascii else braille_codes(union)
    style_idx = prio[0::r.sy, 0::r.sx].copy()
    for i in range(r.sy):
        for j in range(r.sx):
            if i or j:
                np.minimum(style_idx, prio[i::r.sy, j::r.sx], out=style_idx)
    names = [s for _, s in layers] + ["sim_bg"]
    # blank cells take the style of the cell on their left (all styles share the background):
    # far fewer style runs to draw
    pos = np.where(total > 0, np.arange(r.cols)[None, :], 0)
    np.maximum.accumulate(pos, axis=1, out=pos)
    filled = np.take_along_axis(style_idx, pos, axis=1)
    style_idx = np.where((total == 0) & (pos == 0) & (total[:, :1] == 0), len(layers), filled)
    cp = _ASCII_CP[total] if r.ascii else np.where(total == 0, 0x20, 0x2800 + total)
    rr, cc = np.nonzero(style_idx[:, 1:] != style_idx[:, :-1])
    per_row = np.split(cc + 1, np.searchsorted(rr, np.arange(1, r.rows)))
    first = style_idx.tolist()
    out: list[Line] = []
    for text, st, cut in zip(_decode(cp), first, per_row):
        cuts = [0] + cut.tolist() + [len(text)]
        out.append([(text[a:b], names[st[a]]) for a, b in zip(cuts, cuts[1:])])
    return out


# --------------------------------------------------------------------------- geometry helpers
def pair_overlaps(X: np.ndarray, r: float) -> tuple[int, float, np.ndarray]:
    """``(overlapping pairs, max depth / diameter, per-circle bool 'overlaps something')``."""
    n = len(X)
    if n < 2:
        return 0, 0.0, np.zeros(n, bool)
    D = np.sqrt(((X[:, None, :] - X[None, :, :]) ** 2).sum(-1))
    np.fill_diagonal(D, np.inf)
    O = 2 * r - D
    hit = O > 1e-9 * max(r, 1e-300)
    return int(hit.sum() // 2), float(max(0.0, O.max()) / (2 * r)) if r > 0 else 0.0, hit.any(axis=1)


def contacts(c: Container, X: np.ndarray, r: float, tol: float | None = None) -> tuple[int, int, np.ndarray]:
    """``(circle-circle contacts, wall contacts, rattler mask)`` with a gap tolerance ``tol``."""
    tol = 1e-8 + 1e-6 * r if tol is None else tol
    n = len(X)
    D = np.sqrt(((X[:, None, :] - X[None, :, :]) ** 2).sum(-1)) if n else np.zeros((0, 0))
    if n:
        np.fill_diagonal(D, np.inf)
    pc = (D - 2 * r) <= tol
    wall = (c.clearance(X) - r) <= tol if n else np.zeros(0, bool)
    deg = pc.sum(axis=1) + wall
    return int(pc.sum() // 2), int(wall.sum()), deg == 0


def sample_inside(c: Container, m: int, rng: np.random.Generator, margin: float, lo, hi) -> np.ndarray:
    out, need = [], m
    for _ in range(200):
        if need <= 0:
            break
        P = lo + rng.random((max(4 * need, 64), 2)) * (hi - lo)
        P = P[c.clearance(P) >= margin]
        out.append(P[:need])
        need -= len(out[-1])
    return np.concatenate(out, axis=0) if out else np.zeros((0, 2))


_BOUNDS = np.cumsum([0.0] + [p[2] for p in PHASES])


def phase_of(t: float) -> tuple[int, float]:
    """``(phase index, progress 0..1 inside the phase)`` at cycle time ``t``."""
    t = min(max(0.0, t), CYCLE - 1e-9)
    k = min(int(np.searchsorted(_BOUNDS, t, side="right") - 1), len(PHASES) - 1)
    return k, (t - _BOUNDS[k]) / PHASES[k][2]


def _smooth(u: float) -> float:
    u = min(1.0, max(0.0, u))
    return u * u * (3 - 2 * u)


def _clamp_inside(c: Container, X: np.ndarray, r: float) -> np.ndarray:
    for a, b in zip(c.A, c.b):
        v = X @ a + r - b
        X = X - np.maximum(v, 0)[:, None] * a[None, :]
    for cc, R in zip(c.C, c.R):
        d = X - cc
        nd = np.linalg.norm(d, axis=1)
        out = nd + r > R
        if np.any(out):
            X[out] = cc + d[out] * (max(R - r, 0) / np.maximum(nd[out], 1e-300))[:, None]
    return X


# --------------------------------------------------------------------------- the replay
@dataclass
class Frame:
    X: np.ndarray
    r: float
    phase: int
    overlap_pairs: int = 0
    overlap_max: float = 0.0
    overlapping: np.ndarray | None = None
    hop: int | None = None


class Replay:
    """Frames of one illustrative cycle ending exactly in ``(Xb, rb)``; a pure function of ``t``."""

    def __init__(self, c: Container, Xb, rb: float, seed: int = 0, lo=None, hi=None,
                 rattlers: np.ndarray | None = None):
        self.c, self.Xb, self.rb = c, np.asarray(Xb, float), float(rb)
        self.n = len(self.Xb)
        rng = np.random.default_rng(seed)
        if lo is None or hi is None:
            lo, hi = container_bbox(c)
        self.X0 = sample_inside(c, self.n, rng, 0.0, lo, hi)
        if len(self.X0) < self.n:                       # pathological: fall back to the best centres
            self.X0 = self.Xb + 0.0
        self.phase_w = rng.random((self.n, 2)) * 2 * math.pi
        self.freq = 0.6 + rng.random((self.n, 2))
        rat = np.flatnonzero(rattlers) if rattlers is not None else np.zeros(0, int)
        self.hop = int(rng.choice(rat)) if len(rat) else int(rng.integers(self.n)) if self.n else None
        self.Xwrong = None
        if self.hop is not None and self.n > 1:
            cand = sample_inside(c, 200, rng, self.rb * R_PRE, lo, hi)
            if len(cand):
                others = np.delete(self.Xb, self.hop, axis=0)
                far = np.min(np.linalg.norm(cand[:, None, :] - others[None, :, :], axis=2), axis=1)
                order = np.argsort(-far)
                pick = [i for i in order[:20] if np.linalg.norm(cand[i] - self.Xb[self.hop]) > 4 * self.rb]
                self.Xwrong = cand[pick[0] if pick else order[0]]
        self._memo: dict[int, Frame] = {}

    def _wobble(self, t: float, amp: float) -> np.ndarray:
        return amp * np.sin(self.freq * t * 2.2 + self.phase_w)

    def frame(self, t: float, key: int | None = None) -> Frame:
        if key is not None and key in self._memo:
            return self._memo[key]
        f = self._frame(t)
        if key is not None:
            if len(self._memo) > 400:
                self._memo.clear()
            self._memo[key] = f
        return f

    def _frame(self, t: float) -> Frame:
        k, u = phase_of(t)
        rb, c = self.rb, self.c
        T = self.Xb.copy()
        if self.hop is not None and self.Xwrong is not None:
            T[self.hop] = self.Xwrong
        if k == 0:
            X = _clamp_inside(c, self.X0 + self._wobble(t, 0.35 * rb), R_SOFT * rb)
            r = R_SOFT * rb
        elif k == 1:
            e = _smooth(u)
            start = _clamp_inside(c, self.X0 + self._wobble(t, 0.35 * rb * (1 - e)), R_SOFT * rb)
            r = (R_SOFT + (R_PRE - R_SOFT) * e) * rb
            X = (1 - e) * start + e * T
            w = 0.5 * (1 - e)
            if w > 0.01 and self.n > 1:
                for _ in range(2):                      # two cheap penalty-gradient (repulsion) steps
                    d = X[:, None, :] - X[None, :, :]
                    D = np.sqrt((d ** 2).sum(-1))
                    np.fill_diagonal(D, np.inf)
                    D = np.maximum(D, 1e-12)            # coincident centres: no force instead of 0/0
                    O = np.maximum(2 * r - D, 0.0)
                    X = X + w * 0.5 * ((O / D)[:, :, None] * d).sum(axis=1)
                    X = _clamp_inside(c, X, r)
        elif k == 2:
            e = _smooth(u)
            X = self.Xb.copy()
            if self.hop is not None and self.Xwrong is not None:
                a, b = self.Xwrong, self.Xb[self.hop]
                v = b - a
                nrm = np.array([-v[1], v[0]])
                X[self.hop] = a + e * v + math.sin(math.pi * e) * 0.18 * nrm
            r = R_PRE * rb
        elif k == 3:
            X = self.Xb
            r = (R_PRE + (1 - R_PRE) * _smooth(u)) * rb
        else:
            X, r = self.Xb, rb
        pairs, depth, ov = pair_overlaps(X, r) if k < 3 else (0, 0.0, None)
        return Frame(X, float(r), k, pairs, depth, ov, self.hop if k in (1, 2) else None)


# --------------------------------------------------------------------------- per-target data
@dataclass
class SimTarget:
    tbl: str
    n: int
    source: str                        # "in flight" or "latest new best"
    units: int = 0
    starts: int = 0


@dataclass
class TargetData:
    tbl: str
    n: int
    container: Container | None
    Xb: np.ndarray | None
    rb: float | None
    ref: Reference
    note: str = ""
    lo: np.ndarray | None = None
    hi: np.ndarray | None = None
    contacts: tuple[int, int] = (0, 0)
    rattlers: np.ndarray | None = None
    best_at: object = None                 # targets.best_at when loaded (reload when it changes)
    version: int = -1                      # CampaignMonitor.version when last checked
    _outline: dict = field(default_factory=dict)

    def outline(self, r: Raster) -> np.ndarray:
        key = (r.cols, r.rows, r.ascii)
        if key not in self._outline:
            self._outline = {key: r.outline(self.container)}
        return self._outline[key]


def load_target(outdir: Path, row, tbl: str, n: int) -> TargetData:
    """Container + best configuration of a target (best file read-only; spec from the DB otherwise)."""
    ref = Reference(row["ref_pk"] if row is not None else None, row["ref_mj"] if row is not None else None)
    if row is not None and _get(row, "kind") in ("free", "edge"):     # search runs: reference = density or saving
        ref = Reference(None, None)
    c = None
    note = ""
    Xb = rb = None
    rel = (row["best_file"] if row is not None else None) or f"best/{tbl}/{tbl}_n{n}.json"
    path = Path(outdir) / rel
    try:
        with open(path) as fh:
            d = json.load(fh)
        if "container" not in d and "key" in d:           # best file of `circlepack search`: raw centres
            from .driver import best_packing

            pk = best_packing(d)
            if pk is None:
                note = "an edge defect is not a packing: no picture"
            else:
                _, c, Xb, rb, _, _ = pk
        else:
            c = Container.from_dict(d["container"])
            Xb = np.asarray(d["centers"], float).reshape(-1, 2)
            rb = float(d["r"])
    except FileNotFoundError:
        note = "no best configuration saved yet"
    except (OSError, ValueError, KeyError, TypeError) as e:
        note = f"cannot read {rel}: {type(e).__name__}"
    if c is None and row is not None and row["spec"]:
        try:
            spec = json.loads(row["spec"]) if isinstance(row["spec"], str) else row["spec"]
            c = make_container(**spec)
        except (ValueError, TypeError, KeyError):
            c = None
    td = TargetData(tbl, n, c, Xb, rb, ref, note)
    if c is not None:
        td.lo, td.hi = container_bbox(c)
    if Xb is not None and rb is not None and c is not None:
        pc, wc, rat = contacts(c, Xb, rb)
        td.contacts, td.rattlers = (pc, wc), rat
    return td


def _get(row, key):
    try:
        return row[key]
    except (KeyError, IndexError):
        return None


def sim_targets(mon) -> list[SimTarget]:
    """Targets with units in flight (oldest first); if none, the latest NEW BEST targets."""
    fl = mon.inflight_targets()
    if fl:
        return [SimTarget(g["tbl"], g["n"], "in flight", g["units"], g["starts"]) for g in fl]
    return [SimTarget(g["tbl"], g["n"], "latest new best") for g in mon.latest_bests()]


def _fmt_r(r: float | None) -> str:
    return "-" if r is None else f"{r:.10f}"


# --------------------------------------------------------------------------- player
class SimPlayer:
    """Chooses the target, keeps the animation clock and renders the window body."""

    def __init__(self, outdir: str | Path, fps: float = 8.0, switch_every: float = CYCLE):
        self.outdir = Path(outdir)
        self.fps = max(0.0, float(fps))
        self.switch_every = switch_every
        self.targets: list[SimTarget] = []
        self.idx = 0
        self.clock = 0.0                  # animation seconds (frozen while paused)
        self.cycle_start = 0.0
        self.cycles = 0                   # seeds the random start of each cycle
        self.paused = False
        self._data: dict[tuple[str, int], TargetData] = {}
        self._replay: Replay | None = None
        self._replay_key = None
        self._cache_key = None
        self._cache_lines: list[Line] = []
        self._static: tuple[str, int] | None = None

    # ------------------------------------------------------------------ target selection
    @property
    def current(self) -> SimTarget | None:
        return self.targets[self.idx] if self.targets else None

    def set_targets(self, targets: list[SimTarget]) -> None:
        cur = self.current
        self.targets = list(targets)
        if cur is not None:
            for i, t in enumerate(self.targets):
                if (t.tbl, t.n) == (cur.tbl, cur.n):
                    self.idx = i
                    return
            self._restart()
        self.idx = min(self.idx, max(0, len(self.targets) - 1))

    def step(self, k: int) -> None:
        if self.targets:
            self.idx = (self.idx + k) % len(self.targets)
        self._restart()

    def _restart(self) -> None:
        self.cycle_start = self.clock
        self.cycles += 1
        self._replay = None

    def advance(self, dt: float) -> None:
        if self.paused or dt <= 0:
            return
        self.clock += dt
        if self.clock - self.cycle_start >= self.switch_every:
            if len(self.targets) > 1:
                self.idx = (self.idx + 1) % len(self.targets)
            self._restart()

    # ------------------------------------------------------------------ data
    def data(self, mon, t: SimTarget) -> TargetData:
        key = (t.tbl, t.n)
        ver = mon.version if mon is not None else 0
        td = self._data.get(key)
        if td is not None and td.version == ver:
            return td
        row = mon.target_row(t.tbl, t.n) if mon is not None else None
        best_at = row["best_at"] if row is not None else None
        if td is None or td.best_at != best_at:
            if len(self._data) > 16:
                self._data.clear()
            td = load_target(self.outdir, row, t.tbl, t.n)
            td.best_at = best_at
            self._data[key] = td
            self._replay = None
        td.version = ver
        return td

    def replay(self, td: TargetData) -> Replay | None:
        if td.Xb is None or td.container is None:
            return None
        key = (td.tbl, td.n, self.cycles, id(td))
        if self._replay is None or self._replay_key != key:
            self._replay = Replay(td.container, td.Xb, td.rb, seed=self.cycles * 7919 + td.n, lo=td.lo, hi=td.hi,
                                  rattlers=td.rattlers)
            self._replay_key = key
        return self._replay

    def frame_key(self) -> tuple:
        """Changes exactly when the picture changes (used to skip redundant redraws)."""
        t = self.clock - self.cycle_start
        cur = self.current
        if self.fps <= 0 or (cur is not None and self._static == (cur.tbl, cur.n)):
            fk = -1                       # static picture (fps 0, or no best file yet: container only)
        else:
            k, _ = phase_of(t)
            fk = -1 if k == len(PHASES) - 1 else int(t * self.fps)
        return (cur.tbl, cur.n) if cur else None, self.idx, self.cycles, fk

    # ------------------------------------------------------------------ rendering
    def lines(self, mon, w: int, h: int, ascii_only: bool) -> list[Line]:
        key = (self.frame_key(), w, h, ascii_only, mon.version if mon is not None else 0,
               self.paused, len(self.targets))
        if key == self._cache_key:
            return self._cache_lines
        self._cache_lines = self._lines(mon, w, h, ascii_only)
        self._cache_key = key
        return self._cache_lines

    def _lines(self, mon, w: int, h: int, ascii_only: bool) -> list[Line]:
        cur = self.current
        if cur is None:
            return [[("No units in flight and no best configuration yet.", "dim")]]
        td = self.data(mon, cur)
        L: list[Line] = []
        compact = h < 14
        src = (f"in flight: {cur.units} unit{'s' if cur.units != 1 else ''}, {cur.starts} starts"
               if cur.source == "in flight" else "latest NEW BEST (nothing in flight)")
        head: Line = [(f"{cur.tbl} n={cur.n}", "value"), (f" [{self.idx + 1}/{len(self.targets)}]", "dim"),
                      (" PAUSED" if self.paused else "", "warn")]
        if not compact:
            head.insert(1, ("  " + src, "text"))
        L.append(head)
        rp = self.replay(td)
        self._static = (cur.tbl, cur.n) if rp is None else None
        sep = "-" if ascii_only else "—"
        caption = (f"illustrative replay {sep} real final configuration of {cur.tbl} n={cur.n} "
                   f"(best r = {_fmt_r(td.rb)}); workers' internal state is not visible")
        if rp is None:
            L.append([(td.note or "no configuration", "warn")])
            pic_h = max(0, h - len(L) - 1)
            if td.container is not None and pic_h >= 2:
                r = Raster(w, pic_h, ascii_only, td.lo, td.hi)
                L += compose(r, [(td.outline(r), "sim_box")])
            L.append([("container only: the replay starts once a best file exists", "dim")])
            return L[:h]
        t = (CYCLE - 1e-6) if self.fps <= 0 else min(self.clock - self.cycle_start, CYCLE - 1e-6)
        fk = -1 if self.fps <= 0 else int(t * self.fps)
        f = rp.frame(fk / self.fps if self.fps > 0 else t, key=fk if fk >= 0 else None) if self.fps > 0 \
            else rp.frame(t)
        k = f.phase
        name, desc, _ = PHASES[k]
        ph: Line = ([(f"phase {k + 1}/4 ", "label")] if k < 4 else []) + [(name, "head")]
        if compact:
            L[0] += [("  ", "text")] + ph
        else:
            L.append(ph + [(f": {desc}", "text")])
        info: Line = [("r ", "label"), (f"{f.r:.6f}", "value"), (f" ({100 * f.r / td.rb:5.1f}% of best)", "dim")]
        if k < 3:
            info += [("  overlaps ", "label"), (f"{f.overlap_pairs}", "bad" if f.overlap_pairs else "good"),
                     (f" max {100 * f.overlap_max:.0f}% of d", "dim")]
        else:
            pc, wc = td.contacts
            nr = int(td.rattlers.sum()) if td.rattlers is not None else 0
            info += [("  contacts ", "label"), (f"{pc}+{wc} wall", "value"),
                     (f"  rattlers {nr}", "warn" if nr else "dim")]
        L.append(info)
        if k >= 3 and not compact:
            best = td.ref.best
            if best is not None:
                from decimal import Decimal
                gap = Decimal(repr(td.rb)) - best
                srch = getattr(mon, "kind", "campaign") == "search"
                L.append([("gap vs reference " if srch else "gap vs Packomania/M&J ", "label"),
                          (f"{float(gap):+.3e}", "good" if gap > 0 else
                           "value" if gap == 0 else "dim"),
                          (f" (rel {float(gap / best):+.2e}, ref {str(best)[:17]})", "dim")])
            elif getattr(mon, "kind", "campaign") == "search":
                L.append([("the reference of this run is not a radius", "dim")])
            else:
                L.append([("no Packomania/M&J reference", "dim")])
        cap_lines = 2 if not compact and w < len(caption) else 1
        pic_h = max(0, h - len(L) - cap_lines)
        if pic_h >= 2:
            r = Raster(w, pic_h, ascii_only, td.lo, td.hi)
            layers = []
            pts = r.circle_points(f.X, f.r)
            if f.hop is not None:
                layers.append((r.circles(f.X, f.r, np.arange(len(f.X)) == f.hop, pts), "sim_hop"))
            if f.overlapping is not None and f.overlapping.any():
                layers.append((r.circles(f.X, f.r, f.overlapping, pts), "sim_overlap"))
            if k == 4 and td.rattlers is not None and td.rattlers.any():
                layers.append((r.circles(f.X, f.r, td.rattlers, pts), "sim_rattler"))
            layers.append((r.circles(f.X, f.r, None, pts), "sim_disk"))
            layers.append((td.outline(r), "sim_box"))
            L += compose(r, layers)
        if cap_lines == 2:
            cut = caption.rfind(" ", 0, w)
            L += [[(caption[:cut], "dim")], [(caption[cut + 1:], "dim")]]
        else:
            if compact and w < len(caption):
                caption = f"illustrative replay {sep} real final best r={_fmt_r(td.rb)}; worker state not visible"
            L.append([(caption, "dim")])
        return L[:h]


def static_picture(mon, outdir, width: int, height: int, ascii_only: bool) -> list[Line]:
    """Final picture of the first in-flight (or latest best) target, for ``--plain``."""
    p = SimPlayer(outdir, fps=0)
    p.set_targets(sim_targets(mon))
    return p.lines(mon, width, height, ascii_only)

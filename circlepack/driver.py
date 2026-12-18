"""Small resumable search driver for targets given by a reference file (``circlepack search``).

    circlepack search local OUT --ref refs.json     [--workers 2:6] [--tables crc_700,...] [--prio prio.json]
    circlepack search free  OUT --ref crc_var.json  [--workers 4:10]
    circlepack search edge  OUT --ref edges.json    [--workers 2:5]
    circlepack search refs  REFS.json --tables ccq,crc_700 --n 201-600      (reference file from the records cache)
    circlepack search export OUT DEST [--all]                               (best files -> solution files)

``local`` : fixed containers at large n, maximise the radius. Fresh units are races of the compiled
            engine over constructive seeds and cut lattices (:func:`circlepack.seedrace.race_mixed`); one
            unit in five continues an elite solution with a long anneal above its radius. Without the
            compiled engine the units are those of :func:`circlepack.localsearch.search_unit` (numpy).
``free``  : rectangles of free aspect ratio (:mod:`circlepack.freerect`), maximise the density.
``edge``  : savings of strip-end defects (:mod:`circlepack.edges`), value ``1 + saving``; the library they
            form is turned into packings by ``scripts/free_edges.py``.

The reference file is a JSON object ``{key: value}``; its keys are the targets: ``"table:n"`` -> radius
(``local``), ``"n"`` -> density (``free``), ``"profile:k"`` -> ``1 + saving`` (``edge``). Values are what
a result is compared with (``rel = value / reference - 1``); they also set the target radius of a unit.

Run directory ``OUT`` (everything is written atomically; starting again resumes from the files):

    results.jsonl   one line per finished unit: key, seed, mode, count, wall, cpu, top (best value), t
    best/<key>.json best solution of each target: key, value, ref, rel, found_at, centers
    elite/<key>.json a few distinct good solutions that later units continue from
    state.json      heartbeat of the running driver (pid, target workers, units in flight); read by the monitor
    REPORT.md       summary, refreshed every two minutes
    pid, lock       the driver's pid and its exclusive lock

The driver prints its log to standard output: redirect it to ``OUT/search.log`` and ``circlepack campaign
monitor OUT`` shows it. Stop with ``touch OUT/STOP`` or SIGTERM: units in flight are finished first.
The files in ``best/`` are raw centres; ``circlepack search export`` writes them as solution files that
``circlepack verify --exact`` checks.

Worker control is for Linux (load average, ``/proc/meminfo``, battery and CPU temperature under ``/sys``);
elsewhere the driver simply keeps ``wmax`` workers bounded by the CPU count.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import datetime as dt
import json
import math
import multiprocessing as mp
import os
import signal
import sys
import time
import traceback
from collections import defaultdict
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np  # noqa: E402

try:                                        # POSIX only; without it two drivers on one directory are not detected
    import fcntl
except ImportError:                         # pragma: no cover
    fcntl = None

__all__ = ["Driver", "unit_free", "unit_edge", "unit_local", "run_unit", "make_refs", "export_best", "best_packing",
           "split_key", "key_file",
           "STATE_FORMAT", "N_ELITE", "add_parser", "main"]

N_ELITE = 6
STATE_FORMAT = "circlepack-search/1"
KINDS = ("free", "edge", "local")


def atomic(path: Path, obj) -> None:
    tmp = path.with_name(path.name + f".tmp{os.getpid()}")
    tmp.write_text(json.dumps(obj))
    os.replace(tmp, path)


def key_file(key: str) -> str:
    """File name of a target in ``best/`` and ``elite/`` (``crc_700:330`` -> ``crc_700_n330.json``)."""
    return key.replace(":", "_n") + ".json"


# --------------------------------------------------------------------------- workers
def init_worker(nice: int) -> None:
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    signal.signal(signal.SIGTERM, signal.SIG_DFL)
    if hasattr(os, "nice"):
        os.nice(nice)


def unit_free(n: int, seed: int, ref: float, elite: list, seconds: float) -> dict:
    """Fresh starts over the families of ``n``, or hops from an elite solution."""
    from scipy.spatial import cKDTree

    from .freerect import density, families, hop, polish_free, run_family

    rng = np.random.default_rng(seed)
    t0 = time.time()
    found: list[tuple[float, np.ndarray]] = []
    count = 0
    if elite and rng.random() < 0.4:
        mode = "hop"
        X = np.array(elite[int(len(elite) * rng.random() ** 2)], float)
        best = density(X)
        while time.time() - t0 < seconds:
            Y = hop(X, rng)
            count += 1
            if float(cKDTree(Y).query(Y, k=2)[0][:, 1].min()) < 0.8:
                continue
            Y, d = polish_free(Y, target=best)
            if d > best * (1 + 1e-12):
                X, best = Y, d
                found = [(best, X)]
    else:
        mode = "fresh"
        fam = families(n, 9)
        top = fam[0].density
        fam = [f for f in fam if f.density > max(top, ref) * (1 - 0.012)][:40] or fam[:5]
        w = np.array([math.exp(-(ref - f.density) / ref / 2.5e-3) + 0.02 for f in fam])
        w /= w.sum()
        while time.time() - t0 < seconds:
            f = fam[int(rng.choice(len(fam), p=w))]
            r = run_family(n, f, int(rng.integers(2**62)), hops=0, target=ref * (1 - 2e-3))
            count += 1
            found.append((r.density, r.X))
    found.sort(key=lambda t: -t[0])
    return dict(mode=mode, count=count, sols=[(d, X.tolist()) for d, X in found[:3]])


def unit_edge(key: str, seed: int, elite: list, seconds: float) -> dict:
    """Fresh edge starts, or hops from the best known defect of this profile."""
    from .edges import EdgeProblem

    prof, k = key.split(":")
    P = EdgeProblem(tuple(map(int, prof)), int(k))
    rng = np.random.default_rng(seed)
    t0 = time.time()
    count, best, bx, sols = 0, -9.0, None, []
    cont = bool(elite) and rng.random() < 0.5
    if cont:
        bx = np.array(elite[int(len(elite) * rng.random() ** 2)], float)
        best = float(bx[:, 0].min())
        if best < 0:
            bx, best = bx, -9.0
    while time.time() - t0 < (0.0 if cont else 0.4) * seconds or bx is None:
        X, p = P.solve(P.start(rng), floor=0.6 * max(best, 0.0))
        count += 1
        if p > best:
            best, bx = p, X
        if bx is None and time.time() - t0 > seconds:
            return dict(mode="fresh", count=count, sols=[])
    # threshold-accepting hops: the walker may lose a little, the best is kept
    cur, cp = bx, best
    tol = 0.0 if rng.random() < 0.5 else 10 ** rng.uniform(-3.5, -1.5)
    while time.time() - t0 < seconds:
        X, p = P.solve(P.hop(cur, rng), floor=cp - tol)
        count += 1
        if p > cp - tol:
            cur, cp = X, p
            if p > best + 1e-13:
                best, bx = p, X
    if best > -0.5:
        sols = [(1.0 + best, bx.tolist())]
    return dict(mode="cont" if cont else "fresh", count=count, sols=sols)


def unit_local(table: str, n: int, seed: int, ref: float, elite: list, seconds: float) -> dict:
    """Compiled engine: a race of fresh starts (seeds and lattices), or a long anneal of an elite above its radius."""
    from .cengine import anneal_c, available
    from .energy import feasible_radius
    from .localsearch import _polish, container_for, search_unit

    if not available():
        return search_unit(table, n, seed, ref, elite, seconds)
    rng = np.random.default_rng(seed)
    if elite and rng.random() < 0.2:
        c = container_for(table)
        X = np.array(elite[int(len(elite) * rng.random() ** 2)], float)
        top = feasible_radius(np.array(elite[0], float), c)
        rt = max(top, feasible_radius(X, c)) * (1 + 10 ** rng.uniform(-5, -3.3))
        X, E, st = anneal_c(X, rt, c, int(seed % 2**31), seconds=0.85 * seconds)
        X, r = _polish(X, c)
        return dict(mode="cont", count=int(st["tried"]), sols=[(r, X.tolist())], energy=float(E))
    from .seedrace import race_mixed

    X, info = race_mixed(table, n, int(seed % 2**31), ref, seconds)
    c = container_for(table)
    return dict(mode="race", count=int(info.get("tried", 0)), sols=[(feasible_radius(X, c), np.asarray(X).tolist())],
                energy=float(info.get("energy", -1.0)))


def run_unit(kind: str, key: str, seed: int, ref: float, elite: list, seconds: float) -> dict:
    t0, c0 = time.time(), time.process_time()
    try:
        if kind == "free":
            out = unit_free(int(key), seed, ref, elite, seconds)
        elif kind == "edge":
            out = unit_edge(key, seed, elite, seconds)
        else:
            table, n = key.rsplit(":", 1)
            out = unit_local(table, int(n), seed, ref, elite, seconds)
    except Exception:
        out = dict(mode="error", count=0, sols=[], error=traceback.format_exc()[-800:])
    out.update(key=key, seed=seed, wall=time.time() - t0, cpu=time.process_time() - c0)
    return out


# --------------------------------------------------------------------------- driver
class Driver:
    def __init__(self, a):
        self.a, self.kind, self.out = a, a.kind, Path(a.out)
        for d in ("best", "elite"):
            (self.out / d).mkdir(parents=True, exist_ok=True)
        self.lock = open(self.out / "lock", "w")
        if fcntl is not None:
            try:
                fcntl.flock(self.lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except OSError:
                raise SystemExit(f"circlepack search: another driver is running on {self.out}") from None
            os.set_inheritable(self.lock.fileno(), False)
        self.ref = {k: float(v) for k, v in json.loads(Path(a.ref).read_text()).items()}
        tabs = set(a.tables.split(",")) if a.tables else None
        self.keys = [k for k in self.ref if tabs is None or k.rsplit(":", 1)[0] in tabs]
        if not self.keys:
            raise SystemExit(f"circlepack search: no target in {a.ref}" + (f" for tables {a.tables}" if a.tables else ""))
        self.prio = {k: float(v) for k, v in json.loads(Path(a.prio).read_text()).items()} if a.prio else {}
        self.elite: dict[str, list] = defaultdict(list)
        self.units, self.cpu, self.counts = defaultdict(int), defaultdict(float), defaultdict(int)
        self.found_at: dict[str, float] = {}
        self.stop = False
        self.temps: list[float] = []
        self.t0 = time.time()
        self.load()

    def load(self):
        for f in (self.out / "elite").glob("*.json"):
            d = json.loads(f.read_text())
            self.elite[d["key"]] = [(v, X) for v, X in d["sols"]]
            self.found_at[d["key"]] = d.get("found_at", 0.0)
        p = self.out / "results.jsonl"
        if p.exists():
            for line in p.open():
                try:
                    r = json.loads(line)
                except json.JSONDecodeError:
                    continue
                self.units[r["key"]] += 1
                self.cpu[r["key"]] += r["cpu"]
                self.counts[r["key"]] += r["count"]
        self.res = p.open("a", buffering=1)

    def log(self, s):
        line = f"{dt.datetime.now():%F %T} {s}"
        print(line, flush=True)

    def gain(self, k):
        return self.elite[k][0][0] / self.ref[k] - 1.0 if self.elite[k] else -1.0

    def pick(self, inflight, rng):
        """Least-explored target first, weighted: near misses get up to three times the units."""
        best, bk = 1e99, None
        for k in self.keys:
            g = self.gain(k)
            w = self.prio.get(k, 1.0)
            if self.units[k] >= 3 and -self.a.near < g < -1e-9:
                w *= 3.0
            c = (self.units[k] + 2 * inflight[k] + 0.5 * rng.random()) / w
            if c < best:
                best, bk = c, k
        return bk

    def target_workers(self, own):
        lo, hi = self.a.wmin, self.a.wmax
        try:
            excess = max(0.0, os.getloadavg()[0] - own)
        except (OSError, AttributeError):
            excess = 0.0
        t = (os.cpu_count() or 1) - self.a.reserve - round(excess)
        try:
            for line in open("/proc/meminfo"):
                if line.startswith("MemAvailable") and int(line.split()[1]) < 2.5e6:
                    return 1
        except (OSError, ValueError):
            pass
        try:                                            # a laptop running on battery: pause
            ac = [int(f.read_text()) for f in Path("/sys/class/power_supply").glob("AC*/online")]
            if ac and not any(ac):
                return 0
        except (OSError, ValueError):
            pass
        temp = sum(self.temps) / len(self.temps) if self.temps else None   # last ~2 minutes
        if temp and temp > self.a.tmax:
            t = min(t, max(1, own - 1))
        return max(lo if not (temp and temp > self.a.tmax) else 1, min(hi, t))

    @staticmethod
    def temperature():
        for h in Path("/sys/class/hwmon").glob("hwmon*"):
            try:
                if (h / "name").read_text().strip() in ("k10temp", "coretemp"):
                    return int((h / "temp1_input").read_text()) / 1000
            except (OSError, ValueError):
                pass
        return None

    def accept(self, r):
        k = r["key"]
        self.units[k] += 1
        self.cpu[k] += r["cpu"]
        self.counts[k] += r["count"]
        top = r["sols"][0][0] if r["sols"] else None
        self.res.write(json.dumps({x: r[x] for x in ("key", "seed", "mode", "count", "wall", "cpu")} |
                                  {"top": top, "t": time.time()} | ({"error": r["error"]} if "error" in r else {})) + "\n")
        if "error" in r:
            self.log(f"ERROR {k}: {r['error'][-300:]}")
        if not r["sols"]:
            return
        old = self.elite[k][0][0] if self.elite[k] else 0.0
        E = self.elite[k] + [(v, X) for v, X in r["sols"]]
        E.sort(key=lambda t: -t[0])
        keep = []
        for v, X in E:
            if all(abs(v / u - 1) > 1e-9 for u, _ in keep):
                keep.append((v, X))
        self.elite[k] = keep[:N_ELITE]
        new = keep[0][0]
        if new > old * (1 + 1e-13):
            self.found_at[k] = time.time()
            g = new / self.ref[k] - 1
            tag = "CANDIDATE" if g > 1e-9 else "MATCH" if g > -1e-9 else "below"
            if new > old * (1 + 1e-12):
                self.log(f"{k} {r['mode']} NEW BEST {new:.12f} rel {g:+.2e} [{tag}]")
            atomic(self.out / "best" / key_file(k),
                   dict(key=k, value=new, ref=self.ref[k], rel=g, found_at=self.found_at[k], centers=keep[0][1]))
        atomic(self.out / "elite" / key_file(k),
               dict(key=k, found_at=self.found_at.get(k, 0.0), sols=self.elite[k]))

    def heartbeat(self, workers: int, inflight: list, running: bool = True) -> None:
        """``state.json``: what a monitor cannot derive from the result files (cleared pid = clean stop)."""
        try:
            atomic(self.out / "state.json",
                   dict(format=STATE_FORMAT, kind=self.kind, pid=os.getpid() if running else None, started_at=self.t0,
                        heartbeat=time.time(), target_workers=workers, inflight=sorted(inflight),
                        targets=len(self.keys), unit=self.a.unit, ref_path=str(Path(self.a.ref).resolve()),
                        tables=sorted(self.a.tables.split(",")) if self.a.tables else None))
        except OSError:
            pass

    def report(self, own):
        c = sorted(((self.gain(k), k) for k in self.keys if self.elite[k] and self.gain(k) > 1e-9), reverse=True)
        m = sum(abs(self.gain(k)) <= 1e-9 for k in self.keys if self.elite[k])
        done = [k for k in self.keys if self.units[k]]
        L = [f"# {self.kind} search", "",
             f"Updated {dt.datetime.now():%F %T}; pid {os.getpid()}, workers {own}, temperature {self.temperature()} C",
             f"- targets {len(self.keys)}, visited {len(done)}, units {sum(self.units.values())}, "
             f"CPU {sum(self.cpu.values()) / 3600:.1f} h",
             f"- above reference: **{len(c)}**; equal: {m}; below: {sum(bool(self.elite[k]) for k in self.keys) - m - len(c)}", "",
             "| target | ours | reference | rel. gain | units | found |", "|---|---:|---:|---:|---:|---|"]
        for g, k in c:
            L.append(f"| {k} | {self.elite[k][0][0]:.13f} | {self.ref[k]:.13f} | {g:.2e} | {self.units[k]} | "
                     f"{dt.datetime.fromtimestamp(self.found_at.get(k, 0)):%m-%d %H:%M} |")
        (self.out / "REPORT.md").write_text("\n".join(L) + "\n")

    def main(self):
        def onsig(*_):
            self.stop = True
        signal.signal(signal.SIGTERM, onsig)
        signal.signal(signal.SIGINT, onsig)
        (self.out / "STOP").unlink(missing_ok=True)
        (self.out / "pid").write_text(str(os.getpid()))
        rng = np.random.default_rng()
        inflight: dict[str, int] = defaultdict(int)
        self.log(f"start {self.kind}: {len(self.keys)} targets, {sum(self.units.values())} units done, pid {os.getpid()}")
        ctx = mp.get_context("spawn")
        ex = cf.ProcessPoolExecutor(self.a.wmax, mp_context=ctx, initializer=init_worker, initargs=(self.a.nice,))
        fut = {}
        tw, t_w, t_rep = self.a.wmin, 0.0, 0.0
        while True:
            x = self.temperature()
            if x:
                self.temps = (self.temps + [x])[-25:]
            if (self.out / "STOP").exists():
                self.stop = True
            if not self.stop:
                if time.time() - t_w > 45:
                    nw, t_w = self.target_workers(len(fut)), time.time()
                    if nw != tw:
                        self.log(f"workers {tw} -> {nw} (load {_load1():.1f}, {self.temperature()} C now)")
                    tw = nw
                while len(fut) < tw:
                    k = self.pick(inflight, rng)
                    inflight[k] += 1
                    f = ex.submit(run_unit, self.kind, k, int(rng.integers(2**62)), self.ref[k],
                                  [X for _, X in self.elite[k]], self.a.unit)
                    fut[f] = k
            elif not fut:
                break
            self.heartbeat(tw, list(fut.values()))
            if not fut:                                     # paused
                time.sleep(5)
                continue
            done, _ = cf.wait(list(fut), timeout=5, return_when=cf.FIRST_COMPLETED)
            for f in done:
                inflight[fut.pop(f)] -= 1
                self.accept(f.result())
            if time.time() - t_rep > 120:
                self.report(len(fut))
                t_rep = time.time()
        ex.shutdown()
        self.report(0)
        self.heartbeat(0, [], running=False)
        self.log("stopped cleanly")
        return 0


def _load1() -> float:
    try:
        return os.getloadavg()[0]
    except (OSError, AttributeError):
        return 0.0


# --------------------------------------------------------------------------- reference files
def _span(text: str) -> tuple[int, int]:
    a, _, b = text.partition("-")
    return int(a), int(b or a)


def make_refs(tables: list[str] | None = None, n_range: tuple[int, int] = (201, 10**9), *, free: bool = False,
              edge: bool = False, rows: tuple[int, int] = (3, 12), defects: tuple[int, int] = (1, 3)) -> dict:
    """A reference file for the driver.

    Default: ``{"table:n": radius}`` from the downloaded Packomania tables (``circlepack records fetch``)
    for the Packomania codes ``tables`` (all cached tables if ``None``) and ``n`` in ``n_range``.
    ``free``: ``{"n": density}`` of the best closed-form hexagonal arrangement, a baseline to start from
    when no table of best-known densities is at hand. ``edge``: ``{"profile:k": 1.0}`` (no saving yet)
    for alternating profiles of ``rows`` rows with ``k`` in ``defects`` circles removed.
    """
    lo, hi = n_range
    if free:
        from .freerect import families
        return {str(n): families(n, 9)[0].density for n in range(max(lo, 2), hi + 1)}
    if edge:
        return {"".join(str((i + f) % 2) for i in range(s)) + f":{k}": 1.0
                for s in range(rows[0], rows[1] + 1) for f in ((0, 1) if s % 2 else (0,))
                for k in range(defects[0], defects[1] + 1)}
    from .records import available, load_records, table_info
    out: dict[str, float] = {}
    for name in (tables if tables else available()):
        code = table_info(name).code
        for n, r in sorted(load_records(code).items()):
            if lo <= n <= hi:
                out[f"{code}:{n}"] = float(r)
    return out


def split_key(key: str) -> tuple[str, str, int]:
    """``(kind, table, n)`` of a target key: ``("local", "crc_700", 330)``, ``("free", "crc_var", 150)`` or
    ``("edge", "01010", 2)`` (profile and number of removed circles)."""
    if ":" not in key:
        return "free", "crc_var", int(key)
    head, tail = key.rsplit(":", 1)
    return ("edge" if head.isdigit() else "local"), head, int(tail)


def best_packing(d: dict):
    """A ``best/`` (or ``elite/``) file as a packing: ``(file name, container, centres, r, value, meta)``, or ``None``.

    The radius is recomputed from the centres. ``local``: the container of the table; ``free``: the
    rectangle ``1 x h`` the packing needs (Packomania ``crc_var`` convention), value = density. Edge
    defects are not packings (``None``): ``scripts/free_edges.py`` assembles them.
    """
    from .energy import feasible_radius

    kind, table, n = split_key(d["key"])
    centres = d["centers"] if "centers" in d else d["sols"][0][1]       # an elite file: its first solution
    X = np.asarray(centres, float).reshape(-1, 2)
    if kind == "local":
        from .localsearch import container_for
        c = container_for(table)
        r = feasible_radius(X, c)
        return f"{table}_n{n}.json", c, X, r, r, {"table": table}
    if kind == "free":
        from .containers import rectangle
        from .freerect import to_packomania
        C, r, h = to_packomania(X)
        c = rectangle(1.0, float(np.nextafter(h, 2)))
        r = feasible_radius(C, c)
        value = len(C) * math.pi * r * r / h
        return f"crc_var_n{n}.json", c, C, r, value, {"density": value, "height": h}
    return None


def export_best(run_dir: str | Path, dest: str | Path, *, above_only: bool = True, tol: float = 1e-9) -> list[dict]:
    """Write the best files of a ``local`` or ``free`` run as solution files (``circlepack verify`` format).

    Only targets above their reference by more than ``tol`` unless ``above_only`` is false. Returns one
    row per file written (``key, value, ref, rel, file``).
    """
    from .solution import save_solution

    run_dir, dest = Path(run_dir), Path(dest)
    rows = []
    for f in sorted((run_dir / "best").glob("*.json")):
        d = json.loads(f.read_text())
        pk = best_packing(d)
        if pk is None:
            continue
        name, c, X, r, value, meta = pk
        ref = float(d["ref"])
        rel = value / ref - 1.0
        if above_only and rel <= tol:
            continue
        save_solution(dest / name, c, X, r, {**meta, "generator": "circlepack search", "key": d["key"],
                                             "reference": ref, "rel": rel, "found_at": d.get("found_at")})
        rows.append(dict(key=d["key"], value=value, ref=ref, rel=rel, file=str(dest / name)))
    return rows


# --------------------------------------------------------------------------- CLI
def _add_run_args(p: argparse.ArgumentParser) -> None:
    p.add_argument("out", help="run directory (created; an existing one is resumed)")
    p.add_argument("--ref", required=True, help="JSON {key: reference value}; the keys are the targets")
    p.add_argument("--prio", help="JSON {key: weight}: share of the units a target gets (default 1)")
    p.add_argument("--tables", help="local: only these Packomania codes, comma separated")
    p.add_argument("--workers", default="4:10", metavar="MIN:MAX", help="worker processes (default 4:10)")
    p.add_argument("--reserve", type=int, default=2, help="CPUs left free (default 2)")
    p.add_argument("--unit", type=float, default=60.0, help="seconds per unit (default 60)")
    p.add_argument("--near", type=float, default=3e-4, help="near miss: closer than this below the reference")
    p.add_argument("--nice", type=int, default=15)
    p.add_argument("--tmax", type=float, default=200.0, help="shed workers above this CPU temperature (C)")


def _run(a) -> int:
    lo, _, hi = str(a.workers).partition(":")
    a.wmin, a.wmax = int(lo), int(hi or lo)
    return Driver(a).main()


def cmd_search(a) -> int:
    if a.kind in KINDS:
        return _run(a)
    if a.kind == "refs":
        try:
            refs = make_refs(a.tables.split(",") if a.tables else None, _span(a.n), free=a.free, edge=a.edge,
                             rows=_span(a.rows), defects=_span(a.defects))
        except LookupError as e:
            raise SystemExit(f"circlepack search refs: {e}") from None
        if not refs:
            raise SystemExit("circlepack search refs: nothing to write (no cached table? run `circlepack records fetch`)")
        Path(a.out).write_text(json.dumps(refs, indent=0) + "\n")
        print(f"wrote {a.out}: {len(refs)} targets")
        return 0
    rows = export_best(a.out, a.dest, above_only=not a.all)
    for r in rows:
        print(f"{r['key']:>14s}  {r['value']:.15f}  ref {r['ref']:.15f}  rel {r['rel']:+.3e}  {r['file']}")
    print(f"wrote {len(rows)} solution file(s) to {a.dest}; check them with: circlepack verify {a.dest}/*.json --exact")
    return 0


def add_parser(sub) -> None:
    p = sub.add_parser("search", help="resumable search driver for large n, free-aspect rectangles and strip ends",
                       description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    kinds = p.add_subparsers(dest="kind", required=True)
    for kind, text in (("local", "fixed containers at large n (compiled engine, seeds and lattices)"),
                       ("free", "rectangles of free aspect ratio: maximise the density"),
                       ("edge", "defects at the ends of hexagonal strips (library for scripts/free_edges.py)")):
        q = kinds.add_parser(kind, help=text)
        _add_run_args(q)
        q.set_defaults(func=cmd_search)
    q = kinds.add_parser("refs", help="write a reference file (from the records cache, or a baseline)")
    q.add_argument("out", help="JSON file to write")
    q.add_argument("--tables", help="Packomania codes or table names, comma separated (default: every cached table)")
    q.add_argument("--n", default="201-100000", metavar="A-B", help="range of n (default 201 and above)")
    q.add_argument("--free", action="store_true", help="free-aspect baseline: best closed-form hexagonal density")
    q.add_argument("--edge", action="store_true", help="edge targets with reference 1.0 (no saving yet)")
    q.add_argument("--rows", default="3-12", metavar="A-B", help="--edge: rows of the strip (default 3-12)")
    q.add_argument("--defects", default="1-3", metavar="A-B", help="--edge: circles removed (default 1-3)")
    q.set_defaults(func=cmd_search)
    q = kinds.add_parser("export", help="best files of a local/free run -> solution files for `circlepack verify`")
    q.add_argument("out", help="run directory")
    q.add_argument("dest", help="directory for the solution files")
    q.add_argument("--all", action="store_true", help="also targets that are not above their reference")
    q.set_defaults(func=cmd_search)


def main(argv: list[str] | None = None) -> int:
    """Entry point of ``scripts/search_driver.py`` (same arguments as ``circlepack search``)."""
    ap = argparse.ArgumentParser(prog="circlepack search")
    add_parser(ap.add_subparsers(dest="cmd", required=True))
    a = ap.parse_args(["search"] + list(sys.argv[1:] if argv is None else argv))
    return a.func(a)


if __name__ == "__main__":
    sys.exit(main())

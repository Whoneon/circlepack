"""Read-only data layer of ``circlepack campaign monitor``.

Everything here only *reads* a run directory. Two formats are understood
(:func:`open_monitor` picks the right class):

* a **campaign** directory of ``circlepack campaign run`` (:class:`CampaignMonitor`):
  the SQLite state is opened with ``mode=ro`` (one short query at a time, no
  transaction kept open) and ``campaign.log`` is tailed incrementally;
* a **search** directory of ``circlepack search`` (:class:`SearchMonitor`):
  ``results.jsonl`` is read incrementally, ``best/*.json`` when a file changes,
  ``state.json`` (the driver's heartbeat) every time, and ``search.log`` is
  tailed if the driver's output was redirected there.

System figures come from ``/proc`` and ``/sys``. The single write the monitor
can perform (the ``STOP`` file, after confirmation in the UI) is
:func:`request_stop`; both drivers stop gracefully when they see it.

The panels (:mod:`circlepack.monitor_view`) and the curses UI
(:mod:`circlepack.monitor_tui`) are built on these two classes.
"""
from __future__ import annotations

import glob
import json
import os
import re
import sqlite3
import subprocess
import threading
import time
from collections import deque
from dataclasses import dataclass, field
from decimal import Decimal
from pathlib import Path

from .campaign import MAX_ERRORS, est_seconds_per_start, remaining_starts
from .references import Reference

__all__ = ["CampaignMonitor", "SearchMonitor", "open_monitor", "run_format", "classify_driver", "classify_log_line",
           "read_cpu_temp", "parse_inhibit",
           "aggregate_priorities", "build_candidates", "load_sealed", "LogTail", "request_stop",
           "verify_candidate", "spec_name", "STALE_AFTER", "DEFAULT_WEAK"]

#: heartbeat older than this (seconds) with a live pid -> STALE (same threshold as the report)
STALE_AFTER = 300.0
#: absolute gain at or below which a candidate is "weak" (exact verify uses r - 1e-12)
DEFAULT_WEAK = 1e-10
CAND_VERDICTS = ("RECORD CANDIDATE", "MARGINAL")
REACHED = ("MATCH", "RECORD CANDIDATE", "MARGINAL")


# --------------------------------------------------------------------------- driver state
def pid_alive(pid, proc: str | Path = "/proc") -> bool:
    """``/proc/<pid>`` exists and (if readable) its command line looks like a Python/circlepack process."""
    try:
        pid = int(pid)
    except (TypeError, ValueError):
        return False
    if pid <= 0:
        return False
    d = Path(proc) / str(pid)
    if not d.exists():
        return False
    try:
        cmd = (d / "cmdline").read_bytes().replace(b"\0", b" ").decode(errors="replace")
    except OSError:
        return True
    return not cmd.strip() or "python" in cmd or "circlepack" in cmd     # guard against pid reuse


def classify_driver(pid, alive: bool, heartbeat_age: float | None, stop_requested: bool = False,
                    stale_after: float = STALE_AFTER) -> tuple[str, str]:
    """``(state, detail)`` with state in RUNNING / STOPPING / STALE / STOPPED.

    * no pid recorded (the driver clears it on a clean exit)  -> STOPPED;
    * pid recorded but the process is gone (killed, power cut) -> STALE;
    * process alive but no heartbeat for ``stale_after`` s     -> STALE (hung?);
    * alive, fresh heartbeat, ``STOP``/``.stopping`` present    -> STOPPING;
    * otherwise                                                -> RUNNING.
    """
    if pid in (None, "", 0):
        return "STOPPED", "clean stop (no pid recorded)"
    if not alive:
        return "STALE", f"pid {pid} is gone without a clean stop"
    if heartbeat_age is None or heartbeat_age > stale_after:
        age = "never" if heartbeat_age is None else fmt_age(heartbeat_age) + " ago"
        return "STALE", f"pid {pid} alive but last heartbeat {age}"
    if stop_requested:
        return "STOPPING", "STOP requested, draining units"
    return "RUNNING", ""


# --------------------------------------------------------------------------- formatting helpers
def fmt_age(sec: float | None) -> str:
    if sec is None:
        return "-"
    sec = max(0.0, float(sec))
    if sec < 90:
        return f"{sec:.0f} s"
    if sec < 5400:
        return f"{sec / 60:.0f} min"
    if sec < 2 * 86400:
        return f"{sec / 3600:.1f} h"
    return f"{sec / 86400:.1f} d"


def fmt_hours(sec: float | None) -> str:
    sec = float(sec or 0)
    return f"{sec / 3600:.1f}h" if sec >= 3600 else f"{sec / 60:.0f}m"


def spec_name(spec) -> str:
    """Short human name of a container spec (``square``, ``polygon k=10``, ``rectangle 1x0.3``)."""
    if isinstance(spec, str):
        try:
            spec = json.loads(spec)
        except ValueError:
            return spec
    if not isinstance(spec, dict):
        return "?"
    t = spec.get("type", "?")
    if t == "regular_polygon":
        return f"regular_polygon k={spec.get('k')}"
    if t == "rectangle":
        return f"rectangle {spec.get('width', 1):g}x{spec.get('height', 1):g}"
    extra = [f"{k}={v}" for k, v in spec.items() if k != "type"]
    return " ".join([t] + extra)


# --------------------------------------------------------------------------- system readers
def read_loadavg(root: str | Path = "/") -> tuple[float, float, float] | None:
    try:
        a = (Path(root) / "proc/loadavg").read_text().split()
        return float(a[0]), float(a[1]), float(a[2])
    except (OSError, ValueError, IndexError):
        return None


def read_mem_available_gib(root: str | Path = "/") -> float | None:
    try:
        with open(Path(root) / "proc/meminfo") as f:
            for line in f:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) / 2**20
    except (OSError, ValueError):
        pass
    return None


_CPU_HWMON = ("k10temp", "zenpower", "coretemp", "cpu_thermal", "soc_thermal")
_CPU_LABELS = ("Tctl", "Tdie", "Package id 0")
_CPU_ZONES = ("x86_pkg_temp", "cpu-thermal", "cpu_thermal", "soc_thermal", "k10temp", "acpitz")


def read_cpu_temp(root: str | Path = "/") -> tuple[float | None, str]:
    """CPU temperature in degrees C and its source, or ``(None, "n/a")``.

    hwmon devices named k10temp (AMD; label Tctl/Tdie, else temp1), zenpower or
    coretemp (Intel, "Package id 0") are preferred; then thermal zones.
    """
    root = Path(root)
    found: dict[str, Path] = {}
    for d in sorted(glob.glob(str(root / "sys/class/hwmon/hwmon*"))):
        try:
            name = (Path(d) / "name").read_text().strip()
        except OSError:
            continue
        found.setdefault(name, Path(d))
    for name in _CPU_HWMON:
        d = found.get(name)
        if d is None:
            continue
        inputs = sorted(d.glob("temp*_input"))
        pick = None
        for lab in _CPU_LABELS:
            for p in inputs:
                try:
                    if (p.parent / p.name.replace("_input", "_label")).read_text().strip() == lab:
                        pick = (p, lab)
                        break
                except OSError:
                    continue
            if pick:
                break
        if pick is None and (d / "temp1_input").exists():
            pick = (d / "temp1_input", "temp1")
        if pick:
            try:
                return int(pick[0].read_text().strip()) / 1000.0, f"{name} {pick[1]}"
            except (OSError, ValueError):
                pass
    zones = sorted(glob.glob(str(root / "sys/class/thermal/thermal_zone*")))
    for want in _CPU_ZONES:
        for z in zones:
            try:
                if (Path(z) / "type").read_text().strip() == want:
                    return int((Path(z) / "temp").read_text().strip()) / 1000.0, f"zone {want}"
            except (OSError, ValueError):
                continue
    return None, "n/a"


def disk_usage(path: str | Path) -> tuple[int, int] | None:
    """``(free_bytes_for_user, total_bytes)`` of the filesystem holding ``path``."""
    try:
        s = os.statvfs(path)
    except OSError:
        return None
    return s.f_bavail * s.f_frsize, s.f_blocks * s.f_frsize


def parse_inhibit(text: str, pids: set[int] | None = None) -> tuple[bool, str]:
    """Look for a *blocking sleep* inhibitor of the campaign in ``systemd-inhibit --list`` output.

    Matches a line whose PID is one of ``pids`` (the driver and its parent, the
    ``systemd-inhibit`` wrapper) or that mentions circlepack/campaign.
    """
    pids = pids or set()
    for line in text.splitlines():
        if "sleep" not in line or "block" not in line.split()[-1:]:
            continue
        parts = line.split()
        line_pids = {int(p) for p in parts if p.isdigit()}
        if line_pids & pids or "circlepack" in line or "campaign" in line.lower():
            who = parts[0]
            pid = next((p for p in parts[1:] if p.isdigit() and int(p) in pids), None)
            return True, f"sleep blocked by {who}" + (f" (pid {pid})" if pid else "")
    return False, "no sleep inhibitor for the campaign"


class InhibitChecker:
    """Runs ``systemd-inhibit --list`` in a background thread at most every ``period`` seconds."""

    def __init__(self, period: float = 30.0, enabled: bool = True):
        self.period = period
        self.enabled = enabled
        self.result: tuple[bool | None, str] = (None, "checking..." if enabled else "not checked")
        self._next = 0.0
        self._busy = False
        self.sync = False             # run in the caller's thread (--once)

    def poll(self, pids: set[int], now: float) -> None:
        if not self.enabled or self._busy or now < self._next:
            return
        self._next = now + self.period
        self._busy = True
        if self.sync:
            self._run(set(pids))
        else:
            threading.Thread(target=self._run, args=(set(pids),), daemon=True).start()

    def _run(self, pids: set[int]) -> None:
        try:
            out = subprocess.run(["systemd-inhibit", "--list", "--no-pager"], capture_output=True, text=True,
                                 timeout=5).stdout
            self.result = parse_inhibit(out, pids)
        except (OSError, subprocess.SubprocessError):
            self.result = (None, "n/a (systemd-inhibit unavailable)")
        finally:
            self._busy = False


# --------------------------------------------------------------------------- log
_WORKERS_RE = re.compile(r"\bworkers (\d+) -> (\d+)")
_ERROR_RE = re.compile(r"Traceback|\bERROR\b|\b\w*Error\b|\bException\b")


def classify_log_line(line: str, prev: str | None = None) -> str:
    """Category of a ``campaign.log`` line, used for colouring.

    ``error`` (Traceback/Error and indented traceback continuation lines),
    ``candidate`` (RECORD CANDIDATE), ``marginal`` (MARGINAL/UNVERIFIED),
    ``workers`` ("workers a -> b"), ``match`` (NEW BEST ... [MATCH]),
    ``below`` ([BELOW]), ``header`` (launcher "==== start" lines), ``info``
    (driver start/stop) or ``normal``.
    """
    if prev == "error" and (line.startswith((" ", "\t")) or not line[:4].isdigit()) and line.strip():
        return "error"
    if _ERROR_RE.search(line):
        return "error"
    if "RECORD CANDIDATE" in line or "[CANDIDATE]" in line:
        return "candidate"
    if "MARGINAL" in line or "UNVERIFIED" in line:
        return "marginal"
    if _WORKERS_RE.search(line):
        return "workers"
    if "[BELOW]" in line or "[below]" in line:
        return "below"
    if "NEW BEST" in line and "[MATCH]" in line:
        return "match"
    if line.startswith("===="):
        return "header"
    if re.search(r"\d\d:\d\d:\d\d (campaign |start |stopping|stopped|queue exhausted|killing|another driver)", line):
        return "info"
    return "normal"


class LogTail:
    """Incremental tail of a growing text file (handles truncation and replacement)."""

    def __init__(self, path: str | Path, max_lines: int = 2000, initial_bytes: int = 256 * 1024):
        self.path = Path(path)
        self.max_lines = max_lines
        self.initial_bytes = initial_bytes
        self.lines: deque[tuple[str, str]] = deque(maxlen=max_lines)   # (category, text)
        self.offset = 0
        self.ino = None
        self.partial = b""
        self.workers: tuple[int, int, str] | None = None     # last "workers a -> b" (a, b, timestamp)
        self.total_new = 0
        self.size = 0

    def _reset(self) -> None:
        self.lines.clear()
        self.offset = 0
        self.partial = b""

    def poll(self) -> int:
        """Read what was appended since the last call; returns the number of new lines."""
        try:
            st = os.stat(self.path)
        except OSError:
            self.size = 0
            return 0
        self.size = st.st_size
        if self.ino is not None and (st.st_ino != self.ino or st.st_size < self.offset):
            self._reset()
        first = self.ino is None or self.offset == 0
        self.ino = st.st_ino
        if st.st_size == self.offset:
            return 0
        with open(self.path, "rb") as f:
            start = self.offset
            if first and st.st_size > self.initial_bytes:
                start = st.st_size - self.initial_bytes
            f.seek(start)
            data = f.read(st.st_size - start)
        if first and start > 0:
            nl = data.find(b"\n")
            data = data[nl + 1:] if nl >= 0 else b""
        self.offset = st.st_size
        data = self.partial + data
        *complete, self.partial = data.split(b"\n")
        prev = self.lines[-1][0] if self.lines else None
        for raw in complete:
            text = raw.decode("utf-8", errors="replace").rstrip("\r")
            cat = classify_log_line(text, prev)
            m = _WORKERS_RE.search(text)
            if m:
                self.workers = (int(m.group(1)), int(m.group(2)), text[:19])
            self.lines.append((cat, text))
            prev = cat
        self.total_new += len(complete)
        return len(complete)


# --------------------------------------------------------------------------- campaign aggregates
@dataclass
class PrioRow:
    priority: int
    targets: int = 0
    covered: int = 0
    starts: int = 0
    budget: int = 0
    inflight: int = 0
    cpu: float = 0.0
    reached: int = 0
    cand: int = 0
    marginal: int = 0
    idle_only: bool = False
    disabled: int = 0
    remaining_sec: float = 0.0

    @property
    def frac(self) -> float:
        return self.starts / self.budget if self.budget else 0.0


def _row_get(t, k, default=None):
    try:
        return t[k]
    except (KeyError, IndexError):
        return default


def aggregate_priorities(targets, inflight: dict[tuple[str, int], int] | None = None) -> list[PrioRow]:
    """Per-priority progress rows (same definitions as the campaign report) plus a total row (priority 0)."""
    inflight = inflight or {}
    rows: dict[int, PrioRow] = {}
    for t in targets:
        p = int(t["priority"])
        r = rows.setdefault(p, PrioRow(p))
        r.targets += 1
        sd = int(t["starts_done"] or 0)
        r.covered += sd > 0
        r.starts += sd
        r.budget += int(t["max_starts"] or 0)
        r.inflight += inflight.get((t["tbl"], int(t["n"])), 0)
        r.cpu += float(t["cpu_seconds"] or 0)
        v = t["verdict"]
        r.reached += v in REACHED
        r.cand += v == "RECORD CANDIDATE"
        r.marginal += v == "MARGINAL"
        r.idle_only = r.idle_only or bool(_row_get(t, "idle_only", 0))
        errs = int(_row_get(t, "errors", 0) or 0)
        r.disabled += errs >= MAX_ERRORS
        rem = max(0, remaining_starts(t))
        if rem and errs < MAX_ERRORS:
            sps = float(t["cpu_seconds"]) / sd if sd >= 3 and t["cpu_seconds"] else \
                est_seconds_per_start(int(t["n"]), int(t["hops"] or 20)) * 1.5
            r.remaining_sec += rem * sps
    out = [rows[p] for p in sorted(rows)]
    tot = PrioRow(0)
    for r in out:
        for k in ("targets", "covered", "starts", "budget", "inflight", "cpu", "reached", "cand", "marginal",
                  "disabled", "remaining_sec"):
            setattr(tot, k, getattr(tot, k) + getattr(r, k))
    return out + [tot]


# --------------------------------------------------------------------------- results
@dataclass
class Candidate:
    tbl: str
    n: int
    r: float
    verdict: str
    ref_pk: str | None
    ref_mj: str | None
    rel_gain: float | None
    abs_gain: Decimal | None
    found_at: float | None
    file: str
    path: Path
    spec: str
    starts: int = 0
    weak: bool = False
    sealed_in: str | None = None        # list file that contains the best file
    sealed_stale: bool = False          # best file rewritten after the list was made
    verdict_source: str = "campaign"    # "campaign": classified against Packomania/M&J; "search": a reference file

    @property
    def sealed(self) -> bool:
        return self.sealed_in is not None


def _norm_entry(line: str, outdir: Path) -> str | None:
    s = line.strip()
    if not s or s.startswith("#"):
        return None
    s = s.split()[0] if "\t" in s else s
    p = Path(s)
    if p.is_absolute():
        try:
            return str(p.relative_to(outdir))
        except ValueError:
            return str(p)
    return s[2:] if s.startswith("./") else s


def default_sealed_globs(outdir: Path) -> list[str]:
    """``<dir>/sealed``, ``<dir>/../sealed``, ``<dir>/../../sealed`` (the packing-research layout)."""
    outdir = Path(outdir).resolve()
    out = []
    for d in (outdir, outdir.parent, outdir.parent.parent):
        g = str(d / "sealed" / "files-*.txt")
        if g not in out:
            out.append(g)
    return out


def load_sealed(globs: list[str], outdir: Path) -> dict[str, tuple[str, float]]:
    """``{relative best file path: (list file, list mtime)}`` from every file matching ``globs``."""
    out: dict[str, tuple[str, float]] = {}
    files = sorted({f for g in globs for f in glob.glob(os.path.expanduser(g))})
    for f in files:
        try:
            mt = os.stat(f).st_mtime
            with open(f, errors="replace") as fh:
                for line in fh:
                    e = _norm_entry(line, Path(outdir))
                    if e and e not in out:
                        out[e] = (f, mt)
        except OSError:
            continue
    return out


def _sealed_lookup(sealed: dict[str, tuple[str, float]], rel: str) -> tuple[str, float] | None:
    if rel in sealed:
        return sealed[rel]
    for k, v in sealed.items():
        if k.endswith("/" + rel):
            return v
    return None


def build_candidates(targets, outdir: Path, sealed: dict[str, tuple[str, float]] | None = None,
                     weak_threshold: float = DEFAULT_WEAK, include_marginal: bool = True) -> list[Candidate]:
    """RECORD CANDIDATE (and MARGINAL) targets with gains, weak and sealed flags."""
    sealed = sealed or {}
    out = []
    for t in targets:
        v = t["verdict"]
        if v not in CAND_VERDICTS or (v == "MARGINAL" and not include_marginal) or t["best_r"] is None:
            continue
        ref = Reference(t["ref_pk"], t["ref_mj"])
        r = float(t["best_r"])
        best = ref.best
        R = Decimal(repr(r))
        absg = (R - best) if best is not None else None
        rel = float(absg / best) if best else None
        rel_file = str(t["best_file"] or f"best/{t['tbl']}/{t['tbl']}_n{t['n']}.json")
        s = _sealed_lookup(sealed, rel_file)
        found = float(t["best_at"]) if t["best_at"] is not None else None
        out.append(Candidate(
            tbl=t["tbl"], n=int(t["n"]), r=r, verdict=v, ref_pk=t["ref_pk"], ref_mj=t["ref_mj"], rel_gain=rel,
            abs_gain=absg, found_at=found, file=rel_file, path=Path(outdir) / rel_file,
            spec=spec_name(t["spec"]), starts=int(t["starts_done"] or 0),
            weak=absg is not None and absg <= Decimal(repr(float(weak_threshold))),
            sealed_in=s[0] if s else None,
            sealed_stale=bool(s and found and found > s[1] + 1)))
    return out


SORT_KEYS = ("gain", "time", "table")


def sort_candidates(cands: list[Candidate], key: str) -> list[Candidate]:
    if key == "time":
        return sorted(cands, key=lambda c: -(c.found_at or 0))
    if key == "table":
        return sorted(cands, key=lambda c: (c.tbl, c.n))
    return sorted(cands, key=lambda c: -(c.rel_gain if c.rel_gain is not None else -1))


def verify_candidate(path: str | Path, eps: str = "1e-12") -> dict:
    """Float and exact verification of a solution file (read-only).

    A best file of ``circlepack search`` (raw centres) is first written as a solution file in a
    temporary directory outside the run directory, with the radius recomputed from the centres.
    """
    import tempfile

    from .verify import verify, verify_exact

    t0 = time.perf_counter()
    try:
        with tempfile.TemporaryDirectory(prefix="circlepack-verify-") as tmp:
            with open(path) as fh:
                d = json.load(fh)
            if isinstance(d, dict) and "container" not in d and "key" in d:
                from .driver import best_packing
                from .solution import save_solution

                pk = best_packing(d)
                if pk is None:
                    raise ValueError("an edge defect is not a packing: assemble it with scripts/free_edges.py")
                path = save_solution(Path(tmp) / pk[0], pk[1], pk[2], pk[3])
            ok_f, rep_f = verify(path)
            ok_x, rep_x = verify_exact(path, eps=eps)
    except (OSError, ValueError, KeyError, TypeError) as e:
        return {"ok": False, "error": f"{type(e).__name__}: {e}", "seconds": time.perf_counter() - t0}
    return {"ok": ok_f and ok_x, "float_ok": ok_f, "exact_ok": ok_x, "r": rep_f["r"], "n": rep_f["n"],
            "min_pair_slack": rep_f["min_pair_slack"], "worst_pair": rep_f["worst_pair"],
            "min_container_slack": rep_f["min_container_slack"], "eps": eps,
            "primitives": rep_x["primitives"], "n_failures": rep_x["n_failures"],
            "failures": rep_x["failures"][:5], "seconds": time.perf_counter() - t0}


def request_stop(outdir: str | Path, now: float | None = None) -> Path:
    """The one write of the monitor: create ``<dir>/STOP`` (the driver then stops gracefully)."""
    p = Path(outdir) / "STOP"
    fd = os.open(p, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
    try:
        os.write(fd, f"requested by circlepack campaign monitor at "
                     f"{time.strftime('%Y-%m-%d %H:%M:%S', time.localtime(now))}\n".encode())
    finally:
        os.close(fd)
    return p


# --------------------------------------------------------------------------- the monitor
_TARGET_COLS = ("tbl, n, priority, max_starts, hops, idle_only, spec, ref_pk, ref_mj, starts_done, units_done, "
                "cpu_seconds, hits, errors, best_r, best_file, best_at, verified, verdict")


@dataclass
class RunnerInfo:
    state: str = "STOPPED"
    detail: str = ""
    pid: int | None = None
    heartbeat_age: float | None = None
    run_age: float | None = None          # since the driver (re)started
    campaign_age: float | None = None     # since the first unit
    first_unit: float | None = None
    target_workers: int | None = None
    inflight_units: int = 0
    inflight_starts: int = 0
    log_workers: tuple[int, int, str] | None = None
    load: tuple[float, float, float] | None = None
    ncpu: int = 0
    mem_gib: float | None = None
    temp: float | None = None
    temp_src: str = "n/a"
    temp_hist: list[float] = field(default_factory=list)
    inhibit: tuple[bool | None, str] = (None, "")
    disk: tuple[int, int] | None = None
    stop_file: bool = False
    name: str = "?"


class CampaignMonitor:
    """Polls a campaign directory read-only; :meth:`refresh` updates the cached figures.

    ``kind`` is ``"campaign"`` here and ``"search"`` in :class:`SearchMonitor`; the panels use it for
    the few labels that differ.

    Cheap figures (meta, in-flight units, /proc, log tail) are read every call;
    the targets table is re-read only when SQLite's ``data_version`` changed;
    the 24 h throughput histogram every ``heavy_interval`` seconds.
    """

    kind = "campaign"
    source_label = "Database"

    def __init__(self, outdir: str | Path, sealed_globs: list[str] | None = None,
                 weak_threshold: float = DEFAULT_WEAK, heavy_interval: float = 30.0, root: str | Path = "/",
                 check_inhibit: bool = True, temp_history: int = 60):
        self.outdir = Path(outdir).resolve()
        self.db_path = self.outdir / "state.sqlite"
        self.sealed_globs = list(sealed_globs) if sealed_globs else default_sealed_globs(self.outdir)
        self.weak_threshold = float(weak_threshold)
        self.heavy_interval = heavy_interval
        self.root = Path(root)
        self.log = LogTail(self.outdir / "campaign.log")
        self.inhibit = InhibitChecker(enabled=check_inhibit)
        self.db: sqlite3.Connection | None = None
        self.db_error: str | None = None
        self.meta: dict = {}
        self.targets: list[sqlite3.Row] = []
        self.inflight: dict[tuple[str, int], int] = {}
        self.inflight_rows: list[dict] = []           # running units, oldest submission first
        self.inflight_units = 0
        self.first_unit: float | None = None
        self.data_version: int | None = None
        self.last_hour = (0, 0.0)                     # starts, cpu seconds
        self.hourly: list[int] = [0] * 24             # starts finished per hour, oldest first
        self.hourly_cpu: list[float] = [0.0] * 24
        self._next_heavy = 0.0
        self.sealed: dict[str, tuple[str, float]] = {}
        self._sealed_sig: tuple = ()
        self.temp_hist: deque[float] = deque(maxlen=temp_history)
        self.runner = RunnerInfo()
        self.prio_rows: list[PrioRow] = []
        self._cands_all: list[Candidate] = []
        self.updated_at = 0.0
        self.targets_loaded_at = 0.0
        self.version = 0                              # bumps when anything visible may have changed
        self.queries = 0

    # ------------------------------------------------------------------ sqlite
    def _connect(self) -> sqlite3.Connection:
        uri = self.db_path.as_uri() + "?mode=ro"
        db = sqlite3.connect(uri, uri=True, timeout=0.25, check_same_thread=False)
        db.row_factory = sqlite3.Row
        return db

    def close(self) -> None:
        if self.db is not None:
            self.db.close()
            self.db = None

    def _q(self, sql: str, args=()) -> list:
        assert self.db is not None
        self.queries += 1
        return self.db.execute(sql, args).fetchall()

    def _read_db(self, now: float, force: bool) -> None:
        if not self.db_path.is_file():
            self.db_error = f"no state.sqlite in {self.outdir}"
            return
        try:
            if self.db is None:
                self.db = self._connect()
            self.meta = {r[0]: _json(r[1]) for r in self._q("SELECT key, value FROM meta")}
            row = self._q("SELECT COUNT(*), COALESCE(SUM(starts), 0) FROM units WHERE status = 'running'")[0]
            self.inflight_units, inflight_starts = int(row[0]), int(row[1])
            if self.first_unit is None:
                r = self._q("SELECT submitted_at FROM units ORDER BY id LIMIT 1")
                self.first_unit = float(r[0][0]) if r and r[0][0] is not None else None
            dv = int(self._q("PRAGMA data_version")[0][0])
            if force or dv != self.data_version or not self.targets:
                self.targets = self._q(f"SELECT {_TARGET_COLS} FROM targets WHERE active = 1 "
                                       "ORDER BY priority, tbl, n")
                self.inflight = {}
                self.inflight_rows = []
                for u in self._q("SELECT id, tbl, n, starts, hops, submitted_at FROM units "
                                 "WHERE status = 'running' ORDER BY submitted_at, id"):
                    k = (u[1], int(u[2]))
                    self.inflight[k] = self.inflight.get(k, 0) + int(u[3] or 0)
                    self.inflight_rows.append({"id": int(u[0]), "tbl": u[1], "n": int(u[2]),
                                               "starts": int(u[3] or 0), "hops": u[4], "submitted_at": u[5]})
                self.data_version = dv
                self.targets_loaded_at = now
                self._derive()
            if force or now >= self._next_heavy:
                self._heavy(now)
                self._next_heavy = now + self.heavy_interval
            self.runner.inflight_starts = inflight_starts
            self.db_error = None
        except sqlite3.OperationalError as e:       # 'database is locked' etc.: keep old data, retry next tick
            self.db_error = f"{e} (retrying)"
            if "locked" not in str(e) and "busy" not in str(e):
                self.close()

    def _heavy(self, now: float) -> None:
        rows = self._q("SELECT finished_at, starts_done, cpu_seconds FROM units WHERE finished_at > ? "
                       "AND status IN ('done', 'partial')", (now - 86400,))
        hourly = [0] * 24
        hcpu = [0.0] * 24
        ls = lc = 0.0
        for fin, sd, cpu in rows:
            age = now - float(fin)
            i = 23 - min(23, int(age // 3600))
            hourly[i] += int(sd or 0)
            hcpu[i] += float(cpu or 0)
            if age <= 3600:
                ls += int(sd or 0)
                lc += float(cpu or 0)
        self.hourly, self.hourly_cpu, self.last_hour = hourly, hcpu, (int(ls), lc)
        self._load_sealed()

    def _load_sealed(self) -> None:
        files = sorted({f for g in self.sealed_globs for f in glob.glob(os.path.expanduser(g))})
        sig = tuple((f, _mtime(f)) for f in files)
        if sig != self._sealed_sig:
            self.sealed = load_sealed(self.sealed_globs, self.outdir)
            self._sealed_sig = sig
            self._derive()

    def _derive(self) -> None:
        self.prio_rows = aggregate_priorities(self.targets, self.inflight)
        self._cands_all = build_candidates(self.targets, self.outdir, self.sealed, self.weak_threshold, True)
        self.version += 1

    # ------------------------------------------------------------------ public
    def candidates(self, include_marginal: bool = False, sort: str = "gain") -> list[Candidate]:
        c = [x for x in self._cands_all if include_marginal or x.verdict == "RECORD CANDIDATE"]
        return sort_candidates(c, sort)

    def candidate_counts(self, include_marginal: bool = False) -> dict:
        c = self.candidates(include_marginal)
        solid = [x for x in c if not x.weak]
        return {"total": len(c), "solid": len(solid), "weak": len(c) - len(solid),
                "sealed": sum(x.sealed for x in c), "unsealed_solid": sum(not x.sealed for x in solid),
                "marginal": sum(x.verdict == "MARGINAL" for x in self._cands_all)}

    def target_row(self, tbl: str, n: int):
        """The ``targets`` row of ``(tbl, n)`` (``None`` if unknown or inactive)."""
        for t in self.targets:
            if t["tbl"] == tbl and int(t["n"]) == int(n):
                return t
        return None

    def inflight_targets(self) -> list[dict]:
        """Targets with units in flight, grouped: ``{tbl, n, units, starts, since}`` (oldest first)."""
        out: dict[tuple[str, int], dict] = {}
        for u in self.inflight_rows:
            k = (u["tbl"], u["n"])
            g = out.setdefault(k, {"tbl": k[0], "n": k[1], "units": 0, "starts": 0, "since": u["submitted_at"]})
            g["units"] += 1
            g["starts"] += u["starts"]
        return list(out.values())

    def latest_bests(self, k: int = 8) -> list[dict]:
        """The ``k`` most recent NEW BEST targets (with a best file): ``{tbl, n, best_at}``."""
        rows = [t for t in self.targets if t["best_at"] is not None and t["best_r"] is not None]
        rows.sort(key=lambda t: -float(t["best_at"]))
        return [{"tbl": t["tbl"], "n": int(t["n"]), "best_at": float(t["best_at"])} for t in rows[:k]]

    def throughput(self) -> dict:
        starts, cpu = self.last_hour
        T = self.prio_rows[-1] if self.prio_rows else PrioRow(0)
        busy = cpu / 3600.0
        tw = self.runner.target_workers or 0
        pace = busy if busy > 0.5 else float(tw or 0)
        eta = T.remaining_sec / pace if pace > 0 else None
        return {"starts_h": starts, "cpu_h": cpu / 3600.0, "busy": busy, "remaining_sec": T.remaining_sec,
                "eta_sec": eta, "pace": pace}

    def refresh(self, now: float | None = None, force: bool = False) -> None:
        now = time.time() if now is None else now
        self._read_db(now, force)
        self.log.poll()
        self._read_runner(now)
        self.updated_at = now

    def _read_runner(self, now: float) -> None:
        m = self.meta
        R = self.runner
        pid = m.get("pid")
        if pid in (None, "") and self.meta == {}:
            pid = _read_pid_file(self.outdir / "campaign.pid")
        hb = m.get("heartbeat")
        R.name = str(m.get("name", "?"))
        R.pid = int(pid) if isinstance(pid, (int, float, str)) and str(pid).isdigit() else None
        R.heartbeat_age = (now - float(hb)) if hb else None
        alive = pid_alive(R.pid, self.root / "proc") if R.pid else False
        R.stop_file = (self.outdir / "STOP").exists()
        stopping = R.stop_file or (self.outdir / ".stopping").exists()
        R.state, R.detail = classify_driver(R.pid, alive, R.heartbeat_age, stopping)
        st = m.get("started_at")
        R.run_age = (now - float(st)) if st else None
        R.first_unit = self.first_unit
        R.campaign_age = (now - self.first_unit) if self.first_unit else None
        tw = m.get("target_workers")
        R.target_workers = int(tw) if tw is not None else None
        R.inflight_units = self.inflight_units
        R.log_workers = self.log.workers
        R.load = read_loadavg(self.root)
        R.ncpu = os.cpu_count() or 0
        R.mem_gib = read_mem_available_gib(self.root)
        t, src = read_cpu_temp(self.root)
        R.temp, R.temp_src = t, src
        if t is not None:
            self.temp_hist.append(t)
        R.temp_hist = list(self.temp_hist)
        pids = {R.pid} if R.pid else set()
        if R.pid and alive:
            pp = _ppid(R.pid, self.root / "proc")
            if pp:
                pids.add(pp)
        self.inhibit.poll(pids, now)
        R.inhibit = self.inhibit.result
        R.disk = disk_usage(self.outdir)


def _json(v):
    try:
        return json.loads(v)
    except (TypeError, ValueError):
        return v


def _mtime(f: str) -> float:
    try:
        return os.stat(f).st_mtime
    except OSError:
        return 0.0


def _read_pid_file(p: Path) -> int | None:
    try:
        return int(p.read_text().strip())
    except (OSError, ValueError):
        return None


def _ppid(pid: int, proc: Path) -> int | None:
    try:
        stat = (proc / str(pid) / "stat").read_text()
        return int(stat.rsplit(")", 1)[1].split()[1])
    except (OSError, ValueError, IndexError):
        return None


# --------------------------------------------------------------------------- search runs (circlepack search)
SEARCH_LOGS = ("search.log", "driver.log", "campaign.log")


def run_format(outdir: str | Path) -> str | None:
    """``"campaign"`` (``state.sqlite``), ``"search"`` (``results.jsonl`` / ``state.json`` / ``best`` + ``elite``)
    or ``None`` if the directory is neither."""
    d = Path(outdir)
    if (d / "state.sqlite").is_file():
        return "campaign"
    if (d / "results.jsonl").is_file() or (d / "state.json").is_file() or ((d / "best").is_dir() and
                                                                           (d / "elite").is_dir()):
        return "search"
    return None


def open_monitor(outdir: str | Path, **kw) -> "CampaignMonitor":
    """The monitor for the format of ``outdir`` (``ValueError`` if it is not a run directory)."""
    fmt = run_format(outdir)
    if fmt is None:
        raise ValueError(f"no state.sqlite (campaign) and no results.jsonl / state.json (search) in {outdir}")
    return (CampaignMonitor if fmt == "campaign" else SearchMonitor)(outdir, **kw)


def _search_verdict(rel: float | None) -> str:
    if rel is None:
        return "NO REFERENCE"
    return "RECORD CANDIDATE" if rel > 1e-9 else "MATCH" if rel >= -1e-9 else "BELOW"


class SearchMonitor(CampaignMonitor):
    """The same figures for a run directory of ``circlepack search`` (local, free or edge).

    Targets are the keys seen in ``results.jsonl`` and ``best/``, plus those of the reference file when
    it can be read (the path recorded in ``state.json``, else ``ref.json`` in the run directory): with it
    the targets not visited yet are counted, and a target whose only solutions were put in ``elite/`` by
    hand is compared too. A target is ``(tbl, n)`` = ``(table, n)``, ``("crc_var", n)`` or
    ``(profile, k)``. There are no priorities and no budget:
    the Campaign window shows coverage and counts instead (:attr:`summary`). "Candidates" are the
    targets whose best value is above its reference by more than 1e-9 (relative), the driver's own
    rule; nothing here has been verified until the Verify button is pressed.
    """

    kind = "search"
    source_label = "Results"

    def __init__(self, outdir: str | Path, **kw):
        super().__init__(outdir, **kw)
        self.db_path = self.outdir / "results.jsonl"
        name = next((n for n in SEARCH_LOGS if (self.outdir / n).is_file()), SEARCH_LOGS[0])
        self.log = LogTail(self.outdir / name)
        self.search_kind = "?"
        self.state: dict = {}
        self.n_targets: int | None = None
        self._res_off = 0
        self._res_part = b""
        self._res_ino = None
        self._stat: dict[str, dict] = {}                 # key -> units, cpu, errors, last
        self._times: deque[tuple[float, float]] = deque()   # (finished at, cpu seconds), last 24 h
        self._best: dict[str, tuple[float, dict]] = {}   # file name -> (mtime, header without the centres)
        self._best_sig: tuple = ()
        self._refs: dict[str, float] = {}
        self._refs_sig: tuple = ()
        self._elite: dict[str, tuple[float, float | None, float | None]] = {}   # name -> (mtime, value, found)
        self.summary: dict = {}

    def close(self) -> None:
        pass

    # ------------------------------------------------------------------ files
    def _read_state(self) -> None:
        try:
            self.state = json.loads((self.outdir / "state.json").read_text())
            if not isinstance(self.state, dict):
                self.state = {}
        except (OSError, ValueError):
            self.state = {}

    def _read_results(self) -> bool:
        """Append what was written to ``results.jsonl`` since the last call; True if anything was new."""
        try:
            st = os.stat(self.db_path)
        except OSError:
            return False
        if self._res_ino is not None and (st.st_ino != self._res_ino or st.st_size < self._res_off):
            self._res_off, self._res_part = 0, b""
            self._stat.clear()
            self._times.clear()
        self._res_ino = st.st_ino
        if st.st_size == self._res_off:
            return False
        with open(self.db_path, "rb") as f:
            f.seek(self._res_off)
            data = self._res_part + f.read(st.st_size - self._res_off)
        self._res_off = st.st_size
        *lines, self._res_part = data.split(b"\n")
        for raw in lines:
            try:
                r = json.loads(raw)
                key, t, cpu = str(r["key"]), float(r.get("t") or 0.0), float(r.get("cpu") or 0.0)
            except (ValueError, KeyError, TypeError):
                continue
            s = self._stat.setdefault(key, {"units": 0, "cpu": 0.0, "errors": 0, "last": 0.0})
            s["units"] += 1
            s["cpu"] += cpu
            s["errors"] += "error" in r
            s["last"] = max(s["last"], t)
            self._times.append((t, cpu))
            if self.first_unit is None or (t and t - float(r.get("wall") or 0.0) < self.first_unit):
                self.first_unit = t - float(r.get("wall") or 0.0)
        return bool(lines)

    def _read_best(self) -> bool:
        """Headers of ``best/*.json`` (centres dropped), re-read only for files whose mtime changed."""
        sig, seen = [], set()
        try:
            entries = [e for e in os.scandir(self.outdir / "best") if e.name.endswith(".json")]
        except OSError:
            entries = []
        changed = False
        for e in entries:
            try:
                mt = e.stat().st_mtime
            except OSError:
                continue
            seen.add(e.name)
            sig.append((e.name, mt))
            if self._best.get(e.name, (None,))[0] == mt:
                continue
            try:
                with open(e.path) as fh:
                    d = json.load(fh)
                head = {"key": str(d["key"]), "value": float(d["value"]), "ref": float(d["ref"]),
                        "found_at": float(d.get("found_at") or mt)}
            except (OSError, ValueError, KeyError, TypeError):
                continue
            self._best[e.name] = (mt, head)
            changed = True
        for name in set(self._best) - seen:
            del self._best[name]
            changed = True
        self._best_sig = tuple(sorted(sig))
        return changed

    def _read_refs(self) -> bool:
        """The reference file of the run, if it is where the driver said (or ``ref.json`` here)."""
        cands = [self.state.get("ref_path"), str(self.outdir / "ref.json")]
        path = next((c for c in cands if c and os.path.isfile(c)), None)
        sig = (path, _mtime(path)) if path else ()
        if sig == self._refs_sig:
            return False
        self._refs_sig = sig
        refs: dict[str, float] = {}
        if path:
            try:
                tabs = self.state.get("tables")
                for k, v in json.loads(Path(path).read_text()).items():
                    if not tabs or str(k).rsplit(":", 1)[0] in tabs:
                        refs[str(k)] = float(v)
            except (OSError, ValueError, TypeError, AttributeError):
                refs = {}
        self._refs = refs
        return True

    def _elite_top(self, key: str) -> tuple[float | None, float | None]:
        """Best value in ``elite/<key>.json`` (for a target without a best file), cached by mtime."""
        from .driver import key_file

        name = key_file(key)
        path = self.outdir / "elite" / name
        mt = _mtime(str(path))
        if not mt:
            return None, None
        if self._elite.get(name, (None,))[0] != mt:
            try:
                d = json.loads(path.read_text())
                self._elite[name] = (mt, float(d["sols"][0][0]) if d.get("sols") else None,
                                     float(d.get("found_at") or 0.0) or None)
            except (OSError, ValueError, KeyError, TypeError, IndexError):
                self._elite[name] = (mt, None, None)
        return self._elite[name][1], self._elite[name][2]

    def _read_db(self, now: float, force: bool) -> None:
        if run_format(self.outdir) != "search":
            self.db_error = f"no search run in {self.outdir}"
            return
        try:
            self._read_state()
            new = self._read_results()
            heavy = force or now >= self._next_heavy
            if new or heavy or not self.targets:
                changed = self._read_best() | self._read_refs()
                if heavy:
                    self._next_heavy = now + self.heavy_interval
                    self._load_sealed()
                if new or changed or force or not self.targets:
                    self._build_targets(now)
            self._throughput(now)
            self._meta(now)
            self.db_error = None
        except OSError as e:
            self.db_error = f"{e} (retrying)"

    # ------------------------------------------------------------------ derived
    def _build_targets(self, now: float) -> None:
        from .driver import split_key

        from .driver import key_file

        by_key = {h["key"]: (name, h) for name, (_, h) in self._best.items()}
        rows = []
        for key in sorted(set(self._stat) | set(by_key) | set(self._refs)):
            try:
                kind, tbl, n = split_key(key)
            except ValueError:
                continue
            name, h = by_key.get(key, (None, None))
            s = self._stat.get(key, {"units": 0, "cpu": 0.0, "errors": 0, "last": 0.0})
            value, ref, found = (h["value"], h["ref"], h["found_at"]) if h else (None, self._refs.get(key), None)
            file = f"best/{name}" if name else None
            if h is None and ref:                         # no best file: solutions preloaded in elite/?
                value, found = self._elite_top(key)
                file = f"elite/{key_file(key)}" if value is not None else None
            rel = (value / ref - 1.0) if value is not None and ref else None
            rows.append({"key": key, "kind": kind, "tbl": tbl, "n": n, "priority": 1, "max_starts": 0, "hops": None,
                         "idle_only": 0, "spec": None, "ref_pk": repr(ref) if ref else None, "ref_mj": None,
                         "starts_done": s["units"], "units_done": s["units"], "cpu_seconds": s["cpu"], "hits": 0,
                         "errors": s["errors"], "best_r": value, "best_file": file, "best_at": found,
                         "verified": None, "verdict": _search_verdict(rel) if value is not None else "NO SOLUTION",
                         "rel": rel})
        self.targets = rows
        if rows:
            self.search_kind = rows[0]["kind"]
        self.targets_loaded_at = now
        self._derive()

    def _derive(self) -> None:
        self.prio_rows = []
        cands = []
        for t in self.targets:
            if t["verdict"] != "RECORD CANDIDATE":
                continue
            R, ref = Decimal(repr(float(t["best_r"]))), Decimal(t["ref_pk"])
            absg = R - ref
            s = _sealed_lookup(self.sealed, t["best_file"])
            cands.append(Candidate(
                tbl=t["tbl"], n=int(t["n"]), r=float(t["best_r"]), verdict=t["verdict"], ref_pk=t["ref_pk"],
                ref_mj=None, rel_gain=t["rel"], abs_gain=absg, found_at=t["best_at"], file=t["best_file"],
                path=self.outdir / t["best_file"], spec={"local": f"table {t['tbl']}", "free": "free-aspect rectangle",
                                                         "edge": "end of a hexagonal strip"}[t["kind"]],
                starts=int(t["starts_done"]), weak=absg <= Decimal(repr(float(self.weak_threshold))),
                sealed_in=s[0] if s else None, sealed_stale=bool(s and t["best_at"] and t["best_at"] > s[1] + 1),
                verdict_source="search"))
        self._cands_all = cands
        v = [t["verdict"] for t in self.targets]
        total = max(int(self.state.get("targets") or 0), len(self.targets))
        self.summary = {"kind": self.state.get("kind") or self.search_kind, "targets": total,
                        "visited": sum(t["starts_done"] > 0 for t in self.targets),
                        "units": sum(t["starts_done"] for t in self.targets),
                        "cpu": sum(t["cpu_seconds"] for t in self.targets),
                        "above": v.count("RECORD CANDIDATE"), "equal": v.count("MATCH"), "below": v.count("BELOW"),
                        "unsolved": total - v.count("RECORD CANDIDATE") - v.count("MATCH") - v.count("BELOW"),
                        "errors": sum(t["errors"] for t in self.targets)}
        self.version += 1

    def _throughput(self, now: float) -> None:
        while self._times and self._times[0][0] < now - 86400:
            self._times.popleft()
        hourly, hcpu, ls, lc = [0] * 24, [0.0] * 24, 0, 0.0
        for t, cpu in self._times:
            age = now - t
            if age < 0:
                continue
            i = 23 - min(23, int(age // 3600))
            hourly[i] += 1
            hcpu[i] += cpu
            if age <= 3600:
                ls += 1
                lc += cpu
        self.hourly, self.hourly_cpu, self.last_hour = hourly, hcpu, (ls, lc)

    def _meta(self, now: float) -> None:
        """Driver figures in the form :meth:`_read_runner` expects (``state.json``, else the older files)."""
        st = self.state
        keys = [str(k) for k in st.get("inflight") or []]
        from .driver import split_key

        self.inflight, self.inflight_rows = {}, []
        for i, key in enumerate(keys):
            try:
                _, tbl, n = split_key(key)
            except ValueError:
                continue
            self.inflight[(tbl, n)] = self.inflight.get((tbl, n), 0) + 1
            self.inflight_rows.append({"id": i, "tbl": tbl, "n": n, "starts": 1, "hops": None,
                                       "submitted_at": st.get("heartbeat")})
        self.inflight_units = len(self.inflight_rows)
        self.runner.inflight_starts = self.inflight_units
        if st:
            self.meta = {"pid": st.get("pid"), "heartbeat": st.get("heartbeat"), "started_at": st.get("started_at"),
                         "target_workers": st.get("target_workers"), "name": f"{st.get('kind', '?')} search"}
            return
        # a run of an older driver: no state.json. pid file, heartbeat = last time a result or the report was written
        pid = _read_pid_file(self.outdir / "pid")
        if pid and not pid_alive(pid, self.root / "proc") and self.log.lines and \
                self.log.lines[-1][1].rstrip().endswith("stopped cleanly"):
            pid = None
        hb = max(_mtime(str(self.db_path)), _mtime(str(self.outdir / "REPORT.md"))) or None
        self.meta = {"pid": pid, "heartbeat": hb, "started_at": None, "target_workers": None,
                     "name": f"{self.search_kind} search"}

    def refresh(self, now: float | None = None, force: bool = False) -> None:
        now = time.time() if now is None else now
        self.log.poll()                                   # before _meta: an old run's clean stop is read from the log
        self._read_db(now, force)
        self._read_runner(now)
        self.updated_at = now

    def target_row(self, tbl: str, n: int):
        for t in self.targets:
            if t["tbl"] == tbl and int(t["n"]) == int(n):
                return t
        return None

    def throughput(self) -> dict:
        units, cpu = self.last_hour
        return {"starts_h": units, "cpu_h": cpu / 3600.0, "busy": cpu / 3600.0, "remaining_sec": 0.0,
                "eta_sec": None, "pace": cpu / 3600.0}

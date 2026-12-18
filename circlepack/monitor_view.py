"""Panel contents, layout and the plain-text snapshot of ``circlepack campaign monitor``.

A panel is a list of *lines*; a line is a list of ``(text, style)`` segments
with style names such as ``label``, ``value``, ``good``, ``warn``, ``bad``,
``dim``. The curses UI (:mod:`circlepack.monitor_tui`) maps styles to colour
pairs; :func:`plain_snapshot` drops them. Nothing here touches curses.
"""
from __future__ import annotations

import time
from dataclasses import dataclass
from decimal import Decimal

from .monitor import CampaignMonitor, Candidate, PrioRow, fmt_age, fmt_hours

Seg = tuple[str, str]
Line = list[Seg]

UNICODE = dict(h="─", v="│", tl="┌", tr="┐", bl="└", br="┘", H="═", V="║", TL="╔", TR="╗", BL="╚", BR="╝",
               close="■", zoom="↑", full="▓", half="▒", empty="░", menu="≡", spark="▁▂▃▄▅▆▇█", up="▲",
               down="▼", thumb="■", track="▒", deg="°", dot="●", btn_shadow="▄", btn_shadow_top="▀",
               desk="░", arrow="→", ell="…", lt="├", rt="┤", sep="·")
ASCII = dict(h="-", v="|", tl="+", tr="+", bl="+", br="+", H="=", V="|", TL="+", TR="+", BL="+", BR="+",
             close="*", zoom="^", full="#", half="=", empty=".", menu="=", spark=" .:-=+*#", up="^",
             down="v", thumb="#", track=":", deg="", dot="*", btn_shadow=" ", btn_shadow_top=" ",
             desk=" ", arrow="->", ell="~", lt="+", rt="+", sep="-")

LOG_STYLE = {"error": "bad", "candidate": "good", "marginal": "warn", "workers": "label", "match": "head",
             "below": "dim", "header": "value", "info": "label", "normal": "text"}

TEMP_WARN, TEMP_BAD = 80.0, 90.0
DISK_WARN = 0.10


def glyphs(ascii_only: bool) -> dict:
    return ASCII if ascii_only else UNICODE


def text_of(line: Line) -> str:
    return "".join(t for t, _ in line)


def sparkline(values, width: int, g: dict, vmin: float | None = None, vmax: float | None = None) -> str:
    """Last ``width`` values as block characters scaled between ``vmin`` and ``vmax``."""
    vals = list(values)[-width:] if width > 0 else []
    if not vals:
        return ""
    chars = g["spark"]
    lo = min(vals) if vmin is None else vmin
    hi = max(vals) if vmax is None else vmax
    if hi <= lo:
        return chars[0 if hi <= 0 else len(chars) // 2] * len(vals)
    k = len(chars) - 1
    return "".join(chars[max(0, min(k, int(round((v - lo) / (hi - lo) * k))))] for v in vals)


def bar(width: int, done: float, fly: float, g: dict) -> list[Seg]:
    """Turbo-style progress bar: ``▓`` done, ``▒`` in flight, ``░`` remaining (fractions of the budget)."""
    width = max(1, width)
    d = max(0, min(width, int(round(done * width))))
    if done > 0 and d == 0:
        d = 1
    f = max(0, min(width - d, int(round(fly * width))))
    if fly > 0 and f == 0 and d < width:
        f = 1
    return [(g["full"] * d, "bar_done"), (g["half"] * f, "bar_fly"), (g["empty"] * (width - d - f), "bar_todo")]


def _gib(b: float | None) -> str:
    return "-" if b is None else f"{b / 2**30:.1f} GiB"


# --------------------------------------------------------------------------- runner
def runner_lines(mon: CampaignMonitor, width: int, g: dict) -> list[Line]:
    R = mon.runner
    st = {"RUNNING": "good", "STOPPING": "warn", "STALE": "bad", "STOPPED": "warn"}.get(R.state, "text")
    L: list[Line] = []
    L.append([("Driver     ", "label"), (f"{g['dot']} {R.state}", st),
              (f"  pid {R.pid}" if R.pid else "  pid -", "value")])
    if R.detail:
        L.append([("           ", "label"), (R.detail, st)])
    if R.stop_file:
        L.append([("           ", "label"), ("STOP file present", "warn")])
    L.append([("Campaign   ", "label"), (R.name, "value")]
             + ([(f", {fmt_age(R.campaign_age)} old", "text")] if R.campaign_age is not None else []))
    hb_style = "good" if R.heartbeat_age is not None and R.heartbeat_age < 150 else "warn"
    L.append([("Heartbeat  ", "label"), (fmt_age(R.heartbeat_age) + " ago" if R.heartbeat_age is not None
                                           else "never", hb_style)])
    L.append([("Driver up  ", "label"), (fmt_age(R.run_age), "value")])
    tw = "-" if R.target_workers is None else str(R.target_workers)
    L.append([("Workers    ", "label"), ("target ", "text"), (tw, "value"), ("  running ", "text"),
              (f"{R.inflight_units}", "value"),
              (f" ({R.inflight_starts} starts)" if mon.kind == "campaign" else " units", "text")])
    if R.log_workers:
        a, b, ts = R.log_workers
        L.append([("           ", "label"), (f"last change {a} {g['arrow']} {b} at {ts[11:16]}", "dim")])
    if R.load:
        l1 = R.load[0]
        ls = "bad" if R.ncpu and l1 > 1.5 * R.ncpu else "warn" if R.ncpu and l1 > R.ncpu else "value"
        L.append([("Load avg   ", "label"), (f"{R.load[0]:.2f} {R.load[1]:.2f} {R.load[2]:.2f}", ls),
                  (f"  ({R.ncpu} CPUs)" if width >= 40 else f" /{R.ncpu}", "text")])
    else:
        L.append([("Load avg   ", "label"), ("n/a", "dim")])
    if R.mem_gib is not None:
        ms = "bad" if R.mem_gib < 2 else "warn" if R.mem_gib < 4 else "value"
        L.append([("MemAvail   ", "label"), (f"{R.mem_gib:.1f} GiB", ms)])
    if R.temp is None:
        L.append([("CPU temp   ", "label"), ("n/a", "dim")])
    else:
        ts = "bad" if R.temp > TEMP_BAD else "warn" if R.temp > TEMP_WARN else "good"
        line = [("CPU temp   ", "label"), (f"{R.temp:.1f}{g['deg']}C", ts), (f" {R.temp_src}", "dim")]
        room = width - len(text_of(line)) - 12
        if room >= 4 and len(R.temp_hist) > 1:
            hist = R.temp_hist
            line += [(" ", "text"), (sparkline(hist, min(room, 30), g, min(hist) - 1, max(max(hist), 60)), ts),
                     (f" max {max(hist):.0f}", "dim")]
        L.append(line)
    ok, msg = R.inhibit
    L.append([("Inhibit    ", "label"), (msg or "-", "good" if ok else "dim" if ok is None else "warn")])
    if R.disk:
        free, tot = R.disk
        frac = free / tot if tot else 0
        L.append([("Disk free  ", "label"), (f"{_gib(free)} ({100 * frac:.1f}%)", "bad" if frac < DISK_WARN
                                              else "value")]
                 + ([(f" of {_gib(tot)}", "text")] if width >= 46 else [])
                 + ([("  LOW", "bad")] if frac < DISK_WARN else []))
    L.append([("State dir  ", "label"), (_shorten(str(mon.outdir), width - 12, g), "text")])
    src = f"{mon.source_label:<11}"
    if mon.db_error:
        L.append([(src, "label"), (mon.db_error, "bad")])
    else:
        L.append([(src, "label"), ("read-only, updated " + time.strftime(
            "%H:%M:%S", time.localtime(mon.targets_loaded_at or time.time())), "dim")])
    return L


def _shorten(s: str, w: int, g: dict) -> str:
    w = max(8, w)
    return s if len(s) <= w else g["ell"] + s[-(w - 1):]


# --------------------------------------------------------------------------- campaign
def _prio_line(r: PrioRow, width: int, g: dict, total: bool = False) -> Line:
    label = "Tot" if total else f"P{r.priority}"
    pct = 100 * r.frac
    tail_w = f" {r.starts:>6}/{r.budget:<6} {pct:5.1f}% {fmt_hours(r.cpu):>6} {r.covered:>4}/{r.targets:<4}" \
             f" {r.reached:>4} {r.cand:>3}/{r.marginal:<3}"
    tail_n = f" {r.starts:>6}/{r.budget:<6} {pct:5.1f}%"
    tail = tail_w if width - 4 - len(tail_w) >= 8 else tail_n
    bw = max(4, width - 4 - len(tail))
    L: Line = [(f"{label:<3} ", "head" if total else ("dim" if r.idle_only else "label"))]
    L += bar(bw, r.frac, r.inflight / r.budget if r.budget else 0, g)
    L.append((tail, "head" if total else "text"))
    return L


def campaign_header(width: int) -> Line:
    wide = f" {'starts':>6}/{'budget':<6} {'done':>6} {'CPU':>6} {'covered':>9} {'ref':>4} {'C':>3}/{'M':<3}"
    narrow = f" {'starts':>6}/{'budget':<6} {'done':>6}"
    tail = wide if width - 4 - len(wide) >= 8 else narrow
    bw = max(4, width - 4 - len(tail))
    return [("Pri ", "label"), (f"{'progress':<{bw}}", "label"), (tail, "label")]


def search_lines(mon, width: int, g: dict) -> list[Line]:
    """The Campaign window for a ``circlepack search`` run: coverage and counts (no priorities, no budget)."""
    S = mon.summary
    if not S or not S.get("targets"):
        return [[("no results (yet)", "dim")]]
    tot = max(1, S["targets"])
    L: list[Line] = [[("Search     ", "label"), (str(S["kind"]), "value"), (f", {S['targets']} targets", "text")]]
    bw = max(4, width - 11 - 22)
    fly = len(mon.inflight) / tot
    L.append([("Visited    ", "label")] + bar(bw, S["visited"] / tot, fly, g)
             + [(f" {S['visited']:>6}/{S['targets']:<6} {100 * S['visited'] / tot:5.1f}%", "text")])
    L.append([(g["full"], "bar_done"), (" visited ", "dim"), (g["half"], "bar_fly"), (" in flight ", "dim"),
              (g["empty"], "bar_todo"), (" not yet", "dim")])
    L.append([("Units      ", "label"), (f"{S['units']}", "value"), (" done, CPU ", "text"),
              (fmt_hours(S["cpu"]), "value")] + ([(f", {S['errors']} errors", "bad")] if S["errors"] else []))
    L.append([("Reference  ", "label"), ("above ", "text"), (str(S["above"]), "good"), ("  equal ", "text"),
              (str(S["equal"]), "value"), ("  below ", "text"), (str(S["below"]), "value")]
             + ([("  no solution ", "text"), (str(S["unsolved"]), "dim")] if S["unsolved"] else []))
    tp = mon.throughput()
    L.append([("Last hour  ", "label"), (f"{tp['starts_h']}", "value"), (" units, ", "text"),
              (f"{tp['cpu_h']:.1f}", "value"), (" CPU-h/h (busy workers)", "text")])
    sw = max(4, min(24, width - 24))
    hist = mon.hourly[-sw:]
    L.append([("Units/h    ", "label"), (sparkline(hist, sw, g, 0, max(hist) if any(hist) else 1), "spark"),
              (f" max {max(hist) if hist else 0}", "dim")])
    L.append([("           ", "label"), (f"-{len(hist)}h".ljust(max(1, len(hist) - 3)) + "now", "dim")])
    L.append([("           ", "label"), ("runs until stopped: above = value > reference (1 + 1e-9)", "dim")])
    return L


def campaign_lines(mon: CampaignMonitor, width: int, g: dict) -> list[Line]:
    if mon.kind == "search":
        return search_lines(mon, width, g)
    rows = mon.prio_rows
    if not rows:
        return [[("no targets (yet)", "dim")]]
    L: list[Line] = [campaign_header(width)]
    for r in rows[:-1]:
        L.append(_prio_line(r, width, g))
    L.append(_prio_line(rows[-1], width, g, total=True))
    idle = [f"P{r.priority}" for r in rows[:-1] if r.idle_only]
    leg = [(g["full"], "bar_done"), (" done ", "dim"), (g["half"], "bar_fly"), (" in flight ", "dim"),
           (g["empty"], "bar_todo"), (" left", "dim")]
    if idle:
        leg.append((f"   {','.join(idle)} idle-only", "dim"))
    L.append(leg)
    tp = mon.throughput()
    L.append([("Last hour  ", "label"), (f"{tp['starts_h']}", "value"), (" starts, ", "text"),
              (f"{tp['cpu_h']:.1f}", "value"), (" CPU-h/h (busy workers)", "text")])
    sw = max(4, min(24, width - 24))
    hist = mon.hourly[-sw:]
    L.append([("Starts/h   ", "label"), (sparkline(hist, sw, g, 0, max(hist) if any(hist) else 1), "spark"),
              (f" max {max(hist) if hist else 0}", "dim")])
    L.append([("           ", "label"), (f"-{len(hist)}h".ljust(max(1, len(hist) - 3)) + "now", "dim")])
    eta = tp["eta_sec"]
    L.append([("Remaining  ", "label"), (f"~{tp['remaining_sec'] / 3600:,.0f}", "value"),
              (" worker-h of budget", "text")])
    if eta is not None:
        L.append([("ETA        ", "label"), (f"~{fmt_age(eta)}", "value"),
                  (f" at {tp['pace']:.1f} workers (budgets are upper bounds)", "dim")])
    disabled = rows[-1].disabled
    if disabled:
        L.append([("Disabled   ", "label"), (f"{disabled} targets after repeated errors", "bad")])
    return L


# --------------------------------------------------------------------------- results
@dataclass
class Col:
    key: str
    head: str
    width: int
    drop: int            # higher drops first when the window is narrow
    right: bool = False


RESULT_COLS = [Col("tbl", "table", 7, 0), Col("n", "n", 4, 0, True), Col("r", "our r", 17, 0),
               Col("pk", "Packomania", 17, 3), Col("mj", "M&J", 14, 6), Col("rel", "rel.gain", 8, 0, True),
               Col("abs", "abs.gain", 8, 4, True), Col("found", "found", 11, 5), Col("seal", "seal", 7, 1),
               Col("flag", "", 5, 2)]


#: a search run has one reference per target (the value of its reference file) and targets that are not tables
SEARCH_COLS = [Col("tbl", "target", 12, 0), Col("n", "n", 4, 0, True), Col("r", "our value", 17, 0),
               Col("pk", "reference", 17, 3), Col("rel", "rel.gain", 8, 0, True),
               Col("abs", "abs.gain", 8, 4, True), Col("found", "found", 11, 5), Col("seal", "seal", 7, 1),
               Col("flag", "", 5, 2)]


def _cand_cells(c: Candidate) -> dict:
    return {"tbl": c.tbl, "n": str(c.n), "r": f"{c.r:.15f}", "pk": (c.ref_pk or "-")[:17],
            "mj": (c.ref_mj or "-")[:14], "rel": "-" if c.rel_gain is None else f"{c.rel_gain:.1e}",
            "abs": "-" if c.abs_gain is None else f"{float(c.abs_gain):.1e}",
            "found": time.strftime("%m-%d %H:%M", time.localtime(c.found_at)) if c.found_at else "-",
            "seal": ("SEALED*" if c.sealed_stale else "SEALED") if c.sealed else "-",
            "flag": "weak" if c.weak else ("marg" if c.verdict == "MARGINAL" else "")}


def fit_columns(cols: list[Col], width: int) -> list[Col]:
    keep = list(cols)
    while keep and sum(c.width + 1 for c in keep) > width and max(c.drop for c in keep) > 0:
        worst = max(keep, key=lambda c: c.drop)
        keep.remove(worst)
    return keep


def _fmt_row(cols: list[Col], cells: dict) -> str:
    return " ".join(cells[c.key].rjust(c.width) if c.right else cells[c.key].ljust(c.width)[:c.width]
                    for c in cols)


def results_lines(mon: CampaignMonitor, width: int, g: dict, show_marginal: bool = False,
                  sort: str = "gain") -> tuple[list[Line], list[Line], list[Candidate]]:
    """``(header lines, one line per candidate, candidates)``."""
    cands = mon.candidates(show_marginal, sort)
    k = mon.candidate_counts(show_marginal)
    head: list[Line] = [[("Candidates ", "label"), (str(k["total"]), "value"), ("  solid ", "label"),
                         (str(k["solid"]), "good"), ("  weak ", "label"), (str(k["weak"]), "dim"),
                         ("  sealed ", "label"), (str(k["sealed"]), "value"), ("  unsealed-solid ", "label"),
                         (str(k["unsealed_solid"]), "warn" if k["unsealed_solid"] else "good")],
                        [("[m] marginal ", "dim"), (f"{'shown' if show_marginal else 'hidden'} ({k['marginal']})",
                                                   "text"), ("  [s] sort ", "dim"), (sort, "text"),
                         (f"  weak: abs gain <= {mon.weak_threshold:g}", "dim")]]
    cols = fit_columns(RESULT_COLS if mon.kind == "campaign" else SEARCH_COLS, width)
    head.append([(_fmt_row(cols, {c.key: c.head for c in cols}), "label")])
    rows: list[Line] = []
    for c in cands:
        style = "dim" if c.weak else ("warn" if c.verdict == "MARGINAL" else "good" if not c.sealed else "text")
        rows.append([(_fmt_row(cols, _cand_cells(c)), style)])
    if not rows:
        rows.append([("no record candidates yet", "dim")])
    return head, rows, cands


def candidate_details(c: Candidate, eps: str = "1e-12") -> list[Line]:
    ref_best = None
    if c.abs_gain is not None:
        ref_best = Decimal(repr(c.r)) - c.abs_gain
    L: list[Line] = [
        [("Target      ", "label"), (f"{c.tbl} n={c.n}", "value"), (f"   {c.verdict}", "good" if c.verdict ==
                                                                     "RECORD CANDIDATE" else "warn")],
        [("Container   ", "label"), (c.spec, "text")],
        [("File        ", "label"), (c.file, "value")],
        [("  in        ", "label"), (str(c.path)[:-len(c.file)].rstrip("/") or "/", "text")],
        [("our r       ", "label"), (repr(c.r), "value")],
        [("  exact     ", "label"), (f"{Decimal(c.r):.30f}", "text")],
        [("Packomania  " if c.verdict_source == "campaign" else "Reference   ", "label"), (c.ref_pk or "-", "text")],
        [("M&J         ", "label"), (c.ref_mj or "-", "text")],
        [("best ref    ", "label"), ("-" if ref_best is None else str(ref_best), "text")],
        [("abs gain    ", "label"), ("-" if c.abs_gain is None else f"{c.abs_gain:.6e}", "dim" if c.weak else "good"),
         ("   (weak)" if c.weak else "", "dim")],
        [("rel gain    ", "label"), ("-" if c.rel_gain is None else f"{c.rel_gain:.6e}", "value")],
        [("Found       ", "label"), (time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(c.found_at))
                                     if c.found_at else "-", "text"), (f"   after {c.starts} starts", "dim")],
        [("Sealed      ", "label"), (c.sealed_in or "no", "value" if c.sealed else "warn")
         ] + ([("  (best file rewritten after sealing)", "warn")] if c.sealed_stale else []),
        [("Exact check ", "label"), (f"r - {eps}", "dim")],
    ]
    return L


def verify_lines(res: dict | None, running: bool) -> list[Line]:
    if running:
        return [[("Verifying... (exact rational check, may take a few seconds)", "warn")]]
    if res is None:
        return [[("Press V or the Verify button to run the exact verifier (read-only).", "dim")]]
    if res.get("error"):
        return [[("ERROR ", "bad"), (res["error"], "text")]]
    L: list[Line] = [[("Result      ", "label"), ("VALID" if res["ok"] else "INVALID", "good" if res["ok"] else "bad"),
                      (f"   float {'ok' if res['float_ok'] else 'FAIL'}, exact {'ok' if res['exact_ok'] else 'FAIL'}"
                       f" ({res['primitives']}), {res['seconds']:.1f}s", "dim")],
                     [("min pair    ", "label"), (f"{res['min_pair_slack']:.6e}", "value"),
                      (f"  pair {res['worst_pair']}", "dim")],
                     [("min wall    ", "label"), (f"{res['min_container_slack']:.6e}", "value")]]
    if res["n_failures"]:
        L.append([("failures    ", "label"), (f"{res['n_failures']}: {res['failures']}", "bad")])
    return L


# --------------------------------------------------------------------------- log
def _short_ts(text: str) -> str:
    """Drop the year of a leading ``YYYY-MM-DD`` timestamp (more room in narrow windows)."""
    return text[5:] if len(text) > 10 and text[4] == "-" and text[:4].isdigit() and text[7] == "-" else text


def log_lines(mon: CampaignMonitor, n: int | None = None, short: bool = True) -> list[Line]:
    src = list(mon.log.lines)
    if n is not None:
        src = src[-n:]
    if not src:
        hint = [[("(redirect the driver's output to this file in the run directory)", "dim")]]
        return [[(f"{mon.log.path.name} is empty or missing", "dim")]] + (hint if mon.kind == "search" else [])
    return [[(_short_ts(text) if short else text, LOG_STYLE.get(cat, "text"))] for cat, text in src]


# --------------------------------------------------------------------------- layout
@dataclass(frozen=True)
class Rect:
    y: int
    x: int
    h: int
    w: int


WINDOWS = ("runner", "campaign", "results", "log", "sim")
TITLES = {"runner": "Runner", "campaign": "Campaign", "results": "Results", "log": "Log", "sim": "Simulation"}
MIN_COLS, MIN_ROWS = 64, 20


def compute_layout(cols: int, rows: int, zoom: str | None = None) -> dict[str, Rect] | None:
    """Window rectangles (border included) for a ``cols x rows`` screen, or ``None`` if too small.

    Row 0 is the menu bar, the last row the status line; every window keeps one
    row below and two columns to its right free for its shadow.
    """
    if cols < MIN_COLS or rows < MIN_ROWS:
        return None
    top, bottom = 1, rows - 2               # usable rows top..bottom inclusive (bottom = shadow row max)
    if zoom in WINDOWS:
        r = Rect(top, 0, bottom - top, cols - 2)
        return {w: r for w in WINDOWS} | {"_zoom": r}
    avail = bottom - top                     # rows for windows + gaps (last shadow row excluded)
    th = max(8, min(17, (avail - 1) // 2))
    bh = avail - th - 1
    lw = max(36, min(60, int(cols * 0.40)))
    rx = lw + 2
    rw = cols - 2 - rx
    bw = max(40, int((cols - 2) * 0.58)) if cols >= 100 else (cols - 2) // 2 + 6
    by = top + th + 1
    lx = bw + 2
    # bottom right: Simulation above the Log (one row between them for the shadow)
    log_h = max(5, bh // 3)
    sim_h = max(3, bh - 1 - log_h)
    log_h = bh - 1 - sim_h
    out = {"runner": Rect(top, 0, th, lw), "campaign": Rect(top, rx, th, rw),
           "results": Rect(by, 0, bh, bw), "sim": Rect(by, lx, sim_h, cols - 2 - lx),
           "log": Rect(by + sim_h + 1, lx, log_h, cols - 2 - lx)}
    for r in out.values():
        if r.h < 3 or r.w < 12 or r.y + r.h > bottom or r.x + r.w + 2 > cols:
            return None
    return out


# --------------------------------------------------------------------------- plain snapshot
def box(title: str, lines: list[str], width: int, g: dict) -> list[str]:
    inner = width - 2
    t = f" {title} "
    left = (inner - len(t)) // 2
    out = [g["TL"] + g["H"] * left + t + g["H"] * (inner - left - len(t)) + g["TR"]]
    for s in lines:
        s = s if len(s) <= inner else s[:inner - 1] + g["ell"]
        out.append(g["V"] + s.ljust(inner) + g["V"])
    out.append(g["BL"] + g["H"] * inner + g["BR"])
    return out


def plain_snapshot(mon: CampaignMonitor, width: int = 100, ascii_only: bool = False, show_marginal: bool = False,
                   sort: str = "gain", log_n: int = 15, max_results: int | None = None, sim_rows: int = 22) -> str:
    g = glyphs(ascii_only)
    width = max(60, width)
    inner = width - 2
    out = [f"circlepack campaign monitor {g['sep']} {mon.outdir} {g['sep']} "
           f"{time.strftime('%Y-%m-%d %H:%M:%S', time.localtime(mon.updated_at or time.time()))}"]
    out += box("Runner", [text_of(x) for x in runner_lines(mon, inner, g)], width, g)
    out += box("Campaign", [text_of(x) for x in campaign_lines(mon, inner, g)], width, g)
    head, rows, _ = results_lines(mon, inner, g, show_marginal, sort)
    body = [text_of(x) for x in rows]
    if max_results is not None and len(body) > max_results:
        body = body[:max_results] + [f"... {len(body) - max_results} more"]
    out += box("Results", [text_of(x) for x in head] + body, width, g)
    out += box("Log", [text_of(x) for x in log_lines(mon, log_n)], width, g)
    if sim_rows > 0:
        from .monitor_sim import static_picture
        out += box("Simulation", [text_of(x) for x in static_picture(mon, mon.outdir, inner, sim_rows, ascii_only)],
                   width, g)
    return "\n".join(out) + "\n"

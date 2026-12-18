"""Turbo-Vision-style terminal UI of ``circlepack campaign monitor`` (standard library ``curses``).

The screen is first drawn into a :class:`Canvas` (characters + style names),
which makes the drawing code testable without a terminal and lets window
shadows re-tint whatever lies below them; :class:`CursesScreen` then blits
the canvas in runs of equal style. The UI is read-only except for
*Run > Stop campaign*, which creates ``<dir>/STOP`` after a confirmation.
"""
from __future__ import annotations

import locale
import os
import shutil
import sys
import threading
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

from . import __version__
from .monitor import CampaignMonitor, Candidate, open_monitor, request_stop, verify_candidate, SORT_KEYS
from .monitor_sim import SimPlayer, sim_targets
from .monitor_view import (MIN_COLS, MIN_ROWS, TITLES, WINDOWS, Line, Rect, campaign_lines, candidate_details,
                           compute_layout, glyphs, log_lines, plain_snapshot, results_lines, runner_lines,
                           verify_lines)

try:
    import curses
except ImportError:          # pragma: no cover - Windows without windows-curses
    curses = None  # type: ignore[assignment]


def _k(name: str, default: int) -> int:
    return getattr(curses, name, default) if curses else default


KEY_UP, KEY_DOWN, KEY_LEFT, KEY_RIGHT = _k("KEY_UP", 259), _k("KEY_DOWN", 258), _k("KEY_LEFT", 260), _k("KEY_RIGHT", 261)
KEY_PPAGE, KEY_NPAGE, KEY_HOME, KEY_END = _k("KEY_PPAGE", 339), _k("KEY_NPAGE", 338), _k("KEY_HOME", 262), _k("KEY_END", 360)
KEY_ENTER, KEY_BTAB, KEY_RESIZE, KEY_MOUSE = _k("KEY_ENTER", 343), _k("KEY_BTAB", 353), _k("KEY_RESIZE", 410), _k("KEY_MOUSE", 409)
KEY_F0 = _k("KEY_F0", 264)


def F(n: int) -> int:
    return KEY_F0 + n


# --------------------------------------------------------------------------- key decoding
#: escape sequences that curses may leave undecoded (TERM without kf9/kf10, Linux console, ...);
#: keys are the text after ESC
_ESC_SEQ = {"[11~": F(1), "[12~": F(2), "[13~": F(3), "[14~": F(4), "[15~": F(5), "[17~": F(6),
            "[18~": F(7), "[19~": F(8), "[20~": F(9), "[21~": F(10), "[23~": F(11), "[24~": F(12),
            "OP": F(1), "OQ": F(2), "OR": F(3), "OS": F(4), "[[A": F(1), "[[B": F(2), "[[C": F(3), "[[D": F(4),
            "[[E": F(5), "[A": KEY_UP, "[B": KEY_DOWN, "[C": KEY_RIGHT, "[D": KEY_LEFT, "OA": KEY_UP,
            "OB": KEY_DOWN, "OC": KEY_RIGHT, "OD": KEY_LEFT, "[H": KEY_HOME, "[F": KEY_END, "[5~": KEY_PPAGE,
            "[6~": KEY_NPAGE, "[Z": KEY_BTAB, "[I": ("focus", True), "[O": ("focus", False)}


def decode_key(k, nxt: Callable[[], object]):
    """Turn one ``get_wch`` result (plus whatever is already pending, via ``nxt()``) into a key.

    Returns a ``str`` character, an ``int`` curses key code, ``("alt", ch)`` for
    Alt+ch (sent as an ESC prefix or as an 8-bit meta character),
    ``("focus", bool)`` for terminal focus reports, or ``None`` for an
    unknown escape sequence. A lone ``"\x1b"`` is the Esc key.
    """
    if k == "\x1b":
        k2 = nxt()
        if k2 is None or k2 == "\x1b":
            return "\x1b"
        if isinstance(k2, int):                  # ESC + a key curses decoded (Alt+F-key etc.): the key
            return k2
        if k2 not in ("[", "O"):
            return ("alt", k2)
        seq = k2
        while True:                                # CSI / SS3: parameters, then a final byte
            c = nxt()
            if not isinstance(c, str):
                break
            seq += c
            if seq == "[[" or (seq[0] == "[" and c in "0123456789;"):
                continue
            break
        if seq in ("[", "O"):
            return ("alt", seq)
        return _ESC_SEQ.get(seq)
    if isinstance(k, str) and len(k) == 1 and 0xa0 <= ord(k) <= 0xfe and (ord(k) - 0x80) >= 0x20:
        return ("alt", chr(ord(k) - 0x80))      # 8-bit meta: Alt+f arrives as chr(0x80 | ord('f'))
    return k


# --------------------------------------------------------------------------- canvas
class Canvas:
    """A ``rows x cols`` grid of (character, style name)."""

    def __init__(self, cols: int, rows: int, fill: str = " ", style: str = "desk"):
        self.cols, self.rows = cols, rows
        self.ch = [[fill] * cols for _ in range(rows)]
        self.st = [[style] * cols for _ in range(rows)]

    def put(self, y: int, x: int, text: str, style: str, x0: int = 0, x1: int | None = None) -> int:
        """Write ``text`` at (y, x) clipped to columns ``[x0, x1)``; returns the column after the text."""
        if not 0 <= y < self.rows:
            return x + len(text)
        x1 = self.cols if x1 is None else min(x1, self.cols)
        a, b = max(x, x0, 0), min(x + len(text), x1)
        if a < b:
            self.ch[y][a:b] = text[a - x:b - x]
            self.st[y][a:b] = [style] * (b - a)
        return x + len(text)

    def fill(self, y: int, x: int, h: int, w: int, c: str, style: str) -> None:
        a, b = max(0, x), min(self.cols, x + w)
        if a >= b:
            return
        for yy in range(max(0, y), min(self.rows, y + h)):
            self.ch[yy][a:b] = [c] * (b - a)
            self.st[yy][a:b] = [style] * (b - a)

    def shade(self, y: int, x: int, h: int, w: int) -> None:
        a, b = max(0, x), min(self.cols, x + w)
        for yy in range(max(0, y), min(self.rows, y + h)):
            if a < b:
                self.st[yy][a:b] = ["shadow"] * (b - a)

    def text(self) -> str:
        return "\n".join("".join(r).rstrip() for r in self.ch)

    def runs(self, y: int):
        row_c, row_s = self.ch[y], self.st[y]
        start = 0
        for x in range(1, self.cols + 1):
            if x == self.cols or row_s[x] != row_s[start]:
                yield start, "".join(row_c[start:x]), row_s[start]
                start = x


def _clip(line: Line, width: int) -> Line:
    """Segments cut to ``width`` columns and padded with spaces to exactly ``width``."""
    out: Line = []
    n = 0
    for text, style in line:
        if n >= width:
            break
        text = text[:width - n]
        out.append((text, style))
        n += len(text)
    if n < width:
        out.append((" " * (width - n), "text"))
    return out


# --------------------------------------------------------------------------- menus / dialogs
@dataclass
class MenuItem:
    label: str            # '&' marks the hotkey letter
    key: str = ""
    action: str = ""


MENUS: list[tuple[str, list[MenuItem | None]]] = [
    ("≡", [MenuItem("&About...", "", "about")]),
    ("&File", [MenuItem("&Refresh now", "Ctrl-R", "refresh"), None, MenuItem("E&xit", "Alt-X", "exit")]),
    ("&View", [MenuItem("&Runner", "F2", "win:runner"), MenuItem("&Campaign", "", "win:campaign"),
               MenuItem("R&esults", "F3", "win:results"), MenuItem("&Log", "", "win:log"),
               MenuItem("&Simulation", "F4", "sim"), None,
               MenuItem("&Next window", "F6", "next"), MenuItem("&Zoom", "F5", "zoom"),
               MenuItem("&ASCII borders", "", "ascii")]),
    ("&Results", [MenuItem("&Details...", "Enter", "details"), MenuItem("&Verify exact...", "V", "verify"),
                  MenuItem("Toggle &marginal", "M", "marginal"), MenuItem("&Sort: cycle", "S", "sort")]),
    ("R&un", [MenuItem("&Refresh now", "Ctrl-R", "refresh"), MenuItem("&Follow log", "F", "follow"), None,
              MenuItem("&Pause animation", "P", "pause"), MenuItem("&Next target", "]", "sim_next"),
              MenuItem("Pre&vious target", "[", "sim_prev"), None,
              MenuItem("&Stop campaign...", "", "stop")]),
    ("&Help", [MenuItem("&Keys...", "F1", "help"), MenuItem("&About...", "", "about")]),
]


def _hot(label: str) -> str:
    i = label.find("&")
    return label[i + 1].lower() if 0 <= i < len(label) - 1 else ""


def _plain(label: str) -> str:
    return label.replace("&", "")


@dataclass
class Dialog:
    title: str
    body: Callable[[], list[Line]]
    buttons: list[tuple[str, str]] = field(default_factory=lambda: [("OK", "ok")])
    focus: int = 0
    width: int = 60
    on_button: Callable[[str], bool] | None = None   # returns True to keep the dialog open
    scroll: int = 0


HELP_TEXT = [
    ("F1", "this help"), ("F9, F10, .", "menu bar (File View Results Run Help); also Alt+letter"),
    ("Esc, letter", "same as Alt+letter (Esc, then F V R U H within 2 s)"),
    ("F2 / F3 / F4", "focus Runner / Results / Simulation (F4 zooms it if small)"),
    ("Tab, F6", "next window (Shift-Tab: previous); 1-5 pick a window"),
    ("F5, z", "zoom the focused window on/off"), ("Ctrl-R", "refresh now (data refresh every 2 s anyway)"),
    ("p", "Simulation: pause / resume the animation"),
    ("[ ]", "Simulation: previous / next target (also Left / Right)"),
    ("Arrows PgUp PgDn", "scroll the focused window (Results: move the selection)"),
    ("Home End", "top / bottom; Left Right: scroll sideways"),
    ("Enter", "Results: details of the selected candidate"),
    ("v", "Results: verify the selected file exactly (background, read-only)"),
    ("m / s", "Results: show MARGINAL entries / cycle sort (gain, time, table)"),
    ("f", "Log: follow mode on/off"),
    ("Esc", "close menu or dialog; un-zoom"), ("Alt-X, q", "exit"),
    ("Run > Stop", "create the STOP file (asks first; the only write)"),
    ("", ""),
    ("Note", "if F10 opens your terminal's menu, use F9 or Alt+letter; in GNOME"),
    ("", "Terminal you can disable it in Preferences > General > 'Enable the"),
    ("", "menu accelerator key (F10 by default)'."),
]


# --------------------------------------------------------------------------- the application
class App:
    def __init__(self, mon: CampaignMonitor, interval: float = 2.0, ascii_only: bool = False,
                 color: bool = True, show_marginal: bool = False, size: tuple[int, int] = (80, 25),
                 fps: float = 8.0):
        self.mon = mon
        self.sim = SimPlayer(mon.outdir, fps=fps)
        self.term_focused = True              # terminal focus reports (DECSET 1004), when supported
        self.esc_until = 0.0                  # Esc pressed alone: the next letter acts as Alt+letter
        self._cv: Canvas | None = None
        self._sim_drawn: list[Line] = []
        self.interval = interval
        self.ascii = ascii_only
        self.color = color
        self.show_marginal = show_marginal
        self.sort = "gain"
        self.cols, self.rows = size
        self.focus = 0
        self.zoom: str | None = None
        self.scroll = {w: 0 for w in WINDOWS}
        self.hscroll = {w: 0 for w in WINDOWS}
        self.sel = 0
        self.follow = True
        self.menu: int | None = None          # open menu index (None = menu bar inactive)
        self.menu_open = False
        self.menu_item = 0
        self.dialogs: list[Dialog] = []
        self.quit = False
        self.message = ""
        self.message_until = 0.0
        self.verify: dict[str, dict] = {}     # path -> {"running": bool, "result": dict | None}
        self._vlock = threading.Lock()
        self._verify_done = False
        self._cands: list[Candidate] = []
        self._last_log_total = 0
        self._layout: dict[str, Rect] | None = None
        self._body_h: dict[str, int] = {}

    # ------------------------------------------------------------------ helpers
    @property
    def g(self) -> dict:
        return glyphs(self.ascii)

    @property
    def focused(self) -> str:
        return WINDOWS[self.focus]

    def flash(self, msg: str, seconds: float = 4.0) -> None:
        self.message, self.message_until = msg, time.time() + seconds

    def selected(self) -> Candidate | None:
        if self._cands and 0 <= self.sel < len(self._cands):
            return self._cands[self.sel]
        return None

    def contents(self, name: str, inner_w: int) -> tuple[list[Line], list[Line]]:
        g = self.g
        if name == "runner":
            return [], runner_lines(self.mon, inner_w, g)
        if name == "campaign":
            return [], campaign_lines(self.mon, inner_w, g)
        if name == "results":
            head, rows, cands = results_lines(self.mon, inner_w, g, self.show_marginal, self.sort)
            self._cands = cands
            self.sel = max(0, min(self.sel, len(cands) - 1))
            return head, rows
        return [], log_lines(self.mon)

    # ------------------------------------------------------------------ drawing
    def draw(self) -> Canvas:
        g = self.g
        cv = Canvas(self.cols, self.rows, g["desk"], "desk")
        self._draw_menubar(cv)
        self._draw_status(cv)
        lay = compute_layout(self.cols, self.rows, self.zoom)
        self._layout = lay
        if lay is None:
            msg = [f"Terminal too small: {self.cols}x{self.rows}", f"need at least {MIN_COLS}x{MIN_ROWS}",
                   "resize or press Alt-X to exit"]
            y0 = max(1, self.rows // 2 - 1)
            for i, m in enumerate(msg):
                cv.put(min(self.rows - 2, y0 + i), max(0, (self.cols - len(m)) // 2), m, "warn")
            return cv
        order = [self.zoom] if self.zoom else [w for w in WINDOWS if w != self.focused] + [self.focused]
        for name in order:
            self._draw_window(cv, name, lay[name], active=name == self.focused)
        if self.menu is not None and self.menu_open:
            self._draw_dropdown(cv)
        for d in self.dialogs:
            self._draw_dialog(cv, d)
        self._cv = cv
        return cv

    # ------------------------------------------------------------------ animation
    def anim_fps(self) -> float:
        """Animation rate now: 0 when hidden/paused/covered, the full rate only when the Simulation
        window is focused and the terminal has focus, otherwise at most 2 fps."""
        s = self.sim
        if s.fps <= 0 or s.paused or self.menu is not None or self.dialogs or self._layout is None:
            return 0.0
        if self.zoom and self.zoom != "sim":
            return 0.0
        if self.focused == "sim" and self.term_focused:
            return s.fps
        return min(2.0, s.fps)

    def tick(self, dt: float) -> list[tuple[int, int, Line]]:
        """Advance the animation by ``dt`` s. If the picture changed, return the Simulation rows that differ
        as ``(y, x, segments)`` for :meth:`CursesScreen.put_rows` (the next full :meth:`draw` repaints
        everything anyway, so the canvas is not touched)."""
        before = self.sim.frame_key()
        self.sim.advance(dt)
        if self.sim.frame_key() == before or self._cv is None or self._layout is None:
            return []
        r = self._layout["sim"]
        inner_w, inner_h = r.w - 2, r.h - 2
        lines = self.sim.lines(self.mon, inner_w, inner_h, self.ascii)
        old = self._sim_drawn
        out = []
        for i in range(inner_h):
            ln = lines[i] if i < len(lines) else []
            if i < len(old) and old[i] == ln:
                continue
            out.append((r.y + 1 + i, r.x + 1, _clip(ln, inner_w)))
        self._sim_drawn = lines
        return out

    def _draw_menubar(self, cv: Canvas) -> None:
        cv.fill(0, 0, 1, self.cols, " ", "menu")
        x = 1
        self._menu_x = []
        for i, (label, _) in enumerate(MENUS):
            text = label if label != "≡" else self.g["menu"]
            w = len(_plain(text)) + 2
            self._menu_x.append(x)
            sel = self.menu == i
            base = "menu_sel" if sel else "menu"
            cv.put(0, x, " " + _plain(text) + " ", base)
            j = text.find("&")
            if j >= 0:
                cv.put(0, x + 1 + j, text[j + 1], "menu_sel_hot" if sel else "menu_hot")
            x += w + 1
        clock = time.strftime("%H:%M")
        name = f" {self.mon.runner.name} {clock} "
        cv.put(0, max(x, self.cols - len(name) - 1), name, "menu")

    def _draw_status(self, cv: Canvas) -> None:
        y = self.rows - 1
        cv.fill(y, 0, 1, self.cols, " ", "status")
        items = [("F1", "Help"), ("F9/F10", "Menu"), ("F4", "Sim"), ("F5", "Zoom"), ("F6", "Next"),
                 ("Alt-X", "Exit"), ("F2", "Runner"), ("F3", "Results")]
        need = sum(len(k) + len(t) + 1 for k, t in items)
        gap = 2 if need + 2 * len(items) < self.cols - 12 else 1
        x = 1
        for k, t in items:
            if x + len(k) + len(t) + 1 > self.cols - 1:
                break
            cv.put(y, x, k, "status_hot")
            cv.put(y, x + len(k) + 1, t, "status")
            x += len(k) + len(t) + 1 + gap
        if time.monotonic() < self.esc_until:
            right = "Esc: then F V R U H or X"
        elif time.time() < self.message_until:
            right = self.message
        else:
            right = ("paused " if self.sim.paused else "") + ("follow " if self.follow else "") + f"{self.interval:g}s"
        if self.mon.db_error:
            right = "DB: " + self.mon.db_error
        if x + len(right) + 2 < self.cols:
            cv.put(y, self.cols - len(right) - 1, right, "status_hot" if self.mon.db_error else "status")

    def _frame(self, cv: Canvas, r: Rect, active: bool, style: str, dbl: bool) -> None:
        g = self.g
        H, V = (g["H"], g["V"]) if dbl else (g["h"], g["v"])
        TL, TR, BL, BR = (g["TL"], g["TR"], g["BL"], g["BR"]) if dbl else (g["tl"], g["tr"], g["bl"], g["br"])
        cv.put(r.y, r.x, TL + H * (r.w - 2) + TR, style)
        for yy in range(r.y + 1, r.y + r.h - 1):
            cv.put(yy, r.x, V, style)
            cv.put(yy, r.x + r.w - 1, V, style)
        cv.put(r.y + r.h - 1, r.x, BL + H * (r.w - 2) + BR, style)

    def _draw_window(self, cv: Canvas, name: str, r: Rect, active: bool) -> None:
        g = self.g
        cv.fill(r.y, r.x, r.h, r.w, " ", "text")
        bstyle = "border_act" if active else "border"
        self._frame(cv, r, active, bstyle, dbl=active)
        num = str(WINDOWS.index(name) + 1)
        title = f" {TITLES[name]} "
        if name == "log" and self.follow:
            title = f" {TITLES[name]} (follow) "
        if name == "sim" and self.sim.paused:
            title = f" {TITLES[name]} (paused) "
        tx = r.x + max(1, (r.w - len(title)) // 2)
        cv.put(r.y, tx, title, "title_act" if active else "title", x1=r.x + r.w - 1)
        if r.w >= 16:
            cv.put(r.y, r.x + r.w - 7 if active else r.x + r.w - 3, num, bstyle)
        if active and r.w >= 16:
            cv.put(r.y, r.x + 2, "[", bstyle)
            cv.put(r.y, r.x + 3, g["close"], "icon")
            cv.put(r.y, r.x + 4, "]", bstyle)
            cv.put(r.y, r.x + r.w - 5, "[", bstyle)
            cv.put(r.y, r.x + r.w - 4, g["zoom"], "icon")
            cv.put(r.y, r.x + r.w - 3, "]", bstyle)
        # content
        inner_w, inner_h = r.w - 2, r.h - 2
        if name == "sim":
            self.sim.set_targets(sim_targets(self.mon))
            head, body = [], self.sim.lines(self.mon, inner_w, inner_h, self.ascii)
            self._sim_drawn = body
        else:
            head, body = self.contents(name, inner_w)
        head = head[:max(0, inner_h - 1)]
        body_h = max(0, inner_h - len(head))
        self._body_h[name] = body_h
        if name == "log":
            new_total = self.mon.log.total_new
            if self.follow:
                self.scroll[name] = max(0, len(body) - body_h)
            self._last_log_total = new_total
        if name == "results":
            s = self.scroll[name]
            if self.sel < s:
                s = self.sel
            elif self.sel >= s + body_h:
                s = self.sel - body_h + 1
            self.scroll[name] = s
        self.scroll[name] = max(0, min(self.scroll[name], max(0, len(body) - body_h)))
        x0, x1 = r.x + 1, r.x + r.w - 1
        hs = self.hscroll[name]
        y = r.y + 1
        for line in head:
            self._put_line(cv, y, x0, x1, line, hs)
            y += 1
        top = self.scroll[name]
        for i, line in enumerate(body[top:top + body_h]):
            idx = top + i
            if name == "results" and self._cands and idx == self.sel:
                cv.fill(y, x0, 1, inner_w, " ", "sel" if active else "sel_inactive")
                self._put_line(cv, y, x0, x1, [(t, "sel" if active else "sel_inactive") for t, _ in line], hs)
            else:
                self._put_line(cv, y, x0, x1, line, hs)
            y += 1
        # scroll bar on the right border of the active window
        if active and len(body) > body_h and inner_h >= 3:
            sx = r.x + r.w - 1
            cv.put(r.y + 1, sx, g["up"], "scroll")
            cv.put(r.y + r.h - 2, sx, g["down"], "scroll")
            track = inner_h - 2
            for yy in range(track):
                cv.put(r.y + 2 + yy, sx, g["track"], "scroll")
            span = max(1, len(body) - body_h)
            pos = (self.sel / max(1, len(body) - 1)) if name == "results" else top / span
            cv.put(r.y + 2 + min(track - 1, int(round(pos * (track - 1)))), sx, g["thumb"], "scroll")
        cv.shade(r.y + 1, r.x + r.w, r.h, 2)
        cv.shade(r.y + r.h, r.x + 2, 1, r.w)

    def _put_line(self, cv: Canvas, y: int, x0: int, x1: int, line: Line, hs: int, prefix: str = "") -> None:
        x = x0 - hs
        for text, style in line:
            x = cv.put(y, x, text, prefix + style, x0, x1)

    def _draw_dropdown(self, cv: Canvas) -> None:
        g = self.g
        items = MENUS[self.menu][1]
        w = max(len(_plain(it.label)) + len(it.key) + 6 for it in items if it) + 2
        x = min(self._menu_x[self.menu] - 1, self.cols - w - 2)
        x = max(0, x)
        r = Rect(1, x, len(items) + 2, w)
        cv.fill(r.y, r.x, r.h, r.w, " ", "menu")
        self._frame(cv, r, True, "menu", dbl=False)
        for i, it in enumerate(items):
            y = r.y + 1 + i
            if it is None:
                cv.put(y, r.x, g["lt"] + g["h"] * (w - 2) + g["rt"], "menu")
                continue
            sel = i == self.menu_item
            st = "menu_sel" if sel else "menu"
            cv.fill(y, r.x + 1, 1, w - 2, " ", st)
            cv.put(y, r.x + 2, _plain(it.label), st)
            j = it.label.find("&")
            if j >= 0:
                cv.put(y, r.x + 2 + j, it.label[j + 1], "menu_sel_hot" if sel else "menu_hot")
            cv.put(y, r.x + w - 2 - len(it.key), it.key, st)
        cv.shade(r.y + 1, r.x + r.w, r.h, 2)
        cv.shade(r.y + r.h, r.x + 2, 1, r.w)

    def _dialog_rect(self, d: Dialog, body: list[Line]) -> Rect:
        content = max((sum(len(t) for t, _ in line) for line in body), default=0) + 4
        w = min(self.cols - 4, max(d.width, len(d.title) + 12, content))
        h = min(self.rows - 3, len(body) + 6)
        return Rect(max(1, (self.rows - h) // 2), max(0, (self.cols - w) // 2), h, w)

    def _draw_dialog(self, cv: Canvas, d: Dialog) -> None:
        g = self.g
        body = d.body()
        r = self._dialog_rect(d, body)
        cv.fill(r.y, r.x, r.h, r.w, " ", "dlg")
        self._frame(cv, r, True, "dlg_border", dbl=True)
        cv.put(r.y, r.x + 2, "[", "dlg_border")
        cv.put(r.y, r.x + 3, g["close"], "dlg_icon")
        cv.put(r.y, r.x + 4, "]", "dlg_border")
        t = f" {d.title} "
        cv.put(r.y, r.x + max(6, (r.w - len(t)) // 2), t, "dlg_title", x1=r.x + r.w - 1)
        vis = r.h - 6
        d.scroll = max(0, min(d.scroll, max(0, len(body) - vis)))
        for i, line in enumerate(body[d.scroll:d.scroll + vis]):
            self._put_line(cv, r.y + 2 + i, r.x + 2, r.x + r.w - 2, line, 0, prefix="dlg_")
        if len(body) > vis:
            cv.put(r.y + r.h - 4, r.x + r.w - 12, f"{g['up']}{g['down']} more", "dlg_dim")
        # buttons, right-aligned, Turbo C++ style with a half-block shadow
        by = r.y + r.h - 3
        widths = [len(lbl) + 4 for lbl, _ in d.buttons]
        x = r.x + r.w - 3 - sum(widths) - 2 * (len(widths) - 1)
        for i, (lbl, _) in enumerate(d.buttons):
            bw = widths[i]
            focus = i == d.focus
            cv.put(by, x, f"  {lbl}  ".center(bw), "btn_focus" if focus else "btn")
            if focus and not self.ascii:
                cv.put(by, x, g["arrow"][0] if self.ascii else "►", "btn_focus")
                cv.put(by, x + bw - 1, "◄", "btn_focus")
            cv.put(by, x + bw, g["btn_shadow"], "btn_shadow")
            cv.put(by + 1, x + 1, g["btn_shadow_top"] * bw, "btn_shadow")
            x += bw + 2
        cv.shade(r.y + 1, r.x + r.w, r.h, 2)
        cv.shade(r.y + r.h, r.x + 2, 1, r.w)

    # ------------------------------------------------------------------ dialogs
    def open_help(self) -> None:
        w = max(len(k) for k, _ in HELP_TEXT) + 2
        body = [[(k.ljust(w), "value"), (t, "text")] for k, t in HELP_TEXT]
        self.dialogs.append(Dialog("Help", lambda: body, width=60))

    def open_about(self) -> None:
        body = [[("", "text")], [("circlepack campaign monitor".center(46), "head")],
                [(f"version {__version__}".center(46), "text")], [("", "text")],
                [("Read-only view of a campaign or search run:".center(46), "dim")],
                [("SQLite mode=ro / result files, log tailed.".center(46), "dim")],
                [("The only write is Run > Stop (STOP file).".center(46), "dim")]]
        self.dialogs.append(Dialog("About", lambda: body, width=52))

    def open_details(self, verify_now: bool = False) -> None:
        c = self.selected()
        if c is None:
            self.flash("no candidate selected")
            return
        eps = str(self.mon.meta.get("verify_eps", "1e-12"))
        key = str(c.path)

        def body() -> list[Line]:
            v = self.verify.get(key, {})
            return candidate_details(c, eps) + verify_lines(v.get("result"), v.get("running", False))

        def on_button(action: str) -> bool:
            if action == "verify":
                self.start_verify(c, eps)
                return True
            return False

        self.dialogs.append(Dialog(f"{c.tbl} n={c.n}", body, [("Verify", "verify"), ("Close", "ok")],
                                   focus=0, width=72, on_button=on_button))
        if verify_now:
            self.start_verify(c, eps)

    def start_verify(self, c: Candidate, eps: str) -> None:
        key = str(c.path)
        with self._vlock:
            if self.verify.get(key, {}).get("running"):
                return
            self.verify[key] = {"running": True, "result": None}

        def work() -> None:
            res = verify_candidate(c.path, eps)
            with self._vlock:
                self.verify[key] = {"running": False, "result": res}
                self._verify_done = True

        threading.Thread(target=work, daemon=True).start()

    def open_stop(self) -> None:
        R = self.mon.runner
        if R.stop_file:
            self.message_box("Stop campaign", [[("A STOP file already exists; the driver is stopping.", "text")]])
            return
        if R.state not in ("RUNNING", "STOPPING") and not (R.state == "STALE" and "alive" in R.detail):
            self.message_box("Stop campaign", [[(f"Driver is {R.state}: nothing to stop.", "text")],
                                               [(R.detail, "dim")]])
            return
        body = [[("Stop campaign ", "text"), (R.name, "value"), (f" (pid {R.pid})?", "text")], [("", "text")],
                [("This creates ", "text"), (str(self.mon.outdir / "STOP"), "value")],
                [("The driver stops scheduling, waits up to its stop grace for", "text")],
                [("the units in flight, then exits cleanly. Resume later with", "text")],
                [("`circlepack campaign run <file>`.", "text")]]

        def on_button(action: str) -> bool:
            if action == "ok":
                try:
                    p = request_stop(self.mon.outdir)
                    self.flash(f"created {p}", 8)
                except OSError as e:
                    self.flash(f"cannot create STOP: {e}", 8)
                self.mon.refresh(force=True)
            return False

        self.dialogs.append(Dialog("Stop campaign", lambda: body, [("OK", "ok"), ("Cancel", "cancel")], focus=1,
                                   width=max(66, len(str(self.mon.outdir)) + 22), on_button=on_button))

    def message_box(self, title: str, body: list[Line]) -> None:
        self.dialogs.append(Dialog(title, lambda: body, width=60))

    # ------------------------------------------------------------------ actions
    def do(self, action: str) -> None:
        if action == "exit":
            self.quit = True
        elif action == "about":
            self.open_about()
        elif action == "help":
            self.open_help()
        elif action == "refresh":
            self.mon.refresh(force=True)
            self.flash("refreshed")
        elif action == "menu":
            self.menu, self.menu_open, self.menu_item = 1, True, self._first_item(1)
        elif action == "sim":
            self.focus = WINDOWS.index("sim")
            lay = compute_layout(self.cols, self.rows)
            small = lay is None or lay["sim"].h < 14 or lay["sim"].w < 40
            if self.zoom or small:
                self.zoom = "sim"
        elif action == "pause":
            self.sim.paused = not self.sim.paused
            self.flash(f"animation {'paused' if self.sim.paused else 'running'}")
        elif action in ("sim_next", "sim_prev"):
            self.sim.step(1 if action == "sim_next" else -1)
        elif action.startswith("win:"):
            self.focus = WINDOWS.index(action[4:])
            if self.zoom:
                self.zoom = self.focused
        elif action == "next":
            self.focus = (self.focus + 1) % len(WINDOWS)
            if self.zoom:
                self.zoom = self.focused
        elif action == "prev":
            self.focus = (self.focus - 1) % len(WINDOWS)
            if self.zoom:
                self.zoom = self.focused
        elif action == "zoom":
            self.zoom = None if self.zoom else self.focused
        elif action == "ascii":
            self.ascii = not self.ascii
        elif action == "details":
            self.focus = WINDOWS.index("results")
            self.open_details()
        elif action == "verify":
            self.focus = WINDOWS.index("results")
            self.open_details(verify_now=True)
        elif action == "marginal":
            self.show_marginal = not self.show_marginal
            self.flash(f"MARGINAL entries {'shown' if self.show_marginal else 'hidden'}")
        elif action == "sort":
            self.sort = SORT_KEYS[(SORT_KEYS.index(self.sort) + 1) % len(SORT_KEYS)]
            self.sel = 0
            self.flash(f"sorted by {self.sort}")
        elif action == "follow":
            self.follow = not self.follow
            self.flash(f"log follow {'on' if self.follow else 'off'}")
        elif action == "stop":
            self.open_stop()

    def handle(self, key) -> None:
        """Process one key: ``str`` characters, ``int`` curses key codes, ``("alt", ch)`` for Alt/Esc+ch."""
        if key == KEY_RESIZE or key is None:
            return
        if isinstance(key, tuple) and key[0] == "focus":
            self.term_focused = bool(key[1])
            return
        if time.monotonic() < self.esc_until:          # Esc, then a letter = Alt+letter
            self.esc_until = 0.0
            if isinstance(key, str) and key.isalpha() and not self.dialogs and self.menu is None:
                key = ("alt", key)
            elif key == "\x1b":
                return
        if isinstance(key, tuple) and key[0] == "alt":
            ch = key[1].lower()
            if ch == "x":
                self.quit = True
                return
            for i, (label, _) in enumerate(MENUS):
                if _hot(label) == ch:
                    self.dialogs.clear()
                    self.menu, self.menu_open, self.menu_item = i, True, self._first_item(i)
                    return
            return
        if self.dialogs:
            self._dialog_key(key)
            return
        if self.menu is not None:
            self._menu_key(key)
            return
        if key in ("\x1b",):
            if self.zoom:
                self.zoom = None
            else:
                self.esc_until = time.monotonic() + 2.0
            return
        simple = {F(1): "help", F(2): "win:runner", F(3): "win:results", F(4): "sim", F(5): "zoom", F(6): "next",
                  F(9): "menu", F(10): "menu", ".": "menu", "`": "menu", "\x12": "refresh",
                  "\t": "next", KEY_BTAB: "prev", "q": "exit", "Q": "exit", "z": "zoom", "Z": "zoom",
                  "m": "marginal", "M": "marginal", "s": "sort", "S": "sort", "f": "follow", "F": "follow",
                  "v": "verify", "V": "verify", "1": "win:runner", "2": "win:campaign", "3": "win:results",
                  "4": "win:log", "5": "win:sim", "p": "pause", "P": "pause", "[": "sim_prev", "]": "sim_next",
                  "\x0c": "redraw"}
        if key in simple:
            if simple[key] == "verify" and self.focused != "results":
                return
            if simple[key] != "redraw":
                self.do(simple[key])
            return
        if key in ("\n", "\r", KEY_ENTER):
            if self.focused == "results":
                self.open_details()
            return
        self._scroll_key(key)

    def _scroll_key(self, key) -> None:
        name = self.focused
        if name == "sim":
            if key in (KEY_LEFT, KEY_RIGHT):
                self.do("sim_next" if key == KEY_RIGHT else "sim_prev")
            return
        page = max(1, self._body_h.get(name, 10) - 1)
        if name == "results":
            n = len(self._cands)
            moves = {KEY_UP: -1, KEY_DOWN: 1, KEY_PPAGE: -page, KEY_NPAGE: page, KEY_HOME: -10**9, KEY_END: 10**9}
            if key in moves:
                self.sel = max(0, min(max(0, n - 1), self.sel + moves[key]))
                return
        else:
            moves = {KEY_UP: -1, KEY_DOWN: 1, KEY_PPAGE: -page, KEY_NPAGE: page, KEY_HOME: -10**9, KEY_END: 10**9}
            if key in moves:
                if name == "log":
                    self.follow = key == KEY_END or (self.follow and moves[key] > 0)
                self.scroll[name] = max(0, self.scroll[name] + moves[key])
                return
        if key == KEY_LEFT:
            self.hscroll[name] = max(0, self.hscroll[name] - 8)
        elif key == KEY_RIGHT:
            self.hscroll[name] = min(400, self.hscroll[name] + 8)

    def _first_item(self, i: int) -> int:
        return next(j for j, it in enumerate(MENUS[i][1]) if it is not None)

    def _menu_key(self, key) -> None:
        assert self.menu is not None
        items = MENUS[self.menu][1]
        if key in ("\x1b", F(10), F(9), ".", "`"):
            if self.menu_open and key == "\x1b":
                self.menu_open = False
            else:
                self.menu = None
            return
        if key == KEY_LEFT or key == KEY_RIGHT:
            self.menu = (self.menu + (1 if key == KEY_RIGHT else -1)) % len(MENUS)
            self.menu_item = self._first_item(self.menu)
            return
        if not self.menu_open:
            if key in (KEY_DOWN, "\n", "\r", KEY_ENTER):
                self.menu_open, self.menu_item = True, self._first_item(self.menu)
                return
            if isinstance(key, str):
                for i, (label, _) in enumerate(MENUS):
                    if _hot(label) == key.lower():
                        self.menu, self.menu_open, self.menu_item = i, True, self._first_item(i)
                        return
            return
        if key in (KEY_UP, KEY_DOWN):
            step = -1 if key == KEY_UP else 1
            j = self.menu_item
            for _ in range(len(items)):
                j = (j + step) % len(items)
                if items[j] is not None:
                    break
            self.menu_item = j
            return
        pick = None
        if key in ("\n", "\r", KEY_ENTER):
            pick = items[self.menu_item]
        elif isinstance(key, str):
            pick = next((it for it in items if it and _hot(it.label) == key.lower()), None)
        if pick is not None:
            self.menu = None
            self.menu_open = False
            self.do(pick.action)

    def _dialog_key(self, key) -> None:
        d = self.dialogs[-1]
        if key == "\x1b":
            self.dialogs.pop()
            return
        if key in ("\t", KEY_RIGHT):
            d.focus = (d.focus + 1) % len(d.buttons)
            return
        if key in (KEY_BTAB, KEY_LEFT):
            d.focus = (d.focus - 1) % len(d.buttons)
            return
        if key in (KEY_UP, KEY_PPAGE):
            d.scroll = max(0, d.scroll - (1 if key == KEY_UP else 10))
            return
        if key in (KEY_DOWN, KEY_NPAGE):
            d.scroll += 1 if key == KEY_DOWN else 10
            return
        action = None
        if key in ("\n", "\r", KEY_ENTER, " "):
            action = d.buttons[d.focus][1]
        elif isinstance(key, str):
            for i, (lbl, act) in enumerate(d.buttons):
                if lbl[0].lower() == key.lower():
                    d.focus, action = i, act
                    break
        if action is not None:
            keep = d.on_button(action) if d.on_button else False
            if not keep and d in self.dialogs:
                self.dialogs.remove(d)

    def click(self, y: int, x: int, wheel: int = 0) -> None:
        """Mouse: menu bar opens menus, a click focuses a window, the wheel scrolls."""
        if self.dialogs:
            return
        if y == 0:
            for i, mx in enumerate(getattr(self, "_menu_x", [])):
                if mx <= x < mx + len(_plain(MENUS[i][0])) + 2:
                    self.menu, self.menu_open, self.menu_item = i, True, self._first_item(i)
                    return
            return
        self.menu = None
        lay = self._layout or {}
        for name in WINDOWS:
            r = lay.get(name)
            if r and r.y <= y < r.y + r.h and r.x <= x < r.x + r.w and (not self.zoom or name == self.zoom):
                self.focus = WINDOWS.index(name)
                if wheel:
                    self._scroll_key(KEY_DOWN if wheel > 0 else KEY_UP)
                    self._scroll_key(KEY_DOWN if wheel > 0 else KEY_UP)
                    self._scroll_key(KEY_DOWN if wheel > 0 else KEY_UP)
                elif name == "results":
                    head_n = 3
                    idx = self.scroll["results"] + (y - r.y - 1 - head_n)
                    if 0 <= idx < len(self._cands):
                        self.sel = idx
                return

    def take_verify_done(self) -> bool:
        with self._vlock:
            done, self._verify_done = self._verify_done, False
        return done


# --------------------------------------------------------------------------- curses backend
_FG_STYLES = {
    # name: (fg, bg, bold). On the blue desktop only bright colours are readable
    # (white, light gray = white non-bold, yellow, bright cyan): never dark gray or dark cyan.
    "desk": ("black", "blue", False), "text": ("white", "blue", False), "label": ("cyan", "blue", True),
    "value": ("yellow", "blue", True), "head": ("white", "blue", True), "good": ("green", "blue", True),
    "warn": ("yellow", "blue", True), "bad": ("red", "blue", True), "dim": ("white", "blue", False),
    "spark": ("yellow", "blue", True), "bar_done": ("white", "blue", True), "bar_fly": ("yellow", "blue", True),
    "bar_todo": ("cyan", "blue", True), "border": ("white", "blue", False), "border_act": ("white", "blue", True),
    "title": ("white", "blue", False), "title_act": ("white", "blue", True), "icon": ("green", "blue", True),
    "scroll": ("cyan", "blue", True), "sel": ("black", "cyan", False), "sel_inactive": ("blue", "white", False),
    "menu": ("black", "white", False), "menu_hot": ("red", "white", False), "menu_sel": ("black", "green", False),
    "menu_sel_hot": ("red", "green", False), "status": ("black", "white", False),
    "status_hot": ("red", "white", False), "shadow": ("gray", "black", False),
    "dlg": ("black", "white", False), "dlg_border": ("white", "white", True), "dlg_title": ("white", "white", True),
    "dlg_icon": ("green", "white", True), "btn": ("black", "green", False), "btn_focus": ("white", "green", True),
    "btn_shadow": ("black", "white", False),
    "dlg_text": ("black", "white", False), "dlg_label": ("blue", "white", False), "dlg_value": ("black", "white", False),
    "dlg_head": ("black", "white", False), "dlg_good": ("green", "white", False), "dlg_warn": ("magenta", "white", False),
    "dlg_bad": ("red", "white", False), "dlg_dim": ("gray", "white", False),
    "sim_bg": ("white", "blue", False), "sim_box": ("cyan", "blue", True), "sim_disk": ("white", "blue", True),
    "sim_overlap": ("red", "blue", True), "sim_rattler": ("magenta", "blue", True), "sim_hop": ("yellow", "blue", True),
}
_MONO = {"menu": "reverse", "menu_hot": "reverse_bold", "menu_sel": "normal", "menu_sel_hot": "bold",
         "status": "reverse", "status_hot": "reverse_bold", "sel": "reverse", "sel_inactive": "reverse",
         "btn": "reverse", "btn_focus": "reverse_bold", "border_act": "bold", "title_act": "bold", "good": "bold",
         "bad": "bold", "warn": "bold", "head": "bold", "value": "bold", "dim": "dim", "shadow": "dim",
         "dlg_title": "bold", "dlg_border": "bold", "dlg_bad": "bold", "dlg_good": "bold", "dlg_dim": "dim",
         "sim_hop": "bold", "sim_overlap": "bold", "sim_box": "dim"}


class CursesScreen:
    def __init__(self, scr, color: bool):
        self.scr = scr
        self.attrs: dict[str, int] = {}
        self.color = color and curses.has_colors()
        if self.color:
            curses.start_color()
            try:
                curses.use_default_colors()
            except curses.error:
                pass
            cmap = {"black": curses.COLOR_BLACK, "blue": curses.COLOR_BLUE, "cyan": curses.COLOR_CYAN,
                    "white": curses.COLOR_WHITE, "yellow": curses.COLOR_YELLOW, "green": curses.COLOR_GREEN,
                    "red": curses.COLOR_RED, "magenta": curses.COLOR_MAGENTA}
            has16 = curses.COLORS >= 16
            pairs: dict[tuple[int, int], int] = {}
            for name, (fg, bg, bold) in _FG_STYLES.items():
                extra = curses.A_BOLD if bold else 0
                if fg == "gray":
                    f = 8 if has16 else curses.COLOR_BLACK
                    if not has16:
                        extra |= curses.A_BOLD
                else:
                    f = cmap[fg]
                    # Bright = colour index + 8: many terminals (GNOME Terminal by default)
                    # render bold in the same dark colour, so bold alone is not enough.
                    if bold and has16:
                        f += 8
                b = cmap[bg]
                key = (f, b)
                if key not in pairs:
                    pid = len(pairs) + 1
                    if pid >= curses.COLOR_PAIRS:
                        self.attrs[name] = extra
                        continue
                    curses.init_pair(pid, f, b)
                    pairs[key] = pid
                self.attrs[name] = curses.color_pair(pairs[key]) | extra
        else:
            m = {"normal": curses.A_NORMAL, "bold": curses.A_BOLD, "dim": curses.A_DIM,
                 "reverse": curses.A_REVERSE, "reverse_bold": curses.A_REVERSE | curses.A_BOLD}
            for name in _FG_STYLES:
                self.attrs[name] = m[_MONO.get(name, "normal")]
            self.attrs["desk"] = curses.A_NORMAL

    def blit(self, cv: Canvas) -> None:
        """Copy the canvas to the screen; curses sends just the changed cells."""
        for y in range(cv.rows):
            for x, text, style in cv.runs(y):
                if y == cv.rows - 1 and x + len(text) >= cv.cols:
                    text = text[:-1]         # the bottom-right cell cannot be written without scrolling
                    if not text:
                        continue
                try:
                    self.scr.addstr(y, x, text, self.attrs.get(style, 0))
                except curses.error:
                    pass
        self.scr.noutrefresh()
        curses.doupdate()

    def put_rows(self, rows: list[tuple[int, int, Line]]) -> None:
        """Write a few styled rows (the animation path: no full-canvas pass)."""
        for y, x, segs in rows:
            for text, style in segs:
                try:
                    self.scr.addstr(y, x, text, self.attrs.get(style, 0))
                except curses.error:
                    pass
                x += len(text)
        self.scr.noutrefresh()
        curses.doupdate()


def _read_key(scr):
    try:
        k = scr.get_wch()
    except curses.error:
        return None

    def nxt():
        scr.nodelay(True)
        try:
            return scr.get_wch()
        except curses.error:
            return None
        finally:
            scr.nodelay(False)

    return decode_key(k, nxt)


FOCUS_ON, FOCUS_OFF = "\x1b[?1004h", "\x1b[?1004l"     # terminal focus in/out reports


def _term_write(s: str) -> None:
    try:
        sys.stdout.write(s)
        sys.stdout.flush()
    except (OSError, ValueError):
        pass


def run_curses(app: App, mouse: bool = False) -> int:
    os.environ.setdefault("ESCDELAY", "25")

    def main(scr) -> int:
        try:
            curses.curs_set(0)
        except curses.error:
            pass
        if hasattr(curses, "set_escdelay"):
            try:
                curses.set_escdelay(25)
            except curses.error:
                pass
        scr.keypad(True)
        if mouse:
            curses.mousemask(curses.ALL_MOUSE_EVENTS | getattr(curses, "REPORT_MOUSE_POSITION", 0))
        _term_write(FOCUS_ON)
        screen = CursesScreen(scr, app.color)
        if not screen.color:
            app.color = False
        app.rows, app.cols = scr.getmaxyx()
        app.mon.refresh(force=True)
        next_refresh = time.time() + app.interval
        last_tick = time.monotonic()
        dirty = True
        while not app.quit:
            now = time.time()
            if now >= next_refresh:
                app.mon.refresh(now)
                next_refresh = now + app.interval
                dirty = True
            if app.take_verify_done():
                dirty = True
            mono = time.monotonic()
            fps = app.anim_fps()
            if fps > 0:
                if mono - last_tick >= 1.0 / fps - 0.005:
                    dt = min(mono - last_tick, 1.0)
                    last_tick = mono
                    if dirty:
                        app.sim.advance(dt)
                    else:
                        rows = app.tick(dt)
                        if rows:
                            screen.put_rows(rows)
            else:
                last_tick = mono
            if dirty:
                screen.blit(app.draw())
                dirty = False
            wait = max(0.02, min(0.5, next_refresh - time.time()))
            fps = app.anim_fps()
            if fps > 0:
                wait = max(0.02, min(wait, last_tick + 1.0 / fps - time.monotonic()))
            if time.monotonic() < app.esc_until:
                wait = min(wait, max(0.02, app.esc_until - time.monotonic()))
                dirty = True                      # the status hint disappears when Esc expires
            scr.timeout(int(wait * 1000))
            key = _read_key(scr)
            if key is None:
                continue
            dirty = True
            if key == KEY_RESIZE:
                app.rows, app.cols = scr.getmaxyx()
                scr.clear()
                continue
            if key == KEY_MOUSE:
                try:
                    _, mx, my, _, bstate = curses.getmouse()
                except curses.error:
                    continue
                wheel = 1 if bstate & getattr(curses, "BUTTON5_PRESSED", 0) else \
                    -1 if bstate & getattr(curses, "BUTTON4_PRESSED", 0) else 0
                app.click(my, mx, wheel)
                continue
            if key == "\x0c":
                scr.clear()
            app.handle(key)
        return 0

    # Anything printed to stderr while curses owns the screen (numpy/Python warnings)
    # lands on top of the UI: silence warnings for the duration of the session.
    import warnings
    import numpy as np
    try:
        with warnings.catch_warnings(), np.errstate(all="ignore"):
            warnings.simplefilter("ignore")
            return curses.wrapper(main)
    finally:
        _term_write(FOCUS_OFF)


# --------------------------------------------------------------------------- CLI entry
def _unicode_ok(stream) -> bool:
    enc = (getattr(stream, "encoding", None) or locale.getpreferredencoding(False) or "").lower()
    return "utf" in enc


def cmd_monitor(args) -> int:
    outdir = Path(args.target)
    if not outdir.is_dir():
        raise SystemExit(f"campaign monitor: {outdir} is not a directory")
    try:
        mon = open_monitor(outdir, sealed_globs=args.sealed, weak_threshold=args.weak,
                           heavy_interval=max(30.0, 5 * args.interval))
    except ValueError as e:
        raise SystemExit(f"campaign monitor: {e}") from None
    try:
        if args.once:
            mon.inhibit.sync = True
            mon.refresh(force=True)
            width = args.width or min(140, shutil.get_terminal_size((110, 24)).columns)
            ascii_only = args.ascii or not _unicode_ok(sys.stdout)
            sys.stdout.write(plain_snapshot(mon, width=width, ascii_only=ascii_only, show_marginal=args.marginal))
            return 0
        if curses is None:
            raise SystemExit("campaign monitor: the curses module is not available; use --once")
        if not (sys.stdin.isatty() and sys.stdout.isatty()):
            raise SystemExit("campaign monitor: needs a terminal; use --once for a plain-text snapshot")
        locale.setlocale(locale.LC_ALL, "")
        app = App(mon, interval=max(0.2, args.interval), ascii_only=args.ascii or not _unicode_ok(sys.stdout),
                  color=not args.no_color and "NO_COLOR" not in os.environ, show_marginal=args.marginal,
                  fps=max(0.0, getattr(args, "fps", 8.0)))
        return run_curses(app, mouse=getattr(args, "mouse", False))
    finally:
        mon.close()

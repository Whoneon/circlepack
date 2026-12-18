"""campaign monitor: read-only data layer, panels, layout, plain snapshot and the (curses-free) UI model."""
import json
import sqlite3
import time
from pathlib import Path

import numpy as np
import pytest

from circlepack.campaign import State, save_best
from circlepack.cli import main
from circlepack.monitor import (CampaignMonitor, LogTail, aggregate_priorities, classify_driver, classify_log_line,
                                default_sealed_globs, load_sealed, parse_inhibit, pid_alive, read_cpu_temp,
                                request_stop, sort_candidates, spec_name, verify_candidate)
from circlepack.containers import make_container
from circlepack.monitor_sim import (CYCLE, PHASES, Raster, Replay, SimPlayer, braille_rows, ascii_rows,
                                    container_bbox, contacts, pair_overlaps, sim_targets)
from circlepack.monitor_tui import F, KEY_DOWN, KEY_LEFT, KEY_RIGHT, KEY_UP, App, decode_key
from circlepack.monitor_view import (WINDOWS, compute_layout, plain_snapshot, sparkline, text_of)

SQ = json.dumps({"type": "square"})
R2 = 0.2928932188134   # n = 2 in the unit square (optimum 0.29289321881345...)


def _target(n, priority=1, ref_pk="0.5", max_starts=100, idle_only=0, table="csq"):
    return {"table": table, "n": n, "priority": priority, "max_starts": max_starts, "hops": 20,
            "idle_only": idle_only, "spec": SQ, "job": f"p{priority}", "ref_pk": ref_pk, "ref_mj": None}


def _fake_root(tmp_path, pid=None, cmd=b"python\0-m\0circlepack\0campaign\0run\0"):
    root = tmp_path / "root"
    (root / "proc").mkdir(parents=True)
    (root / "proc/loadavg").write_text("3.50 2.25 1.00 2/300 12345\n")
    (root / "proc/meminfo").write_text("MemTotal: 32000000 kB\nMemAvailable: 8388608 kB\n")
    if pid:
        (root / "proc" / str(pid)).mkdir()
        (root / "proc" / str(pid) / "cmdline").write_bytes(cmd)
        (root / "proc" / str(pid) / "stat").write_text(f"{pid} (python) S 1 1 1 0 -1\n")
    hw = root / "sys/class/hwmon/hwmon0"
    hw.mkdir(parents=True)
    (hw / "name").write_text("k10temp\n")
    (hw / "temp1_input").write_text("71250\n")
    (hw / "temp1_label").write_text("Tctl\n")
    return root


def make_campaign(tmp_path, pid=4242, heartbeat_age=20.0, sealed=True) -> Path:
    """A small campaign built with campaign.py's own State / save_best code paths."""
    d = tmp_path / "runs" / "camp"
    d.mkdir(parents=True)
    st = State(d / "state.sqlite")
    now = time.time()
    targets = [_target(2, 1, "0.292800000000"),                             # solid record candidate
               _target(2, 1, "0.292893218813000000000000000000", table="cxx"),   # weak candidate (n=2 below)
               _target(4, 1, "0.250000000000"),                       # MATCH
               _target(5, 2, "0.300000000000", max_starts=50),        # BELOW
               _target(6, 2, "0.2"),                                  # untouched
               _target(7, 3, "0.2", idle_only=1, max_starts=10)]      # idle-only priority
    st.sync_targets(targets, 1000)
    # finished units (CPU time, starts), a running one
    for tbl, n, k in [("csq", 2, 10), ("cxx", 2, 4), ("csq", 4, 20), ("csq", 5, 10)]:
        u = st.allocate_unit(tbl, n, k)
        st.finish_unit(u["id"], {"starts_done": k, "radii": [0.1] * k, "cpu_seconds": 36.0 * k,
                                 "wall_seconds": 30.0, "best_r": 0.1}, None, None)
    st.allocate_unit("csq", 6, 5)                                     # in flight
    # best files through save_best: n=2 square solutions against fake references
    X = [[-(0.5 - R2), -(0.5 - R2)], [0.5 - R2, 0.5 - R2]]
    b = save_best(d, st.target("csq", 2), X, R2, 7, "1e-12", "camp")
    st.set_best("csq", 2, b)
    assert b["verdict"] == "RECORD CANDIDATE"
    b = save_best(d, st.target("cxx", 2), X, R2, 8, "1e-12", "camp")    # table cxx: same geometry, tiny gain
    st.set_best("cxx", 2, b)
    assert b["verdict"] == "RECORD CANDIDATE"
    st.set_best("csq", 4, {"r": 0.25, "seed": 1, "file": "best/csq/csq_n4.json", "at": now, "verified": 1,
                           "verdict": "MATCH"})
    st.set_best("csq", 5, {"r": 0.29, "seed": 1, "file": "best/csq/csq_n5.json", "at": now, "verified": 1,
                           "verdict": "BELOW"})
    st.set_meta(name="camp", campaign_file="x.toml", pid=pid, heartbeat=now - heartbeat_age, verify_eps="1e-12",
                started_at=now - 7200, target_workers=4, load1=1.0, mem_gib=8.0)
    st.close()
    if sealed:
        s = tmp_path / "sealed"
        s.mkdir()
        (s / "files-2026-01-01.txt").write_text("# sealed\nbest/csq/csq_n2.json\n./best/other/x.json\n")
    (d / "campaign.log").write_text(
        "==== 2026-10-16 15:25:35 start: weekend.toml\n"
        "2026-10-16 15:25:40 campaign camp: 6 targets in /x; 0 interrupted units marked lost\n"
        "2026-10-16 15:26:00 workers 2 -> 4 (load 1.00, own 2, MemAvailable 8.0 GiB)\n"
        "2026-10-16 15:27:00 unit 1 csq n=2: 10/10 starts, best 0.2928932188134, 30s wall  NEW BEST, "
        "gap -1e-04 [RECORD CANDIDATE]\n"
        "2026-10-16 15:28:00 unit 3 csq n=4: 20/20 starts, best 0.25, 30s wall  NEW BEST, gap +0e+00 [MATCH]\n"
        "2026-10-16 15:29:00 unit 4 csq n=5: 10/10 starts, best 0.29, 30s wall  NEW BEST, gap +3e-02 [BELOW]\n")
    return d


def _snapshot(d: Path) -> dict:
    return {str(p.relative_to(d)): (p.stat().st_size, p.stat().st_mtime_ns) for p in sorted(d.rglob("*"))
            if p.is_file()}


@pytest.fixture
def camp(tmp_path):
    root = _fake_root(tmp_path, pid=4242)
    d = make_campaign(tmp_path)
    mon = CampaignMonitor(d, root=root, check_inhibit=False)
    mon.refresh(force=True)
    yield d, mon, root
    mon.close()


# ----------------------------------------------------------------- driver state
@pytest.mark.parametrize("pid, alive, age, stop, want", [
    (None, False, None, False, "STOPPED"),
    (123, True, 10.0, False, "RUNNING"),
    (123, True, 10.0, True, "STOPPING"),
    (123, True, 1000.0, False, "STALE"),
    (123, False, 10.0, False, "STALE"),
    (123, True, None, False, "STALE"),
])
def test_classify_driver(pid, alive, age, stop, want):
    assert classify_driver(pid, alive, age, stop)[0] == want


def test_pid_alive_checks_proc_and_cmdline(tmp_path):
    root = _fake_root(tmp_path, pid=77)
    (root / "proc/78").mkdir()
    (root / "proc/78/cmdline").write_bytes(b"/usr/bin/firefox\0")
    assert pid_alive(77, root / "proc")
    assert not pid_alive(78, root / "proc")          # pid reused by an unrelated program
    assert not pid_alive(79, root / "proc") and not pid_alive(None, root / "proc") and not pid_alive("x")


def test_runner_states_on_synthetic_campaign(tmp_path):
    root = _fake_root(tmp_path, pid=4242)
    d = make_campaign(tmp_path, pid=4242, heartbeat_age=20)
    m = CampaignMonitor(d, root=root, check_inhibit=False)
    m.refresh(force=True)
    R = m.runner
    assert (R.state, R.pid, R.target_workers, R.inflight_units, R.inflight_starts) == ("RUNNING", 4242, 4, 1, 5)
    assert R.load == (3.5, 2.25, 1.0) and R.mem_gib == pytest.approx(8.0)
    assert R.temp == pytest.approx(71.25) and R.temp_src == "k10temp Tctl"
    assert R.log_workers == (2, 4, "2026-10-16 15:26:00")
    assert 7100 < R.run_age < 7300 and R.disk and R.disk[1] > 0
    (d / "STOP").write_text("")
    m.refresh()
    assert m.runner.state == "STOPPING" and m.runner.stop_file
    (d / "STOP").unlink()
    m.close()
    st = State(d / "state.sqlite")
    st.set_meta(heartbeat=time.time() - 3600)
    st.close()
    m.refresh()
    assert m.runner.state == "STALE"
    st = State(d / "state.sqlite")
    st.set_meta(pid=None)
    st.close()
    m.refresh()
    assert m.runner.state == "STOPPED"
    m.close()


def test_dead_pid_is_stale(tmp_path):
    root = _fake_root(tmp_path, pid=None)
    d = make_campaign(tmp_path, pid=999999)
    m = CampaignMonitor(d, root=root, check_inhibit=False)
    m.refresh(force=True)
    assert m.runner.state == "STALE" and "gone" in m.runner.detail
    m.close()


# ----------------------------------------------------------------- progress
def test_progress_aggregation(camp):
    _, mon, _ = camp
    rows = mon.prio_rows
    assert [r.priority for r in rows] == [1, 2, 3, 0]
    p1, p2, p3, tot = rows
    assert (p1.targets, p1.covered, p1.starts, p1.budget, p1.reached, p1.cand) == (3, 3, 34, 300, 3, 2)
    assert p1.cpu == pytest.approx(36.0 * 34)
    assert (p2.targets, p2.covered, p2.starts, p2.budget, p2.inflight, p2.reached) == (2, 1, 10, 150, 5, 0)
    assert p3.idle_only and p3.starts == 0
    assert (tot.targets, tot.starts, tot.budget, tot.inflight, tot.cand) == (6, 44, 460, 5, 2)
    assert tot.remaining_sec > 0
    assert sum(mon.hourly) == 44 and mon.last_hour[0] == 44
    tp = mon.throughput()
    assert tp["starts_h"] == 44 and tp["cpu_h"] == pytest.approx(44 * 36 / 3600)
    assert tp["eta_sec"] > 0


def test_aggregate_from_plain_dicts():
    rows = [dict(tbl="a", n=10, priority=1, max_starts=10, starts_done=5, cpu_seconds=50.0, verdict="MARGINAL",
                 hops=20, idle_only=0, errors=3)]
    p1, tot = aggregate_priorities(rows, {("a", 10): 2})
    assert p1.marginal == 1 and p1.reached == 1 and p1.inflight == 2 and p1.disabled == 1
    assert p1.remaining_sec == 0 and p1.frac == 0.5 and tot.starts == 5


# ----------------------------------------------------------------- results
def test_candidates_weak_sealed_and_counts(camp):
    d, mon, _ = camp
    c = {x.tbl: x for x in mon.candidates()}
    assert set(c) == {"csq", "cxx"}
    assert not c["csq"].weak and c["csq"].sealed and c["csq"].sealed_in.endswith("files-2026-01-01.txt")
    assert c["cxx"].weak and not c["cxx"].sealed
    assert 0 < c["cxx"].abs_gain <= 1e-10 and c["csq"].rel_gain == pytest.approx(R2 / 0.2928 - 1, rel=1e-9)
    assert c["csq"].spec == "square" and c["csq"].path == d / "best/csq/csq_n2.json"
    assert mon.candidate_counts() == {"total": 2, "solid": 1, "weak": 1, "sealed": 1, "unsealed_solid": 0,
                                      "marginal": 0}
    assert [x.tbl for x in mon.candidates(sort="gain")] == ["csq", "cxx"]
    assert [x.tbl for x in mon.candidates(sort="table")] == ["csq", "cxx"]
    # a stricter weak threshold changes the classification
    m2 = CampaignMonitor(d, check_inhibit=False, weak_threshold=1e-15)
    m2.refresh(force=True)
    assert m2.candidate_counts()["weak"] == 0
    m2.close()


def test_sort_by_time():
    from circlepack.monitor import Candidate
    mk = lambda tbl, t, g: Candidate(tbl, 1, 0.1, "RECORD CANDIDATE", None, None, g, None, t, "f", Path("f"), "sq")
    cs = [mk("a", 1.0, 1e-3), mk("b", 3.0, 1e-5), mk("c", 2.0, 1e-4)]
    assert [c.tbl for c in sort_candidates(cs, "time")] == ["b", "c", "a"]
    assert [c.tbl for c in sort_candidates(cs, "gain")] == ["a", "c", "b"]


def test_marginal_toggle_and_stale_seal(tmp_path):
    d = make_campaign(tmp_path)
    st = State(d / "state.sqlite")
    st.set_best("csq", 6, {"r": 0.21, "seed": 1, "file": "best/csq/csq_n6.json", "at": time.time() + 10,
                           "verified": 1, "verdict": "MARGINAL"})
    st.close()
    (tmp_path / "sealed" / "files-2026-01-02.txt").write_text(str(d / "best/csq/csq_n6.json") + "\n")
    m = CampaignMonitor(d, check_inhibit=False)
    m.refresh(force=True)
    assert len(m.candidates()) == 2 and len(m.candidates(include_marginal=True)) == 3
    marg = [c for c in m.candidates(True) if c.verdict == "MARGINAL"][0]
    assert marg.sealed and marg.sealed_stale             # absolute path entry; best file newer than the list
    m.close()


def test_sealed_lists_and_default_globs(tmp_path):
    out = tmp_path / "a" / "runs" / "w"
    out.mkdir(parents=True)
    g = default_sealed_globs(out)
    assert g[0] == str(out / "sealed" / "files-*.txt") and g[2] == str(tmp_path / "a" / "sealed" / "files-*.txt")
    (tmp_path / "a" / "sealed").mkdir()
    (tmp_path / "a" / "sealed" / "files-x.txt").write_text(f"\n# c\n./best/a/a_n1.json\n{out}/best/b/b_n2.json\n")
    s = load_sealed(g, out)
    assert set(s) == {"best/a/a_n1.json", "best/b/b_n2.json"}
    assert load_sealed([str(tmp_path / "nothing*.txt")], out) == {}


def test_verify_candidate_valid_and_invalid(camp, tmp_path):
    d, mon, _ = camp
    ok = verify_candidate(d / "best/csq/csq_n2.json")
    assert ok["ok"] and ok["exact_ok"] and ok["min_pair_slack"] > -1e-12 and ok["n_failures"] == 0
    bad = json.loads((d / "best/csq/csq_n2.json").read_text())
    bad["r"] = 0.3
    p = tmp_path / "bad.json"
    p.write_text(json.dumps(bad))
    res = verify_candidate(p)
    assert not res["ok"] and res["n_failures"] > 0 and res["min_pair_slack"] < 0
    assert verify_candidate(tmp_path / "missing.json")["error"]


# ----------------------------------------------------------------- log
@pytest.mark.parametrize("line, cat", [
    ("2026-10-20 09:07:43 *** RECORD CANDIDATE: csc n=193 r=0.04668", "candidate"),
    ("2026-10-20 09:07:43 unit 1 csc n=193: 7/7 starts, NEW BEST, gap -6.89e-05 [RECORD CANDIDATE]", "candidate"),
    ("2026-10-16 15:28:17 *** MARGINAL: ced n=10 r=0.26", "marginal"),
    ("2026-10-20 09:10:34 workers 8 -> 6 (load 17.42, own 8, MemAvailable 12.3 GiB)", "workers"),
    ("2026-10-20 09:01:02 unit 2479 crc_100 n=193: 7/7 starts, best 0.0115, 721s wall  NEW BEST, gap +2.56e-03 "
     "[BELOW]", "below"),
    ("2026-10-20 09:01:02 unit 2 csq n=4: 7/7 starts, best 0.25  NEW BEST, gap +0e+00 [MATCH]", "match"),
    ("2026-10-20 09:01:02 unit 3 csq n=4: 7/7 starts, best 0.25, 30s wall", "normal"),
    ("Traceback (most recent call last):", "error"),
    ("2026-10-20 09:01:02 ERROR unit 4 csq n=5: ValueError('x')", "error"),
    ("==== 2026-10-16 15:25:35 start: weekend.toml", "header"),
    ("2026-10-16 15:25:40 campaign weekend: 2413 targets in /x", "info"),
    ("2026-10-16 15:25:40 stopped cleanly", "info"),
])
def test_classify_log_line(line, cat):
    assert classify_log_line(line) == cat


def test_traceback_continuation_lines_stay_red():
    assert classify_log_line('  File "x.py", line 3, in f', "error") == "error"
    assert classify_log_line("ValueError: boom", "error") == "error"
    assert classify_log_line("2026-10-20 09:01:02 unit 3 csq n=4: 7/7 starts", "error") == "normal"


def test_log_tail_incremental(tmp_path):
    p = tmp_path / "campaign.log"
    p.write_text("".join(f"2026-01-01 00:00:{i:02d} line {i}\n" for i in range(50)))
    t = LogTail(p, max_lines=20, initial_bytes=200)
    t.poll()
    assert 0 < len(t.lines) <= 20 and t.lines[-1][1].endswith("line 49")
    assert all(text.startswith("2026") for _, text in t.lines)      # the cut first line is dropped
    with open(p, "a") as f:
        f.write("2026-01-01 00:01:00 workers 3 -> 5 (load 1)\n2026-01-01 00:01:01 partial")
    assert t.poll() == 1
    assert t.lines[-1] == ("workers", "2026-01-01 00:01:00 workers 3 -> 5 (load 1)") and t.workers[:2] == (3, 5)
    with open(p, "a") as f:
        f.write(" end\n")
    assert t.poll() == 1 and t.lines[-1][1] == "2026-01-01 00:01:01 partial end"
    assert t.poll() == 0
    p.write_text("2026-01-02 00:00:00 new file\n")                    # truncated / rotated
    t.poll()
    assert [x[1] for x in t.lines] == ["2026-01-02 00:00:00 new file"]
    assert LogTail(tmp_path / "missing.log").poll() == 0


# ----------------------------------------------------------------- system readers
def test_cpu_temperature_reader(tmp_path):
    root = tmp_path / "r"
    hw = root / "sys/class/hwmon"
    (hw / "hwmon0").mkdir(parents=True)
    (hw / "hwmon0/name").write_text("nvme\n")
    (hw / "hwmon0/temp1_input").write_text("45000\n")
    assert read_cpu_temp(root) == (None, "n/a")
    (hw / "hwmon1").mkdir()
    (hw / "hwmon1/name").write_text("k10temp\n")
    (hw / "hwmon1/temp1_input").write_text("62125\n")
    (hw / "hwmon1/temp1_label").write_text("Tccd1\n")
    assert read_cpu_temp(root) == (62.125, "k10temp temp1")
    (hw / "hwmon1/temp3_input").write_text("88500\n")
    (hw / "hwmon1/temp3_label").write_text("Tctl\n")
    assert read_cpu_temp(root) == (88.5, "k10temp Tctl")
    # Intel coretemp and thermal-zone fallback
    root2 = tmp_path / "r2"
    (root2 / "sys/class/hwmon/hwmon0").mkdir(parents=True)
    (root2 / "sys/class/hwmon/hwmon0/name").write_text("coretemp\n")
    (root2 / "sys/class/hwmon/hwmon0/temp2_input").write_text("55000\n")
    (root2 / "sys/class/hwmon/hwmon0/temp1_input").write_text("60000\n")
    (root2 / "sys/class/hwmon/hwmon0/temp1_label").write_text("Package id 0\n")
    assert read_cpu_temp(root2) == (60.0, "coretemp Package id 0")
    root3 = tmp_path / "r3"
    z = root3 / "sys/class/thermal/thermal_zone0"
    z.mkdir(parents=True)
    (z / "type").write_text("x86_pkg_temp\n")
    (z / "temp").write_text("47000\n")
    assert read_cpu_temp(root3) == (47.0, "zone x86_pkg_temp")


def test_parse_inhibit():
    text = ("WHO        UID  USER  PID    COMM            WHAT                        WHY             MODE\n"
            "UPower     0    root  2746   upowerd         sleep                       Pause polling   delay\n"
            "circlepack 1000 user 847595 systemd-inhibit sleep:idle:handle-lid-switch circlepack campaign block\n")
    ok, msg = parse_inhibit(text, {847603, 847595})
    assert ok and "847595" in msg
    assert parse_inhibit(text.replace("block", "delay"), set())[0] is False
    assert parse_inhibit("", set())[0] is False


def test_helpers():
    assert spec_name(SQ) == "square"
    assert spec_name({"type": "regular_polygon", "k": 10}) == "regular_polygon k=10"
    assert spec_name({"type": "rectangle", "width": 1.0, "height": 0.3}) == "rectangle 1x0.3"
    from circlepack.monitor_view import UNICODE
    assert sparkline([0, 1, 2], 3, UNICODE, 0, 2) == "▁▅█" and sparkline([], 5, UNICODE) == ""


# ----------------------------------------------------------------- read-only guarantees
def test_monitor_never_writes_the_state_dir(tmp_path):
    root = _fake_root(tmp_path, pid=4242)
    d = make_campaign(tmp_path)
    before = _snapshot(d)
    m = CampaignMonitor(d, root=root, check_inhibit=False)
    for _ in range(3):
        m.refresh(force=True)
    plain_snapshot(m)
    a = App(m, size=(120, 40))
    a.draw()
    m.close()
    after = _snapshot(d)
    assert {k: v for k, v in after.items() if not k.startswith("state.sqlite-")} == \
           {k: v for k, v in before.items() if not k.startswith("state.sqlite-")}
    assert not (d / "STOP").exists()


def test_database_locked_keeps_last_data(tmp_path):
    d = make_campaign(tmp_path)
    db = sqlite3.connect(d / "state.sqlite")
    db.execute("PRAGMA journal_mode=DELETE")
    db.close()
    m = CampaignMonitor(d, check_inhibit=False)
    m.refresh(force=True)
    n = len(m.targets)
    w = sqlite3.connect(d / "state.sqlite", isolation_level=None)
    w.execute("BEGIN EXCLUSIVE")
    try:
        m.refresh(force=True)
        assert m.db_error and "locked" in m.db_error and len(m.targets) == n
    finally:
        w.execute("ROLLBACK")
        w.close()
    m.refresh(force=True)
    assert m.db_error is None
    m.close()


def test_request_stop_creates_file_once(tmp_path):
    p = request_stop(tmp_path)
    assert p == tmp_path / "STOP" and "monitor" in p.read_text()
    with pytest.raises(FileExistsError):
        request_stop(tmp_path)


# ----------------------------------------------------------------- plain snapshot / CLI
def test_plain_snapshot_cli(tmp_path, capsys):
    d = make_campaign(tmp_path)
    before = _snapshot(d)
    assert main(["campaign", "monitor", str(d), "--once", "--width", "100", "--ascii"]) == 0
    out = capsys.readouterr().out
    for s in ("Runner", "Campaign", "Results", "Log", "Candidates 2", "solid 1", "weak 1", "sealed 1",
              "unsealed-solid 0", "P1", "P2", "P3", "Tot", "csq", "SEALED", "weak", "workers 2 -> 4"):
        assert s in out, s
    assert all(len(line) <= 100 for line in out.splitlines()[1:])
    assert out.isascii()
    assert main(["campaign", "monitor", str(d), "--plain", "--width", "90", "--marginal"]) == 0
    assert "═" in capsys.readouterr().out
    assert {k: v for k, v in _snapshot(d).items() if not k.startswith("state.sqlite-")} == \
           {k: v for k, v in before.items() if not k.startswith("state.sqlite-")}


def test_monitor_cli_errors(tmp_path):
    with pytest.raises(SystemExit):
        main(["campaign", "monitor", str(tmp_path / "nope"), "--once"])
    with pytest.raises(SystemExit):
        main(["campaign", "monitor", str(tmp_path), "--once"])


# ----------------------------------------------------------------- layout and UI model
@pytest.mark.parametrize("cols, rows", [(80, 25), (120, 40), (200, 60), (64, 20)])
def test_layout_fits_and_does_not_overlap(cols, rows):
    lay = compute_layout(cols, rows)
    assert lay is not None and set(lay) == set(WINDOWS)
    cells = {}
    for name, r in lay.items():
        assert r.y >= 1 and r.x >= 0 and r.y + r.h + 1 <= rows - 1 and r.x + r.w + 2 <= cols
        for y in range(r.y, r.y + r.h + 1):              # window plus its shadow
            for x in range(r.x, r.x + r.w + 2):
                assert (y, x) not in cells, (name, cells.get((y, x)))
                cells[(y, x)] = name
    z = compute_layout(cols, rows, zoom="log")
    assert z["_zoom"].w == cols - 2


def test_layout_too_small():
    assert compute_layout(50, 30) is None and compute_layout(100, 12) is None


@pytest.mark.parametrize("cols, rows, ascii_only", [(80, 25, False), (120, 40, True), (200, 60, False),
                                                    (40, 10, False)])
def test_app_draws_at_several_sizes(camp, cols, rows, ascii_only):
    _, mon, _ = camp
    app = App(mon, size=(cols, rows), ascii_only=ascii_only)
    cv = app.draw()
    text = cv.text().splitlines()
    assert len(cv.ch) == rows and all(len(r) == cols for r in cv.ch)
    if cols >= 64:
        assert "File" in text[0] and "Alt-X" in text[-1] or "F10" in text[-1]
        assert ("╔" in cv.text()) != ascii_only and "Runner" in cv.text() and "Results" in cv.text()
        assert any(s == "shadow" for row in cv.st for s in row)
    else:
        assert "too small" in cv.text()


def test_app_keys_menus_dialogs_and_stop(camp):
    d, mon, _ = camp
    app = App(mon, size=(120, 40))
    app.draw()
    app.handle(F(10))                                  # F10 opens the File menu directly
    assert app.menu == 1 and app.menu_open
    app.handle("\x1b")                                 # Esc closes the drop-down, the bar stays
    assert app.menu == 1 and not app.menu_open
    app.handle(KEY_RIGHT)
    app.handle(KEY_DOWN)
    assert app.menu == 2 and app.menu_open
    app.handle("\x1b")
    app.handle("\x1b")
    assert app.menu is None
    app.handle(("alt", "h"))
    assert app.menu == 5 and app.menu_open
    app.handle("k")                                    # Help > Keys
    assert app.dialogs and app.dialogs[-1].title == "Help"
    assert "F10" in app.draw().text()
    app.handle("\x1b")
    app.handle(F(3))
    assert app.focused == "results"
    app.draw()
    app.handle("\n")                                   # details of the selected candidate
    assert app.dialogs and "csq n=2" in app.dialogs[-1].title
    app.handle("\n")                                   # Verify (focused button)
    for _ in range(200):
        if app.take_verify_done():
            break
        time.sleep(0.02)
    assert "VALID" in app.draw().text()
    app.handle("\x1b")
    app.handle("m")
    app.handle("s")
    assert app.sort == "time" and app.show_marginal
    app.handle("\t")
    assert app.focused == "log"
    app.handle("f")
    assert not app.follow
    app.handle("z")
    assert app.zoom == "log"
    app.draw()
    app.handle("z")
    # Run > Stop campaign: Cancel first (default button), then OK
    app.handle(("alt", "u"))
    app.handle("s")
    assert app.dialogs[-1].title == "Stop campaign" and app.dialogs[-1].focus == 1
    app.handle("\n")
    assert not (d / "STOP").exists() and not app.dialogs
    app.do("stop")
    app.handle("o")
    assert (d / "STOP").exists() and mon.runner.state == "STOPPING"
    app.do("stop")                                     # second request only informs
    assert "already" in text_of(app.dialogs[-1].body()[0])
    app.handle("\x1b")
    app.handle(("alt", "x"))
    assert app.quit


# ----------------------------------------------------------------- key decoding
def _dec(seq):
    """Decode a whole input sequence the way ``_read_key`` does (first char, then pending ones)."""
    items = list(seq)
    out = []
    while items:
        k = items.pop(0)
        out.append(decode_key(k, lambda: items.pop(0) if items else None))
    return out


@pytest.mark.parametrize("seq, want", [
    ("\x1b[21~", [F(10)]), ("\x1b[20~", [F(9)]), ("\x1b[14~", [F(4)]), ("\x1bOS", [F(4)]), ("\x1b[15~", [F(5)]),
    ("\x1b[[A", [F(1)]), ("\x1bf", [("alt", "f")]), ("\x1bX", [("alt", "X")]), ("\x1b", ["\x1b"]),
    ("\x1b\x1b", ["\x1b"]), ("\x1b[", [("alt", "[")]), ("\x1b[I", [("focus", True)]),
    ("\x1b[O", [("focus", False)]), ("\x1b[A", [KEY_UP]), ("\x1b[99~", [None]),
    (chr(0x80 | ord("f")), [("alt", "f")]), (chr(0x80 | ord("x")), [("alt", "x")]),
    ("q", ["q"]), (".", ["."]), ("[", ["["]), ("\x1bfq", [("alt", "f"), "q"]),
])
def test_decode_key(seq, want):
    assert _dec(seq) == want


def test_decode_key_passes_curses_codes():
    assert decode_key(F(10), lambda: None) == F(10)
    assert decode_key("\x1b", lambda: F(3)) == F(3)          # Alt+F3 sent as ESC + decoded key


def test_menu_reachable_by_every_route(camp):
    _, mon, _ = camp
    for key in (F(9), F(10), ".", "`", ("alt", "f")):
        app = App(mon, size=(120, 40))
        app.draw()
        app.handle(key)
        assert app.menu == 1 and app.menu_open, key
        assert "Refresh now" in app.draw().text() and "Exit" in app.draw().text()
        app.handle("x")                                 # File > Exit
        assert app.quit, key
    app = App(mon, size=(120, 40))
    app.draw()
    app.handle("\x1b")                                  # Esc alone, then a letter = Alt+letter
    assert "Esc: then" in app.draw().text().splitlines()[-1]
    app.handle("v")
    assert app.menu == 2 and app.menu_open
    app.handle("s")                                     # View > Simulation (zoomed: window is small)
    assert app.focused == "sim" and app.zoom == "sim"
    status = app.draw().text().splitlines()[-1]
    assert "F9/F10" in status and "Menu" in status and "F4" in status and "F5" in status
    app.handle(F(5))
    assert app.zoom is None
    app.handle(F(5))
    assert app.zoom == "sim"


def test_help_mentions_f10_workaround(camp):
    _, mon, _ = camp
    app = App(mon, size=(120, 40))
    app.handle(F(1))
    text = app.draw().text()
    assert "F9" in text and "menu accelerator key" in text and "GNOME" in text


# ----------------------------------------------------------------- simulation window
def test_braille_code_points():
    bits = {(0, 0): 0x01, (1, 0): 0x02, (2, 0): 0x04, (0, 1): 0x08, (1, 1): 0x10, (2, 1): 0x20,
            (3, 0): 0x40, (3, 1): 0x80}
    for (i, j), bit in bits.items():
        m = np.zeros((4, 2), bool)
        m[i, j] = True
        assert braille_rows(m) == [chr(0x2800 + bit)]
    assert braille_rows(np.ones((4, 2), bool)) == ["\u28ff"]
    assert braille_rows(np.zeros((4, 4), bool)) == ["  "]
    m = np.zeros((8, 4), bool)
    m[4, 3] = True                                      # second cell row, second column, dot 4
    assert braille_rows(m) == ["  ", " " + chr(0x2808)]
    a = np.array([[1, 0, 1, 0], [0, 1, 1, 0]], bool)
    assert ascii_rows(a) == ["'.: "]


@pytest.mark.parametrize("spec", [
    {"type": "square"}, {"type": "rectangle", "width": 1, "height": 0.3}, {"type": "regular_polygon", "k": 5},
    {"type": "regular_polygon", "k": 6}, {"type": "regular_polygon", "k": 9}, {"type": "regular_polygon", "k": 12},
    {"type": "circle"}, {"type": "semicircle"}, {"type": "quadrant"}, {"type": "right_isosceles_triangle"}])
@pytest.mark.parametrize("ascii_only", [False, True])
def test_container_outline(spec, ascii_only):
    c = make_container(**spec)
    lo, hi = container_bbox(c)
    r = Raster(40, 12, ascii_only, lo, hi)
    m = r.outline(c)
    ys, xs = np.nonzero(m)
    assert len(xs) > 20
    P = np.stack([lo[0] + (xs - r.ox) / r.s, hi[1] - (ys - r.oy) / r.s], axis=1)
    assert np.all(np.abs(c.clearance(P)) <= 1.5 / r.s)          # every outline pixel is on the boundary
    w, h = xs.max() - xs.min() + 1, ys.max() - ys.min() + 1     # square pixels: aspect ratio kept
    ratio = (hi[0] - lo[0]) / (hi[1] - lo[1])
    assert abs(w / h - ratio) <= 0.25 * ratio + 2 / min(w, h)
    assert xs.min() == 0 or ys.min() == 0                       # fills the limiting axis
    rows = (ascii_rows if ascii_only else braille_rows)(m)
    assert len(rows) == 12 and all(len(x) == 40 for x in rows)


def test_container_bbox_matches_spec():
    lo, hi = container_bbox(make_container("semicircle"))
    assert np.allclose(lo, [-1, 0], atol=1e-2) and np.allclose(hi, [1, 1], atol=1e-2)
    lo, hi = container_bbox(make_container("rectangle", width=1, height=0.3))
    assert np.allclose(lo, [-0.5, -0.15]) and np.allclose(hi, [0.5, 0.15])


def _square_grid(k=4):
    r = 0.5 / k
    g = (np.arange(k) + 0.5) / k - 0.5
    return np.array([[x, y] for x in g for y in g]), r


def test_replay_frames():
    c = make_container("square")
    Xb, rb = _square_grid(4)
    pc, wc, rat = contacts(c, Xb, rb)
    assert pc == 24 and wc == 12 and not rat.any()
    rp = Replay(c, Xb, rb, seed=3)
    f0 = rp.frame(0.0)
    assert f0.phase == 0 and f0.r < 0.6 * rb and f0.overlap_pairs > 0 and f0.overlap_max > 0
    assert not np.allclose(f0.X, Xb)
    mid = rp.frame(PHASES[0][2] + PHASES[1][2] / 2)
    assert mid.phase == 1 and f0.r < mid.r < rb
    last = rp.frame(CYCLE - 1e-6)
    assert last.phase == len(PHASES) - 1 and last.r == rb and np.array_equal(last.X, Xb)
    assert pair_overlaps(last.X, last.r)[0] == 0
    polish = rp.frame(sum(p[2] for p in PHASES[:3]) + 0.1)
    assert polish.phase == 3 and np.array_equal(polish.X, Xb)
    hop = rp.frame(sum(p[2] for p in PHASES[:2]) + 0.01)
    assert hop.phase == 2 and hop.hop is not None


def test_inflight_units_and_sim_targets(camp):
    d, mon, _ = camp
    assert [(g["tbl"], g["n"], g["units"], g["starts"]) for g in mon.inflight_targets()] == [("csq", 6, 1, 5)]
    st = State(d / "state.sqlite")
    st.allocate_unit("csq", 2, 3)
    st.allocate_unit("csq", 6, 4)
    st.close()
    before = _snapshot(d)
    mon.refresh(force=True)
    g = {(x["tbl"], x["n"]): x for x in mon.inflight_targets()}
    assert g[("csq", 6)]["units"] == 2 and g[("csq", 6)]["starts"] == 9 and g[("csq", 2)]["units"] == 1
    ts = sim_targets(mon)
    assert [(t.tbl, t.n) for t in ts] == [("csq", 6), ("csq", 2)] and ts[0].source == "in flight"
    p = SimPlayer(d, fps=8)
    p.set_targets(ts)
    p.clock = 0.4
    text = "\n".join(text_of(x) for x in p.lines(mon, 50, 20, False))
    assert "csq n=6" in text and "no best configuration" in text
    p.step(1)
    assert p.current.n == 2
    p.clock = p.cycle_start + CYCLE - 0.5                # final picture of the real best file
    text = "\n".join(text_of(x) for x in p.lines(mon, 50, 20, False))
    assert "illustrative replay" in text and "csq n=2" in text and "contacts" in text and "0.2928932188" in text
    assert any(0x2800 < ord(ch) <= 0x28ff for ch in text)
    p.advance(1.0)                                       # cycle over: next target, new random start
    assert p.current.n == 6
    assert {k: v for k, v in _snapshot(d).items() if not k.startswith("state.sqlite-")} == \
           {k: v for k, v in before.items() if not k.startswith("state.sqlite-")}


def test_sim_targets_fall_back_to_latest_bests(tmp_path):
    d = make_campaign(tmp_path)
    st = State(d / "state.sqlite")
    for u in st.db.execute("SELECT id FROM units WHERE status = 'running'").fetchall():
        st.finish_unit(u[0], {"starts_done": 5, "radii": [0.1] * 5, "cpu_seconds": 1.0, "wall_seconds": 1.0,
                              "best_r": 0.1}, None, None)
    st.close()
    mon = CampaignMonitor(d, root=_fake_root(tmp_path), check_inhibit=False)
    mon.refresh(force=True)
    ts = sim_targets(mon)
    assert ts and all(t.source == "latest new best" for t in ts)
    assert {(t.tbl, t.n) for t in ts} >= {("csq", 2), ("cxx", 2)}
    mon.close()


def test_sim_window_animation_ticks(camp):
    d, mon, _ = camp
    st = State(d / "state.sqlite")
    st.allocate_unit("csq", 2, 3)                        # an in-flight target with a best file
    st.close()
    mon.refresh(force=True)
    app = App(mon, size=(200, 60), fps=8)
    app.draw()
    assert "Simulation" in app.draw().text()
    assert app.anim_fps() == 2.0                         # not focused: 2 fps
    app.handle("5")
    assert app.focused == "sim" and app.anim_fps() == 8.0
    app.handle(("focus", False))
    assert app.anim_fps() == 2.0
    app.handle(("focus", True))
    app.handle("p")
    assert app.sim.paused and app.anim_fps() == 0.0 and app.tick(1.0) == []
    app.handle("p")
    app.handle("]")
    app.draw()
    assert app.sim.current.n == 2
    rows = [r for _ in range(20) for r in app.tick(0.125)]
    assert rows and all(len("".join(t for t, _ in segs)) == app._layout["sim"].w - 2 for _, _, segs in rows)
    app.handle(F(9))
    assert app.anim_fps() == 0.0                         # menu open: animation stops
    app.handle("\x1b")
    app.handle("\x1b")
    app.handle("]")
    app.handle(KEY_LEFT)
    app0 = App(mon, size=(120, 40), fps=0)
    assert app0.anim_fps() == 0.0


def test_plain_snapshot_has_simulation(tmp_path, capsys):
    d = make_campaign(tmp_path)
    assert main(["campaign", "monitor", str(d), "--once", "--width", "90", "--ascii"]) == 0
    out = capsys.readouterr().out
    assert "Simulation" in out and "csq n=6" in out and out.isascii()


def test_replay_coincident_centres_no_warnings():
    """Regression: coincident centres used to give 0/0 in the repulsion step, printing
    numpy RuntimeWarnings on top of the TUI and dropping circles (NaN) from the picture."""
    import warnings
    c = make_container("square")
    Xb, rb = _square_grid(4)
    rp = Replay(c, Xb, rb, seed=3)
    rp.X0 = np.zeros_like(rp.X0)                      # every start centre on the same point
    rp.freq = np.zeros_like(rp.freq)                  # no wobble: they stay coincident
    rp.phase_w = np.zeros_like(rp.phase_w)
    rp._memo.clear()
    lo, hi = container_bbox(c)
    ras = Raster(40, 12, False, lo, hi)
    with warnings.catch_warnings():
        warnings.simplefilter("error")                 # any RuntimeWarning fails the test
        for t in [PHASES[0][2], PHASES[0][2] + 1e-9, *np.linspace(0, PHASES[0][2] + PHASES[1][2], 25)]:
            f = rp.frame(float(t))
            assert np.isfinite(f.X).all()
            ras.circles(f.X, f.r)
        ras.circles(np.array([[np.nan, 0.0], [0.1, 0.1]]), 0.05)   # NaN centres are skipped, no warning

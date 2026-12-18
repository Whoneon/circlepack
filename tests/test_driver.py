"""The search driver (circlepack.driver, ``circlepack search``) and its run directory in the monitor."""
import json
import os
import subprocess
import sys
import time
from argparse import Namespace
from pathlib import Path

import numpy as np
import pytest

from circlepack import cli
from circlepack.driver import (Driver, best_packing, export_best, key_file, make_refs, run_unit, split_key)
from circlepack.energy import feasible_radius
from circlepack.localsearch import container_for
from circlepack.monitor import SearchMonitor, open_monitor, request_stop, run_format, verify_candidate
from circlepack.monitor_view import plain_snapshot
from circlepack.search import lattice_start
from circlepack.verify import verify_exact

ROOT = Path(__file__).resolve().parents[1]


def _args(out, ref, kind="local", **kw):
    base = dict(kind=kind, out=str(out), ref=str(ref), tables=None, prio=None, wmin=1, wmax=1, reserve=0, unit=2.0,
                near=3e-4, nice=0, tmax=200.0)
    return Namespace(**{**base, **kw})


def _packing(table, n, seed=0):
    c = container_for(table)
    X, r = lattice_start(c, n, np.random.default_rng(seed))
    return c, X, feasible_radius(X, c)


def _result(key, value, X, mode="race", **kw):
    return dict(key=key, seed=1, mode=mode, count=10, wall=2.0, cpu=1.9, sols=[(value, np.asarray(X).tolist())], **kw)


@pytest.fixture
def run(tmp_path):
    """A run directory with three targets: one above its reference, one equal, one never visited."""
    cA, XA, rA = _packing("crc_500", 30)
    cB, XB, rB = _packing("ccq", 20)
    ref = tmp_path / "refs.json"
    ref.write_text(json.dumps({"crc_500:30": rA / 1.001, "ccq:20": rB, "crt:25": 0.07}))
    out = tmp_path / "run"
    d = Driver(_args(out, ref))
    d.accept(_result("crc_500:30", rA, XA))
    d.accept(_result("ccq:20", rB, XB))
    d.accept(dict(key="ccq:20", seed=2, mode="error", count=0, wall=0.1, cpu=0.1, sols=[], error="Traceback: boom"))
    d.report(1)
    d.heartbeat(2, ["crc_500:30", "crc_500:30"])
    d.res.close()
    d.lock.close()
    return out, ref, (rA, rB)


def test_keys():
    assert split_key("crc_700:330") == ("local", "crc_700", 330)
    assert split_key("150") == ("free", "crc_var", 150)
    assert split_key("01010:2") == ("edge", "01010", 2)
    assert key_file("crc_700:330") == "crc_700_n330.json" and key_file("150") == "150.json"


def test_reference_files(empty_cache):
    assert make_refs(None, (1, 50)) == {}                          # nothing downloaded: nothing invented
    with pytest.raises(LookupError, match="records fetch"):        # a table asked for by name must be there
        make_refs(["csq"], (1, 50))
    empty_cache.mkdir()
    (empty_cache / "csq.json").write_text(json.dumps({"code": "csq", "radii": {"2": "0.2928932188", "3": "0.2543330950",
                                                                              "300": "0.03"}}))
    assert make_refs(["csq"], (2, 3)) == {"csq:2": 0.2928932188, "csq:3": 0.254333095}
    assert set(make_refs(None, (201, 10**6))) == {"csq:300"}
    free = make_refs(n_range=(10, 14), free=True)
    assert list(free) == ["10", "11", "12", "13", "14"] and all(0.6 < v < 0.9069 for v in free.values())
    edge = make_refs(edge=True, rows=(3, 4), defects=(1, 2))
    assert set(edge) == {"010:1", "010:2", "101:1", "101:2", "0101:1", "0101:2"} and set(edge.values()) == {1.0}


def test_driver_files_and_resume(run):
    out, ref, (rA, rB) = run
    best = json.loads((out / "best" / "crc_500_n30.json").read_text())
    assert best["key"] == "crc_500:30" and best["value"] == rA and best["rel"] == pytest.approx(1e-3, rel=1e-6)
    assert len(json.loads((out / "elite" / "ccq_n20.json").read_text())["sols"]) == 1
    lines = [json.loads(x) for x in (out / "results.jsonl").read_text().splitlines()]
    assert [x["key"] for x in lines] == ["crc_500:30", "ccq:20", "ccq:20"] and "error" in lines[2]
    rep = (out / "REPORT.md").read_text()
    assert "above reference: **1**; equal: 1; below: 0" in rep and "| crc_500:30 |" in rep
    st = json.loads((out / "state.json").read_text())
    assert st["format"] == "circlepack-search/1" and st["pid"] == os.getpid() and st["targets"] == 3
    again = Driver(_args(out, ref))                               # resumes from the files
    assert again.units["ccq:20"] == 2 and again.elite["crc_500:30"][0][0] == rA
    assert again.pick({k: 0 for k in again.keys}, np.random.default_rng(0)) == "crt:25"    # the unvisited target first
    with pytest.raises(SystemExit):                               # the directory is locked by the driver above
        Driver(_args(out, ref))
    again.res.close()
    again.lock.close()
    with pytest.raises(SystemExit):
        Driver(_args(out, ref, tables="cxx"))


def test_export_writes_verifiable_solutions(run, tmp_path):
    out, _, (rA, _) = run
    rows = export_best(out, tmp_path / "sol")
    assert [r["key"] for r in rows] == ["crc_500:30"] and rows[0]["rel"] > 1e-9
    assert verify_exact(rows[0]["file"])[0]
    assert len(export_best(out, tmp_path / "all", above_only=False)) == 2
    assert cli.main(["search", "export", str(out), str(tmp_path / "cli"), "--all"]) == 0
    assert sorted(p.name for p in (tmp_path / "cli").iterdir()) == ["ccq_n20.json", "crc_500_n30.json"]


def test_free_and_edge_best_files():
    from circlepack.freerect import density, families, family_sites, normalize
    X = normalize(family_sites(families(12)[0]))
    name, c, C, r, value, meta = best_packing({"key": "12", "centers": X.tolist()})
    assert name == "crc_var_n12.json" and value == pytest.approx(density(X), rel=1e-9) and len(C) == len(X)
    assert feasible_radius(C, c) == r > 0
    assert best_packing({"key": "010:1", "centers": [[0.0, 0.0], [2.0, 0.0]]}) is None
    assert best_packing({"key": "12", "sols": [[value, X.tolist()]]})[0] == name       # an elite file


@pytest.mark.parametrize("kind,key,ref", [("local", "crc_500:30", 0.06), ("free", "12", 0.75), ("edge", "010:1", 1.0)])
def test_units_return_solutions(kind, key, ref):
    out = run_unit(kind, key, 3, ref, [], 1.5)
    assert out["mode"] != "error", out.get("error")
    assert out["key"] == key and out["sols"] and out["count"] >= 0 and out["cpu"] > 0
    if kind == "local":
        r, X = out["sols"][0]
        assert feasible_radius(np.array(X), container_for("crc_500")) == pytest.approx(r, rel=1e-12)


def test_search_monitor_reads_the_run(run):
    out, ref, (rA, rB) = run
    assert run_format(out) == "search" and run_format(out.parent) is None
    before = {p: p.stat().st_mtime_ns for p in out.rglob("*") if p.is_file()}
    mon = open_monitor(out, check_inhibit=False)
    assert isinstance(mon, SearchMonitor)
    mon.refresh(force=True)
    S = mon.summary
    assert (S["kind"], S["targets"], S["visited"], S["units"], S["errors"]) == ("local", 3, 2, 3, 1)
    assert (S["above"], S["equal"], S["below"], S["unsolved"]) == (1, 1, 0, 1)
    assert mon.runner.state == "RUNNING" and mon.runner.pid == os.getpid() and mon.runner.target_workers == 2
    assert mon.inflight == {("crc_500", 30): 2} and mon.inflight_targets()[0]["units"] == 2
    (c,) = mon.candidates()
    assert (c.tbl, c.n, c.r, c.file) == ("crc_500", 30, rA, "best/crc_500_n30.json") and not c.weak
    assert verify_candidate(c.path)["ok"]
    assert mon.last_hour[0] == 3 and sum(mon.hourly) == 3
    text = plain_snapshot(mon, width=100, ascii_only=True)
    for word in ("local search", "above 1", "equal 1", "crc_500", "reference", "Simulation"):
        assert word in text, word
    assert {p: p.stat().st_mtime_ns for p in out.rglob("*") if p.is_file()} == before       # read-only
    request_stop(out)
    mon.refresh()
    assert mon.runner.state == "STOPPING" and (out / "STOP").exists()


def test_search_monitor_without_state_file(run):
    """A run of an older driver: no state.json; references and unvisited targets from ref.json if it is there."""
    out, ref, _ = run
    (out / "state.json").unlink()
    (out / "pid").write_text("999999999")
    (out / "search.log").write_text("2026-12-18 10:00:00 start local: 3 targets, 0 units done, pid 1\n"
                                    "2026-12-18 10:00:09 crc_500:30 race NEW BEST 0.05 rel +1.00e-03 [CANDIDATE]\n"
                                    "2026-12-18 10:05:00 stopped cleanly\n")
    mon = open_monitor(out, check_inhibit=False)
    mon.refresh(force=True)
    assert mon.runner.state == "STOPPED" and mon.summary["targets"] == 2          # only what the files show
    assert [cat for cat, _ in mon.log.lines] == ["info", "candidate", "info"]
    (out / "ref.json").write_text(ref.read_text())
    mon.refresh(force=True)
    assert mon.summary["targets"] == 3 and mon.summary["unsolved"] == 1
    assert cli.main(["campaign", "monitor", str(out), "--once", "--ascii", "--width", "90"]) == 0


def test_cli_refs(tmp_path, capsys, empty_cache):
    f = tmp_path / "free.json"
    assert cli.main(["search", "refs", str(f), "--free", "--n", "10-12"]) == 0
    assert list(json.loads(f.read_text())) == ["10", "11", "12"]
    with pytest.raises(SystemExit, match="records fetch"):
        cli.main(["search", "refs", str(tmp_path / "x.json"), "--tables", "csq", "--n", "2-9"])


def test_driver_end_to_end(tmp_path):
    """The real thing for a few seconds: one worker, 2 s units, stopped with the STOP file."""
    c, X, r = _packing("crc_500", 30)
    ref = tmp_path / "refs.json"
    ref.write_text(json.dumps({"crc_500:30": r, "crc_500:31": r}))
    out = tmp_path / "run"
    env = dict(os.environ, PYTHONPATH=str(ROOT))
    p = subprocess.Popen([sys.executable, str(ROOT / "scripts" / "search_driver.py"), "local", str(out), "--ref", str(ref),
                          "--workers", "1:1", "--unit", "2", "--nice", "0"], env=env, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, text=True)
    try:
        t0 = time.time()
        while not (out / "results.jsonl").is_file() or not (out / "results.jsonl").read_text().strip():
            assert p.poll() is None and time.time() - t0 < 90, "no unit finished"
            time.sleep(0.5)
        (out / "STOP").write_text("test\n")
        log, _ = p.communicate(timeout=90)
    finally:
        if p.poll() is None:
            p.kill()
    assert p.returncode == 0 and "stopped cleanly" in log and "start local: 2 targets" in log
    st = json.loads((out / "state.json").read_text())
    assert st["pid"] is None and st["kind"] == "local"
    mon = open_monitor(out, check_inhibit=False)
    mon.refresh(force=True)
    assert mon.runner.state == "STOPPED" and mon.summary["units"] >= 1 and mon.summary["targets"] == 2

#!/usr/bin/env python3
"""Run seeded units (circlepack.seeds.search, or the engine race of circlepack.seedrace with --fn race_*) on
chosen cells and keep what beats the reference.

    python scripts/seed_hunt.py --ref refs.json --keys crc_700:330,crt:216 [--seconds 60] [--seeds 2] [--workers 3]
    python scripts/seed_hunt.py --ref refs.json --zigzag zigzag.json --missing 1:3 [--limit 40]
    python scripts/seed_hunt.py --ref refs.json --prio prio.json --top 30 [--tables ccq,crt]
    python scripts/seed_hunt.py --ref refs.json --chain --library found   (n -> n + 1 from our own solutions)

``refs.json``: ``{"table:n": radius}`` (``circlepack search refs``); ``zigzag.json``: output of
``scripts/zigzag_scan.py scan``; ``prio.json``: ``{"table:n": weight}``.

Every result is appended to ``--out`` (JSON lines); a solution above the reference is saved in ``found/`` with
circlepack.solution.save_solution and checked with the exact verifier.
"""
from __future__ import annotations

import argparse, json, os, sys, time
from multiprocessing import get_context

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from _refs import add_ref_argument, load_refs  # noqa: E402

REFS = load_refs()                                      # $CIRCLEPACK_REFS in the workers; --ref sets it


def job(a):
    key, seed, T, found, fn, libdir = a
    from circlepack.energy import feasible_radius
    from circlepack.localsearch import container_for
    from circlepack.seeds import search
    from circlepack.solution import save_solution
    from circlepack.verify import verify_exact
    t, n = key.split(":")
    n = int(n)
    c0 = time.process_time()
    if fn == "baseline":
        from circlepack.seeds import baseline_search
        X, info = baseline_search(t, n, seed, REFS[key], T)
    elif fn.startswith("race_"):                            # the compiled engine's race, arms = lattice | seeds | mixed
        from circlepack.seedrace import race
        X, info = race(t, n, seed, REFS[key], T, starts=fn[5:], save_dir=None)
        info = dict(info, seed=info["winner"], seed_energy=info["best_start_energy"], ratchets=info["raised"])
    else:
        lib = []
        if libdir:                                          # our packings of n - 1, n, n + 1 as extra seeds
            import glob
            from circlepack.solution import load_solution
            for m in (n - 1, n, n + 1):
                for f in sorted(glob.glob(os.path.join(libdir, f"{t}_n{m}_*.json")))[:2]:
                    lib.append((load_solution(f)[1], None))
        X, info = search(t, n, seed, REFS[key], T, library=lib or None)
    c = container_for(t)
    r = feasible_radius(X, c)
    out = dict(key=key, seed=seed, fn=fn, r=r, ref=REFS[key], rel=r / REFS[key] - 1, cpu=time.process_time() - c0,
               seed_name=info["seed"], seed_energy=info["seed_energy"], ratchets=info["ratchets"], keep=info["keep"])
    if out["rel"] > 1e-9:
        path = os.path.join(found, f"{t}_n{n}_s{seed}.json")
        save_solution(path, c, X, r, meta=dict(generator="circlepack scripts/seed_hunt.py", table=t, reference=REFS[key],
                                               seed=seed, start=info["seed"]))
        ok, _ = verify_exact(path)
        out.update(file=path, verified=bool(ok))
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--keys"); ap.add_argument("--zigzag"); ap.add_argument("--missing", default="1:3")
    ap.add_argument("--prio"); ap.add_argument("--top", type=int, default=30); ap.add_argument("--tables")
    ap.add_argument("--limit", type=int, default=10**9); ap.add_argument("--skip", type=int, default=0)
    ap.add_argument("--seconds", type=float, default=60); ap.add_argument("--seeds", type=int, default=1)
    ap.add_argument("--first-seed", type=int, default=100); ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--fn", default="seeds", choices=["seeds", "baseline", "race_lattice", "race_seeds", "race_mixed"])
    ap.add_argument("--found", default="found"); ap.add_argument("--out", default="hunt.jsonl")
    add_ref_argument(ap)
    ap.add_argument("--library", help="directory of our solutions: those of n - 1, n, n + 1 are converted into seeds")
    ap.add_argument("--chain", action="store_true",
                    help="targets = cells n + 1 next to a solution of --library whose radius exceeds the reference of n + 1")
    a = ap.parse_args()
    REFS.update(load_refs(a.ref))
    if a.chain:
        import glob, re
        best = {}
        for f in glob.glob(os.path.join(a.library, "*.json")):
            m = re.match(r"(.+)_n(\d+)_", os.path.basename(f))
            r = json.load(open(f))["r"]
            best[m.group(1), int(m.group(2))] = max(r, best.get((m.group(1), int(m.group(2))), 0.0))
        keys = sorted(f"{t}:{n + 1}" for (t, n), r in best.items()
                      if f"{t}:{n + 1}" in REFS and r > REFS[f"{t}:{n + 1}"] and best.get((t, n + 1), 0.0) <= REFS[f"{t}:{n + 1}"])
    elif a.keys:
        keys = a.keys.split(",")
    elif a.zigzag:
        lo, hi = (int(x) for x in a.missing.split(":"))
        Z = json.load(open(a.zigzag))
        keys = [k for k, v in sorted(Z.items(), key=lambda t: (t[1]["missing"], t[0])) if lo <= v["missing"] <= hi]
    else:
        P = json.load(open(a.prio))
        keys = [k for k, _ in sorted(P.items(), key=lambda t: -t[1])]
    if a.tables:
        keys = [k for k in keys if k.split(":")[0] in a.tables.split(",")]
    keys = keys[a.skip:a.skip + min(a.limit, a.top if a.prio and not a.keys else a.limit)]
    os.makedirs(a.found, exist_ok=True)
    J = [(k, s, a.seconds, a.found, a.fn, a.library) for s in range(a.first_seed, a.first_seed + a.seeds) for k in keys]
    print(f"{len(keys)} cells, {len(J)} units of {a.seconds:.0f} s on {a.workers} workers", flush=True)
    beats = set()
    with get_context("spawn").Pool(a.workers) as pool, open(a.out, "a", buffering=1) as fh:
        for r in pool.imap_unordered(job, J, chunksize=1):
            fh.write(json.dumps(r, default=float) + "\n")
            tag = ""
            if r["rel"] > 1e-9:
                beats.add(r["key"])
                tag = f"  BEATS, exact verifier {'ok' if r['verified'] else 'FAILED'}"
            print(f"{r['key']:12s} seed {r['seed']:3d} {r['seed_name']:24s} E0 {r['seed_energy']:.1e} rel {r['rel']:+.2e} "
                  f"ratchets {r['ratchets']}{tag}", flush=True)
    print(f"cells beaten: {len(beats)}/{len(keys)}")

#!/usr/bin/env python3
"""Screen every cell by the overlap energy of its best constructive seed at the reference radius.

    python scripts/seed_screen.py --ref refs.json [--workers 3] [--out seed_screen.json] [--tables ...] [--rounds 1]
    python scripts/seed_screen.py --ref refs.json --harvest [--out ...] [--rounds ...]   (same --rounds as the screen)
    python scripts/seed_screen.py --ref refs.json --rounds 2 --skip seed_screen.json --out seed_screen2.json

``refs.json``: ``{"table:n": radius}``, e.g. from ``circlepack search refs``. Needs the compiled engine.
For each (table, n) of the reference file: the seeds of circlepack.seedrace.raw_seeds at
r_t = ref (1 + 1e-4), relaxed with the compiled engine (about a second per cell). The energy of the best one
is the strongest predictor we have of whether a unit beats the record (measured: Spearman -0.87 with the
final gap; 22 of 26 units with energy < 1e-4 beat the reference, 5 of 54 above). Energy below 1e-10 means the
seed alone is already a packing above the reference: ``--harvest`` polishes and saves those (no search at all).
"""
from __future__ import annotations

import argparse, json, os, sys
from multiprocessing import get_context

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from _refs import add_ref_argument, load_refs  # noqa: E402

REFS = load_refs()                                      # $CIRCLEPACK_REFS in the workers; --ref sets it


def harvest(a):
    """Turn a cell whose best seed relaxes to energy 0 into a polished, verified solution file."""
    key, rounds, found = a
    import zlib
    import numpy as np
    from circlepack import cengine as ce
    from circlepack.energy import feasible_radius
    from circlepack.localsearch import _polish, container_for
    from circlepack.seedrace import raw_seeds
    from circlepack.solution import save_solution
    from circlepack.verify import verify_exact
    t, n = key.split(":")
    n = int(n)
    c = container_for(t)
    rt = REFS[key] * (1 + 1e-4)
    rng = np.random.default_rng(zlib.crc32(key.encode()))          # the same seeds as in the screen
    best = (np.inf, "", None)
    for _ in range(rounds):
        for name, X0 in raw_seeds(c, n, rt, rng):
            Y, e = ce.relax_c(X0, rt, c, maxiter=300)
            if e > 1e-13 and e < 1e-3:
                Y, e = ce.relax_c(Y, rt, c, maxiter=3000)
            if e < best[0]:
                best = (e, name, Y)
    if best[0] > 1e-10:
        return key, None
    X, r = _polish(best[2], c)
    r = feasible_radius(X, c)
    if r <= REFS[key] * (1 + 1e-9):
        return key, None
    path = os.path.join(found, f"{t}_n{n}_seedonly{rounds if rounds > 1 else ''}.json")
    save_solution(path, c, X, r, meta=dict(generator="circlepack scripts/seed_screen.py --harvest (no search)", table=t,
                                           reference=REFS[key], start=best[1]))
    ok, _ = verify_exact(path)
    return key, dict(r=r, rel=r / REFS[key] - 1, seed=best[1], verified=bool(ok), file=path)


def cell(a):
    key, rounds = a
    import zlib
    import numpy as np
    from circlepack import cengine as ce
    from circlepack.localsearch import container_for
    from circlepack.seedrace import raw_seeds
    t, n = key.split(":")
    n = int(n)
    c = container_for(t)
    rt = REFS[key] * (1 + 1e-4)
    rng = np.random.default_rng(zlib.crc32(key.encode()))
    S = []
    for _ in range(rounds):
        for name, X0 in raw_seeds(c, n, rt, rng):
            Y, e = ce.relax_c(X0, rt, c, maxiter=300)
            S.append((e, name, Y))
    S.sort(key=lambda s: s[0])
    out = []
    for e, name, Y in S[:4]:                               # the leaders are relaxed to the end
        if e > 1e-13:
            Y, e = ce.relax_c(Y, rt, c, maxiter=3000)
        out.append((float(e), name))
    out.sort()
    return key, dict(energy=out[0][0], seed=out[0][1], second=out[1][0] if len(out) > 1 else None, n_seeds=len(S))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="seed_screen.json"); ap.add_argument("--workers", type=int, default=3)
    add_ref_argument(ap)
    ap.add_argument("--tables"); ap.add_argument("--rounds", type=int, default=1)
    ap.add_argument("--harvest", action="store_true",
                    help="read --out and write the cells with energy 0 as polished, exact-verified solutions in --found")
    ap.add_argument("--found", default="found")
    ap.add_argument("--skip", help="an earlier screen: its cells with energy 0 are left out (more rounds for the others)")
    a = ap.parse_args()
    REFS.update(load_refs(a.ref))
    done = set()
    if a.skip:
        done = {k for k, v in json.load(open(a.skip)).items() if v["energy"] <= 1e-10}
    if a.harvest:
        S = json.load(open(a.out))
        todo = sorted(k for k, v in S.items() if v["energy"] <= 1e-10 and k not in done)
        os.makedirs(a.found, exist_ok=True)
        with get_context("spawn").Pool(a.workers) as pool:
            H = dict(pool.imap_unordered(harvest, [(k, a.rounds, a.found) for k in todo], chunksize=2))
        good = {k: v for k, v in H.items() if v and v["verified"]}
        json.dump(H, open(a.out.replace("screen", "harvest") if "screen" in a.out else a.out + ".harvest", "w"), indent=0)
        import numpy as np
        g = np.array([v["rel"] for v in good.values()])
        print(f"{len(todo)} cells with seed energy 0; {len(good)} polished solutions above the reference pass the exact check; "
              f"gain median {np.median(g):.2e}, max {g.max():.2e}")
        for k, v in sorted(good.items(), key=lambda t: -t[1]["rel"])[:40]:
            print(f"  {k:12s} rel {v['rel']:+.2e}  {v['seed']}")
        sys.exit(0)
    keys = sorted(k for k in REFS if (not a.tables or k.split(":")[0] in a.tables.split(",")) and k not in done)
    with get_context("spawn").Pool(a.workers) as pool:
        R = dict(pool.imap_unordered(cell, [(k, a.rounds) for k in keys], chunksize=8))
    json.dump(R, open(a.out, "w"), indent=0)
    import numpy as np
    e = np.array([v["energy"] for v in R.values()])
    print(f"{len(R)} cells; best-seed energy < 1e-10: {int((e < 1e-10).sum())}, < 1e-6: {int((e < 1e-6).sum())}, "
          f"< 1e-4: {int((e < 1e-4).sum())}, < 1e-3: {int((e < 1e-3).sum())}")
    for k, v in sorted(R.items(), key=lambda t: t[1]["energy"])[:30]:
        print(f"  {k:12s} E {v['energy']:.1e}  {v['seed']}")

#!/usr/bin/env python3
"""Records by arithmetic: the zig-zag glide-fault strip (circlepack/faults.py) against every rectangle record.

    python scripts/zigzag_scan.py scan  --ref refs.json [--workers 3] [--out zigzag.json]
    python scripts/zigzag_scan.py build --ref refs.json [--out zigzag.json] [--found found]

``refs.json``: ``{"table:n": radius}``, e.g. from ``circlepack search refs refs.json --tables crc_700,crc_800``.
``scan``: for every (crc_X00, n) of the reference file, the number of sites of the exact construction
at the reference radius, rows along x and along y: ``missing = n - sites``. ``missing <= 0`` is a packing
better than the reference without any search; small positive values are the best targets for the seeded
search (the seed is the construction plus ``missing`` circles).
``build``: for the cells with ``missing <= 0``, the largest radius of the construction, the surplus sites
removed, the sparse polish, and the exact verifier; solutions go to ``found/``.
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


def cell(key):
    from circlepack.faults import zigzag_best
    t, n = key.split(":")
    n, H, r = int(n), int(t[4:]) / 1000, REFS[key] * (1 + 1e-9)
    return key, n - len(zigzag_best(1.0, H, r, nx=8)), n - len(zigzag_best(H, 1.0, r, nx=8))


def build(key, found):
    import numpy as np
    from circlepack.containers import rectangle
    from circlepack.energy import feasible_radius
    from circlepack.faults import zigzag_best
    from circlepack.seeds import remove_sites
    from circlepack.slp import polish_slp
    from circlepack.solution import save_solution
    from circlepack.verify import verify_exact
    t, n = key.split(":")
    n, H, ref = int(n), int(t[4:]) / 1000, REFS[key]
    c = rectangle(1.0, H)
    best = None
    for o, (L, D) in enumerate(((1.0, H), (H, 1.0))):
        if len(zigzag_best(L, D, ref * (1 + 1e-9), nx=8)) < n:
            continue
        lo, hi = ref, ref * 1.02
        for _ in range(26):
            mid = 0.5 * (lo + hi)
            if len(zigzag_best(L, D, mid, nx=8)) >= n:
                lo = mid
            else:
                hi = mid
        P = zigzag_best(L, D, lo, nx=8)
        if o == 1:
            P = np.column_stack([-P[:, 1], P[:, 0]])
        if best is None or lo > best[0]:
            best = (lo, P, o)
    if best is None:
        return None
    r0, P, o = best
    X = remove_sites(P, len(P) - n, r0 * (1 - 1e-9), c, np.random.default_rng(0))
    rc = feasible_radius(X, c)
    p = polish_slp(X, c)
    path = os.path.join(found, f"{t}_n{n}_zigzag.json")
    save_solution(path, c, p.X, p.r, meta=dict(generator="circlepack scripts/zigzag_scan.py", table=t, reference=ref,
                                                 construction_radius=rc, orientation="xy"[o]))
    ok, _ = verify_exact(path)
    return dict(key=key, ref=ref, r_construction=rc, r_polished=p.r, rel_construction=rc / ref - 1,
                rel_polished=p.r / ref - 1, verified=bool(ok), file=path)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["scan", "build"])
    ap.add_argument("--out", default="zigzag.json")
    ap.add_argument("--found", default="found")
    ap.add_argument("--workers", type=int, default=3)
    add_ref_argument(ap)
    a = ap.parse_args()
    REFS.update(load_refs(a.ref))
    if a.mode == "scan":
        keys = sorted(k for k in REFS if k.startswith("crc_"))
        with get_context("spawn").Pool(a.workers) as pool:
            R = pool.map(cell, keys, chunksize=8)
        out = {k: dict(missing_x=int(mx), missing_y=int(my), missing=int(min(mx, my))) for k, mx, my in R}
        json.dump(out, open(a.out, "w"), indent=0)
        m = [v["missing"] for v in out.values()]
        print(f"{len(out)} cells; construction >= reference: {sum(x <= 0 for x in m)}; missing 1: {sum(x == 1 for x in m)}, "
              f"2: {sum(x == 2 for x in m)}, 3: {sum(x == 3 for x in m)}")
        for k, v in sorted(out.items(), key=lambda t: t[1]["missing"])[:40]:
            print("  ", k, v)
    else:
        S = json.load(open(a.out))
        os.makedirs(a.found, exist_ok=True)
        res = []
        for k, v in sorted(S.items()):
            if v["missing"] <= 0:
                r = build(k, a.found)
                if r:
                    res.append(r)
                    print(f"{k}: construction {r['r_construction']:.12f} ({r['rel_construction']:+.2e}), polished "
                          f"{r['r_polished']:.12f} ({r['rel_polished']:+.2e}), exact verifier: {r['verified']}")
        json.dump(res, open(os.path.join(os.path.dirname(a.out) or ".", "zigzag_records.json"), "w"), indent=1)
        print(len(res), "constructive solutions above the reference")

#!/usr/bin/env python3
"""Moves per second of the numpy local search and of the C engine from the same start.

  python scripts/engine_speed.py [--seconds 4] [--keys crt:216,ccq:220] [--ref refs.json]

Rows per target: localsearch.anneal (numpy/scipy), the C engine with the patch sizes of the numpy
code (same work per move), the C engine with its defaults, the same with FIRE. Single process, CPU
seconds. The target radius is 1.0001 times the reference of the cell: from ``--ref`` (JSON
``{"table:n": radius}``), else from the downloaded Packomania table (``circlepack records fetch``),
else 0.98 times the radius of the best of 12 cut lattices (a comparable, slightly easier state).
"""
import argparse, json, os, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ[v] = "1"
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))   # run from a checkout
import numpy as np
from circlepack import cengine as ce
from circlepack.localsearch import anneal, container_for


def reference(key, refs, c, n, rng):
    """Reference radius of a cell and where it comes from."""
    if key in refs:
        return float(refs[key]), "--ref"
    try:
        from circlepack.records import known_radius
        r = known_radius(key.split(":")[0], n)
        if r:
            return r, "records cache"
    except LookupError:
        pass
    return 0.98 * max(ce.fast_lattice(c, n, rng)[1] for _ in range(12)), "0.98 x best cut lattice"

PYLIKE = dict(mode="greedy", rh_lo=3, rh_hi=6, rm_lo=2.5, rm_hi=7, relax_every=20, lbfgs_m=12)

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--seconds", type=float, default=4.0)
    p.add_argument("--keys", default="crt:216,ccq:220,crc_300:245,crc_700:330")
    p.add_argument("--no-python", action="store_true")
    p.add_argument("--ref", help='JSON {"table:n": radius}')
    a = p.parse_args()
    REFS = json.load(open(a.ref)) if a.ref else {}
    print(f"compiled engine available: {ce.available()}")
    for key in a.keys.split(","):
        table, n = key.split(":"); n = int(n)
        c = container_for(table); rng = np.random.default_rng(1)
        ref, src = reference(key, REFS, c, n, rng)
        rt = ref * 1.0001
        print(f"{key}: target radius {rt:.10f} (reference: {src})")
        X0 = ce.lattice_seeds(c, n, rt, rng, 12)[0][1]
        t = time.process_time(); Y, E = ce.relax_c(X0, rt, c); tc = time.process_time() - t
        print(f"{key}: global relaxation in C {1e3 * tc:.1f} ms")
        if not a.no_python:
            from circlepack.localsearch import relax_all
            t = time.process_time(); relax_all(X0, rt, c); tp = time.process_time() - t
            t = time.process_time(); _, Ep, st = anneal(X0, rt, c, np.random.default_rng(0), a.seconds); tp2 = time.process_time() - t
            print(f"  numpy  : relax_all {1e3 * tp:.0f} ms ({tp / tc:.0f}x) | {st['tried'] / tp2:7.0f} moves/s  E {Ep:.2e}")
        for name, par in (("C, numpy-like patches", PYLIKE), ("C, defaults", {}), ("C, defaults, FIRE", dict(method="fire", local_iters=2000))):
            _, E, st = ce.anneal_c(X0, rt, c, 0, seconds=a.seconds, params=par)
            if st["tried"]:
                print(f"  {name:22s}: {st['tried'] / st['seconds']:7.0f} moves/s  E {E:.2e}  circles/move {st['sum_k'] / st['tried']:.0f}  "
                      f"iterations/move {st['iters'] / st['tried']:.0f}  evaluations/move {st['nfev'] / st['tried']:.0f}  "
                      f"list rebuilds/move {st['rebuilds'] / st['tried']:.1f}")

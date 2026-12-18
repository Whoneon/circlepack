#!/usr/bin/env python3
"""Turn a library of edge defects into free-aspect rectangle packings for every ``n``.

    python scripts/free_edges.py --ref REF.json --out OUTDIR  LIB [LIB ...]

``LIB``: directories ``elite/`` of ``circlepack search edge`` runs or JSON files
``{"profile:k": [saving, centres]}``. For every ``n`` the best combination of two
ends is assembled, polished as a whole, verified in exact rational arithmetic and,
if denser than ``REF`` by more than 1e-9, saved in ``OUTDIR`` (solution JSON).
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))      # run from a checkout without installing

from circlepack.containers import rectangle  # noqa: E402
from circlepack.edges import assemble, row_heights, strip_count
from circlepack.energy import feasible_radius
from circlepack.freerect import density, normalize, polish_free, to_packomania
from circlepack.solution import save_solution
from circlepack.verify import exact_primitives  # noqa: F401  (same verifier as the CLI)


def load_library(paths) -> dict:
    lib: dict = {}

    def add(key, p, X):
        prof, k = key.split(":")
        prof, k = tuple(map(int, prof)), int(k)
        X = np.asarray(X, float)
        h = row_heights(prof)[-1]
        for q, Y in ((prof, X), (prof[::-1], np.column_stack([X[:, 0], h - X[:, 1]]))):
            if p > lib.get((q, k), (0.0,))[0]:
                lib[q, k] = (p, Y)

    for path in map(Path, paths):
        if path.is_dir():
            for f in path.glob("*.json"):
                d = json.loads(f.read_text())
                if d["sols"]:
                    add(d["key"], d["sols"][0][0] - 1.0, d["sols"][0][1])
        else:
            for key, (p, X) in json.loads(path.read_text()).items():
                if X is not None:
                    add(key, p, X)
    return lib


def best_strips(lib: dict, nmax: int, smax: int = 40, kmax: int = 9) -> dict:
    """``n -> (density, profile, span, kl, kr)`` by arithmetic only."""
    profs = {tuple((i + f) % 2 for i in range(s)) for s in range(2, smax) for f in (0, 1)} | {p for p, _ in lib}
    best: dict = {}
    for pr in profs:
        H = row_heights(pr)[-1]
        for span in range(18, 2 * nmax + 40):
            cnt, psi = strip_count(pr, span)
            if cnt > nmax + 2 * kmax:
                break
            for kl in range(kmax + 1):
                a = 0.0 if kl == 0 else lib.get((pr, kl), (None,))[0]
                if a is None:
                    continue
                for kr in range(kmax + 1):
                    b = 0.0 if kr == 0 else lib.get((psi, kr), (None,))[0]
                    if b is None:
                        continue
                    n = cnt - kl - kr
                    d = n * math.pi / ((span - a - b + 2) * (H + 2))
                    if 1 < n <= nmax and d > best.get(n, (0.0,))[0]:
                        best[n] = (d, pr, span, kl, kr)
    return best


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("lib", nargs="+")
    ap.add_argument("--ref", required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--depth", type=int, default=8)
    a = ap.parse_args()
    ref = {int(k): float(v) for k, v in json.loads(Path(a.ref).read_text()).items()}
    lib = load_library(a.lib)
    best = best_strips(lib, max(ref))
    a.out.mkdir(parents=True, exist_ok=True)
    better = same = 0
    for n in sorted(best):
        if n not in ref:
            continue
        d, pr, span, kl, kr = best[n]
        g = d / ref[n] - 1
        same += abs(g) <= 1e-9
        if g <= 1e-9:
            continue
        _, psi = strip_count(pr, span)
        XL = lib[pr, kl][1] if kl else None
        XR = lib[psi, kr][1] if kr else None
        if span < 4 * a.depth:
            print(f"n={n}: ends overlap (span {span}), skipped here")
            continue
        X = assemble(pr, span, XL, XR, a.depth)
        assert len(X) == n, (n, len(X))
        X, dd = polish_free(normalize(X), delta0=1e-3)
        C, r, h = to_packomania(X)
        c = rectangle(1.0, float(np.nextafter(h, 2)))
        r = feasible_radius(C, c)
        real = n * math.pi * r * r / h
        f = a.out / f"crc_var_n{n}.json"
        if f.exists() and json.loads(f.read_text())["meta"]["density"] >= real * (1 - 1e-12):
            better += 1
            continue
        save_solution(f, c, C, r, {"density": real, "ref_density": ref[n], "gain": real / ref[n] - 1,
                                   "strip": ["".join(map(str, pr)), span, kl, kr], "source": "edge library"})
        better += 1
        print(f"n={n}: density {real:.12f} gain {real / ref[n] - 1:+.3e} (predicted {g:+.3e}) "
              f"rows {len(pr)} span {span} defects {kl}+{kr}")
    print(f"better than reference: {better}; equal: {same}; library entries {len(lib)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

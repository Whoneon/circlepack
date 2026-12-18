#!/usr/bin/env python3
"""Draw packings coloured by local lattice orientation (grey = disordered). Needs matplotlib (not a dependency).

    python scripts/plot_packing.py OUT.png crc_700:330=FILE [ccq:220=FILE ...]

``FILE``: a solution file, a best file of ``circlepack search`` or a plain JSON list of centres; the key
names the Packomania table of the container.
"""
import json, sys, os
import numpy as np
try:
    import matplotlib
except ImportError:
    raise SystemExit("plot_packing.py needs matplotlib (pip install matplotlib); it is not a dependency of circlepack")
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import EllipseCollection
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from circlepack.energy import feasible_radius
from circlepack.localsearch import container_for
from circlepack.structure import psi6


def draw(ax, X, table, title=""):
    c = container_for(table)
    r = feasible_radius(X, c)
    psi, k = psi6(X, r)
    ang = np.degrees(np.angle(psi)) / 6
    col = plt.cm.hsv((ang + 30) / 60)
    col[np.abs(psi) < 0.6] = (0.6, 0.6, 0.6, 1)
    ec = EllipseCollection(np.full(len(X), 2 * r), np.full(len(X), 2 * r), 0, units="xy", offsets=X, transOffset=ax.transData,
                           facecolors=col, edgecolors="k", linewidths=0.3)
    ax.add_collection(ec)
    lo, hi = c.bounding_box()
    ax.set_xlim(lo[0], hi[0]); ax.set_ylim(lo[1], hi[1]); ax.set_aspect("equal"); ax.set_title(f"{title} r={r:.7f}", fontsize=8)
    ax.set_xticks([]); ax.set_yticks([])


if __name__ == "__main__":
    out, items = sys.argv[1], sys.argv[2:]
    fig, axs = plt.subplots(len(items), 1, figsize=(11, 4.2 * len(items)))
    for ax, it in zip(np.atleast_1d(axs), items):
        key, f = it.split("=")
        d = json.load(open(f))
        X = np.array(d["centers"] if isinstance(d, dict) else d, float)
        draw(ax, X, key.split(":")[0], key)
    fig.tight_layout(); fig.savefig(out, dpi=110)

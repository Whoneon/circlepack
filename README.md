# circlepack

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25388498.svg)](https://doi.org/10.5281/zenodo.25388498)

**English** | [Italiano](README.it.md)

`circlepack` packs **n equal circles of maximal radius** into a **fixed convex
container** built from half-planes and disks (square, rectangles, regular and
arbitrary convex polygons, triangles, circle, quadrant, semicircle, lenses, ...).
It combines a soft-to-rigid penalty relaxation, basin hopping and a high-precision
local polish (dense SLSQP or a sparse sequential-LP polish on HiGHS), runs many
starts in parallel, and ships a stand-alone verifier that can check every
packing in **exact rational arithmetic**.

Since version 0.2.0 it also has a search built for **hundreds of circles**: a
fixed-radius local search with an optional compiled engine (about 100 times
the moves per second of the NumPy code), constructive seeds, a resumable
driver over many targets, rectangles of **free aspect ratio**, a 40-digit
refinement with an exact feasibility proof, and a terminal monitor.

## Features

- Any convex container that is an intersection of half-planes and disks; the
  common radius `r` is maximised while the container stays fixed (Packomania
  convention).
- Global phase: soft-to-rigid penalty continuation (L-BFGS-B, vectorised NumPy,
  Verlet neighbour lists), uniform and lattice-seeded starts.
- Basin hopping with *jiggle* and *relocate-to-hole* moves.
- Local polish reaching known optima to about 1e-15: dense SLSQP with analytic
  Jacobians (small n) and a sparse SLP polish with HiGHS (large n; n = 300 in
  about 0.5 s instead of about 30 s).
- Parallel multi-start driver (spawned workers, niced, capped).
- Large n ([docs/en/large-n.md](docs/en/large-n.md)): local search at a fixed
  target radius, in NumPy and in C (`circlepack/_engine.c`, built with gcc on
  first use, never at install time; NumPy fallback without a compiler);
  constructive seeds (strained lattices, zig-zag fault strips, shells);
  `circlepack search`, a resumable driver over many `(table, n)` targets.
- Rectangles of free aspect ratio (maximal density): hexagonal families with
  vacancies and a library of strip-end defects.
- `circlepack refine`: centres and radius to 40 digits from the contact graph,
  re-checked from the written file in exact arithmetic, as a `.pck` file.
- `circlepack campaign monitor`: a read-only terminal monitor for campaigns
  and search runs.
- Stand-alone, standard-library-only verifier with an exact rational mode.
- `circlepack records fetch` downloads the Packomania best-known radii (27
  tables) into a local cache on your machine; `bench` compares against them.
  The tables are not distributed with circlepack.
- A `Backend` seam for a future GPU global phase.

## Quick start

```bash
git clone https://github.com/Whoneon/circlepack.git circlepack && cd circlepack
python -m venv .venv && . .venv/bin/activate
pip install -e ".[test]"        # numpy, scipy (+ pytest)
pytest -q                        # 415 tests, about 75 s (record-dependent ones skip without the cache)
circlepack records fetch --tables square   # optional: download a record table (see below)

circlepack run --container square --n 10 --starts 8 --workers 4 --hops 10 --out results/sq10.json
circlepack verify results/sq10.json --exact
```

Real output of the two commands above (8 starts take 1.7 s on a desktop; the
`known ... hits` part appears once the square table has been fetched with
`circlepack records fetch --tables square`):

```text
circlepack 0.2.0: n = 10 in square 1, 8 starts
best r = 0.148204322565229  (seed 3)  known 0.148204322565000  gap -2.287e-13  hits 2/8
wrote results/sq10.json  [1.7s wall]

results/sq10.json
  n = 10  r = 0.14820432256522864
  min pair slack      = -5.551115e-17  (pair (2, 3))
  min container slack = 1.110223e-16
  float check (tol 1e-12): VALID
  exact check, r - 1e-12, primitives from spec (exact): VALID
```

(The Packomania csq table prints 12 decimals, so a gap of order 1e-13 is
rounding, not an improvement.) `python -m circlepack ...` is equivalent to the
`circlepack` console script. From Python:

```python
from circlepack import make_container, run_many, SearchConfig

if __name__ == "__main__":   # needed when workers > 1 (spawn start method)
    res = run_many(make_container("quadrant"), n=12, starts=16, workers=4, cfg=SearchConfig(hops=20))
    print(res.best.r, res.best.X)
```

Full CLI reference: [docs/en/cli.md](docs/en/cli.md).

### Long campaigns

`circlepack campaign {run,status,report,plan,monitor}` runs a resumable, load-adaptive
search over many `(Packomania table, n)` targets with SQLite state, atomic best
files, exact verification and comparison against Packomania (from the records
cache) and, optionally, Moki & Julio; `scripts/run_campaign.sh start|status|stop`
launches it detached with sleep inhibited. See [campaigns/README.md](campaigns/README.md).

### Monitor

`circlepack campaign monitor DIR` watches a run in a Turbo-Pascal-style
terminal UI (driver state, CPU temperature, progress bars, candidates with
weak/sealed flags and exact re-verification, coloured log, and a Simulation
window with an illustrative Braille replay that ends in the real best
configuration of a target in flight). `DIR` is a campaign directory
(`state.sqlite`) or a run directory of `circlepack search` (`results.jsonl`,
`best/`, `elite/`, `state.json`): the format is detected. It is strictly
read-only except for an explicit *Stop* that creates the `STOP` file. F9 or
F10 (or Alt+letter) opens the menus; if F10 opens your terminal's own menu,
use F9. `--once` prints a plain-text snapshot instead. See
[docs/en/cli.md](docs/en/cli.md#campaign-monitor).

```text
  ≡   File   View   Results   Run   Help                                                camp 10:54
╔═[■]═══════════ Runner ═════════1═[↑]═╗░░┌────────────────────── Campaign ────────────────────2─┐░░
║Driver     ● RUNNING  pid 4242        ║░░│Pri progress                      starts/budget   done│░░
║Campaign   camp, 0 s old              ║░░│P1  ▓▓▓▒░░░░░░░░░░░░░░░░░░░░░░░░░     34/300     11.3%│░░
║Heartbeat  20 s ago                   ║░░│P2  ▓▓▒░░░░░░░░░░░░░░░░░░░░░░░░░░     10/150      6.7%│░░
║Driver up  2.0 h                      ║░░│P3  ░░░░░░░░░░░░░░░░░░░░░░░░░░░░░      0/10       0.0%│░░
║Workers    target 4  running 2 (8 star║░░│Tot ▓▓▓▒░░░░░░░░░░░░░░░░░░░░░░░░░     44/460      9.6%│░░
║           last change 2 → 4 at 15:26 ║░░│▓ done ▒ in flight ░ left   P3 idle-only              │░░
║Load avg   3.50 2.25 1.00 /16         ║░░│Last hour  44 starts, 0.4 CPU-h/h (busy workers)      │░░
║MemAvail   8.0 GiB                    ║░░│Starts/h   ▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁█ max 44            │░░
║CPU temp   71.2°C k10temp Tctl        ║░░│           -24h                 now                   │░░
║Inhibit    sleep blocked by circlepack║░░│Remaining  ~3 worker-h of budget                      │░░
║Disk free  13.9 GiB (92.0%)           ║░░│ETA        ~47 min at 4.0 workers (budgets are upper b│░░
║State dir  /tmp/cpshot/runs/camp      ║░░│                                                      │░░
║Database   read-only, updated 10:54:54║░░│                                                      │░░
╚══════════════════════════════════════╝░░└──────────────────────────────────────────────────────┘░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
┌────────────────────── Results ─────────────────────3─┐░░┌───────────── Simulation ───────────5─┐░░
│Candidates 2  solid 1  weak 1  sealed 1  unsealed-soli│░░│csq n=2 [2/2]  final                  │░░
│[m] marginal hidden (0)  [s] sort gain  weak: abs gain│░░│r 0.292893 (100.0% of best)  contacts │░░
│table      n our r             rel.gain seal          │░░│               ⡏⠉⠉⡩⠋⠉⠙⢽               │░░
│csq        2 0.292893218813400  3.2e-04 SEALED        │░░│               ⡇⡠⠤⢇   ⣸               │░░
│cxx        2 0.292893218813400  1.4e-12 -       weak  │░░│               ⡏   ⢱⠒⠊⢸               │░░
│                                                      │░░│               ⣗⣄⣀⣠⣊⣀⣀⣸               │░░
│                                                      │░░│illustrative replay — real final best │░░
│                                                      │░░└──────────────────────────────────────┘░░
│                                                      │░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
│                                                      │░░┌──────────── Log (follow) ──────────4─┐░░
│                                                      │░░│10-16 15:27:00 unit 1 csq n=2: 10/10 s│░░
│                                                      │░░│10-16 15:28:00 unit 3 csq n=4: 20/20 s│░░
│                                                      │░░│10-16 15:29:00 unit 4 csq n=5: 10/10 s│░░
└──────────────────────────────────────────────────────┘░░└──────────────────────────────────────┘░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
 F1 Help  F9/F10 Menu  F4 Sim  F5 Zoom  F6 Next  Alt-X Exit  F2 Runner  F3 Results        follow 2s
```

## Large n: local search and the compiled engine

The pipeline above relaxes all circles after every move, and beyond a hundred
circles a start lands 0.1 to 1% below the best known radii. The second search
fixes a target radius just above the best known one and drives the overlap
energy to zero with *local* moves (a circle jumps into a hole, a patch is
melted and relaxed), each judged by the energy of its neighbourhood only.

```bash
circlepack engine                                   # is the compiled engine available? (`engine build` builds it)
circlepack records fetch --tables ccq,crc_700       # once: the published radii
circlepack search refs refs.json --tables ccq,crc_700 --n 201-400
mkdir -p runs/big
nohup circlepack search local runs/big --ref refs.json --workers 2:6 > runs/big/search.log 2>&1 &
circlepack campaign monitor runs/big                # watch (read-only); `touch runs/big/STOP` stops the driver
circlepack search export runs/big found/            # targets above their reference, as solution files
circlepack verify found/*.json --exact              # nothing is a result before this says VALID
circlepack refine found/ccq_n250.json --author "Name Surname"   # 40 digits, .pck + certificate
```

**The engine is optional and is never compiled at install time.** The
distributions contain `circlepack/_engine.c` (989 lines, only `libm`) and no
binary. On first use `circlepack/cengine.py` builds `_engine.so` next to
itself with `gcc -O3 -march=x86-64-v3 -ffp-contract=fast -fPIC -shared`
(baseline `-march=x86-64` on CPUs without AVX2/FMA; `CIRCLEPACK_NATIVE=1` for
`-march=native`; `CC` selects the compiler) and loads it with `ctypes`. Without
a compiler, or with `CIRCLEPACK_NO_C=1`, the same functions run in NumPy,
about a hundred times slower. Linux x86-64 with gcc is what has been tested.

Measured (60 s units on one core, fresh starts, 17 December 2026; "above"
means above the best published radius of the cell by more than 1e-9 relative):

| | Units above the reference |
|---|---|
| NumPy local search, 4 targets (n = 216..330) x 6 seeds | 1 of 24 |
| compiled engine, 12 targets (n = 215..400, nine containers) x 4 seeds | 38 of 48 |

The engine makes about 100 times the moves per second of the NumPy local
search (50 times those of its own NumPy fallback in the lab report; 4,500 to
5,300 against 44 to 52 moves per second when re-measured for this release).
Half of the arms of a search unit start from constructive seeds, half from cut
lattices (`seedrace.race_mixed`), which beat lattices alone in 19 of 36 paired
units and lost in 7.

**Free-aspect rectangles.** `circlepack search free` maximises the density of
`n` circles in a rectangle whose shape is free (Packomania `crc_var`);
`circlepack search edge` builds a library of strip-end defects from which
`scripts/free_edges.py` assembles solutions for every `n` by arithmetic.

**December 2026 campaign.** With this code the best packing we had was above
the published best radius in 1,144 of the 1,559 cells with n > 200 visited in
the Packomania tables ccq, crt, csc and crc_200 to crc_800, and 36 of 491
free-aspect cells (n = 10..500) were denser than the published values. All
1,180 packings pass the exact verifier; they have been submitted to Packomania
and are **pending acceptance**. We make no claim of a record before they are
listed there, and submissions by others that are still in the queue may be
better in some cells. Details, method and limits: [docs/en/large-n.md](docs/en/large-n.md).

## Record tables (downloaded, not bundled)

The best-known radii are compiled by E. Specht on
[Packomania](https://www.packomania.com/). circlepack does **not** ship them;
the comparison features (`known` in `run`, `bench`, `records show`) read a
local cache that you fill once:

```bash
circlepack records fetch                       # all 27 supported tables, >= 2 s between requests
circlepack records fetch --tables square,circle
circlepack records list                        # cache status, n range, "Last update" of each table
circlepack records show square --n 1-10 --digits
```

The cache lives in `$CIRCLEPACK_DATA` if set, otherwise in the platform cache
directory (`~/.cache/circlepack/records` on Linux, `~/Library/Caches/circlepack/records`
on macOS, `%LOCALAPPDATA%\circlepack\Cache\records` on Windows). Each table is a
JSON file with the radii as printed on the site and its provenance (source
URL, fetch time, the page's "Last update" date, normalisation, any rows
dropped). Everything else (`run`, `verify`, the Python API) works without the
cache; without a table `run` simply omits the comparison. Details:
[docs/en/cli.md](docs/en/cli.md#records).

## Supported containers

Scales follow Packomania, so results are directly comparable with its tables.

| CLI name | Geometry (Packomania normalisation) | Table |
|---|---|---|
| `square` | side 1, centred at the origin: `[-1/2, 1/2]^2` | csq |
| `rectangle` (`--param height=h`) | `1 x h`, centred at the origin | crc_XXX (`1 x 0.XXX`) |
| `circle` | radius 1, centre at the origin | cci |
| `right_triangle` | legs 1, vertices (0,0), (1,0), (0,1) | crt |
| `quadrant` | circular quadrant, radius 1: `x >= 0, y >= 0, |x| <= 1` | ccq |
| `semicircle` | half disk, radius 1: `y >= 0, |x| <= 1` | csc |
| `pentagon`, `hexagon`, `nonagon`, `dodecagon`, `regular_polygon` (`--param k=K`) | regular k-gon, circumradius 1, flat bottom edge | cpt, chx, chp, coc, cno, cdc, chd, cdd, ctd, crd, cpd, cxd, ced (k = 5..17) |
| `triangle`, `polygon` (via `--spec`) | any (convex) vertices | - |

Custom containers: [docs/en/containers.md](docs/en/containers.md).

## How it works

Each start has three phases: (1) a **soft-to-rigid relaxation**, minimising a
penalised objective over centres and radius while the penalty weight grows
geometrically so that the radius "inflates" from an overlapping, mobile state
into a jammed one; (2) **basin hopping** from the best configuration; (3) a
**polish** that solves the packing problem to machine precision as a
constrained optimisation, with SLSQP (n <= 60) or sparse sequential linear
programming (larger n). The reported radius is always the feasible radius of
the final centres, so the output is feasible by construction. Details:
[docs/en/method.md](docs/en/method.md).

## Exact verification

`circlepack/verify.py` uses only the standard library and can be copied next to
a solution file. In `--exact` mode every float is converted exactly to a
rational, the radius is shrunk to `r - 1e-12`, and all pair, wall and disk
constraints are checked without square roots. VALID is a proof that circles of
that radius at the stored centres form a packing; it is *not* a proof of
optimality. See [docs/en/verification.md](docs/en/verification.md).

## Benchmarks

Everything below is reproducible with `circlepack bench` and the scripts in
`benchmarks/scripts/`; every stored packing in `benchmarks/*/` passes
`verify --exact`. The stored files contain only our results;
`benchmarks/scripts/compare_records.py` prints them next to the known radii
from your local cache. "Hit" means a start reached the Packomania radius within a
relative 1e-9. Hardware: one desktop, 10 worker processes at `nice 10`.

| Container (table) | n | Starts x hops | n reached | Starts hitting |
|---|---|---|---:|---:|
| square (csq) | 10..30 | 40 x 20 | 21/21 | 511/840 (61%) |
| circle (cci) | 10..30 | 40 x 20 | 21/21 | 667/840 (79%) |
| right triangle (crt) | 10..30 | 24 x 20 | 16/21 | 103/504 (20%) |
| quadrant (ccq) | 10..30 | 24 x 20 | 19/21 | 263/504 (52%) |
| rectangle 1x0.3 (crc_300) | 10..40 | 16 x 15 | 27/31 | 45% |
| rectangle 1x0.6 (crc_600) | 10..40 | 16 x 15 | 28/31 | 46% |
| 9-gon (cno) | 10..30 | 16 x 15 | 19/21 | 65% |
| 12-gon (cdd) | 10..30 | 16 x 15 | 19/21 | 64% |
| semicircle (csc) | 10..30 | 16 x 15 | 19/21 | 53% |

Misses are mostly crystalline optima (e.g. 15 circles in the right triangle)
that random starts rarely find; lattice seeding recovers some of them.

**Sparse vs dense polish** (`benchmarks/scripts/polish_compare.py`, identical
global-phase outputs, single process): the sparse SLP polish is 3 to 60 times
faster than SLSQP for n = 100..300 (e.g. square n = 300: 0.54 s vs 33.9 s).
On 12 large cases 7 end in the same optimum (to about 1e-14) and the rest in a
neighbouring one (|diff| <= 5e-6, either sign). On 60 smaller cases (n = 10..60)
SLP matched SLSQP to 1e-12 in 53, was better in 7, never worse.

**Large n** (8 starts x 6 hops): relative gap to the Packomania radius is
5.4e-5 (circle n = 100) up to 3.6e-3 (square and circle n = 200); one n = 300
start takes about 30 s. The remaining 0.1 to 1% gap at large n comes from the
global phase, not the polish.

**Beyond the published tables.** In the rectangle benchmarks of version 0.1.0
some radii exceeded the Packomania values at the time of retrieval (crc_300
n = 22, 29; crc_600 n = 26 by +1.1e-4, +6.9e-5, +3.4e-4 relative,
exact-verified at `r - 1e-13`), and re-polishing a third-party set of packings
improved 12 of 1,551 by 1e-10 to 2e-7 relative. Candidates of this kind from
the campaigns of October and November 2026 were submitted to the maintainer
of Packomania (hash commitments made before each submission are in
[commitments/](commitments)). Which of them stand is decided there: the
tables on Packomania, not this README, are the record, and we make no claim
for a packing that is not listed there.

**Cross-check.** Packings from the Moki & Julio data set (CC-BY-4.0, not
bundled here) were converted and verified with our verifier;
`benchmarks/scripts/mj_compare.py` reads a local clone for comparison.

## Limitations

- Heuristic search: results are not optimality proofs. The exact verifier
  proves feasibility of the stored packing only.
- Hit rates fall for "irregular" n (e.g. circles in a circle, n >= 25) and at
  n >= 100 a start of the main pipeline lands 0.1 to 1% below the records.
- The large-n search needs a target radius (a reference file), has been used
  on rectangles, the quadrant, the right triangle and the semicircle for
  n = 200..600, and its units are fast only with the compiled engine (gcc,
  tested on Linux x86-64). Worker control of `circlepack search` reads Linux
  files (`/proc`, `/sys`).
- The monitor needs a terminal with `curses` (Linux, macOS).
- The SLP polish finds first-order stationary points (the optional
  second-order escape is off by default).
- Exact verification of regular polygons uses the stored float primitives
  (irrational vertices): it proves a packing in that float-defined polygon.
- Only convex containers; a GPU backend is not implemented yet.

## Citing and credits

- The soft-to-rigid idea and the minimal stand-alone verifier style are
  inspired by Yohei Nakajima's
  [soft-to-rigid-packing](https://github.com/yoheinakajima/soft-to-rigid-packing).
- Record data and normalisation conventions: Eckard Specht,
  [Packomania](https://www.packomania.com/). The radii are the work of their
  respective discoverers as compiled by E. Specht. circlepack does not
  redistribute them: `circlepack records fetch` downloads them on the user's
  machine, for comparison only, with provenance stored next to each table.
- Moki & Julio
  ([repository](https://github.com/Hashirama1337s/moki-julio-circle-packing))
  published packings with certificates; we used a few of them for an
  independent cross-check.
- The literature behind the large-n search is surveyed in
  [docs/research/LITERATURE.md](docs/research/LITERATURE.md).
- Development was AI-assisted: design, code and documentation were written
  with Claude (Anthropic) - Claude Opus 5.5 with Claude Fable subagents -
  under the direction of the author, who is responsible for the result.

If you use this software, please cite it as in [CITATION.cff](CITATION.cff)
(version 0.2.0), and Packomania for the reference radii.

## License

MIT, see [LICENSE](LICENSE). See also [CHANGELOG.md](CHANGELOG.md) and the
documentation in [docs/en](docs/en) ([docs/it](docs/it) in Italian).

# Large n: local search, compiled engine, seeds, free-aspect rectangles

[Italiano](../it/large-n.md) | [README](../../README.md)

The pipeline of [method.md](method.md) relaxes all `n` circles after every
move; beyond a hundred circles that dominates its cost and a start lands 0.1
to 1% below the best known radii. Version 0.2.0 adds a second way to search,
built for `n` in the hundreds, plus the tools around it. Everything here is
heuristic: the only proof is the exact verifier ([verification.md](verification.md)).

| Piece | Module | Command |
|---|---|---|
| Fixed-radius local search (numpy) | `circlepack/localsearch.py` | - |
| The same in C, loaded with ctypes | `circlepack/_engine.c`, `cengine.py` | `circlepack engine` |
| Constructive seeds, fault strips, structure | `seeds.py`, `faults.py`, `structure.py`, `seedrace.py`, `weakness.py`, `fingerprint.py` | `scripts/zigzag_scan.py`, `seed_screen.py`, `seed_hunt.py` |
| Resumable driver over many targets | `driver.py` | `circlepack search` |
| Rectangles of free aspect ratio | `freerect.py`, `edges.py` | `circlepack search free`, `search edge`, `scripts/free_edges.py` |
| Warm-started polish, 40-digit refinement | `fastpolish.py`, `refine.py` | `circlepack refine` |
| Monitor | `monitor*.py` | `circlepack campaign monitor` |

Command options are in [cli.md](cli.md).

## Local search at a fixed target radius

Fix a target radius `r_t` slightly above the best known one and drive the
overlap energy

    E(X) = sum over pairs (2 r_t - d_ij)_+^2 + sum over walls (violation)_+^2

to zero. `E = 0` means a packing of radius `r_t`. `E` is a sum of local terms,
so a move only needs its neighbourhood relaxed, with everything else frozen,
and is judged by the local energy difference: the cost of a move does not grow
with `n`. Two kinds of move are tried (`localsearch.anneal`):

- **circle to hole**: an overlapping circle (drawn with probability
  proportional to its energy) or a circle near the hole jumps into one of the
  deepest holes; the patches around the hole and the old site are relaxed;
- **melt**: a patch of radius 2.5 to 7 `r` around an overlapping circle or a
  hole is shaken and relaxed.

Moves are accepted greedily or with a Metropolis rule. From time to time all
circles are relaxed together, and at the end the sparse SLP polish
(`circlepack.slp.polish_slp`) turns the state into a local maximum of the
radius. The reported radius is always `feasible_radius` of the final centres.

In numpy/scipy this makes 20 to 50 moves per second: enough to show that the
idea works, far too slow to compete.

## The compiled engine

`circlepack/_engine.c` is the same search in C (989 lines, no dependencies
beyond `libm`): a cell grid updated incrementally, Verlet pair lists with a
skin, an in-place L-BFGS (FIRE is there too, and slower), energy differences
computed exactly from the terms that involve the moved circles, holes read
from a fixed lattice of probe points whose depths are refreshed only around
the circles that moved, greedy / Metropolis / threshold acceptance with a
temperature that can follow the best energy, a time or a move budget and its
own random generator (same seed and move budget: same result on one machine
and build). `circlepack/cengine.py` loads it with `ctypes`, which releases the
GIL during every call.

**Nothing is compiled when circlepack is installed.** The wheel and the sdist
contain the C source as package data and no binary. The library is built next
to `cengine.py` the first time it is needed, if `gcc` (or `$CC`) is there, with
one command:

```bash
gcc -O3 -march=x86-64-v3 -ffp-contract=fast -fPIC -shared -o circlepack/_engine.so circlepack/_engine.c -lm
```

`circlepack engine` tells whether it is available and how it was built;
`circlepack engine build` builds it now. Without the library (no compiler, a
package directory you cannot write to, or `CIRCLEPACK_NO_C=1`) every function
of `cengine` runs the numpy code instead, with a `RuntimeWarning` if a build
was attempted and failed: same energy, about a hundred times fewer moves per
second.

| Variable | Effect |
|---|---|
| (default) | `-march=x86-64-v3` (AVX2 + FMA) if the CPU has it, else the baseline `-march=x86-64`: a library that can be copied to another machine of the same class |
| `CIRCLEPACK_NATIVE=1` | `-march=native` (also the choice on non-x86 machines). Do not copy such a library to an older CPU: it dies with SIGILL |
| `CIRCLEPACK_NO_C=1` | never load the library |
| `CC` | compiler (default `gcc`) |

`_engine.so.tag` next to the library records the flags it was built with; a
library whose tag differs from the current target is rebuilt (or, without a
compiler, not loaded). Both files are machine-specific build products: they
are git-ignored and excluded from distributions. Tested on Linux x86-64 with
gcc (14.2).

```python
from circlepack import cengine as ce
from circlepack.localsearch import container_for

c = container_for("crc_300")                                   # Packomania table code -> container
X, E, stats = ce.anneal_c(X0, r_target, c, seed=1, seconds=5.0)    # or moves=100000 (deterministic)
X, E = ce.relax_c(X0, r_target, c)                             # global relaxation
centres, info = ce.search("crc_300", 245, seed=0, ref=0.0181, seconds=60)   # one whole unit
```

`ce.DEFAULTS` and `ce.SEARCH` document every parameter.
`scripts/engine_speed.py` measures moves per second against the numpy code.

### One search unit

A cheap anneal settles into the basin of its start within about a second, so
the budget goes to many starts instead of one long run (`cengine.search`):
about a hundred cut lattices are relaxed at the target radius, each is
annealed for a fraction of a second, the best quarter (by the energy reached,
equal energies counted once) survives, three times over (successive halving);
whenever an arm reaches energy zero the state is kept and the target radius is
raised for every arm; the two best candidates get the SLP polish under a CPU
deadline.

### Measured

60 s units on one core, fresh starts only, 17 December 2026 (a desktop shared
with other jobs). "Reference" is the best published radius of the cell at that
date; a unit "beats" it when its radius, recomputed from the centres, is above
the reference by more than 1e-9 relative.

| | Units above the reference |
|---|---|
| numpy local search, 4 targets (crt 216, ccq 220, crc_300 245, crc_700 330) x 6 seeds | 1 of 24 |
| compiled engine, 12 targets (n = 215..400 in crt, ccq, csc and six rectangles) x 4 seeds | 38 of 48 |

Moves per second: on the loaded machine of that day the numpy local search
made 20 to 30 and the compiled engine about 100 times as many; the same lab
report gives 50 times against the numpy fallback inside `cengine`. Re-measured
for this release on the same desktop when idle (`anneal_c` from the same
starts, 6 CPU seconds, the four targets of the first row): 4,500 to 5,300
moves per second compiled, 44 to 52 with `CIRCLEPACK_NO_C=1`.

## Constructive seeds

What good packings at n = 120..600 look like (`circlepack.structure`): one
hexagonal grain holds 85 to 90% of the circles, its rows are parallel to a
straight wall, it is uniformly strained so that an integer number of rows
spans the container, and there are no vacancies in the bulk. `seeds.py` builds
starting points of that kind at the target radius (zero overlap inside the
grain) and repairs the count to exactly `n`:

- **strained lattices** for rectangles: rows touching and spread across the
  gap, or one row more than fits, paid with gaps inside the rows;
- **zig-zag fault strips** (`faults.py`): glide faults along the close-packed
  lines, arranged from wall to wall, an exact construction that fits one more
  row at a lower cost than straining; `scripts/zigzag_scan.py` compares its
  capacity with every rectangle cell of a reference file (a cell where the
  construction already holds `n` circles at the reference radius is a better
  packing by arithmetic, no search);
- **wall-aligned lattices and shells** for the other containers (shells follow
  a circular arc).

`seedrace.race(..., starts="mixed")` gives half of the arms of a search unit
to the best seeds and half to cut lattices. On the 12-target set with 3 seeds,
60 s units: lattices only, 27 of 36 units above the reference; seeds only, 31
(they fail in the semicircle); mixed, 29, better than lattices in 19 units and
worse in 7, the winner being a seed in 23 of 36. On 24 random cells, mixed
beats 15 references and lattices 12. Hence `race_mixed` is the fresh unit of
the driver.

`scripts/seed_screen.py` relaxes the seeds of every cell of a reference file
(about a second per cell): the energy of the best one predicted the outcome of
a unit better than anything computed from the radii alone (`weakness.py`
documents those signals and what they are worth: not much). `--harvest`
polishes and verifies the cells whose seed already relaxes to energy zero.
`scripts/seed_hunt.py` runs seeded units on chosen cells.
`fingerprint.py` has cheap structural keys (`family`, `coarse_family`,
`dissimilarity`) to tell whether two states are the same structure.

## The search driver

`circlepack search local OUT --ref refs.json` runs units over all the targets
of a reference file until it is stopped. Each finished unit appends a line to
`OUT/results.jsonl`; `best/` holds the best solution of each target and
`elite/` up to six distinct good ones. Targets are visited least-explored
first; near misses (closer than `--near` below the reference after three
units) get three times the units, and `--prio` gives per-target weights. A
fresh unit is `seedrace.race_mixed`; one unit in five, when a target has elite
solutions, is a long compiled anneal of one of them at a radius just above the
best. Without the compiled engine the units are the numpy ones.

```bash
circlepack records fetch --tables ccq,crc_700                    # once: the published radii
circlepack search refs refs.json --tables ccq,crc_700 --n 201-400   # {"ccq:201": 0.0323..., ...}
nohup circlepack search local runs/big --ref refs.json --workers 2:6 > runs/big/search.log 2>&1 &
circlepack campaign monitor runs/big                             # watch it (read-only)
touch runs/big/STOP                                              # stop: units in flight finish first
circlepack search export runs/big found/                         # targets above the reference -> solution files
circlepack verify found/*.json --exact
```

(`mkdir -p runs/big` first if you redirect the log there.) Workers are niced,
their number follows the load average between `MIN:MAX`, drops to one when
memory is short, to zero on battery, and by one above `--tmax` degrees. The
files in `best/` are raw centres with the value the driver computed; **nothing
is a result until `search export` has rewritten it as a solution file and
`verify --exact` has accepted it.**

In a campaign of December 2026 (this driver on two machines, plus
the experiments that led to it) the best packing we had was above the
published best radius in 1,144 of the 1,559 cells with n > 200 that were
visited in the Packomania tables ccq (n = 201..600), crt (201..299), csc
(201..250) and crc_200 to crc_800 (201..437). Each of the 1,144 packings
passes the exact verifier. They have been submitted to the maintainer of
Packomania and are **pending acceptance**: we make no claim of a record before
they are listed there, and earlier submissions by others may already be better
in some cells.

## Rectangles of free aspect ratio

`freerect.py` treats the problem with no fixed walls: unit circles, the
rectangle is whatever the centres need, maximise the density (Packomania
`crc_var`). The best known packings are nearly all pieces of a hexagonal
lattice with a few vacancies, so the search enumerates the closed-form
hexagonal arrangements with at least `n` sites (`families`), removes the
surplus, relaxes, and walks the vacancies by basin hopping; `polish_free` is a
sequential LP over centres and side lengths.

`edges.py` exploits the structure further: a hexagonal strip is rigid in its
interior, so what happens at one end depends neither on its length nor on the
other end. Removing `k` circles near an end and re-packing lets the side wall
move in by a *saving*. `circlepack search edge` optimises the saving of each
(row profile, `k`) once; `scripts/free_edges.py` then assembles, for every `n`
at once, the best strip from two ends by arithmetic, polishes it as a whole and
verifies it exactly.

```bash
circlepack search refs free.json --free --n 10-500        # baseline: best closed-form hexagonal density
circlepack search free runs/free --ref free.json          # or your own {"n": density} file
circlepack search refs ends.json --edge --rows 3-12 --defects 1-3
circlepack search edge runs/ends --ref ends.json
python scripts/free_edges.py --ref free.json --out found-free runs/ends/elite
```

`circlepack records fetch` does not download the `crc_var` table; the
reference file of a free run is yours to provide (`{"n": density}`), or the
baseline above. In the December 2026 campaign 36 of the 491 cells with
n = 10..500 ended denser than the published values (n = 121..499; 24 from the
edge library, 12 from the family search), each verified exactly; they were
submitted together with the others and are pending too.

## Polish and refinement

`fastpolish.polish_fast` is the SLP polish with warm-started LPs (through the
HiGHS bundled with SciPy >= 1.15; it falls back to `linprog` otherwise), Newton
on the LP basis and a KKT stop. Polishing a state that is already near a local
maximum it is 2 to 6 times faster than `polish_slp` with the same radius to
1e-14 for n <= 200; for n >= 300 the two can end in slightly different
stationary points (in 18 cases: 9 below `polish_slp` by 7e-12 to 3e-7, 4
above by up to 1e-4). It is **opt-in** (`--polish-method fast`,
`polish(method="fast")`): inside the search pipeline the polish is not the
bottleneck (8 paired runs with n = 80..200: from 1% slower to 12% faster end
to end; 7 ended at the same radius to 1e-14, one 3e-6 lower), so `auto` and the
driver keep `polish_slp`.
For a final candidate run both and keep the larger radius.

`circlepack refine SOLUTION.json --author "Name Surname"` takes a solution to
40 digits: `polish_fast`, the contact graph, Newton on the contact equations
with residuals in fixed-point integer arithmetic, then the exact feasible
radius of the *printed* centres, rounded down and re-checked from the written
file in rational arithmetic. Irrational walls (regular polygons, the
hypotenuse of the right triangle) are enclosed in rational intervals and the
unfavourable end is used. For square, non-singular contact graphs a
Newton-Kantorovich bound also proves that an exact solution of the contact
equations exists nearby. Output: `NAME.pck` (radius, author, one `x y` line per
circle: the Packomania layout) and `NAME.cert.json`.

## Research notes

[docs/research/LITERATURE.md](../research/LITERATURE.md) (methods of the
literature and of other record holders) and
[docs/research/DESIGN.md](../research/DESIGN.md) (measurements of search
policies: acceptance rules, move mixes, kicks, replica exchange, what failed)
are the notes of the December 2026 work. They are kept as written: file names
in them refer to the working tree of that week, and most of the experimental
code they describe is deliberately not part of the package.

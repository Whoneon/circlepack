# Command-line reference

[Italiano](../it/cli.md) | [README](../../README.md)

Invoke as `circlepack ...` (console script) or `python -m circlepack ...`.
Global options: `-h/--help`, `--version`.

```
circlepack {run,verify,bench,records,campaign,search,engine,refine} ...
```

`run`, `bench`, `records` and `verify` are the pipeline of [method.md](method.md);
`campaign` runs it over many targets ([campaigns/README.md](../../campaigns/README.md))
and has the [monitor](#campaign-monitor); `search`, `engine` and `refine` belong
to the large-n and free-aspect work of [large-n.md](large-n.md).

## Container selection (`run`, `bench`)

| Option | Meaning |
|---|---|
| `--container NAME` | one of `circle, dodecagon, hexagon, nonagon, pentagon, polygon, quadrant, rectangle, regular_polygon, right_triangle, semicircle, square, triangle` (default `square`) |
| `--param KEY=VALUE` | container parameter, repeatable; value parsed as JSON, e.g. `--param height=0.5`, `--param k=7` |
| `--spec JSON_OR_FILE` | container spec as a JSON string or a path to a JSON file; overrides `--container`. See [containers.md](containers.md) |

A Packomania record table is matched automatically for `square`, `circle`,
`right_triangle`, `quadrant`, `semicircle`, regular k-gons with k = 5..17
(`pentagon`, ..., `regular_polygon --param k=K`, circumradius 1, default
rotation), and `rectangle` with width 1 and height 0.1, 0.2, ..., 0.8.
`--spec` containers never have a record. The table must have been downloaded
with [`records fetch`](#records); if it is missing, `run` prints a note and
skips the comparison, while `bench` stops with an error.

## Search options (`run`, `bench`)

| Option | Default | Meaning |
|---|---|---|
| `--starts N` | 32 | independent starts |
| `--workers N` | `min(10, cpu_count - 2)` | worker processes |
| `--seed S` | 0 | first seed (start `i` uses seed `S + i`) |
| `--hops N` | 20 | basin-hopping moves per start |
| `--patience N` | none | stop hopping after N non-improving moves |
| `--polish-method M` | `auto` | `auto`, `SLSQP`, `trust-constr`, `sparse`, `slp`, `fast` (`sparse` is an alias of `slp`); `auto` = SLSQP for n <= 60, SLP above; `fast` = warm-started SLP, opt-in (see [large-n.md](large-n.md#polish-and-refinement)) |
| `--nice N` | 10 | niceness of the process and workers |
| `--quiet` | off | suppress progress output |

## `run`

Multi-start search for one `n`.

```
circlepack run --n N [container and search options] [--out FILE_OR_DIR]
```

`--out`: a `.json` file, or a directory (default `results/`); the file name is
`<table or custom>_n<N>.json`. Prints the best radius and, when a record table
is cached, the known value, gap and hits. Progress goes to stderr.

```
$ circlepack run --container square --n 10 --starts 8 --workers 4 --hops 10 --quiet --out results/sq10.json
circlepack 0.1.0: n = 10 in square 1, 8 starts
[total 1.5s]
best r = 0.148204322565229  (seed 3)  known 0.148204322565000  gap -2.287e-13  hits 2/8
wrote results/sq10.json  [1.5s wall]
```

More examples:

```bash
circlepack run --container rectangle --param height=0.5 --n 30
circlepack run --container regular_polygon --param k=7 --n 15
circlepack run --container square --n 300 --starts 8 --polish-method auto
circlepack run --spec '{"type": "polygon", "vertices": [[0,0],[3,0],[2,1],[0,1]]}' --n 10
```

## `verify`

```
circlepack verify FILE [FILE ...] [--tol TOL] [--exact] [--eps EPS]
```

| Option | Default | Meaning |
|---|---|---|
| `--tol` | 1e-12 | float-mode tolerance on the minimum slack |
| `--exact` | off | also run the exact rational check |
| `--eps` | 1e-12 | exact mode: radius is reduced to `r - eps` |

Exit status 0 if every file is VALID, 1 otherwise. The same verifier runs
stand-alone: `python circlepack/verify.py FILE --exact`. See
[verification.md](verification.md).

## `bench`

Runs `run` for a range of `n` against the record table of the container (the
container must have one and it must be in the cache: `circlepack records fetch
--tables NAME`).

```
circlepack bench [container and search options] [--n RANGE] [--rtol RTOL] [--out DIR]
```

| Option | Default | Meaning |
|---|---|---|
| `--n` | `10-30` | range or list, e.g. `10-30` or `5,7,12` |
| `--rtol` | 1e-9 | relative tolerance for a "hit" |
| `--out` | `results/bench_<table>` | output directory (one JSON per n plus `summary.json`) |

Prints a Markdown table (`n | known best | ours | gap | hits | s/start`), flagging
`**NEW?**` when the radius exceeds the record by more than 1e-11 relative; such
a flag is only a prompt to verify, not a claim.

## `records`

Packomania tables are **not** distributed with circlepack. They are downloaded
on demand into a local cache and read from there.

```
circlepack records [list]                         # supported tables and cache status
circlepack records fetch [--tables NAMES] [...]   # download into the cache
circlepack records show NAME [--n RANGE] [--digits]  # print "n radius" (default n = 1-30)
circlepack records NAME [--n RANGE]               # short for `records show NAME`
circlepack records path                           # print the cache directory
```

Table names (Packomania code in brackets): `square` (csq), `circle` (cci),
`right_triangle` (crt), `quadrant` (ccq), `semicircle` (csc),
`rectangle_0.1` ... `rectangle_0.8` (crc_100 ... crc_800), `pentagon` (cpt),
`hexagon` (chx), `heptagon` (chp), `octagon` (coc), `nonagon` (cno),
`decagon` (cdc), `hendecagon` (chd), `dodecagon` (cdd), `tridecagon` (ctd),
`tetradecagon` (crd), `pentadecagon` (cpd), `hexadecagon` (cxd),
`heptadecagon` (ced). Names and codes are both accepted.

### `records fetch`

| Option | Default | Meaning |
|---|---|---|
| `--tables NAMES` | all | comma-separated names or codes, repeatable (`all` = every table) |
| `--force` | off | re-download tables that are already cached |
| `--delay S` | 2.5 | seconds between two requests; never less than 2 |
| `--offline-from DIR` | - | parse pages saved earlier in `DIR` (`<code>.html`, `<code>_<page>.html` or the site layout `<code>/<page>`) instead of downloading |
| `--save-html DIR` | - | also keep a copy of every downloaded page |
| `--dest DIR` | cache | write to `DIR` instead of the cache directory |
| `--timeout S` | 30 | network timeout per request |

Only the summary page of each table is requested (one request per table,
e.g. `https://www.packomania.com/csq/csq.html`), with a `User-Agent`
identifying circlepack. Network errors are reported per table (exit status 1)
and do not stop the other tables; already cached tables are skipped.

**Cache location**: `$CIRCLEPACK_DATA` if set; otherwise
`$XDG_CACHE_HOME/circlepack/records` (default `~/.cache/circlepack/records`) on
Linux, `~/Library/Caches/circlepack/records` on macOS and
`%LOCALAPPDATA%\circlepack\Cache\records` on Windows.

**Cache layout**: one file `<code>.json` per table, e.g. `csq.json`:

```json
{"format": "circlepack-records/1", "name": "square", "code": "csq",
 "source_url": "https://www.packomania.com/csq/csq.html",
 "retrieved_from": "https://www.packomania.com/csq/csq.html",
 "fetched_at": "2026-10-16T14:17:04+00:00", "table_last_update": "10-Sep-2026",
 "normalization": "square of side 1, [-1/2, 1/2]^2", "notes": [],
 "attribution": "...", "n_min": 1, "n_max": 9996, "count": 3147,
 "proven_optimal": [1, 2, ...], "radii": {"1": "0.500000000000", ...}}
```

Radii are kept as strings with every digit printed on the site (12 or 30
decimals depending on the table). Normalisations applied while parsing (listed
in `notes`): duplicate rows for the same n keep the larger radius (crt n = 166,
294; crc_100 n = 88); the n = 1 rows of cno and cdc are dropped because they are
inconsistent with the circumradius-1 convention of the other rows.
`proven_optimal` lists the n whose radius is printed in bold on the site.

From Python:

```python
from circlepack.records import fetch_records, load_records, known_radius, load_table_meta

fetch_records(["square"])               # same as the CLI; returns {name: status}
known_radius("square", 10)              # float, or None if n is not in the table
load_records("csq")[10]                 # exact string as printed
```

A missing table raises `RecordTableMissing` ("record table X not found; run
`circlepack records fetch --tables X`").

```
$ circlepack records show square --n 2-4 --digits
2 0.292893218813
3 0.254333095030
4 0.250000000000
```

## `campaign monitor`

A read-only, full-screen terminal monitor for a running (or finished) run, in
the style of the Borland Turbo C++ / Turbo Pascal IDE: blue desktop, menu bar,
double-framed active window with drop shadows, grey dialogs with green buttons.
Standard library only (`curses`).

`DIR` can be either kind of run directory; the format is detected:

| Run | Recognised by | What is read |
|---|---|---|
| `circlepack campaign run` | `state.sqlite` | the SQLite state (`mode=ro`), `campaign.log`, `best/<table>/<table>_n<N>.json` |
| `circlepack search local\|free\|edge` | `results.jsonl`, `state.json`, or `best/` + `elite/` | `results.jsonl` (incrementally), `best/*.json` (when a file changes), `state.json` (heartbeat), `search.log` if the driver's output was redirected there, the reference file |

For a search run the windows show the same things with these differences.
*Runner*: pid, heartbeat, target workers and units in flight come from
`state.json`; a run made by a driver that did not write it (before 0.2.0) is
still shown, with the pid from the `pid` file, the heartbeat from the last
write to `results.jsonl` or `REPORT.md`, and no worker figures. *Campaign*:
there are no priorities and no budget (a search runs until stopped), so it
shows the kind of search, targets visited, units, CPU time, how many targets
are above / equal to / below their reference, and units per hour. *Results*:
the targets above their reference by more than 1e-9 relative (the driver's own
rule, the count of `REPORT.md`), with the value and the reference of the run
(radius, density or `1 + saving`); there is no `MARGINAL` class and no Moki &
Julio column. The targets not visited yet are known only if the reference file
is readable: the path recorded in `state.json`, or `DIR/ref.json`. *Verify*
rewrites the raw centres as a solution file in a temporary directory outside
`DIR`, recomputes the radius and runs the float and exact verifier on it (edge
defects are not packings and cannot be verified or drawn). *Stop* works for
both: it creates `DIR/STOP`.

```
circlepack campaign monitor DIR [--interval S] [--once | --plain] [--ascii] [--no-color]
                                [--sealed GLOB ...] [--weak ABS] [--marginal] [--mouse] [--width N]
                                [--fps F]
```

| Option | Default | Meaning |
|---|---|---|
| `--interval S` | 2 | refresh period; the 24 h throughput histogram and sealed lists are re-read every 30 s |
| `--once`, `--plain` | off | print a plain-text snapshot of all panels to stdout and exit (scripts, ssh) |
| `--ascii` | auto | ASCII borders and bars (automatic when the terminal is not UTF-8) |
| `--no-color` | off | monochrome (also honours `NO_COLOR`) |
| `--sealed GLOB` | see below | files listing sealed best files (one path per line, relative to `DIR` or absolute); repeatable |
| `--weak ABS` | 1e-10 | a candidate whose absolute gain is `<= ABS` is shown dim as *weak* (exact verification uses `r - 1e-12`) |
| `--marginal` | off | also list `MARGINAL` entries (key `m` toggles) |
| `--mouse` | off | click to focus a window or open a menu, wheel to scroll |
| `--width N` | terminal | `--once`: output width |
| `--fps F` | 8 | frame rate of the Simulation window; 2 when that window is not focused or the terminal has lost focus; `0` = static final picture |

Windows (Tab/F6 cycles focus, `1`-`5` pick one, arrows/PgUp/PgDn scroll, F5 or `z` zooms):

1. **Runner**: driver state (`RUNNING`, `STOPPING`, `STALE` = pid gone without
   a clean stop or no heartbeat for 5 min, `STOPPED`), pid, heartbeat age,
   uptime and campaign age, target/in-flight workers (and the last
   `workers a -> b` log line), load average, MemAvailable, CPU temperature
   (hwmon `k10temp` Tctl, `coretemp`, or a thermal zone; yellow above 80 °C, red
   above 90 °C, with a sparkline), the `systemd-inhibit` sleep lock, free disk
   space (red below 10%).
2. **Campaign**: one progress bar per priority (`▓` done, `▒` in flight, `░`
   left), starts/budget, CPU time, covered targets, reached references,
   candidates/marginal, totals, starts and CPU-hours of the last hour, a 24 h
   sparkline of starts per hour and a rough ETA.
3. **Results**: `RECORD CANDIDATE` entries (and `MARGINAL` with `m`) with our
   radius, Packomania and Moki & Julio references, relative and absolute gain,
   time found and `SEALED` flag; `s` cycles the sort (gain, time, table). A
   `(table, n)` is sealed when its best file appears in a sealed list
   (default: `sealed/files-*.txt` in `DIR`, its parent and grandparent);
   `SEALED*` means the best file was rewritten after the list was made. Enter
   opens the details (all digits, file, container, sealed list) with a
   **Verify** button that runs the float and exact verifier in the background.
4. **Log**: tail of `campaign.log` (`search.log` for a search run), coloured
   (candidates green, `MARGINAL` yellow, worker changes cyan, `[BELOW]` dim,
   errors red); `f` toggles follow.
5. **Simulation** (F4; zoomed automatically when the window is small): an
   *illustrative* replay of the soft-to-rigid pipeline for a target that has
   units in flight (they are cycled every ~20 s, `[`/`]` or Left/Right switch;
   with nothing in flight the latest NEW BEST targets are shown). It draws the
   exact container of the target and the circles in Unicode Braille (2x4 dots
   per cell, square pixels; `' . :` with `--ascii`) and plays four phases:
   *soft* (random centres, overlapping disks, small radius), *inflate* (the
   radius grows while the centres move from the random start to the best
   centres, with two cheap repulsion steps per frame; overlapping circles
   red), *basin hopping* (one loose circle, preferably a rattler, jumps into
   its hole) and *polish* (contacts snap, `r = r_best`), then holds the
   **real** best configuration from `best/<table>/<table>_n<N>.json` with
   circle-circle and wall contacts, rattlers (magenta) and the gap to
   Packomania / Moki & Julio. The caption says so: *illustrative replay - real
   final configuration of ... ; workers' internal state is not visible*. `p`
   pauses. Frames are a pure function of time, computed lazily; only the
   changed rows of the window are redrawn, and nothing is animated while a
   menu or dialog is open or another window is zoomed.

Keys: F1 help, **F9 or F10** (or `.`/backtick, or Alt+letter, or Esc then the
letter) opens the menu bar, F2/F3/F4 focus Runner/Results/Simulation, F5 zoom,
F6 next window, Ctrl-R refresh now, Alt-X or `q` exits.

> If F10 opens your terminal's menu instead, use F9 or Alt+letter. In GNOME
> Terminal you can disable it in *Preferences > General > "Enable the menu
> accelerator key (F10 by default)"*.

**Read-only.** Nothing is written in `DIR`. `state.sqlite` is opened with
`mode=ro` (short queries, the targets table is re-read only when SQLite
reports a change; a locked database is retried at the next refresh), the log
and `results.jsonl` are tailed incrementally, REPORT.md is never rewritten. The only write is *Run > Stop campaign*, which, after a
confirmation dialog, creates the `STOP` file: the driver then finishes or
abandons the units in flight and exits cleanly. The monitor itself is cheap:
measured on a busy 16-thread machine, under 1% of one core with the Simulation
window at 2 fps (not focused), about 2% focused at 8 fps, and 2.5-3% with the
Simulation zoomed to the whole 120x40 screen at 8 fps (`--fps 0` brings it back
to well under 0.5%).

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

## `search`

The resumable driver for large n, free-aspect rectangles and strip ends
([large-n.md](large-n.md#the-search-driver)).

```
circlepack search local OUT --ref REFS.json [--tables CODES] [--prio PRIO.json] [run options]
circlepack search free  OUT --ref DENSITIES.json [run options]
circlepack search edge  OUT --ref SAVINGS.json [run options]
circlepack search refs  FILE [--tables NAMES] [--n A-B] | --free [--n A-B] | --edge [--rows A-B] [--defects A-B]
circlepack search export OUT DEST [--all]
```

| Kind | Target keys of the reference file | Value | Unit |
|---|---|---|---|
| `local` | `"table:n"`, e.g. `"crc_700:330"` (Packomania codes; any `crc_<h>` is the rectangle `1 x h/1000`) | radius | race of compiled anneals over seeds and lattices; 1 in 5 continues an elite |
| `free` | `"n"` | density | hexagonal families with vacancies, or hops from an elite |
| `edge` | `"profile:k"`, e.g. `"01010:2"` (row indentations at the end of a strip, circles removed) | `1 + saving` | fresh ends and threshold-accepting hops |

Run options (`local`, `free`, `edge`):

| Option | Default | Meaning |
|---|---|---|
| `--ref FILE` | required | JSON `{key: reference value}`; the keys are the targets |
| `--tables CODES` | all | `local`: only these Packomania codes |
| `--prio FILE` | none | JSON `{key: weight}`: relative share of the units |
| `--workers MIN:MAX` | `4:10` | worker processes; the number follows the load average |
| `--reserve N` | 2 | CPUs left free |
| `--unit S` | 60 | seconds per unit |
| `--near X` | 3e-4 | a target closer than this below its reference gets three times the units |
| `--nice N` | 15 | niceness of the workers |
| `--tmax C` | 200 | shed workers above this CPU temperature |

`OUT` holds `results.jsonl`, `best/`, `elite/`, `state.json`, `REPORT.md`,
`pid`, `lock`. The log goes to standard output: redirect it to
`OUT/search.log` for the monitor. `touch OUT/STOP` or SIGTERM stops the driver
after the units in flight; the same command resumes. Two drivers cannot share
a directory (exclusive lock). `python scripts/search_driver.py ...` takes the
same arguments.

`search refs` writes a reference file: from the downloaded Packomania tables
(`--tables`, default every cached table; `--n`, default 201 and above), or a
baseline for `free` (the best closed-form hexagonal density) or `edge`
(alternating profiles, reference 1.0). `search export` rewrites the best files
of a `local` or `free` run as [solution files](file-format.md), with the
radius recomputed from the centres: by default only the targets above their
reference by more than 1e-9, with `--all` every target. Check them with
`circlepack verify DEST/*.json --exact`.

```text
$ circlepack search refs refs.json --tables crc_500,ccq --n 60-61
wrote refs.json: 4 targets
$ circlepack search local run --ref refs.json --workers 2:2 --unit 5 > run.log
$ cat run.log
2026-12-18 12:58:02 start local: 4 targets, 0 units done, pid 1109348
2026-12-18 12:58:07 ccq:61 race NEW BEST 0.057337512219 rel -1.11e-15 [MATCH]
...
2026-12-18 12:58:31 stopped cleanly
$ circlepack search export run found --all
        ccq:61  0.057337512219286  ref 0.057337512219286  rel -1.110e-15  found/ccq_n61.json
...
```

## `engine`

```
circlepack engine [info | build]
```

`info` (default) prints whether the compiled local-search engine is available,
the library, the flags it was built with and the compiler; `build` compiles it
now (exit status 1 if that fails). Nothing is compiled at install time; see
[large-n.md](large-n.md#the-compiled-engine) for the environment variables.

```text
$ circlepack engine
compiled engine: available
  library    .../circlepack/_engine.so
  built_with -O3 -march=x86-64-v3 -ffp-contract=fast -fPIC -shared
  flags      -O3 -march=x86-64-v3 -ffp-contract=fast -fPIC -shared
  compiler   gcc
  source     .../circlepack/_engine.c
```

## `refine`

```
circlepack refine SOLUTION.json [SOLUTION.json ...] --author "Name Surname" [--digits 40] [--out DIR] [--name FILE.pck]
```

Refines each solution to `--digits` decimals from its contact graph and writes
`<name>.pck` (line 1 the radius, line 2 the author, then one `x y` line per
circle) and `<name>.cert.json` next to it (or in `--out`). The radius printed
is the exact feasible radius of the printed centres, rounded down, and it is
checked again from the written file in exact arithmetic: the exit status is 0
only if every file passes. The certificate records the number of contacts and
unknowns, the rattlers, how many digits of the radius agree with the solution
of the contact equations, and whether the existence bound was proved.
`python scripts/refine_pck.py ...` takes the same arguments.

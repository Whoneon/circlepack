# Changelog

All notable changes to this project are documented in this file.
The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/).

## [Unreleased]

## [0.2.0] - 2026-12-18

A second search, for hundreds of circles, next to the 0.1 pipeline (which is
unchanged), with the tools around it. Guide: `docs/en/large-n.md`.

### Added

- **Fixed-radius local search** (`circlepack.localsearch`): overlap energy at a
  target radius, circle-to-hole and melt moves judged by the local energy,
  greedy or Metropolis acceptance, SLP polish at the end.
- **Compiled engine** (`circlepack/_engine.c`, 989 lines of C with no
  dependencies beyond libm; `circlepack.cengine`): the same search with cell
  lists, in-place L-BFGS, exact energy differences and incremental hole
  detection, loaded with ctypes (GIL released). It is built with gcc on first
  use, **never at install time**: distributions contain the source only.
  Default target `-march=x86-64-v3`, baseline `-march=x86-64` on CPUs without
  AVX2/FMA, `CIRCLEPACK_NATIVE=1` for `-march=native`; the flags of a built
  library are recorded in `_engine.so.tag` and a library built for another
  target is rebuilt. Without a compiler, or with `CIRCLEPACK_NO_C=1`, every
  function falls back to NumPy. `circlepack engine [info|build]`.
- **Constructive seeds** (`seeds`, `faults`, `structure`, `seedrace`,
  `weakness`, `fingerprint`): strained lattices, zig-zag fault strips,
  wall-aligned lattices and shells; structure analysis of a packing (grains,
  strain, rows, defects); `seedrace.race_mixed`, a search unit whose arms are
  half seeds and half cut lattices. Scripts: `zigzag_scan.py`,
  `seed_screen.py`, `seed_hunt.py`, `plot_packing.py`, `engine_speed.py`.
- **Search driver** (`circlepack.driver`, `circlepack search`): resumable,
  load-adaptive units over the targets of a reference file, kinds `local`
  (table and n), `free` (free-aspect rectangles) and `edge` (strip-end
  defects); `search refs` writes reference files from the downloaded
  Packomania tables or closed-form baselines; `search export` rewrites the
  best files as solution files for `verify --exact`. The driver writes
  `state.json` (pid, heartbeat, workers, units in flight) for the monitor.
- **Rectangles of free aspect ratio** (`freerect`, `edges`,
  `scripts/free_edges.py`): density maximisation over hexagonal families with
  vacancies, and a library of end defects of hexagonal strips from which
  solutions for every n are assembled by arithmetic.
- **`polish_fast`** (`circlepack.fastpolish`; `--polish-method fast`,
  `polish(method="fast")`): SLP with warm-started LPs, Newton on the LP basis
  and a KKT stop. Opt-in.
- **`circlepack refine`** (`circlepack.refine`): centres and radius to 40
  digits from the contact graph; the radius of the printed centres is exact,
  rounded down and re-checked from the written file in rational arithmetic
  (irrational walls enclosed in rational intervals); existence bound for
  square non-singular contact graphs; Packomania `.pck` output and a JSON
  certificate.
- **`circlepack campaign monitor DIR`**: read-only Turbo-Vision-style terminal
  UI (curses) with five windows: driver state and system health, progress,
  candidates with weak/sealed flags and background exact verification,
  coloured log tail, and a *Simulation* window (F4, `--fps`) with an
  illustrative Braille replay that ends in the real best configuration of a
  target in flight, drawn in its exact container with contacts and rattlers.
  F5 zooms, F9/F10 or Alt+letter open the menus, `--once` prints a plain-text
  snapshot. It reads campaign directories (`state.sqlite`) and run
  directories of `circlepack search` (`results.jsonl`, `best/`, `elite/`,
  `state.json`, also those written before `state.json` existed). The only
  write is a confirmed *Stop* (creates `STOP`).
- `CITATION.cff` and `.zenodo.json`.
- Research notes of the December 2026 work in `docs/research/` (literature
  survey, measurements of search policies, polish benchmarks).

### Measured

Lab reports of 17 and 18 December 2026; one desktop shared with other jobs.
"Reference" is the best published radius of a cell at that date; "above"
means above it by more than 1e-9 relative, with the radius recomputed from
the centres.

- Engine: about 100 times the moves per second of the NumPy local search, and
  50 times those of the NumPy fallback inside `cengine`. Re-measured for this
  release on the idle desktop: 4,500 to 5,300 against 44 to 52 moves per second.
- Benchmark of 60 s units on one core, fresh starts: NumPy local search 1 of
  24 units above the reference (4 targets, 6 seeds); compiled engine 38 of 48
  (12 targets with n = 215..400, 4 seeds).
- Seeds: `race_mixed` against lattices only, 12 targets x 3 seeds: 29 against
  27 of 36 units above the reference; better in 19 units, worse in 7.
- `polish_fast` against `polish_slp` on states near a local maximum: 2 to 6
  times faster (means 2.8 to 3.6 for n = 100..600); same radius within 8e-15
  for n <= 200; for n >= 300 slightly different stationary points (9 of 18
  below by 7e-12 to 3e-7, 4 above). Inside the 0.1 pipeline, 8 paired runs
  with n = 80..200: from 1% slower to 12% faster end to end, 7 equal radii and
  one 3e-6 lower. That is why it is not the default.
- Campaign of December 2026 with this code (two machines): the best packing
  was above the published best radius in 1,144 of the 1,559 cells with n > 200
  visited in the Packomania tables ccq, crt, csc and crc_200 to crc_800, and
  36 of 491 free-aspect cells (n = 10..500) were denser than the published
  values. All of them pass the exact verifier. They were submitted to
  Packomania on 18 December 2026 and are **pending acceptance**: no record is
  claimed here, and earlier submissions by others may be better in some cells.

### Changed

- `--polish-method` accepts `fast`; `auto` is unchanged (SLSQP for n <= 60,
  `slp` above).
- `circlepack campaign` has the new action `monitor`.
- The sdist now contains `scripts/`, `docs/`, `CITATION.cff` and the C source
  of the engine.

### Notes

- No result of 0.1.x is affected: the pipeline, the SLP polish and the
  verifier are unchanged.
- The compiled engine has been tested on Linux x86-64 with gcc (14.2). The
  worker control of `circlepack search` uses Linux files (`/proc`, `/sys`).
- Development of this release was AI-assisted (Claude Opus 5.5 with Claude
  Fable subagents, Anthropic), under the direction of the author.

## [0.1.1] - 2026-11-23

### Fixed
- Sparse SLP polish: a circle whose centre coincides with the centre of a disk
  wall (e.g. one circle in a circle) produced an infinite right-hand side and an
  infeasible LP. Centres closer than `delta / sqrt(2)` to a disk centre now use the
  direction-free bound `|y + dx| <= |y| + sqrt(2) delta`, which is also the smaller
  remainder there.

### Documentation
- Method: proof that the disk curvature correction `delta^2 / |x - c|` is a
  rigorous and sharp bound for the box trust region (English and Italian).
- Verification: decimal container parameters are checked as the stored binary
  doubles; effect quantified (below `1e-16`, far under `eps`).

### Tests
- Adversarial test of the disk curvature bound (box corners, orthogonal steps,
  `|y| / delta` from 0.75 to 1e4) including near-sharpness.
- SLP disk rows with the circle exactly at, or very near, the disk centre.

## [0.1.0] - 2026-10-17

Initial release.

### Added

- Containers as intersections of half-planes and disks: square, rectangles,
  regular k-gons (pentagon, hexagon, 9-gon, 12-gon, any k), arbitrary convex
  polygons and triangles, circle, circular quadrant, semicircle, with
  Packomania-compatible normalisation, plus a generic `Container` class.
- Global phase: soft-to-rigid penalty continuation (L-BFGS-B, analytic
  gradient, Verlet neighbour list with a k-d tree) behind a `Backend` protocol
  (`NumpyBackend`), with early abort below the best radius and per-stage
  tolerances; single-`bincount` pair forces.
- Lattice-seeded starts (square and hexagonal, edge-aligned, random vacancies)
  in addition to uniform random starts.
- Basin hopping with jiggle and relocate-to-hole moves.
- Dense NLP polish (SLSQP, trust-constr) with analytic Jacobians and active-set
  refresh; the reported radius is always the feasible radius of the centres.
- Sparse polish by sequential linear programming (HiGHS) with a conservative
  linearisation; selected automatically above n = 60 (`--polish-method auto`).
  3 to 60 times faster than SLSQP for n = 100..300.
- Parallel multi-start driver (spawned workers, niced, capped).
- Stand-alone, standard-library-only verifier with a float mode and an exact
  rational mode (`fractions.Fraction`, no square roots).
- JSON solution format `circlepack/1`.
- Packomania record tables are **not** bundled: `circlepack records fetch`
  (and `circlepack.records.fetch_records`) downloads the summary pages of 27
  tables (csq, cci, crt, ccq, csc, crc_100..crc_800, regular 5..17-gons) with
  the standard library only, a polite delay (>= 2 s) and an identifying
  User-Agent, and stores the radii (all printed digits) with provenance in a
  local cache (`$CIRCLEPACK_DATA` or the platform cache directory). Options
  `--tables`, `--force`, `--delay`, `--offline-from DIR` (parse saved pages),
  `--save-html`, `--dest`. `circlepack records list|show|path`; `records NAME`
  is a shorthand for `records show NAME`.
- Without a cached table `run` prints a note instead of the comparison and
  `bench` stops with "record table X not found; run `circlepack records fetch
  --tables X`"; everything else works offline.
- Command line interface: `run`, `verify`, `bench`, `records`, `campaign`.
- `circlepack campaign {run,status,report,plan}`: resumable, load-adaptive
  multi-target search driver with SQLite state, atomically written best files,
  exact verification of every new best and classification against Packomania
  (records cache, optional CSV override) and, optionally, the Moki & Julio
  claims; `scripts/run_campaign.sh` launches it detached with sleep inhibited.
  Example campaign files in `campaigns/`.
- Test suite (`records` pytest marker: tests needing real record values are
  skipped when the table is not cached; the parser is tested on a synthetic
  page) and benchmark results with scripts (`polish_compare.py`,
  `mj_compare.py`, `compare_records.py`) in `benchmarks/`. The benchmark files
  contain only our own results, no copied record values.
- Bilingual (English and Italian) documentation.

[Unreleased]: https://github.com/Whoneon/circlepack/compare/v0.2.0...HEAD
[0.2.0]: https://github.com/Whoneon/circlepack/compare/v0.1.1...v0.2.0
[0.1.1]: https://github.com/Whoneon/circlepack/compare/v0.1.0...v0.1.1
[0.1.0]: https://github.com/Whoneon/circlepack/releases/tag/v0.1.0

# Search policy: measurements and design of the next driver (lab/policy, 17 December 2026)

> **Research note, kept as written.** This file documents the work of 17 December 2026 that led to
> circlepack 0.2.0. Paths such as `lab/...`, `policy/...`, `runs/...` and `external/...` refer to the
> working tree of that week, not to this repository. Of the experimental policy code described here only
> the structural fingerprints were kept (`circlepack/fingerprint.py`); the compiled engine, the seeds and
> the driver that came out of these measurements are `circlepack/cengine.py`, `seeds.py`, `seedrace.py`
> and `driver.py`. User documentation: [docs/en/large-n.md](../en/large-n.md).

Literature and competitors: `LITERATURE.md`. Sections 2-7 were measured in pure Python on the copy of
`circlepack.localsearch` in this directory (3 worker processes, machine shared with other jobs). Section 8 is
the second part of the work, on the compiled engine that lab/engine finished meanwhile: what operates above a
single anneal, and the driver for that regime (8.4, which replaces 6.1-6.3 wherever the engine is used).

## 1. What is here

| file | content |
|---|---|
| `policy/ls.py` | `Engine` (six primitives; `CEngine` = the same on the compiled engine), `Policy`, `anneal` (pluggable acceptance, move mix, regions, exponent), `hex_start`, `start_pool` |
| `policy/search.py` | `search(table, n, seed, ref, seconds)` for `common/bench.py`; `unit` (pool, anneal, ratchet, polish), `unit_rex` (replica exchange over the target radius), `unit_c` (annealing by the compiled engine), ablation arms |
| `policy/above.py` | search above the single anneal on the compiled engine: kicks (`kick_sym`, `kick_rowcount`, `kick_transplant`, `kick_row`, `kick_reloc`), `strained_lattice`, units `seeded`, `portfolio`, `strain3`, `edel`, `huge`, `strat`, `fp`, `rex`, `ils_*` |
| `policy/pop.py` | `family`, `coarse_family`, `dissimilarity`, `splice`, `transplant`, `Elite` |
| `policy/variants.py` | the named policies of the ablation |
| `policy/found.py` | saves a packing above the reference after the published exact verifier accepts it |
| `tests/test_policy.py` | 19 tests (`PYTHONPATH=$PWD ../../.venv/bin/python -m pytest tests/test_policy.py`) |
| `out/` | experiment scripts, raw results (`an_*.json`, `bench/*.json`), log analyses (`hazard_fit.py`, `hazard2.py`) |
| `found/` | packings above the reference, each verified with `python -m circlepack verify FILE --exact` |

`circlepack/cengine.py` and `_engine.c` are lab/engine's compiled engine (final version, copied at 21:12 and built
here with `gcc -O3 -march=native -ffp-contract=fast -fPIC -shared -o circlepack/_engine.so circlepack/_engine.c -lm`);
nothing else in `circlepack/` was changed. The compiled check of section 2 used the snapshot of 20:20.

## 2. Benchmark: fresh starts, equal budget

`common/bench.py`, small set, 60 s, fresh starts only; gap = radius / reference - 1, recomputed by the harness.
Cells: best / median (units above the reference). "mean best" and "mean median" average the four targets.

| arm | mean best | mean median | beat | CPU s | crt:216 | ccq:220 | crc_300:245 | crc_700:330 |
|---|---:|---:|---:|---:|---|---|---|---|
| baseline | -6.48e-04 | -1.79e-03 | 1/24 | 61 | -1.2e-03 / -1.4e-03 (0/6) | -7.9e-04 / -3.6e-03 (0/6) | +7.0e-05 / -1.2e-03 (1/6) | -6.5e-04 / -8.6e-04 (0/6) |
| huge | +1.12e-04 | -5.24e-04 | 4/24 | 53 | +1.5e-04 / -1.1e-03 (1/6) | -4.1e-06 / -2.1e-05 (0/6) | +6.7e-04 / -1.4e-04 (3/6) | -3.7e-04 / -8.3e-04 (0/6) |
| mix | +1.96e-04 | -3.46e-05 | 10/24 | 53 | +5.8e-04 / +3.4e-04 (6/6) | -3.5e-06 / -4.1e-06 (0/6) | +4.7e-04 / +1.8e-04 (4/6) | -2.6e-04 / -6.6e-04 (0/6) |
| **search** | +2.42e-04 | +3.46e-05 | 11/24 | 55 | +5.8e-04 / +5.0e-04 (6/6) | -4.1e-06 / -8.2e-06 (0/6) | +6.9e-04 / +3.1e-04 (5/6) | -2.9e-04 / -6.6e-04 (0/6) |
| mixrace | +1.96e-04 | -4.70e-05 | 5/12 | 54 | +4.4e-04 / +3.7e-04 (3/3) | +2.6e-10 / -4.1e-06 (0/3) | +6.3e-04 / +1.9e-04 (2/3) | -2.8e-04 / -7.5e-04 (0/3) |
| poolgreedy | -9.36e-04 | -9.36e-04 | 0/4 | 55 | -1.5e-03 / -1.5e-03 (0/1) | -7.9e-04 / -7.9e-04 (0/1) | -1.1e-03 / -1.1e-03 (0/1) | -3.7e-04 / -3.7e-04 (0/1) |
| mixgreedy | +1.08e-04 | +1.08e-04 | 2/4 | 55 | +4.4e-04 / +4.4e-04 (1/1) | -4.1e-06 / -4.1e-06 (0/1) | +3.0e-04 / +3.0e-04 (1/1) | -3.0e-04 / -3.0e-04 (0/1) |
| rex | +1.43e-04 | +1.43e-04 | 2/4 | 38 | +4.4e-04 / +4.4e-04 (1/1) | -4.1e-06 / -4.1e-06 (0/1) | +3.6e-04 / +3.6e-04 (1/1) | -2.2e-04 / -2.2e-04 (0/1) |

- **huge**: the baseline unit with a start pool (hexagonal starts only, successive halving, 15 % of the time) and
  jumps relaxed on discs of 8-13 r.
- **mix**: huge + surplus lattice sites deleted by energy (alternating with random deletion).
- **search** (`policy.search:search`): mix + the ratchet at E <= 1e-10 + budget counted in CPU seconds. The earlier
  arms were budgeted in wall seconds and got 53 s of CPU on the loaded machine, the baseline 61 s.
- **mixrace**: mix + the three best starts of different lattice orientation annealed for 12 % of the time each,
  the leader continues. 3 seeds.
- **poolgreedy**, **mixgreedy**: the two pools with the baseline's annealing (jump discs 3-6 r). 1 seed.
- **rex**: replica exchange over the target radius, ladder -1e-3, -3e-4, +1e-4 around the reference. 1 seed.

Other targets of the full set, 60 s, baseline 1 seed, `search` 2 seeds:

| target | baseline (1 seed) | search (2 seeds) | seconds to E = 0 |
|---|---|---|---|
| ccq:400 | -1.5e-04 | -5.4e-05 -2.5e-04 | - - |
| crc_200:281 | -3.1e-03 | +8.4e-06 -7.8e-05 | - - |
| crc_500:270 | -5.3e-03 | -3.7e-03 -4.1e-03 | - - |
| crc_600:252 | +2.5e-04 | +3.0e-04 +3.0e-04 | 8 9 |
| crc_800:215 | -2.6e-04 | +1.4e-08 +1.4e-08 | - - |
| crc_800:400 | -6.1e-03 | +6.0e-04 +4.1e-04 | 19 12 |
| crt:260 | -7.9e-04 | -6.8e-04 -7.7e-04 | - - |
| csc:230 | -2.7e-03 | -8.9e-06 -1.7e-05 | - - |

- long ccq:220: rel -4.11e-06, cpu 183 s, ratchets 0, t_solved None; best E at 30/60/120/240 s: 2.8e-05 9.2e-06 7.3e-06 7.3e-06
- long crc_700:330: rel -2.91e-04, cpu 183 s, ratchets 0, t_solved None; best E at 30/60/120/240 s: 1.9e-04 1.7e-04 1.7e-04 1.7e-04
- final: solved units 11; time to E = 0 (s): 16 28 35 44 53 18 20 20 21 25 51; work (1e6): 2.1 4.7 7.7 8.3 10.6 2.2 2.5 2.9 3.2 3.4 8.8; ratchets 2 1 1 1 0 1 2 1 2 1 0

The same unit with the annealing loop replaced by the compiled engine of lab/engine (snapshot of 20:20,
`policy.search:unit_c`), 20 s of CPU, 2 seeds: does what was found in Python survive 100 times more moves?

| arm | mean best | mean median | beat | CPU s | crt:216 | ccq:220 | crc_300:245 | crc_700:330 |
|---|---:|---:|---:|---:|---|---|---|---|
| random deletion, engine defaults (discs 2.5-4.5 r) | -1.33e-03 | -1.51e-03 | 1/8 | 19 | -1.4e-03 / -1.4e-03 (0/2) | -2.1e-03 / -2.5e-03 (0/2) | +5.2e-06 / -3.0e-04 (1/2) | -1.8e-03 / -1.8e-03 (0/2) |
| energy/random deletion, engine defaults | +9.60e-05 | -1.99e-04 | 3/8 | 18 | +5.8e-04 / +5.8e-04 (2/2) | -7.9e-04 / -7.9e-04 (0/2) | +8.7e-04 / +4.1e-04 (1/2) | -2.8e-04 / -9.9e-04 (0/2) |
| random deletion, discs 8-13 r | +1.98e-04 | -5.19e-05 | 4/8 | 19 | -1.1e-04 / -5.4e-04 (0/2) | +1.9e-05 / +1.9e-05 (2/2) | +1.2e-03 / +9.4e-04 (2/2) | -3.0e-04 / -6.2e-04 (0/2) |
| energy/random deletion, discs 8-13 r | +3.91e-04 | +2.71e-04 | 5/8 | 19 | +5.8e-04 / +5.7e-04 (2/2) | +1.6e-05 / -2.0e-04 (1/2) | +1.2e-03 / +1.1e-03 (2/2) | -2.6e-04 / -3.5e-04 (0/2) |

## 3. Ablation of the annealing policy

One factor at a time on 8 fixed starts (4 targets x 2 starts, each the best of 40 lattice starts with random
deletion), 40 s, target radius reference x (1 + 1e-4). E = overlap energy after a full relaxation (units r^2),
"solved" = E < 1e-9. Paired difference against `greedy` from the same start; "better / worse" counts starts with
more than 0.05 difference. `work` = function evaluations x circles relaxed, the cost model of a compiled engine.
`greedy2` is `greedy` run a second time: the spread between the two is the noise level of this table.

| policy | change against the baseline policy | runs | median log10 E | solved | median paired d log10 E | better / worse | median rel. gap after polish | moves in 40 s | work 1e6 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| huge-gconf | 8-13 r + global check of the best 15 % | 8 | -4.10 | 1 | -0.77 | 7 / 1 | -2.2e-04 | 335 | 6.9 |
| huge-metro | 8-13 r + Metropolis T = 1e-4 | 8 | -4.07 | 0 | -0.93 | 6 / 2 | -2.2e-04 | 431 | 8.6 |
| hugereg | jump discs 8-13 r | 8 | -4.03 | 1 | -0.72 | 6 / 0 | -2.3e-04 | 538 | 10.0 |
| huge-thr | 8-13 r + threshold 1e-4, rollback | 8 | -3.72 | 1 | -0.71 | 6 / 2 | -4.3e-04 | 489 | 9.8 |
| huge-p3 | 8-13 r, energy exponent 3 | 8 | -3.56 | 1 | -0.42 | 5 / 2 | -5.2e-04 | 441 | 8.2 |
| global | every jump relaxed over all circles | 8 | -3.47 | 1 | -0.57 | 7 / 1 | -5.4e-04 | 281 | 14.5 |
| bigreg | jump discs 5-9 r | 8 | -3.44 | 1 | -0.24 | 5 / 2 | -6.7e-04 | 772 | - |
| huge-p1.5 | 8-13 r, energy exponent 1.5 | 8 | -3.34 | 0 | -0.20 | 6 / 1 | -7.6e-04 | 340 | 7.5 |
| thr1e-3 | threshold 1e-3 decaying, rollback to best | 8 | -2.96 | 1 | -0.09 | 4 / 3 | -1.1e-03 | 754 | 4.1 |
| metro1e-4 | Metropolis T = 1e-4 | 8 | -2.96 | 1 | -0.00 | 3 / 3 | -1.0e-03 | 947 | 4.8 |
| gconf15 | local screen (best 15 %) then global check | 8 | -2.95 | 1 | -0.00 | 3 / 1 | -1.1e-03 | 970 | - |
| row | 15 % row flips (half-site shift of a whole row) | 8 | -2.95 | 0 | -0.00 | 3 / 3 | -1.0e-03 | 1012 | 4.6 |
| nomelt | jumps only | 8 | -2.95 | 1 | -0.01 | 3 / 3 | -1.1e-03 | 1014 | 4.7 |
| greedy2 |  | 8 | -2.81 | 0 | +0.04 | 3 / 4 | -1.3e-03 | 911 | 3.7 |
| greedy | baseline policy: jump discs 3-6 r, greedy | 8 | -2.80 | 0 | +0.00 | 0 / 0 | -1.2e-03 | 1037 | - |
| strip | 30 % jumps relaxed on strips along the rows (8-16 r long) | 8 | -2.80 | 0 | -0.00 | 2 / 3 | -1.2e-03 | 961 | - |

At equal work instead of equal time (energy read off the traces at 4e6 work, about what `greedy` spends in 40 s):

```
variant       runs median dlog10E @2M           @4M work (negative = lower energy than greedy at the same work)
bigreg           1    -5.65 (1/0 of 1)    -5.58 (1/0 of 1)
global           8    -0.36 (5/1 of 8)    -0.20 (6/2 of 8)
huge-gconf       8    -0.39 (7/0 of 8)    -0.58 (8/0 of 8)
huge-metro       8    -0.09 (4/2 of 8)    -0.50 (6/2 of 8)
huge-p1.5        8    +0.02 (2/2 of 8)    -0.10 (5/2 of 8)
huge-p3          8    -0.02 (3/0 of 8)    +0.00 (3/1 of 8)
huge-thr         8    -0.02 (3/1 of 8)    -0.44 (6/1 of 8)
hugereg          8    +0.00 (2/1 of 8)    -0.64 (7/0 of 8)
nomelt           3    +0.00 (0/0 of 3)    +0.00 (1/0 of 3)
greedy: moves per 1e6 work: 244;  hugereg: 54
```

Energy gained per trial, by move kind (sum of the *local* energy differences of accepted moves; greedy runs only):

| move | relaxed region | trials | accepted | energy gained per 100 trials |
|---|---|---:|---:|---:|
| jump | all circles | 1329 | 6.9 % | 2.5e-03 |
| jump | discs 3-6 r | 28832 | 4.4 % | 1.1e-04 |
| jump | discs 5-9 r | 3753 | 3.4 % | 3.1e-04 |
| jump | discs 8-13 r | 4248 | 6.4 % | 6.3e-04 |
| melt | disc 2.5-7 r | 21553 | 25.8 % | 1.1e-04 |
| row | the row and its two neighbours | 693 | 21.4 % | 7.0e-05 |
| strip | strips + discs 3 r | 2244 | 3.5 % | 1.5e-04 |

## 4. What the measurements say

1. **A jump must be relaxed far around it.** Replaying accepted jumps of one run and judging each with discs of
   4, 6 and 9 r gave, for the jump that unlocked the start, local energy changes of +1.8e-1, +6.5e-3 and -2.8e-4
   (the full relaxation: -4.5e-4; the total energy was 8e-4). The holes are never vacancies: accepted jumps go
   into holes of depth 1.29-1.82 (median 1.40; 2.0 takes a circle), so a jump pushes a circle into a full row
   and both rows have to re-space over their length. With discs of 3-6 r the greedy rule rejects exactly the
   moves that matter. Relaxing everything after every jump is not needed (`global`: twice the work, no gain).
2. **Delete the surplus lattice sites by energy, not at random.** A cut lattice has M > n sites (about 5 % too many
   here). Removing the most compressed circles a quarter of the surplus at a time, with 40 L-BFGS iterations in
   between, costs 2.4 times a random deletion per start and gives, for the best start of a 10 s pool polished
   without any annealing: ccq:220 -1.2e-4 against -8.2e-4, crt:216 -9.3e-5 against -1.4e-3, crc_300:245 -5.8e-4
   against -2.2e-3; crc_700:330 -7.1e-4 against -3.8e-4 (random better there, hence the alternation).
3. **Progress is a handful of rare events.** A 40 s run has 3.6 drops of more than 20 % in its best energy, with a
   median of 43 trials between two of them (90 %: 192). In between nothing happens. More trials per second is
   therefore worth exactly its factor, and any proposal rule that wastes trials costs in proportion.
4. **Which trials are wasted.** 64-72 % of the *accepted* moves gain less than 1e-9 (numerical noise). The donor's
   energy rank does not predict a productive jump (median rank 116 of about 250 circles; a uniform draw would
   give 125), while the hole rank does (holes 1-8 of 25 carry 92 % of the gain) and so does distance (58 % of
   the gain from jumps shorter than 6 r, 16 % from jumps longer than 12 r).
5. **Runs fall into a few attractors, and the start decides which.** Of 28 annealing runs on ccq:220, 8 ended at a
   gap of -7.860e-4 and 6 at -4.0e-6 (equal to 4 digits); on crt:216, 7 ended at -1.412e-3. One crt:216 start
   was solved by six policies, the other by none. Final states with the same lattice orientation and number of
   rows (`coarse_family`) share their fate: crt:216 states with orientation 10 degrees and 15 rows all sit at -1.41e-3,
   the two families at 30 degrees hold every success. In the rectangles no two of 28 runs ended at the same radius.
6. **The energy after a short relaxation does not rank families.** crc_700 n = 330: the record of Moki & Julio has
   its rows along the long side (17 rows of 19 and 20); every start our pool selected has them along the short
   side (24 columns of 13 and 14), because that family relaxes to a lower energy at first. None of 30 annealed
   states left it; all ended between -1.0e-3 and -2.2e-3 while the baseline, whose pool is less selective,
   reached -6.5e-4. Racing one start per orientation did not repair this in 60 s (same result as without the race).
7. **Acceptance is secondary.** With small regions, threshold and Metropolis acceptance rescue some starts (they
   trigger the periodic global relaxation more often) but the medians do not move. With large regions greedy is at
   least as good, and a fixed temperature of 1e-4 keeps the walker from ever reaching E = 0.
8. **The ratchet pays for itself.** `search` differs from `mix` by the ratchet (and 2 s more CPU): on crt:216 the
   median gap went from +3.4e-4 to +5.0e-4, on crc_300:245 from +1.8e-4 to +3.1e-4. Solved units reach E = 0 after
   16-53 s (median 25 s, 2-11e6 work) and then ratchet once or twice; an unsolved unit never ratchets.
9. **Both main findings survive 100 times more moves.** With the compiled engine's own annealing (section 2, last
   table; 20 s, 2 seeds): engine defaults with random deletion 1 of 8 units above the reference (median gap
   -1.5e-3, 70,000 moves each); deletion by energy 3 of 8 (-2.0e-4); discs of 8-13 r 4 of 8 (-5e-5, 10,000 moves
   each: 7 times fewer moves, each relaxed further); both 5 of 8 (+2.7e-4). The small-region arm ends in the
   attractors of point 5 (crt:216 -1.41e-3 twice, crc_700:330 -1.79e-3 twice) however many moves it makes.
   ccq:220, never beaten in Python, is beaten by the large-region arms in 3 of 4 units (+1.9e-5): both units with
   random deletion, one of the two with the mixed pool (the other ends in a different family at -4.2e-4). The
   lowest energy after the first relaxation is not always the right family (point 6): the pool should keep one
   candidate per (deletion rule, orientation) and race them.
10. **Neighbour transplants did not beat a fresh unit here.** Our own records at crt n = 216 and crc_300 n = 245,
   with the most compressed circle deleted or a circle inserted in the deepest hole, annealed for 60 s against
   a fresh unit of 60 s on the same target (1 seed each): n = 215: -8.0e-5 against **+2.1e-4**; 217: -1.0e-3 against
   -2.7e-4; 244: -7.0e-4 against -5.6e-4; 246: -5.1e-4 against -7.1e-4. Worse in 3 of 4, never above the
   reference. Moki & Julio's transplants started from polished published packings; a lattice pool with deletion
   by energy already is a "larger packing minus its worst circles". Four pairs: a first look, not a verdict on
   the cascade rule of section 6.3, whose statistical support (neighbours of a beaten target are beaten twice as
   often) does not depend on the transplant itself.
11. **A race between lattice orientations changes nothing at 60 s** (`mixrace` against `mix`: same mean best, same
   median, 5 of 12 against 10 of 24 units above the reference).
12. **Continuing an unsolved unit is wasted.** `search` for 200 s instead of 60 s on the two targets it never solves:
   ccq:220 best energy 2.8e-5 at 30 s, 9.2e-6 at 60 s, 7.3e-6 at 120 s and at 200 s (gap -4.1e-6, the attractor
   of point 5); crc_700:330 1.9e-4, 1.7e-4, 1.7e-4, 1.7e-4 (gap -2.9e-4). Solved units are solved early (median
   25 s; 8-19 s on the extra targets). So: short units, and after a failure another start, not more of the same.
13. **Energy exponent.** Relaxing and judging moves with sum v^1.5 or sum v^3 instead of v^2 (same regions): median
   log10 E -3.34 and -3.56 against -4.03, solved 0 and 1 of 8 against 1. No gain from changing the formulation.
14. **Replica exchange over the target radius** (three replicas, zero temperature, 1 seed): the same two targets
   solved as by `search` (crt:216 +4.4e-4 after 20 s, crc_300:245 +3.6e-4 after 23 s), the same two attractors
   on the others (ccq:220 -4.1e-6, crc_700:330 -2.2e-4), 1-4 exchanges per unit. Not better, not worse; the
   looser replicas do not find another family either. A version with a temperature is the untested one.

## 5. What the logs say about allocating time

Sources: `runs/weekend/state.sqlite` (read-only; 81,352 finished units, 2,413 targets, 8,144 CPU hours, n <= 200,
multi-start global method) and the running large-n search (313 units, one per target). Scripts: `out/hazard_fit.py`,
`out/hazard2.py`.

**The first unit on a target is worth many later ones.** Share of targets (n >= 100) first beaten at unit k, among
those still unbeaten:

| unit index | 1 | 2-3 | 4-7 | 8-15 | 16-31 | 32-63 |
|---|---:|---:|---:|---:|---:|---:|
| hazard per unit | 5.6 % | 1.9 % | 0.83 % | 0.82 % | 0.47 % | 0.22 % |

A beta-geometric model fits it (a = 0.089, b = 1.94; log-likelihood -1479 against -1591 for a constant rate):
hazard after m failed units = a / (a + b + m). The running large-n search agrees on the first unit: 17 of 313
beaten (5.4 %). A U-shaped prior like this one means targets are either easy or nearly hopeless for the method
at hand; the benchmark here shows the same split with the new unit (crt:216 6/6, crc_300:245 4/6, ccq:220 0/6,
crc_700:330 0/6).

**75 % of the weekend CPU went to targets that were never beaten.**

**What predicts a success** (n >= 100; 13,038 resampled prefixes of 3-12 units, outcome = a unit of the next 8
beats the reference; base rate 6.6 %):

| predictor | effect |
|---|---|
| best gap so far above -3e-4 (the driver's present "near miss") | 11.3 % against 5.4 %: x2.1 (AUC 0.62) |
| gap measured in units of the target's own spread of unit results | weaker (AUC 0.56): the scale-free version does not help |
| units already spent | coefficient -0.66 on log m in a logistic fit: the main effect |
| neighbour n +- 1 already beaten | 40 % of such targets are beaten against 19 %: x2.1 (n +- 2: 33 % against 21 %) |
| table | crc_800 0.39, crc_700 0.33, crc_600 0.31, csc 0.31, crt 0.27, crc_400 0.26, ccq 0.25, crc_500 0.24, crc_300 0.18, crc_200 0.08, crc_100 0.06 (share ever beaten) |
| n | 0.16 at n = 100-124, rising to 0.32 at n = 175-200 |

Far misses still succeed (6.5 % for targets whose best is 2.4e-3 below the reference): records arrive by a jump
to another structure, not by creeping up, so a near miss is a weak signal and a far miss is not a verdict.

**Shape of the unit results.** At n = 150-200 only 1.5 % of a target's units reach its best value (93 % at
n < 50): at large n the search is nowhere near saturation, and the expected shortfall of the best of k units to
the final best falls from 1.9e-3 (k = 1) to 7e-4 (k = 8) and 2e-4 (k = 32).

## 6. Design of the driver, as far as the Python measurements go

Superseded by 8.4 for the compiled engine; kept because the allocation rule (6.3) and the reasons behind the
unit (6.1) carry over.

### 6.1 The unit

```
unit(target, kind, budget)
  start     fresh       lattice pool, 15 % of the budget: hexagonal rows along each wall (80 %) or rotated at random,
                        surplus sites deleted by energy and at random in alternation, 60 L-BFGS iterations each,
                        best third relaxed to 250, lowest energy wins (one survivor per lattice orientation if raced)
            elite       a stored state of this target, drawn with rank ~ u^2, never two with dissimilarity < 0.01
            transplant  the best state of n +- 1..3 with the most compressed circles deleted or the deepest holes filled
  anneal    target r_t = max(reference, own best) * (1 + 1e-4), greedy on the energy difference, gain floor 1e-9
            60 %  jump   donor -> hole; holes: the 25 deepest distinct, rank ~ Exp(4); donor: energy-weighted (70 %)
                         or within 5 r of the hole (30 %); relax the discs of 8-13 r around hole and old site
            40 %  melt   shake a disc of 2.5-7 r by 0.15-1 r, relax it
            global relaxation every 20 accepted moves
  ratchet   when E <= 1e-10: polish, r_t = r * (1 + 1e-4), continue from the polished state
  finish    polish, recompute r, exact verifier, save
```

The two parameters that carry the gain are the relaxed region and the deletion rule; the rest is the baseline.
Row flips (10 % of the moves) and Metropolis / threshold acceptance are optional: section 3 has their numbers.

### 6.2 Budget in work, not seconds

`Engine.work` counts function evaluations times circles relaxed. One 60 s Python unit is about 8e6 of it at
n = 220-330. The compiled engine does the same work in a fraction of a second, so units should be given a work
budget and the allocation rule below should be fed (work spent, success) pairs. Per unit of work the large
region is still better (section 3); it is not a Python artefact.

### 6.3 Which target gets the next unit

Play the target with the largest estimated probability that its next unit beats the reference (all units cost
the same). With a hazard that falls after every failure this myopic rule is the optimal search policy.

```
h(k) = p0(table, n-band) * b / (b + m_k) * L_k
  p0   (1 + first-unit successes in the group) / (20 + first units in the group)     prior 5 %, learned online
  b    2 failed units halve the hazard                                               (fitted: b = 1.94)
  m_k  units spent on k without success
  L_k  2.1 if k's best is within 3e-4 of the reference
       x 2.1 if n +- 1 was beaten after k's last unit (then the unit is a transplant from it), x 1.6 for n +- 2
  beaten targets: retired, except one transplant-driven unit when a neighbour improves
```

Consequences: (1) one unit on every target before any second unit (the first unit is worth 3 second units and
12 thirtieth units); (2) a target that has failed 10 units has a hazard below 1 % per unit and is only revived
by a neighbour's success or by a new kind of seed; (3) tables are not equal (crc_100 and crc_200 pay a fifth of
crc_700 and crc_800 at n <= 200), so p0 must be learned per group rather than fixed.

Kind of unit: first unit fresh; afterwards transplant if a neighbour was beaten since the last unit, else fresh
with probability 0.7 and elite with 0.3 while the elite's family has not yet failed twice (section 4, point 5).

### 6.4 Population per target

Keep up to 6 states with `Elite` (nearest-member replacement under `dissimilarity`, cut 0.01: equal states are
below 0.005 in 69 % of the pairs we have, different ones below 0.01 in 2 %). Record `coarse_family` (lattice
orientation, number of rows) of every unit's start and end: a family whose units all end at the same radius is
an attractor and should not receive more elite units; that needs fresh seeds of another family.

### 6.5 Next experiments as seen from the Python measurements (see 8.5 for the compiled engine)

1. Port the two findings to the compiled engine's own unit: done in 8.3. On that unit the large region does not
   carry over and deletion by energy is neutral; both mattered for a single long anneal per unit.
2. Seeds of the family the pool cannot see: closed-form strained row lattices along *each* side (alternating
   n / n - 1, shifted; Moki & Julio's `lattice_families.py`), with M = n .. n + 6 circles and deletion by energy.
   crc_700 n = 330 is the test case.
3. Enumerate instead of sampling: for the 8 deepest holes, relax the jump of each of the k nearest circles and of
   a few distant ones, take the best (TSGO), with a gain floor and a tabu on the last donors. Our move log
   supports the hole side of that rule and not the "highest energy donor" side.
4. Early rejection: most relaxations end in a rejection after about 100 evaluations. Record the energy after 20
   and 40 evaluations for accepted and rejected trials and stop the hopeless ones; this divides the cost of the
   large region, which is its only drawback.
5. Replica exchange with a temperature (not the zero-temperature version tried here) and event-chain moves along
   rows: the method that currently takes the circle and square records at N = 400-1000 (`LITERATURE.md` section 3).
6. The squeeze loop of HAMSP around the final polish (target x (1 + 1e-10), kicks of 0.05 and 0.15 diameter).
7. Transplant cascades in the driver (rule 6.3), then cut-and-splice restricted to parents of the same
   `coarse_family` (the seam of two different families is a grain boundary).

## 7. Caveats

- Four targets (n = 216-330), 60 s, pure Python: about 500-1,000 moves per unit. A compiled engine reaches that
  in under a second; which policy wins after 100,000 moves is not answered by the annealing ablation. The compiled
  check in section 2 covers only the two main findings.
- The annealing ablation has 8 starts per policy and all of them come from the *random-deletion* pool. Differences
  below about 0.3 in log10 E are inside the noise (compare `greedy` with `greedy2`).
- For about two minutes (19:58-20:00, two episodes) 6 of my processes ran instead of 3, through a faulty job
  queue of mine, and a few smoke tests of 10-15 s ran as a fourth process. The `hugereg` runs started then were
  repeated; six batch-1 runs (`gconf15`, `thr1e-3`) overlapped and may have a few percent fewer moves.
- Section 8 rests on 5 targets, 2 elites each and 10 to 30 half-units per operator: enough to separate
  "never" from "sometimes", not to rank the operators that sometimes work.
- The allocation numbers come from the n <= 200 campaign with the old method; the new unit changes p0 (it has to be
  re-estimated online, which rule 6.3 does) but probably not the shape (first unit worth many later ones).

## 8. Above the single anneal, on the compiled engine (added 21:15-22:15)

The compiled engine (`circlepack/cengine.py`, `_engine.c`, final version copied from lab/engine and built here with
the one gcc command) makes about 2,000 moves per second. Its unit `cengine.search` (successive halving over about
100 lattice starts, each annealed for a fraction of a second, temperature tied to the best energy so far) is the
baseline from here on: 38 of 48 units of the full set above the reference at 60 s of CPU
(`lab/engine/work/bench_full60.json`). Everything in this section calls `anneal_c` / `cengine.search` and is
compared at equal CPU time. Code: `policy/above.py`; scripts `out/exp_elite.py`, `out/exp_stage2.py`,
`out/bench2_agg.py`, `out/stage2_agg.py`.

### 8.1 Where the engine's unit stands

From its own benchmark (12 targets x 4 seeds, 60 s):

- a first unit is above the reference with probability 0.79; a unit after one failure 0.33; after two 0.25;
- 23 of 72 pairs of units of one target end in *the same packing* (radius equal to 2e-8): crt:216, crc_800:215 and
  csc:230 give one packing in 4 of 4 units (csc:230 the reference's own, gap -3e-8), while crc_200:281,
  crc_300:245, crc_600:252, crc_700:330 and crc_800:400 give four different ones;
- on 7 of 12 targets the best packing was reached by one unit only: there another unit of the same kind still
  has a fair chance of a better packing; on the three saturated ones it has none.

### 8.2 What to do with the next 30 s on a target whose unit has finished

Five targets with headroom or saturation (crt:260, ccq:220, crc_500:270, crc_700:330, csc:230), two elites each
(60 s engine units, seeds 300 and 301). Every operator gets 30 s of CPU from the elite; a kick is followed by an
anneal of n/220 s at a target 1e-4 above the elite's radius, the walker moves to a child of lower energy, and a
child that reaches the target raises it (the same ratchet as the engine's). Control: another engine unit of 30 s
with a new seed, the better of the two packings kept.

| next 30 s spent on | units | radius improved | gain in gap where improved | children per unit | children with lower energy / reaching the target |
|---|---:|---:|---|---:|---:|
| fresh: another engine unit, new seed (control) | 16 | 2 | crc_500:270 +1.4e-05, crt:260 +3.3e-04 | - | - / 3 |
| seeded: engine unit with 40 % of its arms derived from the elite (mirror splice, row count, transplant) | 10 | 3 | crt:260 +2.6e-05, crc_500:270 +1.4e-05, crc_700:330 +6.5e-05 | - | - / 1 |
| sym: splice with a mirror image | 30 | 2 | crt:260 +3.3e-04, crc_700:330 +5.2e-04 | 24 | 40 / 6 |
| rowcount: one row dissolved into the others | 16 | 1 | crc_700:330 +2.4e-04 | 22 | 8 / 1 |
| tp: transplant from n - 1, n + 1 | 16 | 2 | crt:260 +4.7e-04, crt:260 +4.7e-04 | 23 | 8 / 6 |
| row: row / block glide by half a site | 10 | 0 | - | 24 | 24 / 0 |
| reloc: 1-3 least held circles into deep holes | 10 | 0 | - | 24 | 76 / 0 |
| splice: splice with the other elite | 10 | 0 | - | 24 | 8 / 0 |
| rex: replica ladder in the target radius | 10 | 0 | - | 52 | 0 / 0 |

elites (60 s engine unit, seeds 300, 301): crt:260 +1.7e-04 +6.4e-04; ccq:220 +1.9e-05 +2.6e-10; crc_500:270 -6.4e-05 -5.0e-05; crc_700:330 -1.0e-04 -2.9e-04; csc:230 -4.6e-09 -3.0e-08

### 8.3 Variants of the unit itself

60 s of CPU, seeds 200 and 201 (the engine's benchmark seeds, so its own results are the paired control).

| arm | crt:260 | ccq:220 | crc_500:270 | crc_700:330 | csc:230 | units above ref | better / equal / worse than the engine, same seed | CPU s |
|---|---|---|---|---|---|---:|---:|---:|
| engine `search` (4 seeds) | +6.4e-04 +2.8e-05 +2.8e-05 +1.0e-05 | +3.5e-06 +3.5e-06 +1.9e-05 +2.6e-10 | +7.5e-05 -5.0e-05 +7.5e-05 -5.0e-05 | -3.0e-04 -1.3e-05 -2.5e-04 +1.4e-04 | -3.0e-08 -3.0e-08 -3.0e-08 -3.2e-08 | 10/20 | | 59 |
| ils_row | -3.0e-05 +2.8e-05 | +3.5e-06 +2.6e-10 | -1.2e-03 -1.7e-04 | -3.8e-04 -5.8e-04 | -3.2e-08 -3.0e-08 | 2/10 | 0 / 4 / 6 | 58 |
| edel | -1.6e-06 +1.0e-05 | +1.9e-05 +1.9e-05 | -5.0e-05 -6.4e-05 | -2.9e-04 -1.5e-04 | -3.0e-08 -3.2e-08 | 3/10 | 3 / 2 / 5 | 59 |
| strain3 | +6.4e-04 +6.4e-04 | +2.6e-10 +1.9e-05 | -2.7e-15 +7.5e-05 | -1.4e-04 -1.4e-04 | -3.2e-08 -3.0e-08 | 4/10 | 4 / 2 / 4 | 58 |
| portfolio | +1.7e-04 +6.1e-04 | +1.9e-05 +1.9e-05 | -5.0e-05 +7.5e-05 | -1.0e-04 -1.5e-04 | -6.0e-09 -3.0e-08 | 5/10 | 5 / 2 / 3 | 59 |
| huge | +5.0e-04 +1.8e-04 | +3.5e-06 +1.9e-05 | +5.2e-05 +7.5e-05 | -3.9e-04 -2.4e-05 | -5.1e-06 -3.0e-08 | 6/10 | 3 / 2 / 5 | 59 |
| strat | +6.1e-04 +2.8e-05 | +2.6e-10 +1.9e-05 | +7.5e-05 -1.1e-04 | -2.2e-04 -2.5e-05 | -5.1e-06 -3.0e-08 | 4/10 | 2 / 3 / 5 | 59 |

- ils_row: second stage raised the radius in 0 of 10 units; gains over the first stage: -; kicks per unit 26, lower-energy children 15%

- **ils_row**: engine unit for 30 s, then row glides for 30 s (the two-stage form of 8.2).
- **edel**: the engine's unit with hexagonal seeds whose surplus sites are deleted by energy (section 4, point 2).
- **strain3**: ... and with the rows stretched by up to 3 % along and across before the cut.
- **portfolio**: arms drawn in equal shares from the engine's lattice, edel and strain3.
- **huge**: the engine's unit with jumps relaxed on discs of 8-13 r (section 4, point 1).
- **strat**: successive halving keeps the best arm of every lattice orientation before the second best of any.
- `above.fp` (halving that drops structural duplicates by `dissimilarity` instead of equal energies) is written
  and smoke-tested but was not benchmarked for lack of time.

What the two tables say:

1. **Nothing that perturbs a converged packing and anneals again improves it.** Row and block glides (240
   children), relocation of the least held circles (240), cut-and-splice of the two elites of a target (240)
   and a ladder of target radii with exchanges (520 rounds, not one exchange accepted): 0 of 10 units each. The
   children relax back into the parent's basin or a worse one; the two-stage unit `ils_row` only loses the half
   of the time it takes from the halving (0 better, 4 equal, 6 worse than the engine at the same seed).
2. **Operators that change the family sometimes do, and where they do it is on the hard targets.** Splice with a
   mirror image: 2 of 30 units, but one of them lifts crc_700:330 from -1.0e-4 to **+4.2e-4**, the best value any
   run here has reached on that target (the engine's unit: above the reference in 1 of 4 units, best +1.4e-4).
   Row dissolved into the others: 1 of 16 (crc_700:330 to +1.3e-4). Transplant from n +- 1: 2 of 16, both at
   crt:260 (from +1.7e-4 to +6.4e-4, the value 1 of 4 engine units finds; the neighbour n = 261 stood at +6.6e-4
   against its own reference, the neighbours of the other targets were below theirs and gave nothing).
3. **A fresh unit is as good as any single operator**: 2 of 16 improve (mirror splice 2 of 30, transplant 2 of 16,
   row count 1 of 16). The family-changing operators reach packings that fresh lattices reach rarely, so they
   belong in the mixture of arms rather than in a stage of their own: `seeded` (40 % of the arms of a 30 s engine
   unit derived from the elite) improves 3 of 10 units, the highest rate of the table, with smaller gains.
   With 10 to 30 units per row none of these rates differs significantly from another; "never" against
   "sometimes" is what the table establishes.
4. **Seeds.** `strain3` (strained rows, deletion by energy) as the *only* generator puts 4 of 10 units above the
   reference against the engine's 5 at the same seeds, and reaches other packings: crt:260 +6.4e-4 in both units
   (engine: 1 of 4), ccq:220 +1.9e-5 in one, crc_500:270 the reference's own packing to 3e-15 in one.
5. **A portfolio of seed generators is level with the engine's own lattice, perhaps ahead**: 5 of 10 units above
   the reference for both; a higher radius than the engine at the same seed in 5 units, equal in 2, lower in 3
   (not significant with 10 pairs). Deletion by energy alone (`edel`): 3 / 2 / 5, no gain: the engine's lattice
   already confines its surplus sites to the last rows, which was the point of that rule.
6. **The large relaxed region does not carry over to the engine's unit** (`huge`): 6 of 10 units above the
   reference against 5, but a lower radius than the engine in 5 pairs and a higher one in 3. In Python it was
   the main effect, and it still was with one long compiled anneal per unit (section 2). With a hundred arms and
   a temperature tied to the energy, an arm needs many cheap moves more than far-reaching ones.
7. **Stratifying the halving by lattice orientation does not help** (`strat`: 2 better, 3 equal, 5 worse). The
   halving already keeps arms of different energies; what is missing is not survival of families but their
   presence among the starts.

### 8.4 Driver for this regime

**The unit stays the engine's `search`.** What changes is where its arms come from and which target gets it.

1. *Pass 1: one 60 s unit on every target* (1,559 targets, 26 CPU hours). Arms from a portfolio of seed
   generators (8.3), not from one. Expect about four targets in five above the reference.
2. *State per target:* every unit's packing with its radius; packings are the same when their radii agree to
   2e-8 (or `dissimilarity` < 0.005). Keep w = number of distinct packings, N1 = number seen exactly once,
   M = units, and up to 6 distinct packings (`pop.Elite`).
3. *The next unit goes to the target with the largest*

   ```
   index = (N1 + 1) / (M + 2)  *  1 / (w + 1)  *  weight
           chance of a packing     chance that a new      1    target not above the reference
           not seen before         one is the best        0.3  target above it (margin only)
                                                          x 2  a neighbour n +- 1 has a larger gap than this target
   ```

   No fitted constant. It gives 0.33 after one unit and 0.25 after two different results; the measured chances
   that a unit beats the reference after one and two failed units are 0.33 and 0.25 (8.1): the same size, which
   is all that is claimed. After two equal results it gives 0.125, after four equal ones 0.08 (crt:216, csc:230),
   after four different ones 0.17 (crc_700:330). A target whose units keep returning one packing is left alone
   until a new kind of arm exists for it.
4. *A further unit on a target is not a copy of the first.* 40 % of its arms are derived from the stored
   packings by the family-changing operators of 8.2: splice with a mirror image, a row dissolved into the
   others, a transplant from n +- 1 (only from a neighbour whose gap is larger than the target's own; at crt:260
   the neighbour stood at +6.6e-4 and the elite at +1.7e-4). The rest are fresh arms. The halving ranks them
   together (`above.seeded`). Row glides, relocation of loose circles, splicing two elites of the same target and
   a zero-temperature ladder of target radii are left out: 0 of 10 units each.
5. *Seed generators as a bandit.* Per table, keep for each generator (engine lattice, deletion by energy,
   strained rows at 3 % and 6 %, the closed-form families of lab/seeds, elite-derived arms) how often it
   supplied the winning arm of a unit, and draw the shares of the next unit from those counts (Thompson sampling
   with a floor of 10 % per generator). This needs one change in `cengine.search`: carry the generator's name
   with each arm and report the winner's.
6. *Neighbour cascade.* When a target improves, its neighbours n +- 1, n +- 2 get the factor 2 of the index and a
   transplant arm from it. (Weekend log: neighbours of a beaten target are beaten 2.1 times as often.)
7. *Stop rule per target:* index below 0.05 and no new generator since its last unit.

What we did not measure and the driver should log from the first day: the time at which each unit first reaches
its final packing (to shorten the unit), the generator of the winning arm (point 5), and the fingerprint of every
unit's result (points 2 and 3).

### 8.5 Next, in this regime

1. Carry the generator's name with each arm in `cengine.search`, report the winner's, and run the portfolio with
   shares learned per table (8.4, point 5). One hour of work, and it turns every unit into evidence.
2. Symmetric seeds made directly: lattices placed so that a mirror axis of the container is a mirror axis of the
   lattice (two offsets per orientation). The mirror splice paid on the hardest target; a generator is cheaper.
3. A transplant sweep along n driven by the gap: wherever gap(n +- 1) > gap(n), a `seeded` unit with that neighbour.
4. `seeded` at 60 s on the targets that failed twice, against a fresh 60 s unit, 4 seeds: the rule of 8.4 point 4
   rests on 10 units.
5. Replica exchange with a temperature and chain moves, the one large-N method of the literature not tried.

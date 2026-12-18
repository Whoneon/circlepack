# Literature for the search policy (lab/policy, 17 December 2026)

> **Research note, kept as written.** This file documents the work of 17 December 2026 that led to
> circlepack 0.2.0. Paths such as `lab/...`, `policy/...`, `runs/...` and `external/...` refer to the
> working tree of that week, not to this repository. Of the experimental policy code described here only
> the structural fingerprints were kept (`circlepack/fingerprint.py`); the compiled engine, the seeds and
> the driver that came out of these measurements are `circlepack/cengine.py`, `seeds.py`, `seedrace.py`
> and `driver.py`. User documentation: [docs/en/large-n.md](../en/large-n.md).

Scope: methods for 100-1000 equal circles in a fixed convex container, read for *testable* search-level ideas.
What we measured on our own code is in `DESIGN.md`; section 9 here maps every idea to its status.

Provenance tags, kept from the reading notes:
**[read]** the paper's own text was read; **[extract]** full text fetched, numbers pulled out by a summarising tool
(spot-check before quoting outside); **[abstract]**; **[secondary]** reported by another source named there;
**[memory]** unverified. "n.f." = looked for, not found. Unit caveat: the Lai/Hao/He papers use unit-radius
circles and a shrinking container, so a kick of "0.8" is 0.4 diameters.

## 1. The line closest to ours: fixed target size, overlap energy to zero (Lai, Hao et al.)

All four use E = sum max(0, 2r - d)^2 + squared wall violations, a target just beyond the incumbent, L-BFGS, and
feasibility at E < 1e-25. The difference from us: their move is a kick of *every* coordinate followed by a
*full* relaxation; nobody in this line relaxes only a neighbourhood.

| | IDTS | PBTS | HAMSP | TSGO |
|---|---|---|---|---|
| Reference | Lai, Hao, Yue, Lu, Fu, EJOR 299 (2022) 137 [read] | Lai, Hao, Xiao, Glover, INFORMS JoC 35 (2023) 725 [read] | Lai, Hao, Yue, Zhou, Comput. Oper. Res. 181 (2025) 107099 [read] | Lai, Lin, Hao, Wu, INFORMS JoC 37 (2025) 1018 [read, partial] |
| Container | circle | square, cube | circle, quadrant, semicircle, right triangle, 16-gon | non-convex regions, p <= 200 |
| Move | all coordinates +-0.4 diameter | that, or 50 rounds of (small kick + 5 normalised-gradient steps), amplitude x0.99 per round, start amplitude sinusoidal in 0.1-0.225 diameter | 10 x (kick 0.4 d + relax, no test) then monotonic hopping; near feasibility kicks of 0.05 d / 0.15 d | top-Q energy circles x Q best vacancies, all Q^2 jumps relaxed fully, best non-tabu taken even uphill, tenure 5-10 |
| Acceptance | dE < Th; Th x0.75 if accepts > rejects else /0.75 (about 50 %); dE = 0 counts as reject | same with factor 0.6 | monotonic | tabu |
| Target | R_best - dR, dR = max(0.7 dR, 1e-4) | density +1e-3 x rand while feasible, then at the incumbent | d_best + (size of the last gain), 0 after a failure | at the incumbent |
| Result | 136 of 320 improved (all N > 100), 175 matched; 2-12 h x 20 runs | 156 improved, 242 matched of 399 (148 of 200 at N = 201-400); 2-12 h x 20 | circle 69 of 96 hardest; quadrant 49/50, semicircle 47/50, triangle 47/50, 16-gon 46/50 at N = 151-200; 1-6 h x 20 | best result on 56 of 60 against 43 (basin hopping) and 40 (monotonic) in the same framework |

https://leria-info.univ-angers.fr/~jinkao.hao/papers/Laietal2021EJOR.pdf , .../LaietalJOC2023.pdf ,
.../LaietalCOR2025.pdf , .../LaietalJOC2024.pdf

Ablations worth knowing:
- HAMSP, "squeeze" polish (after a feasible state: target x (1 + 1e-10), weak kicks, repeat while it grows) against a
  single penalty polish, 32 hard circle instances: better best on 21, better average and success rate on all 32.
- HAMSP, accumulated moderate kicks against plain basin hopping of depth 20 / 200: best average on 27 / 0 / 9 instances.
- PBTS run-time distributions: one perturbation type reaches 100 % success where the other stays at 0 %, and the
  reverse on another instance; the hybrid is robust. No table.
- IDTS: insensitive to the target shrink factor and to the chain length 500-1500; sensitive only to the threshold
  factor (0.75 best on 8 of 15). IDTS hits the best known value in 1 of 20 runs on most hard instances (HAMSP's remark).
- IDTS two-phase relaxation (all pairs to |g| < 1e-2, then a frozen neighbour list to 1e-13): 3 s against 19 s at N = 1000.
- Iterated dynamic neighbourhood search on the sphere (Lai, Yue, Hao, Glover, Lu, Comput. Oper. Res. 151 (2023))
  [read, partial]: generate up to M = 6 neighbours, take the first improving one, else the best of M even if worse;
  M shrinks with stagnation. Better than basin hopping on 18 of 20 hard instances.

What transfers: (a) every one of these codes relaxes *all* circles after a move, which is where our baseline differs
most and where our largest measured gain came from (section 9, row 1); (b) acceptance-rate-controlled threshold;
(c) the squeeze loop around the final polish; (d) TSGO's deterministic Q x Q neighbourhood is our hole jump with
the sampling replaced by enumeration.

## 2. Other operations-research methods

- **Geometric batch optimisation**, Zhou, He, Zheng, Li, arXiv 2303.02650 [extract]: circles split by polar sector into
  k = 3-6 batches, BFGS on one batch with the rest frozen; neighbour list rebuilt lazily (deferral doubles while
  unchanged). 32-54 % less time at n = 500-1000 *against dense BFGS*; random batches were slower than no batching.
  Records: 10 of 21 at n = 300-320, 95 of 101 sampled n in 500-1000, 24-48 h x 10 runs, hit rate about 1 in 10.
  The number of candidates per step grows as -log10 E. Lesson for us: frozen-background blocks must be compact, and
  only a fifth of n in 500-1000 was ever sampled in the circle.
- **Quasi-physical quasi-human**, He, Ye, Wang, Liu, Comput. Oper. Res. 92 (2018) 26, arXiv 1611.02323 [extract]: the hop
  is a container shrunk to 0.30-0.965 R for 50-100 BFGS iterations, then restored (20 candidates per hop); it leaves a
  dense interior and a sparse rim, i.e. it carries free volume outward. 66 of 320 improved; neighbour lists 4x at n = 200.
- **Huang & Ye**, greedy vacancy search (Oper. Res. Lett. 38 (2010) 378) and elastic disks (EJOR 210 (2011) 474)
  [abstract]: 42 improved square instances N <= 200; 63 improved circle instances N <= 200. Vacancy move details n.f.
- **Monotonic / population basin hopping**: Addis, Locatelli, Schoen, INFORMS JoC 20 (2008) 516 [read]: max-min model
  with SNOPT, each coordinate resampled within +-0.5/sqrt(n), stop after 100 failures; population of 40. 32 improved
  square instances for n <= 130. Dissimilarity for packings: N(i) = number of disks within 1.5/sqrt(n) of disk i,
  H(k) = number of disks with N(i) = k, D(X, Y) = sum_k (k+1) |H_X(k) - H_Y(k)|. Grosso, Locatelli, Schoen, Math.
  Program. 110 (2007) 373 [read]: a child competes with its *nearest* parent if their dissimilarity is below a cut,
  otherwise with the worst member. LJ98: plain monotonic hopping 6 successes in 1000 runs (180,000 local searches expected).
- **Formulation space search**: Mladenovic, Plastria, Urosevic 2005 [memory]; Lopez & Beasley, EJOR 214 (2011) 512
  [abstract]: switch between Cartesian and polar coordinates when the NLP solver stalls. With a smooth penalty and
  L-BFGS the stationary points do not depend on coordinates, so the analogue for us is switching the *energy*
  (exponent, wall weight), which we tested (section 9).
- **Energy landscape paving**, Liu, Xue, Liu, Xu 2009 [memory]: histogram penalty on visited energies plus
  "most squeezed circle to a vacancy"; evidence only for unequal circles at small n.
- **Stoyan & Yaskov jump algorithm** [abstract, secondary]: radii become variables at a local optimum; lattice starts.
  Their lattice-initialised runs hold Packomania's N = 1077-1100, 1200, 1300, 1500, 3000-5000; IDTS needed 2-5.7 days
  per instance from random starts at N > 1000. Lattice starts decide at large N.
- **Amore & Morales**, Discrete Comput. Geom. 70 (2023) 249, arXiv 2102.01537 [extract]; **Amore**, Phys. Fluids 35
  (2023) 027130, arXiv 2212.12287 [extract]: energy sum (lambda / d^2)^s with s raised from about 1-9 to 1e6, border
  repulsion early; "shaking" = perturb, re-minimise from s = 1e2-1e3, accept if denser, shrink the amplitude when
  stalled; hole filling = border disks with fewest neighbours moved into holes. 155 square records for N = 171-649
  with 10 trials each; a state that is not dense at s = 1e3 almost never becomes dense at 1e6 (early rejection).
  Density fit rho(N) = pi/sqrt(12) + a1/sqrt(N) + a2/N per container: targets below the fitted curve are suspect.

## 3. Physics methods

- **Billiards (Lubachevsky-Stillinger)**. Lubachevsky & Graham, Discrete Comput. Geom. 18 (1997) 179 [read]: growth
  rate 1e-3 of the mean speed. n = 91: 1002 runs, the best packing 90 times (9 %). n = 127: 111 runs gave 111
  *distinct* packings, 14 better than the curved-hexagonal pattern. Beyond n = 91 the optimum is a hexagonal core
  with an irregular rim. Lubachevsky & Graham 2003 (rectangles of free aspect) [extract]: an exhaustive search over
  hexagonal / square-grid / hybrid row patterns with vacancies for all n <= 5000 needs at most five monovacancies;
  a hexagonal packing with a hole is never optimal because circles relax into it.
- **Event-chain Monte Carlo**. Bernard, Krauth, Wilson, Phys. Rev. E 80 (2009) 056704 [read]: a displaced disk passes
  its remaining displacement to the disk it hits; 6-20x over tuned local Metropolis at N = 64-4096, *nothing* for
  chains as short as the mean free path. Hollmer et al., J. Stat. Phys. 187 (2022) [extract]: escape time from a
  nearly jammed state with gaps eps: single moves 1/eps, straight chains eps^(-2/3), direction-changing chains
  log(1/eps). No paper uses event chains alone for record hunting.
- **Replica exchange + event chains** [secondary: Packomania's credits and Moki & Julio's notes; papers not
  retrieved]: Basurto, Gurin, Odriozola, J. Chem. Phys. 161 (2024) 044110 holds circle records for N of about
  332-716 and, with Specht, 402-450 and 548-993 (30 November 2026); Basurto, Gurin, Varga, Odriozola, Comput. Phys.
  Commun. 320 (2026) 109990 published 138 square packings at N = 405-999 that beat Moki & Julio's. The scheme of
  Odriozola, J. Chem. Phys. 131 (2009) 144107 [extract]: replicas at different pressures, swap probability
  min(1, exp(beta dP dV)), 70 replicas geometric in pressure. This is the only method that currently takes records
  from the optimisation codes at N = 400-1000. We tried only a zero-temperature ladder over the target radius
  (no gain, section 9); the version with a temperature and chain moves is untested.
- **Sequential LP**, Torquato & Jiao, Phys. Rev. E 82 (2010) 061302 [extract]: LP in displacements and cell strain,
  one linearised constraint per pair within an influence radius; radius 1.5 diameters gives disordered jammed
  states, 3.5-4 gives maximal density; move limits 0.05 (dense) to 0.5 (diverse) diameters. Not tied to
  steepest-descent directions. Our polish is this with contacts only.
- **Cluster physics**. Wales & Doye 1997 [read]: besides 5 x 5000-step runs, two *seeded* 200-step runs per size from
  the N - 1 and N + 1 optima (added atom moved alone for 100 steps; highest-energy atom deleted). LJ76, LJ77 and a
  new LJ78 were found only by seeding. Goedecker, minima hopping (2004) [read]: escape energy x1.02 when a known
  minimum recurs, /1.02 when a new one appears; with identical moves that feedback halves the minima visited on
  LJ38 (34,000 against 75,000), and low-barrier directed escapes are worth another factor 40-80. Shao, Cheng, Cai,
  dynamic lattice searching (2004) [abstract]: highest-energy atom to the lowest-energy vacant site, repeatedly;
  gain n.f. Deaven & Ho cut-and-splice (1995) [abstract]: gain n.f. Oganov & Valle fingerprints (2009) [abstract]:
  cosine distance of pair-distribution fingerprints, identical below about 0.008.
- **Defects in confined 2D crystals** [abstract]: vacancies and interstitials glide along lattice rows and turn only
  through an excited configuration (Libal et al. 2007; Pertsinidis & Ling 2001); a strip under growing misfit loses
  a whole row at a critical strain and the transition is hysteretic (Chui, Sengupta, Binder 2009-2012): small moves
  do not find a row-count change. In a circle the defects sit where the hexagonal core meets the rim (Kong,
  Partoens, Peeters 2003; Hopkins, Stillinger, Torquato 2010: bulk triangular zone plus ring surface zone to N = 348).

## 4. GPU and learned methods, 2023-2026

None found for equal circles at n >= 100 with reported records. AlphaEvolve-type benchmarks and "LLM-guided program
evolution ... 10 Packomania records for $28" (arXiv 2609.05093 [abstract]) treat the variable-radius square at
N = 26-32 and 101-114. GPU hard-disk Monte Carlo reaches 2e13 moves/hour but converges no faster per move than a
CPU event chain, which is about 1000x better per move [extract]. The two GPU uses that produced records are our
competitors' (section 6).

## 5. Allocation of a budget across many searches

- **Max k-armed bandits.** Streeter & Smith, CP 2006 [read]: Threshold Ascent, index mu + (a + sqrt(2 n mu a + a^2))/n
  with mu the share of an arm's payoffs above a rising threshold; regret 188 against 345 for round-robin and 609 for a
  parametric extreme-value rule. Round-robin beat every single arm. Baudry, Russac, Kaufmann, AISTATS 2022
  [extract]: QoMax (median of batch maxima) identifies the best arm where Threshold Ascent and Max-Median stall.
  David & Shimkin 2016 [extract]: index = best payoff so far + a bonus shrinking with pulls; *when many arms are
  good, uniform sampling is better* (1.56e12 against 6.9e10 samples in their example). Nishihara et al. 2016
  [read]: no policy can be guaranteed to match the best single arm. Parametric tail models (Carpentier & Valko 2014)
  fail when the tail is not Pareto; ours is bounded.
- **Restarts.** Luby, Sinclair, Zuckerman 1993 [read]: with a known run-time distribution a fixed cutoff is optimal;
  the universal sequence 1,1,2,1,1,2,4,... loses a log factor. Gyorgy & Kocsis, JAIR 41 (2011) [read]: MetaMax
  advances the chains on the upper hull of (age, best value). Friedrich et al. 2017 [abstract]: bet-and-run, k short
  runs then the best one gets the rest. Goedecker observed exponentially distributed success times, for which
  restarting neither helps nor hurts.
- None of this literature treats our objective (a *count* of targets beaten, each paying once). The fitting model
  is optimal search: play the target with the highest probability of success per unit cost; with a hazard that
  falls after each failure the myopic rule is optimal. `DESIGN.md` fits that hazard from our logs.

## 6. What the competitors published

**Moki & Julio** (`external/moki-julio-circle-packing`, `solver/` and `TECHNICAL.md`; 6,071 records, 4,063 standing on
18 October 2026). Local solver: trust-region sequential LP on clearances (HiGHS), then 80-digit Newton on the contact
graph. Search layers, with the gains they report:
- *Monotonic basin hopping* from the published record (`campaign_circ.py`, `quickpass.py`): perturb all a little or one
  region a lot, polish, keep improvements.
- *Neighbour transplants* (`transplant_sweep.py`): N from N + 1 minus one of the 4 fewest-contact circles, or N - 1 plus a
  circle in one of the 3 largest holes, polish; neighbours of every hit are re-queued, up to 3 passes. Sealed probe
  10 hits in 64; e.g. crc_700 N = 187 went from +0.003 % to +0.532 %. Two-step and chained versions (N +- 2, N +- 3)
  where one step found nothing (`gen2_probe.py`, `night_probe.py`).
- *Iterated relocation* (`night_probe.py`, arm R): remove 1-3 circles drawn from the 6 weakest (least contact force from
  the local-optimality certificate, else fewest contacts), put them in holes drawn from the 5 largest, polish,
  accept if r drops by less than 1e-6 relative; 20 kicks.
- *Row-phase flips* (arms P, W): find lattice rows by clustering the cross coordinate; shift one row, or everything
  above a badly stacked row, by one radius (or by minus twice the measured offset); a circle pushed through a wall
  re-enters at the free end; polish. "A collective move that single-circle moves cannot make." Second and third
  rounds kept paying (175 and 176 records improved in v1.4 and v1.5).
- *Lattice families* (`lattice_families.py`, `fam_sweep.py`, `csq_constructions.py`): closed-form rows (alternating n / n - 1,
  shifted, square, stretched, mixed), every family with N <= M <= N + 6 circles (surplus deleted, fewest contacts
  first) or M = N - 1, N - 2 (holes filled), within 5e-3 of the incumbent, polished. crc_700 N = 209: +0.45 %.
  Molnar's "teeth" (`teeth_family.py`) gave one record (crc_100 N = 83).
- *Zero-cost arithmetic* (`hats_zero.py`): r(N) >= r(N + k); two stacked or mirrored rectangles make a taller one
  (crc_800 N = 282 = two crc_400 N = 141: +0.299 %); quadrant x 4 = circle, triangle x 2 = square.
- *Flex walk* (`flexwalk.py`): for a packing whose certificate has a first-order flex, step along it until the next
  constraint becomes tight (fractions 0.3 and 1.0 of that step, capped at 5 % of r), polish; up to 3 rounds.
- *Breathing radii* (`slp_breathe.py`): individual radii free in a band t <= rho_i <= (1 + beta) t, maximise the mean,
  band annealed to zero. No gain is reported for it anywhere in their notes.
- *GPU batch search* (`gpu_mbh.py`, `gpu_big.py`): 96 perturbed copies (a third each: 1-3 low-contact circles to random
  points; a disc of 2-5 diameters shaken by 0.1-0.6 r; global jitter) relaxed with Adam on the overlap energy at a
  target radius that first *shrinks* to 0.97-0.995 r and then regrows to (1 + 2e-5) r over 250 + 350 steps; the best
  two are polished on the CPU. Above N = 1000 a neighbour-list version (cutoff 2.6 r, rebuilt every 40 steps).
- *Queueing*: targets ranked weakest-first by a score comparing each record with an upper bound and with its
  neighbours; "in a sealed test the top-ranked fifth hit 1.7 times as often as the rest". Every new move was
  accepted only after a sealed probe on targets fixed in advance.

**V. Patankar** (github.com/vidigoat/optimization-records, `packomania/optimiser.py`; 2,072 records in circle, square,
cube, sphere; a compiled C penalty method written and run inside an LLM loop, 40 minutes on 64 cores per turn):
- Seeds are *larger published packings with circles deleted*: by fewest contacts, most contacts, a compact
  cluster around a random centre, at random, or weighted by contacts; 60 % of the time is a scan over deletions.
- Polish: target R = r (1 + eps), L-BFGS on the overlap energy, measure the true radius; on a gain eps grows
  (x2, or 4x the gain, capped at 1e-2), otherwise eps /4, until eps < 1e-12.
- Monotonic hopping, move shares: 70 % *inflate* (jitter 0.003 r, target r (1 + f) with f log-uniform in
  3e-5..3e-3, or up to the deletion slack 15 % of the time; up to 12 rounds, halving the excess each time);
  12 % reinsertion of 1-3 low-contact circles (the fewest of 40 drawn) into the largest of 3000 sampled holes;
  10 % shake of a disc of 3-11 r; 8 % global jitter of 0.02-0.6 r. Then a relax at r (1 - 1e-4) and the polish.
- Between phases, every result is offered to its smaller neighbours (N to N - 1 .. N - 6 by deleting the
  fewest-contact circles). Per-bin success counts of the inflation move are logged but not published.

Both competitors relax every circle after every move, and both lean on seeds from neighbouring N.

## 7. Ideas ranked by the evidence behind them

1. Relax all (or most) circles after a move; a local screen is acceptable only if it is followed by a global
   check (every code in sections 1, 2 and 6).
2. Seeds from structure: lattice families, N +- 1 transplants, deletions from larger packings (sections 2, 3, 6;
   Wales & Doye's seeded runs; lattice starts above N = 1000).
3. Enumerate (top energy circles) x (best holes) instead of sampling them; tabu (TSGO: 56 of 60 against 40-43).
4. Acceptance-rate-controlled threshold (IDTS, PBTS), with dE = 0 counted as a rejection.
5. Squeeze loop at the end: target x (1 + 1e-10), weak kicks of 0.05 / 0.15 diameter, repeat while r grows (HAMSP).
6. Inflate-and-relax as the main move near a good packing (Patankar 70 % of moves; Moki & Julio's shrink-then-regrow).
7. Row-level collective moves: phase flips, row-count changes (Moki & Julio; the strip hysteresis papers).
8. Replica exchange over pressure or target radius with chain moves (the current large-N record holder; only a zero-temperature ladder was tried here).
9. History feedback on the move size and a structural duplicate detector (minima hopping; population basin hopping).
10. Allocation: uniform first pass, then probability of success per cost with retirement (section 5).

## 8. Gaps

No paper was found that uses defect-local moves on a frozen background for equal-circle records; none on event
chains for densest-packing search; none on GPUs for equal circles with numbers. Not retrieved in full: the two
replica-exchange papers, formulation space search, Huang & Ye, Stoyan & Yaskov, energy landscape paving, Leary.
Efficiency numbers not found for dynamic lattice searching, cut-and-splice, and replica exchange against plain
compression.

## 9. Status of each idea in this lab

Python = the numpy local search (`DESIGN.md` sections 2-4); compiled engine = `DESIGN.md` section 8.

| idea (source) | tested here | outcome (details: `DESIGN.md`) |
|---|---|---|
| relax most circles after a move (all codes of sections 1, 2, 6) | yes | the largest effect of the annealing ablation: jump discs of 8-13 r instead of 3-6 r, median energy 10x lower after 40 s from the same start, better at equal work too; a full global relaxation per jump adds nothing more |
| larger packing minus its worst circles as a seed (both competitors) | yes, on lattice starts | surplus lattice sites deleted by energy instead of at random: gap of the best start before any annealing from about -1e-3 to about -1e-4 on 3 of 4 targets |
| N +- 1 transplants (Moki & Julio, Wales & Doye) | small test | Python: own records moved to n +- 1 and annealed 60 s, worse than a fresh unit in 3 of 4 pairs. Compiled engine: 1 of 10 half-units improved, when the neighbour stood higher against its own reference (crt n = 260: +1.7e-4 to +6.4e-4) |
| ratchet / adaptive target (IDTS, HAMSP squeeze) | yes, as "polish and raise the target by 1e-4 when E = 0" | median gap on the two solved targets +3.4e-4 to +5.0e-4 and +1.8e-4 to +3.1e-4 |
| threshold or Metropolis acceptance (IDTS, PBTS, baseline) | yes | helps the small-region baseline on some starts, no gain once the region is large; fixed-temperature Metropolis never reaches E = 0 |
| dE = 0 is a rejection (IDTS) | measured | 64-72 % of the accepted moves have gain below 1e-9; a gain floor is in `Policy.min_gain` |
| local screen then global check (two-stage acceptance) | yes | better than greedy with small regions, worse than simply relaxing 8-13 r |
| row-phase flips (Moki & Julio) | yes, judged locally | Python: accepted 21 % of the time, no significant effect in 40 s. Compiled engine, as a kick followed by an anneal: 0 of 10 units |
| regions along the lattice rows (defect physics) | yes | negative as implemented (strips of 8-16 r) |
| energy exponent other than 2 (formulation switching, Amore) | yes | exponents 1.5 and 3: median energy 3-5x higher than with 2 from the same starts; no gain |
| replica exchange over the target radius (Odriozola; Basurto et al.) | small test, zero temperature | Python: solves the same targets as the plain unit, stalls in the same attractors. Compiled engine (ladder below and above the elite): 0 of 10 units, no exchange accepted |
| cut-and-splice (Deaven & Ho) | small test | Python: 140 children of 3 pairs, none below the better parent. Compiled engine: two elites of one target 0 of 10 units; an elite with its own mirror image 2 of 30, one of them the best packing seen here for crc_700 n = 330 (+4.2e-4) |
| family race, bet-and-run (Friedrich et al.) | yes | one start per lattice orientation raced for 12 % of the time each: no difference at 60 s; continuing an unsolved unit from 60 s to 200 s: no progress |
| structural fingerprints, nearest-member replacement (Grosso, Locatelli, Schoen) | implemented, validated on our states | equal states below 0.005 in 69 % of pairs, different states below 0.01 in 2 %; not yet used by a driver |
| allocation as optimal search (section 5) | fitted on our logs | first unit 5.6 %, units 16-31 0.47 % per unit; near miss x2.1, beaten neighbour x2.1 |
| top-Q x Q enumeration with tabu (TSGO) | no | our move log says the hole rank matters (top 8 of 25 carry 92 % of the gain) and the donor's energy rank does not (median rank 116 of about 250) |
| row-count change (strip hysteresis, section 3) | yes, compiled engine | a row dissolved into the others: 1 of 10 units (crc_700 n = 330 above the reference) |
| strained row lattices as seeds (Moki & Julio's families) | yes, compiled engine | level with the engine's lattice in units above the reference, different packings found; see `DESIGN.md` 8.3 |
| inflate-and-relax as main move (Patankar), squeeze kicks (HAMSP) | no | next |
| event chains, patch LP, GPU batches | no | |

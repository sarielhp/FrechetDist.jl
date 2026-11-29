# Experiments for a paper on the exact Fréchet algorithms of FrechetDist

A plan for an algorithm-engineering paper (ALENEX or SEA, perhaps with a short JOSS
paper on the library). It lists the experiments that would make the paper convincing,
what each one answers, and its status. Not linked from the docs (see `ideas.md` for the
history behind the claims).

## The claims

1. **Decider.** An exact continuous decider (`frechet_c_decide_exact`) faster than the
   C++ decider of Bringmann, Künnemann and Nusser (BKN, SoCG 2019) on their own
   benchmark. Today (`cpp_compare/README.md`, made by `reproduce.rb decider`): 0.094 /
   0.106 / 0.725 s against 0.242 / 0.372 / 1.520 s for the C++ code on the 40-file
   samples of sigspatial, characters and geolife, with no disagreements.
2. **Exact distance.** The randomized algorithm of Har-Peled and Raichel
   (`frechet_c_compute_exact`) is practical: no tolerance, and competitive with
   bisection and with frog, CGAL and BKN.
3. **Correctness.** Exact answers, checked independently; Fred returns distances that
   are too low.
4. **Reproducibility.** One script downloads everything and regenerates every table.

What is new and what is borrowed must be separated. By `ideas.md`, most parts have a
BKN counterpart: the endpoint, box and width filters, the greedy walks (their
adaptive greedy filters), the far-vertex test, the recursive box search (their
`lessThan`), the boundary rule and the arc-length skipping. Ours: boxes from per-curve
bounding-box trees (the full-box test), lazy trees, the walk over sausages, and the
simplification rounds. The ablation below says how much each is worth.

## Must have

### 1. Ablation of the decider
Turn off one component at a time and measure the slowdown on the BKN query sample
(sigspatial, characters, geolife):

| Switch | Component |
|---|---|
| `box_far` | all of one curve's box within r of the other's |
| `upper_bound` | the endpoint distance plus the widths |
| `vertex_walk` | greedy monotone walk through vertex pairs |
| `ball_walk` | greedy walk by adaptive steps over balls |
| `far_vertex` | a vertex with no point of the other curve within r |
| `sausage_walk` | greedy walk over sausages (dimension 6 and up) |
| `simplify` | decisions on simplifications |
| `box_search` | the recursive box search (off: the banded sweep) |
| `boundary_rule` | box exits from single free runs (BKN's rule) |
| `arc_skip` | skipping runs by arc length |
| `skip_unentered` | skipping boxes that nothing enters |
| `full_box` | a box whose curve pieces are all within r, from the trees |
| `leaf_full` | a leaf box whose vertices are all within r |

Also: how many queries each filter settles (the first one that answers), by dataset
and by distance from the threshold. This table is the core of the paper.

### 2. Work counters
Per query: free-space cells evaluated, as a fraction of n·m; boxes visited, settled
whole, skipped, swept cell by cell; decisions made on simplifications. Plot cells
evaluated against n·m. A falling fraction shows that the box search does more than
save a constant factor.

### 3. Hardness against the distance to the threshold
Time and work against l (the query distance is d·(1 ± 10^l)), "yes" and "no"
separately. The BKN files already carry l, so this is a breakdown of experiments 1
and 2.

### 4. Exact distance on the full suites, with distributions
Exact, bisection, frog, CGAL and BKN bisection on every frog dataset (not samples).
Per set: median, 95th percentile, maximum and total time, and per-query win/loss
counts. Totals alone misled before ("beats frog on every set" was wrong).

### 5. The cost of exactness
Bisection time against its tolerance (1e-2 to 1e-12), with the exact algorithm on the
same plot. Count decider calls and rounds of the Har-Peled–Raichel algorithm against
their expectation.

### 6. Correctness across tools
Every tool's distance checked independently (the decider at d ± 1 ulp, the Alt–Godau
checker): agreement rate and disagreements in ulps. For Fred, concrete witnesses
(pairs where its value is below a certified lower bound); confirm with its authors
before submitting.

### 7. Protocol
One thread, warmed up, compile time reported separately, the C++ codes' load-time
precomputation mirrored, at least 5 repetitions (median and spread), peak memory per
tool, and one rerun on a second machine with a different CPU.

## Should have

8. **Scaling on synthetic curves.** Random walks, smooth curves, zig-zags with
   controlled n: time against n, log-log. Adversarial families where pruning fails
   (near-parallel curves at distance about r): the fall-back to the O(nm) sweep and
   its constant.
9. **Dimension.** d = 2 to about 1000, static against `Vector` points, compile time
   apart. PEMS-SF in ℝ⁹⁶³ as the real endpoint, with Fred.
10. **Old against new.** `frechet_c_compute` against `frechet_c_compute_exact` on the 41
    gallery examples and on random pairs (example 35: 16 minutes against under a
    millisecond).

## Optional

11. **Hilbert spaces and KTH**: only with the full KTH query set; otherwise a short
    demonstration.
12. **Artifact check**: `reproduce.rb` in a clean container, total time.

## Budget

`reproduce.rb` stays within the rule of at most 10 minutes per test and an hour in
all. The full suites, the repetitions and the second machine go into a separate stage
run deliberately (overnight), only with the user's go-ahead.

## Implementation

- Switches and counters: `src/frechet_decide_experiment.jl`. They sit behind the
  function `xp_on()`, false in the library, so the compiler removes them: the snapshot
  comparison (`test/snapshots/compare.rb HEAD`) shows no difference, the decider gives
  the same answers to all 120,000 sample queries, and its time is unchanged
  (0.112 / 0.120 / 0.853 s before, 0.113 / 0.119 / 0.846 s after). The experiment
  script redefines `xp_on()` to true (Julia recompiles its users), then sets switches
  and reads counters, all in one process. The switches only remove shortcuts; every
  variant is checked to give the released library's answer to every query.
- `examples/benchmarks/paper/ablation.jl`: the decider sample of `cpp_compare`
  (`sample40.txt`: 40 query files of 1000 queries per dataset), curves prepared with the
  default `DecideCurve` (lazy trees, rebuilt before every pass), one thread; per
  variant and file an untimed pass, a counting pass and the minimum of 3 timed passes.
- `examples/benchmarks/paper/summarize_ablation.rb`: the tables below.

## Results: ablation of the decider (2026-11-28)

AMD Ryzen 7 5700G, one thread, Julia 1.13.3. Times are the sum over the query files,
as a ratio to `all` (every part on, switches compiled in) on the same files; `all`
takes 0.121 / 0.123 / 0.875 s on the full sample. **Noise:** `pristine` (the released
library) against `all` ranged 0.94–1.13 over the runs, and `-sausage_walk`, which does
nothing in the plane, shows 1.01–1.08. Ratios within about ±8% of 1 mean nothing.

| Variant | sigspatial | characters | geolife |
|---|--:|--:|--:|
| every filter off (box far, upper bound, the walks, far vertex, simplification) | 2.39 | 1.71 | 1.45 |
| box search off (banded sweep, filters on) | 4.58 | 1.97 | 25.7 |
| box rules off but skipping unentered boxes (¼ of the files) | 6.47 | 2.42 | 31.6 |
| box rules off (skip unentered, full box, boundary rule, arc skip, leaf full) | 7.75 | 2.79 | 49.2 |
| filters and box rules off: the tree recursion alone (¼) | 56.0 | 17.8 | 146 |
| everything off: the banded sweep alone (¼) | 42.6 | 13.9 | 108 |
| `-skip_unentered` | 1.48 | 1.68 | 2.63 |
| `-boundary_rule` | 1.51 | 1.28 | 1.58 |
| `-arc_skip` | 1.25 | 1.26 | 1.40 |
| `-full_box` | 1.01 | 1.02 | 1.25 |
| `-ball_walk` | 1.13 | 1.26 | 1.04 |
| `-far_vertex` | 1.09 | 0.99 | 1.03 |
| `-simplify` | 0.94 | 0.99 | 0.95 |
| `-box_far`, `-upper_bound`, `-vertex_walk`, `-leaf_full` | 0.98–1.04 | 0.99–1.04 | 0.98–1.02 |
| `-sausage_walk` (does nothing in the plane: the noise floor) | 1.02 | 1.08 | 1.01 |

The rows marked ¼ ran on every 4th file (10 per dataset), compared with `all` on the
same files. The two rows "box rules off" come from different samples.

Which test settles a query (% of the queries of all three datasets, full sample). Each
switch was checked to zero its own counter; the row shows who takes over:

| Variant | endpoints | box far | upper bound | vertex walk | ball walk | far vertex | simplify | free space |
|---|--:|--:|--:|--:|--:|--:|--:|--:|
| all | 32.9 | 21.8 | 1.6 | 21.0 | 4.1 | 3.8 | 0.3 | 14.5 |
| `-box_far` | 32.9 | 0 | 18.8 | 25.6 | 4.1 | 3.8 | 0.3 | 14.5 |
| `-upper_bound` | 32.9 | 21.8 | 0 | 22.5 | 4.2 | 3.8 | 0.3 | 14.5 |
| `-vertex_walk` | 32.9 | 21.8 | 1.6 | 0 | 23.8 | 3.8 | 0.5 | 15.6 |
| `-ball_walk` | 32.9 | 21.8 | 1.6 | 21.0 | 0 | 3.8 | 0.6 | 18.3 |
| `-far_vertex` | 32.9 | 21.8 | 1.6 | 21.0 | 4.1 | 0 | 0.7 | 17.9 |
| `-simplify` | 32.9 | 21.8 | 1.6 | 21.0 | 4.1 | 3.8 | 0 | 14.8 |

By dataset (variant `all`), the free-space search is reached by 8.5 / 16.0 / 18.9% of
the queries; the rest, 81–92%, are settled before it.

Work of the free-space search per query (cells plus intervals of the boundary rule,
as a fraction of n·m), every part on: nearest the threshold (l = -10) 1.4e-3 ("no") and
3.4e-3 ("yes") on sigspatial, 8.6e-3 and 1.5e-2 on characters, 7.9e-4 and 1.7e-3 on
geolife; 0 at l = 2. "Yes" queries cost about twice "no" ones near the threshold. The
banded sweep alone visits 0.61 (sigspatial) and 0.70 (geolife) of n·m at l = -10 "yes"
(the quarter sample has no characters file at l = -10), and all of it at l ≥ 1 ("yes"
queries far above the distance, where every cell is free).

### What it says

1. **The box search with its rules is what matters**: 26× on geolife over the banded
   sweep with the same filters, 4.6× and 2× on the others.
2. **The recursion pays only with the box rules.** With the rules off but unentered
   boxes still skipped, the box search is slower than the banded sweep (31.6× against
   25.7× on geolife, different samples). The full-box test, the boundary rule and
   arc-length skipping turn it into the win; one at a time they give 1.0–1.6×, but
   together much more (31.6× down to 1×).
3. **The filters overlap.** Alone, each is worth at most 1.26×; together 1.45–2.39×.
   The table of who takes over shows it: with the box test off the upper bound takes
   its queries, with the vertex walk off the ball walk takes them.
4. **The simplification rounds settle almost nothing here** (0.3% of the queries, 1% on
   geolife). Their time effect is within the noise. A candidate for removal, to be
   checked on the exact distance and the high-dimensional benchmarks.
5. **Provisional: on this benchmark the large factors come from parts with BKN
   counterparts** (the box recursion and its rules, the filters). The parts we think
   are ours give little here: the full-box test from the per-curve trees 1.25× on
   geolife alone, and the sausage walk works only from dimension 6. Why the decider is
   2–3× faster than the C++ code is still open: it needs a direct comparison of how the
   shared parts are done (box shapes, order of the tests, the cost of a box), on more
   than plane data. The "Similar to" labels of `ideas.md` are themselves judgments.

Reproduce (one process each, at most 8 minutes):

```
julia --project=. -t 1 examples/benchmarks/paper/ablation.jl output/paper/ablation_full
julia --project=. -t 1 examples/benchmarks/paper/ablation.jl output/paper/ablation_groups \
    pristine,all,-box_far+upper_bound+vertex_walk+ball_walk+far_vertex+sausage_walk+simplify,-skip_unentered+full_box+boundary_rule+arc_skip+leaf_full
julia --project=. -t 1 examples/benchmarks/paper/ablation.jl output/paper/ablation_plain pristine,all,plain sigspatial,characters,geolife 4
julia --project=. -t 1 examples/benchmarks/paper/ablation.jl output/paper/ablation_entry \
    pristine,all,-full_box+boundary_rule+arc_skip+leaf_full,-skip_unentered+full_box+boundary_rule+arc_skip+leaf_full sigspatial,characters,geolife 4
julia --project=. -t 1 examples/benchmarks/paper/ablation.jl output/paper/ablation_tree \
    pristine,all,-box_far+upper_bound+vertex_walk+ball_walk+far_vertex+sausage_walk+simplify+skip_unentered+full_box+boundary_rule+arc_skip+leaf_full sigspatial,characters,geolife 4
ruby examples/benchmarks/paper/summarize_ablation.rb output/paper/ablation_full/ablation.csv
```

(The first runs every single switch, the default, in about 8 minutes, the second about
5; the others run on a quarter of the files to stay within 10 minutes. Summarize each
CSV file separately: each run has its own `all`.)

## Results: against the C++ decider, query by query (2026-11-28)

`examples/benchmarks/paper/per_query.rb` profiles both deciders on the same 120,000
queries (`bkn_profile.cpp`: their code unchanged, the steps of `lessThanWithFilters`
made one by one; `per_query.jl`); `compare_profiles.rb` joins them. Times per query are
the minimum of 3 (sums include the per-query clock, so they exceed the batch times).

| Dataset | C++ (ms) | FrechetDist (ms) | both settle by filters | both search | only C++ searches | only FrechetDist searches |
|---|--:|--:|--:|--:|--:|--:|
| sigspatial | 312.5 | 169.5 | 86.4 / 79.6 | 173.0 / 71.7 | 48.8 / 5.6 | 4.2 / 12.6 |
| characters | 445.9 | 172.1 | 91.9 / 60.2 | 306.5 / 100.0 | 43.4 / 4.2 | 4.1 / 7.6 |
| geolife | 1636.0 | 865.2 | 125.3 / 111.7 | 1317.0 / 653.7 | 179.6 / 26.1 | 14.0 / 73.7 |

(C++ / FrechetDist ms in each part.) 70–86% of the gap came from queries both send to
the free-space search, which FrechetDist did 2–3× faster per query (medians 0.34–0.54)
with about as many boxes (58/56, 55/49, 317/370 per query). So: the same work, cheaper
per box.

**Why: a compiler flag.** Callgrind on their binary: about half of the decider's
instructions are libm `pow`. Their code squares with `std::pow(x, 2)` (in the free
interval, `intersection_interval`, and in the filters), and under their default flags
(`-fmath-errno`) GCC must keep the call (96 call sites in the binary). Built the same
way plus `-fno-math-errno` (no `pow` call left, identical answers on all 120,000
queries), on the sample, one thread, minimum of 3:

| | sigspatial | characters | geolife |
|---|--:|--:|--:|
| C++, their flags | 0.267 s | 0.409 s | 1.615 s |
| C++, plus `-fno-math-errno` | **0.051 s** | **0.069 s** | **0.315 s** |
| FrechetDist (trees built on demand) | 0.117 s | 0.128 s | 0.842 s |

The C++ decider is 5× faster with the flag, and then **1.9–2.7× faster than
FrechetDist**. Claim 1 ("faster than the C++ decider") does not hold, and the
published comparisons that use their code are affected too: `bkn_dist` (the bisection
of the distance benchmark) has 98 `pow` call sites; `frog_driver` 2; `cgal_dist` none.

Consequences for the paper:
- The decider is not faster than BKN; the ablation above stands (it is about our own
  parts), but the story must become "an exact decider in Julia within 2–3× of the best
  C++", or we must close the gap.
- Every C++ comparison must be rerun with result-neutral flags, with both numbers
  reported (experiment 1c), before any claim is made, including those in the README and
  docs.

## Results: operation counts against the C++ decider (2026-11-28)

Is the gap the language or the algorithm? `examples/benchmarks/paper/count_ops.rb`
counts, on the same queries (every 10th file of the sample: 4,000 queries per
dataset), the free intervals computed, the other distances between points (not those
inside the free intervals, nor those of prefix lengths, which the C++ code computes
when it reads a curve), and the boxes of the free-space search. C++: their code built
with inlining off and run under callgrind (counting only); FrechetDist: its counters.

| Dataset | Free intervals (C++ / FD) | Other distances (C++ / FD) | Boxes (C++ / FD) |
|---|--:|--:|--:|
| sigspatial | 98,326 / 518,370 (5.3×) | 1,428,535 / 2,167,480 (1.5×) | 70,317 / 31,934 |
| characters | 62,002 / 479,750 (7.7×) | 898,340 / 1,396,189 (1.6×) | 36,541 / 34,105 |
| geolife | 610,834 / 5,746,231 (9.4×) | 5,862,009 / 11,596,094 (2.0×) | 523,453 / 382,593 |

**We do more work, not slower work.** FrechetDist computes 5–9× more free intervals and
1.5–2× more distances, with as many boxes or fewer. Per operation, Julia is about as fast
as C++: 2× the distances and several times the intervals cost 1.9–2.7× the time of the
C++ code built with `-fno-math-errno`. So **a port of our decider to C++ would not beat
BKN**; their search is more economical. Where it differs: BKN's QSimple search walks a
box side with distance tests (most of their distances are in `continueQSimpleSearch`)
and computes a free interval only where a free run starts or ends; ours computes the
free interval of every segment the boundary rule does not skip by arc length, and of
two edges of every cell it sweeps.

Consequences:
- To have a better decider, the search must do less: compute free intervals only at the
  ends of runs (as QSimple does), and sweep fewer cells. Measure with `count_ops.rb`
  first, then time.
- A C++ port is worth doing only once the counts are below BKN's.
- Otherwise the paper is about something else (the exact distance, Hilbert spaces).

## Results: fewer operations than the C++ decider, and faster (2026-11-29)

After the changes below (not committed yet), on the same 4,000 queries per dataset
(every 10th file of the sample). Counts: FrechetDist counters; C++: their code with
counters added (distances in `dist_sqr`, free intervals in `intersection_interval`),
summed over the files; distances exclude prefix lengths on both sides. Boxes: C++
counts every cell it reaches as a box, FrechetDist a swept leaf as one, so its column
adds the cells swept.

| Dataset | Free intervals (C++ / FD) | Distances (C++ / FD) | Boxes (C++ / FD + cells) |
|---|--:|--:|--:|
| sigspatial | 65,551 / 39,138 | 1,237,091 / 528,124 | 46,878 / 24,462 |
| characters | 41,335 / 32,600 | 778,239 / 476,705 | 24,361 / 21,290 |
| geolife | 407,223 / 320,453 | 5,857,272 / 2,404,407 | 348,969 / 246,212 |

Whole passes (30 runs per file on both sides, min per file, summed), alternating C++
and FrechetDist, load about 1; `-O3` is `-O3 -march=native -fno-math-errno -flto`:

| Dataset | C++ `-O2 -fno-math-errno` (2 rounds) | C++ `-O3` (3 rounds) | FrechetDist (5 rounds) |
|---|--:|--:|--:|
| sigspatial | 8.66–8.74 ms | 8.10–8.36 ms | 4.71–4.79 ms |
| characters | 4.74–4.79 ms | 4.38–4.51 ms | 4.21–4.34 ms |
| geolife | 45.5–45.8 ms | 42.5–43.4 ms | 28.7–28.9 ms |

FrechetDist is faster on every dataset against both builds, in every one of these
rounds. Characters against `-O3`, 10 more alternations at load 0.3–0.75: FrechetDist
wins 9 (median 4.244 ms against 4.398 ms, 3.5% faster); the round it loses (4.91 ms
against 4.37 ms) is far outside its other nine (4.21–4.37 ms), as the load rose. It
was 4–7% slower before the second set of changes below. Against `-O2` (BKN's own CMake
build is RelWithDebInfo) it is 11% faster.

What did it (each a property of the search or the filters, not of this benchmark):
- **Side scans by balls of pieces** (free_run_from, first_edges!, line_free): steps that
  double while the ball of a piece (around its middle vertex, radius the longer arc) is
  inside or outside the disk, halving otherwise; a scan before any run starts inside
  when its first vertex is free. Replaced a sqrt per run plus galloping.
- **Split across the side whose exits are needed** (cuts_columns): a box that must give
  the exits of one side only is cut across that side (when at most 3× longer than wide,
  and no obstruction suggests a cut), so each part gives one side; the other cut makes
  one part give two (its exits and the middle edges). Boxes −23% (characters), −17%
  (sigspatial), −5% (geolife), with fewer intervals and distances on all three.
- **Walks shaped as BKN's filters** (adaptive_walk): one loop for both walks, the ball
  of a step centred at the lower middle vertex as in BKN; every query their greedy
  filter settles, ours does (24 of 795 characters queries reached the search before).
- Box trees: halves (no node alignment), no full-box test; leaf sweeps up to 6 cells.

Then, for characters against `-O3` (same answers and operation counts in the search;
fewer distances in the filters):
- **Edge ranges**: every box returns the ranges of its exit edges that may be
  nonempty, and its parts get those of their entries; the scans for the first entries
  and the clearing of old exits stay inside them, as BKN's lists of intervals do. A box
  then costs time for the parts of its sides that are reached. Characters −2%.
- **Phased side scans** (free_run_from): one loop before the run, one in it, one after,
  each with its own tests, in place of one loop with a state machine: −10% for the scan.
- **Flat walks** (adaptive_walk): one loop whose steps are inlined helpers returning the
  next (i, j, step), step 0 to stop; single steps that grow the step as BKN's do.
- **Points against curves by their ends first** (near_curve, as isPointTooFarFromCurve):
  the queries far_from settles take a sixth less time.
- **A margin without a sqrt** (line_free: r − tol/r ≤ √(r² − tol)); the result does not
  depend on the skip radius.
- **A short entry** (frechet_c_decide_exact): the endpoint test inline, the rest and the
  throws out of line.
- Search time on the free-space class: sigspatial 5.1 → 4.5 ms, characters 3.75 →
  3.59 ms, geolife 31.6 → 27.0 ms.

No regressions elsewhere (against 63da42c, after all of the changes): bisection on the
frog pairs 89.5 → 21.6 ms, the exact distance 1232 → 1139 ms, high dimension (PEMS, 24
decisions, min of 5) sausage tree 0.055 → 0.047 s, box tree 0.064 → 0.044 s. Answers: the 120,000 sample queries
agree with C++; snapshots unchanged. The stress test of long segments (12,000 decisions
against the cell sweep) differs from 63da42c only at r equal to the computed distance d,
where the answer is a rounding tie (disagreements 25 → 65: box search 5 → 29, full
decision 20 → 36), and at one r = d(1 + 1e-12), where the box search now agrees with the
full decision (true, as r > d).

## Status

| # | Experiment | Status |
|---|---|---|
| 1 | Ablation | done for the decider on the BKN sample (above) |
| 2 | Counters | done (above); plot of work against n·m to do |
| 3 | Hardness | done: by l and by answer (yes/no); plots to do |
| 1b | Against BKN, query by query | done: the gap was a compiler flag (above) |
| 1c | Rerun every C++ comparison with result-neutral flags | decider done; distance, exact to do |
| 1d | Operation counts against BKN | done: fewer operations and faster on all three, against both `-O2` and `-O3 -march=native` C++ (2026-11-29) |
| 4–12 | | not started |

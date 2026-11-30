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
| `leaf_full` | a leaf box whose vertices are all within r (removed) |
| `one_side_split` | a box that must give one exit side is cut across it |
| `split_hints` | split a box at the obstruction its sides show (added 2026-11-30) |

Also: how many queries each filter settles (the first one that answers), by dataset
and by distance from the threshold. This table is the core of the paper.

### 2. Work counters
Per query: free-space cells evaluated, as a fraction of n·m; boxes visited, settled
whole, skipped, swept cell by cell; decisions made on simplifications. Plot cells
evaluated against n·m. A falling fraction shows that the box search does more than
save a constant factor.

### 3. Hardness against the distance to the threshold
Time and work against l (the query distance is d·(1 ± 2^l)), "yes" and "no"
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

## Results: fewer operations than the C++ decider, and faster (2026-11-29; superseded)

Superseded by the OV fix (below): with 64-cell leaves the decider computes more free
intervals than BKN, so "fewer operations" is no longer true and is not claimed anywhere.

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

## Results: the decider ported to C++, in one program with theirs (2026-11-29)

`examples/benchmarks/cpp_compare/fd_cpp`: frechet_c_decide_exact in C++ (the same
arithmetic: std::fma where the compiled Julia code fuses, -ffp-contract=off elsewhere),
linked with their unchanged sources, the same curves (their parser), queries and flags
(-fno-math-errno -flto, with -O3 -march=native or -O2). Same answers as their decider on
all 897,000 queries; the port's per-query boxes, free intervals and distances equal the
Julia counters on all but 6 geolife queries, where the plain Julia code takes the port's
path box by box (with xp_on the Julia compiler fuses differently there; same answers).
Their decider times the same inside this program as in bkn_pass (within 1%).

Whole passes on the 4,000-query sample, 10 alternating rounds, medians (the port wins
all 60 pairs):

| Dataset | BKN -O3 | port -O3 | ratio | BKN -O2 | port -O2 | ratio | Julia FD |
|---|--:|--:|--:|--:|--:|--:|--:|
| sigspatial | 8.30 ms | 4.38 ms | 1.89 | 8.91 ms | 4.64 ms | 1.92 | 5.3 ms |
| characters | 4.45 ms | 3.75 ms | 1.19 | 4.86 ms | 3.92 ms | 1.24 | 4.4 ms |
| geolife | 44.0 ms | 26.9 ms | 1.64 | 46.5 ms | 29.2 ms | 1.59 | 29.6 ms |

Their deciderComparisonExp protocol on all files (-O3; 5 runs, the queries read again
each run, mean per file, summed): sigspatial 681 / 481 ms (1.42), characters 904 / 692
ms (1.31), geolife 3,579 / 2,367 ms (1.51; four programs by k, the port faster in each).

### Held-out data: Porto taxi (2026-11-29)

Both codes frozen first (1fe8ace and the port's files, hashes recorded; the binaries
copied and used as built). Data: the ECML/PKDD 2015 Porto taxi trips (UCI), complete
trips of at least 10 distinct points, 16,384 of the 1,640,640 by a seeded reservoir
sample, projected to meters around Porto. Queries: their create_benchmark_decider,
unchanged (1000 random π; σ at rank 2^k … 2^(k+1)−1 by Fréchet distance to π, k = 1 …
14; d* by their calcDistance, absolute ε 1e-10 m). Per pair, d* = (plus + minus)/2 of its
l = −1 lines, and the threshold d*(1 + δ) or d*(1 − δ) by a seeded fair coin, δ = 2^−10,
2^−14, 2^−18, 2^−22: 56 files of 1000 queries, 28,036 yes. The answer of every query is
known from its coin: the port, their decider and Julia FrechetDist give it on all 56,000.

| | BKN | port | ratio |
|---|--:|--:|--:|
| whole passes, -O3, 10 rounds, medians (port wins 10/10) | 157.2 ms | 94.7 ms | 1.66 |
| whole passes, -O2, 10 rounds, medians (port wins 10/10) | 166.7 ms | 102.8 ms | 1.62 |
| their protocol, -O3, 2 rounds | 171.1–171.7 ms | 104.5–105.1 ms | 1.64 |

By δ (-O3, whole passes, median of 3): 2^−10 1.61, 2^−14 1.60, 2^−18 1.68, 2^−22 1.72 —
the closer to d*, the larger the lead. Julia FrechetDist (frozen src, same passes):
107.6–109.9 ms, 1.44× faster than their C++ at -O3.

### Held-out data: Mopsi routes 2014 (2026-11-29)

The same protocol, same frozen binaries. Data: the Mopsi routes 2014 (University of
Eastern Finland; walking, cycling, skiing, driving, …, mostly around Joensuu, some on
other continents), the 6,730 of 6,779 routes with at least 10 distinct points (median
451 points, mean 1,068, up to 28,636), projected around Joensuu, **in kilometers**:
their calcDistance bisects until max − min < 1e-10 (absolute), which never happens once
the distance exceeds 2^19 = 524,288 (a double's ulp is then above 1e-10), so in meters
the generator loops forever on the routes of other continents. In kilometers their
generator, unchanged, takes 2–4 s per π. 1000 π, k = 1 … 12; two pairs at distance 0
(the same route twice) dropped: 48 files, 47,992 queries, 24,014 yes. All three deciders
give the known answer of every query.

| | BKN | port | ratio |
|---|--:|--:|--:|
| whole passes, -O3, 10 rounds, medians (port wins 10/10) | 604.6 ms | 440.2 ms | 1.37 |
| whole passes, -O2, 10 rounds, medians (port wins 10/10) | 642.4 ms | 471.6 ms | 1.36 |
| their protocol, -O3, 2 rounds | 644.0–645.8 ms | 477.1–477.3 ms | 1.35 |

By δ (-O3, median of 3): 2^−10 1.36, 2^−14 1.35, 2^−18 1.37, 2^−22 1.41. Julia
FrechetDist: 478.7–481.1 ms, 1.26× faster than their C++ at -O3.

The lead is smaller on long curves (Mopsi, median 451 points: 1.37) than on short ones
(Porto, median 43: 1.66). The port wins on both held-out sets in every round, and its
lead grows as the threshold nears d*.

### Three machines (2026-11-29)

The frozen bundle (the sources hash-checked on arrival; `run.sh` of the bundle builds,
checks and times) on two more machines, with the same steps as above: whole passes
alternating (10 rounds, Mopsi 6; 30 runs per file, the minimum), their protocol (2
rounds), Julia 1.13.4 (`-t 1`).

- desktop: AMD Ryzen 7 5700G (Zen 3), g++ 16.2, Linux.
- Snapdragon laptop: Snapdragon X Elite X1E78100 (12 Oryon cores, ARM64), g++ 16.2, Linux under
  WSL2 (Kali), Julia linux-aarch64; Windows "Balanced" power plan, on AC.
- Core Ultra desktop: Intel Core Ultra 7 265 (Arrow Lake), g++ 13.3, Ubuntu 24.04; every timed
  program pinned to performance core 2 (taskset; the 265 has 8 P- and 12 E-cores).

Every answer right on every machine: the samples agree with their decider, the
held-out queries with their known answers (BKN, port and Julia). The port wins every
one of the 284 alternating pairs (100 desktop, 92 each laptop and Core Ultra). BKN / port at -O3 (medians; -O2 within 0.06):

| Set | desktop | laptop (ARM) | Core Ultra |
|---|--:|--:|--:|
| sigspatial (sample) | 1.89 | 2.06 | 1.78 |
| characters (sample) | 1.19 | 1.32 | 1.19 |
| geolife (sample) | 1.64 | 1.81 | 1.54 |
| Porto (held-out) | 1.66 | 1.79 | 1.60 |
| Mopsi (held-out) | 1.37 | 1.45 | 1.32 |
| Porto, their protocol | 1.64 | 1.76 | 1.66 |
| Mopsi, their protocol | 1.35 | 1.41 | 1.32 |

BKN (-O3) / Julia FrechetDist:

| Set | desktop | laptop (ARM) | Core Ultra |
|---|--:|--:|--:|
| sigspatial (sample) | 1.57 | 1.73 | 1.66 |
| characters (sample) | 1.01 | 1.09 | 1.05 |
| geolife (sample) | 1.49 | 1.55 | 1.42 |
| Porto (held-out) | 1.43 | 1.47 | 1.44 |
| Mopsi (held-out) | 1.26 | 1.28 | 1.19 |

Times (ms, -O3, BKN / port / Julia): laptop sigspatial 11.15 / 5.42 / 6.44, characters
5.94 / 4.51 / 5.45, geolife 52.6 / 29.0 / 33.9, Porto 204.7 / 114.4 / 138.9, Mopsi 729 /
503 / 568; Core Ultra 6.48 / 3.63 / 3.90, 3.63 / 3.05 / 3.47, 28.1 / 18.2 / 19.9, 125.6 / 78.6
/ 87.0, 401 / 304 / 338. By δ on Porto the lead grows as the threshold nears d* on both
(laptop 1.74 → 1.86, Core Ultra 1.55 → 1.65 from 2^−10 to 2^−22).

The ordering (sigspatial > geolife ≈ Porto > Mopsi > characters) is the same on all
three; ARM favours the port most. Julia beats their C++ everywhere, characters by 1–9%.
Not covered: a native Windows build (clang or MSVC); Julia has no Windows ARM64 build.

### The benchmark of Conradi, van der Hoog and Rotenberg as decider queries (2026-11-29)

Their eight sets (arXiv 2512.07728, SoCG 2026; prepared by examples/benchmarks/frog/
prep.rb): 200 random pairs each (OV: 110 pairs), 1,510 in all. Per pair d* = BKN's
calcDistance (raw/frog/results200/<set>.bkn.txt), within 1.6e-8 relative of the exact
distance on every pair (unid the worst); per set and δ = 2^−10, 2^−14, 2^−18, 2^−22 one
file whose thresholds are d*(1 ± δ) by a seeded coin: 6,040 queries, every one with a
known answer. The frozen binaries and Julia; whole passes (30 runs per file, min),
10 alternating rounds, medians. All answers right on all three machines (BKN, port and
Julia).

BKN / port, -O3 (-O2 in parentheses when it differs by more than 0.05):

| Set | desktop (AMD) | laptop (ARM) | Core Ultra (Intel) |
|---|--:|--:|--:|
| drifter | 2.54 | 2.59 | 2.19 (2.12) |
| pigeons | 1.89 (1.82) | 1.86 | 1.68 (1.57) |
| chicago | 1.50 | 1.62 (1.56) | 1.40 (1.34) |
| unid | 1.21 | 1.36 | 1.11 |
| berlin | 1.22 (1.12) | 1.33 (1.44) | 1.18 |
| geolife | 1.18 | 1.17 | 1.08 |
| athens | 1.11 | 1.22 | 1.05 |
| OV (synthetic) | 1.08 (**0.92**) | 1.39 (1.26) | 1.15 (**0.89**) |

The port wins every set at -O3 on every machine, and at -O2 everywhere except OV on
x86-64, where it loses every round (0.92 desktop, 0.89 Core Ultra). Cause (callgrind, desktop):
plain -O2 on x86-64 has no FMA instruction, so the port's std::fma (kept to match the
Julia code bit for bit) becomes a libm call; free_interval costs 486 M instructions per
OV pass at -O2 against 119 M at -O3, and OV spends most of its time there. On ARM, FMA
is in the base instruction set and -O2 wins OV too. Berlin and unid are 25–200 ns per
query (the end-point tests settle them).

BKN (-O3) / Julia FrechetDist: desktop drifter 2.39, pigeons 1.66, chicago 1.29, geolife
1.05, unid 1.05, athens 1.01, OV 0.91, berlin 0.80; laptop 2.31, 1.72, 1.29, 1.09, 0.99,
1.04, 0.90, 0.76; Core Ultra 1.97, 1.44, 1.23, 0.90, 1.18, 0.91, 0.95, 0.92. On this benchmark
the Julia code is faster on drifter, pigeons and chicago, about even on geolife, athens
and unid, and slower on OV and berlin (berlin: Julia's per-call overhead at ~50 ns per
query).

Core Ultra ran under a load of 5.4–7.1 from niced (+19) jobs of the user (no load check, every
program pinned to performance core 2); its medians match within 2% the 3 rounds it ran
earlier at load below 1, and the rounds vary by at most 5% (one BKN outlier on pigeons).

## Status

| # | Experiment | Status |
|---|---|---|
| 1 | Ablation | done for the decider on the BKN sample (above) |
| 2 | Counters | done (above); plot of work against n·m to do |
| 3 | Hardness | done: by l and by answer (yes/no); plots to do |
| 1b | Against BKN, query by query | done: the gap was a compiler flag (above) |
| 1c | Rerun every C++ comparison with result-neutral flags | decider done; distance, exact to do |
| 1d | Operation counts against BKN | done (superseded by the OV fix: fewer distances and boxes, more free intervals; no fewer-operations claim): before the fix, fewer operations and faster on all three, against both `-O2` and `-O3 -march=native` C++ (2026-11-29) |
| 1e | The decider ported to C++, one program with theirs | done: 1.2–1.9× on the sample, 1.3–1.5× in their protocol; held-out Porto 1.6–1.8× and Mopsi 1.3–1.45×, all answers right, on AMD, ARM and Intel; Conradi et al. benchmark: port wins all sets at -O3, loses OV at -O2 on x86-64 (no FMA) (2026-11-29) |
| 4–12 | | not started |

## The OV fix and the rerun (2026-11-29)

1fe8ace swept leaves of at most 6 cells (`SWEEP_CELLS`); OV then visits 2.44 M boxes
instead of 0.31 M and took 1.8 times longer (in both the Julia code and the port). Back
at 64 cells (`SWEEP_CELLS = 64`, `LEAF = 64` in the port); on random files of the other
sets the change was −4% to +11%. Everything of the comparison was rerun on the three
machines with the fix (`examples/benchmarks/cpp_compare/fd_cpp/results/`; the frozen-code
results in `archive/fd_cpp_results/1fe8ace_before_ov_fix/` (local, not tracked)): all answers right (all 897,000 of BKN, and the
known ones), the port's counters equal Julia's on the 12,000 sample queries.

- Julia against BKN: 1.2–2.5× on 8 of 13 sets, about even on 4 (characters, Conradi's
  geolife, athens, UniD 0.92–1.23), slower on Berlin (0.77–0.96; tens of ns per query).
  OV 1.61–1.82 (was 0.90–0.94). Conradi Julia: 3 rounds; the Snapdragon's first two
  UniD rounds were 0.48 and 0.19 ms, the third 0.18. Port 1.09–2.67 on all; at `-O2` the x86-64 OV loss is gone.
- BKN's protocol on all 897 files (Ryzen): port 1.44, 1.27, 1.56 (frozen 1.42, 1.31,
  1.51). The 40-file sample, one round: port 1.63, 1.37, 1.75; Julia 1.43, 1.20, 1.57.
- Distance (frog benchmark, fair flags): bisection 1.06 s against BKN 1.45 s (OV 0.91
  against 1.27; was 1.70). Exact: 11–12× faster than the frog code.
- **Operations:** with 64-cell leaves the port computes 1.8–2.7× as many free intervals
  as BKN (117,779 / 111,905 / 918,608 against 65,551 / 41,335 / 407,223), 0.5–0.8 of
  the distances (callgrind count of `count_ops.rb`: 499,562 / 459,070 / 2,159,729
  against 952,357 / 598,893 / 3,908,006) and fewer boxes. The "fewer operations" of
  the section above held for the 6-cell leaves only; with 64 it is fewer distances and
  boxes, more free intervals (cell-by-cell sweeps), and about as fast or faster.
- **No held-out claim (decided 2026-11-30).** The fix came after the Porto and Mopsi
  results were seen, so they are no longer held out, and the claim was dropped from the
  docs and the paper altogether: Porto and Mopsi are two more sets. The 1fe8ace results
  are kept as `archive/fd_cpp_results/1fe8ace_before_ov_fix/` (local, not tracked) (`heldout/` is now `queries/`).

## Ablation on HEAD (2026-11-30)

`examples/benchmarks/paper/ablation.jl` at 2825fc3 plus the new switch `:split_hints`
(split at the obstruction), all 40 files per dataset, AMD machine; three runs (the
first hit the 10-minute limit during `-boundary_rule`): `output/paper/ablation_head`,
`_head2`, `_head3` (local). Time over the instrumented `all` (0.055 / 0.067 / 0.233 s;
pristine is 0.89 / 0.83 / 0.89 of it):

| Off | sigspatial | characters | geolife |
|---|--:|--:|--:|
| box_far | 0.98 | 0.98 | 0.99 |
| upper_bound | 0.99 | 0.97 | 1.00 |
| single_steps (walk on one curve) | 1.27 | 1.16 | 1.16 |
| ball_walk (both walks) | 1.81 | 1.96 | 1.41 |
| far_vertex | 1.15 | 1.21 | 1.14 |
| box_search (banded sweep) | 8.90 | 3.45 | 131 |
| skip_unentered | 3.79 | 2.57 | 86 |
| boundary_rule (exits by their side) | 10.96 | 4.05 | 158 |
| arc_skip (balls in the scans) | 1.77 | 1.50 | 3.58 |
| split_hints | 1.08 | 1.03 | 1.56 |
| one_side_split | 1.07 | 1.07 | 1.03 |

`vertex_walk`, `simplify`, `sausage_walk` and `full_box` do nothing on this data at HEAD.
Without the split hints, geolife visits 1.27 M boxes instead of 0.62 M. Checked against
BKN's source: the side rule (with the segment across), exits computed only when needed,
side intervals passed to the parts, empty-input skipping and box shrinking are all in
`FrechetLight`; BKN split at the middle and recurse to single cells. Ours: the split
hints, the one-side split, the 64-cell leaves. Below dimension 64 the decider reads none
of the boxes of the trees.

All three changes undone (`SWEEP_CELLS = 1` by a temporary edit, both split switches off;
`output/paper/ablation_bknpolicy`): 0.064 / 0.075 / 0.397 s against `all` 0.055 / 0.067 /
0.233 s (1.16 / 1.12 / 1.70). Single-cell leaves alone (pristine): 0.048 / 0.058 / 0.227
against 0.049 / 0.056 / 0.207. Against the port's speedup over BKN on the sample (1.96 /
1.18 / 1.74, Ryzen): the changes explain geolife, not sigspatial; the rest is
implementation, not isolated.

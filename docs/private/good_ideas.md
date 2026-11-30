# The ideas that paid off

The ideas behind the current version (commit 2825fc3 and the documentation fixes after
it) that made it faster or better, and that are still in the code. It is drawn from the
three extractions: [ideas.md](ideas.md) (522 ideas, FrechetDist 3.2–3.4, grouped and
ranked in [ideas_2.md](ideas_2.md)) and [ideas_3.md](ideas_3.md) (151 entries, from the
ablation switches to the decider comparison). Ideas that were tried and dropped, that
were overtaken by later ones, or that are not in the code any more are left out; so are
small tunings and housekeeping.

**Credit.** *user*: proposed or required by the user. *AI*: found by Claude (Anthropic's
Claude Opus 5.5 and Sonnet 5.5). *AI reviewer*: from the reviewing model. When an idea
comes from the literature the source is named: BKN is Bringmann, Künnemann and Nusser,
*Walking the dog fast in practice* (SoCG 2019, JoCG 2021) and their code
(`FrechetLight`); HR is Har-Peled and Raichel, *The Fréchet distance revisited and
extended* (TALG 2014); AG is Alt and Godau (1995); CHR is Conradi, van der Hoog and
Rotenberg, *On computing the (exact) Fréchet distance with a frog* (SoCG 2026).
"As BKN" means the idea is theirs, reimplemented here; "new" means we know of no source.

**Numbers.** The current results are those of `docs/src` (decide.md, exact.md,
performance.md) and of `examples/benchmarks/cpp_compare/fd_cpp/results/`. The numbers
under an idea are those measured when it went in, on the code of that day; later changes
moved them. Times are for one thread. The three datasets of BKN's decider benchmark are
given in the order sigspatial / characters / geolife.

## Where it stands

- **The decider** (`frechet_c_decide_exact`, exact up to the rounding of the free
  intervals). Against BKN's C++ decider with the same flags
  (`-O3 -march=native -fno-math-errno`) on 13 sets of curves and three machines (AMD
  Ryzen 7 5700G, Qualcomm Snapdragon X Elite, Intel Core Ultra 7 265): the Julia
  package is 1.2–2.5 times as fast on 8 sets, about as fast on 4, and slower on Berlin
  (curves of 6–12 vertices, decided in tens of nanoseconds); the same algorithm ported
  to C++ is 1.1–2.7 times as fast on every set and machine. All 897,000 answers of the
  port on BKN's benchmark equal BKN's.
- **The distance by bisection** (`frechet_c_compute_bisect`). On the 800 pairs of CHR's
  benchmark: 1.06 s against 1.45 s for BKN's distance code and 33.95 s for CGAL (atol
  1e-10); at rtol 1e-14, 1.28 s against 1.90 s.
- **The exact distance** (`frechet_c_compute_exact`, the critical value itself). On the
  first 50 pairs of each set of the same benchmark (400 pairs), 6.06 s against 74.28 s
  and 65.66 s for the two exact codes of CHR (the sweep and the Dijkstra variant): 11–12
  times faster.
- **High dimensions and Hilbert spaces.** Bisection on 780 pairs of video clips in
  ℝ^1200 in 14.6 s, on 66 pairs in ℝ^19200 in 62.5 s; 4.7 and 14.0 times faster in a
  Hilbert space with cached distances. Against Fred (16 threads) 81 and 158 times
  faster, and Fred returns too low a value on 5 of 55 pairs.

In the old paper (*The Fréchet distance unleashed*) the erratum said BKN's C++ code was
orders of magnitude faster than the Python and Julia codes. This is now reversed.

## A. The decider

### A1. Exactness of the floating-point decider (AI; the test is AG's)

The free interval of a vertex on a segment is computed from the closest point of the
segment, and whether the free space continues through a vertex is decided by comparing
the vertex's squared distance with `r^2` directly. Every shortcut below (boxes, balls,
sausages, walks) has a relative margin far above its rounding (1e-9), so it settles a
case only when the cell-by-cell computation would give the same intervals. The answers
are those of the plain sweep up to rounding at the distance itself. Equivalence tests
against the sweep (0 mismatches in 11,505 decisions at the time) caught every
regression, and the exact distance (C) relies on it.

### A2. Prepared curves and lazy trees

- **`DecideCurve`** (AI; as BKN's `Curve`): a curve prepared once for many queries, with
  its bounding box, its width, its prefix lengths, and its tree. The O(1) filters then
  do not touch the vertices. The prefix lengths, which the ball tests of A3 and A4 need,
  are computed at preparation, as BKN does.
- **Lazy box trees** (user): the segment tree of the bounding boxes of the pieces, built
  top down when a decision first needs a node; the top of the tree by one scan of the
  curve (a box per 128 points, also the user's idea). Only 10–27% of the build work of
  the full trees is ever done, which saved 18–39% when the build was timed. The default
  below dimension 64. (Historical: since the side scans and the far test moved to
  balls of pieces, the decider reads none of the boxes below dimension 64, so the lazy
  tree now costs nothing there; it matters for sausage trees, A7.)
- **One task-local workspace** (AI): the two boundary arrays of the search are lent by
  the task instead of allocated per search or kept per tree. Geolife: 37.4 MB to 61 KB
  allocated per pass, and the GC time of the pass (2.3 ms) gone; the shared buffers stay
  in cache (first-edge computation on geolife 4.0 to 1.2 ms).

### A3. The filters (as BKN, with changes)

A profile once showed 98% of the time in the final search, because the cheap filters
of BKN were missing. With them, most queries never reach the search.

- **Endpoints, box distance, upper bound** (the first two as BKN; the width bound is ours,
  from the widths of the earlier package): the endpoints must be within `r`;
  if the bounding boxes of the curves are within `r` the answer is yes; so it is if the
  endpoint distance plus the widths of the two curves is at most `r`. The endpoint
  filter alone took the worst set from 63 to 7.8 times slower than C++ at the time.
- **Two greedy walks** (as BKN: `adaptiveGreedy`, `adaptiveSimultaneousGreedy`; the AI
  found the need by porting them): a walk on one curve at a time, and a walk on both at
  proportional rates, over pieces that lie in balls within `r` of each other, the steps
  doubling on success and halving on failure. Our earlier single walk ran one curve to
  its end and cornered itself. With both walks, the queries that FD searched but C++
  filtered fell from 136 / 425 / 139 to 32 / 78 / 45.
- **The filters in BKN's order** (as BKN): the one-curve walk, then a far vertex looked
  for from where it stopped (offsets growing by a factor 1.5, as BKN's `negative`), then
  the proportional walk. 17.99 / 13.91 / 63.64 to 16.61 / 13.56 / 61.47 ms on the sample
  of the day.
- **The far test by balls** (user's suggestion to use balls for boxes; the technique is
  BKN's `isPointTooFarFromCurve`): whether a point has a point of the other curve within
  `r` is found by walking along that curve by pieces, skipping a piece whose ball is too
  far and doubling the step, halving it otherwise, instead of descending the box tree.
  The same queries settled at 2.25 / 2.47 / 6.17 ms instead of 3.37 / 3.53 / 10.02 ms,
  with no box test. The two ends of the curve are tested first (AI; BKN does the same):
  the probed vertices are often near an end (0.062 to 0.051 ms on characters).
- **The ball of a step** (as BKN): a walk step is tested by the ball of the piece
  without its first segment, which the free cell the walk starts in covers, centred at
  the lower of the middle vertices.

### A4. The box search (BKN's, with changes of ours)

The search is the recursive box search of BKN's `FrechetLight` (`getReachableIntervals`),
reimplemented. Checked against their source (`raw/frechet/src/frechet_light.cpp`): the
following parts are theirs.

- **Recursive boxes** (as BKN; the first form here was the AI's own, over segment trees
  of bounding boxes): a box computes the reachable parts of its top and right edges from
  those of its left and bottom edges, and is split in two when it cannot. When it replaced
  the fixed-block sweep, the hard geolife file went from 465 to 323 ms and the geolife
  total from 53 to 23 s. Every later speed-up of the decider, the bisection and the exact
  distance runs on it.
- **Skip unentered boxes, shrink boxes entered from one side** (as BKN's
  `emptyInputsRule` and `boxShrinkingRule`).
- **Exits decided from one side** (as BKN's `calculateQSimple1/2`): an exit side whose
  free part is one run is decided when the start of the run is reachable: from the corner,
  or from the entry below it through the segment across the box (BKN's
  `getFreshQSimpleInterval`, here `line_free`). In its first released form (3.3.0) it
  brought the decider sample from 0.176 / 0.148 / 1.34 s to 0.114 / 0.117 / 0.861 s.
- **Only the exits that are read** (as BKN's invalid output ids and `boundaryPruningRule`):
  a box on the right edge of the diagram needs only its top exits, one on the top edge
  only its right exits.
- **Side runs passed to the parts** (as BKN's `qsimple_outputs`): here first missing, and
  fixed (geolife search 88 to 73 ms; 138,385 of 211,793 runs inherited).
- **Side scans by balls** (BKN's `continueQSimpleSearch`; the user had suggested balls
  for boxes): the free run of a side is found by stepping over pieces of the other curve
  by their balls, the steps doubling and halving. Full-row scans 94.5 / 28.3 / 586.1 to
  47.2 / 18.3 / 298.3 ms with identical results; the segment across skips vertices the
  same way.

Ours (AI), as far as we know:

- **Split at the obstruction**: an undecided box is split where the free run of its side
  breaks, or below the vertex that blocks the segment across it; BKN split at the middle
  of the longer side. On the hardest geolife query the boxes fell from 2,529 to 63
  (development time). On HEAD, with the hints off (ablation switch `:split_hints`):
  geolife 1.56 times slower and 1.27 M boxes instead of 0.62 M; sigspatial and characters
  within noise (1.08, 1.03). With the one-side split also off (BKN's split policy): 1.16 /
  1.04 / 1.32.
- **Split across the one needed side**: a box that needs the exits of one side only is
  cut across that side, if it is at most 3 times longer than wide, so that each half again
  needs one side (found by tracing BKN's boxes against ours). Boxes on characters 24,140
  to 18,640 (development); on HEAD, with the switch `:one_side_split` off, within noise
  (1.07 / 1.07 / 1.03, one round): a refinement of the split at the obstruction.
- **Leaves of 64 cells**: a box of at most 64 cells is swept cell by cell; BKN recurse down
  to single cells. This computes more free intervals than BKN and visits far fewer boxes.
  Smaller leaves (6 cells, tried in 1fe8ace) made OV, whose free space breaks into many
  small parts, visit 2.44 million boxes instead of 0.31 million: OV went from 260 to
  145–152 ms, and its speedup over BKN from 0.90–0.94 to 1.61–1.82.
- **Implementation**: the reachable parts are kept in two flat arrays of edges (the bottom
  edges of the columns, the left edges of the rows), lent by the task, with the ranges
  that may be nonempty carried by each box (geolife search 31.4 to 28.3 ms), instead of
  BKN's vectors of intervals; side scans in three loops (before, in, after the run): 10%
  of the scan.
- **Free boxes, for sausage trees**: with segment trees of sausages (A7), a box whose two
  pieces lie within `r` of each other is settled through its boundary.

### A5. What was removed

Three tests that once helped cost more than they settled after the search above:

- the decisions on simplified curves (error `r/8`): they settled 0.3% of the queries
  (geolife 1%); geolife 0.117 to 0.109 s without them;
- the greedy walk through pairs of vertices: without it the ball walks take its
  queries;
- the test of a whole box as free, for box trees (the scans of its sides decide such a
  box, as in BKN's search, which has no such test): box counts unchanged, stages 6.6 /
  5.8 / 40.9 to 6.4 / 5.3 / 38.6 ms. It stays for sausage trees.

The simplification rounds are behind `SIMPLIFY_DECISIONS`, not deleted; the vertex walk
is still run where the ball walks are not (curves of two vertices, other callers).

### A6. Code shape (AI)

Each a few percent, together a clear part of the lead on the fast sets:

- one flat loop for both walks (`adaptive_walk(Val(both))`), with the end steps and the
  proportional step written into it: about 5–7% of the whole characters pass;
- a short entry: only the endpoint test inline, the rest and the error checks out of
  line (`decide_close_ends`): the endpoint-settled queries 19.4 to 16–17 ns;
- `@inline` on the box-search helpers that pass large tuples (AI reviewer), and on the
  vertex step of the walk;
- a type-instability fix (two closure types in one variable in `side_exits`);
- `ifelse` instead of `max` and `@inbounds` in the ball of a piece.

### A7. High dimensions and Hilbert spaces

- **Points of any type** (user): BCG and FrechetDist made generic over the point type,
  with `Vector` points for high dimensions and the static path unchanged and
  bit-identical. At D = 6000, 2.9 s of compilation instead of 11–14 min, and 5–7 times
  faster. Curves of matrix columns and the dimension-free `AnyDim` marker (user) compile
  once for every dimension.
- **Sausage trees** (user: "the right dimensionless representation"): a piece is the
  segment joining its ends, thickened to contain it; its tests need only distances, so
  they do not degrade with the dimension as bounding boxes do. Radii bottom up by sums,
  as in the user's polygon hierarchies. The default from dimension 64 on.
- **The sausage walk** (user): a sausage node bounds the Fréchet distance between its
  piece and its segment, so a walk can match two long, nearly straight runs in one step.
  A rotated segment refined into many vertices is settled at the first step (2 ms to
  30 µs in the plane). From dimension 6 on (the user's threshold).
- **Curves in a Hilbert space** (user): virtual points known only through a kernel, with
  all the Hilbert logic in the primitive layer (the user's rule) and the point type
  choosing it by dispatch, so the other paths compile to the same code. Each pairwise
  distance is cached once per dataset (the user's "aggressive caching"), in lazily
  allocated blocks with double-checked locking (made correct on an AI reviewer's
  remark). The free interval is computed by the law of cosines and Kahan's area formula.

## B. The distance by bisection (AI)

`frechet_c_compute_bisect` halves an interval with the decider on prepared curves. Its
value is the decider underneath: most decisions, far from the answer, are settled by the
filters.

- **First probe at the endpoint distance** plus the tolerance: the distance is often
  that of the endpoints, and then one decision settles it.
- **Geometric, then arithmetic midpoints**, while the ends are far apart in ratio; no
  stall in floating point.
- **No width pass**: the prepared curves skip the O(n) width, which bisection rarely
  uses.

## C. The exact distance

- **HR's algorithm** (user asked for HR Section 6; the critical values are AG's three
  kinds): sample critical values, search them with the decider, list every critical
  value in the final interval (the monotonicity values by a kinetic sweep), return the
  smallest the decider accepts. The package's first distance with no tolerance; every
  fast path was checked against it.
- **Bracket by bisection first** (AI): bisect with the fast decider to relative width
  1e-10, then list only the critical values in that narrow interval. A geolife pair 18.9
  to 3.55 ms (median); bit-identical on 3,009 cases.
- **The narrow listing from coordinates** (AI): segments with no value in the interval
  are skipped, and the classification uses squared distances; profiling found the square
  roots were the cost. The largest geolife pair 4.07 to 1.91 s.
- **Table-free default, certified** (AI): no table of 40 bytes per pair; the ends and the
  minimality are certified by the fast decider, with a fallback to the tables when a
  certification fails. A reference (`method = :tables`, `ExactTables`, built in
  parallel; the user asked for the threading) shares only the free-interval functions
  with the fast path. Bit-identical on 3,009 recorded cases and 1,510 benchmark pairs.
- **A robust kinetic sweep** (AI; the balanced tree on the user's insistence): ties an
  ulp apart, at segment ends, and points entering together were fixed against a bitwise
  brute-force stress test; the order is a `SortedSet` compared at the current radius, as
  in the paper. Every critical value is computed by one sequential function, so sampled
  and listed values are the same `Float64`.

## D. Measuring fairly

These made the numbers trustworthy, and several overturned conclusions.

- **`-fno-math-errno`** (AI): BKN squares with `std::pow(x, 2)`, which their default
  flags keep as a library call (about half of the decider's instructions). With the
  flag, BKN's decider is about 5 times faster, with the same answers. Every C++ code is
  now built with `-O3 -march=native -fno-math-errno` (CGAL and the frog code also
  `-ffp-contract=off`). BKN's distance code went from 9.8 to 1.47 s, and the earlier
  claim of being 8 times faster than BKN was withdrawn.
- **A C++ port of the decider** (user asked for it; AI wrote it): the same algorithm,
  operation for operation, built into one program with BKN's code. It separates the
  algorithm from the language: the port wins on every set and machine. Its fused
  multiply-adds were placed where compiled Julia fuses (AI's FMA audit), so its answers
  are those of the Julia package.
- **Queries with known answers** (user): the distance `d` of each pair is computed first,
  and the query is `d(1 ± δ)`, the sign by a fair coin, with δ from 2^-10 to 2^-22. So
  every answer is checked, and the speedup is seen not to depend on δ (within about 7%).
- **More data and more machines** (user suggested the machines; AI proposed CHR's
  benchmark as decider queries): BKN's benchmark, Porto taxis, Mopsi routes and the
  eight sets of CHR; x86-64 (AMD and Intel) and ARM64.
- **Timing whole passes** (AI): the timer costs 1.3 µs per call on the AMD machine, so
  per-query timings distort the ratios and hide the GC; passes are timed whole, the
  minimum of 30, in alternating rounds on a quiet machine, the median of 10.
- **Ablation and counters compiled out** (AI): switches for every test and counters of
  every operation, behind a constant `xp_on()` that removes them from the normal build.
  The counters change where Julia fuses multiply-adds, so timings are always of the
  uninstrumented code.
- **Per-query profiles and operation counts against BKN** (AI): instrumented C++ and
  query-by-query comparison found where each loss was, for example the walk that
  cornered itself (A3) and the boxes BKN splits differently (A4).
- **An independent checker** (AI): an Alt–Godau decider in the library found Fred's
  answers too low on 5 of 55 pairs.
- **A bug in BKN's code** (AI): `calcDistance` never ends once distances pass 2^19, so
  the Mopsi coordinates were converted to kilometres.
- **Claims** (user): differences within about 10% are "about even"; a claim is made only
  if it always or almost always holds (no claim of fewer operations: the search computes
  more free intervals than BKN's, and fewer other distances); no ratios against CGAL.

## E. Before the extractions: the 3.0 rewrite (from the changelog)

The rewrite of the old package (3.0, October 2026) came before the ideas were recorded,
so its credits are not known in detail (the AI did the rewrite, with reviews). What paid
off, as the change log lists it:

- **Correct results where the old code failed**: no crashes on repeated event times,
  constant curves, one-vertex curves and identical segments; certified lower bounds and
  ratios from `frechet_c_approx` and `frechet_c_compute`; the sweep price in closed form
  without absolute thresholds (it was wrong at large or small scales); the point-segment
  distance without cancellation; `Morphing_combine` without merged breakpoints on long
  curves; every repeated vertex with its own event.
- **Checks at the entry points**: only `Float64` curves; NaN and infinite vertices
  rejected with `ArgumentError` instead of failing inside.
- **Less work**: no allocation in the segment-segment distance, concrete queue types,
  linear width scans in the simplifiers, `DTW_d_compute` by dynamic programming, the
  event arrays of FEVER filled once.
- **One library underneath**: points, curves, norms and prefix lengths from
  BasicCompGeometry, and fewer dependencies (CSV, DataFrames and others moved to the
  examples).
- **A documented, tested package**: every export with a docstring and in the manual (the
  docs build fails on a missing one), Aqua in the tests, and the lifecycle tools.

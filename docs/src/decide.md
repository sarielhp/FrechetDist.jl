# Deciding, and the distance by bisection

`frechet_c_decide_exact(P, Q, r)` answers whether the continuous Fréchet distance of
two curves is at most `r`, exactly (up to the rounding of the free intervals), and
`frechet_c_compute_bisect(P, Q)` finds the distance to a given precision by bisection
with it. On the benchmarks below, the decision procedure takes 0.3 to 0.55 times the
time of the C++ code of Bringmann, Künnemann and Nusser, and the bisection is 8 times
faster than their distance computation and 27 times faster than CGAL's, at the same
precision.

```julia
using FrechetDist

frechet_c_decide_exact(P, Q, 0.8)              # is d_F(P, Q) <= 0.8?
frechet_c_compute_bisect(P, Q)                 # d_F(P, Q) to within 1e-10 relative
frechet_c_compute_bisect(P, Q; atol = 1e-10, rtol = 0)  # the stopping rule of BKN

# Many queries on the same curves: prepare them once.
A, B = FrechetDist.DecideCurve(P), FrechetDist.DecideCurve(Q)
frechet_c_decide_exact(A, B, 0.8)
```

## The decision procedure

The answer is that of the free-space reachability test of Alt and Godau (1995): the
free space of the two curves at radius `r` is the set of pairs of points, one on each
curve, within distance `r`; the distance is at most `r` exactly when a monotone path in
it joins the starting pair to the ending pair. The plain test sweeps all n m cells of
the diagram, one free interval per cell edge: O(n m d) time. `frechet_c_decide_exact`
gives the same answers, but settles most queries much sooner, by tests that are exact
as well, in this order:

1. **Endpoints and bounds** (O(1) on prepared curves). The endpoints must be within
   `r`. If every point of one curve is within `r` of every point of the other (by
   their bounding boxes), the answer is yes; so it is if the endpoint distance plus
   the widths of the two curves (the Fréchet distance of each to the segment joining
   its ends) is at most `r`.
2. **Greedy walks** (prove "yes"). A monotone walk through pairs of vertices, each
   step to the closest of the next pairs, stays within `r` all the way: then so does
   the linear interpolation between them. A second walk takes adaptive steps over
   pieces of the curves that lie in balls within `r` of each other, and, from
   dimension 6 on, a third over pieces close (in the Fréchet distance) to segments
   whose ends are within `r`: two long, nearly straight runs are matched in one step.
3. **A far vertex** (proves "no"). A vertex of one curve with no point of the other
   within `r`, found by a descent of a tree of the pieces of the other curve; a few
   vertices spread along each curve are tried.
4. **Simplifications.** The curves are simplified with error `w` (a vertex is kept
   when it is farther than `w` from the last kept one), from `w = r/8` down, while a
   simplification keeps at most an eighth of the vertices. If the simplified curves
   are within `r - 2w`, the answer is yes; if they are farther than `r + 2w`, no.
5. **The free space, by boxes.** The diagram is split recursively into boxes, in four
   when square and in two across the longer side otherwise. A box that nothing enters
   is skipped. A box whose two pieces of curve lie within `r` of each other (or all
   farther apart) is free (or blocked) as a whole, and is settled through its
   boundary. A box of at most 256 columns and rows whose top and right edges are each
   free in one interval is often settled from its boundary alone: these are the
   pruning rules of Bringmann, Künnemann and Nusser, here with the free intervals
   found by skipping along the curves by arc length (a run of segments that is
   certainly within, or certainly beyond, `r` of a point is skipped in one step).
   Boxes of at most 8 × 8 cells are swept cell by cell.

All of it takes O(n + m) memory. The worst case is still O(n m d): a query close to
the distance between curves that wander within `r` of each other.

### Pieces of curves: boxes and sausages

The box search and the far-vertex test describe pieces of the curves (runs of
segments, in a binary tree of 8-segment blocks) by a container:

| Tree | A piece is described by | Default |
|---|---|---|
| `LazyBoxTree` | its bounding box, computed when first needed (the top of the tree by one scan of the curve, a subtree by one scan of its piece) | below dimension 64 |
| `BoxTree` | its bounding box, all computed when the curve is prepared (the curve can then be shared by threads) | never |
| `SausageTree` | a *sausage*: the segment joining the ends of the piece, thickened by the largest distance from a vertex of the piece to it | from dimension 64 on |

A bounding box grows with the dimension: in ℝ^1200, the box of a few video frames
contains points far from all of them, and the tests that use it rarely succeed. A
sausage does not: its tests need only distances between points. Two pieces lie within
`r` of each other when the farthest ends of their segments are within `r` minus the
two thicknesses (the distance between points of two segments is convex, so it is
largest at their ends); a point is away from a piece by its distance to the segment
minus the thickness. A sausage node also stores an upper bound on the Fréchet distance
between its piece and its segment, which the third greedy walk uses. Nodes are filled
when first read, a bottom node by a scan of its piece, a node above from its children
in O(d).

The tree can be chosen: `frechet_c_decide_exact(P, Q, r; tree = SausageTree)`, or
`DecideCurve(P, SausageTree)`. Since a sausage needs only distances, it is also the
tree of curves in a Hilbert space known only through distances (see [Curves in Hilbert
spaces](@ref)).

### Prepared curves

`DecideCurve(P)` checks a curve once and stores its bounding box and width, so that the
O(1) tests of the first step do not touch its vertices; the tree and the prefix lengths
are built when a decision first needs them, and kept. Most decisions need little or
none of the tree (on the benchmark below, building on demand does 10% to 27% of the
work of building every tree up front). `DecideCurve(P, Tree; width = false)` skips the
width (an O(n) pass); the bisection does that.

## The distance by bisection

`frechet_c_compute_bisect(P, Q; rtol = 1e-10, atol = 0)` keeps an interval known to
hold the distance and halves it with the decision procedure on prepared curves, until
it is at most `max(atol, rtol * lo)` long; it returns the middle. The interval starts
at the endpoint distance (a lower bound) and the largest distance between the bounding
boxes (an upper bound). The first decision is at the lower bound plus the tolerance:
the distance is often that of the endpoints (the curves end at their farthest pair),
and then that one decision settles it. While the ratio of the ends is large, the
interval is split at their geometric mean, then at the middle. Most decisions are
settled by the filters; only the last few, close to the distance, search the free
space.

With `rtol` down to about 1e-14 the result is the distance up to the rounding of the
decision procedure; [the exact distance](@ref "The exact distance") is the critical
value itself.

## Results

One thread, AMD Ryzen 7 5700G, Julia 1.13.3, g++ 16.2. Every program reads the curves
first, runs once untimed, and reports the minimum of three timed runs.

### The decider benchmark of Bringmann, Künnemann and Nusser

The query files of *Walking the Dog Fast in Practice* (SoCG 2019): each holds 1000
queries (a pair of curves and a radius at the distance times `1 ± 10^l`, `l` from -1 to
-10) on one of three datasets. They are run against the C++ code
(`FrechetLight::lessThanWithFilters`, commit 93f8d44, built with the flags of their
default build). FrechetDist on prepared curves, with the trees built inside the timed
decisions; the C++ code computes its bounding boxes and prefix lengths untimed. On 40
random query files per dataset (40,000 queries each; every query gets the same answer
from both):

| Dataset | Curves | C++ | `frechet_c_decide_exact` | ratio |
|:--|--:|--:|--:|--:|
| sigspatial (GIS Cup 2017) | 20,199 | 0.242 s | 0.105 s | 0.43 |
| characters (handwriting) | 2,858 | 0.372 s | 0.112 s | 0.30 |
| geolife (GPS) | 16,966 | 1.520 s | 0.821 s | 0.54 |

FrechetDist is faster on 30, 39 and 28 of the 40 files. On the others, both take at
most 6 ms for the 1000 queries; the largest loss is 1.82 ms against
0.86 ms (geolife), where the cost of its filters per query dominates. Building the
trees when the curves are read instead (untimed, as the C++ code does with its boxes)
saves little: 0.094, 0.106 and 0.725 s. The setup, scripts and more tables are in
`examples/benchmarks/cpp_compare/README.md` of the repository; `ruby
examples/benchmarks/reproduce.rb decider` reruns it (see [Reproducing the benchmarks](@ref)).

### The distance: against BKN and CGAL

The benchmark of Conradi, van der Hoog and Rotenberg, *On computing the (exact)
Fréchet distance with a frog* (SoCG 2026): eight sets of real planar curves; the first
100 pairs of each, 800 in all (`ruby examples/benchmarks/reproduce.rb distance` reruns
it). Total seconds:

| Set | bisection, atol 1e-10 | BKN, atol 1e-10 | CGAL, 1e-10 | bisection, rtol 1e-14 | BKN, rtol 1e-14 |
|:--|--:|--:|--:|--:|--:|
| geolife | 0.12 | 0.22 | 1.03 | 0.17 | 0.34 |
| pigeons | 0.18 | 0.44 | 1.76 | 0.27 | 0.73 |
| athens | 0.16 | 0.49 | 2.27 | 0.20 | 0.65 |
| ov | 0.61 | 7.96 | 25.99 | 0.73 | 10.07 |
| chicago | 0.01 | 0.05 | 0.16 | 0.01 | 0.07 |
| drifter | 0.09 | 0.17 | 1.01 | 0.14 | 0.29 |
| unid | 0.00 | 0.01 | 0.11 | 0.00 | 0.01 |
| berlin | 0.00 | 0.00 | 0.01 | 0.00 | 0.00 |
| **total** | **1.18** | **9.34** | **32.33** | **1.53** | **12.18** |

- BKN is `FrechetLight::calcDistance` (stopping rule `max - min < 1e-10`; the rtol
  column is a copy with `max - min < 1e-14 min`); CGAL is its dD Fréchet distance
  package with error 1e-10.
- Per pair, at atol 1e-10, FrechetDist is faster than BKN on 63 to 100 of the 100 pairs
  per set and faster than CGAL on 86 to 100. Its losses are mostly cheap pairs (BKN's
  median on them: 0.66 ms on geolife, 0.31 ms on pigeons, 3 µs on unid); the worst
  ratio is 6.9 (10.4 ms against 1.5 ms).
- Accuracy against exact values (the sets whose coordinates the exact code of Conradi
  et al. represents exactly): FrechetDist within 5.1e-11 (half the tolerance, plus
  rounding), BKN within 8.4e-11. At rtol 1e-14, FrechetDist is within 7.5e-14 relative
  of the exact values.

### High dimensions

The sausages keep the search effective in high dimensions. On the 780 pairs of 40
video clips in ℝ^1200 (KTH actions at 40 × 30 pixels), the bisection takes 13.9 s in
all; on the 66 pairs of 12 clips in ℝ^19200 (160 × 120 pixels), 67.1 s. In a Hilbert
space with cached distances it is 3.8 and 14.4 times faster (see [Curves in Hilbert
spaces](@ref)).

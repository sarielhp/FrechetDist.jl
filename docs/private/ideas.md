# Ideas considered while building FrechetDist 3.2–3.4 (2026-11-25 to 2026-11-28)

This file lists every idea that came up in one four-day working session between the user (Sariel Har-Peled) and an AI coding agent on FrechetDist.jl and BasicCompGeometry (BCG). The session produced FrechetDist 3.1.0, 3.2.0 and 3.3.0, BCG 0.7.0 and 0.7.1, and the unreleased v3.4.0 (the changelog says "not yet released"; `Project.toml` is still 3.3.0).

**How it was compiled.** The session transcript was split into eight consecutive parts. A reader for each part listed every idea in that part, with its outcome and evidence, giving 618 idea records. They were then merged here: records describing the same idea in different parts became one entry, with the later part deciding the final outcome. This gives 522 entries. Each entry carries a hidden comment `<!-- src: p.i … -->` listing the per-part records it merges (part number, then position in that part), kept for traceability. Commits, tests and branches were checked against the repository where possible.

**Caution.** Credits, outcomes and verdicts are reconstructed from the conversation. They are judgments, not measurements: "who proposed it" depends on how the conversation went, and an idea can be both suggested by the AI and asked for by the user. The numbers quoted come from the session's own runs on the user's desktop machine.

**Times.** All times are UTC. A **When** line gives dates as month-day and times as hours:minutes, e.g. `11-27 14:11–14:38`. Commits are named by their short hash.

### Fields

- **What:** the idea, concretely.
- **Credit:** who brought the idea into the session, then details and a short quote where there is one. **Similar to:** prior work or known techniques the idea resembles ("—" if none).
- **Outcome:** what happened to it, then details. **Verdict:** how much it helped.
- **Why:** the evidence or reasoning behind the outcome and verdict.
- **When:** when it came up and when it was settled.

### Credit labels

- **user** — the user proposed the idea or explicitly asked for it. If the AI implemented something the user asked for, the credit is the user's.
- **AI** — the main AI agent proposed it.
- **AI reviewer** — an advisor, a review agent or another subagent (e.g. Fable) proposed it.
- **BKN**, **quick dog**, **Har-Peled–Raichel**, **frog**, **CGAL**, **Fred**, **Alt–Godau**, **other (named)** — the idea was taken directly from that source: BKN is the Bringmann–Künnemann–Nusser C++ decider; quick dog is the "quick dog" Fréchet paper; Har-Peled–Raichel is the exact algorithm the package follows (arXiv:1202.5610); frog, CGAL and Fred are the other Fréchet implementations benchmarked; Alt–Godau is the classic free-space algorithm. When the AI proposed something that is a known technique from one of these sources, the credit is AI and the source appears under **Similar to**.

### Outcome labels

- **used** — in the code, docs or process at the end of the session.
- **used then reverted** — adopted, then removed.
- **tried, not used** — implemented or measured, then dropped.
- **rejected** — decided against without (full) trying, or superseded.
- **pending** — offered or planned, never settled.

### Verdict labels

- **good** — clearly helped. **minor** — helped a little or was routine. **useless** — no effect. **harmful** — made things worse or would have. **unknown** — not measured or not decided.

## Summary table

Topic letters refer to the sections below. Each number links to the detailed entry.

| # | Idea | Topic | Credit | Outcome | Verdict |
|---|---|---|---|---|---|
| [1](#1-exact-continuous-decider-in-the-library) | Exact continuous decider in the library | A | user | used | good |
| [2](#2-robust-free-intervals-from-the-closest-point-exact-vertex-tests) | Robust free intervals from the closest point; exact vertex tests | A | AI | used | good |
| [3](#3-skip-doubly-unreachable-cells-stop-early-on-an-empty-column) | Skip doubly unreachable cells; stop early on an empty column | A | AI | used | minor |
| [4](#4-test-the-decider-against-the-existing-free-space-oracle) | Test the decider against the existing free-space oracle | A | AI | used | good |
| [5](#5-exact-arithmetic-fallback-for-ties-in-the-decider) | Exact-arithmetic fallback for ties in the decider | A | AI | pending | unknown |
| [6](#6-use-the-users-frechet_decider_pid-as-the-benchmarks-frechetdist-side) | Use the user's `frechet_decider_PID` as the benchmark's FrechetDist side | A | user | used then reverted | minor |
| [7](#7-approximate-decision-with-ε--001-inside-frechet_decider_pid) | Approximate decision with ε = 0.01 inside `frechet_decider_PID` | A | user | tried, not used | useless |
| [8](#8-decide-by-calling-frechet_c_approx-directly) | Decide by calling `frechet_c_approx` directly | A | user | tried, not used | harmful |
| [9](#9-a-dedicated-approximate-decider-frechet_c_approx_decidep-q-r-ε) | A dedicated approximate decider `frechet_c_approx_decide(P, Q, r, ε)` | A | AI | rejected | unknown |
| [10](#10-measure-before-optimizing-the-plain-library-decider-against-pid) | Measure before optimizing: the plain library decider against PID | A | AI | used | good |
| [11](#11-drop-the-simplification-hierarchies) | Drop the simplification hierarchies | A | AI | used | good |
| [12](#12-build-the-users-old-hierarchy-lazily) | Build the user's old hierarchy lazily | A | user | rejected | useless |
| [13](#13-put-the-optimizations-into-the-librarys-frechet_c_decide_exact) | Put the optimizations into the library's `frechet_c_decide_exact` | A | AI | used | good |
| [14](#14-goal-make-the-julia-decider-faster-than-the-c-with-generic-changes) | Goal: make the Julia decider faster than the C++ with generic changes | A | user | used | good |
| [15](#15-study-and-port-bkns-filters) | Study and port BKN's filters | A | AI | used | good |
| [16](#16-endpoint-distance-filter) | Endpoint distance filter | A | AI | used | good |
| [17](#17-greedy-monotone-vertex-walk) | Greedy monotone vertex walk | A | AI | used | minor |
| [18](#18-the-greedy-walk-should-produce-a-simplification) | The greedy walk should produce a simplification | A | user | pending | unknown |
| [19](#19-upper-bound-filter-from-curve-widths) | Upper-bound filter from curve widths | A | AI | used | good |
| [20](#20-farthest-bounding-box-test-c-style) | Farthest bounding-box test, C++ style | A | AI | used | good |
| [21](#21-adaptive-greedy-ball-walk) | Adaptive greedy ball walk | A | AI | used | good |
| [22](#22-far-vertex-test-vertex-with-nothing-within-r-with-tree-descent) | Far-vertex test ("vertex with nothing within r") with tree descent | A | AI | used | good |
| [23](#23-order-of-the-filters-far-vertex-test-only-after-the-walks-fail) | Order of the filters: far-vertex test only after the walks fail | A | AI | used | good |
| [24](#24-tests-that-the-new-filters-never-contradict-exact-distances) | Tests that the new filters never contradict exact distances | A | AI | used | good |
| [25](#25-simplification-rounds-inside-the-exact-decider) | Simplification rounds inside the exact decider | A | AI | used | minor |
| [26](#26-halving-rule-against-quarter-rule-for-stopping-the-rounds) | Halving rule against quarter rule for stopping the rounds | A | AI | used | minor |
| [27](#27-faster-simplification-for-the-rounds-simplify_vertices) | Faster simplification for the rounds (`simplify_vertices`) | A | AI | used | good |
| [28](#28-other-schedules-for-the-simplification-rounds) | Other schedules for the simplification rounds | A | AI | tried, not used | useless |
| [29](#29-banded-pruned-free-space-sweep) | Banded (pruned) free-space sweep | A | AI | used | minor |
| [30](#30-profile-the-hard-geolife-queries) | Profile the hard geolife queries | A | user | used | good |
| [31](#31-fixed-size-block-sweep-classified-by-bounding-boxes) | Fixed-size block sweep classified by bounding boxes | A | AI | used then reverted | good |
| [32](#32-block-size-for-the-strip-sweep) | Block size for the strip sweep | A | AI | used | minor |
| [33](#33-block-sweep-against-cell-sweep-equivalence-tests) | Block sweep against cell sweep: equivalence tests | A | AI | used | good |
| [34](#34-recursive-box-decomposition-over-per-curve-bounding-box-trees) | Recursive box decomposition over per-curve bounding-box trees | A | AI | used | good |
| [35](#35-skip-boxes-that-nothing-enters) | Skip boxes that nothing enters | A | AI | used | minor |
| [36](#36-remove-the-empty-classification-from-both-trees) | Remove the "empty" classification from both trees | A | AI | used | good |
| [37](#37-leaf-size-for-the-recursive-search-4-or-8) | Leaf size for the recursive search (4 or 8) | A | AI | used | minor |
| [38](#38-ball-tests-as-a-second-box-classifier) | Ball tests as a second box classifier | A | AI | tried, not used | harmful |
| [39](#39-exact-full-test-for-the-smallest-boxes-vertices_within) | Exact "full" test for the smallest boxes (`vertices_within`) | A | AI | used | minor |
| [40](#40-count-recursion-calls-by-outcome) | Count recursion calls by outcome | A | AI | used | minor |
| [41](#41-four-way-split-of-square-boxes) | Four-way split of square boxes | A | AI | used | minor |
| [42](#42-remove-bounds-checks-in-the-per-cell-kernel) | Remove bounds checks in the per-cell kernel | A | AI | used | good |
| [43](#43-exactness-defined-up-to-rounding-at-the-distance-itself) | Exactness defined up to rounding at the distance itself | A | AI | used | minor |
| [44](#44-boundary-rules-for-settling-mixed-boxes-first-form) | Boundary rules for settling mixed boxes, first form | A | AI | used then reverted | harmful |
| [45](#45-per-cell-against-per-box-overhead) | Per-cell against per-box overhead | A | AI | used | good |
| [46](#46-boundary-rule-for-box-exits-from-single-free-runs) | Boundary rule for box exits from single free runs | A | AI | used | good |
| [47](#47-arc-length-skipping-of-runs-that-are-certainly-empty-or-certainly-free) | Arc-length skipping of runs that are certainly empty or certainly free | A | AI | used | good |
| [48](#48-size-limit-for-the-boundary-rule-boundary_rule_max) | Size limit for the boundary rule (`BOUNDARY_RULE_MAX`) | A | AI | used | minor |
| [49](#49-no-dimension-gate-for-the-boundary-rule) | No dimension gate for the boundary rule | A | AI | rejected | useless |
| [50](#50-classification-counters) | Classification counters | A | AI | used | good |
| [51](#51-the-full-block-test-is-weak-near-the-distance) | The full-block test is weak near the distance | A | user | used | minor |
| [52](#52-cheaper-handling-of-boundary-cells-inside-leaf-boxes) | Cheaper handling of boundary cells inside leaf boxes | A | AI | pending | unknown |
| [53](#53-blocked-row-or-column-inside-a-block) | Blocked row or column inside a block | A | AI | pending | unknown |
| [54](#54-a-fréchet-bound-per-block-inside-the-exact-search) | A Fréchet bound per block inside the exact search | A | user | rejected | useless |
| [55](#55-bkns-box-shrinking-and-partial-outputs) | BKN's box shrinking and partial outputs | A | AI | pending | unknown |
| [56](#56-plain-sweep-fallback-for-small-curves) | Plain-sweep fallback for small curves | A | AI | pending | unknown |
| [57](#57-split-rectangles-by-geometric-size-instead-of-index-ranges) | Split rectangles by geometric size instead of index ranges | A | AI | pending | unknown |
| [58](#58-reuse-buffers-across-queries) | Reuse buffers across queries | A | AI | pending | unknown |
| [59](#59-a-c-port-of-the-frechetdist-decider) | A C++ port of the FrechetDist decider | A | user | rejected | unknown |
| [60](#60-rename-frechet_decide_blocksjl-and-split-the-file) | Rename `frechet_decide_blocks.jl` and split the file | A | AI | pending | unknown |
| [61](#61-decidecurve-a-prepared-curve) | `DecideCurve`: a prepared curve | A | AI | used | good |
| [62](#62-precompute-each-curves-width-at-load) | Precompute each curve's width at load | A | AI | used | good |
| [63](#63-cache-the-box-tree-on-the-prepared-curve) | Cache the box tree on the prepared curve | A | AI | used | minor |
| [64](#64-measure-the-tree-building-share-of-the-running-time) | Measure the tree-building share of the running time | A | user | used | good |
| [65](#65-lazy-top-down-box-tree-lazyboxtree) | Lazy top-down box tree (`LazyBoxTree`) | A | user | used | good |
| [66](#66-lazy-trees-as-the-default-also-for-plain-calls) | Lazy trees as the default, also for plain calls | A | user | used | good |
| [67](#67-eager-boxtree-as-the-thread-safe-prepared-curve) | Eager BoxTree as the thread-safe prepared curve | A | AI | used | minor |
| [68](#68-fair-lazy-against-eager-comparison-that-counts-the-build) | Fair lazy-against-eager comparison that counts the build | A | AI | used | good |
| [69](#69-lazy-and-eager-trees-give-the-same-boxes-tests-with-long-curves-and-random-order) | Lazy and eager trees give the same boxes: tests with long curves and random order | A | AI | used | good |
| [70](#70-lazy_levels-sweep) | `LAZY_LEVELS` sweep | A | AI | tried, not used | unknown |
| [71](#71-instrument-the-lazy-fills) | Instrument the lazy fills | A | AI | used | minor |
| [72](#72-build-the-top-of-the-lazy-tree-in-one-scan-a-box-per-128-points) | Build the top of the lazy tree in one scan (a box per 128 points) | A | user | used | good |
| [73](#73-allocate-all-bounding-boxes-as-one-block-lo-and-hi-side-by-side) | Allocate all bounding boxes as one block, lo and hi side by side | A | user | used | minor |
| [74](#74-heap-index-pointer-free-tree-navigation) | Heap-index, pointer-free tree navigation | A | AI | used | good |
| [75](#75-bottom-out-the-trees-at-decide_block-segments) | Bottom out the trees at `DECIDE_BLOCK` segments | A | user | used | good |
| [76](#76-tune-the-bottom-and-leaf-size-4-6-8-12-16) | Tune the bottom and leaf size (4, 6, 8, 12, 16) | A | user | used | good |
| [77](#77-build-boxes-from-vertices-not-segments) | Build boxes from vertices, not segments | A | user | used | minor |
| [78](#78-cache-coherent-tree-layout) | Cache-coherent tree layout | A | user | used | minor |
| [79](#79-nan-marks-an-unbuilt-lazy-box) | NaN marks an unbuilt lazy box | A | AI | used | minor |
| [80](#80-fill-a-lazy-subtree-level-by-level) | Fill a lazy subtree level by level | A | AI | used | unknown |
| [81](#81-box-minmax-distance-without-square-roots-in-one-pass) | Box min/max distance without square roots, in one pass | A | AI | used | minor |
| [82](#82-svector-accumulators-and-ifelse-minmax-for-box-scans) | SVector accumulators and `ifelse` min/max for box scans | A | AI | used | minor |
| [83](#83-use-the-trees-for-the-approximation-algorithms) | Use the trees for the approximation algorithms | A | user | pending | unknown |
| [84](#84-test-the-decider-in-high-dimension-on-random-walks) | Test the decider in high dimension on random walks | A | AI | used | minor |
| [85](#85-ball-tree-for-points-without-coordinates) | Ball tree for points without coordinates | A | AI | rejected | unknown |
| [86](#86-sausage-tree-a-segment-thickened-into-a-minkowski-sum-with-a-ball) | Sausage tree: a segment thickened into a Minkowski sum with a ball | A | user | used | minor |
| [87](#87-pluggable-trees-through-a-piecetree-supertype) | Pluggable trees through a `PieceTree` supertype | A | user | used | good |
| [88](#88-sausage-distances-by-polarization-coordinate-free) | Sausage distances by polarization (coordinate-free) | A | AI | used | good |
| [89](#89-sausage-full-test-from-the-endpoint-pairs) | Sausage "full" test from the endpoint pairs | A | AI | used | minor |
| [90](#90-rounding-margins-scaled-to-certify-classifications) | Rounding margins scaled to certify classifications | A | AI | used | minor |
| [91](#91-dense-dimension-sweep-for-the-boxsausage-crossover) | Dense dimension sweep for the box/sausage crossover | A | AI | used | minor |
| [92](#92-automatic-tree-choice-by-dimension) | Automatic tree choice by dimension | A | user | used | minor |
| [93](#93-adversarial-test-close-rotated-segments-refined-to-1000-points) | Adversarial test: close rotated segments refined to 1000 points | A | user | used | good |
| [94](#94-random-points-on-the-16-dimensional-unit-sphere) | Random points on the 16-dimensional unit sphere | A | user | used | minor |
| [95](#95-respect-the-endpoint-precondition-in-test-harnesses) | Respect the endpoint precondition in test harnesses | A | AI | used | minor |
| [96](#96-measure-the-share-of-ρ-rescans) | Measure the share of ρ rescans | A | AI | used | minor |
| [97](#97-bottom-up-ρ-by-sums) | Bottom-up ρ by sums | A | AI | used | good |
| [98](#98-hybrid-ρ-exact-rescans-in-small-nodes-sums-above) | Hybrid ρ: exact rescans in small nodes, sums above | A | AI | tried, not used | useless |
| [99](#99-test-that-each-sausage-contains-its-piece) | Test that each sausage contains its piece | A | AI | used | minor |
| [100](#100-zigzag-check-of-hausdorff-type-against-fréchet-radii) | Zigzag check of Hausdorff-type against Fréchet radii | A | user | used | minor |
| [101](#101-a-fréchet-sausage-bound-and-the-sausage-walk) | A Fréchet sausage bound and the sausage walk | A | user | used | good |
| [102](#102-φ-by-a-running-maximum-projection-matching) | φ by a running-maximum projection matching | A | AI | used | good |
| [103](#103-the-box-diagonal-as-a-cheap-φ-bound) | The box diagonal as a cheap φ bound | A | user | rejected | useless |
| [104](#104-run-the-sausage-walk-after-the-far-vertex-test) | Run the sausage walk after the far-vertex test | A | AI | used | minor |
| [105](#105-gate-the-sausage-walk-by-dimension-sausage_walk_dim--6) | Gate the sausage walk by dimension (`SAUSAGE_WALK_DIM = 6`) | A | user | used | good |
| [106](#106-store-a-fréchet-bound-φ-per-sausage-tree-node-by-sums) | Store a Fréchet bound φ per sausage-tree node, by sums | A | user | used | minor |
| [107](#107-fréchet-bounds-for-arbitrary-index-ranges-from-canonical-nodes) | Fréchet bounds for arbitrary index ranges from canonical nodes | A | AI | used | minor |
| [108](#108-three-way-step-test-with-a-fallback-scan) | Three-way step test with a fallback scan | A | AI | used | good |
| [109](#109-linear-rounding-margin-for-radii) | Linear rounding margin for radii | A | AI | used | minor |
| [110](#110-mutation-check-of-the-φ-test) | Mutation check of the φ test | A | AI | used | minor |
| [111](#111-search-over-block-corners-instead-of-the-greedy-walk) | Search over block corners instead of the greedy walk | A | AI | pending | unknown |
| [112](#112-rotated-geolife-test) | Rotated-geolife test | A | AI | pending | unknown |
| [113](#113-measure-the-sausage-tree-on-the-2-d-benchmark) | Measure the sausage tree on the 2-D benchmark | A | AI | used | minor |
| [114](#114-run-the-decider-on-the-high-dimensional-data-sets) | Run the decider on the high-dimensional data sets | A | user | used | good |
| [115](#115-profile-the-hydraulic-decisions) | Profile the hydraulic decisions | A | AI | pending | unknown |
| [116](#116-the-three-kinds-of-critical-values) | The three kinds of critical values | B | Alt–Godau | used | good |
| [117](#117-exact-fréchet-distance-by-section-6-of-har-peledraichel) | Exact Fréchet distance by Section 6 of Har-Peled–Raichel | B | user | used | good |
| [118](#118-the-_exact-suffix-for-slow-exact-functions) | The `_exact` suffix for slow exact functions | B | user | used | minor |
| [119](#119-sampling-weighted-by-type-counts-rejecting-invalid-monotonicity-draws) | Sampling weighted by type counts, rejecting invalid monotonicity draws | B | AI | used | good |
| [120](#120-sequential-non-fastmath-loops-for-critical-values) | Sequential, non-fastmath loops for critical values | B | AI | used | good |
| [121](#121-dimension-dependent-acceptance-slack-64--16d-ulps) | Dimension-dependent acceptance slack (64 + 16√d ulps) | B | AI | used then reverted | minor |
| [122](#122-kinetic-sweep-swap-direction-decided-by-velocity) | Kinetic sweep: swap direction decided by velocity | B | AI | used | good |
| [123](#123-kinetic-sweep-tolerant-order-at-segment-ends-canonical-crossings-exact-entry-positions) | Kinetic sweep: tolerant order at segment ends, canonical crossings, exact entry positions | B | AI | used | good |
| [124](#124-kinetic-sweep-record-coincident-crossings-at-insertion-and-removal) | Kinetic sweep: record coincident crossings at insertion and removal | B | AI | used | good |
| [125](#125-widen-the-listing-window-sweep-past-hi-start-before-a) | Widen the listing window: sweep past hi, start before a | B | AI | used | minor |
| [126](#126-minimality-check-with-a-brute-force-fallback) | Minimality check with a brute-force fallback | B | AI | used | good |
| [127](#127-bitwise-stress-test-of-the-sweep-against-brute-force-on-degenerate-inputs) | Bitwise stress test of the sweep against brute force on degenerate inputs | B | AI | used | good |
| [128](#128-a-plain-array-for-the-sweep-order) | A plain array for the sweep order | B | AI | used then reverted | harmful |
| [129](#129-a-hand-written-treap-for-the-kinetic-order) | A hand-written treap for the kinetic order | B | AI | tried, not used | useless |
| [130](#130-sortedset-of-slots-ordered-at-the-current-radius) | `SortedSet` of slots ordered at the current radius | B | user | used | good |
| [131](#131-coincidence-check-walking-outward-from-the-neighbours) | Coincidence check walking outward from the neighbours | B | AI | used | minor |
| [132](#132-profiling-inputs-that-do-real-work) | Profiling inputs that do real work | B | AI | used | minor |
| [133](#133-exacttables-vertexsegment-parameters-computed-once) | ExactTables: vertex–segment parameters computed once | B | AI | used | good |
| [134](#134-bucketed-sampling-with-a-q-major-table-layout) | Bucketed sampling with a q-major table layout | B | AI | used | good |
| [135](#135-exactly-the-papers-4n2-draws) | Exactly the paper's 4N² draws | B | AI | used | minor |
| [136](#136-unroll-type-unstable-tuple-indexing-over-segtable) | Unroll type-unstable tuple indexing over `SegTable` | B | AI | used | minor |
| [137](#137-thread-the-onmd-table-build) | Thread the O(nm·d) table build | B | user | used | good |
| [138](#138-let-the-code-choose-its-own-thread-count) | Let the code choose its own thread count | B | user | rejected | useless |
| [139](#139-the-users-goal-rough-tree-approximation-refine-only-the-needed-free-space-greedy-morphing-where-cheap) | The user's goal: rough tree approximation, refine only the needed free space, greedy morphing where cheap | B | user | used | good |
| [140](#140-the-quick-dogs-free-space-partition-as-a-bracketing-step) | The quick dog's free-space partition as a bracketing step | B | user | tried, not used | useless |
| [141](#141-frechet_c_compute_bisect-the-distance-by-bisection-with-the-fast-decider) | `frechet_c_compute_bisect`: the distance by bisection with the fast decider | B | AI | used | good |
| [142](#142-first-probe-at-the-endpoint-distance) | First probe at the endpoint distance | B | AI | used | good |
| [143](#143-geometric-then-arithmetic-midpoints-floating-point-stalls) | Geometric, then arithmetic midpoints; floating-point stalls | B | AI | used | minor |
| [144](#144-skip-the-width-pass-for-bisection) | Skip the width pass for bisection | B | AI | used | minor |
| [145](#145-testset-for-frechet_c_compute_bisect) | Testset for `frechet_c_compute_bisect` | B | AI | used | minor |
| [146](#146-the-box-search-is-the-quick-dog-partition-cut-at-one-radius) | The box search is the quick dog partition cut at one radius | B | AI | used | good |
| [147](#147-a-lazy-l-u-hierarchy-kept-across-the-radii-of-a-bisection) | A lazy [L, U] hierarchy kept across the radii of a bisection | B | AI | pending | unknown |
| [148](#148-phase-profile-of-frechet_c_compute_exact) | Phase profile of `frechet_c_compute_exact` | B | AI | used | good |
| [149](#149-measure-the-listing-floor) | Measure the listing floor | B | AI | rejected | unknown |
| [150](#150-use-the-fast-decider-inside-frechet_c_compute_exact) | Use the fast decider inside `frechet_c_compute_exact` | B | AI | used | good |
| [151](#151-bisection-bracket-certified-by-the-tables-then-the-exact-search) | Bisection bracket, certified by the tables, then the exact search | B | AI | used | good |
| [152](#152-bit-identity-record-of-3009-cases-as-the-regression-gate) | Bit-identity record of 3009 cases as the regression gate | B | AI reviewer | used | good |
| [153](#153-cost-gate-for-the-bisection-path) | Cost gate for the bisection path | B | AI | used | minor |
| [154](#154-where-the-slow-pair-spends-its-time) | Where the slow pair spends its time | B | AI | used | good |
| [155](#155-memory-check-that-charges-the-random-sample-only-when-it-is-drawn) | Memory check that charges the random sample only when it is drawn | B | AI | used | good |
| [156](#156-skip-listing-segments-with-no-monotonicity-value-in-the-narrow-interval) | Skip listing segments with no monotonicity value in the narrow interval | B | AI | tried, not used | useless |
| [157](#157-list-only-vertices-within-the-radius-of-each-segment-found-with-the-trees) | List only vertices within the radius of each segment, found with the trees | B | AI | rejected | useless |
| [158](#158-trust-the-fast-decider-instead-of-the-table-checks-quickly) | Trust the fast decider instead of the table checks, quickly | B | AI | rejected | harmful |
| [159](#159-table-free-streaming-exact-prototype) | Table-free (streaming) exact prototype | B | AI | used | good |
| [160](#160-narrow-listing-from-coordinates-skipping-quiet-segments) | Narrow listing from coordinates, skipping quiet segments | B | AI | used | good |
| [161](#161-sorting-as-the-bottleneck-of-the-listing) | Sorting as the bottleneck of the listing | B | AI | tried, not used | useless |
| [162](#162-squared-distance-classification-with-a-margin-one-square-root-per-vertex) | Squared-distance classification with a margin, one square root per vertex | B | AI | used | good |
| [163](#163-separate-tight-loops-for-per-segment-values) | Separate tight loops for per-segment values | B | AI | used | minor |
| [164](#164-fuse-the-three-listing-loops) | Fuse the three listing loops | B | AI | tried, not used | harmful |
| [165](#165-movement-bound-for-skipping-quiet-segments) | Movement bound for skipping quiet segments | B | AI | used | good |
| [166](#166-validate-the-narrow-listing-against-the-full-table-sweep) | Validate the narrow listing against the full table sweep | B | AI | used | good |
| [167](#167-scan-candidates-in-increasing-order-instead-of-binary-search) | Scan candidates in increasing order instead of binary search | B | AI | tried, not used | minor |
| [168](#168-table-free-default-method--auto-certified-by-the-fast-decider) | Table-free default (`method = :auto`), certified by the fast decider | B | AI | used | good |
| [169](#169-fall-back-to-the-tables-when-the-certification-fails) | Fall back to the tables when the certification fails | B | AI | used | good |
| [170](#170-method--tables-an-independent-reference-decider) | `method = :tables`: an independent reference decider | B | AI | used | good |
| [171](#171-testset-table-free-against-tables) | Testset: table-free against tables | B | AI | used | good |
| [172](#172-smoke-test-the-library-in-higher-dimensions) | Smoke-test the library in higher dimensions | C | AI | used | minor |
| [173](#173-a-3d5d-regression-test) | A 3D/5D regression test | C | AI | pending | unknown |
| [174](#174-measure-compile-time-per-dimension) | Measure compile time per dimension | C | AI | used | good |
| [175](#175-per-function-compile-profiling) | Per-function compile profiling | C | AI | used | good |
| [176](#176-keep-one-julia-session-open) | Keep one Julia session open | C | AI | rejected | minor |
| [177](#177-a-packagecompiler-system-image-for-d--6000) | A PackageCompiler system image for D = 6000 | C | AI | rejected | unknown |
| [178](#178-a-precompiletools-workload-package-for-d--6000-option-a) | A PrecompileTools workload package for D = 6000 (option A) | C | AI | rejected | unknown |
| [179](#179-a-compile-time-branch-on-d-in-the-fp_-primitives-option-c) | A compile-time branch on D in the `fp_` primitives (option C) | C | AI | rejected | unknown |
| [180](#180-loops-instead-of-staticarrays-expressions-for-every-d) | Loops instead of StaticArrays expressions for every D | C | AI | rejected | harmful |
| [181](#181-ordinary-vectors-as-the-only-point-type) | Ordinary Vectors as the only point type | C | AI | rejected | harmful |
| [182](#182-make-bcg-and-frechetdist-generic-over-the-point-type-option-b) | Make BCG and FrechetDist generic over the point type (option B) | C | user | used | good |
| [183](#183-prototype-before-the-full-refactor) | Prototype before the full refactor | C | AI | used | good |
| [184](#184-kernel-benchmark-static-against-vector-points-on-hydraulic-data) | Kernel benchmark: static against Vector points on hydraulic data | C | AI | used | good |
| [185](#185-dimension-sweep-for-the-staticvector-crossover-documented) | Dimension sweep for the static/Vector crossover, documented | C | user | used | good |
| [186](#186-microbenchmark-hygiene-invokelatest-donotdelete-use-the-result) | Microbenchmark hygiene: `invokelatest`, `donotdelete`, use the result | C | AI | used | good |
| [187](#187-gpntseqdtp-with-pntseq-as-an-alias) | `GPntSeq{D,T,P}` with `PntSeq` as an alias | C | AI | used | good |
| [188](#188-concrete-type-parameters-never-abstract-fields) | Concrete type parameters, never abstract fields | C | AI | used | good |
| [189](#189-check-the-2d-memory-packing-on-a-mock-up) | Check the 2D memory packing on a mock-up | C | user | used | good |
| [190](#190-backward-compatibility-check-on-a-mock-up) | Backward-compatibility check on a mock-up | C | user | used | good |
| [191](#191-check-point-lengths-against-d-in-the-constructor-and-push) | Check point lengths against D in the constructor and `push!` | C | AI | used | good |
| [192](#192-dimension-free-curves-the-anydim-marker) | Dimension-free curves: the `AnyDim` marker | C | user | used | good |
| [193](#193-measure-per-d-compile-time-first-add-anydim-only-if-needed) | Measure per-D compile time first, add `AnyDim` only if needed | C | AI | rejected | unknown |
| [194](#194-columns-of-a-matrix-as-points-without-copying) | Columns of a matrix as points, without copying | C | user | used | good |
| [195](#195-separate-types-for-input-vertices-and-created-points-in-frechetdist) | Separate types for input vertices and created points in FrechetDist | C | AI | tried, not used | unknown |
| [196](#196-dynpntseq-one-type-for-matrix-built-and-points-built-curves) | `DynPntSeq`: one type for matrix-built and points-built curves | C | AI | rejected | unknown |
| [197](#197-copy-on-modify-through-a-shared-flag) | Copy-on-modify through a shared flag | C | AI | rejected | unknown |
| [198](#198-test-julias-push-on-a-vector-sharing-a-matrixs-memory) | Test Julia's `push!` on a vector sharing a matrix's memory | C | AI | used | good |
| [199](#199-opt-in-copy-matpntseqm-copy--false-and-careful-sharing-docs) | Opt-in copy: `MatPntSeq(M; copy = false)` and careful sharing docs | C | user | used | good |
| [200](#200-read-only-column-points-columnpoint) | Read-only column points (`ColumnPoint`) | C | AI | used | good |
| [201](#201-a-keyword-option-for-matpntseq-to-return-column-views) | A keyword option for `MatPntSeq` to return column views | C | AI | rejected | harmful |
| [202](#202-split-matpntseq-into-a-static-type-and-a-vector-type-matvecpntseq) | Split `MatPntSeq` into a static type and a vector type (`MatVecPntSeq`) | C | user | used | good |
| [203](#203-one-gmatpntseq-struct-with-two-aliases) | One `GMatPntSeq` struct with two aliases | C | AI | rejected | minor |
| [204](#204-build-matvecpntseq-together-with-the-frechetdist-refactor) | Build `MatVecPntSeq` together with the FrechetDist refactor | C | AI | rejected | minor |
| [205](#205-bcg-beforeafter-benchmark-of-speed-and-compile-time) | BCG before/after benchmark of speed and compile time | C | user | used | good |
| [206](#206-normalized-llvm-ir-diff-to-prove-identical-code) | Normalized LLVM IR diff to prove identical code | C | AI | used | good |
| [207](#207-datastructures-019-required-in-bcg) | DataStructures 0.19 required in BCG | C | AI | used | good |
| [208](#208-resolve-an-aqua-ambiguity-with-an-explicit-anydim-method) | Resolve an Aqua ambiguity with an explicit `AnyDim` method | C | AI | used | minor |
| [209](#209-the-mechanical-refactor-as-a-reviewable-script) | The mechanical refactor as a reviewable script | C | AI | used | minor |
| [210](#210-stage-1-widen-signatures-and-structs-static-points-only) | Stage 1: widen signatures and structs, static points only | C | AI reviewer | used | good |
| [211](#211-the-point-type-as-a-third-type-parameter-of-morphing-and-eventpoint) | The point type as a third type parameter of `Morphing` and `EventPoint` | C | AI | used | minor |
| [212](#212-step-a-replace-segment-uses-and-point-deepcopy-on-the-static-path-first) | Step A: replace `Segment` uses and point `deepcopy` on the static path first | C | AI | used | minor |
| [213](#213-stage-2-vector-point-kernels-and-conversion-to-one-point-type-at-the-api-entry) | Stage 2: Vector-point kernels, and conversion to one point type at the API entry | C | AI reviewer | used | good |
| [214](#214-fused-simd-loop-kernels-for-vector-points-fp_geometry_vecjl) | Fused `@simd` loop kernels for Vector points (`fp_geometry_vec.jl`) | C | AI | used | good |
| [215](#215-dimmp-instead-of-a-numeric-n) | `dim(m.P)` instead of a numeric N | C | AI | used | minor |
| [216](#216-inline-the-vec_nn_param-helper) | Inline the `vec_nn_param` helper | C | AI | used | minor |
| [217](#217-differential-test-of-every-export-on-vector-curves) | Differential test of every export on Vector curves | C | AI reviewer | used | good |
| [218](#218-hunt-the-allocations-of-the-vector-path-at-high-d) | Hunt the allocations of the Vector path at high D | C | AI | used | minor |
| [219](#219-cache-nearest-points-per-event-in-sweepdist_compute) | Cache nearest points per event in `SweepDist_compute` | C | AI | rejected | minor |
| [220](#220-test-on-the-julia-110-compat-floor-in-a-scratch-environment) | Test on the Julia 1.10 compat floor in a scratch environment | C | AI | used | minor |
| [221](#221-allocation-tests-inside-specialized-functions) | Allocation tests inside specialized functions | C | AI | used | minor |
| [222](#222-ph_init-stays-static-only) | `ph_init` stays static-only | C | AI | used | minor |
| [223](#223-move-frechetdist-to-the-datastructures-019-api) | Move FrechetDist to the DataStructures 0.19 API | C | AI | used | good |
| [224](#224-complexity-review-of-the-last-24-hours-of-code) | Complexity review of the last 24 hours of code | C | user | used | good |
| [225](#225-memoize-segmentsegment-distances-in-sweepdist_lb_compute) | Memoize segment–segment distances in `SweepDist_lb_compute` | C | AI reviewer | used | minor |
| [226](#226-reuse-the-heap-key-in-frechet_d_r_compute) | Reuse the heap key in `frechet_d_r_compute` | C | AI reviewer | used | minor |
| [227](#227-remove-needless-point-copies-in-sweepdist_compute-and-morphing_monotonize) | Remove needless point copies in `SweepDist_compute` and `Morphing_monotonize` | C | AI reviewer | used | minor |
| [228](#228-a-lazy-binary-heap-instead-of-priorityqueue-in-sweepdist_compute) | A lazy binary heap instead of `PriorityQueue` in `SweepDist_compute` | C | AI reviewer | rejected | minor |
| [229](#229-frechet_width-build-the-nearest-point-only-when-kept-vector-only-method) | `frechet_width`: build the nearest point only when kept (Vector-only method) | C | AI reviewer | used | minor |
| [230](#230-share-the-width-code-between-static-and-vector-points) | Share the width code between static and Vector points | C | AI | used then reverted | harmful |
| [231](#231-frechet_simplify_to_cardin-reads-only-leash) | `frechet_simplify_to_cardin` reads only `.leash` | C | AI reviewer | rejected | minor |
| [232](#232-replace-the-svd-based-rank-in-the-near-parallel-branch-of-fp_dist_segment_segment) | Replace the SVD-based rank in the near-parallel branch of `fp_dist_segment_segment` | C | AI reviewer | rejected | useless |
| [233](#233-reuse-dot-products-in-the-segment-kernel) | Reuse dot products in the segment kernel | C | AI reviewer | rejected | useless |
| [234](#234-a-virtual-point-interface-points-without-coordinates) | A virtual-point interface: points without coordinates | D | user | used | good |
| [235](#235-hilbert-spaces-not-general-metric-spaces) | Hilbert spaces, not general metric spaces | D | AI | used | good |
| [236](#236-minimal-interface-squared-vertex-distances-polarization-anchored-at-a-nearby-vertex) | Minimal interface: squared vertex distances, polarization anchored at a nearby vertex | D | AI | used | good |
| [237](#237-kernel-feature-spaces-as-the-target-gaussian-l2-functions-mmd) | Kernel feature spaces as the target (Gaussian, L² functions, MMD) | D | AI | used | minor |
| [238](#238-discrete-variants-over-any-metric-oracle) | Discrete variants over any metric oracle | D | AI | pending | minor |
| [239](#239-inventory-of-coordinate-dependent-code) | Inventory of coordinate-dependent code | D | AI | used | minor |
| [240](#240-background-survey-of-frechetdists-coordinate-assumptions) | Background survey of FrechetDist's coordinate assumptions | D | AI | pending | unknown |
| [241](#241-segmentsegment-distance-from-a-22-gram-system) | Segment–segment distance from a 2×2 Gram system | D | AI | pending | unknown |
| [242](#242-tabulate-vertex-distances-so-primitives-cost-o1) | Tabulate vertex distances so primitives cost O(1) | D | AI | used | good |
| [243](#243-created-points-as-a-b-t-on-a-segment-of-two-input-vertices) | Created points as (a, b, t) on a segment of two input vertices | D | AI | used | good |
| [244](#244-staged-plan-the-exact-algorithm-from-a-distance-oracle-first) | Staged plan: the exact algorithm from a distance oracle first | D | AI | used then reverted | minor |
| [245](#245-exact-tables-from-distances-only-law-of-cosines-and-kahans-triangle-area) | Exact tables from distances only (law of cosines and Kahan's triangle area) | D | AI | pending | good |
| [246](#246-vertexsegment-geometry-from-three-distances) | Vertex–segment geometry from three distances | D | AI | used | good |
| [247](#247-distances-between-created-points-by-the-zero-sum-identity) | Distances between created points by the zero-sum identity | D | AI | used | good |
| [248](#248-all-nm2-distances-are-needed-for-shortcuts) | All (n+m)² distances are needed, for shortcuts | D | AI | used | minor |
| [249](#249-precision-of-distances-computed-from-distances) | Precision of distances computed from distances | D | AI | used then reverted | minor |
| [250](#250-hilbert-logic-in-the-kernel-layer-algorithms-never-know-what-a-point-is) | Hilbert logic in the kernel layer; algorithms never know what a point is | D | user | used | good |
| [251](#251-the-point-type-selects-the-kernel-dispatch-not-a-cgal-style-kernel-argument) | The point type selects the kernel (dispatch), not a CGAL-style kernel argument | D | AI | used | good |
| [252](#252-aggressive-pairwise-distance-caching-in-the-hilbert-kernel) | Aggressive pairwise distance caching in the Hilbert kernel | D | user | used | good |
| [253](#253-cache-only-vertexvertex-distances-not-created-points) | Cache only vertex–vertex distances, not created points | D | AI | used | good |
| [254](#254-dense-nan-matrix-between-curves-sparse-cache-within-curves) | Dense NaN matrix between curves, sparse cache within curves | D | AI | rejected | minor |
| [255](#255-a-memory-budget-for-the-cache) | A memory budget for the cache | D | AI | used | minor |
| [256](#256-thread-safety-of-a-shared-cache) | Thread safety of a shared cache | D | AI reviewer | used | good |
| [257](#257-unify-the-algorithms-own-caches-into-the-kernel-cache) | Unify the algorithms' own caches into the kernel cache | D | AI | pending | unknown |
| [258](#258-drop-the-fill_dist-bulk-fill) | Drop the `fill_dist!` bulk fill | D | AI reviewer | used | good |
| [259](#259-put-the-cache-in-the-existing-context-objects) | Put the cache in the existing context objects | D | user | rejected | useless |
| [260](#260-a-dataset-level-hilbertspace-with-global-vertex-numbering) | A dataset-level `HilbertSpace` with global vertex numbering | D | AI | used | good |
| [261](#261-lazily-allocated-256256-cache-blocks-with-a-nan-sentinel) | Lazily allocated 256×256 cache blocks with a NaN sentinel | D | AI | used | good |
| [262](#262-count-only-misses) | Count only misses | D | AI reviewer | used | minor |
| [263](#263-first-step-loosen-the-bounds-add-an-empty-vpoint-and-prove-there-is-no-performance-hit) | First step: loosen the bounds, add an empty `VPoint`, and prove there is no performance hit | D | AI | used | good |
| [264](#264-put-hilbertspace-and-vpoint-into-basiccompgeometry) | Put `HilbertSpace` and `VPoint` into BasicCompGeometry | D | user | used | good |
| [265](#265-avoid-the-word-kernel-in-bcg-names) | Avoid the word "kernel" in BCG names | D | AI | used | minor |
| [266](#266-coordinate-only-bcg-functions-keep-their-bounds-a-limited-audit) | Coordinate-only BCG functions keep their bounds; a limited audit | D | AI | used | minor |
| [267](#267-a-local-euclidean-frame-for-virtual-point-geometry) | A local Euclidean frame for virtual-point geometry | D | AI | used | good |
| [268](#268-inner-products-of-differences-as-the-alternative-to-the-frame) | Inner products of differences as the alternative to the frame | D | AI reviewer | used | unknown |
| [269](#269-segments-between-any-two-input-points) | Segments between any two input points | D | user | used | good |
| [270](#270-derived-vertices-via-stewarts-theorem) | Derived vertices via Stewart's theorem | D | AI | rejected | unknown |
| [271](#271-up-to-4-vertices-per-virtual-point) | Up to 4 vertices per virtual point | D | AI | rejected | useless |
| [272](#272-throw-argumenterror-when-combining-points-from-different-segments) | Throw `ArgumentError` when combining points from different segments | D | user | used | good |
| [273](#273-a-vpoint-holds-a-reference-to-its-space) | A `VPoint` holds a reference to its space | D | user | used | good |
| [274](#274-no-separate-dimension-marker-for-virtual-curves) | No separate dimension marker for virtual curves | D | user | used | good |
| [275](#275-virtual-point-geometry-in-bcg-frechetdist-writes-its-own-fp_-methods) | Virtual-point geometry in BCG; FrechetDist writes its own `fp_*` methods | D | user | used | good |
| [276](#276-avoid-creating-the-point-in-width-style-walks) | Avoid creating the point in width-style walks | D | AI | pending | unknown |
| [277](#277-provenance-tagging-to-find-where-points-of-different-segments-are-combined) | Provenance tagging to find where points of different segments are combined | D | AI reviewer | used | good |
| [278](#278-is_vertex_curve-and-a-re-basing-constructor-hilbertspaceptsvectorvpoint) | `is_vertex_curve` and a re-basing constructor `HilbertSpace(pts::Vector{VPoint})` | D | AI reviewer | used | good |
| [279](#279-hilbertspace-as-a-mutable-struct-with-const-fields-deepcopy-returns-itself) | `HilbertSpace` as a mutable struct with const fields; `deepcopy` returns itself | D | AI reviewer | used | good |
| [280](#280-the-oracle-must-be-pure-and-thread-safe-validate-its-output) | The oracle must be pure and thread safe; validate its output | D | AI reviewer | used | minor |
| [281](#281-missing-operations-lazy-difference-vdiff-vscale-isfinite-on-vpoint) | Missing operations: lazy difference `VDiff`, `vscale`, `isfinite` on `VPoint` | D | AI reviewer | used | good |
| [282](#282-a-zero-threshold-for-vpoint-kernels-relative-to-εd2) | A zero threshold for VPoint kernels relative to ε·D² | D | AI reviewer | pending | unknown |
| [283](#283-a-union-bound-with-absvirtualpoint-instead-of-dropping-the-bound) | A union bound with `AbsVirtualPoint` instead of dropping the bound | D | AI reviewer | used | good |
| [284](#284-vpoint--abstractvectorfloat64-with-a-throwing-size) | `VPoint <: AbstractVector{Float64}` with a throwing `size` | D | AI reviewer | rejected | harmful |
| [285](#285-a-canonical-vpoint-a--b-with--and-hash) | A canonical `VPoint` (a < b), with `==` and `hash` | D | AI reviewer | used | minor |
| [286](#286-staged-slices-exact-first-then-morphings) | Staged slices: exact first, then morphings | D | AI reviewer | used | minor |
| [287](#287-specialize-varargs-and-avoid-an-mvector-merge-for-allocation-free-primitives) | Specialize varargs and avoid an `MVector` merge for allocation-free primitives | D | AI | used | minor |
| [288](#288-is_generator-predicate-in-bcg) | `is_generator` predicate in BCG | D | user | used | minor |
| [289](#289-hilbert-space-with-a-coordinate-oracle-to-speed-up-high-dimensional-euclidean-curves) | Hilbert space with a coordinate oracle, to speed up high-dimensional Euclidean curves | D | AI | used | good |
| [290](#290-corner-cutting-morphing-steps-insert-each-skipped-vertex-as-an-event) | Corner-cutting morphing steps: insert each skipped vertex as an event | D | AI | rejected | useless |
| [291](#291-leash-check-of-the-skipped-vertices) | Leash check of the skipped vertices | D | AI | used | minor |
| [292](#292-snap-morphing-events-to-vertices) | Snap morphing events to vertices | D | AI | used | good |
| [293](#293-regression-test-for-corner-cutting-verified-to-fail-without-the-fix) | Regression test for corner-cutting, verified to fail without the fix | D | AI | used | good |
| [294](#294-sausage-trees-on-hilbert-space-points) | Sausage trees on Hilbert-space points | D | user | used | good |
| [295](#295-port-plan-for-virtual-curves) | Port plan for virtual curves | D | AI | used | good |
| [296](#296-count-oracle-calls-as-the-cost) | Count oracle calls as the cost | D | AI | used | good |
| [297](#297-force-sausage-trees-on-virtual-curves-by-dispatch-hilbert_dim) | Force sausage trees on virtual curves by dispatch (`HILBERT_DIM`) | D | AI | used | good |
| [298](#298-free-intervals-from-squared-distances-law-of-cosines-and-kahan) | Free intervals from squared distances (law of cosines and Kahan) | D | AI | used | good |
| [299](#299-sausage-radii-from-distances-with-a-margin) | Sausage radii from distances, with a margin | D | AI | used | good |
| [300](#300-a-ball-instead-of-a-bounding-box-for-virtual-curves) | A ball instead of a bounding box for virtual curves | D | AI | used | good |
| [301](#301-width-from-a-segment-fréchet-spine-scan) | Width from a segment-Fréchet spine scan | D | AI | used | unknown |
| [302](#302-validate-the-tree-kind-up-front) | Validate the tree kind up front | D | AI | used | minor |
| [303](#303-same-space-check-for-virtual-curves) | Same-space check for virtual curves | D | AI | used | minor |
| [304](#304-exact-distance-on-virtual-curves-through-the-tables-path) | Exact distance on virtual curves through the tables path | D | AI | used then reverted | harmful |
| [305](#305-treat-tiny-segments-as-degenerate-by-a-relative-threshold) | Treat tiny segments as degenerate by a relative threshold | D | AI | rejected | unknown |
| [306](#306-triangle-inequality-lower-bound-guard-in-free_interval) | Triangle-inequality lower-bound guard in `free_interval` | D | AI | used | good |
| [307](#307-compute-the-three-square-roots-once) | Compute the three square roots once | D | AI reviewer | used | minor |
| [308](#308-exact-distance-on-virtual-curves-by-bisecting-the-decider-to-adjacent-floats) | Exact distance on virtual curves by bisecting the decider to adjacent floats | D | AI | used | good |
| [309](#309-hilbert-tests-against-coordinates-and-explicit-feature-maps) | Hilbert tests against coordinates and explicit feature maps | D | AI | used | good |
| [310](#310-degenerate-curves-testset) | Degenerate-curves testset | D | AI | used | good |
| [311](#311-a-reproducible-accuracy-script-in-the-repository) | A reproducible accuracy script in the repository | D | AI reviewer | used | good |
| [312](#312-hilbert-timing-script) | Hilbert timing script | D | AI | used | good |
| [313](#313-a-stronger-coordinate-baseline-with-a-precomputed-distance-matrix) | A stronger coordinate baseline with a precomputed distance matrix | D | AI | pending | unknown |
| [314](#314-regression-check-of-the-coordinate-paths) | Regression check of the coordinate paths | D | user | used | good |
| [315](#315-validate-the-hilbert-code-against-the-librarys-own-coordinate-path) | Validate the Hilbert code against the library's own coordinate path | D | AI | used | minor |
| [316](#316-literature-search-for-the-fréchet-distance-in-kernel--hilbert-spaces) | Literature search for the Fréchet distance in kernel / Hilbert spaces | D | user | used | minor |
| [317](#317-kth-frames-under-a-kernel-nearest-neighbour-action-classification) | KTH frames under a kernel, nearest-neighbour action classification | D | AI | used | minor |
| [318](#318-protein-transition-paths-adk-psa-as-a-showcase) | Protein transition paths (AdK, PSA) as a showcase | D | AI | rejected | unknown |
| [319](#319-vineyards-curves-of-persistence-diagrams-under-a-diagram-kernel) | Vineyards: curves of persistence diagrams under a diagram kernel | D | AI | rejected | unknown |
| [320](#320-time-courses-of-distributions-single-cell-data-under-mmd) | Time courses of distributions (single-cell data) under MMD | D | AI | rejected | unknown |
| [321](#321-caveats-for-writing-up-kernel-fréchet-results) | Caveats for writing up kernel Fréchet results | D | AI | pending | minor |
| [322](#322-find-real-world-data-before-implementing) | Find real-world data before implementing | D | user | used | good |
| [323](#323-other-high-dimensional-data-for-the-hilbert-work) | Other high-dimensional data for the Hilbert work | D | AI | rejected | unknown |
| [324](#324-kernel-or-learned-features-instead-of-raw-pixels) | Kernel or learned features instead of raw pixels | D | AI | used | minor |
| [325](#325-kth-action-classification-with-the-standard-person-split) | KTH action classification with the standard person split | D | AI | used | good |
| [326](#326-1-nn-classification-against-dtw-and-frame-average-baselines) | 1-NN classification against DTW and frame-average baselines | D | AI | used | good |
| [327](#327-nearest-neighbour-search-pruned-by-the-decider) | Nearest-neighbour search pruned by the decider | D | AI | used | good |
| [328](#328-downsample-frames-to-4030) | Downsample frames to 40×30 | D | AI | used | good |
| [329](#329-a-new-preparation-script-that-keeps-the-old-pipeline-intact) | A new preparation script that keeps the old pipeline intact | D | AI | used | good |
| [330](#330-frame-features-raw-centred-difference) | Frame features: raw, centred, difference | D | AI | used | good |
| [331](#331-gaussian-kernel-with-its-width-from-the-median-frame-distance) | Gaussian kernel with its width from the median frame distance | D | AI | used | minor |
| [332](#332-one-hilbertspace-over-all-frames-emptied-per-query) | One `HilbertSpace` over all frames, emptied per query | D | AI | used | good |
| [333](#333-discrete-fréchet-nearest-neighbours-do-not-change-under-the-gaussian-kernel) | Discrete-Fréchet nearest neighbours do not change under the Gaussian kernel | D | AI | used | minor |
| [334](#334-low-frame-rate-queries-qstep--3) | Low-frame-rate queries (`qstep = 3`) | D | AI | used | unknown |
| [335](#335-length-normalized-dtw) | Length-normalized DTW | D | AI reviewer | tried, not used | harmful |
| [336](#336-check-that-dtw_sum-reproduces-the-old-dtw) | Check that `dtw_sum` reproduces the old DTW | D | AI | used | good |
| [337](#337-tune-on-validation-run-the-test-set-once) | Tune on validation, run the test set once | D | AI | used | good |
| [338](#338-mcnemar-paired-tests) | McNemar paired tests | D | AI reviewer | used | good |
| [339](#339-mmd-under-the-kernel-as-the-order-free-baseline) | MMD under the kernel as the order-free baseline | D | AI | tried, not used | useless |
| [340](#340-mean-difference-frame-as-an-order-free-baseline) | Mean difference frame as an order-free baseline | D | AI | used | good |
| [341](#341-example_higher-real-high-dimensional-data) | `example_higher/`: real high-dimensional data | E | user | used | good |
| [342](#342-a-mocap-trial-as-a-curve-of-joint-angles) | A mocap trial as a curve of joint angles | E | AI | used | good |
| [343](#343-clean-the-mocap-data-before-taking-a-max-based-distance) | Clean the mocap data before taking a max-based distance | E | AI | used | good |
| [344](#344-a-robust-downloader) | A robust downloader | E | AI | used | minor |
| [345](#345-ordering-checks-between-measures-compare_twojl) | Ordering checks between measures (`compare_two.jl`) | E | AI | used | good |
| [346](#346-all-pairs-distance-matrix-with-nearest-neighbour-activity-accuracy) | All-pairs distance matrix with nearest-neighbour activity accuracy | E | AI | used | good |
| [347](#347-stride-subsampling-plus-approximation-for-all-pairs) | Stride subsampling plus approximation for all pairs | E | AI | used | good |
| [348](#348-more-downloadable-high-dimensional-datasets) | More downloadable high-dimensional datasets | E | AI | pending | unknown |
| [349](#349-fréchet-1-nn-accuracy-on-uea-datasets-against-dtw-baselines) | Fréchet 1-NN accuracy on UEA datasets against DTW baselines | E | AI | pending | unknown |
| [350](#350-look-for-a-published-experiment-to-compare-with) | Look for a published experiment to compare with | E | user | used | good |
| [351](#351-reuse-the-conradidriemel-cmu-data-joint-positions) | Reuse the Conradi–Driemel CMU data (joint positions) | E | AI | rejected | unknown |
| [352](#352-reproduce-the-neurips-2019-hydraulic-experiment-truncated) | Reproduce the NeurIPS 2019 hydraulic experiment, truncated | E | AI | used | good |
| [353](#353-run-fred-side-by-side-at-equal-tolerance-about-1e-9-relative-one-thread) | Run Fred side by side at equal tolerance (about 1e-9 relative, one thread) | E | AI | used | good |
| [354](#354-several-sizes-in-one-process-to-compile-once) | Several sizes in one process, to compile once | E | AI | used | minor |
| [355](#355-a-separate-timed-warm-up-to-keep-compile-time-out-of-the-timings) | A separate timed warm-up to keep compile time out of the timings | E | AI | used | good |
| [356](#356-extrapolate-the-full-hydraulic-time-from-truncated-runs) | Extrapolate the full hydraulic time from truncated runs | E | AI | used then reverted | harmful |
| [357](#357-state-the-limits-of-the-faster-than-fred-claim) | State the limits of the "faster than Fred" claim | E | AI | used | good |
| [358](#358-the-full-hydraulic-run-2205-vertices-d--6000-against-fred) | The full hydraulic run (2205 vertices, D = 6000) against Fred | E | user | used | good |
| [359](#359-search-the-web-for-more-real-high-dimensional-data) | Search the web for more real high-dimensional data | E | user | used | good |
| [360](#360-pems-sf-days-as-curves-in-ℝ963) | PEMS-SF days as curves in ℝ⁹⁶³ | E | AI | used | good |
| [361](#361-kth-videos-frames-as-vertices-in-ℝ19200) | KTH videos: frames as vertices in ℝ¹⁹²⁰⁰ | E | AI | used | good |
| [362](#362-generic-per-set-comparison-scripts) | Generic per-set comparison scripts | E | AI | used | good |
| [363](#363-fold-the-download-into-each-prepare_rb) | Fold the download into each `prepare_*.rb` | E | AI | used | minor |
| [364](#364-an-independent-altgodau-checker-to-arbitrate-disagreements) | An independent Alt–Godau checker to arbitrate disagreements | E | AI | used | good |
| [365](#365-check-the-checkers-starting-bound-before-bisecting) | Check the checker's starting bound before bisecting | E | AI | pending | unknown |
| [366](#366-report-the-disagreeing-pairs-instead-of-printing-failed) | Report the disagreeing pairs instead of printing FAILED | E | AI | used | minor |
| [367](#367-record-the-machine-and-versions-with-the-timings) | Record the machine and versions with the timings | E | AI | used | minor |
| [368](#368-rerun-only-our-side-and-add-an-exact-column) | Rerun only our side, and add an exact column | E | AI | used | good |
| [369](#369-compare-at-the-practical-tolerance-1e-5) | Compare at the practical tolerance 1e-5 | E | user | used | good |
| [370](#370-tolerance-suffix-in-result-file-names-freds-tolerance-from-the-environment) | Tolerance suffix in result file names; Fred's tolerance from the environment | E | AI | used | minor |
| [371](#371-redo-the-bkn-c-comparison-correctly-and-report-true-results) | Redo the BKN C++ comparison correctly and report true results | E | user | used | good |
| [372](#372-where-the-benchmark-files-go) | Where the benchmark files go | E | user | used | minor |
| [373](#373-identical-curve-readers-for-frechetdist-and-c) | Identical curve readers for FrechetDist and C++ | E | AI | used | good |
| [374](#374-timing-protocol-one-thread-decision-calls-only-best-of-3) | Timing protocol: one thread, decision calls only, best of 3 | E | AI | used | good |
| [375](#375-a-warm-up-pass-before-timing) | A warm-up pass before timing | E | user | used | good |
| [376](#376-fairness-do-all-of-the-cs-load-time-precomputation-before-timing) | Fairness: do all of the C++'s load-time precomputation before timing | E | user | used | good |
| [377](#377-check-whether-the-c-caches-curves-across-query-files) | Check whether the C++ caches curves across query files | E | user | used | minor |
| [378](#378-measure-and-report-the-c-load-time) | Measure and report the C++ load time | E | AI | used | good |
| [379](#379-relabel-frechetdists-preparation-time) | Relabel FrechetDist's preparation time | E | AI | used | minor |
| [380](#380-cross-check-every-answer-against-the-c) | Cross-check every answer against the C++ | E | AI | used | good |
| [381](#381-times-broken-down-by-query-offset) | Times broken down by query offset | E | AI | used | good |
| [382](#382-correctness-rule-for-comparing-approximate-with-exact-answers) | Correctness rule for comparing approximate with exact answers | E | AI | used | minor |
| [383](#383-build-the-c-with-the-authors-flags-not--marchnative) | Build the C++ with the authors' flags, not `-march=native` | E | AI | used | good |
| [384](#384-rename-the-drivers-struct-to-avoid-an-odr-clash-under-lto) | Rename the driver's struct to avoid an ODR clash under LTO | E | AI | used | minor |
| [385](#385-run-tags-so-variant-runs-do-not-overwrite-results) | Run tags so variant runs do not overwrite results | E | AI | used | minor |
| [386](#386-use-the-original-geolife-converter-verify-the-conversions-byte-for-byte) | Use the original geolife converter; verify the conversions byte for byte | E | AI | used | good |
| [387](#387-the-benchmark-write-up-examplescpp_comparereadmemd) | The benchmark write-up (`examples/cpp_compare/README.md`) | E | AI | used | good |
| [388](#388-plain-and-prepared-benchmark-modes-prepare-only-what-the-mode-uses) | Plain and prepared benchmark modes; prepare only what the mode uses | E | AI | used | minor |
| [389](#389-preprocessing-is-allowed-gis-cup-rules-and-bkn-21) | Preprocessing is allowed: GIS Cup rules and BKN §2.1 | E | user | used | good |
| [390](#390-explain-k-and-l-of-the-query-files-2l-not-10l) | Explain k and l of the query files (2^l, not 10^l) | E | AI | used | minor |
| [391](#391-benchmark-on-the-worst-geolife-files) | Benchmark on the worst geolife files | E | AI | used | good |
| [392](#392-a-random-sample-of-query-files-instead-of-full-runs) | A random sample of query files instead of full runs | E | user | used | good |
| [393](#393-compare-decider-answers-by-parsed-fields-not-raw-lines) | Compare decider answers by parsed fields, not raw lines | E | AI | used | good |
| [394](#394-caveats-when-claiming-to-beat-the-c) | Caveats when claiming to beat the C++ | E | AI | used | minor |
| [395](#395-rerun-the-c-decider-comparison-after-the-hilbert-changes) | Rerun the C++ decider comparison after the Hilbert changes | E | user | used | good |
| [396](#396-cgals-dd-fréchet-code-as-a-competitor) | CGAL's dD Fréchet code as a competitor | E | AI | pending | unknown |
| [397](#397-replicate-the-frog-papers-benchmark-with-their-code-and-data) | Replicate the frog paper's benchmark with their code and data | E | user | used | good |
| [398](#398-detect-the-pigeons-comma-separated-misreading) | Detect the Pigeons comma-separated misreading | E | AI | used | good |
| [399](#399-a-per-set-integer-scale-for-the-frog-code) | A per-set integer scale for the frog code | E | AI | used | good |
| [400](#400-give-bkn-and-cgal-the-curves-in-their-original-units) | Give BKN and CGAL the curves in their original units | E | AI | used | minor |
| [401](#401-in-process-drivers-untimed-reading-warm-up-minimum-of-3) | In-process drivers: untimed reading, warm-up, minimum of 3 | E | AI | used | good |
| [402](#402-a-stub-opencv-visualizer-to-build-the-frog-code) | A stub OpenCV visualizer to build the frog code | E | AI | used | minor |
| [403](#403-agreement-checking-across-the-programs) | Agreement checking across the programs | E | AI | used | good |
| [404](#404-check-values-against-frogs-exact-answers-only-on-exactly-scaled-sets-chkvalrb) | Check values against frog's exact answers, only on exactly scaled sets (`chkval.rb`) | E | AI | used | good |
| [405](#405-frogs-timing-protocol-for-our-exact-function) | frog's timing protocol for our exact function | E | AI | used | minor |
| [406](#406-like-for-like-tolerance-runs-at-1e-10-absolute-and-1e-14-relative) | Like-for-like tolerance runs at 1e-10 absolute and 1e-14 relative | E | AI | used | good |
| [407](#407-rebuild-bkn-to-stop-at-relative-1e-14-with-the-same-flags) | Rebuild BKN to stop at relative 1e-14, with the same flags | E | AI | used | good |
| [408](#408-per-pair-win-counts-as-a-metric) | Per-pair win counts as a metric | E | AI | used | minor |
| [409](#409-total-running-time-per-set) | Total running time per set | E | user | used | good |
| [410](#410-timeouts-counted-as-60-s-give-lower-bounds) | Timeouts counted as 60 s give lower bounds | E | AI | used | minor |
| [411](#411-compare-result-files-by-key-not-by-line) | Compare result files by key, not by line | E | AI | used | minor |
| [412](#412-example-environments-with-quickenv-and-a-local-sources-path) | Example environments with QuickEnv and a local `[sources]` path | F | AI | used | minor |
| [413](#413-develop-frechetdist-against-a-local-bcg-branch) | Develop FrechetDist against a local BCG branch | F | AI | used | good |
| [414](#414-keep-the-local-sources-line-out-of-every-commit-and-release) | Keep the local `[sources]` line out of every commit and release | F | AI | used | good |
| [415](#415-a-scratch-environment-to-test-frechetdist-against-the-bcg-branch) | A scratch environment to test FrechetDist against the BCG branch | F | AI | used | good |
| [416](#416-bcg-070-as-a-minor-release-registered-before-frechetdist) | BCG 0.7.0 as a minor release, registered before FrechetDist | F | user | used | good |
| [417](#417-check-the-registry-directly-instead-of-polling) | Check the registry directly instead of polling | F | user | used | minor |
| [418](#418-frechetdist-310-as-a-minor-release) | FrechetDist 3.1.0 as a minor release | F | AI | used | minor |
| [419](#419-release-320-now-without-placeholders-push-the-docs-later) | Release 3.2.0 now without placeholders; push the docs later | F | user | used | minor |
| [420](#420-do-the-frechetdist-work-before-releasing-bcg) | Do the FrechetDist work before releasing BCG | F | user | used | good |
| [421](#421-a-minor-bcg-release-now-without-publishing) | A minor BCG release now, without publishing | F | user | used | unknown |
| [422](#422-register-bcg-071-and-switch-frechetdist-to-it) | Register BCG 0.7.1 and switch FrechetDist to it | F | user | used | good |
| [423](#423-gate-against-the-registered-dependency-before-a-release) | Gate against the registered dependency before a release | F | AI | used | good |
| [424](#424-frechetdist-330-as-a-minor-release) | FrechetDist 3.3.0 as a minor release | F | AI | used | good |
| [425](#425-split-the-work-into-flagged-commits-each-passing-the-gate) | Split the work into flagged commits, each passing the gate | F | AI | used | good |
| [426](#426-restructure-code-to-pass-the-audit-limits) | Restructure code to pass the audit limits | F | AI | used | minor |
| [427](#427-split-files-that-reach-the-800-line-limit) | Split files that reach the 800-line limit | F | AI | used | minor |
| [428](#428-downloads-for-the-frog-benchmark-in-rawfrog-with-a-readme) | Downloads for the frog benchmark in `raw/frog/`, with a README | F | AI | used | minor |
| [429](#429-results-recorded-in-the-untracked-rawfrog) | Results recorded in the untracked `raw/frog/` | F | AI | used | minor |
| [430](#430-archive-obsolete-files-into-a-gitignored-archive-with-mirrored-paths) | Archive obsolete files into a gitignored `archive/` with mirrored paths | F | user | used | good |
| [431](#431-smoke-run-old-examples-before-archiving) | Smoke-run old examples before archiving | F | user | used | good |
| [432](#432-move-untracked-leftovers-into-the-archive-rather-than-deleting-them) | Move untracked leftovers into the archive rather than deleting them | F | user | used | good |
| [433](#433-every-script-writes-only-under-output) | Every script writes only under `output/` | F | user | used | good |
| [434](#434-drop-the-julial-throwaway-environment-dependency) | Drop the `julial` throwaway-environment dependency | F | AI | used | minor |
| [435](#435-rewrite-and-prune-gitignore) | Rewrite and prune `.gitignore` | F | AI | used | minor |
| [436](#436-reorganize-examples) | Reorganize `examples/` | F | AI | used | good |
| [437](#437-limit-put_on_web-to-the-numbered-example-directories) | Limit `put_on_web` to the numbered example directories | F | AI | rejected | unknown |
| [438](#438-test-generate_examplesjl-on-one-example-via-pre-created-directories) | Test `generate_examples.jl` on one example via pre-created directories | F | AI | used | minor |
| [439](#439-fix-exit-codes-and-remove-debug-prints-in-examples) | Fix exit codes and remove debug prints in examples | F | AI | used | minor |
| [440](#440-one-ruby-query-runner-instead-of-19-shell-scripts) | One Ruby query runner instead of 19 shell scripts | F | AI | used | good |
| [441](#441-point-the-query-runner-at-bkns-own-converted-data) | Point the query runner at BKN's own converted data | F | AI | used | good |
| [442](#442-a-harness-that-runs-every-example-run_allrb-and-catches-stray-writes) | A harness that runs every example (`run_all.rb`) and catches stray writes | F | user | used | good |
| [443](#443-headless-graphics-xvfb-with-wayland-unset) | Headless graphics: Xvfb with Wayland unset | F | AI | used | good |
| [444](#444-one-script-to-replicate-every-benchmark) | One script to replicate every benchmark | F | user | used | good |
| [445](#445-map-every-published-table-to-the-command-that-produced-it) | Map every published table to the command that produced it | F | AI reviewer | used | good |
| [446](#446-commit-only-our-own-files-download-upstream-code-pinned) | Commit only our own files; download upstream code pinned | F | AI reviewer | used | good |
| [447](#447-commit-the-frog-tools-and-pair-lists-with-relative-paths) | Commit the frog tools and pair lists with relative paths | F | AI | used | good |
| [448](#448-stages-check--setup--run--tables-selectable-benchmarks---quick) | Stages check / setup / run / tables, selectable benchmarks, `--quick` | F | AI reviewer | used | good |
| [449](#449-setup-may-stop-and-ask-the-user-to-install-tools) | Setup may stop and ask the user to install tools | F | user | used | good |
| [450](#450-port-bkns-characters-converter-to-avoid-octave) | Port BKN's characters converter to avoid octave | F | AI | rejected | useless |
| [451](#451-fred-in-a-pinned-virtual-environment-inside-the-work-tree) | Fred in a pinned virtual environment inside the work tree | F | AI reviewer | used | minor |
| [452](#452-cgal-detected-optionally) | CGAL detected optionally | F | user | used | minor |
| [453](#453-a-seeded-committed-40-file-decider-sample) | A seeded, committed 40-file decider sample | F | AI | used | good |
| [454](#454-a-conversion-script-for-the-pigeons-data) | A conversion script for the Pigeons data | F | AI | used | good |
| [455](#455-a-checksum-manifest-with-directory-digests) | A checksum manifest with directory digests | F | AI | used | good |
| [456](#456-verify-in-a-fresh-copy-made-of-tracked-plus-untracked-not-ignored-files) | Verify in a fresh copy made of tracked plus untracked-not-ignored files | F | AI reviewer | used | good |
| [457](#457-fetch-bkn-from-the-mpi-gitlab-not-the-gitlabcom-mirror) | Fetch BKN from the MPI GitLab, not the gitlab.com mirror | F | AI | used | good |
| [458](#458-a-docs-coverage-check-in-the-gate) | A docs-coverage check in the gate | F | AI reviewer | used | good |
| [459](#459-resumable-steps-with-log--done-markers) | Resumable steps with `.log` / `.done` markers | F | AI | used | good |
| [460](#460-a-correctness-script-for-the-exact-function-exact_checksjl) | A correctness script for the exact function (`exact_checks.jl`) | F | AI | used | good |
| [461](#461-per-pair-statistics-in-the-frog-summarizer) | Per-pair statistics in the frog summarizer | F | AI | used | good |
| [462](#462-record-a-source-digest-and-a-source-snapshot-per-step) | Record a source digest and a source snapshot per step | F | AI | used | good |
| [463](#463-more-benchmark-steps-for-numbers-the-docs-cite) | More benchmark steps for numbers the docs cite | F | AI | used | good |
| [464](#464-separate-c-and-tagged-julia-steps-for-decider_pid) | Separate C++ and tagged Julia steps for `decider_pid` | F | AI | used | minor |
| [465](#465-a-failed-step-ends-only-its-own-benchmark) | A failed step ends only its own benchmark | F | AI | used | minor |
| [466](#466-move-stale-outputs-aside-before-replicating) | Move stale outputs aside before replicating | F | AI | used | minor |
| [467](#467-re-download-all-data-fresh-for-the-bkn-comparisons) | Re-download all data fresh for the BKN comparisons | F | user | used | good |
| [468](#468-a-two-day-full-size-replication-run) | A two-day full-size replication run | F | AI | rejected | harmful |
| [469](#469-cut-the-long-benchmarks-keep-the-correctness-checks-full) | Cut the long benchmarks, keep the correctness checks full | F | AI | used | good |
| [470](#470-a-short-kth-test) | A short KTH test | F | user | used | good |
| [471](#471-one-julia-process-for-all-kth-runs) | One Julia process for all KTH runs | F | user | used | good |
| [472](#472-an-odd-kth-stride-every-15th-not-16th) | An odd KTH stride (every 15th, not 16th) | F | AI | used | good |
| [473](#473-truncated-hydraulic-curves-for-the-exact-distance) | Truncated hydraulic curves for the exact distance | F | AI | used | minor |
| [474](#474-compare-with-fred-on-hydraulic-only-up-to-200-vertices) | Compare with Fred on hydraulic only up to 200 vertices | F | AI | used | good |
| [475](#475-record-measured-minutes-in-the-help-and-the-docs) | Record measured minutes in the help and the docs | F | AI | used | minor |
| [476](#476-archive-the-disabled-old-downloader) | Archive the disabled old downloader | F | user | used | good |
| [477](#477-storks-and-characters-in-setup-the-webpage-part) | Storks and characters in setup (the `webpage` part) | F | user | used | good |
| [478](#478-a-docs-page-comparing-with-fred-in-high-dimensions) | A docs page comparing with Fred in high dimensions | G | user | used | good |
| [479](#479-a-high-dimensional-headline-at-the-top-of-the-readme) | A high-dimensional headline at the top of the README | G | user | used | minor |
| [480](#480-a-github-pages-site-for-the-repository) | A GitHub Pages site for the repository | G | user | rejected | useless |
| [481](#481-remove-claims-beyond-the-measurements-before-publishing) | Remove claims beyond the measurements before publishing | G | AI | used | good |
| [482](#482-a-detailed-list-of-all-algorithms-readme-then-algorithmsmd) | A detailed list of all algorithms (README, then `algorithms.md`) | G | user | used | minor |
| [483](#483-fix-the-template-badges) | Fix the template badges | G | AI | used | minor |
| [484](#484-installation-and-quick-start-on-their-own-pages) | Installation and quick start on their own pages | G | user | used | good |
| [485](#485-a-task-to-function-guide) | A task-to-function guide | G | AI | used | minor |
| [486](#486-a-short-readme-with-a-general-introduction) | A short README with a general introduction | G | user | used | good |
| [487](#487-links-between-the-docs-site-and-github) | Links between the docs site and GitHub | G | user | used | minor |
| [488](#488-a-hilbert-space-guide-in-bcgs-docs) | A Hilbert-space guide in BCG's docs | G | AI | used | minor |
| [489](#489-document-frechet_c_compute_bisect-and-the-boundary-rules) | Document `frechet_c_compute_bisect` and the boundary rules | G | AI | used | minor |
| [490](#490-pages-for-the-new-decider-exact-distance-and-hilbert-machinery) | Pages for the new decider, exact distance and Hilbert machinery | G | user | used | good |
| [491](#491-build-the-docs-in-a-scratch-environment-to-check-cross-references) | Build the docs in a scratch environment to check cross-references | G | AI | used | minor |
| [492](#492-document-every-non-library-file) | Document every non-library file | G | user | used | good |
| [493](#493-a-table-or-figure-that-cannot-be-reproduced-is-invalid) | A table or figure that cannot be reproduced is invalid | G | user | used | good |
| [494](#494-sweep-the-prose-for-measured-numbers) | Sweep the prose for measured numbers | G | AI | used | good |
| [495](#495-recheck-each-claim-while-rewriting-the-docs) | Recheck each claim while rewriting the docs | G | AI | used | good |
| [496](#496-move-old-running-times-out-of-the-changelog-into-an-archive-page) | Move old running times out of the changelog into an archive page | G | user | used | good |
| [497](#497-archive-put_on_web-publish-the-gallery-on-github-pages) | Archive `put_on_web`; publish the gallery on GitHub Pages | G | user | used | good |
| [498](#498-publish-only-if-the-gallery-is-under-about-100-mb) | Publish only if the gallery is under about 100 MB | G | AI | used | good |
| [499](#499-shrink-media-drop-pdfs-shrink-gifs-re-encode-mp4) | Shrink media: drop PDFs, shrink GIFs, re-encode mp4 | G | AI | rejected | minor |
| [500](#500-an-html-player-instead-of-videos) | An HTML player instead of videos | G | user | used | good |
| [501](#501-compress-pngs-and-remove-duplicate-data) | Compress PNGs and remove duplicate data | G | AI | used | good |
| [502](#502-deploy-the-gallery-into-gallery-on-gh-pages) | Deploy the gallery into `gallery/` on gh-pages | G | AI | used | good |
| [503](#503-mathjax-3-over-https) | MathJax 3 over https | G | AI | used | minor |
| [504](#504-test-the-pages-in-headless-chrome-in-real-time) | Test the pages in headless Chrome in real time | G | AI | used | good |
| [505](#505-remove-stray-path-checks-in-the-example-functions) | Remove stray path checks in the example functions | G | AI | used | minor |
| [506](#506-fall-back-to-the-exact-algorithm-when-refinement-explodes) | Fall back to the exact algorithm when refinement explodes | G | AI | rejected | unknown |
| [507](#507-regenerating-example-35-is-an-explicit-discouraged-option) | Regenerating example 35 is an explicit, discouraged option | G | user | used | good |
| [508](#508-show-the-exact-distance-and-three-timings-on-every-example-page) | Show the exact distance and three timings on every example page | G | AI | used | minor |
| [509](#509-document-frechet_c_compute-as-the-older-algorithm) | Document `frechet_c_compute` as the older algorithm | G | user | used | good |
| [510](#510-this-document) | This document | G | user | used | unknown |
| [511](#511-time-on-an-idle-machine-one-job-at-a-time) | Time on an idle machine, one job at a time | H | AI | used | good |
| [512](#512-benchmark-julia-single-threaded-against-single-threaded-c) | Benchmark Julia single-threaded against single-threaded C++ | H | user | used | good |
| [513](#513-kill-background-runs-by-pid-not-pkill--f) | Kill background runs by PID, not `pkill -f` | H | AI | used | minor |
| [514](#514-at-most-10-minutes-per-benchmark-about-an-hour-in-all) | At most 10 minutes per benchmark, about an hour in all | H | user | used | good |
| [515](#515-plan-independent-review-revise-then-implement) | Plan, independent review, revise, then implement | H | user | used | good |
| [516](#516-profile-before-optimizing) | Profile before optimizing | H | AI | used | good |
| [517](#517-measure-feasibility-before-building) | Measure feasibility before building | H | AI | used | good |
| [518](#518-prototype-in-the-scratchpad-before-committing-a-session-to-it) | Prototype in the scratchpad before committing a session to it | H | AI | used | good |
| [519](#519-env-read-constants-keep-their-precompiled-value) | ENV-read constants keep their precompiled value | H | AI | used | good |
| [520](#520-ab-overrides-must-use-the-exact-method-signature) | A/B overrides must use the exact method signature | H | AI | used | minor |
| [521](#521-bit-for-bit-snapshot-comparison-after-every-numerical-change) | Bit-for-bit snapshot comparison after every numerical change | H | other | used | good |
| [522](#522-separate-results-unchanged-from-speed-unchanged) | Separate "results unchanged" from "speed unchanged" | H | AI | used | good |

## A. Decision procedure (`frechet_c_decide_exact`)

### A.1 The plain decider, and the search for a fast one

#### 1. Exact continuous decider in the library
<!-- src: 2.35 -->
- **What:** Add the Alt–Godau free-space reachability test as `frechet_c_decide(P, Q, r)::Bool`, later renamed `frechet_c_decide_exact`: one column of cells at a time, O(nm·d) time, O(m) memory, no tolerance.
- **Credit:** user — "Add the decider to the library as an exact continuous decider." **Similar to:** Alt–Godau.
- **Outcome:** used — `src/frechet_decide.jl`, released in 3.2.0. **Verdict:** good.
- **Why:** About 2 ms per decision on a PEMS pair (144×144, D=963); agrees with the test oracle; became the core of the exact algorithm and, after part 4, of the fast decider.
- **When:** 11-27 11:58–12:05.

#### 2. Robust free intervals from the closest point; exact vertex tests
<!-- src: 2.36 -->
- **What:** Compute each free interval from the closest point on the segment's line (t0, h²), which loses fewer digits when the interval is nearly empty; decide whether free space passes through a vertex by an exact distance test (`lo == 0` iff |a−c|² ≤ r²), not by a rounded root.
- **Credit:** AI. **Similar to:** standard numerically stable quadratic solving.
- **Outcome:** used. **Verdict:** good.
- **Why:** Vertex-to-vertex and vertex-to-segment tests become exact; only interval-against-interval comparisons can round wrongly, within about 1 ulp of the distance.
- **When:** 11-27 12:05.

#### 3. Skip doubly unreachable cells; stop early on an empty column
<!-- src: 2.37 -->
- **What:** In the plain sweep, skip cells unreachable from both the left and the bottom, and stop as soon as a column has nothing reachable.
- **Credit:** AI. **Similar to:** standard free-space pruning.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Speeds up "no" answers.
- **When:** 11-27 12:05.

#### 4. Test the decider against the existing free-space oracle
<!-- src: 2.38 -->
- **What:** Compare the new decider with `test/oracle.jl` around the true distance for D = 2, 3, 7 and both point types, and check consistency with `frechet_c_compute` at 1e-10 up to D = 40 (`test/test_decide.jl`).
- **Credit:** AI. **Similar to:** differential testing.
- **Outcome:** used. **Verdict:** good.
- **Why:** Caught a bug at once (the right edge used P[i] instead of P[i+1]): 12 wrong "yes" answers.
- **When:** 11-27 11:59–12:05.

#### 5. Exact-arithmetic fallback for ties in the decider
<!-- src: 2.39 -->
- **What:** A floating-point test with an exact-arithmetic fallback for interval comparisons when r is within about 1 ulp of the distance.
- **Credit:** AI — "say if you want it". **Similar to:** filtered exact predicates (Shewchuk style).
- **Outcome:** pending — not taken up; the affected test (true distance 1 answered "yes" 1 ulp below 1, in both the decider and the oracle) was relaxed to 1−1e-12. **Verdict:** unknown.
- **Why:** Matters only at exact ties.
- **When:** 11-27 12:05.

#### 6. Use the user's `frechet_decider_PID` as the benchmark's FrechetDist side
<!-- src: 4.15 -->
- **What:** Benchmark the user's testing decider from `run_queries_test.jl`: simplification hierarchies built once per curve (`ph_compute_hierarchy(ph, 40.0, min(15, n/4))`), error chosen from the gap between r and the current bounds, VE-Fréchet (`FEVER_compute_range`) on simplified curves, monotone refinement, and an exact `frechet_c_compute` fallback.
- **Credit:** user — "My testing code had exactly this kind of code ... run_queries_test.jl". **Similar to:** Har-Peled–Raichel-style simplification and refinement; BKN filters.
- **Outcome:** used then reverted — used for the first exact benchmark, then superseded by the optimized library decider. **Verdict:** minor.
- **Why:** 0 disagreements with C++, but 13–75× slower (sigspatial 100 s, characters 72 s, geolife 1415 s against 3.5 / 5.4 / 19.0 s).
- **When:** 11-27 22:36–22:37.

#### 7. Approximate decision with ε = 0.01 inside `frechet_decider_PID`
<!-- src: 4.6 -->
- **What:** Repeat the experiments as an approximate decision: answer "yes" once ub ≤ (1+ε)r and "no" once lb ≥ (1−ε)r ("pid:<eps>" mode, delta floor ε·r/4). Any answer is correct when d ∈ [(1−ε)r, (1+ε)r].
- **Credit:** user — "I would like the experiments repeated with eps=0.01 ... These are the more useful experiments in my opinion"; the AI defined the tolerance rule. **Similar to:** the approximate decision problem; the PID decider.
- **Outcome:** tried, not used — the user stopped the run. **Verdict:** useless.
- **Why:** Partial results were 2–4× faster than PID exact but still 7.8× / 6.1× / ~16× slower than the exact C++. The user: "This is too slow ... not by fiddling with the tollerance parameter. That is the wrong approach." All 49,117 (sigspatial) and 37,451 (characters) disagreements lay inside the allowed band.
- **When:** 11-27 21:08–22:37.

#### 8. Decide by calling `frechet_c_approx` directly
<!-- src: 4.13 -->
- **What:** Decide with `frechet_c_approx(P, Q, 1+ε)`: "yes" iff the returned leash is below r (correct outside the band); fd_bench modes `approx:<eps>` and `approx_adaptive:<eps>`.
- **Credit:** user — "Try calling thie approximation directly". **Similar to:** the user's older loops `frechet_decider_PID_slow` / `frechet_decider` (shrinking ratio).
- **Outcome:** tried, not used. **Verdict:** harmful.
- **Why:** The slowest option: characters 910 ms against PID 51 ms and C++ 9.6 ms; sigspatial ~2.8 s; geolife 453 s per 1000 queries (about 4000× C++ on easy files). It never sees r (no early exit), and on short curves it stops simplifying and runs `frechet_mono_via_refinement` at 1.00001 (`frechet_c.jl:136–139`), so the ratio barely matters.
- **When:** 11-27 22:03–22:20.

#### 9. A dedicated approximate decider `frechet_c_approx_decide(P, Q, r, ε)`
<!-- src: 4.14 -->
- **What:** A new library function that uses r from the start: exact cheap filters (endpoints, greedy upper bound), simplification at a radius tied to ε·r, a decision on the simplified curves with r shifted by the error, refinement only inside the error band.
- **Credit:** AI — the user approved ("It should have been tehre to begin with"). **Similar to:** the user's `frechet_decider_PID`; BKN filters.
- **Outcome:** rejected — the user pointed out that `run_queries_test.jl` already contains such a decider. **Verdict:** unknown.
- **Why:** `frechet_decider_PID` implements the same scheme; the approximate experiments stayed deferred.
- **When:** 11-27 22:15–22:36.

#### 10. Measure before optimizing: the plain library decider against PID
<!-- src: 4.16 -->
- **What:** Before optimizing the user's testing code, time the plain `frechet_c_decide_exact` (O(nm) sweep, no filters) on the same files, and count how often PID falls back to `frechet_c_compute`.
- **Credit:** AI — prompted by the user's "Do you think yo ucan optmized this testing code". **Similar to:** profiling-first methodology.
- **Outcome:** used. **Verdict:** good.
- **Why:** The plain sweep already beat PID on hard queries (characters 10⁻⁹: 37 ms vs 467 ms; geolife 10⁻⁹+: 4.9 s vs 41 s), sometimes even C++; it was weak only on easy queries and long curves. The work moved to the library decider.
- **When:** 11-27 22:39–22:40.

#### 11. Drop the simplification hierarchies
<!-- src: 4.17 -->
- **What:** The library decider needs no precomputed hierarchies, which removes the 26–252 s reported as "hierarchy" preprocessing.
- **Credit:** AI. **Similar to:** contrast with the PID decider.
- **Outcome:** used. **Verdict:** good.
- **Why:** Later measurement showed the hierarchies were cheap (21–96 µs per curve) and the reported time was mostly re-reading files; the new decider is faster without them anyway.
- **When:** 11-27 22:40, 23:36.

#### 12. Build the user's old hierarchy lazily
<!-- src: 4.33 -->
- **What:** Build the old simplification hierarchy on first use to help the easy queries.
- **Credit:** user — "How long does it take to compute the hierarchy that I had before, but do it i na lazy fashion... This should really help with the easy cases". **Similar to:** `frechet_decider_PID` hierarchies.
- **Outcome:** rejected — after measurement. **Verdict:** useless.
- **Why:** The hierarchy costs 21–96 µs per curve (0.30 / 0.06 / 0.93 s in total), and each curve is used only 1.05–1.4 times per query file, so laziness cannot pay; the old 59 / 26 / 252 s were mostly re-reading curve files. Across all files curves are reused 61–181 times, so a real application might gain.
- **When:** 11-27 23:33–23:36.

#### 13. Put the optimizations into the library's `frechet_c_decide_exact`
<!-- src: 4.18 -->
- **What:** Add filters and pruning to `frechet_c_decide_exact` itself, keep answers exact, verify with the tests and all 897,000 benchmark answers, and have the benchmark driver call the library; commit flagged `[optimization]`.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — commit 4f91184. **Verdict:** good.
- **Why:** A generic improvement usable outside the benchmark, as the user's later goal ("generic and useful for other things") required.
- **When:** 11-27 22:40–22:49.

#### 14. Goal: make the Julia decider faster than the C++ with generic changes
<!-- src: 4.42 -->
- **What:** Spend about an hour making the decider faster than BKN's C++ on these tests, with changes that are generic and useful elsewhere, not tuned to the inputs.
- **Credit:** user — a /goal. **Similar to:** —
- **Outcome:** used — achieved after about 2 h: 0.6 / 0.3 / 0.9× the C++ time. **Verdict:** good.
- **Why:** The stop hook kept work going while geolife was still at 1.05×.
- **When:** 11-28 00:12–02:18.

### A.2 Filters run before the free-space search

#### 15. Study and port BKN's filters
<!-- src: 4.48 7.5 -->
- **What:** Read the C++ pruning rules and filters that run before the full decision (bichromaticFarthestDistance, adaptiveGreedy, the negative filter, adaptiveSimultaneousGreedy, then lessThan with boundary rules) to see what FrechetDist lacks; the result is the filter stage: greedy walk, adaptive-step walk, and the "vertex with nothing within r" test.
- **Credit:** AI. **Similar to:** BKN — they have equivalents of all three filters.
- **Outcome:** used — the ball walk and the far-vertex test came from it. **Verdict:** good.
- **Why:** A characters profile (10% above d) showed 98% of the time in the final decision and simplification rounds giving up at once on short curves: the filters were missing. They later had to be audited for coordinate use for Hilbert curves.
- **When:** 11-28 00:16–02:26; restated 09:36, 10:24.

#### 16. Endpoint distance filter
<!-- src: 4.19 -->
- **What:** Answer "no" at once when the start points or the end points are farther than r apart, before anything else.
- **Credit:** AI. **Similar to:** BKN's first filter.
- **Outcome:** used. **Verdict:** good.
- **Why:** The worst case (sigspatial, 10% below d) went from 63× slower than C++ to 7.8×.
- **When:** 11-27 22:40, 23:23–23:33.

#### 17. Greedy monotone vertex walk
<!-- src: 4.20 -->
- **What:** `greedy_vertex_walk(p, q, r_sq)`: step to the closest of the next vertex pairs; if every step stays within r, answer "yes" in O(n+m).
- **Credit:** AI. **Similar to:** BKN's greedy filter (adaptiveGreedy).
- **Outcome:** used. **Verdict:** minor.
- **Why:** A cheap exact proof of "yes"; later complemented by the stronger ball walk.
- **When:** 11-27 22:40–23:10.

#### 18. The greedy walk should produce a simplification
<!-- src: 4.23 -->
- **What:** Use the greedy walk to build a simplification with known error w and decide on the small curves at r ± 2w as a starting point.
- **Credit:** user — "shouldn't the greedy walk simply generate a simplification? That can be a starting point for comparing the two curves. But maybe this should be done after". **Similar to:** `frechet_decider_PID`; the simplification rounds.
- **Outcome:** pending — agreed, postponed until the filters and pruned sweep were measured, never implemented. **Verdict:** unknown.
- **Why:** Still listed as open at the end of part 4.
- **When:** 11-27 22:44–23:33; 11-28 02:26.

#### 19. Upper-bound filter from curve widths
<!-- src: 4.24 -->
- **What:** If `frechet_dist_upper_bound` (widths from `frechet_width_approx` plus the endpoint distance), times (1+1e-12), is at most r, answer "yes"; first verify that `frechet_width_approx` is a certified upper bound.
- **Credit:** AI. **Similar to:** BKN's cheap upper-bound filters.
- **Outcome:** used — later precomputed in `DecideCurve`. **Verdict:** good.
- **Why:** Settles easy "yes" queries quickly; with the width precomputed, easy queries came within about 1.5× of C++.
- **When:** 11-27 22:46–23:10.

#### 20. Farthest bounding-box test, C++ style
<!-- src: 4.40 -->
- **What:** Accept in O(1) when the farthest distance between the two curves' bounding boxes (`box_far_sq`·(1+1e-9)) is at most r², after the endpoint check and before the width bound.
- **Credit:** AI. **Similar to:** BKN's bichromaticFarthestDistance filter.
- **Outcome:** used. **Verdict:** good.
- **Why:** O(1) "yes" for easy queries.
- **When:** 11-27 23:47–23:53.

#### 21. Adaptive greedy ball walk
<!-- src: 4.49 -->
- **What:** `greedy_ball_walk`: a monotone walk that jumps across whole pieces of both curves when each piece fits a ball (centre at the middle vertex, radius from prefix lengths) and the two balls are within r (r_in = r(1−1e-9) − 1e-11·(total length)); the step starts at max(n, m), grows ×1.5 on success, halves on failure, vertex steps at size 1, proportional targets.
- **Credit:** AI. **Similar to:** BKN's adaptiveSimultaneousGreedy.
- **Outcome:** used. **Verdict:** good.
- **Why:** Proves most "yes" answers in roughly logarithmic time (characters 10% above d: 11 → 2.5 ms). Against the cell sweep, 142 mismatches in 11,505 tests, all at f = 0 (rounding at the exact distance), accepted.
- **When:** 11-28 00:30–02:17.

#### 22. Far-vertex test ("vertex with nothing within r") with tree descent
<!-- src: 4.21 4.51 -->
- **What:** Prove "no" when some vertex of one curve has no point of the other curve within r. First proposed for a stretch of the other curve; implemented as `far_vertex(p, q, tq, r_sq)`: `near_curve` descends the other curve's BoxTree, skipping subtrees whose box is too far (nearest child first, leaves use `free_interval`); `near_guess` tries the proportional vertex ±1 first; candidates at offsets growing ×1.5 from both ends; both directions.
- **Credit:** AI. **Similar to:** BKN's negative filter (isPointTooFarFromCurve).
- **Outcome:** used. **Verdict:** good.
- **Why:** Geolife, 10% below d: 15 → 4 ms.
- **When:** 11-27 22:40; 11-28 00:54–02:17.

#### 23. Order of the filters: far-vertex test only after the walks fail
<!-- src: 4.52 -->
- **What:** Run the far-vertex test once per query, after the greedy vertex and ball walks fail; not before them and not inside the box search.
- **Credit:** AI. **Similar to:** BKN's filter ordering.
- **Outcome:** used — after trying other placements. **Verdict:** good.
- **Why:** Before the walks it was much slower on "yes" queries; inside the blocks it gave f = 0 mismatches (the same `free_interval` inlined in different contexts rounded differently). Moving it out removed them.
- **When:** 11-28 01:56–02:26.

#### 24. Tests that the new filters never contradict exact distances
<!-- src: 4.53 -->
- **What:** Testset "the greedy ball walk and the far-vertex test are never wrong", comparing filter verdicts with exact distances.
- **Credit:** AI. **Similar to:** property testing.
- **Outcome:** used — `test/test_decide.jl`. **Verdict:** good.
- **Why:** Guards the exactness of the shortcuts.
- **When:** 11-28 00:54–02:26.

#### 25. Simplification rounds inside the exact decider
<!-- src: 4.25 7.7 -->
- **What:** `decide_simplified`: simplify both curves with error at most w, test "no" at r+2w(1+1e-9) and "yes" at r−2w(1+1e-9), coarse to fine (w = r/8, then /8 per round), stop when the simplification is not small enough (halving rule, then quarter rule, finally at most n/8 vertices), then the full decision.
- **Credit:** AI. **Similar to:** `frechet_decider_PID`; Har-Peled–Raichel simplification; GIS Cup entries that precompute simplifications. BKN does not do it.
- **Outcome:** used — policy tuned several times. **Verdict:** minor.
- **Why:** Big help on easy long-curve queries (geolife −1+: 422 ms without vs 55.7 ms with), a cost on hard ones (geolife −9+: 399 vs 462 ms); after the rounds were made cheaper they cost only 1–5% on hard files. Listed in part 7 as one of the ideas FrechetDist has over BKN.
- **When:** 11-27 22:49–23:10; 11-28 00:18, 01:57; 09:36.

#### 26. Halving rule against quarter rule for stopping the rounds
<!-- src: 4.26 -->
- **What:** Stop the rounds when a simplification is not at most half (halving rule) or a quarter (quarter rule) of the original size; also compare no simplification at all.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — the quarter rule, later replaced by the ≤ n/8 limit. **Verdict:** minor.
- **Why:** Sample: quarter rule balanced easy and hard files (geolife 55.7 / 462 / 232 ms against 422 / 399 / 187 ms with no simplification).
- **When:** 11-27 23:10.

#### 27. Faster simplification for the rounds (`simplify_vertices`)
<!-- src: 4.46 -->
- **What:** Replace `Polygon_simplify_ext` in the rounds by `simplify_vertices(p, w_sq, limit)`: squared distances, builds only a vertex vector, returns `nothing` as soon as more than the limit would be kept; rounds limited to simplifications of at most n/8 vertices.
- **Credit:** AI. **Similar to:** standard greedy distance simplification.
- **Outcome:** used. **Verdict:** good.
- **Why:** About half the time on one file had been `Polygon_simplify_ext`; afterwards the rounds cost 1–5% on hard files.
- **When:** 11-28 00:18–01:57.

#### 28. Other schedules for the simplification rounds
<!-- src: 4.47 -->
- **What:** Try schedules other than w = r/8 with factor-8 steps, including a cap of ÷16.
- **Credit:** AI. **Similar to:** —
- **Outcome:** tried, not used — the ÷16 cap was reverted. **Verdict:** useless.
- **Why:** All within noise of each other.
- **When:** 11-28 00:20–02:26.
### A.3 Searching the free space: sweeps, blocks and the box search

#### 29. Banded (pruned) free-space sweep
<!-- src: 4.22 -->
- **What:** In `decide_column!` / `decide_free_space`, track the range of reachable cells column by column (`band::UnitRange`), skip cells outside it (stored as `FREE_EMPTY`), and stop once a column is unreachable.
- **Credit:** AI. **Similar to:** reachability-pruned Alt–Godau sweep.
- **Outcome:** used — the cell sweep remains for small curves and as the test reference. **Verdict:** minor.
- **Why:** Helps when the reachable region is narrow; profiling later showed that hard geolife queries still visit nearly every cell.
- **When:** 11-27 22:40–23:10.

#### 30. Profile the hard geolife queries
<!-- src: 4.27 -->
- **What:** Find where the Julia decider is slow on hard geolife files.
- **Credit:** user — "wehre if the julia code is so much sloer, then stop it, and lets try to speed it up". **Similar to:** standard profiling.
- **Outcome:** used. **Verdict:** good.
- **Why:** 90% of the time was in the full sweep at about 5 ns per cell, with nearly every cell visited; this led to the block sweep.
- **When:** 11-27 23:02–23:10.

#### 31. Fixed-size block sweep classified by bounding boxes
<!-- src: 4.28 -->
- **What:** `src/frechet_decide_blocks.jl`: sweep the free space in DECIDE_BLOCK × DECIDE_BLOCK blocks; per block, the bounding boxes of the two pieces give EMPTY (smallest box distance > r(1+1e-9)), FULL (largest distance ·(1+1e-9) ≤ r) or MIXED (cell by cell); full blocks pass their edges on via `full_block!`; strips of B columns with band tracking.
- **Credit:** AI. **Similar to:** BKN's skipping of whole blocks of free space.
- **Outcome:** used then reverted — replaced within the hour by the recursive box decomposition (backup `frechet_decide_blocks.strip.jl`). **Verdict:** good.
- **Why:** Brought the exact decider to 0.7–2.9× the C++ time (from 13–75× with PID); the 1e-9 margin keeps answers identical to the cell sweep.
- **When:** 11-27 23:05–23:16.

#### 32. Block size for the strip sweep
<!-- src: 4.29 -->
- **What:** Try DECIDE_BLOCK = 4, 8, 16, 32.
- **Credit:** AI. **Similar to:** parameter tuning.
- **Outcome:** used — 8. **Verdict:** minor.
- **Why:** 8 beat 16 slightly (491 vs 498, 280 vs 296, 78 vs 90 ms); 32 and 4 were worse.
- **When:** 11-27 23:06–23:10.

#### 33. Block sweep against cell sweep: equivalence tests
<!-- src: 4.30 -->
- **What:** Scratch test `blocks_equiv.jl` comparing the block sweep with the cell sweep (B = 2, 3, 4, 7, 16; offsets down to 1e-12), later a regression testset in `test/test_decide.jl` (f ∈ ±1e-12, ±1e-6, ±0.1; B ∈ 2, 3, 8; Vector points in ℝ⁷).
- **Credit:** AI. **Similar to:** differential testing.
- **Outcome:** used. **Verdict:** good.
- **Why:** 0 mismatches in 11,505 decisions for the block sweep; it later exposed the f = 0 rounding mismatches of the ball walk, the far-vertex test and `@inbounds`.
- **When:** 11-27 23:10–23:23.

#### 34. Recursive box decomposition over per-curve bounding-box trees
<!-- src: 4.43 7.1 7.6 6.43 -->
- **What:** Replace the strip sweep by recursively splitting the free-space diagram into boxes, each a pair of nodes of per-curve segment trees (`BoxTree`) that store the bounding box of their piece. Boxes whose pieces are certainly within r are settled from their entry edges in perimeter time; small leaves (later 8×8 cells) are swept cell by cell; only reachable intervals on box edges are stored (linear memory); recursion goes left before right and bottom before top.
- **Credit:** AI. **Similar to:** BKN's recursive box search (lessThan), whose boxes come from index ranges only; the quick dog's hierarchical rectangle decomposition, in spirit.
- **Outcome:** used — commit 4f91184; restated in part 7 as the base of the decider. **Verdict:** good.
- **Why:** Hard file 465 → 323 ms (296 ms with cached trees; C++ 273 ms); geolife total 53 s → 23 s; uniform regions cost their perimeter, not their area. The geometry-aware boxes were judged most of the advantage on long, close curves such as OV (12× faster than BKN); the AI flagged its account of BKN's internals as from memory, to be checked against `frechet_light.cpp`.
- **When:** 11-28 00:13–02:17; explained 09:20–09:31, 09:36.

#### 35. Skip boxes that nothing enters
<!-- src: 7.2 -->
- **What:** A box that no reachable interval enters has empty exits and is skipped without work; hence no "empty box" test is needed.
- **Credit:** AI. **Similar to:** BKN's pruning (the AI described the rule as theirs).
- **Outcome:** used. **Verdict:** minor.
- **Why:** Cheap; the reason the search never looks at most of the diagram.
- **When:** 11-28 00:13 (built with the box search); restated 09:36.

#### 36. Remove the "empty" classification from both trees
<!-- src: 5.13 -->
- **What:** Drop the "pieces farther than r apart" test in the box search, for box and sausage trees.
- **Credit:** AI — from the classification counts. **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** An entered box has a free point on its boundary, so it is never empty; the test never fired. Answers unchanged; simpler code.
- **When:** 11-28 03:56–03:58.

#### 37. Leaf size for the recursive search (4 or 8)
<!-- src: 4.44 -->
- **What:** Re-tune the leaf size after switching to recursion, after the quad split, and in the current pipeline.
- **Credit:** AI. **Similar to:** parameter tuning.
- **Outcome:** used — DECIDE_BLOCK = 4 at the time; 8 after the trees were bottomed out (see the bottom-size sweep). **Verdict:** minor.
- **Why:** 4 and 8 were about equal at first; 4 was kept after the quad split.
- **When:** 11-28 00:15–02:00.

#### 38. Ball tests as a second box classifier
<!-- src: 4.50 -->
- **What:** Classify boxes in the recursive search also by ball tests, in addition to bounding boxes.
- **Credit:** AI. **Similar to:** BKN's ball-based isFree.
- **Outcome:** tried, not used — removed. **Verdict:** harmful.
- **Why:** About 7% slower: it rarely settles a box and every mixed box pays for it.
- **When:** 11-28 00:43–01:56.

#### 39. Exact "full" test for the smallest boxes (`vertices_within`)
<!-- src: 4.54 -->
- **What:** At a leaf, if all vertex pairs are within r (fp_dist_sq ≤ r²(1−1e-9)), the whole box is free; set the outputs with `full_box!` without the cell sweep.
- **Credit:** AI. **Similar to:** convexity of the free space in a cell.
- **Outcome:** used. **Verdict:** minor.
- **Why:** About 6% on one hard sample (264 → 249 ms), unchanged on another; no mismatches.
- **When:** 11-28 01:10–01:56.

#### 40. Count recursion calls by outcome
<!-- src: 4.56 -->
- **What:** Instrument the search (`count_g4.jl`) to count recursion calls by outcome and cells visited on the hard k = 4 file.
- **Credit:** AI. **Similar to:** profiling by counters.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Kernel inlining made self-time profiles useless; the counts led to the quad split.
- **When:** 11-28 00:52–01:59.

#### 41. Four-way split of square boxes
<!-- src: 4.57 -->
- **What:** In `split_box!`, split into four children when both node sizes are equal, otherwise split the longer side in two.
- **Credit:** AI. **Similar to:** quadtree decomposition.
- **Outcome:** used. **Verdict:** minor.
- **Why:** About 3.5% faster (248 → 239, 205 → 199 ms); a third fewer recursion calls.
- **When:** 11-28 02:00–02:17.

#### 42. Remove bounds checks in the per-cell kernel
<!-- src: 4.58 -->
- **What:** `@inbounds` / `Base.@propagate_inbounds` on `cell_exits`, `free_p_on_q`, `free_q_on_p` and the cell loops.
- **Credit:** AI. **Similar to:** standard Julia optimization.
- **Outcome:** used. **Verdict:** good.
- **Why:** About 15% on hard files (239 → 207, 199 → 172 ms); geolife total 18.99 → 16.46 s, below C++'s 18.86 s. It caused 19 f = 0 mismatches (context-dependent rounding; the isolated kernel was identical in 40,000 calls), accepted.
- **When:** 11-28 02:09–02:18.

#### 43. Exactness defined up to rounding at the distance itself
<!-- src: 4.59 -->
- **What:** Document that the decider equals the plain sweep "up to rounding at the distance itself" (r exactly equal to d), and check it by testing at offsets and by comparing kernel bits with and without bounds checks (`kern_cmp.jl`).
- **Credit:** AI. **Similar to:** the memory note on static fastmath kernels changing bits.
- **Outcome:** used — in the docstring. **Verdict:** minor.
- **Why:** Every mismatch found was at f = 0; 0 disagreements with C++ on 897,000 queries.
- **When:** 11-28 00:30–02:17.

#### 44. Boundary rules for settling mixed boxes, first form
<!-- src: 4.55 -->
- **What:** Settle a mixed box from its edges: the top edges are empty if the boundary vertex is farther than r from the other piece's bounding box; all reachable if within r of the whole box and the top-left corner is reachable; likewise for the right edges (`boundary_exits!`), plus a leaf variant from free intervals (`side_settled`).
- **Credit:** AI. **Similar to:** BKN's boundary propagation (qsimple) rules.
- **Outcome:** used then reverted — tried twice in different forms. A different form of the rule was adopted in part 5 (next entries). **Verdict:** harmful.
- **Why:** Same answers but slower (248 → 273 ms, 205 → 229 ms): the rules rarely settle a leaf and the checks cost extra.
- **When:** 11-28 01:56–02:17.

#### 45. Per-cell against per-box overhead
<!-- src: 5.66 -->
- **What:** Count boxes and cells per decision, time the plain sweep per cell, and take a line-level profile, to see where the box search spends its time.
- **Credit:** AI. **Similar to:** profiling.
- **Outcome:** used. **Verdict:** good.
- **Why:** About 400 boxes and 2400 cells per decision but 140–240 µs, about 100 ns per cell against 3.6 ns per cell in the plain sweep: per-box overhead and free-interval computations dominated. This motivated cheap boundary scans.
- **When:** 11-28 06:40–06:44.

#### 46. Boundary rule for box exits from single free runs
<!-- src: 5.65 6.7 7.3 6.9 -->
- **What:** In `box_step!`, `boundary_exits!` computes a box's top and right exits directly when the box has at most `BOUNDARY_RULE_MAX` cells on its sides: if the free part of the top edge is one run of segments, the reachable part is all of it when the run starts at the top-left corner and that corner is reachable from the left, or everything from x on if the bottom entry covers x and x lies in the free interval of every top edge in its column (a monotone path up, then right), checked with the same `free_interval` functions so results equal the cell sweep; inside a run the intervals are exactly (0, 1); otherwise split as before.
- **Credit:** AI. **Similar to:** BKN's pruning rules (FrechetLight boundary rules, QSimple intervals) — the AI said plainly "The boundary rule itself is not new; it is BKN's." It also realizes the user's "refine only the parts of the free space we need".
- **Outcome:** used — commit e9dabbc `[optimization]`, released in 3.3.0. **Verdict:** good.
- **Why:** The first version with full scans was slower; with the size limit and arc-length skipping: Pigeons 1.2 / 1.7 ms against BKN 1.54 / 2.37; decider benchmark sample 0.114 / 0.117 / 0.861 s against C++ 0.260 / 0.388 / 1.575 (previously 0.176 / 0.148 / 1.34), 0 disagreements; OV total 0.9 s against BKN 11.2 s. Checked against the cell sweep on 1996 near-distance decisions on real curves: no mismatch.
- **When:** 11-28 06:39–06:47; 08:01, 09:19–09:36; committed 10:05.

#### 47. Arc-length skipping of runs that are certainly empty or certainly free
<!-- src: 5.67 6.8 7.4 -->
- **What:** `skip_known` in `free_run`: using prefix lengths, skip edges with `lens[kk+1] − lens[k] < (D − r) − 1e-9(D + r)` (certainly outside the ball) and, inside the run, edges with `< r(1 − 1e-9) − D` (certainly (0, 1)); only the two end intervals are computed.
- **Credit:** AI. **Similar to:** BKN's use of prefix lengths (QSimple intervals, balls of curve length); Lipschitz bounds.
- **Outcome:** used — in e9dabbc. **Verdict:** good.
- **Why:** "Made a large difference" (Pigeons to 1.2 / 1.7 ms against BKN 1.54 / 2.37) and stays exact; the outside margin was made robust as `(D − r) − 1e-9(D + r)`.
- **When:** 11-28 06:46–06:47; 08:01, 09:19–09:36.

#### 48. Size limit for the boundary rule (`BOUNDARY_RULE_MAX`)
<!-- src: 5.68 -->
- **What:** Apply the boundary rule only when `length(cols) + length(rows) ≤ BOUNDARY_RULE_MAX`; swept 16 / 32 / 64 / 128 / 256 / unlimited.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — 64 with full scans, 256 after cheap scans; tuned on 30 pairs of 4 sets and confirmed on the decider benchmark. **Verdict:** minor.
- **Why:** Without a limit the scans cost more than they saved. One sweep was invalid because an edit had silently failed; it was redone with Edit.
- **When:** 11-28 06:43–06:47.

#### 49. No dimension gate for the boundary rule
<!-- src: 5.74 -->
- **What:** Check whether the boundary rule's per-interval cost, which grows with d, needs a dimension gate.
- **Credit:** AI — after an AI reviewer's question. **Similar to:** the `SAUSAGE_WALK_DIM` gate.
- **Outcome:** rejected — after trying. **Verdict:** useless.
- **Why:** The apparent high-dimensional slowdowns were noise from frog running at the same time; a KTH A/B in one process gave 1.475 s with the rule against 1.486 s without.
- **When:** 11-28 07:03.

#### 50. Classification counters
<!-- src: 5.19 -->
- **What:** Count, per decision, full boxes and the cells they cover, splits, leaf boxes, leaves settled only by the all-vertices test, and cells visited one by one.
- **Credit:** AI. **Similar to:** profiling by counters.
- **Outcome:** used. **Verdict:** good.
- **Why:** Showed that the empty test never fires, that full boxes are rare, and that boundary cells dominate.
- **When:** 11-28 03:56–04:04.

#### 51. The full-block test is weak near the distance
<!-- src: 5.38 -->
- **What:** Near d_F the "every pair within r" block test almost never fires; the trees mainly skip unentered blocks and choose splits, and the strong tests are the filters (walks, far-vertex test, simplifications at error r/8 or r/64).
- **Credit:** user — "Oh. I see. That is a very weak test."; elaborated by the AI. **Similar to:** —
- **Outcome:** used — as an insight guiding later work. **Verdict:** minor.
- **Why:** 0 free blocks on the sphere curves; the same 24,320 boundary cells for both trees on rotated segments.
- **When:** 11-28 04:46–04:47.

#### 52. Cheaper handling of boundary cells inside leaf boxes
<!-- src: 5.20 -->
- **What:** Instead of sweeping all 64 cells of an 8×8 leaf crossed by the free-space boundary, split it further using single vertices as pieces, or use a smaller block only along the boundary.
- **Credit:** AI. **Similar to:** related to the later boundary rule.
- **Outcome:** pending — offered; the boundary rule later attacked per-box cost differently. **Verdict:** unknown.
- **Why:** A boundary leaf costs 64 cells while the boundary passes about 8; could cut 24 cells per column to a few.
- **When:** 11-28 04:01–04:25.

#### 53. Blocked row or column inside a block
<!-- src: 5.39 -->
- **What:** If vertex q_j has no point of piece u within r (`node_gap_sq`), row j of the block is blocked and the block splits into independent parts (the upper part reachable only through its left edge); the same for columns.
- **Credit:** AI. **Similar to:** the far-vertex test applied locally.
- **Outcome:** pending. **Verdict:** unknown.
- **Why:** A far vertex inside a block is more common near the distance than a fully free block; it might cut boundary cells.
- **When:** 11-28 04:47.

#### 54. A Fréchet bound per block inside the exact search
<!-- src: 5.36 -->
- **What:** Use a Fréchet bound (box diameter or φ) per block inside the exact box search.
- **Credit:** user — "are you using the diameter of the boxes as upper bound on the Frechet distance inside them when using it for the exact search?" **Similar to:** the sausage walk.
- **Outcome:** rejected. **Verdict:** useless.
- **Why:** A Fréchet bound gives only corner-to-corner reachability, while the search needs the whole reachable set on the outgoing edges; such bounds are used only in "yes" filters (the walks).
- **When:** 11-28 04:33–04:47.

#### 55. BKN's box shrinking and partial outputs
<!-- src: 7.9 -->
- **What:** Add BKN's box shrinking and partial outputs to the decider.
- **Credit:** AI — "We don't have BKN's box shrinking or partial outputs. Those could still be added." **Similar to:** BKN.
- **Outcome:** pending. **Verdict:** unknown.
- **Why:** Only mentioned.
- **When:** 11-28 09:36.

#### 56. Plain-sweep fallback for small curves
<!-- src: 5.48 -->
- **What:** Use the plain cell sweep when n·m is small compared with the cost of the filter passes.
- **Credit:** AI. **Similar to:** cost-based dispatch.
- **Outcome:** pending — for the decider; a similar cost gate was used in the exact function (`EXACT_BISECT_FACTOR`). **Verdict:** unknown.
- **Why:** Would remove the loss on KTH and PEMS (about 100 vertices), where the plain sweep was as fast or faster.
- **When:** 11-28 05:07.

#### 57. Split rectangles by geometric size instead of index ranges
<!-- src: 6.45 -->
- **What:** The box search splits by index ranges (balanced segment trees, longer side first); splitting by geometric size, as the quick dog does, might give coarser rectangles on unevenly sampled curves.
- **Credit:** AI. **Similar to:** quick dog.
- **Outcome:** pending — not measured. **Verdict:** unknown.
- **Why:** —
- **When:** 11-28 09:34.

#### 58. Reuse buffers across queries
<!-- src: 4.62 -->
- **What:** Reuse preallocated arrays (edge intervals, simplified curves, trees of simplified curves) between calls instead of allocating per query.
- **Credit:** AI. **Similar to:** standard C++ practice.
- **Outcome:** pending. **Verdict:** unknown.
- **Why:** Offered as a cheaper alternative to lazy trees; would remove the 1.5% in-decision tree cost on geolife.
- **When:** 11-28 02:21–02:26.

#### 59. A C++ port of the FrechetDist decider
<!-- src: 4.61 -->
- **What:** Would a C++ version of this decider be much faster than BKN's code?
- **Credit:** user — "so a C++ version of this library would significantly faster than then the existing C++ code...". **Similar to:** BKN.
- **Outcome:** rejected — discussion only. **Verdict:** unknown.
- **Why:** The AI estimated 10–30% from a careful port, mostly available in Julia too: the win is algorithmic; combining BKN's edge reasoning with FrechetDist's ideas could beat both (which is roughly what the part-5 boundary rule then did).
- **When:** 11-28 02:21.

#### 60. Rename `frechet_decide_blocks.jl` and split the file
<!-- src: 4.60 5.5 -->
- **What:** Rename the file (for example to `frechet_decide_search.jl`), since it holds more than blocks; possibly move the walks and the far-vertex test to their own file.
- **Credit:** AI. **Similar to:** —
- **Outcome:** pending — the file still has its old name. **Verdict:** unknown.
- **Why:** Naming clarity only; never requested.
- **When:** 11-28 02:20, 03:29, 03:39.
### A.4 Prepared curves and lazy trees

#### 61. `DecideCurve`: a prepared curve
<!-- src: 4.39 4.88 -->
- **What:** Library type `DecideCurve(P)`: checks the curve once and stores its width and bounding box, later also prefix lengths and the tree; `frechet_c_decide_exact(A::DecideCurve, B::DecideCurve, r)`.
- **Credit:** AI. **Similar to:** BKN's `Curve` class.
- **Outcome:** used — not exported; its name and whether to export it are still pending. **Verdict:** good.
- **Why:** Moves per-curve work out of the queries; the base of all later speed-ups.
- **When:** 11-27 23:36–23:53; 11-28 00:09, 02:18, 03:33.

#### 62. Precompute each curve's width at load
<!-- src: 4.34 -->
- **What:** Compute each curve's width when it is loaded (outside timing) and skip per-query input checks; prototype `fd_bench_pre.jl`.
- **Credit:** AI. **Similar to:** the load-time precomputation in BKN's `Curve` constructor.
- **Outcome:** used — became `DecideCurve`. **Verdict:** good.
- **Why:** Easy queries came within about 1.5× of C++ and faster on geolife (geolife 100× above: 23.3 → 9.8 ms, C++ 18.4); hard files gained only 5–15%.
- **When:** 11-27 23:36.

#### 63. Cache the box tree on the prepared curve
<!-- src: 4.45 -->
- **What:** Build each curve's BoxTree once in `DecideCurve`, untimed, instead of per query.
- **Credit:** AI. **Similar to:** BKN's load-time precomputation.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Tree building was about 12% of hard geolife time; later in-decision tree builds were 0–1.5%.
- **When:** 11-28 00:16–02:22.

#### 64. Measure the tree-building share of the running time
<!-- src: 4.63 -->
- **What:** `tree_cost.jl` times tree builds inside decisions and during preparation over all k = 1 files, and charges the preparation tree time to FrechetDist for a pessimistic comparison.
- **Credit:** user — "how long does the building of the trees take out of the overall running times?" **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** In decisions 0 / 0 / 1.5%; trees were 65–80% of preparation (0.38 / 0.15 / 0.98 s). Charged to the timing, C++ would win sigspatial (0.64 vs 0.57 s); FrechetDist still wins characters and, narrowly, geolife.
- **When:** 11-28 02:24–02:26.

#### 65. Lazy top-down box tree (`LazyBoxTree`)
<!-- src: 4.65 -->
- **What:** Build tree nodes on demand, top down, as a separate implementation next to the eager BoxTree (`AbstractBoxTree` supertype), with preallocated uninitialized storage, and benchmark it with all building inside the timed decisions.
- **Credit:** user — "and you compute the boundix box tree top down I assume on need"; "why dont you try lazy top down tree built on eneed? Build it as a separate impelmentation ... Top down would laos help with the approximation". **Similar to:** lazy segment trees.
- **Outcome:** used. **Verdict:** good.
- **Why:** On a 40-file sample, lazy trees with building timed beat C++: 0.68 / 0.38 / 0.85×; counting the build, lazy saves 18–39% over eager (only 10–27% of the eager build work is ever done).
- **When:** 11-28 02:22–03:33.

#### 66. Lazy trees as the default, also for plain calls
<!-- src: 5.1 4.87 4.88 -->
- **What:** `LazyBoxTree` becomes the default for `DecideCurve(P)` and for plain `frechet_c_decide_exact(P, Q, r)` calls (which had built two full trees per call); the eager BoxTree stays an option.
- **Credit:** user — "do 1, and lazy shoudl be the default." (the AI had proposed lazy trees for plain calls and left the `DecideCurve` default open). **Similar to:** the eager BoxTree; lazy evaluation.
- **Outcome:** used — commit 4f91184. **Verdict:** good.
- **Why:** Same answers as eager trees; plain calls 10% faster on sigspatial (0.134 vs 0.148 s) and 4% on geolife (0.824 vs 0.860 s) on a 20-file sample.
- **When:** 11-28 03:33–03:39.

#### 67. Eager BoxTree as the thread-safe prepared curve
<!-- src: 5.2 -->
- **What:** A lazy `DecideCurve(P)` is written to by decisions and must not be shared across threads; `DecideCurve(P, BoxTree)` builds the whole tree up front and is thread safe; plain calls own their trees and stay thread safe. Documented in the docstring.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — commit 4f91184. **Verdict:** minor.
- **Why:** Keeps a safe option for multithreaded use while lazy is the default.
- **When:** 11-28 03:39.

#### 68. Fair lazy-against-eager comparison that counts the build
<!-- src: 4.86 -->
- **What:** Compare the lazy timed cost (build included) with the eager timed cost plus the eager build of all trees, on the same 40 files.
- **Credit:** AI — designed in answer to the user's "so is lazy better than building everything in advnace?" **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** Lazy saves 39% / 19% / 18% (sigspatial 0.176 vs 0.288 s, geolife 1.342 vs 1.630 s); once built, lazy costs about 3% more per read; eager can win with heavy reuse; lazy is not thread safe.
- **When:** 11-28 03:32–03:33.

#### 69. Lazy and eager trees give the same boxes: tests with long curves and random order
<!-- src: 4.68 -->
- **What:** Test that lazy boxes equal the eager ones exactly and that decisions match, extended to long curves and random node read order.
- **Credit:** AI. **Similar to:** differential testing.
- **Outcome:** used. **Verdict:** good.
- **Why:** The original test had curves of at most 65 vertices, so the top part was only the root; the new test makes 6,752 box comparisons.
- **When:** 11-28 02:37–02:49.

#### 70. `LAZY_LEVELS` sweep
<!-- src: 4.69 -->
- **What:** Sweep `LAZY_LEVELS` ∈ {0, 2, 4, 6} (how many top levels to fill at once) on geolife in lazy mode.
- **Credit:** AI. **Similar to:** parameter tuning.
- **Outcome:** tried, not used — replaced by the "top part of ≥ 128 segments" rule; the ENV-driven runs were invalid because the constant kept its precompiled value (see the process rule on ENV constants). **Verdict:** unknown.
- **Why:** No valid results were reported; profiling showed about 0.5 s in fills, which led to the instrumentation.
- **When:** 11-28 02:42–02:47.

#### 71. Instrument the lazy fills
<!-- src: 4.71 -->
- **What:** Count `fill_node_box!` calls, scanned vertices and time; measure the cost of prefix lengths and page faults.
- **Credit:** AI. **Similar to:** profiling.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Prefix lengths 0.06 s, page faults nothing, about 0.5 s in the fills themselves.
- **When:** 11-28 02:47.

#### 72. Build the top of the lazy tree in one scan (a box per 128 points)
<!-- src: 4.72 5.82 -->
- **What:** The first read of a curve's tree builds all nodes of at least 128 segments in one scan; the first read of a smaller node builds its whole subtree in one more pass, so each vertex is read about twice at most. The user also suggested building several levels per scan (16 parts → 4 levels).
- **Credit:** user — "Probably a leaf bbox for every 128 points". **Similar to:** blocked lazy evaluation.
- **Outcome:** used — `LAZY_PIECE = 128`, commit 4f91184. **Verdict:** good.
- **Why:** Part of the lazy design that beat C++ with the building timed. Micro-benchmark at n = 1879: eager build 11.5 µs, lazy all nodes 10.5 µs, root read 1.7 µs.
- **When:** 11-28 02:48–03:29; recap 04:25.

#### 73. Allocate all bounding boxes as one block, lo and hi side by side
<!-- src: 4.70 5.82 -->
- **What:** Preallocate all boxes in one 2d × 2N matrix with each node's lo and hi adjacent (32 bytes per node in the plane), for eager and lazy trees.
- **Credit:** user — "you allocate all the bounding boxes in advance as one block". **Similar to:** cache-friendly array-of-structs layout.
- **Outcome:** used. **Verdict:** minor.
- **Why:** `box_class` and `node_gap_sq` read lo and hi together. A first microbenchmark showed the eager build slower (12.2 → 17.5 µs), rerun for noise; later combined with bottoming out and SVector scans.
- **When:** 11-28 02:42–03:29.

#### 74. Heap-index, pointer-free tree navigation
<!-- src: 4.73 5.82 -->
- **What:** Node 1 is the root, children 2v and 2v+1, parent v>>1; depth and segment range by bit arithmetic on v and N (a power of two); no node objects.
- **Credit:** AI — already implemented when the user suggested it ("use the heap trick mapping so you can climb up and down the tree without having any pointers"). **Similar to:** implicit binary heap layout.
- **Outcome:** used. **Verdict:** good.
- **Why:** Minimal storage and shift-based navigation; also the argument against van Emde Boas layouts.
- **When:** 11-28 02:53.

#### 75. Bottom out the trees at `DECIDE_BLOCK` segments
<!-- src: 4.78 5.82 -->
- **What:** Stop both trees at nodes of L segments (the search's leaf size): bottom boxes come from one scan of L+1 vertices; `near_curve` tests the segments of a bottom node directly; `box_step!` treats a pair of bottom nodes as a leaf.
- **Credit:** user — "when do you bottom out the tree - you dont reall want to spend the time if the box corresponds to a really small number of points". **Similar to:** leaf bucketing.
- **Outcome:** used. **Verdict:** good.
- **Why:** The two lowest levels were three quarters of the nodes and never used by the search; the lazy overhead over eager fell from +11% to +4% on geolife k = 1.
- **When:** 11-28 03:03–03:18.

#### 76. Tune the bottom and leaf size (4, 6, 8, 12, 16)
<!-- src: 4.79 5.82 -->
- **What:** Make the bottom size an experiment parameter (`FD_DECIDE_BLOCK`), equal to the search leaf, sweep 4, 8, 16, then 6 and 12, eager and lazy, on the worst geolife files and k = 1 files, and hard-code the winner.
- **Credit:** user — "I wouldn't be suprised if hte right number is 8 or 16 segment per box". **Similar to:** parameter tuning.
- **Outcome:** used — `DECIDE_BLOCK = 8`. **Verdict:** good.
- **Why:** Optimum at 6–8: B = 8 eager on k = 1 geolife 2.269 s against 2.306 (B = 4) and 2.656 (B = 16); 16 loses too much empty/full pruning.
- **When:** 11-28 03:04–03:29.

#### 77. Build boxes from vertices, not segments
<!-- src: 4.80 5.82 -->
- **What:** Compute bottom boxes in one pass over each bottom node's vertices instead of per-segment leaves (`leaf_boxes!` read every vertex twice).
- **Credit:** user — "adding the endpoints not the segments to the bounding boxes ... since endpoitns repeat twice". **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** Each vertex is read once except at bottom-node boundaries (1/L overhead); removed `leaf_boxes!` and its gate warning.
- **When:** 11-28 03:06–03:29.

#### 78. Cache-coherent tree layout
<!-- src: 4.81 5.82 -->
- **What:** Keep each box contiguous and siblings 2v / 2v+1 in one 64-byte line, with bottomed-out trees small enough for L1/L2; heavier layouts (van Emde Boas, blocked subtrees) not worth it.
- **Credit:** user — "make sure the tree is as cache coherent as possible". **Similar to:** cache-oblivious layouts (rejected).
- **Outcome:** used — vEB and blocked layouts rejected before trying. **Verdict:** minor.
- **Why:** With 8–16-segment bottoms, a 2,000-vertex curve's tree is 8–16 KB; vEB would lose shift navigation.
- **When:** 11-28 03:08.

#### 79. NaN marks an unbuilt lazy box
<!-- src: 4.82 5.82 -->
- **What:** Replace the lazy tree's separate `known` flags by a NaN in the box's first coordinate, set at allocation.
- **Credit:** AI. **Similar to:** sentinel values.
- **Outcome:** used. **Verdict:** minor.
- **Why:** The check reads the same cache line as the box comparison.
- **When:** 11-28 03:08–03:12.

#### 80. Fill a lazy subtree level by level
<!-- src: 4.83 -->
- **What:** When a subtree is filled, write it level by level so each level's new columns are contiguous.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — as stated; not measured separately. **Verdict:** unknown.
- **Why:** Part of the cache-coherence plan.
- **When:** 11-28 03:08.

#### 81. Box min/max distance without square roots, in one pass
<!-- src: 4.74 5.82 -->
- **What:** `box_class` computes the smallest and largest squared distances between two boxes in one loop over coordinates (gap = max(0, plo−qhi, qlo−phi), span = max(phi−qlo, qhi−plo)) and compares them with r².
- **Credit:** AI. **Similar to:** standard box distance.
- **Outcome:** used. **Verdict:** minor.
- **Why:** A handful of min/max operations; the remaining cost is memory.
- **When:** 11-27 23:10; 11-28 02:51.

#### 82. SVector accumulators and `ifelse` min/max for box scans
<!-- src: 4.75 5.82 -->
- **What:** Scan vertices once keeping the box in two `SVector` accumulators, with `ifelse`-based min/max (no NaN handling, since curves are validated finite) and the dimension known at compile time.
- **Credit:** AI. **Similar to:** standard StaticArrays technique.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Among the changes that made lazy trees competitive ("the ifelse-based min/max helps").
- **When:** 11-28 02:52–03:29.

#### 83. Use the trees for the approximation algorithms
<!-- src: 4.66 5.85 -->
- **What:** Top-down lazy trees would also help `frechet_c_compute` / `frechet_c_approx`, which have their own pipeline and use none of the new trees or walks.
- **Credit:** user — "Top down would laos help with the approximation". **Similar to:** the quick dog's approximation.
- **Outcome:** pending. **Verdict:** unknown.
- **Why:** Not attempted.
- **When:** 11-28 02:35, 04:21–04:25.

### A.5 High dimension: sausage trees and Fréchet bounds

#### 84. Test the decider in high dimension on random walks
<!-- src: 5.8 -->
- **What:** Random-walk curves of 400 vertices with `Vector` points in d = 2, 8, 32, 128, r = d·(1 ± 1e-6) and d·(1 ± 0.05); time relative to the plain cell sweep, for the whole decider and for the box search alone.
- **Credit:** AI — answering the user's worry ("the decider is probably now restricted to low dimension right?... the whole approach is nonsense for hilbert spaces"). **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** Relative time fell from 0.26 (d = 2) to 0.05 (d = 128): skipping unentered boxes is dimension-free and the sweep pays O(d) per cell. Caveat: one input family.
- **When:** 11-28 03:43.

#### 85. Ball tree for points without coordinates
<!-- src: 5.9 -->
- **What:** Replace boxes by balls (centre at the piece's middle vertex, radius from prefix lengths): empty if |c₁c₂| − r₁ − r₂ > r, full if |c₁c₂| + r₁ + r₂ ≤ r; distance-only, so valid in Hilbert spaces.
- **Credit:** AI. **Similar to:** ball trees; BKN's balls of curve length.
- **Outcome:** rejected — superseded by the sausage tree. **Verdict:** unknown.
- **Why:** Balls in place of boxes had cost about 7% in the plane; the user proposed sausages as the right dimension-free shape.
- **When:** 11-28 03:43.

#### 86. Sausage tree: a segment thickened into a Minkowski sum with a ball
<!-- src: 5.10 -->
- **What:** Each node's piece is covered by the segment between its end vertices thickened by ρ (the largest distance of the piece's vertices to that segment); `SausageTree` in `src/frechet_decide_sausage.jl`, built on demand, O(n) floats in any dimension because segment ends are curve vertices.
- **Credit:** user — "replace boundginx boxes in high dimeneiosn with the minkowski sum of a segment with a blal. It is the right dimensionless represetnation." **Similar to:** polygonal hierarchies in the user's old code; ball trees.
- **Outcome:** used — default from d ≥ 64; commit ea242c0, released in 3.3.0. **Verdict:** minor.
- **Why:** Needed for Hilbert spaces, but in coordinates it wins only at very high d: it loses up to d = 32 (+6% to +22%), wins at d = 100–128 (−10% to −32%); in 2-D it was 1.3–1.6× slower with rescans and 1.15–1.2× with sums; on the 2-D benchmark 0.192 / 0.163 / 1.527 s against boxes 0.173 / 0.148 / 1.345 and C++ 0.260 / 0.388 / 1.575.
- **When:** 11-28 03:45–04:34; committed 10:02.

#### 87. Pluggable trees through a `PieceTree` supertype
<!-- src: 5.14 -->
- **What:** `abstract type PieceTree`, `AbstractBoxTree <: PieceTree`; `frechet_c_decide_exact(P, Q, r; tree = LazyBoxTree | BoxTree | SausageTree)` and `DecideCurve(P, Tree)`; `box_class` renamed `piece_class`; tests loop over all three.
- **Credit:** user — "the suasage tree or the box tree should be pluggable into the aglorithm, so you can decide which one to use". **Similar to:** —
- **Outcome:** used — the `tree` keyword in 3.3.0. **Verdict:** good.
- **Why:** Lets the shapes be compared and chosen per dimension; tests cover all three.
- **When:** 11-28 03:47–03:56.

#### 88. Sausage distances by polarization (coordinate-free)
<!-- src: 5.11 7.31 -->
- **What:** Compute point–segment and segment–segment distances from the six squared distances between the four end vertices only, so the sausage tests need no coordinates.
- **Credit:** AI. **Similar to:** polarization identity; the kernel trick.
- **Outcome:** used — kept in `seg_dist_sq` for `node_gap_sq` and in the Hilbert port; replaced by direct coordinate differences in `segment_frechet` and the radii on coordinate curves. **Verdict:** good.
- **Why:** Polarization loses about √eps × length at tiny distances, too much for r within 1e-6 of the distance on coordinates; distance-only tests are what made the Hilbert port feasible. Unused `segs_dist_sq` and `closest_params` were removed.
- **When:** 11-28 03:47–04:25; 10:24.

#### 89. Sausage "full" test from the endpoint pairs
<!-- src: 5.12 -->
- **What:** Two pieces are everywhere within r if the largest of the 4 cross endpoint distances plus ρ₁ + ρ₂ is at most r (a convex distance is largest at the endpoints), with margin `far²·(1+1e-9) ≤ r²`.
- **Credit:** AI. **Similar to:** the box "far" test.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Correct and cheap (4 distances), but rarely fires near the distance.
- **When:** 11-28 03:47–03:56.

#### 90. Rounding margins scaled to certify classifications
<!-- src: 5.15 -->
- **What:** Scale each rounding margin by the largest squared distance involved so "empty" / "full" are claimed only when certain (`SAUSAGE_MARGIN = 1e-11` for ρ).
- **Credit:** AI. **Similar to:** filtered-predicate margins.
- **Outcome:** used — later refined by the linear radius margin. **Verdict:** minor.
- **Why:** Keeps the decider exact without a tolerance.
- **When:** 11-28 03:47.

#### 91. Dense dimension sweep for the box/sausage crossover
<!-- src: 5.16 -->
- **What:** Measure d = 2 to 8 densely plus 16, 32, 128 on random walks and on smooth curves paired with noisy copies, for the whole decider and the search alone.
- **Credit:** AI — designed after the user's expectation that sausages "should start paying of in 5 or 6 dimensions". **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** The crossover is around d = 32 (break-even) to 128 (sausages win), not 5–6.
- **When:** 11-28 03:47–03:56.

#### 92. Automatic tree choice by dimension
<!-- src: 5.17 -->
- **What:** `default_tree(p)`: LazyBoxTree below `SAUSAGE_TREE_DIM = 64`, SausageTree from 64; `tree = nothing` means automatic; for static points the dimension is a compile-time constant, so the choice is free.
- **Credit:** user — "Essentialy box tree is great in 2d... In higher dimensions we need the suasage tree... I dont mind if suasage tree loses in low dimensions"; the AI had first recommended against switching automatically. **Similar to:** —
- **Outcome:** used — released in 3.3.0. **Verdict:** minor.
- **Why:** Data showed sausages winning at 100–128; threshold set at 64; it can move down if nodes get cheaper.
- **When:** 11-28 03:58–04:21.

#### 93. Adversarial test: close rotated segments refined to 1000 points
<!-- src: 5.18 -->
- **What:** Two close segments, randomly rotated in high dimension and refined into 1000 points; box tree against sausage tree. The AI's variant: P straight of length 1, Q at δ/2 with a bulge to δ in the middle (so walks and endpoint tests do not settle it), refined at random positions, r = d_F(1 ± ε) for ε = 1e-2, 1e-4, 1e-6.
- **Credit:** user — "I dont believe these tetss. Take two segments close together... The boses would lose badly to the suasages." **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** Sausages classify better (598 vs 373 full boxes, 492 vs 379 splits, 115 vs 1 leaves needing the all-vertices fallback), but both trees visit exactly 24,320 cells one by one, and those dominate. This led to the sausage walk.
- **When:** 11-28 03:59–04:01.

#### 94. Random points on the 16-dimensional unit sphere
<!-- src: 5.21 -->
- **What:** Curves of n = 1000 random points on the sphere in d = 16, independent pairs and noisy copies; box against sausage, answers checked.
- **Credit:** user — "try a curve that is made out of n random points on the unit sphere, say in 16 dimensions"; "your ijtuitioin is a low dimeinal intuition. In high dimensions the curve fills nothing." **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** 0 full boxes for either tree, 0 fully free 8×8 leaves of about 15,600; free space mixed at cell scale; search ≈ plain sweep (39 vs 37 ms). No shape can prune such input.
- **When:** 11-28 04:03–04:04.

#### 95. Respect the endpoint precondition in test harnesses
<!-- src: 5.22 -->
- **What:** Calling `decide_free_space_blocks` directly requires the endpoint checks first; the harness added them.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** 8 apparent mismatches on the sphere test were harness errors.
- **When:** 11-28 04:04.

#### 96. Measure the share of ρ rescans
<!-- src: 5.23 -->
- **What:** Time how much of the sausage search goes to per-node ρ rescans (each node scans its own piece; parents cannot be derived from children exactly).
- **Credit:** AI — measured after the user noted the rescans ("Sausage trees need to rescan the points... That is not a big deal since d > log n."). **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** Rescans were about 40–45% of the sausage search (16,000 vertex rescans for 2,002 vertices, 8 levels); the share does not shrink with d because cell work is also O(d).
- **When:** 11-28 04:09–04:10.

#### 97. Bottom-up ρ by sums
<!-- src: 5.24 -->
- **What:** Avoid rescans: bottom nodes scan their 8 segments; every node above takes ρ_v = max(ρ_l, ρ_r) + d(m, ab) (m the split vertex, ab the parent's segment); reading the root builds the tree in O(nd).
- **Credit:** AI — proposed at 04:10; the user independently pointed out that "this is essentially the polygonal heirarchies in the old code. It had a trick to avoid redoing the rescan by adding the distances up". **Similar to:** the polygonal hierarchies in the user's old FrechetDist code.
- **Outcome:** used. **Verdict:** good.
- **Why:** The 2-D sausage overhead fell from 1.3–1.6× to 1.15–1.2× the box time; the looser radii (up to a constant factor on rough curves) did not show in times.
- **When:** 11-28 04:10–04:34.

#### 98. Hybrid ρ: exact rescans in small nodes, sums above
<!-- src: 5.25 -->
- **What:** Rescan exactly in nodes below a cutoff S and use sums above; swept S = 8 (sums only), 64, 512, ∞ (rescans).
- **Credit:** AI. **Similar to:** the sum rule.
- **Outcome:** tried, not used. **Verdict:** useless.
- **Why:** Plain sums were as fast or faster everywhere.
- **When:** 11-28 04:10–04:34.

#### 99. Test that each sausage contains its piece
<!-- src: 5.35 -->
- **What:** Test that every node's ρ covers every vertex of its piece, nodes read in random order, distances in BigFloat, n up to 1000.
- **Credit:** AI. **Similar to:** the "LazyBoxTree has the boxes of BoxTree" test.
- **Outcome:** used — `test/test_decide.jl`. **Verdict:** minor.
- **Why:** Guards the sum rule.
- **When:** 11-28 04:32–04:34.

#### 100. Zigzag check of Hausdorff-type against Fréchet radii
<!-- src: 5.37 -->
- **What:** Zigzags over the same segment with different numbers of passes (1 vs 3, 3 vs 5, 5 vs 9, 3 vs 3; about 9×27 vertices) in ℝ², ℝ⁷, ℝ⁷⁰, collinear and noisy, r on a grid from 0 to 1.2, all trees against the cell sweep (`zigzag.jl`).
- **Credit:** user — "Two zigzags curves... would not be captured by the hasudorff distance", "It mgiht even be that the code does not work correctly". **Similar to:** —
- **Outcome:** used — as a check; adding it to `test/test_decide.jl` was rejected by the user. **Verdict:** minor.
- **Why:** 0 wrong of 8,712 decisions: ρ is used only for the all-pairs block test, so one-sided containment suffices. The first run was slow because it computed exact d_F on 300×400 collinear zigzags; toy sizes fixed that.
- **When:** 11-28 04:39–04:45.

#### 101. A Fréchet sausage bound and the sausage walk
<!-- src: 5.26 -->
- **What:** d_F(P′, Q′) ≤ max(|p_i q_j|, |p_i′ q_j′|) + φ(p[i..i′]) + φ(q[j..j′]), where φ bounds the Fréchet distance of a piece to its end-to-end segment; `greedy_sausage_walk` takes ball-walk-style adaptive steps with this test, proving "yes" by a concatenated monotone matching.
- **Credit:** user — "the suasage tree can compute their Frechet distance in essentialy on look at the root, while the box tree has to go all the way to the bottom"; formulated by the AI. **Similar to:** the greedy ball walk; the triangle inequality for Fréchet; d_F of two segments = the larger endpoint distance.
- **Outcome:** used — gated at d ≥ 6. **Verdict:** good.
- **Why:** The rotated-segment example is settled at the first step: 2 ms → 30 µs in the plane, 90 µs in ℝ¹⁶, 0.43 ms against 15 ms in ℝ¹⁰⁰. Ungated it cost geolife 13%.
- **When:** 11-28 04:11–04:19.

#### 102. φ by a running-maximum projection matching
<!-- src: 5.27 -->
- **What:** Bound d_F(piece, segment) in one O(size·d) scan by matching vertex k to the segment point at the running maximum of the clamped projection parameters (monotone); the leash is the largest vertex distance.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — `segment_frechet`. **Verdict:** good.
- **Why:** Handles backtracking correctly (φ > ρ on zigzags) and is cheap.
- **When:** 11-28 04:12.

#### 103. The box diagonal as a cheap φ bound
<!-- src: 5.28 -->
- **What:** A monotone matching of a piece to its end-to-end segment stays in the piece's bounding box, so φ ≤ the box diagonal, available in O(d) from the box tree.
- **Credit:** user — "You can do the exact same thing for boxes... not clear the price is worth the payoff. But maybe it does. Worth trying."; "the box is aprpxoimating teh suasage". **Similar to:** the greedy ball walk.
- **Outcome:** rejected — by analysis. **Verdict:** useless.
- **Why:** Tight only for thin boxes; for rotated segments the diagonal is about the length while φ = 0, so it behaves like the existing ball walk.
- **When:** 11-28 04:16–04:25.

#### 104. Run the sausage walk after the far-vertex test
<!-- src: 5.29 -->
- **What:** Reorder `decide_simplified` so that the sausage walk runs after the far-vertex "no" test.
- **Credit:** AI. **Similar to:** filter ordering.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Geolife overhead of the walk fell from +13% to +8.5% (1.456 vs 1.342 s) — still too much, hence the dimension gate.
- **When:** 11-28 04:16.

#### 105. Gate the sausage walk by dimension (`SAUSAGE_WALK_DIM = 6`)
<!-- src: 5.30 -->
- **What:** Run the sausage walk only for d ≥ 6, as a named constant.
- **Credit:** user — "this would only pya off at 6 or 7 diemsionns...". **Similar to:** the dimension-based default tree.
- **Outcome:** used. **Verdict:** good.
- **Why:** Geolife back to 1.337 s (1.342 without the walk); high-dimensional input keeps the walk.
- **When:** 11-28 04:16–04:17.

#### 106. Store a Fréchet bound φ per sausage-tree node, by sums
<!-- src: 5.40 -->
- **What:** Each node stores φ next to ρ (a 2×2N matrix): bottom nodes by one scan, above φ_v = max(φ_l, φ_r) + d(m, ab), valid because d_F(amb, ab) = d(m, ab) and the child matchings concatenate at m; the walk reads its bounds from the tree. Sausage trees only.
- **Credit:** user — "Wit the suasage walk you can do a much stronger bound." / "Each node stores the *frechet* distance upper bound of the curve to its segment. This would be useful only in hgih dimensons."; proof and design by the AI. **Similar to:** bottom-up ρ sums; polygonal hierarchies.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Rotated segments d = 100, ε = 1e-2: 2.3 ms (box) / 1.6 (plain walk) / 1.1–1.2 (φ walk); at ε = 1e-6 the plain walk is slightly faster (15–20% at d = 100); d = 128 sausage vs box 13.5 vs 17.2 ms (walks), 17.5 vs 23.5 (smooth); geolife default unchanged (1.357 vs 1.345 s); 16 bytes more per node.
- **When:** 11-28 04:39–05:01.

#### 107. Fréchet bounds for arbitrary index ranges from canonical nodes
<!-- src: 5.42 -->
- **What:** `frechet_bounds(t, i, k)` for pieces that are not tree nodes: the largest φ of the O(log n) aligned nodes covering the range plus the matching bound of the polygon through their end vertices and at most 16 loose vertices at the ends; O((B + log n)·d) per step; also returns a lower bound.
- **Credit:** AI. **Similar to:** segment-tree canonical decomposition.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Makes walk steps cheap on sausage trees.
- **When:** 11-28 05:01.

#### 108. Three-way step test with a fallback scan
<!-- src: 5.43 -->
- **What:** In `sausages_within`: the tree's upper bound passes → step; ends plus lower bounds exceed r → reject without a scan; otherwise an exact scan (taking the minimum with the tree bound).
- **Credit:** AI. **Similar to:** filter-then-exact.
- **Outcome:** used. **Verdict:** good.
- **Why:** The loose sums failed the exactly tight root step on rotated segments at r = d_F(1+1e-6), making decisions 2× slower; the fallback recovered the times.
- **When:** 11-28 05:01.

#### 109. Linear rounding margin for radii
<!-- src: 5.44 -->
- **What:** `radius_margin(d, len) = (d + 9)·eps·len`, with distances from coordinate differences, replacing a √eps floor.
- **Credit:** AI. **Similar to:** forward error analysis.
- **Outcome:** used. **Verdict:** minor.
- **Why:** The √eps floor would have broken exactly tight cases.
- **When:** 11-28 05:01.

#### 110. Mutation check of the φ test
<!-- src: 5.45 -->
- **What:** Temporarily set φ = ρ and confirm that the new test "the Fréchet radii of SausageTree bound the pieces" (zigzag / line / walk, n ∈ 9, 40, 70, D ∈ 2, 7, random ranges) fails.
- **Credit:** AI. **Similar to:** mutation testing.
- **Outcome:** used. **Verdict:** minor.
- **Why:** A zigzag root with loose sums (ρ = φ = 38 against a true 19) could not discriminate; the mutation showed the test does.
- **When:** 11-28 04:52–05:01.

#### 111. Search over block corners instead of the greedy walk
<!-- src: 5.41 -->
- **What:** Mark block corners reachable from tree-node corners, big blocks first and failures split, with corner-to-corner Fréchet tests; finds "yes" whenever some monotone chain of certified blocks exists (worst case about 1/64 of the cells).
- **Credit:** AI. **Similar to:** the box search; the sausage walk.
- **Outcome:** pending. **Verdict:** unknown.
- **Why:** The greedy walk gives up when one step fails.
- **When:** 11-28 04:47.

#### 112. Rotated-geolife test
<!-- src: 5.31 -->
- **What:** Embed geolife curves in ℝ¹⁶ or ℝ⁶⁴ by a random rotation (distances and answers unchanged), making boxes loose while sausages are unaffected.
- **Credit:** AI — after the user noted that geolife curves "are laos very friendly to bounding box apprxomation". **Similar to:** —
- **Outcome:** pending — offered, not run. **Verdict:** unknown.
- **Why:** Smooth, axis-aligned 2-D traces cannot show what sausages are worth.
- **When:** 11-28 04:19–04:25.

#### 113. Measure the sausage tree on the 2-D benchmark
<!-- src: 5.34 -->
- **What:** An fd_bench mode preparing `DecideCurve(P, SausageTree)` on the 40-file random sample, against the box tree and C++.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** Sausage 0.192 / 0.163 / 1.527 s, box 0.173 / 0.148 / 1.345, C++ 0.260 / 0.388 / 1.575: still beats C++, identical answers.
- **When:** 11-28 04:22–04:34.

#### 114. Run the decider on the high-dimensional data sets
<!-- src: 5.47 -->
- **What:** The decider alone on 6 PEMS (ℝ⁹⁶³), 6 KTH (ℝ¹⁹²⁰⁰) and 2 hydraulic (ℝ⁶⁰⁰⁰) pairs at r = d_F(1 ± 1e-2) and d_F(1 ± 1e-6): plain sweep, box tree, sausage tree, trees built inside each timed call, answers checked (`hd_decide.jl`).
- **Credit:** user — "so it worth trying the suasage trees for the high dimensonal tests?... Previously we had nothing useful there, right?" **Similar to:** the earlier exact runs against Fred.
- **Outcome:** used. **Verdict:** good.
- **Why:** Hydraulic: decider 3–10× faster than the sweep (10.9–11.6 s → 1.05–1.29 s); KTH and PEMS (about 100 vertices): the sweep as fast or faster (3–8 vs 20–45 ms on walking pairs); sausage ≈ box (10–30% faster on KTH, slightly slower on hydraulic); the free-block test never fired. The missing piece had been the decider, not the sausage.
- **When:** 11-28 05:04–05:07.

#### 115. Profile the hydraulic decisions
<!-- src: 5.49 -->
- **What:** Find where the 1–3 s per hydraulic decision go before tuning the trees further.
- **Credit:** AI. **Similar to:** —
- **Outcome:** pending. **Verdict:** unknown.
- **Why:** Offered as a next step.
- **When:** 11-28 05:07.
## B. Exact distance (`frechet_c_compute_exact`) and bisection (`frechet_c_compute_bisect`)

### B.1 The randomized exact algorithm of Har-Peled and Raichel

#### 116. The three kinds of critical values
<!-- src: 6.42 -->
- **What:** Vertex–vertex, vertex–segment and monotonicity critical values (a point on a segment equidistant from two vertices of the other curve); both exact methods find a narrow interval, list the critical values in it, and return the smallest one the decider accepts.
- **Credit:** Alt–Godau. **Similar to:** Alt–Godau.
- **Outcome:** used — the basis of both exact methods and of their explanation to the user. **Verdict:** good.
- **Why:** —
- **When:** 11-28 09:29.

#### 117. Exact Fréchet distance by Section 6 of Har-Peled–Raichel
<!-- src: 2.41 -->
- **What:** A randomized search over the critical values: draw 4N² values uniformly, sort them, binary-search with the decider to an interval [a, b], list every critical value in [a, b] (monotonicity values by a kinetic sweep, Section 6.2.1), and return the smallest listed value the decider accepts. Las Vegas: the seed affects only the running time.
- **Credit:** user — "Implement the exact algorithm describing in section 6 of this paper ... You just need to impelment the algorithm for the regular case of two curves." **Similar to:** Har-Peled–Raichel; Alt–Godau critical values.
- **Outcome:** used — `src/frechet_exact.jl`, released in 3.2.0. **Verdict:** good.
- **Why:** Agrees with the oracle to 1.8e-15 and with the independent checker to 3e-15 (PEMS) and 5e-14 (KTH); after the speed-ups below it beat `frechet_c_compute` at 1e-9 on PEMS and KTH.
- **When:** 11-27 12:08–12:38.

#### 118. The `_exact` suffix for slow exact functions
<!-- src: 2.42 -->
- **What:** Name the exact routines `frechet_c_compute_exact` and rename the unreleased decider `frechet_c_decide_exact`, so the names say that they are exact (and may be slow).
- **Credit:** user — "maybe by adding _exact to interface function name". **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** A clear API; nothing broke because the decider was not yet released.
- **When:** 11-27 12:08–12:38.

#### 119. Sampling weighted by type counts, rejecting invalid monotonicity draws
<!-- src: 2.43 -->
- **What:** Draw critical-value types in proportion to their counts (VV nm; VE (n−1)m+(m−1)n; MON (n−1)C(m,2)+(m−1)C(n,2)) and reject invalid monotonicity draws (ts ∉ [0, 1]), which keeps the sample uniform.
- **Credit:** AI — implementing the paper. **Similar to:** Har-Peled–Raichel's random sampling.
- **Outcome:** used. **Verdict:** good.
- **Why:** Correct uniform sampling, as the algorithm requires.
- **When:** 11-27 12:33–12:38.

#### 120. Sequential, non-fastmath loops for critical values
<!-- src: 2.44 -->
- **What:** Compute each critical value with one function using plain sequential loops (`exact_dist_sq`, `line_params`), so a sampled value and the same value in the listing are the same `Float64`.
- **Credit:** AI. **Similar to:** reproducible floating point.
- **Outcome:** used. **Verdict:** good.
- **Why:** With `@simd` and the fastmath `fp_dist_sq`, the bits depended on context and the result depended on the seed.
- **When:** 11-27 12:33–12:38.

#### 121. Dimension-dependent acceptance slack (64 + 16√d ulps)
<!-- src: 2.45 -->
- **What:** Count a candidate as accepted if the decider accepts it plus a slack; raise the slack from a constant 64 ulps to 64 + 16√d, since rounding grows like √d·eps (flip offsets of 11 ulps at d = 963, 162 ulps at d = 19200, 3 fallbacks on KTH with 64).
- **Credit:** AI. **Similar to:** error-bound slack.
- **Outcome:** used then reverted — after ExactTables, flips were at most 16 ulps on PEMS and 1 on KTH, so the slack is a constant 64 again. **Verdict:** minor.
- **Why:** The tables fixed the root cause; distinct values can now be told apart down to 1.4e-14 relative instead of 5e-13.
- **When:** 11-27 12:33–13:13.

#### 122. Kinetic sweep: swap direction decided by velocity
<!-- src: 2.46 -->
- **What:** Near-simultaneous crossings an ulp apart were lost; decide a crossing's direction by the points' speeds (`vel_u > vel_v`), not by comparing radii, with `delta = max`.
- **Credit:** AI. **Similar to:** kinetic data structure robustness.
- **Outcome:** used. **Verdict:** good.
- **Why:** Restored the missing monotonicity values; the sweep's sets then matched brute force bitwise.
- **When:** 11-27 12:22–12:38.

#### 123. Kinetic sweep: tolerant order at segment ends, canonical crossings, exact entry positions
<!-- src: 2.47 -->
- **What:** Crossings exactly at a segment's end were computed just outside [0, 1]; keep the order with `crossing_line` and `SWEEP_TS_SLACK = 1e-12`, record only canonical crossings on the segment, and insert points keyed by their exact entry position.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** Fixed missing values when two points enter together.
- **When:** 11-27 12:33–12:38.

#### 124. Kinetic sweep: record coincident crossings at insertion and removal
<!-- src: 2.48 -->
- **What:** Two points entering or leaving together cross exactly then and never swap; `sweep_coincident!` records those crossings.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** Degenerate inputs had missing values and seed-dependent results.
- **When:** 11-27 12:33–12:38.

#### 125. Widen the listing window: sweep past hi, start before a
<!-- src: 2.49 -->
- **What:** Run the sweep past hi by `SWEEP_COINCIDENT = 1e-9` relative, so a coincident value just below hi is not lost to a removal an ulp past hi; start the listing at `prevfloat(a, 4·slack)`.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** Fixed boundary misses.
- **When:** 11-27 12:33.

#### 126. Minimality check with a brute-force fallback
<!-- src: 2.50 -->
- **What:** The decider must reject the result minus the slack; if it does not, list the critical values by brute force instead, and count the event in `EXACT_FALLBACKS`.
- **Credit:** AI. **Similar to:** Las Vegas verification.
- **Outcome:** used. **Verdict:** good.
- **Why:** Guarantees correctness; it never triggered after the sweep fixes (0 fallbacks in the tests, PEMS and KTH).
- **When:** 11-27 12:38.

#### 127. Bitwise stress test of the sweep against brute force on degenerate inputs
<!-- src: 2.51 -->
- **What:** Compare the sweep's monotonicity values bitwise with a brute-force listing on grid points, collinear back-and-forth curves and random walks (400 in the tests, 3000 in a stress run), plus seed independence, static-vs-Vector bit identity, and fallbacks = 0 (`test/test_exact.jl`, about 10 s).
- **Credit:** AI. **Similar to:** differential testing.
- **Outcome:** used. **Verdict:** good.
- **Why:** Found the tie bugs above; after the fixes, 0 differences.
- **When:** 11-27 12:19–12:38.

#### 128. A plain array for the sweep order
<!-- src: 2.52 -->
- **What:** Keep the sweep's points in a plain array (O(m) insertion) instead of a balanced tree, arguing that insertions are few with high probability.
- **Credit:** AI. **Similar to:** a deviation from Har-Peled–Raichel.
- **Outcome:** used then reverted — the user: "Why not use the right data-structure for the sweep??? Is enough to use a balanced log(n) time data-structure." **Verdict:** harmful.
- **Why:** It breaks the paper's O(log n) bound; the "whp" argument was "a workaround, not the algorithm".
- **When:** 11-27 12:38–12:40.

#### 129. A hand-written treap for the kinetic order
<!-- src: 2.53 -->
- **What:** A treap with parent pointers and in-order prev/next links, priorities from a fixed-seed generator, O(log m) insert and delete, O(1) swap (`src/kinetic_order.jl`).
- **Credit:** AI. **Similar to:** standard treap.
- **Outcome:** tried, not used — deleted after the user's "you dont need to reimpelment treap - there is the DataStructures package." **Verdict:** useless.
- **Why:** An existing dependency already provides a balanced tree.
- **When:** 11-27 12:40–12:41.

#### 130. `SortedSet` of slots ordered at the current radius
<!-- src: 2.54 -->
- **What:** `DataStructures.SortedSet` (a 2-3 tree) of slot ids with a custom `Base.Order.Ordering` that compares the points in two slots at the current radius, so the tree order is always the true order; a swap exchanges the points of adjacent slots without touching the tree; tokens make deletions comparison-free.
- **Credit:** user — "there is the DataStructures package"; the slot trick is the AI's. **Similar to:** kinetic data structures; Har-Peled–Raichel's balanced tree.
- **Outcome:** used — 3.2.0. **Verdict:** good.
- **Why:** Every sweep event is O(log m), as in the paper, with results bit-identical to the array version; no speed change on PEMS (short curves), it matters for long ones.
- **When:** 11-27 12:42–12:49.

#### 131. Coincidence check walking outward from the neighbours
<!-- src: 2.55 -->
- **What:** On insertion and removal, scan outward from the point's position over the run of points at the same position (within `SWEEP_POS_SLACK = 1e-7`), instead of over every point on the edge.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** Removes another O(m) step per event.
- **When:** 11-27 12:40–12:49.

#### 132. Profiling inputs that do real work
<!-- src: 2.57 -->
- **What:** Independent random walks return their endpoint distance at once and measure nothing; profile with a curve and a perturbed copy of it.
- **Credit:** AI. **Similar to:** benchmark-instance design.
- **Outcome:** used. **Verdict:** minor.
- **Why:** The profile then exercises the search.
- **When:** 11-27 12:53.

#### 133. ExactTables: vertex–segment parameters computed once
<!-- src: 2.58 -->
- **What:** Build tables of t0, h² and d² for every vertex against every segment once, in O(nm·d); they serve the roughly 40 decisions, the listing and every sample draw in O(1) per pair. A free-space source abstraction (`PointSpace` or `ExactTables`) lets the decider read either.
- **Credit:** AI — from the complexity review. **Similar to:** memoization.
- **Outcome:** used — 3.2.0. **Verdict:** good.
- **Why:** KTH 2 pairs: 15.2 s → 1.4 s; PEMS 91 pairs: 70 s → 9.7 s; walk n = 1000, D = 3: 0.59 → 0.24 s. Precision improved too (flips at most 16 ulps, down from 162). Memory 40nm bytes.
- **When:** 11-27 12:57–13:13.

#### 134. Bucketed sampling with a q-major table layout
<!-- src: 2.59 -->
- **What:** Count the draws per segment first, then draw segment by segment (same distribution), with a q-major table layout.
- **Credit:** AI. **Similar to:** cache-locality optimization.
- **Outcome:** used. **Verdict:** good.
- **Why:** Random table reads at small d had made the first table version 2.4× slower at D = 3.
- **When:** 11-27 13:00–13:13.

#### 135. Exactly the paper's 4N^2 draws
<!-- src: 2.60 -->
- **What:** The code redrew up to 8N² (at most 2·count draws); use exactly 4N².
- **Credit:** AI. **Similar to:** Har-Peled–Raichel.
- **Outcome:** used. **Verdict:** minor.
- **Why:** The extra draws gained nothing.
- **When:** 11-27 13:13.

#### 136. Unroll type-unstable tuple indexing over `SegTable`
<!-- src: 2.61 -->
- **What:** Indexing the tuples `draw` / `tabs` with a run-time `kind` was type unstable; unroll it into four calls of a helper.
- **Credit:** AI. **Similar to:** Julia type-stability fix.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Part of fixing the D = 3 slowdown.
- **When:** 11-27 13:01.

#### 137. Thread the O(nm·d) table build
<!-- src: 2.66 -->
- **What:** Two `Threads.@threads` loops in `src/frechet_exact.jl`, over segments in `seg_table` and over vertices for the distance matrix; every entry computed by the same function on the same inputs.
- **Credit:** user — the AI had listed it as not done; the user: "The aprallism thing should be a very small change, right?" **Similar to:** data parallelism.
- **Outcome:** used — 3.2.0. **Verdict:** good.
- **Why:** Bit-identical at 1, 8 and 16 threads; KTH 2 pairs 1.42 → 0.26 s; PEMS 4 pairs 0.34 → 0.10 s; little gain above 8 threads because sampling, decisions and the sweep stay serial. (The table-free default of 3.3.0 later made this matter less.)
- **When:** 11-27 13:13–13:24.

#### 138. Let the code choose its own thread count
<!-- src: 2.67 -->
- **What:** Could the code decide by itself how many threads to use?
- **Credit:** user — "is there a way to do it where the code decides on its own how many threads to use?" **Similar to:** —
- **Outcome:** rejected — not possible. **Verdict:** useless.
- **Why:** Julia fixes its thread pool at startup; a package can only use fewer threads. The environment already set `JULIA_NUM_THREADS=auto` (16 threads).
- **When:** 11-27 13:22–13:24.

### B.2 Bisection with the fast decider (`frechet_c_compute_bisect`)

#### 139. The user's goal: rough tree approximation, refine only the needed free space, greedy morphing where cheap
<!-- src: 5.64 6.5 -->
- **What:** A two-hour goal to beat BKN, CGAL and frog on the frog benchmark with widely applicable ideas: "a fast roughl approximation using the trees, then followed by a spece exploration refining only the parts for the free space we need, coupled with greedy morphing on the parts that are cheap should yield a faster algorithm."
- **Credit:** user — a /goal. **Similar to:** quick dog; BKN; the greedy walks.
- **Outcome:** used — as the directive. The gains came mostly from the boundary rule, arc-length skipping, the endpoint probe, dropping the width pass and the exact bisection path; the tree box search plus the boundary rule is the "refine only the parts we need"; the quick dog partition itself was not used. **Verdict:** good.
- **Why:** Median and mean wins on all 8 sets of the frog benchmark.
- **When:** 11-28 06:31–09:31.

#### 140. The quick dog's free-space partition as a bracketing step
<!-- src: 5.62 6.6 -->
- **What:** Prototype `qd_part.jl` of the quick dog decomposition: trees with single-edge leaves and boxes; per rectangle constant bounds L ≤ elevation ≤ U (box distances, or for a cell the segment–segment distance and the largest corner distance); left/bottom-first recursion as topological order; a front of two flat arrays per edge; pass 1 at ε = 1/2, later passes split only rectangles with L ≤ hi and U > lo; gives certified lo ≤ d ≤ hi.
- **Credit:** user — "You might want to impelment the algorithm descibed here: /home/sariel/papers/26/quick_dog - well, not this algorithm by the partition of the free space... I am not sure it would be fast, but it is owrth trying". **Similar to:** quick dog; bipartite WSPD; BKN (refining only uncertain rectangles).
- **Outcome:** tried, not used. **Verdict:** useless.
- **Why:** 0 wrong of 6000 toy cases and 30 real pairs per set, but the gap stalls at about 1e-3 relative (cell bounds differ by an edge length; OV stays at 0.85); it removes 6–9 of about 30 decider calls but costs more (partition then bisection slower in median on every set, e.g. geolife 1.36 vs 0.81 ms). The user's README shows the decomposition growing like 1/ε^1.4. It helps only when the endpoint distance is the answer (pass 1 gives lo = hi).
- **When:** 11-28 06:17–06:26; 08:01, 09:31.

#### 141. `frechet_c_compute_bisect`: the distance by bisection with the fast decider
<!-- src: 5.63 6.10 6.14 -->
- **What:** New exported `frechet_c_compute_bisect(P, Q; rtol = 1e-10, atol = 0)` in `src/frechet_bisect.jl`: prepared `DecideCurve`s, lo = endpoint distance, hi = farthest box distance·(1+1e-12), bisection with `frechet_c_decide_exact`; `atol = 1e-10, rtol = 0` reproduces BKN's stopping rule. Decisions far from the answer are settled by the linear-time filters; only the last few reach the box search.
- **Credit:** AI — after measuring that plain bisection with the decider beat the partition, and an AI reviewer's plan for a like-for-like competitor. **Similar to:** BKN's calcDistance (bisection to absolute 1e-10); CGAL's bounded_error_Frechet_distance.
- **Outcome:** used — commit 06cc876, released in 3.3.0. **Verdict:** good.
- **Why:** 200 pairs at BKN's rule: beats BKN in median on all 8 sets (geolife 0.357 vs 0.594 ms; OV 3.9 vs 52.5 ms, 110 of 110 pairs); totals 2.02 s against BKN 13.97 s and CGAL 49.87 s; at rtol 1e-14, 2.67 s against BKN-1e-14 18.98 s and frog ≥ 618 s, faster than frog on every pair, largest relative error 5.1e-15. BKN's disagreements (1.8e-10 to 1.2e-8) are BKN's error.
- **When:** 11-28 06:26–06:50; 08:01, 09:10–09:20; committed 10:05.

#### 142. First probe at the endpoint distance
<!-- src: 5.70 6.11 7.8 -->
- **What:** The first decision is at lo + tol, lo being the larger endpoint distance; the distance is never below it and often equals it, so one decision settles many pairs.
- **Credit:** AI. **Similar to:** the quick dog partition's observation that pass 1 often gives lo = hi; BKN instead bisects from 0 every time (about 35 decisions per pair).
- **Outcome:** used. **Verdict:** good.
- **Why:** Many UniD / Berlin and some Drifter / Pigeons pairs have the endpoint distance as the answer; chicago and berlin take a few microseconds per pair (medians 4 µs and 2 µs).
- **When:** 11-28 06:26, 07:23 (recap), 08:01, 09:19, 09:36.

#### 143. Geometric, then arithmetic midpoints; floating-point stalls
<!-- src: 5.69 6.13 7.8 -->
- **What:** Use the geometric midpoint √(lo·hi) while lo > 0 and hi > 4·lo, the arithmetic one otherwise; stop when the midpoint equals an end.
- **Credit:** AI. **Similar to:** standard search for unbounded ratios; robust bisection.
- **Outcome:** used. **Verdict:** minor.
- **Why:** With lo = 0 the geometric midpoint would stay 0; float stalls could loop. Not measured separately.
- **When:** 11-28 06:49; 09:20, 09:36.

#### 144. Skip the width pass for bisection
<!-- src: 5.71 6.12 -->
- **What:** `DecideCurve(P, TR; width = false)` skips `frechet_width_approx`, a pass bisection rarely uses.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — the `width` keyword in 3.3.0. **Verdict:** minor.
- **Why:** UniD fell to 0.010 / 0.010 ms against BKN 0.014 / 0.016; other sets unchanged.
- **When:** 11-28 06:50; 08:01, 09:20.

#### 145. Testset for `frechet_c_compute_bisect`
<!-- src: 5.78 6.17 -->
- **What:** "frechet_c_compute_bisect is within its tolerance": 60 random walks against `frechet_c_compute_exact` at (atol, rtol) = (1e-10, 0), (0, 1e-12), (0, 1e-3), the endpoint case, one-vertex curves, and the ArgumentErrors.
- **Credit:** AI — flagged for the user to drop, since the user had rejected a test edit earlier. **Similar to:** —
- **Outcome:** used — present in `test/test_decide.jl`. **Verdict:** minor.
- **Why:** Covers the new export cheaply.
- **When:** 11-28 06:50–06:51; 08:01–09:07.

#### 146. The box search is the quick dog partition cut at one radius
<!-- src: 6.44 -->
- **What:** Both are node-pair hierarchies over [0, n] × [0, m]; the quick dog approximates the whole distance terrain to ε with [L, U] per rectangle, independent of r and built once; the box search needs only the bit U ≤ r, never tests L > r (blocked regions are never entered), and refines reachable straddling rectangles down to exact cells.
- **Credit:** AI — answering the user's "how is the partitio ndifferent than the quick dog one conceptually?" **Similar to:** quick dog.
- **Outcome:** used — as the explanation. **Verdict:** good.
- **Why:** Explains why the box search is exact while the partition has a precision floor.
- **When:** 11-28 09:31–09:34.

#### 147. A lazy [L, U] hierarchy kept across the radii of a bisection
<!-- src: 6.46 -->
- **What:** Keep the quick dog's [L, U] on node pairs, build the hierarchy lazily and keep it across the decisions of one bisection: at radius r, U ≤ r is free, L > r blocked, and only L ≤ r < U is refined as far as reachability needs, down to exact cells; successive radii are close, so most refinement would be reused.
- **Credit:** AI — from the user's partition intuition. **Similar to:** quick dog; the box search.
- **Outcome:** pending — not built. **Verdict:** unknown.
- **Why:** Each decision now starts again from the root.
- **When:** 11-28 09:31–09:34.
### B.3 Faster exact distance: bisection bracket, narrow listing, no tables

#### 148. Phase profile of `frechet_c_compute_exact`
<!-- src: 5.60 -->
- **What:** Time the phases of the exact function: tables, the 4N² sample, the bracket, the search.
- **Credit:** AI. **Similar to:** profiling.
- **Outcome:** used. **Verdict:** good.
- **Why:** The sample dominates (geolife 339×4915: total 2234 ms, sample 2206, tables 12), while the new decider at d(1 ± 1e-12) takes 0.03–1 ms.
- **When:** 11-28 06:12.

#### 149. Measure the listing floor
<!-- src: 5.61 -->
- **What:** Check whether the critical-value listing costs O(nm log N) even when the bracket is tiny (`exact_floor`).
- **Credit:** AI. **Similar to:** —
- **Outcome:** rejected — the user interrupted the run and redirected to the quick dog partition. **Verdict:** unknown.
- **Why:** —
- **When:** 11-28 06:16.

#### 150. Use the fast decider inside `frechet_c_compute_exact`
<!-- src: 5.32 -->
- **What:** `frechet_c_compute_exact` was said to build on `frechet_c_decide_exact` but called the plain cell sweep on precomputed tables (`src/frechet_exact.jl:644`, `:718`); reuse a `DecideCurve` for its many decisions.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — through the bisection path below. **Verdict:** good.
- **Why:** The exact distance was 10–1000× slower than BKN on the frog sets; hydraulic decisions were 3–10× faster with the decider.
- **When:** 11-28 04:21, 05:07, 06:09–06:12.

#### 151. Bisection bracket, certified by the tables, then the exact search
<!-- src: 5.72 6.15 -->
- **What:** In `frechet_c_compute_exact`, after removing consecutive duplicates: bisect with DecideCurves to relative width 1e-10 (`EXACT_BISECT_RTOL`), certify the ends with the tables' decider (reject a, accept b), run `exact_search` up to `top = nextfloat(b, 16·slack)`, then the minimality check (`exact_minimal`); fall back to the 4N² sample otherwise.
- **Credit:** AI — with an AI reviewer (bracket from the fast decider, certified by the tables, so the reference stays independent of the new decider). **Similar to:** BKN's bisection; the existing kinetic `exact_search`; parametric search.
- **Outcome:** used — in fe849c1, released in 3.3.0. **Verdict:** good.
- **Why:** Bit-identical on 3009 recorded cases with no fallbacks; smoke pairs: geolife 3.55 vs 18.9 ms median (mean 34 vs 442), pigeons 192 vs 671, athens 15.4 vs 61, drifter 70.6 vs 257 — now faster than frog's sweep on most sets; 2–13× faster on 5 test pairs per set.
- **When:** 11-28 06:26–07:08; 08:01, 09:20–09:29.

#### 152. Bit-identity record of 3009 cases as the regression gate
<!-- src: 5.73 6.16 -->
- **What:** Record exact results before a change (`record_exact.jl`; stress, high-dimensional and degenerate cases) and compare after, bit for bit; later also every benchmark pair.
- **Credit:** AI reviewer. **Similar to:** snapshot testing.
- **Outcome:** used. **Verdict:** good.
- **Why:** Guarded the bisection path, the size check and the narrow listing (3009 identical each time); also the stated reason not to rush a table-free reference in.
- **When:** 11-28 07:07–07:08; 08:01–09:27.

#### 153. Cost gate for the bisection path
<!-- src: 7.24 -->
- **What:** `exact_bisects(p, q)`: take the bisection / narrow path only when n, m ≥ 2 and max(n, m)² ≥ 16(n + m)d (`EXACT_BISECT_FACTOR`).
- **Credit:** AI. **Similar to:** size-based algorithm selection.
- **Outcome:** used. **Verdict:** minor.
- **Why:** The path was slower on KTH and PEMS (short curves, high d); the quick-start's high-dimensional example still goes through the tables.
- **When:** 11-28 07:07; 09:45.

#### 154. Where the slow pair spends its time
<!-- src: 6.4 -->
- **What:** On the slow geolife pair (10878 × 11655), time the parts of `frechet_c_compute_exact`: bisection about 0.01 s, listing critical values over the whole table 5.4 s, about 4 decisions on the tables at 0.9 s each, table build about 1 s.
- **Credit:** AI. **Similar to:** profiling.
- **Outcome:** used. **Verdict:** good.
- **Why:** Located the cost in the table-based steps and directed the narrow-listing and table-free work.
- **When:** 11-28 07:58–08:01.

#### 155. Memory check that charges the random sample only when it is drawn
<!-- src: 6.26 7.23 -->
- **What:** The exact function refused the two big pigeon pairs (49218 vertices) as needing 162 GiB because it charged for a 4N² sample drawn only when bisection fails; now it charges the tables (40·n·m bytes, about 4 GB) first and 72·N² only just before drawing the sample.
- **Credit:** AI. **Similar to:** — (a bug fix).
- **Outcome:** used — fe849c1. **Verdict:** good.
- **Why:** Results unchanged, only refusals change; the two pairs run in 7.1 s and 0.74 s against frog's 4.2 s and 0.40 s, agreeing with frog to about 2e-14 relative; pigeons mean 257 ms against frog 434 ms.
- **When:** 11-28 08:07–08:10; 09:20; 10:30 (summary).

#### 156. Skip listing segments with no monotonicity value in the narrow interval
<!-- src: 6.20 -->
- **What:** In the listing, skip a segment when no monotonicity value can fall in the bisection's narrow interval.
- **Credit:** AI. **Similar to:** pruning.
- **Outcome:** tried, not used — reverted. **Verdict:** useless.
- **Why:** It skipped 10274 of 10286 segments, yet listing still took 5.0 s against 5.4 s: the time was in per-segment passes over all vertices (1.7 s copying table columns, 1.1 s per-curve span checks), not in the skipped search.
- **When:** 11-28 08:01–08:04.

#### 157. List only vertices within the radius of each segment, found with the trees
<!-- src: 6.21 -->
- **What:** List critical values only for vertices within the radius of each segment, found by tree queries, instead of over all n·m pairs.
- **Credit:** AI. **Similar to:** range searching; quick-dog-style locality.
- **Outcome:** rejected — after a feasibility measurement. **Verdict:** useless.
- **Why:** On the slow geolife pair at distance 1.836, 89% of vertex–segment pairs are within the radius and some segments have every vertex in range: the work is inherently O(nm) and needs a smaller per-pair constant, not pruning. Frog's 2.2 s is also one O(nm) pass.
- **When:** 11-28 08:04.

#### 158. Trust the fast decider instead of the table checks, quickly
<!-- src: 6.23 -->
- **What:** Replace the table-decider certification in the reference exact function by the fast decider, to win the benchmark mean.
- **Credit:** AI — considered. **Similar to:** the later table-free default.
- **Outcome:** rejected — as a rushed change. **Verdict:** harmful.
- **Why:** "Could return a silently wrong answer from the function meant to be the reference, so I won't do it to win a benchmark mean." The concern was later met by `method = :tables` and the fallback.
- **When:** 11-28 08:05, 08:17, 08:22.

#### 159. Table-free (streaming) exact prototype
<!-- src: 6.24 -->
- **What:** `raw/frog/tools/exact_stream_proto.jl`: no 40-byte-per-pair tables, only trees; the fast decider at the endpoint distance; the same bisection to [a, b]; certification by the fast decider; critical values in the interval listed by streaming over segments (from coordinates, same functions, bit-identical); quiet segments skipped; candidates scanned in increasing order. O(n + m) memory.
- **Credit:** AI. **Similar to:** frog's single O(nm) pass; the library's exact function.
- **Outcome:** used — as the prototype for the 3.3.0 default (next entries). **Verdict:** good.
- **Why:** Slow geolife pair: 4.1 s against the library's 11 s and frog's 2.2 s; on 1510 pairs bit-identical on 1509, one returned NaN (unconfirmed); set totals about half the library's (geolife 11.5 vs 27.5 vs frog 30.0 s; pigeons 23.9 vs 45.7 vs 86.9 s). Concern: the reference would depend on the code it checks.
- **When:** 11-28 08:04–09:29.

#### 160. Narrow listing from coordinates, skipping quiet segments
<!-- src: 6.27 7.10 -->
- **What:** After bisection, compute the critical values in the narrow interval from coordinates one segment at a time (not by copying table columns), with the same functions on the same arguments; run the kinetic sweep only on segments where a point can enter, leave or change order (two points on a segment cross at most once, so a segment whose points keep their order with a margin has no monotonicity value in the interval). `src/frechet_exact_narrow.jl`.
- **Credit:** AI — ported from the prototype. **Similar to:** the kinetic sweep for monotonicity values; contrasted with frog's full critical-value sweep / Dijkstra and BKN's approximate answers.
- **Outcome:** used — commit fe849c1, 3.3.0. **Verdict:** good.
- **Why:** Bit-identical on the 3009 cases and every benchmark pair; geolife exact mean 152.7 → 137.3 ms (frog 150.2); pigeons 228.7 vs 434.6 ms. With the later tuning: total over the 8 sets 26.8 s against 120.0 s for the old tables, frog sweep ≥ 819 s, frog Dijkstra 618 s; faster than frog on all 1510 pairs in both modes; largest geolife pair 11.2 → 1.92 s, against frog's 2.2 s.
- **When:** 11-28 08:10–08:17; 09:20, 09:36–09:56.

#### 161. Sorting as the bottleneck of the listing
<!-- src: 6.40 7.12 -->
- **What:** In the prototype about 3 s of the largest pair went to the per-segment order check, which sorts each segment's points; make it cheaper per pair.
- **Credit:** AI. **Similar to:** kinetic sorting.
- **Outcome:** tried, not used — a change targeting sorting gave no gain (4.07 s), nor did a first `mono_quiet` change. **Verdict:** useless.
- **Why:** The guess was wrong; profiling found the real cost (square roots in `pt_span`).
- **When:** 11-28 08:10, 09:27–09:29, 09:47.

#### 162. Squared-distance classification with a margin, one square root per vertex
<!-- src: 7.14 -->
- **What:** The check that lets most segments skip the sweep compares squared distances with a 1e-12 margin and takes one square root per vertex; `narrow_values!` computes the squares first.
- **Credit:** AI. **Similar to:** avoiding square roots.
- **Outcome:** used — fe849c1. **Verdict:** good.
- **Why:** On the largest geolife pair: 4.07 s → 2.49 s with squared classification, → 2.03 s with squares first (below frog's 2.2 s).
- **When:** 11-28 09:49–09:56.

#### 163. Separate tight loops for per-segment values
<!-- src: 7.15 -->
- **What:** `narrow_segment!` uses three separate loops (fill the table; `narrow_values!`; `quiet_points!`), then a sorted gap check.
- **Credit:** AI. **Similar to:** loop fission for vectorization.
- **Outcome:** used. **Verdict:** minor.
- **Why:** 2.03 s → 1.91 s on the largest pair.
- **When:** 11-28 09:56.

#### 164. Fuse the three listing loops
<!-- src: 7.16 -->
- **What:** Fuse the three per-segment loops into one.
- **Credit:** AI. **Similar to:** loop fusion.
- **Outcome:** tried, not used — reverted. **Verdict:** harmful.
- **Why:** Slower: 2.34 s against 2.03 s (and 1.91 s for separate loops); rerun to rule out noise.
- **When:** 11-28 09:51.

#### 165. Movement bound for skipping quiet segments
<!-- src: 7.17 -->
- **What:** Movement bound δ = (r² − lo²)/(2Ls)·(1 + 1e-3), with gap `SWEEP_POS_SLACK` + 2δ, to decide which segments cannot change inside the narrow interval.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — `frechet_exact_narrow.jl`. **Verdict:** good.
- **Why:** Lets most segments skip the sweep; the listing matches the full sweep on 3000 intervals.
- **When:** 11-28 10:30 (summary).

#### 166. Validate the narrow listing against the full table sweep
<!-- src: 7.18 -->
- **What:** On 3000 narrow intervals, each containing at least one critical value, compare the new listing with the full table sweep.
- **Credit:** AI. **Similar to:** differential testing.
- **Outcome:** used. **Verdict:** good.
- **Why:** Equal on all 3000.
- **When:** 11-28 09:53.

#### 167. Scan candidates in increasing order instead of binary search
<!-- src: 6.41 -->
- **What:** The prototype scans the listed candidates in increasing order with the fast decider (the first accepted is the answer); the library binary-searches the list.
- **Credit:** AI. **Similar to:** search over sorted candidates.
- **Outcome:** tried, not used — the adopted default binary-searches the listed values. **Verdict:** minor.
- **Why:** On a narrow interval there is usually only one candidate.
- **When:** 11-28 09:29.

#### 168. Table-free default (`method = :auto`), certified by the fast decider
<!-- src: 6.37 6.39 7.19 -->
- **What:** Fast path: bisect, list the critical values of the narrow interval from coordinates, confirm both ends with the fast decider, binary-search the listed values, and check that nothing just below the answer is accepted (minimality); memory stays linear. Proposed with guards: a fallback to the tables and the table method kept selectable, checked against the 3009 cases and the gate, committed separately and flagged.
- **Credit:** AI — adopted after the user asked "why not adopt thetable-free protoype then?" **Similar to:** the prototype.
- **Outcome:** used — fe849c1, 3.3.0. **Verdict:** good.
- **Why:** Bit-identical on the 3009 cases and the 1510 benchmark pairs; 0 differences on 1500 random pairs against `:tables`. (In part 6 the single-threaded rerun had shown the table method losing the geolife mean to frog, 36.16 vs 30.03 s; the table-free default removed that loss.)
- **When:** 11-28 09:26–09:29, 09:56.

#### 169. Fall back to the tables when the certification fails
<!-- src: 7.20 -->
- **What:** If any certification check of the table-free path fails, compute with the tables as before.
- **Credit:** AI. **Similar to:** safe fallback.
- **Outcome:** used. **Verdict:** good.
- **Why:** Never triggered on generic random curves; triggered for 44 of 250 near-identical-copy pairs, which the table method also finds hard. So linear memory is guaranteed only when the fast path succeeds.
- **When:** 11-28 09:56.

#### 170. `method = :tables`: an independent reference decider
<!-- src: 7.21 6.38 -->
- **What:** A keyword that forces the old table path, where every decision is the plain cell-by-cell sweep, so the exact function keeps a reference independent of the fast decider (filters, simplifications, box search, boundary rule) that the tests check against it.
- **Credit:** AI. **Similar to:** test-oracle independence.
- **Outcome:** used — in tests and stress checks; later also used on Hilbert curves as the plain sweep. **Verdict:** good.
- **Why:** Using the same decider in both would let a bug pass its own test; the two deciders share only the free-interval functions.
- **When:** 11-28 09:27–09:29, 09:56.

#### 171. Testset: table-free against tables
<!-- src: 7.22 -->
- **What:** "frechet_c_compute_exact without tables agrees with the tables" in `test/test_exact.jl`: 60 pairs (walks in 1–3D, 2D grids, 80–160 vertices), `differ == 0`, `fast >= 30`, ArgumentError for `method = :sample`.
- **Credit:** AI — flagged, since the user had rejected a test edit earlier. **Similar to:** regression guard.
- **Outcome:** used — committed. **Verdict:** good.
- **Why:** Keeps the default checked against an independent method.
- **When:** 11-28 09:56–09:58.
## C. Points, types and high dimensions

### C.1 Compile time in high dimension, and the choice of a point type

#### 172. Smoke-test the library in higher dimensions
<!-- src: 1.1 -->
- **What:** Run the main entry points (`frechet_c_compute`, `frechet_c_approx`, `frechet_mono_via_refinement`, `frechet_ve_r_compute`, discrete Fréchet, FEVER, DTW, SweepDist, width, simplification) on random 40/50-vertex curves in 2D, 3D and 5D and check the expected order (VE-r ≤ continuous ≤ discrete).
- **Credit:** AI — answering the user's "would the code in thsi library work?" in higher dimensions. **Similar to:** sanity testing.
- **Outcome:** used — scratch script `hd.jl`. **Verdict:** minor.
- **Why:** Everything is generic over `{D,T}` and consistent; only `morphing_prm.jl` is 2D-specific. The "works in any dimension" claim was later qualified by compile time.
- **When:** 11-25 03:15.

#### 173. A 3D/5D regression test
<!-- src: 1.2 -->
- **What:** Add small 3D and 5D tests, since the suite covered only 2D.
- **Credit:** AI. **Similar to:** —
- **Outcome:** pending — offered without reply; the later `test/test_point_types.jl` covers D = 2, 3, 4, 46 for Vector points. **Verdict:** unknown.
- **Why:** —
- **When:** 11-25 03:15.

#### 174. Measure compile time per dimension
<!-- src: 1.21 -->
- **What:** Time compilation of the Fréchet code for `SVector{D}` points at increasing D.
- **Credit:** AI — "If Point{D} is a StaticArrays SVector, D = 6000 could be very slow to compile". **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** 4 s at D = 100, 31 s at 1000, 96 s at 2000, 11–14 min (667 s, 825 s) at 6000; qualifies "works in any dimension".
- **When:** 11-25 03:42–04:15.

#### 175. Per-function compile profiling
<!-- src: 1.22 -->
- **What:** Time `precompile` of each function separately at D = 1000 (`where.jl`, `where2.jl`).
- **Credit:** AI. **Similar to:** profiling.
- **Outcome:** used. **Verdict:** good.
- **Why:** Plain `1:D` loops (`fp_dist`, `fp_convex_comb`, `==`) cost 0.01 s; SVector-building operations cost seconds (`p − q` 1.2 s, `norm` 0.6 s, point from a column 1.1 s, `fp_dist_point_segment` 3.3 s); `frechet_ve_r_compute` 15.7 s, `frechet_c_compute` 9.8 s. StaticArrays unrolls vector-producing expressions.
- **When:** 11-25 04:39.

#### 176. Keep one Julia session open
<!-- src: 1.23 -->
- **What:** Start `julia --project=example_higher` once, include the script, rerun functions; only the first call compiles.
- **Credit:** AI. **Similar to:** standard Julia workflow.
- **Outcome:** rejected — superseded by a generic point type. **Verdict:** minor.
- **Why:** The user works with fresh `julia script.jl` processes.
- **When:** 11-25 04:34.

#### 177. A PackageCompiler system image for D = 6000
<!-- src: 1.24 -->
- **What:** Build a sysimage with a D = 6000 workload and start Julia with `--sysimage`.
- **Credit:** AI. **Similar to:** standard technique.
- **Outcome:** rejected. **Verdict:** unknown.
- **Why:** Costs the 11+ minutes again after every FrechetDist change.
- **When:** 11-25 04:34.

#### 178. A PrecompileTools workload package for D = 6000 (option A)
<!-- src: 1.25 -->
- **What:** A small helper package whose `@compile_workload` runs `frechet_c_compute` on `PntSeq{6000,Float64}`, caching FrechetDist's D = 6000 specializations in its pkgimage; not in FrechetDist's own precompile step.
- **Credit:** AI. **Similar to:** PrecompileTools.
- **Outcome:** rejected — a 15-minute experiment was offered; the user chose the generic point type. **Verdict:** unknown.
- **Why:** An 11–14 min rebuild after every edit in dev mode, possibly a large image, run-time-dispatched code not cached; in FrechetDist itself it would cost every user 14 minutes per update.
- **When:** 11-25 04:34, 05:34; 11-26 18:06.

#### 179. A compile-time branch on D in the `fp_` primitives (option C)
<!-- src: 1.26 -->
- **What:** Route every point-building expression through named primitives in `fp_geometry.jl` with two bodies chosen at compile time: the StaticArrays expression if D ≤ 32, a loop otherwise.
- **Credit:** AI — answering the user's "can you have this flexibility wihtout change the performance in the regualr case?" **Similar to:** the existing `fp_dist` loop primitive.
- **Outcome:** rejected — superseded by making BCG and FrechetDist generic over the point type. **Verdict:** unknown.
- **Why:** Small-D code would stay identical by construction, but nothing is cached, and the user wanted "the correct change" in BasicCompGeometry.
- **When:** 11-25 04:39.

#### 180. Loops instead of StaticArrays expressions for every D
<!-- src: 1.27 -->
- **What:** Drop the D branch and use loops everywhere, trusting the compiler to unroll small D.
- **Credit:** AI — "simpler but riskier". **Similar to:** memory note "fp_ primitives not BCG-identical".
- **Outcome:** rejected. **Verdict:** harmful.
- **Why:** The memory note records that functions with identical isolated results still changed snapshots in context (expected harm, not tried).
- **When:** 11-25 04:39.

#### 181. Ordinary Vectors as the only point type
<!-- src: 1.28 -->
- **What:** Use heap `Vector` points everywhere.
- **Credit:** AI — as an option. **Similar to:** —
- **Outcome:** rejected. **Verdict:** harmful.
- **Why:** Would slow the regular 2D case (allocation, no unrolling); static points were later measured about 3× faster in 2D.
- **When:** 11-25 04:39; 11-26 18:11.

#### 182. Make BCG and FrechetDist generic over the point type (option B)
<!-- src: 1.29 2.1 2.2 -->
- **What:** Instead of hard-wiring `Point{D,T}` = SVector, parameterize curves and structs by a point type, in BasicCompGeometry first and then in FrechetDist, so run-time-length `Vector{Float64}` points (`GPntSeq{AnyDim,Float64,Vector{Float64}}`) serve high D while the SVector path is unchanged (static methods stay more specific than the generic `AbstractVector` ones).
- **Credit:** user — "Cant you parameterize the module with the point type, so that theis version get build and is cached"; "What about BasicCompGeometry... That would be the correct change." **Similar to:** ML functors (Julia generic functions play that role); the static-against-dynamic array trade-off.
- **Outcome:** used — BCG 0.7.0 (d53a95e, 21df0cc, 22c9ef7, registered in General PR #177921); FrechetDist 3.1.0 (ea75d61, 239ac88). **Verdict:** good.
- **Why:** Hydraulic data at D = 6000 compiles in 2.9 s instead of 11–14 min and runs 5–7× faster (200 vertices: 1.63 s against 8.81 s static and 27.77 s Fred); D = 1000: 2.3–11× faster, `frechet_c_compute` compiles in 2.5 s vs 25 s; D = 16 about even. Static results bit-identical (274 + 1260 snapshot entries), BCG static methods compile to the same LLVM, load time unchanged (0.21 s).
- **When:** 11-25 05:33; 11-26 17:08–22:19.

#### 183. Prototype before the full refactor
<!-- src: 1.35 -->
- **What:** First a one-hour prototype on a BCG branch measuring compile and run time at D = 6000 against SVector and checking 2D unchanged, stopping if disappointing; then the full refactor (BCG, then FrechetDist) with `compare.rb`, benchmarks and the full gate.
- **Credit:** AI — the user: "go ahead". **Similar to:** staged development.
- **Outcome:** used. **Verdict:** good.
- **Why:** Avoided committing to a refactor before measuring; the prototype was favourable.
- **When:** 11-26 18:06–18:12.

#### 184. Kernel benchmark: static against Vector points on hydraulic data
<!-- src: 1.36 -->
- **What:** Compare the point-to-segment, convex-combination and distance kernels against loop versions on plain `Vector{Float64}` points: every vertex of PS1 against every edge of PS2 at 200 cycles.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** D = 6000: static compile 62.6 s, run 1.145 s; Vector 0.37 s and 0.240 s (4.8× faster), bit-identical value 2.409922295386747e8. D = 1000: Vector 3× faster. D = 2: static about 3× faster.
- **When:** 11-26 18:10–18:12.

#### 185. Dimension sweep for the static/Vector crossover, documented
<!-- src: 1.37 -->
- **What:** Sweep D for the dist, point-to-segment and convex-combination kernels, a child process per (type, D); `example_higher/point_types.jl` writes `output/point_types.csv`; conclusions in its header, the example README, `src/fp_geometry.jl`, BCG docstrings, `docs/src/geometry.md` and the BCG changelog.
- **Credit:** user — "Do exepriments to figure out in which diemsnion using the vector is better than the static arrays and doucment it". **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** Static clearly wins for D ≤ 16, close for 32–96, Vector wins for D ≥ 128 (dist 2–3×, point–segment 1.7–4.5×); point creation allocates, so static stays ahead to about D = 512. Static compile 0.14 s at small D, 4.5 s at 1024, 13.5 s at 2048; Vector 0.2 s at all D. One last-bit difference at D = 4 from `@fastmath`.
- **When:** 11-26 18:13–18:19.

#### 186. Microbenchmark hygiene: `invokelatest`, `donotdelete`, use the result
<!-- src: 1.38 -->
- **What:** Time compilation from outside through `Base.invokelatest(measure, f)`; stop dead-code elimination with `Base.donotdelete`; make the convex-combination benchmark use the new point.
- **Credit:** AI — after measuring impossible values (0.17 ms compile, 0.7 ns per combination, sub-ns iteration). **Similar to:** standard microbenchmark practice.
- **Outcome:** used. **Verdict:** good.
- **Why:** The earlier measurements were invalid.
- **When:** 11-26 18:15, 19:13.

### C.2 The generic point type in BasicCompGeometry

#### 187. `GPntSeq{D,T,P}` with `PntSeq` as an alias
<!-- src: 1.30 -->
- **What:** `struct GPntSeq{D,T,P<:AbstractVector{T}} <: AbsPntSeq{D,T}` holding `Vector{P}`, with `const PntSeq{D,T} = GPntSeq{D,T,Point{D,T}}`, so names, constructors and the concrete type stay the same.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — `GPntSeq` exported. **Verdict:** good.
- **Why:** Same concrete type, so the same layout (16000 bytes per 1000 2D points) and the same compiled code (LLVM identical except type-tag addresses); FrechetDist snapshots bit-identical; 156,994 BCG tests pass.
- **When:** 11-26 17:08–18:22.

#### 188. Concrete type parameters, never abstract fields
<!-- src: 1.31 -->
- **What:** Rule for the refactor: point-holding fields are typed through a concrete type parameter (e.g. `EventPoint{N,T,P}` with `p::P`), never `p::AbstractVector`.
- **Credit:** AI. **Similar to:** standard Julia performance rule.
- **Outcome:** used — with benchmarks as a guard. **Verdict:** good.
- **Why:** An abstract field would silently turn every point into a pointer, losing packing and speed.
- **When:** 11-26 17:08–18:06.

#### 189. Check the 2D memory packing on a mock-up
<!-- src: 1.32 -->
- **What:** Compare `Base.summarysize` of the new `PntSeq{2,Float64}` with the old struct for 1000 points.
- **Credit:** user — "the big advantge of the old type was that it was very tightly memory packed"; check by the AI. **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** 16000 bytes of data, 16048 total, identical; contiguous x₁y₁x₂y₂.
- **When:** 11-26 17:44.

#### 190. Backward-compatibility check on a mock-up
<!-- src: 1.33 -->
- **What:** Test that constructors, partial-type `isa`, user methods on `PntSeq{D,T}`, `.pnts` and printing still work under the alias.
- **Credit:** user — "old cold would work out of the box ... Right?"; test by the AI. **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** All work. Exceptions: `nameof(typeof(P))` is `:GPntSeq`; serialized/JLD2 objects do not load across the change (FrechetDist snapshots store plain numbers); possible method ambiguities.
- **When:** 11-26 17:45–17:46.

#### 191. Check point lengths against D in the constructor and `push!`
<!-- src: 1.39 -->
- **What:** Since D is recorded both in the type and in each Vector's length, check lengths in the `GPntSeq` inner constructor (`check_point_lengths`, a no-op for StaticVector) and in `push!` (`throw_point_length` → DimensionMismatch).
- **Credit:** AI — after the user asked whether the dimension is "double recorded". **Similar to:** —
- **Outcome:** used — LLVM re-checked identical for static `PntSeq`. **Verdict:** good.
- **Why:** A 5-coordinate point could be pushed into a `GPntSeq{3,…}` while `dim` still said 3.
- **When:** 11-26 18:21–19:10.

#### 192. Dimension-free curves: the `AnyDim` marker
<!-- src: 1.40 -->
- **What:** A marker type `AnyDim` in the D slot, so a dimension-free curve is still an `AbsPntSeq{D,T}`; `dim` reads the run-time length; numeric uses of D (`Point{D,T}`, `Val(D)`, `1:D`) fail loudly.
- **Credit:** user — wondered about "dimension free poitns where the dimesnion is reocrded only in the vector"; the AI proposed `AnyDim` (also considered D = 0). **Similar to:** —
- **Outcome:** used — `AnyDim` exported. **Verdict:** good.
- **Why:** One compiled version serves all D (cacheable in precompilation), type-stable loading without a `Val(D)` barrier; failures are loud.
- **When:** 11-26 18:21–19:03.

#### 193. Measure per-D compile time first, add `AnyDim` only if needed
<!-- src: 1.41 -->
- **What:** Refactor with D in the type first, measure a fresh script's compile cost per new D, and add `AnyDim` only if it is seconds.
- **Credit:** AI. **Similar to:** —
- **Outcome:** rejected — `AnyDim` was adopted directly. **Verdict:** unknown.
- **Why:** The user said the real reason for a run-time dimension is matrix slices.
- **When:** 11-26 18:24.

#### 194. Columns of a matrix as points, without copying
<!-- src: 1.42 -->
- **What:** Use `view(M, :, i)` columns of a D × n matrix as vertices, so D is recorded once and nothing is copied.
- **Credit:** user — "The only reason to do the dynamic dimension is so that one can do slices of a matrix for points". **Similar to:** the existing `MatPntSeq` (which reinterprets columns as SVectors).
- **Outcome:** used — as `ColumnPoint` in `MatVecPntSeq`. **Verdict:** good.
- **Why:** As fast as separate Vector points (D = 1024: point–segment 832 vs 844 ns; point–point 98 vs 127 ns), bit-identical sums. Corrected an earlier AI claim that points could not be views.
- **When:** 11-26 18:27–18:29.

#### 195. Separate types for input vertices and created points in FrechetDist
<!-- src: 1.43 -->
- **What:** Vertices as views into the input matrix, points created during the computation as `Vector{T}`, so FrechetDist structs carry both types.
- **Credit:** AI. **Similar to:** —
- **Outcome:** tried, not used — the plan changed to converting matrix input at the API entry into a `GPntSeq{AnyDim,T,Vector{T}}` (a copy; one point type per computation), "contrary to earlier statements". **Verdict:** unknown.
- **Why:** An O(nD) copy is negligible against O(n²D) work, and carrying two point types through every struct is costly.
- **When:** 11-26 18:11–19:13.

#### 196. `DynPntSeq`: one type for matrix-built and points-built curves
<!-- src: 1.44 -->
- **What:** `struct DynPntSeq{T} <: AbsPntSeq{AnyDim,T}` with `d::Int` and flat column-major data; matrix constructor copying by default with an optional `share = true` that errors on `push!`.
- **Credit:** AI — answering the user's wish that the matrix type be "transparrnt". **Similar to:** —
- **Outcome:** rejected — replaced by `MatVecPntSeq` after the user's decisions. **Verdict:** unknown.
- **Why:** The user rejected copying by default and copy-on-modify.
- **When:** 11-26 18:31.

#### 197. Copy-on-modify through a shared flag
<!-- src: 1.45 -->
- **What:** The sequence holds a `shared` flag; every mutating operation calls `unshare!` to copy once.
- **Credit:** AI — after the user's "It sjould copy only on modify. I assumed the view code does it automatically". **Similar to:** copy-on-write.
- **Outcome:** rejected — the user: "No. I am not using this yet. Instead this should be very carefully documented, we need a copy constructor for a matrix as an option for the user." **Verdict:** unknown.
- **Why:** Not needed yet; documentation plus opt-in copy instead.
- **When:** 11-26 18:34–18:40.

#### 198. Test Julia's `push!` on a vector sharing a matrix's memory
<!-- src: 1.46 -->
- **What:** Check whether `push!` on `vec(M)` copies, on Julia 1.10, 1.11 and 1.13, including `sizehint!` and `pop!`-then-`push!`.
- **Credit:** AI — prompted by the user's "so push! does the copy on modify which is the right behavior". **Similar to:** —
- **Outcome:** used — as evidence. **Verdict:** good.
- **Why:** On 1.13, `pop!` then `push!(v, 42.0)` writes 42 into the matrix; `setindex!`, `translate!`, `scale!` always write in place. Relying on Julia here is unsafe — the reason for documenting sharing and not offering resizing.
- **When:** 11-26 18:35–18:37.

#### 199. Opt-in copy: `MatPntSeq(M; copy = false)` and careful sharing docs
<!-- src: 1.47 -->
- **What:** A `copy::Bool = false` keyword for `MatPntSeq` (later `MatVecPntSeq`); a "Shared memory and copies" section with a table and example in `docs/src/geometry.md`, docstrings, and tests of sharing and `copy = true`.
- **Credit:** user — "we need a copy constructor for a matrix as an option"; "I think copy shoudl be false by default, no?" **Similar to:** —
- **Outcome:** used — 37 tests pass, docs build clean. **Verdict:** good.
- **Why:** Keeps zero-copy by default with an explicit copy; about 10 ms extra first compile for the keyword wrapper.
- **When:** 11-26 18:40–18:46.

#### 200. Read-only column points (`ColumnPoint`)
<!-- src: 1.48 -->
- **What:** Points handed out by matrix-backed sequences are a read-only `ColumnPoint{T,M} <: AbstractVector{T}` (mat, j) with checked and unchecked constructors and `@boundscheck` getindex; `ColumnPoints` is a lazy vector of them.
- **Credit:** AI. **Similar to:** SVector immutability.
- **Outcome:** used — exported via `BasicCompGeometry.Extras`. **Verdict:** good.
- **Why:** Prevents `P[i][1] = x` from writing into the user's matrix; no measured cost at D = 16 or 1024.
- **When:** 11-26 18:35–19:05.

#### 201. A keyword option for `MatPntSeq` to return column views
<!-- src: 1.51 -->
- **What:** `MatPntSeq(…; points = :view)` to read columns as views instead of SVectors.
- **Credit:** AI — after the user's "Why does mathpntseq still need static svector? That defeats the purpose...". **Similar to:** —
- **Outcome:** rejected. **Verdict:** harmful.
- **Why:** The result type would depend on a run-time value: not type stable.
- **When:** 11-26 18:50–18:56.

#### 202. Split `MatPntSeq` into a static type and a vector type (`MatVecPntSeq`)
<!-- src: 1.52 -->
- **What:** Keep `MatPntSeq` (SVector columns, D in the type) untouched and add `MatVecPntSeq{T,M} <: AbsPntSeq{AnyDim,T}` with read-only column views, D from the matrix, `copy = false` default, fixed size.
- **Credit:** user — "So maybe have Matpntseq split into two types? One with static version one with vector?"; "2. Add it to BCG. Then rewrite the Frechet distance". **Similar to:** the `GPntSeq` / `PntSeq` pattern.
- **Outcome:** used — 47+ tests including `@inferred` type stability. **Verdict:** good.
- **Why:** Type stable, one compiled version for all D; ColumnPoint within 8% of Vector for distances, up to 16% slower creating points at D = 128, faster at D = 1024; bit-identical results.
- **When:** 11-26 18:56–19:03.

#### 203. One `GMatPntSeq` struct with two aliases
<!-- src: 1.53 -->
- **What:** A single `GMatPntSeq{D,T,M,V}` with aliases `MatPntSeq` and `MatVecPntSeq`.
- **Credit:** AI. **Similar to:** the `GPntSeq` alias pattern.
- **Outcome:** rejected — a separate struct keeps `MatPntSeq` byte-for-byte untouched. **Verdict:** minor.
- **Why:** The two share only the small copy logic.
- **When:** 11-26 18:56–18:58.

#### 204. Build `MatVecPntSeq` together with the FrechetDist refactor
<!-- src: 1.54 -->
- **What:** Defer `MatVecPntSeq` until the FrechetDist refactor, so it has users and tests at once.
- **Credit:** AI. **Similar to:** —
- **Outcome:** rejected — the user: "Add it to BCG. Then rewrite the Frechet distance, right order no?" **Verdict:** minor.
- **Why:** Dependency order.
- **When:** 11-26 18:56–18:58.

#### 205. BCG before/after benchmark of speed and compile time
<!-- src: 1.55 -->
- **What:** Benchmark BCG `main` against the branch in fresh processes, best of five alternating runs, on 30 operations in 2D and 3D (including `frechet_c_compute` and `frechet_d_compute` downstream), plus first-call compile, precompile and load time.
- **Credit:** user — "It would be nice to verify that there is no ddegregation in BCG performance." "Or compilation time." **Similar to:** A/B benchmarking.
- **Outcome:** used. **Verdict:** good.
- **Why:** 26 of 30 within ±3.5%, two faster; `Matrix(P)` 6–7% slower but identical LLVM, so noise; compile the same within ms; precompile 2.50 vs 2.54 s; load 0.21 s both.
- **When:** 11-26 19:00–19:03.

#### 206. Normalized LLVM IR diff to prove identical code
<!-- src: 1.56 2.10 -->
- **What:** Dump the LLVM IR per function for both versions (`llvm.jl`), normalize type-tag addresses, diff; applied to the BCG static methods that now sit next to generic ones (`dist`, `dist_sq`, `convex_comb`, `push_distinct!`, `split_edges`, `Matrix`, `geom_length`, `prefix_lengths`, `push!`, constructors, `getindex`, `iterate`), plus load times.
- **Credit:** AI. **Similar to:** codegen regression checking.
- **Outcome:** used. **Verdict:** good.
- **Why:** Identical code up to type-tag addresses (`MatPntSeq` differs as expected, from its keyword wrapper); explained timing noise; load time unchanged at 0.21 s.
- **When:** 11-26 19:03–19:10, 20:12–20:13.

#### 207. DataStructures 0.19 required in BCG
<!-- src: 1.57 2.15 -->
- **What:** BCG's `approx_nn`, `BBT.jl` and `MVBB.jl` call `popfirst!` on a priority queue, which needs DataStructures 0.19, while the compat allowed 0.18 (FrechetDist resolved 0.18.22). Require 0.19.
- **Credit:** AI — found during the checks; the user: "fix it in BCG to require the right version." **Similar to:** compat correctness.
- **Outcome:** used — BCG 758e903. **Verdict:** good.
- **Why:** It failed on `main` too; the full gate passes with 0.19.6. FrechetDist then had to move to 0.19 as well.
- **When:** 11-26 19:00–20:48.

#### 208. Resolve an Aqua ambiguity with an explicit `AnyDim` method
<!-- src: 1.59 -->
- **What:** Add `translate!(P::MatVecPntSeq{T}, v::Point{AnyDim,T})` to resolve the ambiguity with `translate!(::AbsPntSeq{D,T}, ::Point{D,T})` at D = AnyDim.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — 0 ambiguities. **Verdict:** minor.
- **Why:** The gate failed on Aqua's ambiguity test.
- **When:** 11-26 19:08–19:10.
### C.3 FrechetDist on generic points (3.1.0)

#### 209. The mechanical refactor as a reviewable script
<!-- src: 1.60 -->
- **What:** Do the bulk type-signature rewrite of FrechetDist with a rerunnable script rather than by hand; then inspect the five load warnings (point-only signatures) and drop N/D where the bodies do not use them.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** About 218 type mentions in 16 files; none of the five bodies used N or D.
- **When:** 11-26 19:12–19:13.

#### 210. Stage 1: widen signatures and structs, static points only
<!-- src: 1.61 -->
- **What:** Add a point-type parameter to `EventPoint`, `Morphing` (`Morphing2F = Morphing{2,Float64,Point2F}`), `FEVERContext`, `SDContext`, `FRContext`; make vectors of them concrete; fix return annotations; leave bodies on `Point{D,T}` untouched; verify bit identity, the full gate, and run/compile time against HEAD.
- **Credit:** AI reviewer — the advisor's plan, implemented by the AI. **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** Gate passes, snapshots bit-identical (274 + 1260), every algorithm within ±2.3% run time, compile times match.
- **When:** 11-26 19:12–19:19.

#### 211. The point type as a third type parameter of `Morphing` and `EventPoint`
<!-- src: 2.12 -->
- **What:** `Morphing{N,T,PT}`, `EventPoint{N,T,PT}` and the search contexts take the point type.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — justified the minor bump to 3.1.0. **Verdict:** minor.
- **Why:** Needed for generic points; fields declared `Morphing{2,Float64}` become abstract, noted in the changelog.
- **When:** 11-26 20:24, 22:18.

#### 212. Step A: replace `Segment` uses and point `deepcopy` on the static path first
<!-- src: 1.65 -->
- **What:** Replace the two `Segment` uses (`frechet_refine.jl`, `curve_utils.jl`) by passing the two endpoints to point-based kernels, and remove point `deepcopy` calls; verify bit identity on its own before adding kernels.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** `Segment` is a plain pair of points, so arithmetic is identical; isolating the step keeps bit-identity checks attributable.
- **When:** 11-26 19:16–19:21.

#### 213. Stage 2: Vector-point kernels, and conversion to one point type at the API entry
<!-- src: 1.64 2.11 -->
- **What:** Loop versions of every `fp_` kernel in their own file next to the untouched static ones; BCG support for Vector points; `validate.jl` (`common_curves`, `single_curve`) copies a `MatVecPntSeq`, or a static curve paired with a Vector curve, once into `GPntSeq{AnyDim,T,Vector{T}}`, so each computation uses one point type; it rejects numeric-D Vector points (the error says how to rewrap them), views, `MVector`s, and `AnyDim` curves of different dimensions.
- **Credit:** AI reviewer — stage 2 of the advisor's plan; the conversion rules are the AI's, which corrected its earlier statement to the user that matrix input is not copied. **Similar to:** —
- **Outcome:** used — 3.1.0. **Verdict:** good.
- **Why:** The algorithms create points and push them into curves, so a single point type is needed; the matrix is never written to, and tests check it; static path re-verified bit-identical.
- **When:** 11-26 19:16–20:24.

#### 214. Fused `@simd` loop kernels for Vector points (`fp_geometry_vec.jl`)
<!-- src: 2.3 -->
- **What:** `src/fp_geometry_vec.jl`: loop kernels for `AbstractVector` — `fp_dot`, `fp_dist_sq`, nearest-point functions, `fp_dist_point_segment` (fused a, b, c), `fp_dist_segment_segment` (five fused dots, a symmetric 2×2 solve and a rank fallback); only `fp_convex_comb` allocates, and it returns p or q exactly at t = 0 or 1.
- **Credit:** AI. **Similar to:** SIMD loop fusion.
- **Outcome:** used — 3.1.0. **Verdict:** good.
- **Why:** These give the Vector-point speed-ups; results agree with static points to 1e-9 (a last-bit difference can select a different optimal morphing with the same leash).
- **When:** 11-26 20:24.

#### 215. `dim(m.P)` instead of a numeric N
<!-- src: 1.66 -->
- **What:** `Morphing_sample_uniformly` was the only function using N numerically (`zeros(n, 2N)`, `1:N`); use `dim(m.P)`.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** Needed for `AnyDim` curves.
- **When:** 11-26 19:24.

#### 216. Inline the `vec_nn_param` helper
<!-- src: 1.67 -->
- **What:** Remove a pointless helper in the new Vector kernels.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** Simplification.
- **When:** 11-26 19:30.

#### 217. Differential test of every export on Vector curves
<!-- src: 1.68 2.7 -->
- **What:** The review found only 18 operations tested on Vector points while the docs said "every algorithm": run every export at D = 2, 3, 4 and 46 and compare with static points with a tolerance; where results differ, compare the downstream functions on the same morphing, to separate tie-breaking from errors; check against Fred at D = 6000 (`test/test_point_types.jl`).
- **Credit:** AI reviewer — found the gap and planned the oracle; the AI did the testing. **Similar to:** differential testing; the Fred agreement check.
- **Outcome:** used. **Verdict:** good.
- **Why:** All exports except `ph_init` agree within 1e-9; on the same morphing, all nine downstream functions match exactly ("Same morphing, same price to 1.7e-16") — the differences were tie-breaking.
- **When:** 11-26 19:13–20:24.

#### 218. Hunt the allocations of the Vector path at high D
<!-- src: 1.50 1.69 -->
- **What:** Measure speed and allocations of the Vector path at D ≈ 1000, and write created points (convex combinations, event points) into reused buffers instead of allocating each one.
- **Credit:** AI — also in the advisor's plan. **Similar to:** allocation avoidance.
- **Outcome:** used — measured; the big allocator found was `SweepDist_compute` (next entry); buffer reuse was applied only in the width fix. **Verdict:** minor.
- **Why:** Allocation is the cost of run-time-length points (1.6 MB at D = 1000, 9.6 MB at D = 6000 in the kernel test).
- **When:** 11-26 18:11–19:34.

#### 219. Cache nearest points per event in `SweepDist_compute`
<!-- src: 2.4 -->
- **What:** Each price evaluation builds the nearest points on the edges as heap Vectors (89 MiB per call at D = 1000, about 0.9 GB measured later); cache them per event, price without building them, or reuse two buffers.
- **Credit:** AI. **Similar to:** buffer reuse.
- **Outcome:** rejected — the user: "SweepDist is not really that used, so I dont care about its efficiency. So 1+3 can be ignored." **Verdict:** minor.
- **Why:** Estimated about 2× at D = 1000 and 15% at D = 50 with bit-identical results; even with the allocations the Vector sweep was 4.5× faster than static at D = 1000.
- **When:** 11-26 19:36–20:24; 11-27 13:13–13:40.

#### 220. Test on the Julia 1.10 compat floor in a scratch environment
<!-- src: 2.8 -->
- **What:** Julia 1.10 ignores `[sources]`, so test both packages on 1.10 in a scratch environment that `dev`s both local trees.
- **Credit:** AI. **Similar to:** compat-floor CI.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Found that 1.10 boxes `@allocated` results at top level (16 bytes); the FrechetDist failure already existed at HEAD.
- **When:** 11-26 19:55–20:16.

#### 221. Allocation tests inside specialized functions
<!-- src: 2.9 -->
- **What:** Measure `@allocated` inside a specialized function (`dist_allocs(p, q) = @allocated dist(p, q)`), not at top level or through a Vararg wrapper.
- **Credit:** AI. **Similar to:** Julia allocation-testing practice.
- **Outcome:** used — also fixed a pre-existing failing FrechetDist test. **Verdict:** minor.
- **Why:** Passes on both 1.10 and 1.13.
- **When:** 11-26 20:11–20:24.

#### 222. `ph_init` stays static-only
<!-- src: 2.13 -->
- **What:** Keep `ph_init` for static points, because BCG's polygon hierarchy stores static sequences, and document it in the docstring.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — a documented exception. **Verdict:** minor.
- **Why:** Avoids a deeper BCG change; a comment had detached the docstring, so the note moved into it.
- **When:** 11-26 20:22–20:24.

#### 223. Move FrechetDist to the DataStructures 0.19 API
<!-- src: 2.16 -->
- **What:** In `SweepDist.jl`, `enqueue!(pq, k, v)` → `push!(pq, k => v)`, `dequeue!` → `popfirst!(pq).first`, `peek` → `first(pq)`; check bit identity.
- **Credit:** AI — the user: "do 1 and 2." **Similar to:** dependency upgrade.
- **Outcome:** used — 3.1.0. **Verdict:** good.
- **Why:** 0 snapshot mismatches, no deprecation warnings, tests pass on 1.10.
- **When:** 11-26 21:39–22:05.

### C.4 The complexity review and other speed-ups of existing code

#### 224. Complexity review of the last 24 hours of code
<!-- src: 2.56 -->
- **What:** Review all recent code for easy speed-ups from the right data structure or a cache, keeping results bit-identical; a review agent read the Vector-point `src/` code, and the AI checked each finding against the code.
- **Credit:** user — "do complexity review for all the code that was written over the last 24 hours...". **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** Produced ExactTables and three `src/` speed-ups; the examples review found nothing.
- **When:** 11-27 12:51–13:13.

#### 225. Memoize segment–segment distances in `SweepDist_lb_compute`
<!-- src: 2.62 -->
- **What:** Each segment–segment distance was computed up to four times; a table filled on first use (NaN sentinel) holds them.
- **Credit:** AI reviewer — the review agent; verified by the AI. **Similar to:** memoization.
- **Outcome:** used — 3.2.0, "same results, bit for bit". **Verdict:** minor.
- **Why:** 1.5× faster at D = 50, 1.9× at D = 1000.
- **When:** 11-27 13:13.

#### 226. Reuse the heap key in `frechet_d_r_compute`
<!-- src: 2.63 -->
- **What:** The function recomputed the distance it had just used as the heap key; reuse the key.
- **Credit:** AI reviewer. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** 1.45× faster at D = 1000.
- **When:** 11-27 13:13.

#### 227. Remove needless point copies in `SweepDist_compute` and `Morphing_monotonize`
<!-- src: 2.64 -->
- **What:** Drop point `deepcopy`s (`up = ep`, `nep = s[j]`) and compute the event points once per pop.
- **Credit:** AI reviewer. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** About 25% less memory, bit-identical.
- **When:** 11-27 13:13.

#### 228. A lazy binary heap instead of `PriorityQueue` in `SweepDist_compute`
<!-- src: 2.65 -->
- **What:** Replace the decrease-key `PriorityQueue` by a lazy-deletion binary heap.
- **Credit:** AI reviewer — listed by the AI as "your call". **Similar to:** lazy-deletion Dijkstra.
- **Outcome:** rejected — the user said SweepDist is little used. **Verdict:** minor.
- **Why:** About 2× faster, same asymptotics and distance, but on tied inputs a different optimal morphing (20 of 30 grid inputs), which would change snapshots and need its own flagged commit.
- **When:** 11-27 13:13–13:40.

#### 229. `frechet_width`: build the nearest point only when kept (Vector-only method)
<!-- src: 2.68 -->
- **What:** A `width_leash_sq` method for Vector points that computes only the nearest point's parameter (`fp_nn_param`), builds the point only when it moves forward, into one reused buffer, and drops the per-call `s_q − s_p` allocation.
- **Credit:** AI reviewer — the review agent, then the AI; the user: "So do 2." **Similar to:** lazy construction; buffer reuse.
- **Outcome:** used — 3.2.0. **Verdict:** minor.
- **Why:** At D = 1000: `frechet_width_approx` 0.48 → 0.40 ms (3 MiB → 0), `simplify_to_width` 11.8 → 10.8 ms, `simplify_to_cardin` 19.7 → 15.8 ms — about 20%, well below the agent's estimate of up to 2.5×.
- **When:** 11-27 13:27–13:45.

#### 230. Share the width code between static and Vector points
<!-- src: 2.69 -->
- **What:** The first version of the width fix refactored code shared with static points.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used then reverted — `git checkout` of `fp_geometry.jl` and `frechet_width.jl`; a separate Vector method instead. **Verdict:** harmful.
- **Why:** 17, then 21, of 300 static `Point{7}` results changed by 1 ulp: the static `@fastmath` kernels round differently even when an unchanged call is wrapped in a one-line helper. Saved as a project memory ("give Vector points their own method").
- **When:** 11-27 13:42–13:45.

#### 231. `frechet_simplify_to_cardin` reads only `.leash`
<!-- src: 2.70 -->
- **What:** Avoid building full morphings when only `.leash` is read.
- **Credit:** AI reviewer. **Similar to:** —
- **Outcome:** rejected — "not worth it now". **Verdict:** minor.
- **Why:** About 15% of one function, though most of its remaining memory.
- **When:** 11-27 13:27–13:45.

#### 232. Replace the SVD-based rank in the near-parallel branch of `fp_dist_segment_segment`
<!-- src: 2.71 -->
- **What:** The near-parallel branch uses an SVD-based `rank`, 8× slower per call, but only on parallel or grid-aligned segments.
- **Credit:** AI reviewer. **Similar to:** —
- **Outcome:** rejected. **Verdict:** useless.
- **Why:** Rarely hit, and any replacement can flip at the threshold and change results.
- **When:** 11-27 13:27.

#### 233. Reuse dot products in the segment kernel
<!-- src: 2.72 -->
- **What:** Share dot products across the segment–segment kernel's computations.
- **Credit:** AI reviewer. **Similar to:** —
- **Outcome:** rejected. **Verdict:** useless.
- **Why:** Regrouping the sums would change the bits.
- **When:** 11-27 13:27.
## D. Hilbert spaces, virtual points, kernels and the KTH experiment

### D.1 The idea and its design (11-27)

#### 234. A virtual-point interface: points without coordinates
<!-- src: 3.8 -->
- **What:** Let the library take "virtual points" with no coordinates and a minimal interface for what the algorithms need, so the Fréchet distance can be computed in infinite-dimensional spaces — if it can be done without a performance hit.
- **Credit:** user — "Would it be worth adding virtual points interface ... Then we could theoretically do Frechet distance in infinite space"; "the real question is whether this can be done without performance hit". **Similar to:** —
- **Outcome:** used — BCG branch `hilbert-space` (88f3fc3, 0513daf), released as BCG 0.7.1; FrechetDist side in part 7 (committed in bda088f, v3.4.0 unreleased). **Verdict:** good.
- **Why:** Identical compiled code for existing point types, bit-identical FrechetDist snapshots, and on KTH a 3.7–14× speed-up through caching.
- **When:** 11-27 18:08–18:09; 11-28 10:23–14:29.

#### 235. Hilbert spaces, not general metric spaces
<!-- src: 3.9 -->
- **What:** The continuous Fréchet distance needs segments (convex combinations), so the abstraction must be an inner-product space; a general metric space supports only the discrete variants.
- **Credit:** AI. **Similar to:** standard fact; kernel methods.
- **Outcome:** used — BCG `HilbertSpace`. **Verdict:** good.
- **Why:** The continuous distance is undefined in a general metric space; the oracle must come from a positive-definite kernel or results are meaningless.
- **When:** 11-27 18:09–18:16.

#### 236. Minimal interface: squared vertex distances, polarization anchored at a nearby vertex
<!-- src: 3.10 -->
- **What:** The only primitive is `dist_sq(i, j)` on input vertices; inner products follow by polarization, ⟨a−c, b−c⟩ = (d²(a,c) + d²(b,c) − d²(a,b))/2, anchored at a nearby vertex to limit cancellation.
- **Credit:** AI. **Similar to:** polarization identity; multidimensional scaling.
- **Outcome:** used — BCG `inner_diff`, the oracle interface. **Verdict:** good.
- **Why:** Admits kernels with infinite-dimensional feature spaces; anchoring reduces the cancellation of |a|² + |b|² − 2⟨a,b⟩.
- **When:** 11-27 18:09.

#### 237. Kernel feature spaces as the target (Gaussian, L^2 functions, MMD)
<!-- src: 3.11 -->
- **What:** Gaussian kernels (distance² 2 − 2k(x,y)), curves of functions under L², or curves of distributions under MMD as the infinite-dimensional spaces; `expm1` for accurate Gaussian distances.
- **Credit:** AI. **Similar to:** kernel methods; MMD.
- **Outcome:** used — the Gaussian kernel with `expm1` on KTH frames (part 7). **Verdict:** minor.
- **Why:** Gives "infinite space" a practical meaning.
- **When:** 11-27 18:09.

#### 238. Discrete variants over any metric oracle
<!-- src: 3.12 -->
- **What:** `frechet_d_compute`, `frechet_d_r_compute` and `DTW_d_compute` use only vertex distances, so they could work in any metric space through an oracle.
- **Credit:** AI. **Similar to:** discrete Fréchet / DTW.
- **Outcome:** pending — in the staged plans; v3.4.0 ports only the decider, bisection and exact distance. **Verdict:** minor.
- **Why:** Cheap to support.
- **When:** 11-27 18:09–19:06.

#### 239. Inventory of coordinate-dependent code
<!-- src: 3.13 -->
- **What:** All geometry goes through about ten `fp_*` primitives; coordinates are read directly only in `morphing_prm.jl`, `DistFunc.jl`, `validate.jl`, the LAPACK segment–segment distance, the palette hierarchy and I/O.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — as the basis of the design, later found incomplete by the AI reviewer. **Verdict:** minor.
- **Why:** Suggested a mostly mechanical rewrite; the reviewer found many more coordinate uses (NaN checks, `maximum(abs, ·)` noise scales, validation, `free_interval`, `exact_dist_sq`, `fp_nn_param`, `==` on points).
- **When:** 11-27 18:09; 19:06.

#### 240. Background survey of FrechetDist's coordinate assumptions
<!-- src: 3.82 -->
- **What:** A background agent surveys FrechetDist outside the `fp_*` primitives for coordinate access, point arithmetic, restrictive type bounds and cross-segment combinations, and which exports are easy or hard to support.
- **Credit:** AI. **Similar to:** the reviewer's B4 findings.
- **Outcome:** pending — no result recorded; the part-7 port plan covered the same ground for the decider and exact functions. **Verdict:** unknown.
- **Why:** Needed before FrechetDist VPoint support.
- **When:** 11-27 19:47–19:48.

#### 241. Segment–segment distance from a 2×2 Gram system
<!-- src: 3.14 -->
- **What:** Replace the LAPACK segment–segment distance by a 2×2 Gram system of inner products, so it works for virtual points.
- **Credit:** AI. **Similar to:** closest points of two segments.
- **Outcome:** pending — not needed by what v3.4.0 ports; BCG's local frame offers another route. **Verdict:** unknown.
- **Why:** The LAPACK version reads coordinates.
- **When:** 11-27 18:09–18:18.

#### 242. Tabulate vertex distances so primitives cost O(1)
<!-- src: 3.15 -->
- **What:** With vertex distances tabulated, each virtual primitive is a few lookups; tabulation costs (n+m)² oracle calls (about 155 MB for the 2205-vertex hydraulic curves).
- **Credit:** AI. **Similar to:** what ExactTables does internally.
- **Outcome:** used — in the cache design. **Verdict:** good.
- **Why:** The high-dimensional speed-up; the memory cost was noted.
- **When:** 11-27 18:09.

#### 243. Created points as (a, b, t) on a segment of two input vertices
<!-- src: 3.16 -->
- **What:** Every point the algorithms create lies on a segment between two input vertices, so store it as (a, b, t) = (1−t)a + tb: 24 bytes instead of d floats.
- **Credit:** AI — first "a short list of coefficients over input vertices", then (a, b, t) after reading the code. **Similar to:** —
- **Outcome:** used — BCG `VPoint`. **Verdict:** good.
- **Why:** Keeps every primitive to at most 4 input vertices; 24 bytes against 150 KB at d = 19200. The reviewer showed the invariant fails for event polygons and simplify-after-refine (see the re-basing constructor).
- **When:** 11-27 18:09–18:18.

#### 244. Staged plan: the exact algorithm from a distance oracle first
<!-- src: 3.17 -->
- **What:** Stage 1: build ExactTables from a distance oracle (about 50 lines, existing paths untouched); stage 2: the discrete variants; stage 3: virtual points for `frechet_c_compute` and morphings, only if 1–2 prove useful.
- **Credit:** AI. **Similar to:** the reviewer's later "slice 1 / slice 2".
- **Outcome:** used then reverted — superseded: the user pushed for a full kernel-level design, and the BCG layer was built in full. **Verdict:** minor.
- **Why:** A cheap first test of the idea.
- **When:** 11-27 18:09–18:14.

#### 245. Exact tables from distances only (law of cosines and Kahan's triangle area)
<!-- src: 3.18 3.25 -->
- **What:** Spike (`kernel_spike.jl`) building ExactTables from the n·m vertex distances and the squared segment lengths only: t0 by the law of cosines, height by Kahan's stable Heron formula; as an implementation choice of the Euclidean kernel, to be committed separately and flagged because the bits change.
- **Credit:** AI. **Similar to:** Kahan's triangle-area formula; the current `line_params`.
- **Outcome:** pending — the spike was measured; switching the Euclidean path to it was never done. **Verdict:** good.
- **Why:** 4–5× faster even on Euclidean curves (traffic ℝ⁹⁶³, 91 pairs: 6.6 → 1.7 s; video ℝ¹⁹²⁰⁰, 66 pairs: 40.4 → 8.5 s, one thread), largest relative difference 2.4e-15 / 5.5e-14, 0 fallbacks; coordinates read once per vertex pair instead of about 5 times; not bit-identical.
- **When:** 11-27 18:14–18:21.

#### 246. Vertex–segment geometry from three distances
<!-- src: 3.19 -->
- **What:** Answering the objection that the exact algorithm needs point–segment distances: q, a, b span a plane, so t0 = (|qa|² + L² − |qb|²)/(2L²), h = 2·Area/L, and the distance to any point of the segment is √(h² + (t−t0)²L²); monotonicity values need only each vertex's (t0, h²).
- **Credit:** AI — prompted by the user's "That sounds wrong for frechet_c_compute_exact - it requires the distance of a point from a segment...". **Similar to:** law of cosines; the existing `line_params`.
- **Outcome:** used — BCG `line_params` for three input vertices, via Kahan. **Verdict:** good.
- **Why:** Agreement to 5.5e-14 on all 157 pairs.
- **When:** 11-27 18:16.

#### 247. Distances between created points by the zero-sum identity
<!-- src: 3.20 -->
- **What:** For x on ab at t and y on cd at s, |Σλᵢpᵢ|² = −½ΣᵢΣⱼλᵢλⱼ|pᵢ−pⱼ|² (λ summing to 0) gives |x−y|² from the 6 distances among a, b, c, d; a convex combination of two points on one segment stays (a, b, t′).
- **Credit:** AI — answering the user's "But the refinement requires creating new points on segments, right?" **Similar to:** the identity for affine combinations (Cayley–Menger style).
- **Outcome:** used — BCG `dist_sq` for `VPoint` (an unmerged 4-vertex formula). **Verdict:** good.
- **Why:** O(1) lookups instead of O(d); duplicate vertices need no merging.
- **When:** 11-27 18:18.

#### 248. All (n+m)^2 distances are needed, for shortcuts
<!-- src: 3.21 -->
- **What:** Simplification shortcuts join non-consecutive vertices of one curve, so `frechet_c_compute` on virtual points needs within-curve distances too.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — global vertex numbering in one space covers both. **Verdict:** minor.
- **Why:** Required for a correct oracle/cache design.
- **When:** 11-27 18:18.

#### 249. Precision of distances computed from distances
<!-- src: 3.22 -->
- **What:** The identity cancels when x and y are close relative to the vertex distances: error ≈ ε·D²/|x−y|² (curves 10⁻³ apart with unit edges lose about 6 digits); fine at 10⁻⁵, a problem at 10⁻⁹; proposed remedy: anchor at the nearest vertex; claim that the exact algorithm avoids it.
- **Credit:** AI — corrected by the AI reviewer. **Similar to:** cancellation analysis.
- **Outcome:** used then reverted — the reviewer measured that Kahan's formula follows ε·D²/δ too (only 2–3× better than polarization), with a true zero floor √ε·D ≈ 1e-8·D; "anchor nearest the query" was dropped. **Verdict:** minor.
- **Why:** BigFloat test in ℝ⁵⁰: δ = 1e-3 Kahan 5.1e-14 vs polarization 9.7e-14; δ = 1e-6 5.4e-11 vs 1.6e-10; δ = 1e-9 8.8e-9 vs 1.4e-8; δ = 0 1.05e-8 vs 1.5e-8. The earlier 5.5e-14 agreement was on well-separated data. (It mattered later: see exact distance on virtual curves.)
- **When:** 11-27 18:09–19:06.

#### 250. Hilbert logic in the kernel layer; algorithms never know what a point is
<!-- src: 3.23 -->
- **What:** All Hilbert-specific logic lives in the primitive layer: a Euclidean kernel creates real points and computes from coordinates as now; a Hilbert kernel creates virtual (a, b, t) points; algorithm code is unchanged.
- **Credit:** user — "This should all be done in the kernel level, not the algorithm. For regular low dim space, it would just create the real point." **Similar to:** CGAL kernels (geometry traits).
- **Outcome:** used. **Verdict:** good.
- **Why:** Keeps the Euclidean path bit-identical and the algorithms generic.
- **When:** 11-27 18:20–18:21.

#### 251. The point type selects the kernel (dispatch), not a CGAL-style kernel argument
<!-- src: 3.24 -->
- **What:** Option 1: `fp_*` methods dispatched on the point type, a virtual point carrying a reference to its space. Option 2: an explicit kernel argument, `kdist(K, p, q)`, at every call site.
- **Credit:** AI — recommended option 1. **Similar to:** CGAL (option 2); Julia multiple dispatch.
- **Outcome:** used — option 1; option 2 rejected before trying. **Verdict:** good.
- **Why:** Option 2 would wrap the static `@fastmath` kernels, which had changed result bits earlier in the session; option 1 keeps Euclidean machine code identical, at 8 bytes per virtual point for the reference.
- **When:** 11-27 18:21–18:33.

#### 252. Aggressive pairwise distance caching in the Hilbert kernel
<!-- src: 3.26 -->
- **What:** The Hilbert kernel caches squared distances between input vertices so each oracle call (O(d) or user-defined cost) happens once.
- **Credit:** user — "Should the kernel also implement aggressive pairwise distance caching? Seems like a huge benefit... For the hilbert kernel." **Similar to:** ExactTables; the SweepDist memo tables.
- **Outcome:** used — BCG block cache. **Verdict:** good.
- **Why:** Each primitive would otherwise make about 6 oracle calls; tests confirm one oracle call per pair; on KTH it is most of the speed-up.
- **When:** 11-27 18:21–18:22.

#### 253. Cache only vertex–vertex distances, not created points
<!-- src: 3.27 -->
- **What:** Do not cache distances between created points: 20–25 flops on cached values beat any hash lookup, and created points are short-lived.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** A created-point cache would mostly miss.
- **When:** 11-27 18:22–18:33.

#### 254. Dense NaN matrix between curves, sparse cache within curves
<!-- src: 3.28 -->
- **What:** Between-curve distances in a dense n×m matrix (NaN = not computed, filled up front and threaded for the exact algorithm); within-curve distances in a per-curve hash map or triangle; per-curve caches reused across pairs.
- **Credit:** AI. **Similar to:** the SweepDist memo tables.
- **Outcome:** rejected — superseded by one space with global numbering and lazily allocated blocks. **Verdict:** minor.
- **Why:** —
- **When:** 11-27 18:22.

#### 255. A memory budget for the cache
<!-- src: 3.29 -->
- **What:** A dense n×m block is 39 MB for hydraulic pairs but 80 GB for two 100k-vertex curves: above a budget the cache stops storing and computes directly (no eviction); the reviewer added `empty!` / per-pair release and counting uncached calls, and warned that a 25%-of-RAM default per space adds up.
- **Credit:** AI — refined by the AI reviewer. **Similar to:** the `check_quadratic_size` guard.
- **Outcome:** used — optional `max_bytes`, `empty!`; eviction deferred. **Verdict:** minor.
- **Why:** Prevents blow-up; all-pairs runs otherwise fill the budget with dead P×Q blocks.
- **When:** 11-27 18:22–19:06.

#### 256. Thread safety of a shared cache
<!-- src: 3.30 -->
- **What:** The AI first proposed per-thread caches or fill-then-read-only, then relaxed atomics with a lock only on block allocation. The reviewer: Julia 1.10 has no supported release/acquire for `Vector{Matrix}` slots, so use `mutable struct Slot; @atomic blk; end` with double-checked locked allocation (`:release` / `:acquire`) and entries via `unsafe_load` / `unsafe_store!` `:monotonic` under `GC.@preserve`.
- **Credit:** AI reviewer — the adopted design; the AI raised the issue. **Similar to:** double-checked locking.
- **Outcome:** used — `HSSlot`, `vdist2`, `@noinline vdist2_new_block` with a lock. **Verdict:** good.
- **Why:** A plain `dir[k] = blk` gives no ordering on AArch64 and readers could see uninitialized memory; the threads test passes.
- **When:** 11-27 18:22–19:06.

#### 257. Unify the algorithms' own caches into the kernel cache
<!-- src: 3.31 -->
- **What:** ExactTables and the `SweepDist_lb_compute` memo tables would become one cache inside the kernel.
- **Credit:** AI. **Similar to:** the existing memo tables.
- **Outcome:** pending — not pursued in the first version. **Verdict:** unknown.
- **Why:** —
- **When:** 11-27 18:22; 19:06.

#### 258. Drop the `fill_dist!` bulk fill
<!-- src: 3.67 -->
- **What:** Remove a planned `fill_dist!` that would have put Hilbert-specific logic into FrechetDist's algorithm.
- **Credit:** AI reviewer. **Similar to:** the threaded fill in `exact_tables`.
- **Outcome:** used — dropped. **Verdict:** good.
- **Why:** `exact_tables` already computes all P×Q distances under `Threads.@threads`; the values would be held twice.
- **When:** 11-27 19:06.

#### 259. Put the cache in the existing context objects
<!-- src: 3.39 -->
- **What:** Use the library's context mechanism (`FRContext`, `FEVERContext`, `SDContext`) to hold the cache.
- **Credit:** user — "The natural thing would be to have a context containing the cache but that is a bit clunky (but the library already have a context mechanism...)". **Similar to:** the existing contexts.
- **Outcome:** rejected. **Verdict:** useless.
- **Why:** `fp_dist(P[i], Q[j])` cannot see a context, so call sites would change (risking bits); much code has no context; contexts live for one call while the cache's value comes from reuse across calls and pairs.
- **When:** 11-27 18:32–18:33.

#### 260. A dataset-level `HilbertSpace` with global vertex numbering
<!-- src: 3.40 -->
- **What:** `HilbertSpace{F}` holding the oracle and the cache, created once per dataset; `VPoint{S}` = (space, a, b, t); vertices numbered globally across all curves so each distance is computed once per dataset; curves built from index ranges.
- **Credit:** AI. **Similar to:** a context at the data level.
- **Outcome:** used — BCG `HilbertSpace`, `vcurve`. **Verdict:** good.
- **Why:** The cache is reused across calls and pairs; results do not depend on thread order because the oracle is deterministic and keys are normalized.
- **When:** 11-27 18:33.

#### 261. Lazily allocated 256×256 cache blocks with a NaN sentinel
<!-- src: 3.41 -->
- **What:** The cache is dense 256×256 Float64 blocks allocated on first touch, NaN = not computed; the exact algorithm fills whole blocks, `frechet_c_compute` touches a band; miss-only counters.
- **Credit:** AI — the reviewer noted that scattered `vcurve` indices allocate a 512 KB block per touched pair. **Similar to:** blocked sparse matrices.
- **Outcome:** used — `HSCache`, `hs_slot_index`, `cache_stats`. **Verdict:** good.
- **Why:** Memory grows only where used; allocation-free lookups tested.
- **When:** 11-27 18:33–19:06.

#### 262. Count only misses
<!-- src: 3.42 -->
- **What:** A hit counter is a shared write on every lookup and hurts thread scaling; count only oracle calls on the slow path.
- **Credit:** AI reviewer. **Similar to:** contention avoidance.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Keeps the fast path at one directory load, one entry load, one compare.
- **When:** 11-27 19:06.

#### 263. First step: loosen the bounds, add an empty `VPoint`, and prove there is no performance hit
<!-- src: 3.43 3.70 -->
- **What:** Before building anything, loosen the `PT<:AbstractVector{T}` bounds and add an empty `VPoint`, then show zero snapshot differences and identical machine code: dump `code_llvm(debuginfo = :none)` for 19 hot paths (2D, 3D, Vector) before and after, normalizing `_\d+`, `#\d+` and long addresses (`llvm_dump.jl`, `llvm_cmp.rb`).
- **Credit:** AI — `code_llvm` over `code_native` was the reviewer's suggestion. **Similar to:** regression gating.
- **Outcome:** used. **Verdict:** good.
- **Why:** The "costs nothing" claim needed proof (e.g. `eltype(::AbsPntSeq{D,T}) = Point{D,T}` could matter): the 19 hot paths compile identically after the first commit and after the full change; 1534 snapshot entries bit-identical; FrechetDist tests pass against the branch.
- **When:** 11-27 18:33–19:18.

#### 264. Put `HilbertSpace` and `VPoint` into BasicCompGeometry
<!-- src: 3.44 -->
- **What:** Implement the space and virtual points in BCG, with `HilbertSpace <: AbsFMS` (BCG's finite metric space) so its greedy permutation, k-center, Hausdorff etc. work on kernel data.
- **Credit:** user — "Would it make sense to add this space idea and vpoint to the BasicCompGeometry package? Seems like a cleaner design." **Similar to:** BCG `MetricSpace.jl` `AbsFMS`.
- **Outcome:** used — branch `hilbert-space`, 88f3fc3. **Verdict:** good.
- **Why:** Cleaner and reusable; greedy permutation tested on it.
- **When:** 11-27 18:37–18:38.

#### 265. Avoid the word "kernel" in BCG names
<!-- src: 3.45 -->
- **What:** BCG already uses "kernel" in the CGAL sense (`AbstractKernel`, `FloatingKernel`, `ExactKernel`), so the types are `HilbertSpace` / `VPoint`, the user function is a "kernel function" or "Gram oracle", and nothing subtypes `AbstractKernel`.
- **Credit:** AI. **Similar to:** CGAL kernel terminology.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Avoids confusion.
- **When:** 11-27 18:38.

#### 266. Coordinate-only BCG functions keep their bounds; a limited audit
<!-- src: 3.46 -->
- **What:** After loosening `GPntSeq`, coordinate-assuming functions (bounding boxes, transforms, drawing, ReadWrite, PntSeqHierarchy) keep their own bound so VPoint curves get a clear `MethodError`; the reviewer limited the audit to a test that every exported `AbsPntSeq` function works or throws `MethodError` / `ArgumentError`.
- **Credit:** AI — scoped down by the AI reviewer. **Similar to:** —
- **Outcome:** used — VPoint-specific methods added; the full audit deferred. **Verdict:** minor.
- **Why:** `simplify`, `at`, `sample_uniformly`, `Matrix` already failed for `AnyDim` Vector curves, so the issue is not VPoint-specific.
- **When:** 11-27 18:38; 19:06.

#### 267. A local Euclidean frame for virtual-point geometry
<!-- src: 3.49 -->
- **What:** Each operation places the few input vertices involved in a small Euclidean space using only their cached distances, then runs existing Euclidean code. Plan: up to 8 vertices with K buckets and pivoted Cholesky; the reviewer: K buckets are not type stable and K = 3 suffices for closed flows — use a zero-padded `Point{3}`, canonical vertex order, explicit tetrahedron placement, clamped last height. Implemented `local_frame` for at most 4 distinct vertices via a pivoted 3×3 Cholesky.
- **Credit:** AI — revised by the AI reviewer. **Similar to:** classical MDS; Cholesky of a Gram matrix.
- **Outcome:** used — BCG `local_frame`, `frame_coords`, `pivoted_cholesky3`; K = 7 and generic Cholesky deferred. **Verdict:** good.
- **Why:** Frame isometry tests pass in ℝ², ℝ⁵, ℝ⁵⁰; FrechetDist could reuse its static kernels unchanged.
- **When:** 11-27 18:49–19:13.

#### 268. Inner products of differences as the alternative to the frame
<!-- src: 3.50 -->
- **What:** Every kernel is a function of ⟨x−y, z−w⟩ = −½ΣγᵢδⱼD²ᵢⱼ, which needs no square roots, clamping or pivoting and works for any number of vertices; the cost is rewriting the kernels over inner products.
- **Credit:** AI reviewer — unmeasured alternative. **Similar to:** the zero-sum identity.
- **Outcome:** used — partly: `inner_diff`, `VDiff`, `dot` in BCG; the frame was chosen for the kernels. **Verdict:** unknown.
- **Why:** The frame lets FrechetDist reuse its static kernels.
- **When:** 11-27 19:06.

#### 269. Segments between any two input points
<!-- src: 3.51 -->
- **What:** `VPoint(a, b, t)` allows any pair a, b, consecutive or not, so simplification shortcuts are covered.
- **Credit:** user — "A segment is just formed by any two input points, right?" **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** Needed by the simplification inside `frechet_c_compute`.
- **When:** 11-27 18:52–18:55.

#### 270. Derived vertices via Stewart's theorem
<!-- src: 3.52 -->
- **What:** When a combination needs more than 2 input points, append a derived vertex w = (1−t)u + tv to the space, with distances by Stewart's theorem |w−x|² = (1−t)|u−x|² + t|v−x|² − t(1−t)|u−v|², cached, depth recorded.
- **Credit:** AI. **Similar to:** Stewart's theorem.
- **Outcome:** rejected — the user: "I dont think the algorithm needs higher level points. If it is needed in the future BCG can add it."; the reviewer: it makes the space mutable and growing under threads. **Verdict:** unknown.
- **Why:** Costs a lock on append, memory, and precision with depth.
- **When:** 11-27 18:53–19:06.

#### 271. Up to 4 vertices per virtual point
<!-- src: 3.53 -->
- **What:** Let a point hold up to 4 input points to cover shortcuts between refined points.
- **Credit:** AI — as an option. **Similar to:** —
- **Outcome:** rejected. **Verdict:** useless.
- **Why:** It breaks one level deeper; the reviewer showed a 4-vertex VPoint is not closed either (simplify-then-refine repeats the growth).
- **When:** 11-27 18:53; 19:06.

#### 272. Throw `ArgumentError` when combining points from different segments
<!-- src: 3.54 -->
- **What:** `convex_comb` of points on different input pairs throws a clear `ArgumentError` naming the re-basing constructor.
- **Credit:** user — the AI followed the user's decision; the reviewer agreed ("throw in v1"). **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** Fails loudly rather than wrongly.
- **When:** 11-27 18:55–19:22.

#### 273. A `VPoint` holds a reference to its space
<!-- src: 3.55 -->
- **What:** Each `VPoint` carries a pointer to its `HilbertSpace`, not an id.
- **Credit:** user — "It must hold reference for the space for efficiency"; the AI agreed but gave genericity as the reason; the reviewer: a global registry would add lifetime and thread problems. **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** Algorithms need no space argument; the cost is one GC-traced pointer per element and an `===` check.
- **When:** 11-27 18:52–19:06.

#### 274. No separate dimension marker for virtual curves
<!-- src: 3.56 -->
- **What:** Curves of `VPoint`s use `AnyDim`; `dim` throws; dispatch on the point type separates kinds; FrechetDist's `check_curves` needs a VPoint method comparing spaces.
- **Credit:** user — "That should not be necessary, right"; the AI and the reviewer agreed. **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** BCG has no method keyed on `AnyDim` outside `PntSeqs.jl`.
- **When:** 11-27 18:52–19:06.

#### 275. Virtual-point geometry in BCG; FrechetDist writes its own `fp_*` methods
<!-- src: 3.57 -->
- **What:** BCG owns everything derived from distances (`dist`, `dist_sq`, `convex_comb`, `line_params`, the frame, scale, validity); FrechetDist writes its own `fp_*` VPoint methods running its static kernels on BCG's `local_frame`, because its primitives differ on purpose (exact endpoints, zero threshold, rank test, return conventions).
- **Credit:** user — "BCG - it is a general useful feature"; the hybrid is the AI reviewer's refinement. **Similar to:** —
- **Outcome:** used — the BCG part; FrechetDist ported only what the decider and exact functions need (part 7). **Verdict:** good.
- **Why:** Delegating to BCG-named functions would give VPoint curves different semantics from coordinate curves.
- **When:** 11-27 18:52; 19:06.

#### 276. Avoid creating the point in width-style walks
<!-- src: 3.58 -->
- **What:** Where an algorithm creates a point on a shortcut between refined points only to compute one distance, compute the distance without creating the point.
- **Credit:** AI. **Similar to:** —
- **Outcome:** pending. **Verdict:** unknown.
- **Why:** The cheapest fix for simplify-after-refine paths.
- **When:** 11-27 18:56.

#### 277. Provenance tagging to find where points of different segments are combined
<!-- src: 3.59 -->
- **What:** Tag each input vertex with its own coordinate and read the support of produced points, with backtracking curves to trigger refinement (`review/provenance*.jl`).
- **Credit:** AI reviewer. **Similar to:** the AI's `straddle.jl`, which counts corner-cutting steps similarly.
- **Outcome:** used — in the review. **Verdict:** good.
- **Why:** Found counterexamples to the (a, b, t) closure: event polygons (support 3) and simplify-after-refine (support 3–4).
- **When:** 11-27 19:06.

#### 278. `is_vertex_curve` and a re-basing constructor `HilbertSpace(pts::Vector{VPoint})`
<!-- src: 3.60 -->
- **What:** State the true closure invariant; check `is_vertex_curve(P)` in simplifiers; a re-basing constructor makes given virtual points the input vertices of a new space whose distances go through the old one.
- **Credit:** AI reviewer. **Similar to:** —
- **Outcome:** used — BCG `is_vertex_curve`, `HSRebased`. **Verdict:** good.
- **Why:** Handles simplify-after-refine without deeper points.
- **When:** 11-27 19:06–19:28.

#### 279. `HilbertSpace` as a mutable struct with const fields; `deepcopy` returns itself
<!-- src: 3.61 -->
- **What:** Make `HilbertSpace` a `mutable struct` with `const` fields and define `Base.deepcopy_internal(S::HilbertSpace, ::IdDict) = S`.
- **Credit:** AI reviewer. **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** An immutable space made `sizeof(VPoint)` 48 instead of 24 and `===` compare values; `deepcopy` (used in `SweepDist.jl`) would copy the whole cache into a foreign space.
- **When:** 11-27 19:06–19:07.

#### 280. The oracle must be pure and thread safe; validate its output
<!-- src: 3.62 -->
- **What:** Document the oracle contract; `oracle_dist2` checks for finite non-negative values; the kernel constructor clamps k(x,x) + k(y,y) − 2k(x,y) at 0.
- **Credit:** AI reviewer. **Similar to:** —
- **Outcome:** used — `HSKernel` clamped, bad-oracle test. **Verdict:** minor.
- **Why:** Rounding makes kernel distances negative for near-identical points.
- **When:** 11-27 19:06–19:28.

#### 281. Missing operations: lazy difference `VDiff`, `vscale`, `isfinite` on `VPoint`
<!-- src: 3.63 -->
- **What:** FrechetDist also uses point differences, `maximum(abs, ·)` noise scales, `isnan` / `isfinite`, validation via coordinates, `free_interval`, `exact_dist_sq`, `fp_nn_param`, `==` on points and `morphing_prm` point handling; add a lazy `VDiff` accepted by `dot`, `vscale`, `isfinite` / `isnan`, `same_space`.
- **Credit:** AI reviewer. **Similar to:** —
- **Outcome:** used — the BCG side; FrechetDist-side methods only where the v3.4.0 port needed them. **Verdict:** good.
- **Why:** Loosening `PT<:AbstractVector{T}` to `PT` is not mechanical: unbound type parameters fail Aqua.
- **When:** 11-27 19:06.

#### 282. A zero threshold for VPoint kernels relative to ε·D^2
<!-- src: 3.64 -->
- **What:** Give the VPoint kernels their own zero threshold of order ε·D², since `FP_ZERO_SQ = (16ε)²` will not fire on values with a √ε·D floor; test at δ/D ∈ {1e-3, 1e-6, 0}.
- **Credit:** AI reviewer. **Similar to:** `FP_ZERO_SQ`.
- **Outcome:** pending — tests added in BCG; the FrechetDist threshold was not added (the port used a triangle-inequality guard and decider bisection instead). **Verdict:** unknown.
- **Why:** The precision floor measured by the reviewer.
- **When:** 11-27 19:06, 19:44.

#### 283. A union bound with `AbsVirtualPoint` instead of dropping the bound
<!-- src: 3.65 -->
- **What:** `abstract type AbsVirtualPoint end` and `P<:Union{AbstractVector{T},AbsVirtualPoint}` in `GPntSeq`, plus VPoint-specific `check_point_lengths`, `push!`, `push_distinct!`, `split_edges`, `dim`.
- **Credit:** AI reviewer. **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** Dropping the bound entirely would lose the T check (e.g. `GPntSeq{2,Float64,Vector{Int}}`).
- **When:** 11-27 19:06–19:08.

#### 284. `VPoint <: AbstractVector{Float64}` with a throwing `size`
<!-- src: 3.66 -->
- **What:** Make `VPoint` an `AbstractVector` whose `size` throws, needing no signature changes in BCG or FrechetDist's ~150 methods.
- **Credit:** AI reviewer — listed as an option to reject consciously. **Similar to:** —
- **Outcome:** rejected. **Verdict:** harmful.
- **Why:** Unhandled paths would fail at run time inside `size` instead of with a clear `MethodError`.
- **When:** 11-27 19:06.

#### 285. A canonical `VPoint` (a < b), with `==` and `hash`
<!-- src: 3.68 -->
- **What:** (a, b, t) and (b, a, 1−t) are the same point: canonicalize to a < b, an input vertex as a == b, t == 0; define `==` and `hash`.
- **Credit:** AI reviewer. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** `==` on points is used in `frechet_c.jl`.
- **When:** 11-27 19:06.

#### 286. Staged slices: exact first, then morphings
<!-- src: 3.69 -->
- **What:** Slice 1: mutable space, atomic cache, VPoint, dist / line_params, union-bounded GPntSeq → FrechetDist exact, decider, discrete, DTW. Slice 2: on-edge VPoints, convex_comb, frame, lazy difference → VE, refinement, `frechet_c_*`, SweepDist. Deferred: K = 7, `fill_dist!`, hit statistics, eviction, full audit, Gram-matrix constructor.
- **Credit:** AI reviewer. **Similar to:** the AI's staged plan.
- **Outcome:** used — partly: BCG implemented slice 1 and much of slice 2's BCG parts; FrechetDist v3.4.0 ported the decider, bisection and exact distance. **Verdict:** minor.
- **Why:** The scope was about twice what a first version needs.
- **When:** 11-27 19:06.

#### 287. Specialize varargs and avoid an `MVector` merge for allocation-free primitives
<!-- src: 3.71 -->
- **What:** `local_frame` allocated 640 bytes because Julia does not specialize plain varargs — fixed with `Vararg{VPoint,N} where {N}`; `dist` allocated 80 bytes from an `MVector` merge — replaced by the unmerged 4-vertex formula; immutable `SVector` / `SMatrix` via `Base.setindex`.
- **Credit:** AI. **Similar to:** Julia performance practice.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Zero allocations in tests and `alloc_check`.
- **When:** 11-27 19:15–19:16.

#### 288. `is_generator` predicate in BCG
<!-- src: 3.78 -->
- **What:** `is_generator(x)` (via `BasicCompGeometry.Extras`) is true when x is an input point of its space; it replaces the internal `is_input`; `is_derived` was offered if the direction was wrong.
- **Credit:** user — the name follows the user's wording; implemented by the AI. **Similar to:** —
- **Outcome:** used — BCG 0513daf. **Verdict:** minor.
- **Why:** Gate passed; later used by FrechetDist's same-space checks.
- **When:** 11-27 19:33–19:41.

#### 289. Hilbert space with a coordinate oracle, to speed up high-dimensional Euclidean curves
<!-- src: 3.32 7.45 -->
- **What:** For Euclidean curves in very high dimension, use a Hilbert space whose oracle computes distances from coordinates, so each distance is computed once and every later primitive is O(1).
- **Credit:** AI. **Similar to:** the distance-only exact spike.
- **Outcome:** used — on KTH: Fréchet through the cached space with the plain Euclidean metric. **Verdict:** good.
- **Why:** The same predictions (28 of 39) in half the time (7.3 s vs 14.7 s at D = 1200); full validation 146 s against 289 s with identical predictions on all 768 queries. (Low dimension would lose: computing in ℝ² is cheaper than a lookup.)
- **When:** 11-27 18:22–18:33; 11-28 11:32, 13:34.

### D.2 A morphing invariant found on the way: events at vertices

#### 290. Corner-cutting morphing steps: insert each skipped vertex as an event
<!-- src: 3.74 -->
- **What:** `frechet_c_compute` morphings had consecutive events on different edges with no vertex event between them (3535 over 200 random pairs; 1559 on the benchmark set), so chords cut corners in `Morphing_as_polygons`, `polygons_get_loc_at_time`, `morphing_profile` and `Morphing_SweepDist_price`; fix by inserting each skipped vertex as an event paired with a monotone closest point.
- **Credit:** AI — the user approved ("yes. this is the right fix."), then constrained it ("It should not dramatically change the morphing size."). **Similar to:** —
- **Outcome:** rejected — after investigation, in favour of snapping. **Verdict:** useless.
- **Why:** The steps were rounding / labelling artifacts; inserting events would have grown morphings.
- **When:** 11-27 19:21–19:28.

#### 291. Leash check of the skipped vertices
<!-- src: 3.75 -->
- **What:** Check that in every corner-cutting step the skipped vertex lies within the reported leash of the other curve's segment.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — as an evaluation. **Verdict:** minor.
- **Why:** Worst excess 1.6e-14 (rounding), so `m.leash` was valid.
- **When:** 11-27 19:22.

#### 292. Snap morphing events to vertices
<!-- src: 3.76 -->
- **What:** In `src/morphing_prm.jl`, `get_point` snaps a position within `4·length(lens)·eps(lens[end])` of a vertex's arc length to that vertex; `curve_event` maps t = 1.0 on edge idx to a vertex event at idx+1.
- **Credit:** AI — the user: "That was a bug I think". **Similar to:** —
- **Outcome:** used — commit 9766fbb, flagged as a numerical change. **Verdict:** good.
- **Why:** 1555 cases were events within 2.1e-14 of a vertex placed a few ulps into the next edge, 4 were "edge i, t = 1"; after the fix, 0 corner-cutting steps and unchanged morphing sizes; 47 of 1534 snapshot entries change at rounding level (1094 events relabelled, points move ≤ 3e-14, sweep prices about 4e-12, one leash 1.7e-16).
- **When:** 11-27 19:28–19:47.

#### 293. Regression test for corner-cutting, verified to fail without the fix
<!-- src: 3.77 -->
- **What:** `test/test_morphing_events.jl` asserts no corner-cutting steps; confirmed to fail on three of four functions without the fix.
- **Credit:** AI. **Similar to:** regression testing; the `straddle.jl` tool.
- **Outcome:** used — 9766fbb. **Verdict:** good.
- **Why:** Guards the morphing invariant that virtual points need.
- **When:** 11-27 19:31–19:41.
### D.3 FrechetDist on Hilbert curves (v3.4.0, unreleased)

#### 294. Sausage trees on Hilbert-space points
<!-- src: 7.30 -->
- **What:** Implement the decider's sausage tree over BCG's `HilbertSpace` / `VPoint`, so FrechetDist can handle truly high-dimensional (kernel) curves: `frechet_c_decide_exact`, `frechet_c_compute_bisect` and `frechet_c_compute_exact` take virtual curves (`src/frechet_hilbert.jl`).
- **Credit:** user — "The idea was to implement the sausage tree using the hilbert space so that frechetdist can use truly high dimensional data". **Similar to:** the earlier `kernel_spike.jl` / BCG plan; the sausage tree.
- **Outcome:** used — committed in bda088f; changelog v3.4.0 "not yet released". **Verdict:** good.
- **Why:** Coordinate paths unchanged (bit-identical, same speed); the Hilbert version is 3.7–14× faster on KTH pairs (mostly from caching each distance once).
- **When:** 11-28 10:23–13:34.

#### 295. Port plan for virtual curves
<!-- src: 7.32 -->
- **What:** Widen `PT<:AbstractVector` signatures to accept VPoint; add VPoint methods of `fp_dist_sq`, `fp_dist`, `exact_dist_sq`; recompute sausage radii from distances with rounding margins; replace the bounding box and `box_far_sq` by a ball bound; skip the width pass; audit the filters; then bisection and exact distance.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — largely as planned, after the user first redirected to finding data. **Verdict:** good.
- **Why:** —
- **When:** 11-28 10:24.

#### 296. Count oracle calls as the cost
<!-- src: 7.33 -->
- **What:** With a kernel, a distance can cost far more than arithmetic, so report oracle calls (frame distances) per n·m, not only time (`hilbert_timing.jl`).
- **Credit:** AI. **Similar to:** oracle-complexity analysis.
- **Outcome:** used. **Verdict:** good.
- **Why:** About 0.32–0.56 n·m frame distances computed (smoke run about 1.02 n·m).
- **When:** 11-28 10:24–13:02.

#### 297. Force sausage trees on virtual curves by dispatch (`HILBERT_DIM`)
<!-- src: 7.56 -->
- **What:** `box_dim(::AbstractVector{<:VPoint}) = HILBERT_DIM = typemax(Int32)`, so virtual curves always take the SausageTree path; coordinate code untouched.
- **Credit:** AI. **Similar to:** Julia dispatch.
- **Outcome:** used. **Verdict:** good.
- **Why:** Zero cost on coordinates (an inlined identity).
- **When:** 11-28 12:39 (summary).

#### 298. Free intervals from squared distances (law of cosines and Kahan)
<!-- src: 7.58 -->
- **What:** For VPoint segments, t0 = (A + L − B)/(2L) by the law of cosines and h by Kahan's triangle-area formula, each input distance computed once and cached.
- **Credit:** AI. **Similar to:** the kernel trick; Kahan's stable Heron formula; BCG's `line_params`.
- **Outcome:** used — then guarded (next entries); `line_from_dist_sq` and `line_params(::VPoint…)` removed. **Verdict:** good.
- **Why:** Accurate to 1.8e-15 on random curves; failed on near-duplicate segments until guarded.
- **When:** 11-28 10:23–14:29.

#### 299. Sausage radii from distances, with a margin
<!-- src: 7.59 -->
- **What:** `proj_param`, `resid` = √((1−τ)A + τB − τ(1−τ)L) and `scan_point` for VPoint segments, with `HILBERT_RADIUS_MARGIN = 2·√(SAUSAGE_MARGIN + 8eps)` scaled by max(√A, lab).
- **Credit:** AI. **Similar to:** the coordinate sausage tree.
- **Outcome:** used. **Verdict:** good.
- **Why:** A test confirms virtual radii bound coordinate radii; the upper-bound test slack was raised from 1e-5·scale to 8× margin·scale after a measured excess of up to 4×.
- **When:** 11-28 12:39–14:29.

#### 300. A ball instead of a bounding box for virtual curves
<!-- src: 7.60 -->
- **What:** `DecideCurve` for VPoint stores a ball around the first vertex (radius = largest distance from P[1]); `box_far_sq` = ((r_A + d(A₁, B₁) + r_B)(1+1e-9))².
- **Credit:** AI. **Similar to:** ball bounds in metric trees.
- **Outcome:** used. **Verdict:** good.
- **Why:** Gives bisection its upper bound without coordinates.
- **When:** 11-28 10:24–12:39.

#### 301. Width from a segment-Fréchet spine scan
<!-- src: 7.61 -->
- **What:** `spine_width` replaces the coordinate width pass (`frechet_width_approx`) for virtual curves.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** unknown.
- **Why:** Needed for `DecideCurve` with width on VPoint; not measured.
- **When:** 11-28 12:39 (summary).

#### 302. Validate the tree kind up front
<!-- src: 7.62 -->
- **What:** `checked_tree`: LazyBoxTree / BoxTree throw on VPoint curves; the check moved right after the argument checks, before the endpoint early return.
- **Credit:** AI. **Similar to:** input validation.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Short curves never built a tree, so a bad option went unchecked; on coordinates the check is an inlined identity.
- **When:** 11-28 11:23.

#### 303. Same-space check for virtual curves
<!-- src: 7.63 -->
- **What:** `check_curve(s)` and `decide_curves_match` require generators only and the same space (error: "same dimension (or space)"); `fp_dist_sq` uses `vdist2` for generators of one space.
- **Credit:** AI. **Similar to:** input validation.
- **Outcome:** used — tested ("a different space throws"). **Verdict:** minor.
- **Why:** Prevents mixing spaces.
- **When:** 11-28 12:39 (summary).

#### 304. Exact distance on virtual curves through the tables path
<!-- src: 7.57 -->
- **What:** Make `exact_bisects` false for virtual curves (it reads `length(p[1])`), so the exact distance uses the tables path.
- **Credit:** AI. **Similar to:** dispatch.
- **Outcome:** used then reverted — replaced by decider bisection. **Verdict:** harmful.
- **Why:** The tables path on VPoint was wrong by up to 8.6% on near-duplicate vertices.
- **When:** 11-28 10:47–13:34.

#### 305. Treat tiny segments as degenerate by a relative threshold
<!-- src: 7.67 -->
- **What:** For the near-duplicate bug, treat a segment length below a relative threshold of the scale as degenerate in `free_interval` / `line_params`.
- **Credit:** AI. **Similar to:** epsilon thresholds.
- **Outcome:** rejected — the lower-bound guard was used instead. **Verdict:** unknown.
- **Why:** —
- **When:** 11-28 12:39 (summary).

#### 306. Triangle-inequality lower-bound guard in `free_interval`
<!-- src: 7.68 -->
- **What:** When neither end is free and lb = (|ca| + |cb| − |ab|)/2 has lb² > r², return an empty interval; this fixes Kahan's formula returning 0 on invalid triangles.
- **Credit:** AI. **Similar to:** the triangle inequality.
- **Outcome:** used. **Verdict:** good.
- **Why:** The debug script no longer disagrees; the decider is 0 wrong on the degenerate sweeps.
- **When:** 11-28 12:40–14:29.

#### 307. Compute the three square roots once
<!-- src: 7.69 -->
- **What:** In `free_interval`, take the square roots of the three squared distances once and reuse them.
- **Credit:** AI reviewer. **Similar to:** common-subexpression elimination.
- **Outcome:** used. **Verdict:** minor.
- **Why:** A small saving.
- **When:** 11-28 12:52.

#### 308. Exact distance on virtual curves by bisecting the decider to adjacent floats
<!-- src: 7.70 -->
- **What:** On VPoint curves, `frechet_c_compute_exact` returns the smallest `Float64` the decider accepts (`decider_threshold`, about 60 decisions, geometric then arithmetic midpoints); `method = :tables` does the same with the plain sweep.
- **Credit:** AI — after an AI reviewer noted that the guard did not reach the tables path. **Similar to:** bisection on a monotone predicate.
- **Outcome:** used. **Verdict:** good.
- **Why:** Squared distances give t0 only to about ε·D²/|ab|², so listed critical values on short segments are wrong (tables path 8.6% off at spacing 1e-15); now random curves agree to 1.8e-15 and near-duplicates to about the shortest segment length (worst 8.7e-10).
- **When:** 11-28 12:47–13:34.

#### 309. Hilbert tests against coordinates and explicit feature maps
<!-- src: 7.65 -->
- **What:** `test/test_hilbert.jl`: a space of points against coordinates; a polynomial kernel against its explicit feature map in ℝ¹⁰; a Gaussian kernel against the plain sweep `decide_free_space(PointSpace, r²)`; input checks.
- **Credit:** AI — the user's goal asked for tests. **Similar to:** differential testing.
- **Outcome:** used. **Verdict:** good.
- **Why:** All pass; testsets flagged as added.
- **When:** 11-28 12:39 (summary).

#### 310. Degenerate-curves testset
<!-- src: 7.66 -->
- **What:** Collinear, grid, refined-segment and near-duplicate curves (random gaps 1e-15 to 1e-6), plus 300-vertex and 1-vertex curves; decisions at d(1 ± 1e-6) and exact distance (auto and `:tables`) within 1e-8 of coordinates.
- **Credit:** AI — an AI reviewer added the long and one-vertex cases. **Similar to:** stress testing.
- **Outcome:** used. **Verdict:** good.
- **Why:** Found a real bug (wrong "yes" on near-duplicates) and the 8.6% tables error.
- **When:** 11-28 12:36–13:30.

#### 311. A reproducible accuracy script in the repository
<!-- src: 7.71 -->
- **What:** `example_higher/hilbert_accuracy.jl` (200 random-walk pairs in ℝ², ℝ⁵, ℝ³⁰, ℝ²⁰⁰) instead of citing a scratch script for the docs' figures.
- **Credit:** AI reviewer — the figures had come from a scratch script. **Similar to:** reproducibility practice.
- **Outcome:** used. **Verdict:** good.
- **Why:** Bisection agrees to 8.4e-15; the exact distance identical on 132 of 200, within 1.8e-15.
- **When:** 11-28 12:44–14:29.

#### 312. Hilbert timing script
<!-- src: 7.72 -->
- **What:** `example_higher/hilbert_timing.jl`: all pairs of the first K curves, bisection and exact, coordinates against HilbertSpace, the cache emptied before each pair so frame distances are inside the timing.
- **Credit:** AI. **Similar to:** benchmark harness.
- **Outcome:** used. **Verdict:** good.
- **Why:** D = 1200: bisection 3.7×, exact 7.0×; D = 19200: bisection 14×, exact 8.2× (the exact column compares two different algorithms).
- **When:** 11-28 12:39–13:04.

#### 313. A stronger coordinate baseline with a precomputed distance matrix
<!-- src: 7.73 -->
- **What:** Compare the Hilbert space against coordinate curves given a precomputed distance matrix, since much of the speed-up is computing each distance once.
- **Credit:** AI — an untested caveat. **Similar to:** fair baselines.
- **Outcome:** pending. **Verdict:** unknown.
- **Why:** The coordinate baseline recomputes each 1200- or 19200-dimensional distance.
- **When:** 11-28 14:49.

#### 314. Regression check of the coordinate paths
<!-- src: 7.55 -->
- **What:** Before and after the Hilbert edits, record values and times on KTH pairs and all 8 frog sets (a fresh process per set, `-t 1`).
- **Credit:** user — the goal: "ensure no deterioration in performance for other cases"; implemented by the AI. **Similar to:** regression benchmarking.
- **Outcome:** used. **Verdict:** good.
- **Why:** Bits identical; KTH 1.365 vs 1.369 s and 18.6 vs 18.5 s; frog bisection 2.01 vs 2.02 s, exact 25.61 vs 25.50 s.
- **When:** 11-28 11:18–11:22.

#### 315. Validate the Hilbert code against the library's own coordinate path
<!-- src: 8.2 -->
- **What:** The Hilbert-space implementation was compared with FrechetDist's coordinate computation, not with external code.
- **Credit:** AI — answering the user's "on hiblert spaces what did yo ucompare the impelmentation to?" **Similar to:** self-consistency testing; `hilbert_accuracy.jl`.
- **Outcome:** used — the hilbert_accuracy step of the replication. **Verdict:** minor.
- **Why:** No external Hilbert-space Fréchet code exists; the coordinate path is the reference.
- **When:** 11-28 15:59 (summary).

### D.4 Applications and the KTH action-recognition experiment

#### 316. Literature search for the Fréchet distance in kernel / Hilbert spaces
<!-- src: 3.33 -->
- **What:** Search the web for real-data applications. Found essentially no prior Fréchet-in-RKHS work; related: Takeuchi et al.'s Fréchet kernel (SIGSPATIAL 2021, the reverse direction), Seyler et al.'s Path Similarity Analysis (PLOS CB 2015), Joshi et al.'s kernel distance for shapes, vineyards (Munch et al.; a 2025 vineyard distance).
- **Credit:** user — "search the web for interesting application of the hilbert kernel for Frechet distance on real examples". **Similar to:** the papers listed.
- **Outcome:** used — informed the choice of experiment. **Verdict:** minor.
- **Why:** Examples would be new but lack published baselines.
- **When:** 11-27 18:24–18:26.

#### 317. KTH frames under a kernel, nearest-neighbour action classification
<!-- src: 3.34 -->
- **What:** Treat each KTH frame as a distribution of (position, intensity) points compared by MMD under a Gaussian kernel instead of a 19200-pixel vector; measure 1-NN action accuracy, pixels against kernel, over all 6 actions.
- **Credit:** AI — the user accepted ("1 is already a good story for Hilbert space support"). **Similar to:** the earlier KTH pixel experiment.
- **Outcome:** used — in a changed form: part 7 compared frames by a Gaussian kernel on frame vectors (no MMD of pixel distributions). **Verdict:** minor.
- **Why:** Data already local, one clear number, an honest test; pixel vectors are sensitive to small shifts. The kernel's gain did not replicate on the test set.
- **When:** 11-27 18:26–18:32; 11-28 10:27–13:34.

#### 318. Protein transition paths (AdK, PSA) as a showcase
<!-- src: 3.35 -->
- **What:** Exact continuous Fréchet on 400 adenylate kinase DIMS/FRODA paths (about 80,000 pairs) from MDAnalysisData, checking published ensemble statistics (2.9 ± 0.1 Å between, 2.2 FRODA, 1.4 DIMS); a kernel version on internal atom distances for rotation invariance.
- **Credit:** AI. **Similar to:** Seyler et al. PSA (discrete Fréchet).
- **Outcome:** rejected — recommended as the second experiment, not chosen. **Verdict:** unknown.
- **Why:** Would give a published reference and a serious performance test.
- **When:** 11-27 18:26.

#### 319. Vineyards: curves of persistence diagrams under a diagram kernel
<!-- src: 3.36 -->
- **What:** Fréchet distance between time-varying persistence diagrams via e.g. the persistence-weighted Gaussian kernel.
- **Credit:** AI. **Similar to:** the 2025 vineyard distance; Munch et al.
- **Outcome:** rejected. **Verdict:** unknown.
- **Why:** No standard real dataset; more work to be convincing.
- **When:** 11-27 18:26.

#### 320. Time courses of distributions (single-cell data) under MMD
<!-- src: 3.37 -->
- **What:** Compare developmental single-cell experiments as curves of distributions under MMD, using Fréchet reparameterization instead of DTW on pseudotime.
- **Credit:** AI. **Similar to:** Cacchiarelli et al. (DTW alignment).
- **Outcome:** rejected — the heaviest to set up. **Verdict:** unknown.
- **Why:** —
- **When:** 11-27 18:26.

#### 321. Caveats for writing up kernel Fréchet results
<!-- src: 3.38 -->
- **What:** State that the distance is between polygonal curves through φ(vertices), not images of continuous curves; a Gaussian kernel bounds distances by √2 but Fréchet is a maximum, so one outlier frame dominates.
- **Credit:** AI. **Similar to:** —
- **Outcome:** pending — for any write-up. **Verdict:** minor.
- **Why:** Honest reporting.
- **When:** 11-27 18:26.

#### 322. Find real-world data before implementing
<!-- src: 7.34 -->
- **What:** Before implementing Hilbert support in FrechetDist, find real high-dimensional data that benefits from the Fréchet distance, e.g. video.
- **Credit:** user — "This is wrong - lets first look for real world data ... One example was computing frechet distance for videos." **Similar to:** application-driven design.
- **Outcome:** used — KTH chosen. **Verdict:** good.
- **Why:** Gave the new machinery a concrete task and evaluation.
- **When:** 11-28 10:26.

#### 323. Other high-dimensional data for the Hilbert work
<!-- src: 7.35 -->
- **What:** Weizmann actions, UCF101, HMDB51 (with frame features); molecular-dynamics trajectories; neural population recordings (Allen Brain Observatory); text or speech embedding paths (768-D); already on disk: PEMS-SF, hydraulic, CMU mocap.
- **Credit:** AI — from memory, unverified. **Similar to:** known curve-distance applications.
- **Outcome:** rejected — the user chose KTH first; Weizmann as a second set stays open. **Verdict:** unknown.
- **Why:** —
- **When:** 11-28 10:26.

#### 324. Kernel or learned features instead of raw pixels
<!-- src: 7.36 -->
- **What:** Raw 19200-D pixels are a weak frame representation (camera shift, background): compare frames by a Gaussian kernel or by pretrained network embeddings (512–2048-D).
- **Credit:** AI. **Similar to:** kernel methods; deep features.
- **Outcome:** used — the Gaussian kernel; embeddings not tried. **Verdict:** minor.
- **Why:** The kernel helped on validation (0.694 vs 0.655, p = 1e-4) but not on test (0.625 vs 0.619, p = 0.47).
- **When:** 11-28 10:26–10:27.

#### 325. KTH action classification with the standard person split
<!-- src: 7.37 -->
- **What:** Six actions, 25 persons, 4 conditions, about 2391 clips from `00sequences.txt`; the standard split (train 11–18; validation 19–21, 23–25, 1, 4; test 2, 3, 5–10, 22), verified against the dataset page.
- **Credit:** AI — the user: "we can use kth first. Is there a well defined task there?" **Similar to:** Schuldt, Laptev and Caputo 2004.
- **Outcome:** used. **Verdict:** good.
- **Why:** A well-defined standard task: 768 validation queries against 760 references, 863 test queries against 1528.
- **When:** 11-28 10:27–10:31.

#### 326. 1-NN classification against DTW and frame-average baselines
<!-- src: 7.38 -->
- **What:** Classify each clip by its nearest training clip under Fréchet, against DTW and a mean-frame baseline on the same frame representation (`example_higher/kth_classify.jl`).
- **Credit:** AI. **Similar to:** standard 1-NN curve-distance evaluation.
- **Outcome:** used. **Verdict:** good.
- **Why:** Test: mean difference frame 0.758, Fréchet with kernel 0.625, Fréchet 0.619, discrete Fréchet 0.525, DTW sum 0.506.
- **When:** 11-28 10:27–13:34.

#### 327. Nearest-neighbour search pruned by the decider
<!-- src: 7.39 -->
- **What:** For each candidate, ask `frechet_c_decide_exact` whether it is below the best so far, and compute a distance (bisection to 1e-9) only on "yes" (`frechet_scan` / `frechet_below`).
- **Credit:** AI. **Similar to:** NN pruning with a decision procedure.
- **Outcome:** used. **Verdict:** good.
- **Why:** Most candidates get fast "no" answers; Fréchet on coordinates took 289 s on 768 queries, against DTW 475.6 s and discrete Fréchet 307.1 s (noted as not an algorithm comparison).
- **When:** 11-28 10:27–14:29.

#### 328. Downsample frames to 40×30
<!-- src: 7.40 -->
- **What:** Downscale KTH frames to 40×30 = 1200 dimensions with ffmpeg `scale=W:H:flags=area`; D = 19200 kept for timing.
- **Credit:** AI. **Similar to:** standard preprocessing.
- **Outcome:** used. **Verdict:** good.
- **Why:** Made the full experiment fast.
- **When:** 11-28 10:27.

#### 329. A new preparation script that keeps the old pipeline intact
<!-- src: 7.41 -->
- **What:** `example_higher/prepare_kth_all.rb`: download all six actions and all conditions, downscale, 8 threads, write to a separate directory; `prepare_kth.rb` and `data/curves/kth` unchanged.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — audited clean. **Verdict:** good.
- **Why:** 2391 clips written; the docs pipeline unaffected.
- **When:** 11-28 10:32–10:33.

#### 330. Frame features: raw, centred, difference
<!-- src: 7.42 -->
- **What:** Three frame representations: raw pixels, centred (minus the clip's mean frame), and differences of consecutive frames.
- **Credit:** AI. **Similar to:** frame differencing; motion energy images.
- **Outcome:** used. **Verdict:** good.
- **Why:** Differences are best for Fréchet (validation 0.655 against raw 0.358 and centred 0.514).
- **When:** 11-28 12:39 (summary).

#### 331. Gaussian kernel with its width from the median frame distance
<!-- src: 7.43 -->
- **What:** Metric `gauss:C` with s² = C × the median squared frame distance; kernel distance √(−2·expm1(−|x−y|²/s²)); C chosen on validation (C = 4 on differences).
- **Credit:** AI. **Similar to:** the median heuristic.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Validation 0.694 against 0.655; test 0.625 against 0.619, p = 0.47: the gain did not replicate.
- **When:** 11-28 12:39–13:34.

#### 332. One `HilbertSpace` over all frames, emptied per query
<!-- src: 7.44 -->
- **What:** In `frechet_h`, one HilbertSpace over all frames (plus the low-rate frames), with `empty!` on its cache after each query; 48 GB of RAM allows 0.4–0.9 GB per query.
- **Credit:** AI. **Similar to:** distance caching.
- **Outcome:** used. **Verdict:** good.
- **Why:** Up to 1017 blocks (533 MB) per query; 0.2–0.4 GB typical, up to 1.1 GB on test.
- **When:** 11-28 10:48–12:39.

#### 333. Discrete-Fréchet nearest neighbours do not change under the Gaussian kernel
<!-- src: 7.46 -->
- **What:** The kernel distance is a monotone function of the Euclidean distance, so discrete Fréchet 1-NN predictions are the same.
- **Credit:** AI. **Similar to:** monotone-transform invariance of bottleneck measures.
- **Outcome:** used — verified query by query. **Verdict:** minor.
- **Why:** Saves runs and explains why only the continuous distance can gain from the kernel.
- **When:** 11-28 12:04–12:39.

#### 334. Low-frame-rate queries (`qstep = 3`)
<!-- src: 7.47 -->
- **What:** Test robustness to tempo: query features from every third frame, references at full rate.
- **Credit:** AI. **Similar to:** the speed-invariance argument for Fréchet.
- **Outcome:** used — reported as suggestive only; the low-rate difference result was dropped (AI reviewer). **Verdict:** unknown.
- **Why:** Centred: Fréchet 0.496 vs discrete 0.452 (p = 0.011); raw: discrete nominally ahead (p = 0.31).
- **When:** 11-28 12:04–14:29.

#### 335. Length-normalized DTW
<!-- src: 7.48 -->
- **What:** Normalize DTW by n + m to remove length bias (running clips average 49 frames against 106–129), first with diagonal weight 1, then the symmetric Sakoe–Chiba form (weight 2).
- **Credit:** AI reviewer — unnormalized DTW is length-biased; implemented by the AI. **Similar to:** Sakoe–Chiba symmetric DTW.
- **Outcome:** tried, not used — the plain sum `dtw_sum` stays DTW's result; `dtw` remains as the normalized variant. **Verdict:** harmful.
- **Why:** Weight 1 was at chance at qstep 3 (0.17, biased to equal lengths); the symmetric form scored 0.17–0.29 on validation, putting nearly all queries in one class.
- **When:** 11-28 12:35–13:34.

#### 336. Check that `dtw_sum` reproduces the old DTW
<!-- src: 7.49 -->
- **What:** Check that the new `dtw_sum` gives the same predictions as the earlier unnormalized DTW CSVs.
- **Credit:** AI. **Similar to:** regression check.
- **Outcome:** used. **Verdict:** good.
- **Why:** 0 of 96 differ (validation, raw), 0 of 108 (test, centred).
- **When:** 11-28 12:55–13:32.

#### 337. Tune on validation, run the test set once
<!-- src: 7.50 -->
- **What:** Each method uses its validation-selected setting; the test set is run once.
- **Credit:** AI. **Similar to:** standard ML protocol.
- **Outcome:** used. **Verdict:** good.
- **Why:** Exposed the kernel's gain as validation overfitting (validation p = 1e-4, test p = 0.47).
- **When:** 11-28 12:39 (summary).

#### 338. McNemar paired tests
<!-- src: 7.51 -->
- **What:** Exact McNemar tests on per-query CSVs (`example_higher/mcnemar.rb A.csv:METHOD B.csv:METHOD`).
- **Credit:** AI reviewer. **Similar to:** standard paired classifier test.
- **Outcome:** used — script moved into the repository, audited. **Verdict:** good.
- **Why:** Continuous vs discrete Fréchet p = 3e-12 (test); Fréchet vs DTW p = 2e-6; kernel vs Fréchet p = 0.47; the mean baseline wins with p ≈ 1e-13.
- **When:** 11-28 12:43–13:32.

#### 339. MMD under the kernel as the order-free baseline
<!-- src: 7.52 -->
- **What:** For the mean baseline under the kernel, use MMD instead of the mean-frame distance.
- **Credit:** AI. **Similar to:** kernel mean embeddings.
- **Outcome:** tried, not used — reported as a subset result. **Verdict:** useless.
- **Why:** 0.438 against the mean difference frame's 0.729 on the same subset.
- **When:** 11-28 12:39–14:29.

#### 340. Mean difference frame as an order-free baseline
<!-- src: 7.53 -->
- **What:** Classify by the distance between mean difference frames (like motion energy images), ignoring frame order.
- **Credit:** AI. **Similar to:** motion energy images.
- **Outcome:** used — reported plainly as the winner. **Verdict:** good.
- **Why:** Test 0.758, best of all; the docs present Fréchet's value as speed and kernel support, not KTH accuracy.
- **When:** 11-28 10:27–13:34.
## E. Benchmarks and methodology

### E.1 Real high-dimensional data, and the comparison with Fred

#### 341. `example_higher/`: real high-dimensional data
<!-- src: 1.3 -->
- **What:** A new `example_higher/` directory that downloads real high-dimensional motion data into a gitignored `data/` and computes Fréchet distances between curves of the same dimension.
- **Credit:** user — "I would like you to create an example_higher/ subdirectory ... download real world high dimensonal data", naming CMU mocap and HDM05. **Similar to:** —
- **Outcome:** used — `download.rb`, `trials.txt`, `mocap.jl`, `compare_two.jl`, `distance_matrix.jl`, README, Project.toml; HDM05 returned 403, so only CMU. **Verdict:** good.
- **Why:** 41 CMU trials (walk / run / jump, 5 subjects, about 9 MB), curves in ℝ⁴⁶; the scripts run and the gate passes.
- **When:** 11-25 03:17–03:28.

#### 342. A mocap trial as a curve of joint angles
<!-- src: 1.4 -->
- **What:** Each AMC frame is one vertex whose coordinates are joint angles in degrees; all trials share one skeleton, so all curves live in one ℝ^D (D = 46 after cleaning); read into `PntSeq{46,Float64}`.
- **Credit:** AI. **Similar to:** Conradi–Driemel, who use 3D joint positions (ℝ⁹³).
- **Outcome:** used. **Verdict:** good.
- **Why:** No conversion needed; `load_trials` fails rather than mix skeletons.
- **When:** 11-25 03:23–03:28.

#### 343. Clean the mocap data before taking a max-based distance
<!-- src: 1.5 -->
- **What:** Drop the root bone (lab position and facing), hands, fingers and thumbs (150–180° Euler flips, one-frame spikes), and missing-data frames where a normally nonzero bone reads exactly `0 0 0` (at most 7 frames per trial).
- **Credit:** AI — after seeing a 178° jump between frames. **Similar to:** data cleaning.
- **Outcome:** used — `DROPPED_BONES`, `complete_frames`. **Verdict:** good.
- **Why:** The Fréchet distance is a maximum, so one bad frame can decide it; after cleaning, frame-to-frame jumps are at most 47°.
- **When:** 11-25 03:23–03:28.

#### 344. A robust downloader
<!-- src: 1.6 -->
- **What:** Ruby `download.rb` fetches `.asf` / `.amc` files with Net::HTTP, skips files already present, validates content by a signature (`:bonedata`, `:DEGREES`), and writes through a `.part` file then renames.
- **Credit:** AI. **Similar to:** standard technique.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Rejects error pages; idempotent.
- **When:** 11-25 03:22–03:28.

#### 345. Ordering checks between measures (`compare_two.jl`)
<!-- src: 1.7 -->
- **What:** Compare two trials under exact Fréchet, a 1.01-approximation, VE-retractable, discrete Fréchet and DTW, timing the second run, and check VE-r ≤ exact ≤ approx ≤ 1.01·exact and exact ≤ discrete.
- **Credit:** AI. **Similar to:** a built-in consistency oracle.
- **Outcome:** used. **Verdict:** good.
- **Why:** All checks passed (35_01 vs 35_17; 09_01 vs 16_35 with stride 4).
- **When:** 11-25 03:24–03:28.

#### 346. All-pairs distance matrix with nearest-neighbour activity accuracy
<!-- src: 1.8 -->
- **What:** `distance_matrix.jl` computes exact distances for all 820 pairs, writes `output/distances.csv`, and reports whether each trial's nearest trial (and nearest trial of another subject) has the same activity.
- **Credit:** AI. **Similar to:** 1-NN evaluation (UEA / DTW literature).
- **Outcome:** used. **Verdict:** good.
- **Why:** 40/41 same-activity nearest neighbours, 35/41 across subjects; within-activity mean about 100–105 against 130–170 between; exact run 44 s.
- **When:** 11-25 03:26–03:28.

#### 347. Stride subsampling plus approximation for all pairs
<!-- src: 1.9 -->
- **What:** Use every k-th frame and a (1+ε)-approximation (`distance_matrix.jl 4 1.05`) instead of exact on every frame.
- **Credit:** AI. **Similar to:** simplification / approximation speed-up.
- **Outcome:** used — as an option. **Verdict:** good.
- **Why:** 7 s against 44 s, with equal or better accuracy (40/41, 36/41).
- **When:** 11-25 03:27–03:28.

#### 348. More downloadable high-dimensional datasets
<!-- src: 1.11 -->
- **What:** Candidates: full CMU (about 2,600 trials); the UEA multivariate archive (NATOPS 24D first, ArticularyWordRecognition, BasicMotions, JapaneseVowels, PEMS-SF, …); UCI sets (Daily and Sports 45D, PAMAP2, Opportunity, Auslan); non-free AMASS, Human3.6M, NTU, KIT; HDM05 403; UTD-MHAD 404; a NATOPS example with a `.ts` reader.
- **Credit:** AI — answering "is there more data like that one can download?" **Similar to:** the UEA archive paper.
- **Outcome:** pending — the NATOPS example was never made; PEMS-SF from this list was used later. **Verdict:** unknown.
- **Why:** The user redirected to published comparisons.
- **When:** 11-25 03:31.

#### 349. Fréchet 1-NN accuracy on UEA datasets against DTW baselines
<!-- src: 1.12 -->
- **What:** Report Fréchet 1-NN accuracy on UEA multivariate datasets next to the published DTW baselines (Shifaz et al.; the UEA archive paper), which do not include Fréchet.
- **Credit:** AI. **Similar to:** Shifaz et al.; the UEA archive paper.
- **Outcome:** pending. **Verdict:** unknown.
- **Why:** Would be a new published-style result.
- **When:** 11-25 03:34.

#### 350. Look for a published experiment to compare with
<!-- src: 1.13 -->
- **What:** Search for papers computing the Fréchet distance on high-dimensional real data: found Meintrup–Munteanu–Rohde (NeurIPS 2019; hydraulic ℝ⁶⁰⁰⁰, greenhouse ℝ³²⁷) and Conradi–Driemel (CMU subject 86 in ℝ⁹³); BKN's papers (planar only), FRESH (1D/2D) and "Fréchet Motion Distance" judged not comparable.
- **Credit:** user — "is there a published paper that did Frechet distance comptuationa on such data that we can comapre our work on?"; survey by the AI. **Similar to:** BKN; FRESH; Fred.
- **Outcome:** used — led to the hydraulic experiment. **Verdict:** good.
- **Why:** Only the NeurIPS hydraulic experiment gives a reproducible timing ("roughly three hours" sequential, about 30 s with random projection and CUDA).
- **When:** 11-25 03:31–03:34.

#### 351. Reuse the Conradi–Driemel CMU data (joint positions)
<!-- src: 1.14 -->
- **What:** Convert joint angles to 3D joint positions (ℝ⁹³) to compare with Conradi–Driemel's subtrajectory clustering.
- **Credit:** AI. **Similar to:** Conradi–Driemel.
- **Outcome:** rejected. **Verdict:** unknown.
- **Why:** Their result is a segmentation, not a table of distances.
- **When:** 11-25 03:34.

#### 352. Reproduce the NeurIPS 2019 hydraulic experiment, truncated
<!-- src: 1.15 2.23 -->
- **What:** UCI hydraulic dataset #447: each of six pressure sensors gives one curve with one vertex per 60-s cycle (2205 cycles), a vertex's 6000 coordinates being that cycle's samples — exactly the Meintrup–Munteanu–Rohde setup; compute the 15 pairs on truncated curves now (`download_hydraulic.rb`, `hydraulic.jl`) and defer the full run.
- **Credit:** AI — the plan; the user restricted it: "Excpet maybe run only truncated tets. I dont really want to wiat 3 hours now." **Similar to:** Meintrup–Munteanu–Rohde (Alt–Godau based).
- **Outcome:** used. **Verdict:** good.
- **Why:** Ours 3.45 / 5.55 / 8.81 s at 50 / 100 / 200 vertices against Fred 1.68 / 6.81 / 27.77 s (static points, before 3.1.0). The paper's "three hours" is ambiguous and its code link dead; the AI noted the construction is not a natural trajectory in ℝ⁶⁰⁰⁰.
- **When:** 11-25 03:34–04:15; 11-26 22:20.

#### 353. Run Fred side by side at equal tolerance (about 1e-9 relative, one thread)
<!-- src: 1.16 2.31 5.51 -->
- **What:** Run Rohde's Fred (built from source, no Python 3.14 wheel) with `continuous_frechet_error = 1e-7` percent (default 1%) on one thread, and FrechetDist with `FRECHET_TOL = 1e-9`; the Julia scripts read Fred's CSV and compare.
- **Credit:** AI. **Similar to:** Fred.
- **Outcome:** used. **Verdict:** good.
- **Why:** A like-for-like comparison. Agreement within 8.6e-10 relative on hydraulic; Fred's binary search returns ub once ub − lb ≤ lb·error/100. On PEMS and KTH Fred turned out to be wrong (next entries). Recap: KTH 688 s against our 41 s, PEMS 110 s against 6.7 s. The package default 1e-5 is 4× faster on PEMS, worst error 8.3e-6.
- **When:** 11-25 03:43–04:15; 11-27 11:37, 13:54; 11-28 05:19.

#### 354. Several sizes in one process, to compile once
<!-- src: 1.17 -->
- **What:** `hydraulic.jl` and the Fred script take a comma-separated list of sizes.
- **Credit:** AI. **Similar to:** standard benchmarking practice.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Compilation at D = 6000 cost 11–14 minutes per process (static points).
- **When:** 11-25 03:52–04:15.

#### 355. A separate timed warm-up to keep compile time out of the timings
<!-- src: 1.18 2.5 -->
- **What:** `warm_up(mats, Val(D))` runs a 3-vertex instance before the timers, timed separately to report compile time; `warm_up` and `run_size` are called through `Base.invokelatest` so their compilation is not folded into `main`'s inference; `hi_bench` takes compile time as first call minus best run.
- **Credit:** AI. **Similar to:** fair-benchmark warm-up.
- **Outcome:** used. **Verdict:** good.
- **Why:** The script had reported 0.0 s of compile time; afterwards wall time ≈ read + compile + pairs, and the README got the real figure (2.9 s at D = 6000 with Vector points).
- **When:** 11-25 04:15–04:34; 11-26 19:46.

#### 356. Extrapolate the full hydraulic time from truncated runs
<!-- src: 1.19 2.21 -->
- **What:** Twice: first from the growth exponent of the last two sizes (static points: optimistic n^0.7 about 45 s, pessimistic quadratic about 18 min, Fred about 55 min, about 2 GB peak); later from n^0.9 on the Vector-point runs: "about 15 s against about an hour for Fred".
- **Credit:** AI — the user asked "how much longer should the real test take?" **Similar to:** scaling extrapolation.
- **Outcome:** used then reverted — printed and in the README as an extrapolation, then replaced by the full run. **Verdict:** harmful.
- **Why:** The real time was 231 s, not 15 s, and Fred took 6.3 h: "Two truncated sizes were not enough to extrapolate from." Two pairs (PS1–PS2, PS5–PS6) had already grown much faster.
- **When:** 11-25 04:15, 04:33; 11-26 22:19; 11-27 11:37.

#### 357. State the limits of the "faster than Fred" claim
<!-- src: 1.20 2.20 -->
- **What:** Before claiming speed, say: only truncated curves (50–200 of 2205 vertices), one dataset; Fred's quick bounds already met in 42 of 45 runs; all 15 distances identical at 50 / 100 / 200 vertices (the earliest cycles decide them); Fred's times from an earlier run; the 100- and 200-vertex runs used pre-final code.
- **Credit:** AI — answering the user's "it is faster than fred on real data tested, right?" **Similar to:** fair benchmarking.
- **Outcome:** used — in the README; led to the full run. **Verdict:** good.
- **Why:** The extrapolated full time later proved wrong.
- **When:** 11-25 03:45, 04:15; 11-26 22:19.

#### 358. The full hydraulic run (2205 vertices, D = 6000) against Fred
<!-- src: 2.22 -->
- **What:** Run the complete curves for both programs.
- **Credit:** user — "do this test first". **Similar to:** the Meintrup–Munteanu–Rohde benchmark.
- **Outcome:** used. **Verdict:** good.
- **Why:** 231 s against 22,706 s (6.3 h) for Fred, 98×; Fred is wrong on 2 pairs.
- **When:** 11-26 22:21; 11-27 11:37.

#### 359. Search the web for more real high-dimensional data
<!-- src: 2.24 -->
- **What:** Find, download and test real high-dimensional data online; candidates checked: PEMS-SF, Weizmann actions (no response; Technion mirror tried), KTH actions, the UEA archive.
- **Credit:** user — "look for online real data that is high dimensional that would be a good test case, and download it and test it". **Similar to:** the UEA archive; the Meintrup–Munteanu random-projection paper.
- **Outcome:** used — PEMS-SF and KTH. **Verdict:** good.
- **Why:** Two more datasets where FrechetDist beats Fred and Fred is wrong.
- **When:** 11-26 22:21–22:23.

#### 360. PEMS-SF days as curves in ℝ^963
<!-- src: 2.25 -->
- **What:** Each day is a curve of 144 ten-minute snapshots of 963 freeway sensors (440 days); days 1–14 give 91 pairs (`prepare_pems.rb`).
- **Credit:** AI. **Similar to:** the UEA multivariate archive.
- **Outcome:** used. **Verdict:** good.
- **Why:** 29.1 s against 110.2 s for Fred (3.8×); Fred wrong on 7 pairs by up to 3%.
- **When:** 11-26 22:24–22:30.

#### 361. KTH videos: frames as vertices in ℝ^19200
<!-- src: 2.26 -->
- **What:** Each 160×120 grayscale frame (ffmpeg, `-fps_mode passthrough` instead of the dropped `-vsync`) is one vertex; 6 persons, walking and boxing, 66 pairs; sanity check: every curve's nearest neighbour does the same action (12 of 12) (`prepare_kth.rb`).
- **Credit:** AI. **Similar to:** the KTH human-actions benchmark.
- **Outcome:** used. **Verdict:** good.
- **Why:** 57.1 s against 688 s for Fred (12×); Fred wrong on 13 pairs by up to 1.5%.
- **When:** 11-26 22:23–22:38.

#### 362. Generic per-set comparison scripts
<!-- src: 2.27 -->
- **What:** One Julia script (`curves.jl`) and one Fred script (`fred_curves.py`) that read any prepared set, compute the same pairs and write CSVs; the Julia one prints Fred's results alongside.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — 9b89b4a. **Verdict:** good.
- **Why:** Fewer scripts; the same measurement for every dataset.
- **When:** 11-26 22:24.

#### 363. Fold the download into each `prepare_*.rb`
<!-- src: 2.28 -->
- **What:** One script per dataset that both downloads and converts, into the gitignored `data/`.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** Simpler layout.
- **When:** 11-26 22:37.

#### 364. An independent Alt–Godau checker to arbitrate disagreements
<!-- src: 2.30 -->
- **What:** When FrechetDist and Fred disagreed (up to 3% on PEMS), write from scratch a textbook Alt–Godau decision procedure sharing no code with the library; it bisects ε in Float64 until the interval cannot shrink (about 60 decisions) (`example_higher/check_frechet.jl`).
- **Credit:** AI. **Similar to:** Alt–Godau.
- **Outcome:** used — 9b89b4a. **Verdict:** good.
- **Why:** Showed that Fred is wrong and always too low (below the leash of any matching), while FrechetDist is within 9.9e-10 and never below the true distance; on hydraulic only the 2 disputed pairs were checked (about 1 min per decision).
- **When:** 11-26 22:30; 11-27 11:03–11:55.

#### 365. Check the checker's starting bound before bisecting
<!-- src: 2.33 -->
- **What:** The checker bisects from 2·guess + 1 and assumes it feasible; a `decide(hi)` before bisecting would close the gap for guesses below half the distance.
- **Credit:** AI — "Should I add it?" **Similar to:** safe bisection.
- **Outcome:** pending. **Verdict:** unknown.
- **Why:** The guess is always a real matching's leash, so it is feasible in practice.
- **When:** 11-27 11:55.

#### 366. Report the disagreeing pairs instead of printing FAILED
<!-- src: 2.32 -->
- **What:** `hydraulic.jl` and `curves.jl` list the pairs where Fred disagrees; the tolerance comes from `FRECHET_TOL`.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — 9b89b4a. **Verdict:** minor.
- **Why:** Fred, not FrechetDist, was the one that was wrong.
- **When:** 11-27 11:07–11:37.

#### 367. Record the machine and versions with the timings
<!-- src: 2.34 -->
- **What:** After the user ran `hostname`, add the CPU and versions to the results: Ryzen 7 5700G, 62 GB, Julia 1.13.3, Python 3.14.8, Fred 1.14.5.
- **Credit:** AI — prompted by the user's `hostname`. **Similar to:** reproducibility practice.
- **Outcome:** used — `docs/src/high_dimensional.md`. **Verdict:** minor.
- **Why:** Timings mean nothing without the hardware.
- **When:** 11-27 11:57; 14:38.

#### 368. Rerun only our side, and add an exact column
<!-- src: 2.74 -->
- **What:** Do not rerun Fred (unchanged; hydraulic took 6.3 h); rerun `frechet_c_compute` (about 6 min) so the page reflects the current code, and add `frechet_c_compute_exact` on 1 and 16 threads as the strongest, tolerance-free comparison (`example_higher/exact_curves.jl`).
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** Exact on 16 threads: 85× faster than Fred on PEMS, 143× on KTH; on one thread 16–17×. It gave exact ground truth for all 15 hydraulic pairs (`frechet_c_compute` matches to 1e-13); on hydraulic with one thread it is slower than `frechet_c_compute` (1416 vs 229 s) because the table build dominates.
- **When:** 11-27 13:49–14:38.

#### 369. Compare at the practical tolerance 1e-5
<!-- src: 2.75 3.1 -->
- **What:** Run `frechet_c_compute` at 1e-5 on all three sets and Fred at 1e-5 on PEMS and KTH (not hydraulic, about 3 h, which the page says), and add a "Practical accuracy: 10⁻⁵" section to `docs/src/high_dimensional.md`.
- **Credit:** user — "frechet_c_computer shoudl be must faster on a higher tolerance, right?"; "I would tyr higher tollerance 10^-5 should be quite reasonable in practice." **Similar to:** fair benchmarking at matched tolerance.
- **Outcome:** used — page update 04f51b3. **Verdict:** good.
- **Why:** At 1e-5, 8.6× faster than Fred on PEMS (7.0 vs 60.4 s) and 14× on KTH (24.7 vs 350.1 s), within 8.7e-6 and never below the exact distance; Fred still too low on the same 22 of 172 pairs.
- **When:** 11-27 14:06–14:38; recap 19:28.

#### 370. Tolerance suffix in result file names; Fred's tolerance from the environment
<!-- src: 2.76 -->
- **What:** Scripts put a non-default tolerance into output names (`_tol1e-5`); `fred_curves.py` reads `FRECHET_TOL` and sets `continuous_frechet_error = 100·tol`; `exact_curves.jl` finds the other files via `other_file`.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** Keeps the 1e-9 results; also fixed a wrong-file-name bug that left the hydraulic table empty.
- **When:** 11-27 14:04–14:07.
### E.2 The BKN C++ decider benchmark

#### 371. Redo the BKN C++ comparison correctly and report true results
<!-- src: 3.83 -->
- **What:** Re-run FrechetDist against the C++ code of Bringmann, Künnemann and Nusser, since earlier staging was wrong (downloaded files renamed or moved); report true results even if C++ is faster.
- **Credit:** user — "Can you redo the testing - and this time correctly? I would like to report true results (the C++ would be faster, that is completely OK)." **Similar to:** BKN, "Walking the dog fast in practice".
- **Outcome:** used — the benchmark of part 4 (`examples/cpp_compare/`, 0188d40). **Verdict:** good.
- **Why:** The earlier results were invalid; the redone benchmark found real problems on both sides (next entries).
- **When:** 11-27 19:52–19:54.

#### 372. Where the benchmark files go
<!-- src: 3.84 -->
- **What:** The user questioned whether the benchmark files belonged in the scripts directory.
- **Credit:** user — "Are you sure they should be in the scripts directory...". **Similar to:** —
- **Outcome:** used — they went to `examples/cpp_compare/`, later `examples/benchmarks/`. **Verdict:** minor.
- **Why:** —
- **When:** 11-27 19:53.

#### 373. Identical curve readers for FrechetDist and C++
<!-- src: 4.1 -->
- **What:** Both drivers (`fd_bench.jl`, `decider_bench.cpp`) take the first two numbers of each line and drop consecutive repeated points, so both see identical curves, produced by the C++ project's own converters.
- **Credit:** AI. **Similar to:** BKN's input format.
- **Outcome:** used. **Verdict:** good.
- **Why:** Needed for answer-by-answer comparison: 0 disagreements on 897,000 queries.
- **When:** 11-27 19:59–21:07.

#### 374. Timing protocol: one thread, decision calls only, best of 3
<!-- src: 4.3 -->
- **What:** Time only the decision calls (`lessThanWithFilters` against the FrechetDist decider) on one thread, minimum of 3 timed runs per query file; preparation and loading timed and reported separately.
- **Credit:** AI. **Similar to:** BKN's `deciderComparisonExp`, which times only queries.
- **Outcome:** used — `run.rb`, `summarize.rb`. **Verdict:** good.
- **Why:** Matches the authors' own experiment and keeps preprocessing visible.
- **When:** 11-27 20:01–21:46.

#### 375. A warm-up pass before timing
<!-- src: 4.37 -->
- **What:** Both drivers run each query file once, untimed, before the timed runs.
- **Credit:** user — "julia should do a warm start on the code". **Similar to:** JIT benchmarking.
- **Outcome:** used — in both drivers. **Verdict:** good.
- **Why:** Removes compilation from the timings, applied symmetrically to C++.
- **When:** 11-27 23:49–11-28 00:09.

#### 376. Fairness: do all of the C++'s load-time precomputation before timing
<!-- src: 4.36 -->
- **What:** FrechetDist may do, untimed, every precomputation the C++ does at load ("What fair is fair").
- **Credit:** user. **Similar to:** BKN §2.1 (prefix lengths and bounding boxes, untimed).
- **Outcome:** used — memory note "Fair C++ benchmarks". **Verdict:** good.
- **Why:** Mirrors the C++ setup; easy queries went from up to 8× slower to 0.4–2×.
- **When:** 11-27 23:49; 11-28 00:09, 02:26.

#### 377. Check whether the C++ caches curves across query files
<!-- src: 4.35 -->
- **What:** Does the C++ keep curves in memory once loaded?
- **Credit:** user — "doesnt the C++ code caches all the curves in memory once laoded?" **Similar to:** BKN `deciderComparisonExp`.
- **Outcome:** used — as a finding. **Verdict:** minor.
- **Why:** It reloads curves per query file, as our driver does; the real difference was its load-time per-curve data (prefix lengths, bounding box).
- **When:** 11-27 23:47.

#### 378. Measure and report the C++ load time
<!-- src: 4.38 -->
- **What:** Add load timing (a `load_ms` column) to the C++ driver.
- **Credit:** AI — after the user asked "why is the loading of the curves so slow compared to C++?" **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** C++ loading was just as slow (sigspatial about 120 vs 150 ms, geolife 490 vs 560 ms per file); its driver had never reported it; large totals come from rereading about 2000 curves for each of 322 files.
- **When:** 11-27 23:49–23:53.

#### 379. Relabel FrechetDist's preparation time
<!-- src: 4.31 -->
- **What:** Call it "preprocessing" / "loading", not "hierarchies", and print "C++ X s (+ Y s loading) FrechetDist Z s (+ W s loading)".
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** In exact mode that time was only reading curves.
- **When:** 11-27 23:10; 11-28 02:26.

#### 380. Cross-check every answer against the C++
<!-- src: 4.4 -->
- **What:** Both drivers write their answers; `summarize.rb` counts disagreements per dataset (later split into inside / outside tolerance), so every timing comes with a correctness check.
- **Credit:** AI. **Similar to:** differential testing.
- **Outcome:** used. **Verdict:** good.
- **Why:** Detected 17 wrong C++ answers (FMA, next entries) and confirmed 0 disagreements on all 897,000 queries for each FrechetDist version.
- **When:** 11-27 21:07; 11-28 00:43.

#### 381. Times broken down by query offset
<!-- src: 4.5 -->
- **What:** Report times and ratios by the sign and offset l of the query file (r = d(1 ± 2^l)), not just per dataset.
- **Credit:** AI. **Similar to:** the BKN paper's presentation by distance offset.
- **Outcome:** used — `summary_dexact.txt`, README. **Verdict:** good.
- **Why:** The gap grew near the threshold (PID: 4–18× at 10%, 17–223× near d); later it located the remaining weak spots (hard geolife "plus" files, k = 14 files).
- **When:** 11-27 21:07–11-28 02:18.

#### 382. Correctness rule for comparing approximate with exact answers
<!-- src: 4.7 -->
- **What:** For the ε runs, answers must equal the C++ for files with l ≥ −1; for closer offsets either answer is allowed and the table reports how often they differ; labelled "FD ε=0.01 vs C++ exact" (the C++ has no tolerance parameter; its `eps = 1e-10` is a robustness constant).
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — in `summarize.rb`; the ε experiments were dropped. **Verdict:** minor.
- **Why:** A checkable definition; no answer fell outside the tolerance.
- **When:** 11-27 21:09–22:02.

#### 383. Build the C++ with the authors' flags, not `-march=native`
<!-- src: 4.8 -->
- **What:** Build BKN's code with their RelWithDebInfo flags (`-O2 -g -DNDEBUG` + LTO).
- **Credit:** AI — after finding wrong answers. **Similar to:** BKN's build configuration; `-ffp-contract=off` also fixes it.
- **Outcome:** used — documented as a pitfall. **Verdict:** good.
- **Why:** With `-march=native`, g++ fused multiply-adds and the C++ answered 17 geolife queries wrongly (confirmed by its naive decider and by FrechetDist's exact algorithms).
- **When:** 11-27 21:37–21:46.

#### 384. Rename the driver's struct to avoid an ODR clash under LTO
<!-- src: 4.9 -->
- **What:** Rename `struct Query` in `decider_bench.cpp` to `DeciderQuery`; it clashed with the authors' `class Query`.
- **Credit:** AI. **Similar to:** C++ ODR fix.
- **Outcome:** used. **Verdict:** minor.
- **Why:** The LTO build segfaulted; afterwards warning-free and correct.
- **When:** 11-27 21:37–21:46.

#### 385. Run tags so variant runs do not overwrite results
<!-- src: 4.10 -->
- **What:** `run.rb` takes TAG, FD_MODE, PROGRAMS; outputs `raw/cpp_compare/<set>_<prog><TAG>.log`; `summarize.rb` takes the tag.
- **Credit:** AI. **Similar to:** experiment bookkeeping.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Kept exact, `_eps0.01`, `_dexact` and `o3_native/` results side by side.
- **When:** 11-27 21:43.

#### 386. Use the original geolife converter; verify the conversions byte for byte
<!-- src: 4.11 -->
- **What:** Regenerate the data with the C++ project's own `geolife_converter.py` and check sigspatial / characters against fresh conversions.
- **Credit:** AI — diagnosing the user's earlier "butchered" runs. **Similar to:** reproducibility checks.
- **Outcome:** used. **Verdict:** good.
- **Why:** The replacement converter numbered trajectories differently (it kept non-Beijing trajectories): 18,556 files differed, so the old geolife queries used wrong pairs; the other sets were byte-identical.
- **When:** 11-27 21:46.

#### 387. The benchmark write-up (`examples/cpp_compare/README.md`)
<!-- src: 4.12 5.6 -->
- **What:** Document setup, results, loading times, warm-up, the two pitfalls (geolife numbering, `-march=native`), the per-offset groups, and which code version produced which numbers, with a section "Trees built inside the timed decisions" (C++ 0.260 / 0.388 / 1.575 s; ours with trees on demand 0.176 / 0.148 / 1.342 s).
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — 0188d40, updated repeatedly. **Verdict:** good.
- **Why:** The user wants to "report true results"; published numbers say which version they measure.
- **When:** 11-27 21:38–11-28 03:40.

#### 388. Plain and prepared benchmark modes; prepare only what the mode uses
<!-- src: 4.41 5.3 4.67 -->
- **What:** fd_bench modes `exact` (full trees built at load), `exact_lazy` (the library default, re-prepared untimed before each timed run because the warm-up fills lazy trees), `exact_plain` (unprepared calls), plus pid / pid:eps / approx / approx_adaptive; curves are prepared only for the chosen mode.
- **Credit:** AI. **Similar to:** the fair-benchmark rule.
- **Outcome:** used — 0188d40. **Verdict:** minor.
- **Why:** Measures the gain from preparation separately and keeps each mode's preparation time honest.
- **When:** 11-27 23:53; 11-28 02:26–03:39.

#### 389. Preprocessing is allowed: GIS Cup rules and BKN §2.1
<!-- src: 4.64 5.84 -->
- **What:** Download the SIGSPATIAL GIS Cup 2017 rules to justify untimed per-curve preprocessing; quote BKN §2.1 (prefix lengths and bounding box not measured).
- **Credit:** user — "I think you cna downlaod the sigspatial competition rules. Tehy allowed such prerpocessing." **Similar to:** GIS Cup 2017 (indices allowed, total wall clock timed; the second-place entry precomputed simplifications).
- **Outcome:** used — as the justification; disclosing the tree cost in the README was left pending. **Verdict:** good.
- **Why:** Under the Cup's rules the tree time would be charged, so the README should disclose it.
- **When:** 11-28 02:30–02:31; recap 04:25.

#### 390. Explain k and l of the query files (2^l, not 10^l)
<!-- src: 4.77 -->
- **What:** In BKN's generator, σ comes from positions 2^k … 2^(k+1)−1 of curves sorted by distance to π, and r = δ(1 ± 2^l); k = 1 files are the hardest; the earlier "10^l" was wrong.
- **Credit:** AI — answering the user's "what is k=1 files?" **Similar to:** BKN §6, `create_benchmark_decider.cpp`.
- **Outcome:** used — k = 1 files became a hard subset. **Verdict:** minor.
- **Why:** Clarifies which files stress the search.
- **When:** 11-28 03:01.

#### 391. Benchmark on the worst geolife files
<!-- src: 4.76 5.83 -->
- **What:** Pick the geolife files where FrechetDist is slowest, absolutely and relative to C++, from the full-run logs (`1_-10_plus`, `1_-7_plus`, `14_-9_plus`, `14_-10_minus`) as focused tests.
- **Credit:** AI — "Good idea" to the user's suggestion of testing on the worst inputs. **Similar to:** targeted benchmarking.
- **Outcome:** used. **Verdict:** good.
- **Why:** Showed the k = 14 files as a remaining weak spot (1.5–2.4× slower than C++), in the search, not the trees.
- **When:** 11-28 02:56–03:18; recap 04:25.

#### 392. A random sample of query files instead of full runs
<!-- src: 4.84 5.83 -->
- **What:** A fixed random sample of 40 query files per dataset (seed 7) across all k and l, compared with C++ times from its full-run log, instead of a 25-minute full run.
- **Credit:** user — "Just run it on some random sample of these inputs, you dont need a total run on everything". **Similar to:** sampling.
- **Outcome:** used. **Verdict:** good.
- **Why:** About 8 minutes, enough to show lazy trees beating C++ (0.68 / 0.38 / 0.85×).
- **When:** 11-28 03:25–03:28; recap 04:25, 06:18.

#### 393. Compare decider answers by parsed fields, not raw lines
<!-- src: 4.85 8.36 -->
- **What:** The sample check matched only 24,289 / 17,742 / 21,334 of 40,000 queries per set, probably because the programs print r differently; later the comparison parses file names, r as a rational (`.to_r`) and the answer.
- **Credit:** AI. **Similar to:** `cpp_compare/summarize.rb`.
- **Outcome:** used — in the replication's summarizer. **Verdict:** good.
- **Why:** Raw lines gave 1549 / 1383 / 1388 false disagreements from float formatting (50.107375449902477 vs 50.10737544990248); the real count is 0.
- **When:** 11-28 03:29; 16:34–16:37.

#### 394. Caveats when claiming to beat the C++
<!-- src: 5.33 -->
- **What:** When reporting the decider ahead of BKN (0.176 / 0.148 / 1.34 against 0.260 / 0.388 / 1.575 s), state: no full run of the current code; C++ faster on single high-k geolife files (k = 14, 1.5–2.4×); C++ builds boxes and prefix lengths untimed at load while ours builds inside the timing; plain calls slower than prepared.
- **Credit:** AI. **Similar to:** the fair-benchmark rule.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Honest reporting.
- **When:** 11-28 04:22.

#### 395. Rerun the C++ decider comparison after the Hilbert changes
<!-- src: 7.79 8.3 -->
- **What:** BKN's C++ against the current code and against v3.3.0 built from its release commit, 40 new random query files per dataset, minimum of 3 runs, idle machine, `-t 1`.
- **Credit:** user — "and the low dimensional results aginst the c++ imelmentations hold?" **Similar to:** regression benchmarking.
- **Outcome:** used. **Verdict:** good.
- **Why:** Same answers on 120,000 queries; current within 1% of v3.3.0; ratios to C++ 0.47 / 0.33 / 0.56, within 0.03 of the documented ones. The distance benchmark was not rerun then (offered).
- **When:** 11-28 14:52–14:56; 15:59.

### E.3 The distance benchmark of the frog paper: frog, BKN and CGAL

#### 396. CGAL's dD Fréchet code as a competitor
<!-- src: 5.50 -->
- **What:** CGAL 6.x "dD Fréchet Distance" (the BKN algorithm with filtered exact predicates, Epick_d): `is_Frechet_distance_larger` and `bounded_error_Frechet_distance`; a C++ driver with `Epick_d<Dynamic_dimension_tag>` for PEMS / KTH / hydraulic.
- **Credit:** AI — answering the user's "do you hae some competing program... I guess only fred, right?" (the user installed libcgal). **Similar to:** BKN; Fred; CGAL.
- **Outcome:** pending — the 2-D CGAL driver was used in the frog benchmark; the high-dimensional comparison was never run. **Verdict:** unknown.
- **Why:** CGAL's authors published no high-dimensional experiments; this would be the first.
- **When:** 11-28 05:16–05:36.

#### 397. Replicate the frog paper's benchmark with their code and data
<!-- src: 5.52 -->
- **What:** Download their Zenodo record (GitHub `JacobusTheSecond/exactFrechetUnleashed`) and the dataset suite at the pinned commit 27c497b; regenerate Geolife and Pigeons with the user's 2025 `download_data.jl` at cc54f31 (only change: read the time column as String for the new CSV.jl); use their curve subsets and 200 sampled pairs per set (seed 7; OV 110 pairs).
- **Credit:** user — "Download their data and code, we can test both their code, and the cgal code."; "can you download the files they used?" **Similar to:** frog (Conradi–van der Hoog–Rotenberg).
- **Outcome:** used. **Verdict:** good.
- **Why:** Regenerated files identical to the local data; vertex medians match their table; they had benchmarked FrechetDist.jl at cc54f31, 156 commits old.
- **When:** 11-28 05:36–06:09.

#### 398. Detect the Pigeons comma-separated misreading
<!-- src: 5.53 -->
- **What:** Check how each program reads the comma-separated Pigeons files; in our benchmark every program reads the same whitespace-separated files.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** Their C++ read C360_10.plt (864 lines) as 2 points in dimension 1, BKN paired longitudes of consecutive lines, Julia read it correctly: their Pigeons timings compared three different curves.
- **When:** 11-28 05:54–06:09.

#### 399. A per-set integer scale for the frog code
<!-- src: 5.54 -->
- **What:** Their code scales by 1e5 and truncates to `long`; raise the scale where it makes coordinates exact without overflow (Pigeons, Drifter 1e6; UniD 1e7; Athens and OV already exact at 1e5), so their rational answer is an exact oracle on five sets; feed ours, BKN and CGAL the original decimals.
- **Credit:** AI — after the user asked "do yo uneed to move to higher precision somehow?" **Similar to:** frog's exact rational arithmetic.
- **Outcome:** used. **Verdict:** good.
- **Why:** Truncation at 1e5 merged points (pigeons median 1425 against 5459 vertices); the exact oracle verifies ours to 1e-14–1e-16.
- **When:** 11-28 06:09–06:18.

#### 400. Give BKN and CGAL the curves in their original units
<!-- src: 5.55 -->
- **What:** Do not feed BKN and CGAL integer-scaled curves.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** Their absolute eps 1e-10 on scaled coordinates risked infinite loops.
- **When:** 11-28 06:18 (recap).

#### 401. In-process drivers: untimed reading, warm-up, minimum of 3
<!-- src: 5.56 6.34 7.94 -->
- **What:** BKN, CGAL, frog and FrechetDist drivers read the pairs and curves before timing, run one untimed warm-up and report the minimum of three timed runs, in process; our timed call includes building the trees, while BKN's per-curve preprocessing happens at load, untimed.
- **Credit:** AI. **Similar to:** the fair-benchmark rule; in contrast, the frog paper timed BKN through a subprocess per pair and Julia through juliacall including `read_file`.
- **Outcome:** used — `raw/frog/tools`, later `examples/benchmarks/frog/`. **Verdict:** good.
- **Why:** Like-for-like timing; if anything it favours BKN.
- **When:** 11-28 06:00–06:18; 09:10–09:19, 09:56.

#### 402. A stub OpenCV visualizer to build the frog code
<!-- src: 5.57 -->
- **What:** Compile a copy of their sources with a stub `FreespaceVisualizer.h` (no OpenCV; explicit `showFreespace` signature; `<queue>` included), plus our timing driver `frog_driver <sweep|dijkstra> <scale> <runs>`.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** Avoids an OpenCV dependency; builds and runs (an OV pair: distance 30 in 181 ms).
- **When:** 11-28 05:53.

#### 403. Agreement checking across the programs
<!-- src: 5.59 -->
- **What:** `cmp_sum.rb` reports median / mean / max time, timeouts and relative difference from frog's Dijkstra; on exactly scaled sets frog's answer is the oracle.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** Ours matched the exact answers to 1e-14–1e-16, BKN and CGAL to 1e-9–1e-13; truncated sets differ by 1e-5–1e-6 (their truncation).
- **When:** 11-28 06:08–06:09.

#### 404. Check values against frog's exact answers, only on exactly scaled sets (`chkval.rb`)
<!-- src: 6.2 -->
- **What:** Compare our values and BKN's with frog's exact values on the five sets where frog's integer scaling is exact; on geolife, differences are attributed to frog's scaling.
- **Credit:** AI. **Similar to:** cross-checking implementations.
- **Outcome:** used. **Verdict:** good.
- **Why:** BKN is off by up to 1.2e-8 on athens and 4.8e-10 on drifter, while ours at 1e-10 is within 5.1e-11, and at 1e-14 within 3.3e-13 relative: the six pairs where we disagree with BKN are BKN's error.
- **When:** 11-28 07:23–08:01.

#### 405. frog's timing protocol for our exact function
<!-- src: 6.3 -->
- **What:** Time our exact function with one timed run per pair, as frog was (one run, 60 s timeout); approximate runs and BKN / CGAL use the minimum of 3.
- **Credit:** AI. **Similar to:** fair-benchmark methodology.
- **Outcome:** used. **Verdict:** minor.
- **Why:** The exact comparison uses the same protocol as frog's.
- **When:** 11-28 07:45; 09:10.

#### 406. Like-for-like tolerance runs at 1e-10 absolute and 1e-14 relative
<!-- src: 5.77 -->
- **What:** Run the bisection at BKN's rule (atol 1e-10) and at rtol 1e-14 (30 and 200 pairs), and check the 1e-14 values against frog's exact outputs on exactly scaled sets.
- **Credit:** AI — from an AI reviewer's list. **Similar to:** BKN's and CGAL's stopping rules.
- **Outcome:** used. **Verdict:** good.
- **Why:** At 1e-14 it beat BKN (at 1e-10) in median on 7 of 8 sets (pigeons 1.85 / 2.53 against 1.54 / 2.37 ms), largest relative error 5.1e-15.
- **When:** 11-28 06:49–07:11.

#### 407. Rebuild BKN to stop at relative 1e-14, with the same flags
<!-- src: 6.30 8.19 -->
- **What:** A copy of BKN's `frechet_light.cpp` with only the loop condition changed (a one-line sed from `max - min >= epsilon` to a relative 1e-14 rule), built with the same flags as the other BKN binary (`-O2 … -fopenmp -flto`).
- **Credit:** AI — prompted by the stop hook mislabelling the drifter comparison as matched. **Similar to:** BKN's calcDistance; the fairness rule.
- **Outcome:** used — results in `results200/<set>.bkn14.txt`; part of the replication. **Verdict:** good.
- **Why:** The drifter "loss" (0.67 vs 0.63 ms) compared our 1e-14 with BKN's 1e-10; at matched 1e-14 drifter is 0.67 / 1.40 against 1.10 / 3.61 ms and ours wins median and mean on all 8 sets; at matched 1e-10 ours is 0.42 ms.
- **When:** 11-28 08:04–08:21; 16:02.

#### 408. Per-pair win counts as a metric
<!-- src: 6.31 -->
- **What:** Report the number of pairs per set where ours is faster (BKN 1e-10: 128–199; BKN 1e-14: 149–200; CGAL: 179–200; frog against our 1e-14 bisection: every pair; frog against our exact: 175–200, later 151–200 single-threaded), next to medians and means.
- **Credit:** AI — pushed by the stop hook's per-pair reading of the goal. **Similar to:** benchmark reporting.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Showed that lost BKN pairs are mostly cheap ones (about 1 ms or less, fixed per-call costs; worst about 7× slower, 10.4 vs 1.5 ms) and that the largest geolife exact pair was then lost (9.8 vs 2.2 s).
- **When:** 11-28 08:01–09:19.

#### 409. Total running time per set
<!-- src: 6.32 -->
- **What:** Totals per set and overall for ours at 1e-10, 1e-14 and exact, BKN 1e-10 and 1e-14, CGAL 1e-10, frog sweep and frog Dijkstra.
- **Credit:** user — "so do you have total running times comparing the different runnign times?" **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** Ours 2.02 s (1e-10), 2.67 s (1e-14), 90.97 s exact (16 threads; 119.95 s on one thread) against BKN 13.97 / 18.98 s, CGAL 49.87 s, frog sweep ≥ 819.21 s, Dijkstra 617.96 s. After the 3.3.0 exact function: 26.8 s exact.
- **When:** 11-28 09:09–09:10; 09:56.

#### 410. Timeouts counted as 60 s give lower bounds
<!-- src: 6.33 7.94 5.76 -->
- **What:** frog gets one timed run and a 60 s timeout per pair; timeouts are counted separately (`cmp.rb` turns them into Infinity) and a timed-out pair counts as 60 s, so frog's sweep totals are reported as lower bounds (≥).
- **Credit:** AI. **Similar to:** censoring.
- **Outcome:** used. **Verdict:** minor.
- **Why:** frog's sweep took 13–16 s on some OV pairs and one hit the timeout: ≥ 819 s overall, ≥ 625.50 s on OV.
- **When:** 11-28 06:58–07:11; 08:01, 09:10, 09:56.

#### 411. Compare result files by key, not by line
<!-- src: 6.28 7.93 -->
- **What:** Match old and new results by pair key.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — `cmp2.rb`. **Verdict:** minor.
- **Why:** 180 apparent pigeon "diffs" were line-order artifacts from appending two formerly refused pairs; values were identical on every pair of all 8 sets.
- **When:** 11-28 08:11–08:15; 10:30.
## F. Reproducibility and tooling

### F.1 Development across two packages, commits and releases

#### 412. Example environments with QuickEnv and a local `[sources]` path
<!-- src: 1.10 -->
- **What:** Example scripts start with `using QuickEnv # local`, activating `example_higher/Project.toml` with `[sources] FrechetDist = {path = ".."}`, so a plain `julia example_higher/….jl` uses the working tree; example dependencies stay out of the package; data, output and Manifest gitignored.
- **Credit:** AI — following the user's QuickEnv and repository rules. **Similar to:** a project per example.
- **Outcome:** used — an invented QuickEnv UUID was removed; QuickEnv in a scratch script wrongly activated the scratch env and was removed there. **Verdict:** minor.
- **Why:** Reproducible, isolated example environments.
- **When:** 11-25 03:24–03:28; 11-26 18:35.

#### 413. Develop FrechetDist against a local BCG branch
<!-- src: 1.58 2.14 3.80 7.77 -->
- **What:** While BCG changes are unreleased, point FrechetDist (and `example_higher`) at the local BCG tree through `[sources]` / `Pkg.develop`, widen the compat, save the registered Manifest, and remove the paths once BCG is registered; in part 7, develop the examples' BCG through the untracked Manifest only, restoring the `Project.toml` that Pkg rewrote.
- **Credit:** AI — the user: "your solution to the version thingy sounds good"; "you should be able to use the local devl version anyway". **Similar to:** the standard Pkg dev workflow.
- **Outcome:** used. **Verdict:** good.
- **Why:** Allows both packages to change together; snapshots on BCG 0.5.1 equal those on 0.6.2, so `compare.rb` across the upgrade is valid; after registration no local path remained in any project or manifest.
- **When:** 11-26 19:03–22:05; 11-27 19:45–19:48; 11-28 11:16.

#### 414. Keep the local `[sources]` line out of every commit and release
<!-- src: 4.89 5.7 7.27 -->
- **What:** Commit explicit files (`tools/commit` stages everything with `git add -A`) and never the `Project.toml` `[sources]` entry pointing at the local BCG; during a release, check it out and restore it afterwards.
- **Credit:** AI — from the standing constraints. **Similar to:** git hygiene.
- **Outcome:** used — e.g. 9766fbb, 4f91184, 0188d40; the line was removed for good once BCG 0.7.1 was registered. **Verdict:** good.
- **Why:** The local path would break the package for anyone else.
- **When:** 11-27 19:45–22:49; 11-28 03:42, 09:58–10:21, 15:08.

#### 415. A scratch environment to test FrechetDist against the BCG branch
<!-- src: 3.72 -->
- **What:** `scratchpad/fdenv/` develops FrechetDist plus the BCG branch, so FrechetDist's own manifest stays untouched; compare snapshots with registered BCG and the branch, entry by entry.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** All 1534 snapshot entries bit-identical; tests pass against the branch.
- **When:** 11-27 19:17–19:19.

#### 416. BCG 0.7.0 as a minor release, registered before FrechetDist
<!-- src: 1.34 2.17 -->
- **What:** Release the generic point type as BCG 0.7 (not a patch) so nothing picks it up silently; two commits, fast-forward `main`, `tools/release --minor`, then `tools/publish` (waits for CI, asks JuliaRegistrator); when CI's examples job failed on a `0.6` pin, run the 28 examples locally before pushing the fix; write the missing 0.6.1 / 0.6.2 changelog sections.
- **Credit:** user — "Do the release and regiration for BCG."; the minor version was the AI's proposal. **Similar to:** semantic versioning; the Julia registration workflow.
- **Outcome:** used — 21df0cc, registered commit 22c9ef7. **Verdict:** good.
- **Why:** Backward compatible except type-name inspection and saved objects; registered on the second publish attempt.
- **When:** 11-26 17:08–21:31.

#### 417. Check the registry directly instead of polling
<!-- src: 2.18 -->
- **What:** A background poll of the package server was broken and printed nothing, which looked as if BCG 0.7.0 had not arrived; one direct `Pkg.Registry.update()` showed it had.
- **Credit:** user — "cant you fix this lcoally?"; the AI then checked directly. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** The waiting proved nothing because the check itself was broken.
- **When:** 11-26 22:04–22:05.

#### 418. FrechetDist 3.1.0 as a minor release
<!-- src: 2.19 -->
- **What:** Release the Vector-point work as 3.1.0 because `Morphing` gained a type parameter; `tools/commit --full`, `tools/bump minor`, `tools/release --no-install`, no registration.
- **Credit:** AI — the user asked for merge, commit, push, bump and release. **Similar to:** semantic versioning.
- **Outcome:** used. **Verdict:** minor.
- **Why:** The public API changed.
- **When:** 11-26 22:14–22:18.

#### 419. Release 3.2.0 now without placeholders; push the docs later
<!-- src: 2.79 -->
- **What:** Remove the comparison page's placeholders and release 3.2.0 at once; push a docs-only update after the remaining measurements, without a version bump.
- **Credit:** user — "can you push it now, and the nrepush it after the update." **Similar to:** —
- **Outcome:** used — c0f0a41 / 50b4618, update 04f51b3. **Verdict:** minor.
- **Why:** The page went live sooner, complete each time.
- **When:** 11-27 14:12–14:38.

#### 420. Do the FrechetDist work before releasing BCG
<!-- src: 3.79 3.47 -->
- **What:** BCG must be registered before FrechetDist can depend on it (Julia 1.10 ignores `[sources]`), so develop FrechetDist against the BCG branch first, put any API changes into the branch, then release BCG and bump FrechetDist's compat.
- **Credit:** user — "would it be better to first do the work on frechetdist and only then release bcg in case some changes still needed in bcg?" (the AI had raised the ordering constraint). **Similar to:** standard practice.
- **Outcome:** used. **Verdict:** good.
- **Why:** Avoids chasing 0.8.1, 0.8.2; the branch, still 0.7.x, satisfies FrechetDist's compat.
- **When:** 11-27 18:38–19:45.

#### 421. A minor BCG release now, without publishing
<!-- src: 3.81 -->
- **What:** A patch release of BCG (0.7.1: gate, version bump, verified push of `main`) without registering.
- **Credit:** user — "I would still suggest doing a very minor release on BCG (but not publishing) now." **Similar to:** the `tools/release` convention.
- **Outcome:** used. **Verdict:** unknown.
- **Why:** User preference.
- **When:** 11-27 19:46.

#### 422. Register BCG 0.7.1 and switch FrechetDist to it
<!-- src: 7.78 8.1 7.64 -->
- **What:** FrechetDist imports `VPoint`, so its compat becomes BasicCompGeometry "0.7.1"; register 0.7.1 via `tools/publish`, watch the General PR, then remove FrechetDist's `[sources]` line and move all four environments to the registered version.
- **Credit:** user — "register BCG.", "udpate FD." **Similar to:** the release workflow.
- **Outcome:** used — General PR #178123 merged; gate, full tests (`-t 1`) and docs pass on 0.7.1. **Verdict:** good.
- **Why:** Required for v3.4.0 and for outside users.
- **When:** 11-28 10:24, 11:32, 14:46–15:08; 18:44–19:00.

#### 423. Gate against the registered dependency before a release
<!-- src: 7.28 -->
- **What:** Free BCG from the local path (Manifest backed up) and run the gate against the registered 0.7.0 that users install.
- **Credit:** AI. **Similar to:** standard release check.
- **Outcome:** used. **Verdict:** good.
- **Why:** Passed; confirmed that FrechetDist 3.3.0 does not need BCG 0.7.1.
- **When:** 11-28 10:15–10:21.

#### 424. FrechetDist 3.3.0 as a minor release
<!-- src: 7.29 -->
- **What:** Release as 3.3.0 because of the new export `frechet_c_compute_bisect` and new keywords (`method`, `tree`, `width`); changelog first.
- **Credit:** AI — following the repository rules. **Similar to:** semantic versioning.
- **Outcome:** used — defee62; no tag, not registered, not installed. **Verdict:** good.
- **Why:** The rules call for a minor bump on new exports.
- **When:** 11-28 10:16–10:21.

#### 425. Split the work into flagged commits, each passing the gate
<!-- src: 4.89 5.81 6.18 6.19 7.26 -->
- **What:** Numerical changes in their own `[optimization]` commits: first planned as library decider then benchmark files (4f91184, 0188d40); later the boundary rule, `frechet_c_compute_bisect`, the exact bisection path, the size check and the narrow listing, with the sausage-tree work separately. After a single commit, `git reset --soft HEAD~1` and re-commit as four, staging part by part and running the gate on each.
- **Credit:** AI — the plan; the user: "I just meant commit everything. Not that you have to do it in a single commit". **Similar to:** atomic commits.
- **Outcome:** used — ea242c0, e9dabbc, 06cc876, fe849c1; final tree identical to the single commit. **Verdict:** good.
- **Why:** Each commit builds and passes on its own; numeric changes are flagged and reviewable.
- **When:** 11-27 22:49; 11-28 02:18, 07:23, 08:01–09:07, 09:59–10:07.

#### 426. Restructure code to pass the audit limits
<!-- src: 2.40 4.32 5.46 5.79 7.84 -->
- **What:** Satisfy the gate's argument-count and complexity limits: pass the P segment as a tuple and `(p, q, slack)` / `(; tables, slack)` as one context (`decide_column!`); split the box sweep into `FreeSweep`, `cell_exits`, `BoxSweep`, `split_box!`, `piece_ball` / `balls_within`; a `SegFrame` struct and fold-state tuple for the sausage helpers; split `free_run` (6 arguments, complexity 24) into `skip_known` and `run_step`; restructure the C++ comparison's `summarize.rb` (8 pre-existing lint offences, a missing `require`).
- **Credit:** AI — forced by the gate. **Similar to:** parameter objects; the repository standards.
- **Outcome:** used. **Verdict:** minor.
- **Why:** The gate passes; answers and timings unchanged within noise.
- **When:** 11-27 12:03–23:18; 11-28 01:01, 04:55, 06:51, 15:20.

#### 427. Split files that reach the 800-line limit
<!-- src: 1.62 6.29 7.25 -->
- **What:** Keep `morphing.jl` at 798 lines after the refactor; move the narrow listing into `src/frechet_exact_narrow.jl` when `frechet_exact.jl` passed 800 lines, and recheck the recorded cases.
- **Credit:** AI — forced by the audit. **Similar to:** file-size limits.
- **Outcome:** used. **Verdict:** minor.
- **Why:** The audit passes; results identical after the move. `frechet_exact.jl` and `morphing.jl` stand at 799 lines and may need splitting next time.
- **When:** 11-26 19:15; 11-28 08:15–08:16, 10:30, 11:34, 15:34.

### F.2 Keeping results and data

#### 428. Downloads for the frog benchmark in `raw/frog/`, with a README
<!-- src: 5.58 -->
- **What:** Move the 2.5 GB of downloads, regenerated data, tools and drivers from the scratchpad into `raw/frog/` (ignored by `/raw/`), fix paths, and add a README on the parts, the Pigeons comma problem, precision and build choices.
- **Credit:** AI — asked; the user: "yes and gitignore it." **Similar to:** `raw/frechet` for the BKN code.
- **Outcome:** used. **Verdict:** minor.
- **Why:** The scratchpad can be cleared; a one-pair rerun from the new place gives the same answers.
- **When:** 11-28 06:09–06:12.

#### 429. Results recorded in the untracked `raw/frog/`
<!-- src: 6.36 -->
- **What:** Result tables in `raw/frog/README.md`, per-pair files in `results200/`, comparison scripts `cmp2.rb` and `chkval.rb`, prototype and check scripts in `tools/`.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — later superseded by the committed `examples/benchmarks/frog/`. **Verdict:** minor.
- **Why:** One record of all comparisons and corrections.
- **When:** 11-28 08:01–09:19.

### F.3 Cleaning up the repository

#### 430. Archive obsolete files into a gitignored `archive/` with mirrored paths
<!-- src: 7.80 8.4 -->
- **What:** Move dead examples (duplicates such as `animate_hearts.jl`, placeholders, `prereq.jl`, `julial`, scripts calling removed functions) and junk (geolife_err_2/3, old shell scripts, a review doc, `scripts/c_impl`, stray .mem files) into `archive/`, mirroring the original paths; update the docs that referred to them.
- **Credit:** user — "archive anything that is no longer relevant ... Put it in an archive/ subdirectory with subdirectory and gitignore it". **Similar to:** repository hygiene.
- **Outcome:** used — three tracked files deleted in bda088f with copies kept. **Verdict:** good.
- **Why:** Cleans the repository without losing anything; later reused for the old downloader, `put_on_web` and backups.
- **When:** 11-28 15:10–15:29; 18:40.

#### 431. Smoke-run old examples before archiving
<!-- src: 7.81 -->
- **What:** Run each old example, first without arguments, then on real curve files and copies of inputs, to see which still work.
- **Credit:** user — "run them". **Similar to:** smoke testing.
- **Outcome:** used. **Verdict:** good.
- **Why:** Separated working from dead scripts.
- **When:** 11-28 15:12–15:18.

#### 432. Move untracked leftovers into the archive rather than deleting them
<!-- src: 7.86 -->
- **What:** Move root and `src` leftovers (`geolife_err_*`, `data_old/`, 2024 links, old outputs) into `archive/`; delete only smoke-run outputs created that day.
- **Credit:** user — "there are still a lot of garbage files around like geolife_err_2 - clean them up"; archiving instead of deleting was the AI's choice. **Similar to:** hygiene.
- **Outcome:** used. **Verdict:** good.
- **Why:** A clean root with nothing irreversibly lost.
- **When:** 11-28 15:29–15:30.

#### 433. Every script writes only under `output/`
<!-- src: 7.82 8.5 -->
- **What:** Rewrite scripts that wrote to the current directory so results go to `output/` (a `const OUTPUT = mkpath(…)` idiom), `example_higher/` to `example_higher/output/`, and temporary encoder files to a project tmp space.
- **Credit:** user — "if they output anything not to the output directory, rewrite them so that they output them to the output/ directory". **Similar to:** hygiene.
- **Outcome:** used — verified by rerunning from a scratch directory. **Verdict:** good.
- **Why:** Found real stray writes (`csv2plt` wrote into `data/shrike`); made stray-write detection in the harness possible; the query runner checked 253,000 characters queries in 87 s writing only to `output/queries/`.
- **When:** 11-28 15:13–15:26; 15:59.

#### 434. Drop the `julial` throwaway-environment dependency
<!-- src: 7.83 -->
- **What:** Make the three remaining query scripts run without `julial`, which created a throwaway environment and added DataStructures.
- **Credit:** AI. **Similar to:** using the examples' Project.toml.
- **Outcome:** used. **Verdict:** minor.
- **Why:** `examples/Project.toml` already declares the dependencies.
- **When:** 11-28 15:19.

#### 435. Rewrite and prune `.gitignore`
<!-- src: 7.85 8.11 -->
- **What:** Check which entries still match anything, drop entries for archived files, and ignore Manifests, `archive/`, `output/`, `docs/build/`, `data/`, `raw/`, `scripts/`, worktrees, `example_higher` data/output and editor files.
- **Credit:** AI. **Similar to:** standard practice.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Keeps downloads and outputs out of git.
- **When:** 11-28 15:21–15:29; 15:59.

#### 436. Reorganize `examples/`
<!-- src: 7.87 8.8 -->
- **What:** (1) move the single-file `examples/scripts/` up; (2) rename `examples/replacement/` to `examples/datasets/geolife_download`; (3) split `examples/` into `demos/`, `webpage/`, `benchmarks/`, `datasets/`, `common/`, with Project.toml and `run_all.rb` at the top; (4) rename `example_higher/` to `examples_hd/`.
- **Credit:** AI — a structure review; the user: "do 1,2 and 3." **Similar to:** standard layout.
- **Outcome:** used — 1–3 (committed in bda088f; paths, includes and docs fixed, verified by a full harness run); 4 rejected. **Verdict:** good.
- **Why:** A readable layout; 4 would touch about 15 references for little gain.
- **When:** 11-28 15:34–15:37.

#### 437. Limit `put_on_web` to the numbered example directories
<!-- src: 7.88 -->
- **What:** `scripts/put_on_web` copied all of `output/`, which now held 233 MB of C++ comparison logs; restrict it to `output/[0-9][0-9]`.
- **Credit:** AI. **Similar to:** —
- **Outcome:** rejected — superseded when the script itself was archived. **Verdict:** unknown.
- **Why:** It publishes to the user's website, so it was left untouched.
- **When:** 11-28 15:34.

#### 438. Test `generate_examples.jl` on one example via pre-created directories
<!-- src: 7.89 -->
- **What:** Verify the moved generator by pre-creating every other output directory so only one example is generated; run the moved C++ scripts with a `_pathcheck` tag.
- **Credit:** AI. **Similar to:** smoke testing.
- **Outcome:** used. **Verdict:** minor.
- **Why:** A quick path check after the reorganization.
- **When:** 11-28 15:37.

#### 439. Fix exit codes and remove debug prints in examples
<!-- src: 8.6 -->
- **What:** Make successful example scripts exit 0 (direct_test, morphing, profile, approx, compare_two_curves, search_in_dir) and remove `println("bogi")`-style output.
- **Credit:** AI — while running all scripts as the user asked. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** The harness detects failures by exit status.
- **When:** 11-28 15:59 (summary).

#### 440. One Ruby query runner instead of 19 shell scripts
<!-- src: 8.9 -->
- **What:** `examples/benchmarks/run_test_queries.rb` runs the decider query files per set (characters / geolife / sigspatial), with `--threads`, printing running time.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** One documented entry point; 253,000 characters queries in 87–89 s.
- **When:** 11-28 15:59 (summary).

#### 441. Point the query runner at BKN's own converted data
<!-- src: 8.30 -->
- **What:** The query runner and harness read BKN's converted curves and query files in `raw/frechet`, not `data/`, whose geolife files are numbered differently.
- **Credit:** AI. **Similar to:** the BKN benchmark.
- **Outcome:** used. **Verdict:** good.
- **Why:** The old setup paired BKN's geolife queries with wrongly numbered curves.
- **When:** 11-28 16:17–16:25.

#### 442. A harness that runs every example (`run_all.rb`) and catches stray writes
<!-- src: 7.90 8.10 7.92 -->
- **What:** `examples/run_all.rb` runs every script and example as a case in a scratch work directory under a timeout, backs up and restores files it writes, snapshots output directories, detects writes outside `output/` with Find, removes added outputs unless `--keep`, and reports exit status, `ERROR`, wrote and rewrote; options `--long`, `--keep`, `--list`, `--help`, and `--display` to run on the current display (otherwise it re-execs itself under xvfb-run).
- **Credit:** user — "you should have a harness to run all scripts/examples in a virtual desktop ... Because windows keep popping on my desktop"; "this script hsould have help, and also enalbe one to run the script in the current display". **Similar to:** a CI smoke harness.
- **Outcome:** used — documented in the examples page and AGENTS.md. **Verdict:** good.
- **Why:** A full `--long` run passed; it caught rewrites of `output/queries` from the AI's own manual run. (`--display` was tested only on `csv2latex`, which draws nothing.)
- **When:** 11-28 15:38–15:48; 16:24–16:25.

#### 443. Headless graphics: Xvfb with Wayland unset
<!-- src: 7.91 8.7 -->
- **What:** `xvfb-run` alone changes only DISPLAY; on KDE Wayland, Qt via Plots/GR still opened windows. Clear `WAYLAND_DISPLAY`, force X11 for Qt and GTK (`QT_QPA_PLATFORM=xcb`, `GDK_BACKEND=x11`), set GR headless (`GKSwstype=100`), refuse to start if Wayland is still set, and verify via `/proc/<pid>/environ`; the replication's quiet environment also unsets DISPLAY and uses `QT_QPA_PLATFORM=offscreen`.
- **Credit:** AI — after the user reported "another window just popped up". **Similar to:** standard headless X.
- **Outcome:** used — plain xvfb-run failed first; memory note saved. **Verdict:** good.
- **Why:** Julia processes then saw only `:100`; graphics demos passed without windows.
- **When:** 11-28 15:42–15:46; 16:36.

### F.4 The replication script (`examples/benchmarks/reproduce.rb`)

#### 444. One script to replicate every benchmark
<!-- src: 8.12 -->
- **What:** A single script that downloads and builds all comparison programs (except CGAL), downloads and converts all data, runs every speed comparison and writes the tables; `examples/benchmarks/reproduce.rb` with modules in `reproduce/` (common, setup, benchmarks, tables).
- **Credit:** user — "I would like for other peolpe to fully replicated all the testing that is currently done ... put it in the right place". **Similar to:** reproducibility artifacts.
- **Outcome:** used — committed in bda088f. **Verdict:** good.
- **Why:** Fresh-copy runs reproduced all inputs by checksum and produced every docs table; the full run takes about 47 minutes.
- **When:** 11-28 15:51–16:25.

#### 445. Map every published table to the command that produced it
<!-- src: 8.13 -->
- **What:** Before writing the script, list each docs table (decide.md, exact.md, high_dimensional.md, hilbert.md, the example and cpp_compare READMEs) with the exact command and tags behind it.
- **Credit:** AI reviewer — step 1 of the plan. **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** Revealed tables with no producing script (decide.md's "High dimensions" paragraph) and drove the inventory of claims.
- **When:** 11-28 15:52–15:59.

#### 446. Commit only our own files; download upstream code pinned
<!-- src: 8.14 -->
- **What:** Do not vendor upstream sources: download BKN at commit 93f8d44, frog from Zenodo record 19074030, the test suite at 27c497b, and data with SHA-256 pins; commit only our drivers and the stub `FreespaceVisualizer.h`.
- **Credit:** AI reviewer. **Similar to:** reproducibility practice.
- **Outcome:** used. **Verdict:** good.
- **Why:** Avoids licensing questions (the frog zip has no licence file) and keeps the repository small; pins make runs exact.
- **When:** 11-28 15:59–16:36.

#### 447. Commit the frog tools and pair lists with relative paths
<!-- src: 8.15 -->
- **What:** Move the frog tools from `raw/frog` into `examples/benchmarks/frog/` (prep.rb, run.rb, summarize.rb, drivers) and commit the `*.pairs` files with relative paths instead of home-directory paths.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — prepared curves and pairs came out byte-identical. **Verdict:** good.
- **Why:** Required for anyone else to run them.
- **When:** 11-28 15:59–16:06.

#### 448. Stages check / setup / run / tables, selectable benchmarks, `--quick`
<!-- src: 8.16 -->
- **What:** CLI stages check, setup, run, tables, all; benchmarks selectable by name; `--quick` runs tiny subsets; `--list`, `--force`, `--help`; outputs to `output/reproduce` or `output/reproduce_quick`.
- **Credit:** AI reviewer — stages, selection, quick mode; the `check` stage came from the user's remark below. **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** Quick mode ran end to end in a fresh copy in 8.8 minutes, filling every table.
- **When:** 11-28 15:59–18:29.

#### 449. Setup may stop and ask the user to install tools
<!-- src: 8.17 -->
- **What:** Instead of working around missing tools, setup lists what is missing (git, curl, g++, cmake, gmp, python3, venv, octave, ffmpeg, julia, QuickEnv) and how to install it, then stops.
- **Credit:** user — "The setup program can stop and demand the user install various things like octave. I can install octave." **Similar to:** dependency checks.
- **Outcome:** used — the `check` stage. **Verdict:** good.
- **Why:** Allowed running BKN's own unmodified octave converter.
- **When:** 11-28 15:59–16:25.

#### 450. Port BKN's characters converter to avoid octave
<!-- src: 8.18 -->
- **What:** Reimplement `character_converter.m` (MAT v5 → prefix sums printed as " %.8e %.8e") without octave, verified byte for byte.
- **Credit:** AI. **Similar to:** BKN's `character_converter.m`.
- **Outcome:** rejected — the user installed octave and the original converter is used. **Verdict:** useless.
- **Why:** The original converter is more faithful; its output matched the existing data byte for byte.
- **When:** 11-28 15:59–16:14.

#### 451. Fred in a pinned virtual environment inside the work tree
<!-- src: 8.20 -->
- **What:** Install Fred-Frechet==1.14.5 into `raw/fred-venv` instead of a user cache.
- **Credit:** AI reviewer. **Similar to:** Fred.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Pinned and self-contained.
- **When:** 11-28 15:59–16:36.

#### 452. CGAL detected optionally
<!-- src: 8.21 -->
- **What:** Build `cgal_dist` only if CGAL headers are installed system-wide; otherwise skip the CGAL column.
- **Credit:** user — CGAL excluded from the downloads; refined by an AI reviewer. **Similar to:** —
- **Outcome:** used — built in the full run. **Verdict:** minor.
- **Why:** CGAL needs a system install.
- **When:** 11-28 15:51–16:55.

#### 453. A seeded, committed 40-file decider sample
<!-- src: 8.22 -->
- **What:** Regenerate the 40-file sample exactly (`shuf -n 40 --random-source=<(yes 7)`) and commit it as `cpp_compare/sample40.txt`; `run.rb` takes SAMPLE and OUT.
- **Credit:** AI. **Similar to:** the BKN decider benchmark.
- **Outcome:** used. **Verdict:** good.
- **Why:** A deterministic sample matching the published table.
- **When:** 11-28 16:07–16:36.

#### 454. A conversion script for the Pigeons data
<!-- src: 8.23 -->
- **What:** `examples/datasets/pigeons_splice.jl` rebuilds `data/pigeons` from the frechet.xyz pigeon zip (539 curves), later generalized to `movebank_splice.jl` for pigeons and storks.
- **Credit:** AI. **Similar to:** the frog benchmark data.
- **Outcome:** used — file-for-file identical. **Verdict:** good.
- **Why:** Needed to rebuild the frog benchmark's pigeons set exactly.
- **When:** 11-28 16:08–16:09; 18:52.

#### 455. A checksum manifest with directory digests
<!-- src: 8.24 -->
- **What:** `reproduce/checksums.txt` holds SHA-256 digests of every converted dataset directory (hash of sorted "sha256  relpath" lines, excluding dataset.txt, *.pairs and dot files); `verify` aborts on mismatch, or only warns for KTH (ffmpeg decoding can vary by version).
- **Credit:** AI — an AI reviewer proposed checksumming the inputs; format and the ffmpeg exception are the AI's. **Similar to:** reproducibility practice.
- **Outcome:** used. **Verdict:** good.
- **Why:** Every checksum matched in fresh-copy and full runs.
- **When:** 11-28 16:14–16:36.

#### 456. Verify in a fresh copy made of tracked plus untracked-not-ignored files
<!-- src: 8.25 -->
- **What:** Build a copy from `git ls-files -co --exclude-standard`, seed big downloads via symlinks, and run setup and quick mode there, to show nothing in the ignored `raw/` is needed.
- **Credit:** AI reviewer. **Similar to:** a clean-room build.
- **Outcome:** used. **Verdict:** good.
- **Why:** Found that BKN's commit 93f8d44 exists only on the MPI GitLab; then all parts and checksums passed (about 40 minutes quick).
- **When:** 11-28 16:14–16:36.

#### 457. Fetch BKN from the MPI GitLab, not the gitlab.com mirror
<!-- src: 8.26 -->
- **What:** Use `gitlab.mpi-klsb.mpg.de/anusser/frechet_distance.git`, because the gitlab.com mirror lacks commit 93f8d44.
- **Credit:** AI. **Similar to:** BKN.
- **Outcome:** used. **Verdict:** good.
- **Why:** The fresh-copy setup failed with "unable to read tree" on the mirror.
- **When:** 11-28 16:15–16:16.

#### 458. A docs-coverage check in the gate
<!-- src: 8.27 -->
- **What:** `tools/docs_coverage.rb` in FAST_CHECKS fails if any non-library file (tracked plus untracked-not-ignored, minus `src/`) is not named in `docs/src`.
- **Credit:** AI reviewer — implementing the user's "Make sure all (non library source files) are metnioned and described". **Similar to:** —
- **Outcome:** used — 152, later 154 files. **Verdict:** good.
- **Why:** Prevents unexplained files from reappearing.
- **When:** 11-28 16:17–18:44.

#### 459. Resumable steps with `.log` / `.done` markers
<!-- src: 8.31 -->
- **What:** Each benchmark step writes `<step>.log` and `<step>.done`; finished steps are skipped unless `--force`.
- **Credit:** AI — an AI reviewer asked for idempotent steps. **Similar to:** make-style incremental builds.
- **Outcome:** used. **Verdict:** good.
- **Why:** An interrupted run picks up where it stopped.
- **When:** 11-28 16:25–16:36.

#### 460. A correctness script for the exact function (`exact_checks.jl`)
<!-- src: 8.34 -->
- **What:** Check that `frechet_c_compute_exact`'s default and `method = :tables` agree on 3000 small cases and 1500 planar walks, and that the narrow listing equals the full one on 3000 intervals; run as the `checks` benchmark and a harness case.
- **Credit:** AI — to regenerate exact.md's "Checks" numbers. **Similar to:** the narrow listing's validation.
- **Outcome:** used — 0 differences, 17 s. **Verdict:** good.
- **Why:** Turns undocumented check counts into a reproducible step.
- **When:** 11-28 16:33–16:55.

#### 461. Per-pair statistics in the frog summarizer
<!-- src: 8.35 -->
- **What:** Extend `frog/summarize.rb` with medians and means, wins, worst ratio, reference median on lost pairs, frog timeouts, the count of default-vs-tables bit-identical pairs, and the largest pair by n·m with its times; accept several result directories.
- **Credit:** AI. **Similar to:** `cmp_sum.rb` / `cmp2.rb`.
- **Outcome:** used — stored results: 1510 of 1510 identical; largest pair pigeons 47871 × 23450. **Verdict:** good.
- **Why:** The docs quoted these numbers; now they are regenerated.
- **When:** 11-28 16:34.

#### 462. Record a source digest and a source snapshot per step
<!-- src: 8.37 -->
- **What:** Each `.done` file records a digest of `src/` and Project.toml, the source is copied to `<out>/source/<digest>/`, and the tables' header lists digests, version and commit ("not a git checkout" as fallback).
- **Credit:** AI. **Similar to:** provenance tracking.
- **Outcome:** used. **Verdict:** good.
- **Why:** "3.3.0 (defee62-dirty)" alone would not say what was measured with uncommitted Hilbert code.
- **When:** 11-28 16:50–16:55.

#### 463. More benchmark steps for numbers the docs cite
<!-- src: 8.38 -->
- **What:** Add decider `sample_eager` (trees built at load, with loading times), Fred `check_kth`, two KTH MMD runs, a `mocap` benchmark (download, distance matrix, stride-4 approximation) with checksum, and the `checks` benchmark.
- **Credit:** AI. **Similar to:** the earlier per-benchmark scripts.
- **Outcome:** used. **Verdict:** good.
- **Why:** Each regenerates a docs number that had no step.
- **When:** 11-28 16:37–16:38.

#### 464. Separate C++ and tagged Julia steps for `decider_pid`
<!-- src: 8.39 -->
- **What:** Run the C++ once untagged (`PROGRAMS=cpp`) and the PID decider with `TAG=_pid PROGRAMS=fd`.
- **Credit:** AI. **Similar to:** `cpp_compare/run.rb`.
- **Outcome:** used. **Verdict:** minor.
- **Why:** The tag had also renamed the C++ outputs, breaking the pairing.
- **When:** 11-28 16:43.

#### 465. A failed step ends only its own benchmark
<!-- src: 8.40 -->
- **What:** On failure, skip the rest of that benchmark but run the others, and report failures at the end.
- **Credit:** AI. **Similar to:** test-runner behaviour.
- **Outcome:** used. **Verdict:** minor.
- **Why:** One failure does not lose a long run.
- **When:** 11-28 16:55.

#### 466. Move stale outputs aside before replicating
<!-- src: 8.41 -->
- **What:** Move `example_higher/output` to `raw/before_replication/` (later archived) so stale CSVs cannot leak into the tables.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** The tables read CSVs by name; old ones could pose as new results.
- **When:** 11-28 16:47–19:01.

#### 467. Re-download all data fresh for the BKN comparisons
<!-- src: 8.42 -->
- **What:** All BKN testing must use freshly downloaded data converted by BKN's unmodified converter; Geolife, reused from a 2025 local copy, was downloaded again and matched its pin.
- **Credit:** user — "all the testing that was done against the BKN code was using freshly downlaoded data, right? The old data might have been contaminated with my very old bug." **Similar to:** the BKN benchmark.
- **Outcome:** used. **Verdict:** good.
- **Why:** Rules out contamination from the old downloader bug; all five downloads match their pins.
- **When:** 11-28 16:55; 18:34.

#### 468. A two-day full-size replication run
<!-- src: 8.43 -->
- **What:** Run every benchmark at full size (about 2 days, KTH 30 h last), detached on an idle machine.
- **Credit:** AI. **Similar to:** the original benchmark sizes.
- **Outcome:** rejected — started, then stopped at the user's request. **Verdict:** harmful.
- **Why:** The user: "Dont run a 2 day test ... I dont see the point in a 2 days run." Nothing in the long runs tests correctness; they only make timing totals more complete.
- **When:** 11-28 16:53–17:00.

#### 469. Cut the long benchmarks, keep the correctness checks full
<!-- src: 8.47 -->
- **What:** Shrink hydraulic (Fred on 2 full pairs or no full size), decider_pid (40-file sample), Fred (fewer curves), decider (sample only), exact (fewer pairs); keep exact_checks, check_frechet and the BKN answer comparisons full.
- **Credit:** AI — answering "any reason to run the very long run you were suggesting?" **Similar to:** —
- **Outcome:** used — in the revised form set by the user's time limits (see H). **Verdict:** good.
- **Why:** The long runs only made timing totals more complete.
- **When:** 11-28 17:00.

#### 470. A short KTH test
<!-- src: 8.44 -->
- **What:** Replace the 30-hour KTH classification by a subsample (every k-th query) that runs in about 10 minutes.
- **Credit:** user — "Create a short KTH test taht takes 10 minutes to run and use that". **Similar to:** subsampling.
- **Outcome:** used — every = 15: 52 validation, 58 test queries, 8.6 min. **Verdict:** good.
- **Why:** Fits the budget, at a cost: with 52 / 58 queries most method differences are no longer significant, and hilbert.md now says so.
- **When:** 11-28 16:56; 18:34.

#### 471. One Julia process for all KTH runs
<!-- src: 8.45 -->
- **What:** `kth_classify.jl` accepts option groups separated by `--` and runs them all in one process, caching clips by (set, feature, qstep); one replication step saves each run's CSV under its name.
- **Credit:** user — "Don't do restarts then. Make the test using a single Julia program that do not start for every subtest." **Similar to:** avoiding Julia start-up and compilation.
- **Outcome:** used — 11 runs in one process. **Verdict:** good.
- **Why:** Avoids repeated compilation and clip loading; the AI verified that `--` reaches ARGS.
- **When:** 11-28 16:59–17:05.

#### 472. An odd KTH stride (every 15th, not 16th)
<!-- src: 8.46 -->
- **What:** Sample KTH queries with an odd stride.
- **Credit:** AI. **Similar to:** stratified sampling.
- **Outcome:** used. **Verdict:** good.
- **Why:** Every 16th sampled only condition d1, because each person's clips of an action are its 4 conditions in a row.
- **When:** 11-28 18:34.

#### 473. Truncated hydraulic curves for the exact distance
<!-- src: 8.49 -->
- **What:** `exact_curves.jl hydraulic [CYCLES]` reads only the first N vertices (`Iterators.take(eachline(path), cycles)`), tagging outputs by size.
- **Credit:** AI. **Similar to:** the Fred hydraulic experiment.
- **Outcome:** used. **Verdict:** minor.
- **Why:** Runs the exact distance at the same truncated sizes as Fred within the budget.
- **When:** 11-28 17:04–17:07.

#### 474. Compare with Fred on hydraulic only up to 200 vertices
<!-- src: 8.50 -->
- **What:** Drop Fred at 400 hydraulic vertices.
- **Credit:** AI. **Similar to:** Fred.
- **Outcome:** used. **Verdict:** good.
- **Why:** Fred jumps from 24 s at 200 to 629 s at 400; hydraulic took 16.4 min with it, 299 s without.
- **When:** 11-28 17:45–18:34.

#### 475. Record measured minutes in the help and the docs
<!-- src: 8.51 -->
- **What:** Each benchmark has `:minutes` (measured on an 8-core desktop); the help lists "(N min)"; reproduce.md has a table Benchmark | Reproduces | Size | Steps | Minutes.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** Users know what each step costs.
- **When:** 11-28 17:07–18:34.

#### 476. Archive the disabled old downloader
<!-- src: 8.54 -->
- **What:** Move `examples/datasets/download_data.jl` (disabled because its Geolife converter renumbers trajectories) and `fetch_and_convert_data.sh` to `archive/`; keep `geolife_converter.py`, which setup uses.
- **Credit:** user — "If the old downlaoder is disabled then arcive it." **Similar to:** —
- **Outcome:** used — 74fad65. **Verdict:** good.
- **Why:** `reproduce.rb setup` replaced it.
- **When:** 11-28 18:45–18:52.

#### 477. Storks and characters in setup (the `webpage` part)
<!-- src: 8.55 -->
- **What:** A `webpage` setup part makes `data/birds` (storks from the frechet.xyz mirror, 273 MB, SHA-256 pinned, since the Movebank link now returns HTML) and `data/characters` (from BKN's identical characters), plus geolife and pigeons for the gallery.
- **Credit:** user — "Why not do the birds and pigeons?"; the storks mirror was the AI's find. **Similar to:** the frog benchmark's data source.
- **Outcome:** used — 131 stork and 2859 character curves identical to the old data. **Verdict:** good.
- **Why:** The gallery's inputs become reproducible without the old downloader.
- **When:** 11-28 18:39–19:03.
## G. Documentation and the examples gallery

### G.1 README and docs pages

#### 478. A docs page comparing with Fred in high dimensions
<!-- src: 2.73 -->
- **What:** A Documenter page comparing the package with Fred: inputs, what each method computes, timing tables, why Fred's errors matter (all too low), Julia and Python snippets, reproduction commands and the machine; in the docs navigation.
- **Credit:** user — "I would like a webpage with results for high dimensional data comparing this library impoementation with fRED..." **Similar to:** —
- **Outcome:** used — 3.2.0 (c0f0a41), update 04f51b3; live at `…/dev/high_dimensional/`. **Verdict:** good.
- **Why:** Publishes the speed and correctness results.
- **When:** 11-27 13:49–14:38.

#### 479. A high-dimensional headline at the top of the README
<!-- src: 2.77 -->
- **What:** A bold "High-dimensional curves, fast and exact." paragraph at the top of the README and a link from the docs home page, plus a link to the source file because the docs URL returned 404 until the next deploy.
- **Credit:** user — "update the main readme with a link to the high dimensions thingy. This should be in the top". **Similar to:** —
- **Outcome:** used — 3.2.0. **Verdict:** minor.
- **Why:** Advertises the main new strength.
- **When:** 11-27 14:11.

#### 480. A GitHub Pages site for the repository
<!-- src: 2.78 -->
- **What:** The user asked whether a GitHub Pages site would be useful.
- **Credit:** user — "sould it be useful to have a github pages for this repostiroy ?" **Similar to:** Documenter `deploydocs`.
- **Outcome:** rejected — it already existed. **Verdict:** useless.
- **Why:** `docs/make.jl` already deploys the Documenter site to `gh-pages` on every push to `main`. (Later, the gallery was added there; see below.)
- **When:** 11-27 14:11–14:12.

#### 481. Remove claims beyond the measurements before publishing
<!-- src: 2.80 7.75 -->
- **What:** Read public pages through and remove claims that go beyond the measurements: "bounds meet exactly" on the hydraulic curves (inferred from equal times, not measured); later "the fastest published decider"; qualify "never wrong" (holds under the 1e-11 accuracy assumption, `kernel=` can lose it by cancellation); soften hypotheses; say DP timings are not algorithm comparisons and that the order-free baseline wins.
- **Credit:** AI — the 3.2.0 pass; the later pass by an advisor (AI reviewer) and the AI. **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** The pages state only measured facts.
- **When:** 11-27 14:37; 11-28 12:44–13:32.

#### 482. A detailed list of all algorithms (README, then `algorithms.md`)
<!-- src: 3.2 -->
- **What:** Six tables listing every exported function (continuous Fréchet exact / decider / compute / approx / refinement, VE-retractable, discrete Fréchet and DTW, sweep distance, simplification, morphings), with running times from the docstrings and a citation of Har-Peled–Raichel (arXiv:1202.5610); argument lists checked against the source.
- **Credit:** user — "The readme needs to be significantly more detailed - with a detailed list of all the implemented algorithms". **Similar to:** —
- **Outcome:** used — 103e584; then moved out of the README into `docs/src/algorithms.md` (3589613). **Verdict:** minor.
- **Why:** The list was wanted, but large tables on the GitHub front page were not.
- **When:** 11-27 17:48–17:56.

#### 483. Fix the template badges
<!-- src: 3.3 -->
- **What:** Badges pointed to the placeholder `YourUserNameOnGithub`; changed to `sarielhp` and a documentation badge added.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — 103e584. **Verdict:** minor.
- **Why:** The badges were broken.
- **When:** 11-27 17:50.

#### 484. Installation and quick start on their own pages
<!-- src: 3.4 -->
- **What:** Move installation to `docs/src/installation.md` and the quick start (2D example, high-dimensional `Vector`-point example, what a `Morphing` holds) to `docs/src/quickstart.md`, in the navigation after Home; run the examples to verify the values in comments.
- **Credit:** user — "The installation and quick start should be in their own files...". **Similar to:** —
- **Outcome:** used — 103e584. **Verdict:** good.
- **Why:** Keeps the README focused; the docs built without warnings and the values matched.
- **When:** 11-27 17:53–17:56.

#### 485. A task-to-function guide
<!-- src: 3.5 -->
- **What:** A short guide from task to function, first in the README, then moved to the quick start.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** Helps users choose among many exported functions.
- **When:** 11-27 17:50, 17:54.

#### 486. A short README with a general introduction
<!-- src: 3.6 -->
- **What:** README cut to about 60 lines: introduction (person–dog intuition, low and high dimension), a performance paragraph, a features list, a bold website link, documentation links, a research-project paragraph.
- **Credit:** user — "The readme has to start with a more general short introduction ... The readme should be relatively short. Add to it a link to the pages version". **Similar to:** —
- **Outcome:** used — 3589613, pushed on "push". **Verdict:** good.
- **Why:** A short front page.
- **When:** 11-27 17:59–18:03.

#### 487. Links between the docs site and GitHub
<!-- src: 3.7 -->
- **What:** A Documenter footer linking "FrechetDist.jl on GitHub" on every page and a "Source code" link on the home page; also an `example_higher/` section on the examples page (the AI's addition).
- **Credit:** user — "Add to the pages a link back to the github". **Similar to:** —
- **Outcome:** used — 3589613. **Verdict:** minor.
- **Why:** Navigation between site and repository.
- **When:** 11-27 18:00–18:03.

#### 488. A Hilbert-space guide in BCG's docs
<!-- src: 3.73 -->
- **What:** New BCG page `docs/src/hilbert.md` with `@example` blocks, references and changelog entry; helper names exported through BCG's `Extras` module and listed in the exported-names test; JET entries for `dist(VPoint)`, `local_frame`, `geom_length`.
- **Credit:** AI — following BCG conventions. **Similar to:** —
- **Outcome:** used — BCG 88f3fc3. **Verdict:** minor.
- **Why:** The gate passed (tests including LTS, JET on 25 entry points, docs build).
- **When:** 11-27 19:12–19:17.

#### 489. Document `frechet_c_compute_bisect` and the boundary rules
<!-- src: 5.80 -->
- **What:** Add `frechet_c_compute_bisect` to the docs index, algorithms table and quick start; mention the boundary rules and the bisection; update `examples/cpp_compare/README.md` (0.114 / 0.117 / 0.861 s, ratios 0.44 / 0.30 / 0.55, faster on 30 / 39 / 26 of 40 files, slower on the easiest l = −1 files); leave the changelog for the release.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** Keeps the docs current.
- **When:** 11-28 06:53–07:23.

#### 490. Pages for the new decider, exact distance and Hilbert machinery
<!-- src: 7.74 -->
- **What:** `docs/src/decide.md`, `exact.md` (kinetic sweep checked against code comments), `hilbert.md` (machinery, usage, accuracy, KTH experiments with p-values, costs); linked from the algorithms table, index, README, changelog v3.4.0 and the `example_higher` README.
- **Credit:** user — asked for a page explaining the new machinery and pages for the last 24 hours' work. **Similar to:** —
- **Outcome:** used — committed in bda088f. **Verdict:** good.
- **Why:** The docs build clean.
- **When:** 11-28 11:34–13:34.

#### 491. Build the docs in a scratch environment to check cross-references
<!-- src: 7.76 -->
- **What:** Build the docs in a scratchpad environment, regenerating a stale Manifest, to check that the new cross-references resolve.
- **Credit:** AI. **Similar to:** the CI docs build.
- **Outcome:** used. **Verdict:** minor.
- **Why:** No warnings apart from deployment.
- **When:** 11-28 11:56.

#### 492. Document every non-library file
<!-- src: 8.28 8.29 -->
- **What:** `docs/src/reproduce.md` documents the replication script and maps each table to its benchmark; `docs/src/repository.md` describes every file outside `src/`; `examples.md` gets per-file tables; each example script lacking one gets a description header (19 files plus two Geolife download files) matching the docs table.
- **Credit:** user — document the scripts in the docs; "embedd these descriptions in the example files themselves if they are missing a descriptioni"; the dedicated page was an AI reviewer's suggestion. **Similar to:** —
- **Outcome:** used — enforced by the docs-coverage check (F). **Verdict:** good.
- **Why:** Files describe themselves and agree with the docs; the docs build clean.
- **When:** 11-28 16:18–16:25.

### G.2 Only reproducible numbers in the docs

#### 493. A table or figure that cannot be reproduced is invalid
<!-- src: 8.32 -->
- **What:** Every table, figure or measured claim in the docs must come from the replication scripts; regenerate the underlying data rather than copy it, and delete what cannot be reproduced, after the replication run.
- **Credit:** user — "a figure or table that can not be duplciated is invalid. Delete it, and figure out how to regenrate it ... Do the deletion after replication." **Similar to:** —
- **Outcome:** used — all docs tables replaced from the generated `tables.md`; claims such as the hydraulic "static points" column, "Fred takes hours", memory claims and `-march=native` counts removed. **Verdict:** good.
- **Why:** The docs now carry only measured, regenerable numbers.
- **When:** 11-28 16:31–16:32; 18:12–18:18.

#### 494. Sweep the prose for measured numbers
<!-- src: 8.33 -->
- **What:** Find every measured number in prose (times, speed-ups, accuracies, p-values) and map it to a step or mark it for deletion; e.g. decide.md's "High dimensions" replaced by hilbert_timing coordinate times, hilbert.md's frame-distance and memory claims deleted.
- **Credit:** AI — to apply the user's rule. **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** Needed to apply the rule above.
- **When:** 11-28 16:32–16:36.

#### 495. Recheck each claim while rewriting the docs
<!-- src: 8.52 -->
- **What:** Check claims one by one against the new run: the one Berlin pair where Dijkstra wins (0.127 vs 0.117 ms), losses of at most a few ms, the confusion matrix (every query assigned to boxing), point-type thresholds, mocap missing all jumps↔walks, nearest-neighbour counts, slow cpp_compare offset groups (≤ 5 ms each).
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** Caught wrong wording ("most queries" → every query) and confirmed the thresholds still held.
- **When:** 11-28 18:13–18:18.

#### 496. Move old running times out of the changelog into an archive page
<!-- src: 8.53 -->
- **What:** Move every running time and speed-up from release notes v3.0.0–v3.3.0 to `docs/archive/old_running_times.md`, titled "Archive of old running times", linked from the changelog.
- **Credit:** user — the AI flagged the numbers; the user decided: "Remove them into docs/archive/ file and refer to them from the chagnelog.md ...". **Similar to:** —
- **Outcome:** used — bda088f. **Verdict:** good.
- **Why:** Keeps the history while making clear these numbers are not reproduced.
- **When:** 11-28 18:34–18:44.

### G.3 The examples gallery

#### 497. Archive `put_on_web`; publish the gallery on GitHub Pages
<!-- src: 8.56 -->
- **What:** Archive the local `put_on_web` / `web_build_index` scripts and generate the examples gallery into a subdirectory of gh-pages, linked from the docs, if its size is acceptable.
- **Credit:** user — "archive scirpts/put_on_web. If what it generates is of acceptable size, then this should be now generated into the github pages in some subdirectory". **Similar to:** —
- **Outcome:** used — scripts archived; gallery code in 278d702, deployed to gh-pages as 706ee18 ("gallery based on 278d702"). **Verdict:** good.
- **Why:** `put_on_web` copied all of `output/` (233 MB of logs, source copies, a machine description) to the web.
- **When:** 11-28 18:56–19:03.

#### 498. Publish only if the gallery is under about 100 MB
<!-- src: 8.57 -->
- **What:** Measure a fresh build, counting only files actually used, and publish only if it is reasonably small (target under 100 MB), since gh-pages is cloned with the repository (21 MB then).
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** The old gallery was 236–375 MB, mostly mp4, PDFs, PNGs and GIFs.
- **When:** 11-28 19:03–19:05.

#### 499. Shrink media: drop PDFs, shrink GIFs, re-encode mp4
<!-- src: 8.58 -->
- **What:** Drop PDFs (pages show PNGs), drop or shrink GIFs, re-encode videos at a lower bitrate.
- **Credit:** AI. **Similar to:** standard media optimization.
- **Outcome:** rejected — superseded by the user's player idea (PDFs and GIFs were dropped anyway). **Verdict:** minor.
- **Why:** It would have reached under 100 MB, but the user preferred no videos at all.
- **When:** 11-28 19:05–19:08.

#### 500. An HTML player instead of videos
<!-- src: 8.59 -->
- **What:** Drop the mp4s; `examples/webpage/player.js` draws the morphing (curves, leash, controls) from a small data file; the refinement GIF becomes a slideshow; GIFs and PDFs dropped.
- **Credit:** user — "drop the mp4 all together, instead have a html player show the morphing. Drop the gifs as well. I think the pdfs can also be dropped." **Similar to:** —
- **Outcome:** used — tested in headless Chromium, no JS errors. **Verdict:** good.
- **Why:** Videos were about half the gallery (130 MB).
- **When:** 11-28 19:08–20:00.

#### 501. Compress PNGs and remove duplicate data
<!-- src: 8.60 -->
- **What:** Compress PNGs with pngquant (to about a third, no visible loss), stop producing `diagram_3d.png` (12 MB, not shown), and make the "morphing as morphing" animation reuse the Fréchet animation data.
- **Credit:** AI. **Similar to:** standard asset optimization.
- **Outcome:** used — 134 MB → about 48 MB (at 37 of 41 examples). **Verdict:** good.
- **Why:** PNGs were 85 of 113 MB; animation data 26 MB with duplicates.
- **When:** 11-28 19:53–20:09.

#### 502. Deploy the gallery into `gallery/` on gh-pages
<!-- src: 8.61 -->
- **What:** `examples/webpage/deploy_gallery.rb` copies `output/gallery/` to `gallery/` on gh-pages; Documenter deploys replace only their own folders, so it survives.
- **Credit:** AI. **Similar to:** Documenter deploys.
- **Outcome:** used — committed in 278d702; gh-pages commit 706ee18 adds `gallery/` beside `dev/`. **Verdict:** good.
- **Why:** Lets the gallery live beside the docs site.
- **When:** 11-28 19:12; deployed 20:27.

#### 503. MathJax 3 over https
<!-- src: 8.62 -->
- **What:** Example pages loaded MathJax from a dead http:// address; switch to MathJax 3 over https.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** Browsers block mixed content on https sites.
- **When:** 11-28 19:03.

#### 504. Test the pages in headless Chrome in real time
<!-- src: 8.63 -->
- **What:** Screenshot pages headlessly, check animation progress in real time through the Chrome DevTools protocol (headless virtual time may not drive requestAnimationFrame), and capture JS and missing-file errors.
- **Credit:** AI. **Similar to:** standard browser testing.
- **Outcome:** used. **Verdict:** good.
- **Why:** Confirmed the players run with no errors on any page.
- **When:** 11-28 19:55–20:00.

#### 505. Remove stray path checks in the example functions
<!-- src: 8.64 -->
- **What:** Remove path checks left inside example functions; the generator checks the new paths.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** Missed by the earlier output-path change.
- **When:** 11-28 19:20, 19:41.

#### 506. Fall back to the exact algorithm when refinement explodes
<!-- src: 8.65 -->
- **What:** Example 35 (zig-zags of 15 and 16 vertices) makes `frechet_c_compute` take 947 s and 10 GB against 3 s for the exact algorithm; fall back to the exact algorithm when refinement grows too much.
- **Credit:** AI. **Similar to:** `frechet_c_compute_exact`.
- **Outcome:** rejected — user: "keep it as it is - it is a record of the limits of the old algorithm". **Verdict:** unknown.
- **Why:** Not a regression (v3.0.0 / 3.0.1 also fail within 150 s); the user keeps the old algorithm as is.
- **When:** 11-28 19:41–20:06.

#### 507. Regenerating example 35 is an explicit, discouraged option
<!-- src: 8.66 -->
- **What:** By default page 35 shows the curves, the exact distance and its time with a note; the full page needs `generate_examples.jl full35`, discouraged in the header, the page note and the docs. A `slow35` timing option was added and then removed.
- **Credit:** user — "make regenerating 35 an explicit option and discourage it". **Similar to:** —
- **Outcome:** used. **Verdict:** good.
- **Why:** Keeps the gallery build fast while keeping the record.
- **When:** 11-28 20:01–20:07.

#### 508. Show the exact distance and three timings on every example page
<!-- src: 8.67 -->
- **What:** Every example page and the gallery index show the exact distance and the times (after compilation) of `frechet_c_compute_exact`, `frechet_c_compute` and the VE algorithm.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used. **Verdict:** minor.
- **Why:** Shows the old algorithm's limits next to the exact one.
- **When:** 11-28 20:01–20:07.

#### 509. Document `frechet_c_compute` as the older algorithm
<!-- src: 8.68 -->
- **What:** Fix the docstring (it called the function exact; it works to a tolerance), add a warning recommending `frechet_c_compute_exact` or `frechet_c_compute_bisect` and citing example 35 (16 min, 10 GB), and update README, index, quick start, algorithms page and changelog.
- **Credit:** user — "say epxlicitly this is the old version, and people should use the exact version instead ... there are examples where its performance is catasrophicly bad". **Similar to:** —
- **Outcome:** used — 278d702. **Verdict:** good.
- **Why:** The docs had recommended it as "usually the fastest way to the distance on large curves".
- **When:** 11-28 20:08–20:09.

#### 510. This document
<!-- src: 8.70 -->
- **What:** Read the whole session and write `docs/private/ideas.md`, listing every idea considered, whether it helped, whether it was used or rejected and why, with credit and similarity.
- **Credit:** user. **Similar to:** —
- **Outcome:** used — this file. **Verdict:** unknown.
- **Why:** Requested at the end of the session.
- **When:** 11-28 20:12.
## H. Process and working rules

#### 511. Time on an idle machine, one job at a time
<!-- src: 1.63 2.29 4.2 6.1 7.54 -->
- **What:** Run the gate and timing jobs one after another; do not edit working trees a benchmark loads; stop and rerun a timing that overlapped other load (the BCG release gate, frog's benchmark); discard timings from parallel batches (e.g. test_diff 349 s, gauss 306 s).
- **Credit:** AI — with an advisor (AI reviewer) on the last point. **Similar to:** fair benchmarking practice; the "fair C++ benchmarks" memory note.
- **Outcome:** used. **Verdict:** good.
- **Why:** Clean timings: gates run alongside did not disturb per-pair times (113–114 s), but contaminated timings were found and removed from the docs; repeated geolife runs still varied 16.5–19.8 s.
- **When:** 11-26 19:15–19:35; 11-27 11:02–14:19, 20:00; 11-28 00:21, 02:52, 07:23–08:01, 10:35–13:25.

#### 512. Benchmark Julia single-threaded against single-threaded C++
<!-- src: 6.35 7.11 -->
- **What:** `JULIA_NUM_THREADS=auto` meant 16 threads, and `frechet_c_compute_exact` builds its tables with threads; rerun exact with `julia -t 1` and from then on run all testing and benchmarking with `-t 1`.
- **Credit:** user — "that seems aamzingly fast, no?" and "Do testing from now only on the version that is not multi-threaded."; the AI found the threads. **Similar to:** fair-benchmark methodology.
- **Outcome:** used — a standing rule and memory note. **Verdict:** good.
- **Why:** Exact totals rose 90.97 → 119.95 s; geolife 36.16 s vs frog 30.03 s, so the earlier claim "beats frog in mean on every set" was wrong; the README was corrected.
- **When:** 11-28 09:12–09:39.

#### 513. Kill background runs by PID, not `pkill -f`
<!-- src: 4.90 8.69 -->
- **What:** Find benchmark processes with `ps | grep "[c]pp_compare/fd_bench"` and kill the specific PID.
- **Credit:** AI — after its own mistakes. **Similar to:** standard shell practice.
- **Outcome:** used. **Verdict:** minor.
- **Why:** `pkill -f` matched the AI's own shell command line and killed it (exit 144), twice.
- **When:** 11-27 23:10; 11-28 15:59, 18:34.

#### 514. At most 10 minutes per benchmark, about an hour in all
<!-- src: 8.48 -->
- **What:** Resize every benchmark to at most 10 minutes and the whole run to about an hour while keeping them valid: decider on sample40 only; decider_pid on sample10; distance 100 pairs per set; exact 50; Fred PEMS 1–10 and KTH 1–5; hydraulic at 50 / 100 / 200 plus ours alone on the full 2205; KTH every 15th.
- **Credit:** user — "keep each such test to 10 minutes ... while keeping them valid demsontration and tests"; "So veral ltesting time should be at most, say, an hour." **Similar to:** —
- **Outcome:** used — about 47 minutes in all, each step ≤ 8.6 min; memory note saved. **Verdict:** good.
- **Why:** Measured minutes: checks 0.3, decider 2.3, decider_pid 5.3, distance 4.4, exact 6.8, fred 8.2, hilbert 3.3, hydraulic 5.0, kth 8.6, mocap 0.9, points 1.5.
- **When:** 11-28 17:02; 18:34.

#### 515. Plan, independent review, revise, then implement
<!-- src: 3.48 -->
- **What:** Write a plan for the BCG changes, have Fable review it against both codebases with evidence labels ([run] / [read] / [reasoned]), revise, then implement.
- **Credit:** user — "Make the plan ... Then have Fable review it. Then modify it according to the fable review, and then implement it." **Similar to:** design review.
- **Outcome:** used. **Verdict:** good.
- **Why:** The review found four blocking defects (B1–B4) and a wrong precision claim before any code was written.
- **When:** 11-27 18:41–19:07.

#### 516. Profile before optimizing
<!-- src: 7.13 -->
- **What:** Profile the narrow listing and then the whole function to find the real cost before optimizing.
- **Credit:** AI. **Similar to:** standard methodology.
- **Outcome:** used. **Verdict:** good.
- **Why:** Showed that `pt_span` square roots dominated; led to 4.07 s → 1.91 s.
- **When:** 11-28 09:47–09:49.

#### 517. Measure feasibility before building
<!-- src: 6.22 -->
- **What:** Count how many vertices lie within the radius of each segment on the slow pair before trying a local listing.
- **Credit:** AI. **Similar to:** pre-implementation measurement.
- **Outcome:** used. **Verdict:** good.
- **Why:** Killed the local-listing idea at once (89% within the radius).
- **When:** 11-28 08:04.

#### 518. Prototype in the scratchpad before committing a session to it
<!-- src: 6.25 -->
- **What:** Build a measured prototype outside the library to see whether the table-free route can beat frog's 2.2 s, then check it on 160 and then all 1510 pairs.
- **Credit:** AI. **Similar to:** spike / prototype practice.
- **Outcome:** used. **Verdict:** good.
- **Why:** Produced the 4.1 s and 1509 / 1510 data that framed the adoption decision.
- **When:** 11-28 08:05–08:24.

#### 519. ENV-read constants keep their precompiled value
<!-- src: 5.4 -->
- **What:** In Julia, a `const` read from an environment variable keeps its precompiled value; parameter sweeps must edit the source between runs and reset it afterwards.
- **Credit:** AI — a lesson saved to memory. **Similar to:** Julia precompilation behaviour.
- **Outcome:** used — memory note `julia-env-const-precompile.md`. **Verdict:** good.
- **Why:** The ENV-driven levels experiment (`FD_LAZY_LEVELS`) had been invalidated by stale constants.
- **When:** 11-28 03:39, 04:25.

#### 520. A/B overrides must use the exact method signature
<!-- src: 5.75 -->
- **What:** When overriding a method with `@eval` for an A/B test, use the exact typed signature.
- **Credit:** AI — a lesson from a failure. **Similar to:** Julia multiple dispatch.
- **Outcome:** used. **Verdict:** minor.
- **Why:** An untyped override did not replace the typed method, invalidating an A/B test.
- **When:** 11-28 07:23.

#### 521. Bit-for-bit snapshot comparison after every numerical change
<!-- src: 2.6 -->
- **What:** After each numerical change, run `ruby test/snapshots/compare.rb REV` against HEAD (golden 274 + golden_ext 1260 entries) to show static-point results are unchanged.
- **Credit:** other (repository rule, AGENTS.md) — applied by the AI. **Similar to:** golden / snapshot testing.
- **Outcome:** used — throughout. **Verdict:** good.
- **Why:** Caught the 1-ulp changes in the `frechet_width` refactor and certified the other changes as bit-identical.
- **When:** 11-26 19:48, 21:42; 11-27 13:10, 13:45.

#### 522. Separate "results unchanged" from "speed unchanged"
<!-- src: 1.49 -->
- **What:** Answering the user's "So there is no performance degregation and this si a clear upgrade ... Right?": snapshots show results are unchanged, but speed needs a timing benchmark, and the BCG branch alone gives no high-dimensional speed-up until FrechetDist accepts other point types.
- **Credit:** AI. **Similar to:** —
- **Outcome:** used — led to the BCG before/after benchmark and the refactor plan. **Verdict:** good.
- **Why:** Prevented an unverified claim; point creation was still slower with Vectors up to about D = 512.
- **When:** 11-26 18:49.
## Lessons

These are drawn only from the entries above; the numbers refer to them.

- **Timings are only as good as the setup.** Julia ran with 16 threads against single-threaded C++ until the user doubted a result; with `-t 1` the exact totals rose from 90.97 to 119.95 s, and the claim "beats frog in mean on every set" turned out to be wrong (512). Timings taken during other load had to be discarded (511).
- **Do not extrapolate running times.** The hydraulic time extrapolated from two truncated sizes was 15 s; the real run took 231 s, and Fred took 6.3 h (356). Claims inferred rather than measured, such as "bounds meet exactly", were removed before publishing (481), and the user's rule that a table which cannot be reproduced is invalid (493) led to rebuilding every docs table from one script.
- **Bit-for-bit snapshots catch what tests miss.** Even a one-line wrapper around a static `@fastmath` kernel changed 17 to 21 of 300 results by 1 ulp (230); the snapshot comparison (521) caught it, and Vector points got their own methods instead.
- **Measure before building, and profile before optimizing.** A feasibility count (89% of vertices within the radius) ended the local-listing idea in minutes (517); a scratch prototype gave the numbers that decided the table-free route (518); profiling found the square-root cost behind 4.07 s → 1.91 s (516). Guessed bottlenecks did not hold up: sorting was not the bottleneck (161), and fusing the listing loops made it slower, 2.34 s against 2.03 s (164).
- **Asymptotic guarantees should not be traded for convenience.** A plain array for the kinetic sweep order broke the O(log n) bound and was reverted at the user's insistence (128); a fast path that could silently return a wrong answer from the reference function was refused (158).
- **Many cheap pruning ideas lose to their own overhead.** The first form of the boundary rules gave the same answers more slowly, 248 → 273 ms (44); a later form, limited to boxes with few cells on their sides, was kept and beat the C++ decider (46). The same pattern recurs in topic A among the filters, classifiers and schedules marked useless or harmful.
- **New point types need their own checks.** The tables path on virtual points was wrong by up to 8.6% on near-duplicate vertices and was replaced by decider bisection (304).
- **An independent review before implementing pays off, but reviewers are not always right.** The Fable review found four blocking defects before any code was written (515); yet reviewer suggestions such as `VPoint <: AbstractVector` with a throwing `size` (284) and length-normalized DTW (335) were rejected or failed.
- **Fit the test suite to a budget.** A two-day full replication was stopped as pointless (468); the suite was cut to about 47 minutes, each step at most 8.6 minutes (514). The price is statistical power: the short KTH test has 52 and 58 queries, too few to separate most methods (470).

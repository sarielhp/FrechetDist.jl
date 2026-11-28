# Ideas ranked by interest and impact

This file groups and ranks the 522 ideas listed in [ideas.md](ideas.md), which records one four-day session on FrechetDist.jl 3.2–3.4 and BasicCompGeometry. It is derived from that file alone. Credits, outcomes and verdicts are copied unchanged, and the numbers in the group descriptions come from the entries.

**Groups.** A group collects closely related ideas: one mechanism, one problem attacked several ways, an idea with its follow-ups, or a fix and its reversal. Groups may cross the topic sections of ideas.md. Each idea is in exactly one group, and the members of a group are listed by importance.

**Ranking.** Groups are ranked by *impact*: the effect on the released library's speed, correctness and capability, and on the trustworthiness of the published numbers. They are also ranked by *interest*: research value, novelty, surprise, and how much a failure taught. A rejected or harmful idea can rank high if it was instructive, and routine housekeeping ranks low. The rankings are judgments, not measurements.

**Reading the entries.** A member line gives the idea number and title (linked to its entry in ideas.md), then its credit, its outcome and verdict, and its role in the group. In the table, Credit counts the members' credit labels (for example "AI 5; user 2"), and Outcome is a single label or "mixed (…)" with counts.

## Ranking at a glance

| Rank | Group | Ideas (count) | Credit | Outcome |
|---|---|---|---|---|
| 1 | [Recursive box search over per-curve bounding-box trees](#1-recursive-box-search-over-per-curve-bounding-box-trees) | 11 | AI 10; user 1 | mixed (9 used; 1 tried, not used; 1 used then reverted) |
| 2 | [Boundary rule and arc-length skipping](#2-boundary-rule-and-arc-length-skipping) | 5 | AI | mixed (3 used; 1 rejected; 1 used then reverted) |
| 3 | [Generic point type: Vector points for high dimensions](#3-generic-point-type-vector-points-for-high-dimensions) | 9 | AI 5; user 4 | mixed (8 used; 1 rejected) |
| 4 | [Table-free exact default with an independent reference](#4-table-free-exact-default-with-an-independent-reference) | 7 | AI | mixed (6 used; 1 rejected) |
| 5 | [Exact distance by Har-Peled and Raichel](#5-exact-distance-by-har-peled-and-raichel) | 7 | AI 4; user 2; Alt–Godau 1 | mixed (6 used; 1 rejected) |
| 6 | [Bisection with the fast decider (frechet_c_compute_bisect)](#6-bisection-with-the-fast-decider-frechet_c_compute_bisect) | 5 | AI | used |
| 7 | [Against Fred on real high-dimensional data](#7-against-fred-on-real-high-dimensional-data) | 13 | AI 10; user 3 | used |
| 8 | [Independent Alt-Godau checker: Fred is too low](#8-independent-alt-godau-checker-fred-is-too-low) | 3 | AI | mixed (2 used; 1 pending) |
| 9 | [Fair benchmarking against the C++ codes](#9-fair-benchmarking-against-the-c-codes) | 11 | AI 6; user 5 | used |
| 10 | [Invalid measurements and how they were caught](#10-invalid-measurements-and-how-they-were-caught) | 7 | AI 6; user 1 | mixed (6 used; 1 tried, not used) |
| 11 | [One script to replicate every benchmark](#11-one-script-to-replicate-every-benchmark) | 15 | AI 7; AI reviewer 5; user 3 | mixed (14 used; 1 rejected) |
| 12 | [Only reproducible numbers in the docs](#12-only-reproducible-numbers-in-the-docs) | 8 | AI 6; user 2 | used |
| 13 | [Cheap filters ported from BKN](#13-cheap-filters-ported-from-bkn) | 8 | AI | used |
| 14 | [Lazy box trees built on demand](#14-lazy-box-trees-built-on-demand) | 10 | AI 6; user 4 | mixed (9 used; 1 pending) |
| 15 | [ExactTables: vertex-segment parameters computed once](#15-exacttables-vertex-segment-parameters-computed-once) | 5 | AI 3; user 2 | mixed (4 used; 1 rejected) |
| 16 | [Narrow listing of critical values: finding the real cost](#16-narrow-listing-of-critical-values-finding-the-real-cost) | 12 | AI | mixed (7 used; 4 tried, not used; 1 rejected) |
| 17 | [Hilbert spaces through the kernel layer](#17-hilbert-spaces-through-the-kernel-layer) | 10 | AI 5; user 4; AI reviewer 1 | mixed (8 used; 1 pending; 1 used then reverted) |
| 18 | [Sausage-tree decider on Hilbert-space curves](#18-sausage-tree-decider-on-hilbert-space-curves) | 9 | AI 8; user 1 | used |
| 19 | [Near-duplicate vertices on virtual curves](#19-near-duplicate-vertices-on-virtual-curves) | 7 | AI 6; AI reviewer 1 | mixed (5 used; 1 rejected; 1 used then reverted) |
| 20 | [Bit identity and identical machine code as gates](#20-bit-identity-and-identical-machine-code-as-gates) | 7 | AI 4; AI reviewer 1; other 1; user 1 | mixed (6 used; 1 used then reverted) |
| 21 | [Exact tables from distances only](#21-exact-tables-from-distances-only) | 5 | AI 4; AI reviewer 1 | mixed (2 pending; 2 used; 1 used then reverted) |
| 22 | [Sausage trees: a dimension-free shape](#22-sausage-trees-a-dimension-free-shape) | 12 | AI 9; user 3 | mixed (10 used; 1 rejected; 1 tried, not used) |
| 23 | [Testing the decider in high dimension](#23-testing-the-decider-in-high-dimension) | 10 | AI 6; user 4 | mixed (8 used; 2 pending) |
| 24 | [The sausage walk and Frechet bounds per node](#24-the-sausage-walk-and-frechet-bounds-per-node) | 10 | AI 6; user 4 | mixed (8 used; 1 pending; 1 rejected) |
| 25 | [The exact Alt-Godau decider in the library](#25-the-exact-alt-godau-decider-in-the-library) | 4 | AI 3; user 1 | used |
| 26 | [Bisection bracket for the exact distance](#26-bisection-bracket-for-the-exact-distance) | 6 | AI | used |
| 27 | [Kinetic sweep robustness](#27-kinetic-sweep-robustness) | 8 | AI | mixed (7 used; 1 used then reverted) |
| 28 | [Extrapolated running times](#28-extrapolated-running-times) | 3 | AI 2; user 1 | mixed (2 used; 1 used then reverted) |
| 29 | [Data and build pitfalls in the comparisons](#29-data-and-build-pitfalls-in-the-comparisons) | 8 | AI 7; user 1 | used |
| 30 | [KTH: the kernel gain did not replicate](#30-kth-the-kernel-gain-did-not-replicate) | 9 | AI 7; AI reviewer 2 | mixed (7 used; 2 tried, not used) |
| 31 | [The kinetic sweep's balanced tree](#31-the-kinetic-sweeps-balanced-tree) | 4 | AI 3; user 1 | mixed (2 used; 1 tried, not used; 1 used then reverted) |
| 32 | [Cross-checking every answer](#32-cross-checking-every-answer) | 6 | AI | used |
| 33 | [Replicating the frog benchmark](#33-replicating-the-frog-benchmark) | 10 | AI 8; user 2 | mixed (9 used; 1 pending) |
| 34 | [The quick dog partition](#34-the-quick-dog-partition) | 4 | AI 3; user 1 | mixed (2 pending; 1 tried, not used; 1 used) |
| 35 | [Fitting the benchmarks into an hour](#35-fitting-the-benchmarks-into-an-hour) | 8 | AI 5; user 3 | mixed (7 used; 1 rejected) |
| 36 | [From the user's testing decider to the library decider](#36-from-the-users-testing-decider-to-the-library-decider) | 5 | AI 3; user 2 | mixed (3 used; 1 rejected; 1 used then reverted) |
| 37 | [Approximate decision by tolerance](#37-approximate-decision-by-tolerance) | 4 | AI 2; user 2 | mixed (2 tried, not used; 1 rejected; 1 used) |
| 38 | [Measuring where the box search spends its time](#38-measuring-where-the-box-search-spends-its-time) | 11 | AI 8; user 3 | mixed (5 pending; 4 used; 2 rejected) |
| 39 | [Independent review before implementing](#39-independent-review-before-implementing) | 1 | user | used |
| 40 | [Compile time at high dimension](#40-compile-time-at-high-dimension) | 10 | AI | mixed (6 rejected; 3 used; 1 pending) |
| 41 | [Distance caching in the Hilbert space](#41-distance-caching-in-the-hilbert-space) | 14 | AI 8; AI reviewer 4; user 2 | mixed (11 used; 2 rejected; 1 pending) |
| 42 | [Decider exactness up to rounding at the distance](#42-decider-exactness-up-to-rounding-at-the-distance) | 5 | AI | mixed (4 used; 1 pending) |
| 43 | [Corner-cutting morphing steps](#43-corner-cutting-morphing-steps) | 4 | AI | mixed (3 used; 1 rejected) |
| 44 | [KTH experiment design](#44-kth-experiment-design) | 9 | AI | used |
| 45 | [DecideCurve: per-curve preparation](#45-decidecurve-per-curve-preparation) | 5 | AI 4; user 1 | mixed (4 used; 1 pending) |
| 46 | [Simplification rounds inside the decider](#46-simplification-rounds-inside-the-decider) | 5 | AI 4; user 1 | mixed (3 used; 1 pending; 1 tried, not used) |
| 47 | [Time-boxed goals to beat the C++ codes](#47-time-boxed-goals-to-beat-the-c-codes) | 2 | user | used |
| 48 | [Matrix columns as points](#48-matrix-columns-as-points) | 11 | AI 8; user 3 | mixed (5 rejected; 5 used; 1 tried, not used) |
| 49 | [Staged FrechetDist refactor for Vector points](#49-staged-frechetdist-refactor-for-vector-points) | 12 | AI 9; AI reviewer 3 | mixed (11 used; 1 rejected) |
| 50 | [Closure of virtual points](#50-closure-of-virtual-points) | 11 | AI 6; AI reviewer 3; user 2 | mixed (8 used; 2 rejected; 1 pending) |
| 51 | [Tree layout and bottom size](#51-tree-layout-and-bottom-size) | 8 | user 5; AI 3 | used |
| 52 | [The older frechet_c_compute and example 35](#52-the-older-frechet_c_compute-and-example-35) | 4 | AI 2; user 2 | mixed (3 used; 1 rejected) |
| 53 | [Static against Vector kernels](#53-static-against-vector-kernels) | 2 | AI 1; user 1 | used |
| 54 | [Type bounds for virtual points](#54-type-bounds-for-virtual-points) | 8 | AI 4; AI reviewer 3; user 1 | mixed (5 used; 2 pending; 1 rejected) |
| 55 | [Validating and timing the Hilbert code](#55-validating-and-timing-the-hilbert-code) | 7 | AI 5; AI reviewer 1; user 1 | mixed (6 used; 1 pending) |
| 56 | [Complexity review of recent code](#56-complexity-review-of-recent-code) | 9 | AI reviewer 8; user 1 | mixed (5 used; 4 rejected) |
| 57 | [Reporting the decider comparison](#57-reporting-the-decider-comparison) | 9 | AI 6; user 3 | used |
| 58 | [Provenance of data and results](#58-provenance-of-data-and-results) | 7 | AI 5; user 2 | used |
| 59 | [CMU motion capture example](#59-cmu-motion-capture-example) | 10 | AI 9; user 1 | mixed (7 used; 2 pending; 1 rejected) |
| 60 | [Finding applications for Hilbert-space Frechet](#60-finding-applications-for-hilbert-space-frechet) | 7 | AI 5; user 2 | mixed (4 rejected; 2 used; 1 pending) |
| 61 | [VPoint implementation details](#61-vpoint-implementation-details) | 6 | AI 2; AI reviewer 2; user 2 | used |
| 62 | [Documentation for the new features](#62-documentation-for-the-new-features) | 7 | AI 3; user 3; AI reviewer 1 | used |
| 63 | [Releasing BCG and FrechetDist together](#63-releasing-bcg-and-frechetdist-together) | 9 | user 5; AI 4 | used |
| 64 | [Example harness and output discipline](#64-example-harness-and-output-discipline) | 3 | user 2; AI 1 | used |
| 65 | [Commits and version numbers](#65-commits-and-version-numbers) | 7 | AI 6; user 1 | used |
| 66 | [Examples gallery on GitHub Pages](#66-examples-gallery-on-github-pages) | 9 | AI 7; user 2 | mixed (8 used; 1 rejected) |
| 67 | [README and docs front page](#67-readme-and-docs-front-page) | 8 | user 6; AI 2 | mixed (7 used; 1 rejected) |
| 68 | [Dependency and compat fixes](#68-dependency-and-compat-fixes) | 5 | AI | used |
| 69 | [Repository cleanup and archiving](#69-repository-cleanup-and-archiving) | 10 | AI 7; user 3 | mixed (9 used; 1 rejected) |
| 70 | [Killing benchmark runs by PID](#70-killing-benchmark-runs-by-pid) | 1 | AI | used |
| 71 | [The ideas file itself](#71-the-ideas-file-itself) | 1 | user | used |

## Groups

### 1. Recursive box search over per-curve bounding-box trees

The engine of the exact decider: the free-space diagram is split recursively into pairs of tree nodes, a box whose pieces are certainly within r is settled from its entry edges in perimeter time, a box that nothing enters is skipped, and only small leaves are swept cell by cell. A profile of the plain sweep (90% of the time in the full sweep, nearly every cell visited) led first to a fixed-block sweep at 0.7–2.9× the C++ time, which the recursion replaced within the hour: hard file 465 → 323 ms, geolife total 53 s → 23 s. It ranks first because every later speed-up of the decider, the bisection and the exact distance runs on top of it. Of the box classifiers tried, ball tests cost about 7% and were removed, and the "empty" test never fired and was dropped.

- [34. Recursive box decomposition over per-curve bounding-box trees](ideas.md#34-recursive-box-decomposition-over-per-curve-bounding-box-trees) — AI; used, good; the recursive decomposition itself, the base of the decider
- [31. Fixed-size block sweep classified by bounding boxes](ideas.md#31-fixed-size-block-sweep-classified-by-bounding-boxes) — AI; used then reverted, good; the fixed-block predecessor that first reached C++ speed
- [30. Profile the hard geolife queries](ideas.md#30-profile-the-hard-geolife-queries) — user; used, good; the profile that showed the sweep visits nearly every cell
- [29. Banded (pruned) free-space sweep](ideas.md#29-banded-pruned-free-space-sweep) — AI; used, minor; the earlier band-pruned sweep, kept for small curves and as the reference
- [35. Skip boxes that nothing enters](ideas.md#35-skip-boxes-that-nothing-enters) — AI; used, minor; why most of the diagram is never examined
- [36. Remove the "empty" classification from both trees](ideas.md#36-remove-the-empty-classification-from-both-trees) — AI; used, good; removes a test that could never fire
- [41. Four-way split of square boxes](ideas.md#41-four-way-split-of-square-boxes) — AI; used, minor; quad split, about 3.5% faster
- [39. Exact "full" test for the smallest boxes (`vertices_within`)](ideas.md#39-exact-full-test-for-the-smallest-boxes-vertices_within) — AI; used, minor; cheap exact all-free test at leaves
- [37. Leaf size for the recursive search (4 or 8)](ideas.md#37-leaf-size-for-the-recursive-search-4-or-8) — AI; used, minor; leaf-size tuning
- [32. Block size for the strip sweep](ideas.md#32-block-size-for-the-strip-sweep) — AI; used, minor; block-size tuning for the strip predecessor
- [38. Ball tests as a second box classifier](ideas.md#38-ball-tests-as-a-second-box-classifier) — AI; tried, not used, harmful; a second classifier that cost more than it settled

### 2. Boundary rule and arc-length skipping

A box's exits are computed directly from single free runs on its sides, and prefix lengths are used to skip edges that are certainly empty or certainly free; the AI said plainly that the rule is BKN's. The first form (idea 44) gave the same answers more slowly (248 → 273 ms). The kept form, limited to boxes with few cells on their sides and using cheap scans, brought the decider sample to 0.114 / 0.117 / 0.861 s against C++ 0.260 / 0.388 / 1.575, and the OV total to 0.9 s against BKN's 11.2 s, with 0 disagreements. It ranks second because it widened an existing lead (the sample had been at 0.176 / 0.148 / 1.34 s) into a clear one, released in 3.3.0. Its failed first form is also the clearest case in the session of a pruning rule losing to its own overhead.

- [46. Boundary rule for box exits from single free runs](ideas.md#46-boundary-rule-for-box-exits-from-single-free-runs) — AI; used, good; the rule that was released; beat the C++ decider
- [47. Arc-length skipping of runs that are certainly empty or certainly free](ideas.md#47-arc-length-skipping-of-runs-that-are-certainly-empty-or-certainly-free) — AI; used, good; arc-length skipping, credited with "a large difference"
- [48. Size limit for the boundary rule (`BOUNDARY_RULE_MAX`)](ideas.md#48-size-limit-for-the-boundary-rule-boundary_rule_max) — AI; used, minor; the size limit that made the rule pay
- [44. Boundary rules for settling mixed boxes, first form](ideas.md#44-boundary-rules-for-settling-mixed-boxes-first-form) — AI; used then reverted, harmful; the first form: same answers, slower
- [49. No dimension gate for the boundary rule](ideas.md#49-no-dimension-gate-for-the-boundary-rule) — AI; rejected, useless; a dimension gate refuted by an A/B run in one process

### 3. Generic point type: Vector points for high dimensions

BCG and FrechetDist were made generic over the point type. Run-time-length Vector points now serve high dimensions, while the SVector path stays bit-identical through an alias. At D = 6000 the hydraulic data compiles in 2.9 s instead of 11–14 min and runs 5–7× faster; at D = 1000 it is 2.3–11× faster. The user asked for the change in BCG as "the correct change", and the AI measured a one-hour prototype before starting the refactor. The memory-packing check (16000 bytes per 1000 2D points, as before) and the backward-compatibility check made the alias safe to release as BCG 0.7.0 and FrechetDist 3.1.0.

- [182. Make BCG and FrechetDist generic over the point type (option B)](ideas.md#182-make-bcg-and-frechetdist-generic-over-the-point-type-option-b) — user; used, good; the change and its measured effect
- [183. Prototype before the full refactor](ideas.md#183-prototype-before-the-full-refactor) — AI; used, good; a measured prototype before the full refactor
- [192. Dimension-free curves: the `AnyDim` marker](ideas.md#192-dimension-free-curves-the-anydim-marker) — user; used, good; one compiled version for every dimension
- [187. `GPntSeq{D,T,P}` with `PntSeq` as an alias](ideas.md#187-gpntseqdtp-with-pntseq-as-an-alias) — AI; used, good; the alias that keeps old code and layout unchanged
- [188. Concrete type parameters, never abstract fields](ideas.md#188-concrete-type-parameters-never-abstract-fields) — AI; used, good; the rule that keeps fields concrete
- [189. Check the 2D memory packing on a mock-up](ideas.md#189-check-the-2d-memory-packing-on-a-mock-up) — user; used, good; proof that 2D packing is unchanged
- [190. Backward-compatibility check on a mock-up](ideas.md#190-backward-compatibility-check-on-a-mock-up) — user; used, good; proof that old user code still works
- [191. Check point lengths against D in the constructor and `push!`](ideas.md#191-check-point-lengths-against-d-in-the-constructor-and-push) — AI; used, good; closes the gap where a point's length could disagree with D
- [193. Measure per-D compile time first, add `AnyDim` only if needed](ideas.md#193-measure-per-d-compile-time-first-add-anydim-only-if-needed) — AI; rejected, unknown; measure-first variant overtaken by the user's matrix-slice argument

### 4. Table-free exact default with an independent reference

The default of frechet_c_compute_exact no longer builds the tables of 40 bytes per pair. It bisects with the fast decider, lists the critical values of the narrow interval from coordinates, and certifies both ends and minimality; it was bit-identical on the 3009 recorded cases and the 1510 benchmark pairs. A quick swap of the reference's certification for the fast decider was refused because it could return a silently wrong answer (idea 158); instead, method = :tables keeps a reference that shares only the free-interval functions with the fast decider, and a fallback to the tables triggered on 44 of 250 near-identical-copy pairs. The scratch prototype gave the numbers that decided adoption: on the slow geolife pair 4.1 s, against 11 s for the library and 2.2 s for frog, and bit-identical results on 1509 of 1510 pairs.

- [168. Table-free default (`method = :auto`), certified by the fast decider](ideas.md#168-table-free-default-method--auto-certified-by-the-fast-decider) — AI; used, good; the released default
- [159. Table-free (streaming) exact prototype](ideas.md#159-table-free-streaming-exact-prototype) — AI; used, good; the prototype that showed the route could work
- [518. Prototype in the scratchpad before committing a session to it](ideas.md#518-prototype-in-the-scratchpad-before-committing-a-session-to-it) — AI; used, good; the process rule behind the prototype
- [170. `method = :tables`: an independent reference decider](ideas.md#170-method--tables-an-independent-reference-decider) — AI; used, good; keeps a reference independent of the code it checks
- [169. Fall back to the tables when the certification fails](ideas.md#169-fall-back-to-the-tables-when-the-certification-fails) — AI; used, good; safety net for inputs where certification fails
- [171. Testset: table-free against tables](ideas.md#171-testset-table-free-against-tables) — AI; used, good; testset guarding the default against the tables
- [158. Trust the fast decider instead of the table checks, quickly](ideas.md#158-trust-the-fast-decider-instead-of-the-table-checks-quickly) — AI; rejected, harmful; the rushed version that was refused

### 5. Exact distance by Har-Peled and Raichel

The exact Fréchet distance by Section 6 of Har-Peled–Raichel. It draws 4N² critical values, binary-searches them with the decider, lists every critical value in the final interval (monotonicity values by a kinetic sweep), and returns the smallest value the decider accepts. It agreed with the oracle to 1.8e-15 and with the independent checker to 3e-15 on PEMS and 5e-14 on KTH, and it shipped in 3.2.0 as frechet_c_compute_exact. It is the package's first distance with no tolerance, and every later fast path was checked against it.

- [117. Exact Fréchet distance by Section 6 of Har-Peled–Raichel](ideas.md#117-exact-fréchet-distance-by-section-6-of-har-peledraichel) — user; used, good; the algorithm, as the user asked
- [116. The three kinds of critical values](ideas.md#116-the-three-kinds-of-critical-values) — Alt–Godau; used, good; the three kinds of critical values it lists
- [119. Sampling weighted by type counts, rejecting invalid monotonicity draws](ideas.md#119-sampling-weighted-by-type-counts-rejecting-invalid-monotonicity-draws) — AI; used, good; uniform sampling over the value types
- [135. Exactly the paper's 4N^2 draws](ideas.md#135-exactly-the-papers-4n2-draws) — AI; used, minor; exactly the paper's sample size
- [118. The `_exact` suffix for slow exact functions](ideas.md#118-the-_exact-suffix-for-slow-exact-functions) — user; used, minor; the naming convention for exact functions
- [132. Profiling inputs that do real work](ideas.md#132-profiling-inputs-that-do-real-work) — AI; used, minor; profiling on inputs that exercise the search
- [149. Measure the listing floor](ideas.md#149-measure-the-listing-floor) — AI; rejected, unknown; a listing-cost measurement cut short by a redirect

### 6. Bisection with the fast decider (frechet_c_compute_bisect)

Plain bisection with the fast decider, starting with a probe at the endpoint distance (which is often the answer); it beat the quick dog partition and was released as frechet_c_compute_bisect in 3.3.0. At BKN's stopping rule it beats BKN in median on all 8 frog sets, with totals of 2.02 s against 13.97 s for BKN and 49.87 s for CGAL. At rtol 1e-14 the total is 2.67 s against 18.98 s for BKN at the same tolerance, with a largest relative error of 5.1e-15. The idea is simple; its value comes from the decider underneath, whose linear-time filters settle most decisions far from the answer.

- [141. `frechet_c_compute_bisect`: the distance by bisection with the fast decider](ideas.md#141-frechet_c_compute_bisect-the-distance-by-bisection-with-the-fast-decider) — AI; used, good; the exported function and its benchmark results
- [142. First probe at the endpoint distance](ideas.md#142-first-probe-at-the-endpoint-distance) — AI; used, good; one decision settles pairs whose answer is the endpoint distance
- [144. Skip the width pass for bisection](ideas.md#144-skip-the-width-pass-for-bisection) — AI; used, minor; skipping a pass bisection rarely uses
- [143. Geometric, then arithmetic midpoints; floating-point stalls](ideas.md#143-geometric-then-arithmetic-midpoints-floating-point-stalls) — AI; used, minor; robust midpoints and stopping
- [145. Testset for `frechet_c_compute_bisect`](ideas.md#145-testset-for-frechet_c_compute_bisect) — AI; used, minor; testset for the new export

### 7. Against Fred on real high-dimensional data

The session took a published experiment (Meintrup–Munteanu–Rohde on 6000-dimensional hydraulic data) and extended it to PEMS-SF (963 dimensions) and KTH video (19200 dimensions), where Fred was both slower and wrong. On PEMS FrechetDist took 29.1 s against 110.2 s for Fred, and Fred was wrong on 7 pairs by up to 3%; on KTH it took 57.1 s against 688 s, and Fred was wrong on 13 pairs. The exact function on 16 threads was 85× faster than Fred on PEMS and 143× faster on KTH (16–17× on one thread), and at the practical tolerance 1e-5 frechet_c_compute was 8.6× and 14× faster. These results are the high-dimensional claims of the docs.

- [350. Look for a published experiment to compare with](ideas.md#350-look-for-a-published-experiment-to-compare-with) — user; used, good; found the one published experiment with reproducible timing
- [352. Reproduce the NeurIPS 2019 hydraulic experiment, truncated](ideas.md#352-reproduce-the-neurips-2019-hydraulic-experiment-truncated) — AI; used, good; reproduction of that experiment on truncated curves
- [353. Run Fred side by side at equal tolerance (about 1e-9 relative, one thread)](ideas.md#353-run-fred-side-by-side-at-equal-tolerance-about-1e-9-relative-one-thread) — AI; used, good; Fred run at matched tolerance on one thread
- [360. PEMS-SF days as curves in ℝ^963](ideas.md#360-pems-sf-days-as-curves-in-ℝ963) — AI; used, good; PEMS-SF as a second dataset
- [361. KTH videos: frames as vertices in ℝ^19200](ideas.md#361-kth-videos-frames-as-vertices-in-ℝ19200) — AI; used, good; KTH video as a third
- [368. Rerun only our side, and add an exact column](ideas.md#368-rerun-only-our-side-and-add-an-exact-column) — AI; used, good; an exact column as the tolerance-free comparison
- [369. Compare at the practical tolerance 1e-5](ideas.md#369-compare-at-the-practical-tolerance-1e-5) — user; used, good; comparison at the practical tolerance
- [359. Search the web for more real high-dimensional data](ideas.md#359-search-the-web-for-more-real-high-dimensional-data) — user; used, good; the search that found PEMS-SF and KTH
- [362. Generic per-set comparison scripts](ideas.md#362-generic-per-set-comparison-scripts) — AI; used, good; one script per program for every dataset
- [354. Several sizes in one process, to compile once](ideas.md#354-several-sizes-in-one-process-to-compile-once) — AI; used, minor; compile once for several sizes
- [363. Fold the download into each `prepare_*.rb`](ideas.md#363-fold-the-download-into-each-prepare_rb) — AI; used, minor; download and convert in one script
- [367. Record the machine and versions with the timings](ideas.md#367-record-the-machine-and-versions-with-the-timings) — AI; used, minor; hardware and versions recorded with timings
- [370. Tolerance suffix in result file names; Fred's tolerance from the environment](ideas.md#370-tolerance-suffix-in-result-file-names-freds-tolerance-from-the-environment) — AI; used, minor; file naming that keeps runs at different tolerances apart

### 8. Independent Alt-Godau checker: Fred is too low

When FrechetDist and Fred disagreed by up to 3% on PEMS, the AI wrote from scratch a textbook Alt–Godau decider that shares no code with the library. It showed that Fred is always too low (below the leash of any matching), while FrechetDist was within 9.9e-10 and never below the true distance. It ranks high because it turned a disagreement into a checked correctness claim about a published tool.

- [364. An independent Alt–Godau checker to arbitrate disagreements](ideas.md#364-an-independent-altgodau-checker-to-arbitrate-disagreements) — AI; used, good; the checker that settled who was wrong
- [366. Report the disagreeing pairs instead of printing FAILED](ideas.md#366-report-the-disagreeing-pairs-instead-of-printing-failed) — AI; used, minor; output that lists the disputed pairs
- [365. Check the checker's starting bound before bisecting](ideas.md#365-check-the-checkers-starting-bound-before-bisecting) — AI; pending, unknown; a pending safeguard for the checker's start bound

### 9. Fair benchmarking against the C++ codes

The user asked to redo the BKN comparison "correctly" and to "report true results". This produced the protocol behind every later timing: one thread, only the decision calls timed, a warm-up, and the minimum of 3 runs. FrechetDist may do, untimed, exactly the precomputation the C++ does at load (BKN §2.1, GIS Cup rules). Mirroring that load-time work took easy queries from up to 8× slower to 0.4–2×, and measuring the C++ load time showed it was as slow as ours. The frog benchmark's in-process drivers follow the same rules.

- [371. Redo the BKN C++ comparison correctly and report true results](ideas.md#371-redo-the-bkn-c-comparison-correctly-and-report-true-results) — user; used, good; the request that started the honest comparison
- [376. Fairness: do all of the C++'s load-time precomputation before timing](ideas.md#376-fairness-do-all-of-the-cs-load-time-precomputation-before-timing) — user; used, good; allow only what the C++ precomputes
- [374. Timing protocol: one thread, decision calls only, best of 3](ideas.md#374-timing-protocol-one-thread-decision-calls-only-best-of-3) — AI; used, good; the timing protocol
- [375. A warm-up pass before timing](ideas.md#375-a-warm-up-pass-before-timing) — user; used, good; warm-up applied to both sides
- [378. Measure and report the C++ load time](ideas.md#378-measure-and-report-the-c-load-time) — AI; used, good; showed the C++ load was just as slow
- [389. Preprocessing is allowed: GIS Cup rules and BKN §2.1](ideas.md#389-preprocessing-is-allowed-gis-cup-rules-and-bkn-21) — user; used, good; the published rules behind untimed preprocessing
- [401. In-process drivers: untimed reading, warm-up, minimum of 3](ideas.md#401-in-process-drivers-untimed-reading-warm-up-minimum-of-3) — AI; used, good; the same protocol for BKN, CGAL and frog
- [388. Plain and prepared benchmark modes; prepare only what the mode uses](ideas.md#388-plain-and-prepared-benchmark-modes-prepare-only-what-the-mode-uses) — AI; used, minor; separate modes so each mode's preparation is visible
- [377. Check whether the C++ caches curves across query files](ideas.md#377-check-whether-the-c-caches-curves-across-query-files) — user; used, minor; checked a suspected caching advantage
- [379. Relabel FrechetDist's preparation time](ideas.md#379-relabel-frechetdists-preparation-time) — AI; used, minor; honest labels for preparation time
- [405. frog's timing protocol for our exact function](ideas.md#405-frogs-timing-protocol-for-our-exact-function) — AI; used, minor; frog's own protocol for the exact comparison

### 10. Invalid measurements and how they were caught

Several measurements were invalid for mechanical reasons. Julia ran with 16 threads against single-threaded C++ until the user doubted a result. With -t 1 the exact totals rose from 90.97 to 119.95 s, and the claim of beating frog in mean on every set was withdrawn. Other cases: timings that overlapped other load were discarded, a script reported 0.0 s of compile time, microbenchmarks gave impossible values, an ENV-read constant kept its precompiled value, and an untyped @eval override replaced nothing. Each would have put a wrong number in the docs.

- [512. Benchmark Julia single-threaded against single-threaded C++](ideas.md#512-benchmark-julia-single-threaded-against-single-threaded-c) — user; used, good; single-threaded runs; a published claim corrected
- [511. Time on an idle machine, one job at a time](ideas.md#511-time-on-an-idle-machine-one-job-at-a-time) — AI; used, good; idle machine, one job at a time
- [355. A separate timed warm-up to keep compile time out of the timings](ideas.md#355-a-separate-timed-warm-up-to-keep-compile-time-out-of-the-timings) — AI; used, good; compile time kept out of timings and reported
- [186. Microbenchmark hygiene: `invokelatest`, `donotdelete`, use the result](ideas.md#186-microbenchmark-hygiene-invokelatest-donotdelete-use-the-result) — AI; used, good; benchmarks that measured nothing
- [519. ENV-read constants keep their precompiled value](ideas.md#519-env-read-constants-keep-their-precompiled-value) — AI; used, good; stale precompiled constants
- [70. `LAZY_LEVELS` sweep](ideas.md#70-lazy_levels-sweep) — AI; tried, not used, unknown; the parameter sweep those constants invalidated
- [520. A/B overrides must use the exact method signature](ideas.md#520-ab-overrides-must-use-the-exact-method-signature) — AI; used, minor; an A/B override that did not override

### 11. One script to replicate every benchmark

examples/benchmarks/reproduce.rb downloads and builds the comparison programs, downloads and converts all data, runs every speed comparison and writes the docs tables. A full run takes about 47 minutes. Much of the design came from an AI reviewer's plan: map each table to its command first, pin upstream code instead of vendoring it, and verify in a fresh copy. The fresh copy found that BKN's pinned commit exists only on the MPI GitLab. It ranks high because every published number now has a command that produces it.

- [444. One script to replicate every benchmark](ideas.md#444-one-script-to-replicate-every-benchmark) — user; used, good; the script
- [445. Map every published table to the command that produced it](ideas.md#445-map-every-published-table-to-the-command-that-produced-it) — AI reviewer; used, good; inventory of tables and their commands
- [448. Stages check / setup / run / tables, selectable benchmarks, `--quick`](ideas.md#448-stages-check--setup--run--tables-selectable-benchmarks---quick) — AI reviewer; used, good; stages, selection and a quick mode
- [446. Commit only our own files; download upstream code pinned](ideas.md#446-commit-only-our-own-files-download-upstream-code-pinned) — AI reviewer; used, good; pinned downloads instead of vendored code
- [456. Verify in a fresh copy made of tracked plus untracked-not-ignored files](ideas.md#456-verify-in-a-fresh-copy-made-of-tracked-plus-untracked-not-ignored-files) — AI reviewer; used, good; clean-room verification
- [447. Commit the frog tools and pair lists with relative paths](ideas.md#447-commit-the-frog-tools-and-pair-lists-with-relative-paths) — AI; used, good; tools committed with relative paths
- [457. Fetch BKN from the MPI GitLab, not the gitlab.com mirror](ideas.md#457-fetch-bkn-from-the-mpi-gitlab-not-the-gitlabcom-mirror) — AI; used, good; a fix found by the clean room
- [449. Setup may stop and ask the user to install tools](ideas.md#449-setup-may-stop-and-ask-the-user-to-install-tools) — user; used, good; stop and ask for missing tools
- [450. Port BKN's characters converter to avoid octave](ideas.md#450-port-bkns-characters-converter-to-avoid-octave) — AI; rejected, useless; converter port dropped for the original
- [451. Fred in a pinned virtual environment inside the work tree](ideas.md#451-fred-in-a-pinned-virtual-environment-inside-the-work-tree) — AI reviewer; used, minor; pinned Fred environment
- [452. CGAL detected optionally](ideas.md#452-cgal-detected-optionally) — user; used, minor; optional CGAL
- [459. Resumable steps with `.log` / `.done` markers](ideas.md#459-resumable-steps-with-log--done-markers) — AI; used, good; resumable steps
- [465. A failed step ends only its own benchmark](ideas.md#465-a-failed-step-ends-only-its-own-benchmark) — AI; used, minor; one failure does not end the run
- [464. Separate C++ and tagged Julia steps for `decider_pid`](ideas.md#464-separate-c-and-tagged-julia-steps-for-decider_pid) — AI; used, minor; fix for a tag that broke pairing
- [475. Record measured minutes in the help and the docs](ideas.md#475-record-measured-minutes-in-the-help-and-the-docs) — AI; used, minor; measured minutes in help and docs

### 12. Only reproducible numbers in the docs

The user's rule was that "a figure or table that can not be duplciated is invalid". Every docs table was replaced from the generated tables.md, and claims with no producing step were deleted (the hydraulic "static points" column, "Fred takes hours", memory claims). Earlier passes had already removed inferred claims such as "bounds meet exactly". Benchmark steps were added for numbers that had none; for example, exact_checks.jl reports 0 differences in 17 s.

- [493. A table or figure that cannot be reproduced is invalid](ideas.md#493-a-table-or-figure-that-cannot-be-reproduced-is-invalid) — user; used, good; the rule
- [494. Sweep the prose for measured numbers](ideas.md#494-sweep-the-prose-for-measured-numbers) — AI; used, good; finding every measured number in prose
- [495. Recheck each claim while rewriting the docs](ideas.md#495-recheck-each-claim-while-rewriting-the-docs) — AI; used, good; claim-by-claim recheck
- [481. Remove claims beyond the measurements before publishing](ideas.md#481-remove-claims-beyond-the-measurements-before-publishing) — AI; used, good; removing claims beyond the measurements
- [496. Move old running times out of the changelog into an archive page](ideas.md#496-move-old-running-times-out-of-the-changelog-into-an-archive-page) — user; used, good; old timings moved to an archive page
- [460. A correctness script for the exact function (`exact_checks.jl`)](ideas.md#460-a-correctness-script-for-the-exact-function-exact_checksjl) — AI; used, good; a step for the exact function's check counts
- [461. Per-pair statistics in the frog summarizer](ideas.md#461-per-pair-statistics-in-the-frog-summarizer) — AI; used, good; a step for per-pair statistics
- [463. More benchmark steps for numbers the docs cite](ideas.md#463-more-benchmark-steps-for-numbers-the-docs-cite) — AI; used, good; more steps for cited numbers

### 13. Cheap filters ported from BKN

The cheap filters BKN runs before the full decision: endpoint distance, farthest bounding-box distance, width upper bound, greedy and adaptive ball walks, and the far-vertex test. A profile had shown 98% of the time in the final decision, because these filters were missing. The endpoint filter alone took the worst case from 63× slower than C++ to 7.8×. The ball walk took characters (10% above d) from 11 to 2.5 ms, and the far-vertex test took geolife (10% below d) from 15 to 4 ms. Order mattered: the far-vertex test slowed "yes" queries when run before the walks, and inside the box search it produced rounding mismatches.

- [15. Study and port BKN's filters](ideas.md#15-study-and-port-bkns-filters) — AI; used, good; the study of BKN's code that produced the stage
- [16. Endpoint distance filter](ideas.md#16-endpoint-distance-filter) — AI; used, good; the cheapest "no"
- [22. Far-vertex test ("vertex with nothing within r") with tree descent](ideas.md#22-far-vertex-test-vertex-with-nothing-within-r-with-tree-descent) — AI; used, good; the strongest "no" filter
- [21. Adaptive greedy ball walk](ideas.md#21-adaptive-greedy-ball-walk) — AI; used, good; the strongest "yes" filter
- [19. Upper-bound filter from curve widths](ideas.md#19-upper-bound-filter-from-curve-widths) — AI; used, good; certified upper bound from widths
- [20. Farthest bounding-box test, C++ style](ideas.md#20-farthest-bounding-box-test-c-style) — AI; used, good; O(1) "yes" from boxes
- [17. Greedy monotone vertex walk](ideas.md#17-greedy-monotone-vertex-walk) — AI; used, minor; simple walk, later superseded by the ball walk
- [23. Order of the filters: far-vertex test only after the walks fail](ideas.md#23-order-of-the-filters-far-vertex-test-only-after-the-walks-fail) — AI; used, good; the order that avoided slowdowns and mismatches

### 14. Lazy box trees built on demand

The user proposed building the box trees top down on demand, as a separate implementation, and lazy trees became the default. On a 40-file sample, lazy trees with all building inside the timing beat C++ (0.68 / 0.38 / 0.85×). Counting the build, they saved 18–39% over eager trees, because only 10–27% of the eager build work is ever done. Building the top in one scan (a box per 128 points) was also the user's idea. Eager trees remain as the thread-safe option.

- [65. Lazy top-down box tree (`LazyBoxTree`)](ideas.md#65-lazy-top-down-box-tree-lazyboxtree) — user; used, good; the lazy tree and its benchmark
- [66. Lazy trees as the default, also for plain calls](ideas.md#66-lazy-trees-as-the-default-also-for-plain-calls) — user; used, good; lazy as the default
- [72. Build the top of the lazy tree in one scan (a box per 128 points)](ideas.md#72-build-the-top-of-the-lazy-tree-in-one-scan-a-box-per-128-points) — user; used, good; one scan for the top part
- [68. Fair lazy-against-eager comparison that counts the build](ideas.md#68-fair-lazy-against-eager-comparison-that-counts-the-build) — AI; used, good; fair comparison that counts the build
- [69. Lazy and eager trees give the same boxes: tests with long curves and random order](ideas.md#69-lazy-and-eager-trees-give-the-same-boxes-tests-with-long-curves-and-random-order) — AI; used, good; lazy boxes equal eager boxes
- [67. Eager BoxTree as the thread-safe prepared curve](ideas.md#67-eager-boxtree-as-the-thread-safe-prepared-curve) — AI; used, minor; the thread-safe eager option
- [71. Instrument the lazy fills](ideas.md#71-instrument-the-lazy-fills) — AI; used, minor; instrumentation of the fills
- [79. NaN marks an unbuilt lazy box](ideas.md#79-nan-marks-an-unbuilt-lazy-box) — AI; used, minor; sentinel instead of flags
- [80. Fill a lazy subtree level by level](ideas.md#80-fill-a-lazy-subtree-level-by-level) — AI; used, unknown; level-by-level fill, not measured
- [83. Use the trees for the approximation algorithms](ideas.md#83-use-the-trees-for-the-approximation-algorithms) — user; pending, unknown; pending: trees for the approximation algorithms

### 15. ExactTables: vertex-segment parameters computed once

The complexity review found that the exact algorithm recomputed vertex–segment parameters for each of about 40 decisions. Tabulating them once cut KTH 2 pairs from 15.2 s to 1.4 s and PEMS 91 pairs from 70 s to 9.7 s, and improved precision as well. Threading the table build, which the user called "a very small change", brought KTH 2 pairs to 0.26 s, bit-identical at 1, 8 and 16 threads. The table-free default of 3.3.0 later made the tables matter less, but they remain the reference path.

- [133. ExactTables: vertex–segment parameters computed once](ideas.md#133-exacttables-vertexsegment-parameters-computed-once) — AI; used, good; the tables
- [137. Thread the O(nm·d) table build](ideas.md#137-thread-the-onmd-table-build) — user; used, good; threaded build, bit-identical
- [134. Bucketed sampling with a q-major table layout](ideas.md#134-bucketed-sampling-with-a-q-major-table-layout) — AI; used, good; fixed a cache-miss slowdown at low dimension
- [136. Unroll type-unstable tuple indexing over `SegTable`](ideas.md#136-unroll-type-unstable-tuple-indexing-over-segtable) — AI; used, minor; type-stability fix for the same slowdown
- [138. Let the code choose its own thread count](ideas.md#138-let-the-code-choose-its-own-thread-count) — user; rejected, useless; a question Julia's fixed thread pool answers

### 16. Narrow listing of critical values: finding the real cost

Speeding up the narrow listing was a sequence of guesses, each checked by measurement: skipping segments with no value in the interval skipped 10274 of 10286 segments, yet the listing still took 5.0 s against 5.4 s. A feasibility count (89% of vertex–segment pairs within the radius) ended the tree-based local listing, and a sorting change gave nothing. Profiling then found the square roots: squared classification and separate loops took the largest geolife pair from 4.07 s to 1.91 s, below frog's 2.2 s; fusing the loops made it slower (2.34 s). The result brought the 8-set exact total to 26.8 s, against 120.0 s with the old tables.

- [160. Narrow listing from coordinates, skipping quiet segments](ideas.md#160-narrow-listing-from-coordinates-skipping-quiet-segments) — AI; used, good; the listing from coordinates that was released
- [162. Squared-distance classification with a margin, one square root per vertex](ideas.md#162-squared-distance-classification-with-a-margin-one-square-root-per-vertex) — AI; used, good; the fix the profile pointed to
- [165. Movement bound for skipping quiet segments](ideas.md#165-movement-bound-for-skipping-quiet-segments) — AI; used, good; the bound that lets segments skip the sweep
- [166. Validate the narrow listing against the full table sweep](ideas.md#166-validate-the-narrow-listing-against-the-full-table-sweep) — AI; used, good; validation against the full sweep
- [163. Separate tight loops for per-segment values](ideas.md#163-separate-tight-loops-for-per-segment-values) — AI; used, minor; loop fission, a small gain
- [516. Profile before optimizing](ideas.md#516-profile-before-optimizing) — AI; used, good; the process rule: profile first
- [161. Sorting as the bottleneck of the listing](ideas.md#161-sorting-as-the-bottleneck-of-the-listing) — AI; tried, not used, useless; the wrong guess
- [164. Fuse the three listing loops](ideas.md#164-fuse-the-three-listing-loops) — AI; tried, not used, harmful; fusion, slower
- [156. Skip listing segments with no monotonicity value in the narrow interval](ideas.md#156-skip-listing-segments-with-no-monotonicity-value-in-the-narrow-interval) — AI; tried, not used, useless; a skip that skipped almost everything and saved little
- [157. List only vertices within the radius of each segment, found with the trees](ideas.md#157-list-only-vertices-within-the-radius-of-each-segment-found-with-the-trees) — AI; rejected, useless; an idea ended by measurement
- [517. Measure feasibility before building](ideas.md#517-measure-feasibility-before-building) — AI; used, good; the process rule: measure feasibility first
- [167. Scan candidates in increasing order instead of binary search](ideas.md#167-scan-candidates-in-increasing-order-instead-of-binary-search) — AI; tried, not used, minor; a search variant not adopted

### 17. Hilbert spaces through the kernel layer

The user asked for "virtual points" so that the Fréchet distance can be computed in infinite-dimensional spaces, provided this costs nothing. In the design, all Hilbert logic lives in the primitive layer (the user's rule), the point type selects the kernel by dispatch (a CGAL-style kernel argument would have wrapped the static fastmath kernels), and HilbertSpace and VPoint live in BCG. Existing point types keep identical compiled code and bit-identical snapshots; the work was released as BCG 0.7.1, with the FrechetDist side in the unreleased v3.4.0.

- [234. A virtual-point interface: points without coordinates](ideas.md#234-a-virtual-point-interface-points-without-coordinates) — user; used, good; the request and its outcome
- [250. Hilbert logic in the kernel layer; algorithms never know what a point is](ideas.md#250-hilbert-logic-in-the-kernel-layer-algorithms-never-know-what-a-point-is) — user; used, good; algorithms never learn what a point is
- [235. Hilbert spaces, not general metric spaces](ideas.md#235-hilbert-spaces-not-general-metric-spaces) — AI; used, good; inner-product spaces, not metric spaces
- [251. The point type selects the kernel (dispatch), not a CGAL-style kernel argument](ideas.md#251-the-point-type-selects-the-kernel-dispatch-not-a-cgal-style-kernel-argument) — AI; used, good; dispatch keeps Euclidean machine code identical
- [264. Put `HilbertSpace` and `VPoint` into BasicCompGeometry](ideas.md#264-put-hilbertspace-and-vpoint-into-basiccompgeometry) — user; used, good; the space as a BCG feature
- [275. Virtual-point geometry in BCG; FrechetDist writes its own `fp_*` methods](ideas.md#275-virtual-point-geometry-in-bcg-frechetdist-writes-its-own-fp_-methods) — user; used, good; split of responsibilities between the packages
- [244. Staged plan: the exact algorithm from a distance oracle first](ideas.md#244-staged-plan-the-exact-algorithm-from-a-distance-oracle-first) — AI; used then reverted, minor; a cheaper staged plan, superseded
- [286. Staged slices: exact first, then morphings](ideas.md#286-staged-slices-exact-first-then-morphings) — AI reviewer; used, minor; the reviewer's slices, partly done
- [238. Discrete variants over any metric oracle](ideas.md#238-discrete-variants-over-any-metric-oracle) — AI; pending, minor; discrete variants over any metric, pending
- [265. Avoid the word "kernel" in BCG names](ideas.md#265-avoid-the-word-kernel-in-bcg-names) — AI; used, minor; naming that avoids a clash

### 18. Sausage-tree decider on Hilbert-space curves

The decider, the bisection and the exact distance accept virtual curves. Dispatch forces sausage trees on them, radii and free intervals are computed from cached squared distances, and a ball replaces the bounding box. Coordinate paths are unchanged. On KTH pairs the Hilbert version is 3.7–14× faster, mostly because each distance is computed only once.

- [294. Sausage trees on Hilbert-space points](ideas.md#294-sausage-trees-on-hilbert-space-points) — user; used, good; the port
- [295. Port plan for virtual curves](ideas.md#295-port-plan-for-virtual-curves) — AI; used, good; the port plan
- [297. Force sausage trees on virtual curves by dispatch (`HILBERT_DIM`)](ideas.md#297-force-sausage-trees-on-virtual-curves-by-dispatch-hilbert_dim) — AI; used, good; dispatch to sausage trees, no cost on coordinates
- [299. Sausage radii from distances, with a margin](ideas.md#299-sausage-radii-from-distances-with-a-margin) — AI; used, good; radii from distances with margins
- [300. A ball instead of a bounding box for virtual curves](ideas.md#300-a-ball-instead-of-a-bounding-box-for-virtual-curves) — AI; used, good; a ball bound for bisection
- [237. Kernel feature spaces as the target (Gaussian, L^2 functions, MMD)](ideas.md#237-kernel-feature-spaces-as-the-target-gaussian-l2-functions-mmd) — AI; used, minor; the kernels it targets
- [301. Width from a segment-Fréchet spine scan](ideas.md#301-width-from-a-segment-fréchet-spine-scan) — AI; used, unknown; width without coordinates
- [302. Validate the tree kind up front](ideas.md#302-validate-the-tree-kind-up-front) — AI; used, minor; early check of the tree option
- [303. Same-space check for virtual curves](ideas.md#303-same-space-check-for-virtual-curves) — AI; used, minor; no mixing of spaces

### 19. Near-duplicate vertices on virtual curves

Free intervals from squared distances (law of cosines and Kahan's area formula) were accurate to 1.8e-15 on random curves but failed on near-duplicate segments: the tables path was wrong by up to 8.6% and the decider gave a wrong "yes". A triangle-inequality guard fixed the decider. The exact distance on virtual curves became a bisection of the decider to adjacent floats, which agrees to 1.8e-15 on random curves and to about the shortest segment length (worst 8.7e-10) on near-duplicates. The degenerate testset found both bugs; the episode shows that each new point type needs its own checks.

- [304. Exact distance on virtual curves through the tables path](ideas.md#304-exact-distance-on-virtual-curves-through-the-tables-path) — AI; used then reverted, harmful; the tables path that was wrong by 8.6%
- [308. Exact distance on virtual curves by bisecting the decider to adjacent floats](ideas.md#308-exact-distance-on-virtual-curves-by-bisecting-the-decider-to-adjacent-floats) — AI; used, good; the replacement: bisect the decider
- [306. Triangle-inequality lower-bound guard in `free_interval`](ideas.md#306-triangle-inequality-lower-bound-guard-in-free_interval) — AI; used, good; the guard that fixed the decider
- [310. Degenerate-curves testset](ideas.md#310-degenerate-curves-testset) — AI; used, good; the testset that found both bugs
- [298. Free intervals from squared distances (law of cosines and Kahan)](ideas.md#298-free-intervals-from-squared-distances-law-of-cosines-and-kahan) — AI; used, good; the formulas whose precision failed
- [305. Treat tiny segments as degenerate by a relative threshold](ideas.md#305-treat-tiny-segments-as-degenerate-by-a-relative-threshold) — AI; rejected, unknown; a threshold fix not taken
- [307. Compute the three square roots once](ideas.md#307-compute-the-three-square-roots-once) — AI reviewer; used, minor; a small saving in the same function

### 20. Bit identity and identical machine code as gates

Three gates: a bit-for-bit snapshot comparison (274 + 1260 entries) after every numerical change, a 3009-case record for the exact function, and normalized LLVM IR diffs to prove that machine code is unchanged. They caught what tests missed. A one-line wrapper around a static fastmath kernel changed 17, then 21, of 300 results by 1 ulp, after which Vector points got their own methods. The AI also kept "results unchanged" separate from "speed unchanged", which needs its own benchmark (26 of 30 BCG operations within ±3.5%).

- [521. Bit-for-bit snapshot comparison after every numerical change](ideas.md#521-bit-for-bit-snapshot-comparison-after-every-numerical-change) — other; used, good; the snapshot rule
- [230. Share the width code between static and Vector points](ideas.md#230-share-the-width-code-between-static-and-vector-points) — AI; used then reverted, harmful; the 1-ulp change it caught
- [152. Bit-identity record of 3009 cases as the regression gate](ideas.md#152-bit-identity-record-of-3009-cases-as-the-regression-gate) — AI reviewer; used, good; the record that gated the exact-function changes
- [263. First step: loosen the bounds, add an empty `VPoint`, and prove there is no performance hit](ideas.md#263-first-step-loosen-the-bounds-add-an-empty-vpoint-and-prove-there-is-no-performance-hit) — AI; used, good; proved virtual points cost nothing
- [206. Normalized LLVM IR diff to prove identical code](ideas.md#206-normalized-llvm-ir-diff-to-prove-identical-code) — AI; used, good; IR diffs to explain timing noise
- [205. BCG before/after benchmark of speed and compile time](ideas.md#205-bcg-beforeafter-benchmark-of-speed-and-compile-time) — user; used, good; the speed half of the check
- [522. Separate "results unchanged" from "speed unchanged"](ideas.md#522-separate-results-unchanged-from-speed-unchanged) — AI; used, good; results and speed are separate claims

### 21. Exact tables from distances only

The exact algorithm needs only the distances among three vertices per vertex–segment pair (law of cosines plus Kahan's triangle area). A spike that built ExactTables from distances alone was 4–5× faster even on Euclidean curves (traffic 6.6 → 1.7 s, video 40.4 → 8.5 s). It is not bit-identical, and the Euclidean path was never switched to it. The AI reviewer corrected the precision claim: Kahan's formula also loses accuracy as the points get close, and is only 2–3× better than polarization.

- [245. Exact tables from distances only (law of cosines and Kahan's triangle area)](ideas.md#245-exact-tables-from-distances-only-law-of-cosines-and-kahans-triangle-area) — AI; pending, good; the 4–5× spike, still pending
- [246. Vertex–segment geometry from three distances](ideas.md#246-vertexsegment-geometry-from-three-distances) — AI; used, good; the geometry that makes it possible
- [236. Minimal interface: squared vertex distances, polarization anchored at a nearby vertex](ideas.md#236-minimal-interface-squared-vertex-distances-polarization-anchored-at-a-nearby-vertex) — AI; used, good; the single primitive: squared vertex distances
- [249. Precision of distances computed from distances](ideas.md#249-precision-of-distances-computed-from-distances) — AI; used then reverted, minor; the precision analysis, corrected by the reviewer
- [282. A zero threshold for VPoint kernels relative to ε·D^2](ideas.md#282-a-zero-threshold-for-vpoint-kernels-relative-to-εd2) — AI reviewer; pending, unknown; the threshold that analysis called for, pending

### 22. Sausage trees: a dimension-free shape

The user proposed replacing boxes by a segment thickened by a ball, "the right dimensionless represetnation". It was implemented as SausageTree, with radii computed bottom-up by sums (as in the user's old polygonal hierarchies) and made pluggable through a tree keyword. It is needed for Hilbert spaces, but in coordinates it loses up to d = 32 (+6% to +22%) and wins only at d = 100–128 (−10% to −32%). Distances by polarization made the Hilbert port possible, but they lose too much precision at tiny distances, so the coordinate code computes directly.

- [86. Sausage tree: a segment thickened into a Minkowski sum with a ball](ideas.md#86-sausage-tree-a-segment-thickened-into-a-minkowski-sum-with-a-ball) — user; used, minor; the shape
- [97. Bottom-up ρ by sums](ideas.md#97-bottom-up-ρ-by-sums) — AI; used, good; sums instead of rescans
- [87. Pluggable trees through a `PieceTree` supertype](ideas.md#87-pluggable-trees-through-a-piecetree-supertype) — user; used, good; trees made pluggable
- [88. Sausage distances by polarization (coordinate-free)](ideas.md#88-sausage-distances-by-polarization-coordinate-free) — AI; used, good; coordinate-free distances
- [85. Ball tree for points without coordinates](ideas.md#85-ball-tree-for-points-without-coordinates) — AI; rejected, unknown; the ball tree it superseded
- [96. Measure the share of ρ rescans](ideas.md#96-measure-the-share-of-ρ-rescans) — AI; used, minor; the measurement that motivated sums
- [89. Sausage "full" test from the endpoint pairs](ideas.md#89-sausage-full-test-from-the-endpoint-pairs) — AI; used, minor; its full test
- [90. Rounding margins scaled to certify classifications](ideas.md#90-rounding-margins-scaled-to-certify-classifications) — AI; used, minor; margins that keep it exact
- [109. Linear rounding margin for radii](ideas.md#109-linear-rounding-margin-for-radii) — AI; used, minor; a tighter margin
- [99. Test that each sausage contains its piece](ideas.md#99-test-that-each-sausage-contains-its-piece) — AI; used, minor; test that each sausage covers its piece
- [100. Zigzag check of Hausdorff-type against Fréchet radii](ideas.md#100-zigzag-check-of-hausdorff-type-against-fréchet-radii) — user; used, minor; zigzag check of one-sided containment
- [98. Hybrid ρ: exact rescans in small nodes, sums above](ideas.md#98-hybrid-ρ-exact-rescans-in-small-nodes-sums-above) — AI; tried, not used, useless; hybrid radii, no gain

### 23. Testing the decider in high dimension

The user's challenges, close rotated segments and random points on the 16-dimensional sphere, tested the AI's low-dimensional intuitions. On rotated segments sausages classify better, but both trees visit exactly 24,320 cells one by one. On the sphere no shape prunes anything (0 full boxes). Sausages win only from about d = 32–128, not from the 5–6 the user expected, and the automatic choice switches at 64. On the real high-dimensional sets the decider was 3–10× faster than the sweep on hydraulic data, but not on KTH and PEMS, whose curves have about 100 vertices.

- [93. Adversarial test: close rotated segments refined to 1000 points](ideas.md#93-adversarial-test-close-rotated-segments-refined-to-1000-points) — user; used, good; the adversarial test that led to the sausage walk
- [94. Random points on the 16-dimensional unit sphere](ideas.md#94-random-points-on-the-16-dimensional-unit-sphere) — user; used, minor; input no shape can prune
- [91. Dense dimension sweep for the box/sausage crossover](ideas.md#91-dense-dimension-sweep-for-the-boxsausage-crossover) — AI; used, minor; the crossover measurement
- [92. Automatic tree choice by dimension](ideas.md#92-automatic-tree-choice-by-dimension) — user; used, minor; automatic tree choice by dimension
- [114. Run the decider on the high-dimensional data sets](ideas.md#114-run-the-decider-on-the-high-dimensional-data-sets) — user; used, good; the decider on the real high-dimensional sets
- [84. Test the decider in high dimension on random walks](ideas.md#84-test-the-decider-in-high-dimension-on-random-walks) — AI; used, minor; first random-walk test across dimensions
- [113. Measure the sausage tree on the 2-D benchmark](ideas.md#113-measure-the-sausage-tree-on-the-2-d-benchmark) — AI; used, minor; sausages on the 2-D benchmark
- [95. Respect the endpoint precondition in test harnesses](ideas.md#95-respect-the-endpoint-precondition-in-test-harnesses) — AI; used, minor; harness errors, not decider errors
- [112. Rotated-geolife test](ideas.md#112-rotated-geolife-test) — AI; pending, unknown; a rotation test offered, not run
- [115. Profile the hydraulic decisions](ideas.md#115-profile-the-hydraulic-decisions) — AI; pending, unknown; pending profile of hydraulic decisions

### 24. The sausage walk and Frechet bounds per node

The user saw that a sausage tree can bound a piece's Fréchet distance to its segment at a single node. This gave a "yes" walk that concatenates monotone matchings. The rotated-segment example is settled at the first step: 2 ms → 30 µs in the plane, 0.43 ms against 15 ms in 100 dimensions. Without a gate the walk cost geolife 13%, so it runs only for d ≥ 6, the user's threshold. Storing φ per node by sums and a three-way step test with an exact fallback kept the walk exact and cheap.

- [101. A Fréchet sausage bound and the sausage walk](ideas.md#101-a-fréchet-sausage-bound-and-the-sausage-walk) — user; used, good; the bound and the walk
- [106. Store a Fréchet bound φ per sausage-tree node, by sums](ideas.md#106-store-a-fréchet-bound-φ-per-sausage-tree-node-by-sums) — user; used, minor; φ stored per node
- [102. φ by a running-maximum projection matching](ideas.md#102-φ-by-a-running-maximum-projection-matching) — AI; used, good; cheap exact φ for one piece
- [105. Gate the sausage walk by dimension (`SAUSAGE_WALK_DIM = 6`)](ideas.md#105-gate-the-sausage-walk-by-dimension-sausage_walk_dim--6) — user; used, good; the dimension gate
- [108. Three-way step test with a fallback scan](ideas.md#108-three-way-step-test-with-a-fallback-scan) — AI; used, good; fallback that recovered tight cases
- [104. Run the sausage walk after the far-vertex test](ideas.md#104-run-the-sausage-walk-after-the-far-vertex-test) — AI; used, minor; reordering that reduced the cost
- [107. Fréchet bounds for arbitrary index ranges from canonical nodes](ideas.md#107-fréchet-bounds-for-arbitrary-index-ranges-from-canonical-nodes) — AI; used, minor; bounds for arbitrary ranges
- [110. Mutation check of the φ test](ideas.md#110-mutation-check-of-the-φ-test) — AI; used, minor; mutation check of the test
- [103. The box diagonal as a cheap φ bound](ideas.md#103-the-box-diagonal-as-a-cheap-φ-bound) — user; rejected, useless; box diagonal, rejected by analysis
- [111. Search over block corners instead of the greedy walk](ideas.md#111-search-over-block-corners-instead-of-the-greedy-walk) — AI; pending, unknown; a corner search, pending

### 25. The exact Alt-Godau decider in the library

The starting point: the Alt–Godau reachability test added to the library as frechet_c_decide_exact, O(nm·d) time, O(m) memory, no tolerance, about 2 ms per decision on a PEMS pair. Free intervals computed from the closest point make the vertex tests exact. Differential testing against the existing free-space oracle caught a bug at once (12 wrong "yes" answers).

- [1. Exact continuous decider in the library](ideas.md#1-exact-continuous-decider-in-the-library) — user; used, good; the decider
- [2. Robust free intervals from the closest point; exact vertex tests](ideas.md#2-robust-free-intervals-from-the-closest-point-exact-vertex-tests) — AI; used, good; robust free intervals
- [4. Test the decider against the existing free-space oracle](ideas.md#4-test-the-decider-against-the-existing-free-space-oracle) — AI; used, good; oracle test that caught a bug
- [3. Skip doubly unreachable cells; stop early on an empty column](ideas.md#3-skip-doubly-unreachable-cells-stop-early-on-an-empty-column) — AI; used, minor; basic pruning

### 26. Bisection bracket for the exact distance

The exact function was calling the plain cell sweep on its tables. Profiling showed the 4N² sample dominating (2206 of 2234 ms on a geolife pair). The fix: bisect with the fast decider to relative width 1e-10, certify the ends with the tables' decider, and list only the narrow interval. Results stayed bit-identical on 3009 cases and became faster (geolife 3.55 vs 18.9 ms median). A memory check that charged for a sample drawn only when bisection fails had refused two pigeon pairs as needing 162 GiB.

- [151. Bisection bracket, certified by the tables, then the exact search](ideas.md#151-bisection-bracket-certified-by-the-tables-then-the-exact-search) — AI; used, good; the bracketed exact path
- [150. Use the fast decider inside `frechet_c_compute_exact`](ideas.md#150-use-the-fast-decider-inside-frechet_c_compute_exact) — AI; used, good; the fast decider inside the exact function
- [148. Phase profile of `frechet_c_compute_exact`](ideas.md#148-phase-profile-of-frechet_c_compute_exact) — AI; used, good; the phase profile
- [154. Where the slow pair spends its time](ideas.md#154-where-the-slow-pair-spends-its-time) — AI; used, good; where the slow pair spent its time
- [155. Memory check that charges the random sample only when it is drawn](ideas.md#155-memory-check-that-charges-the-random-sample-only-when-it-is-drawn) — AI; used, good; a wrong refusal fixed
- [153. Cost gate for the bisection path](ideas.md#153-cost-gate-for-the-bisection-path) — AI; used, minor; cost gate for short curves

### 27. Kinetic sweep robustness

The kinetic sweep missed monotonicity values, or gave seed-dependent ones, on degenerate inputs. A bitwise stress test against brute force exposed the tie bugs: crossings an ulp apart, crossings exactly at segment ends, and points entering or leaving together. After the fixes the sweep matched brute force bitwise, and the minimality fallback never triggered (0 fallbacks in the tests, PEMS and KTH). Computing every critical value with one sequential, non-fastmath function made sampled and listed values the same Float64.

- [127. Bitwise stress test of the sweep against brute force on degenerate inputs](ideas.md#127-bitwise-stress-test-of-the-sweep-against-brute-force-on-degenerate-inputs) — AI; used, good; the stress test that found the bugs
- [122. Kinetic sweep: swap direction decided by velocity](ideas.md#122-kinetic-sweep-swap-direction-decided-by-velocity) — AI; used, good; velocity decides swaps
- [123. Kinetic sweep: tolerant order at segment ends, canonical crossings, exact entry positions](ideas.md#123-kinetic-sweep-tolerant-order-at-segment-ends-canonical-crossings-exact-entry-positions) — AI; used, good; segment-end crossings
- [124. Kinetic sweep: record coincident crossings at insertion and removal](ideas.md#124-kinetic-sweep-record-coincident-crossings-at-insertion-and-removal) — AI; used, good; coincident crossings
- [120. Sequential, non-fastmath loops for critical values](ideas.md#120-sequential-non-fastmath-loops-for-critical-values) — AI; used, good; reproducible critical values
- [126. Minimality check with a brute-force fallback](ideas.md#126-minimality-check-with-a-brute-force-fallback) — AI; used, good; verification with a fallback
- [125. Widen the listing window: sweep past hi, start before a](ideas.md#125-widen-the-listing-window-sweep-past-hi-start-before-a) — AI; used, minor; window boundary misses
- [121. Dimension-dependent acceptance slack (64 + 16√d ulps)](ideas.md#121-dimension-dependent-acceptance-slack-64--16d-ulps) — AI; used then reverted, minor; a slack later made unnecessary by the tables

### 28. Extrapolated running times

Extrapolating from two truncated sizes predicted about 15 s for the full hydraulic run, against about an hour for Fred. The real run took 231 s, and Fred took 6.3 h (98× slower, and wrong on 2 pairs). The caveats written before making the claim (only 50–200 of 2205 vertices, one dataset) led to the full run. The lesson: do not extrapolate running times.

- [356. Extrapolate the full hydraulic time from truncated runs](ideas.md#356-extrapolate-the-full-hydraulic-time-from-truncated-runs) — AI; used then reverted, harmful; the extrapolation: 15 s predicted, 231 s measured
- [357. State the limits of the "faster than Fred" claim](ideas.md#357-state-the-limits-of-the-faster-than-fred-claim) — AI; used, good; the caveats that prompted the real run
- [358. The full hydraulic run (2205 vertices, D = 6000) against Fred](ideas.md#358-the-full-hydraulic-run-2205-vertices-d--6000-against-fred) — user; used, good; the full run

### 29. Data and build pitfalls in the comparisons

Answer-by-answer checks showed that the programs did not always see the same inputs or compute correctly: built with -march=native, g++ fused multiply-adds and the C++ answered 17 geolife queries wrongly. A replacement geolife converter renumbered trajectories (18,556 files differed), and the frog paper's own C++ read the comma-separated Pigeons files as 2 points in dimension 1. Choosing the integer scale per set made frog's rational answers an exact oracle on five sets. These findings changed both the published comparisons and how the data are produced.

- [383. Build the C++ with the authors' flags, not `-march=native`](ideas.md#383-build-the-c-with-the-authors-flags-not--marchnative) — AI; used, good; the C++ was wrong under -march=native
- [386. Use the original geolife converter; verify the conversions byte for byte](ideas.md#386-use-the-original-geolife-converter-verify-the-conversions-byte-for-byte) — AI; used, good; wrong geolife pairs from a converter
- [398. Detect the Pigeons comma-separated misreading](ideas.md#398-detect-the-pigeons-comma-separated-misreading) — AI; used, good; the frog paper compared different curves
- [467. Re-download all data fresh for the BKN comparisons](ideas.md#467-re-download-all-data-fresh-for-the-bkn-comparisons) — user; used, good; fresh data to rule out the old bug
- [399. A per-set integer scale for the frog code](ideas.md#399-a-per-set-integer-scale-for-the-frog-code) — AI; used, good; exact integer scaling for an exact oracle
- [441. Point the query runner at BKN's own converted data](ideas.md#441-point-the-query-runner-at-bkns-own-converted-data) — AI; used, good; the query runner pointed at the right data
- [400. Give BKN and CGAL the curves in their original units](ideas.md#400-give-bkn-and-cgal-the-curves-in-their-original-units) — AI; used, minor; original units for BKN and CGAL
- [384. Rename the driver's struct to avoid an ODR clash under LTO](ideas.md#384-rename-the-drivers-struct-to-avoid-an-odr-clash-under-lto) — AI; used, minor; an LTO crash from a name clash

### 30. KTH: the kernel gain did not replicate

The Gaussian kernel looked better on validation (0.694 vs 0.655, p = 1e-4) but not on the test set (0.625 vs 0.619, p = 0.47). Tuning on validation and running the test set once is what exposed this. McNemar tests favour continuous over discrete Fréchet (p = 3e-12) and Fréchet over DTW (p = 2e-6), but an order-free mean difference frame wins outright (0.758). The results were reported plainly, and the docs present Fréchet's value as speed and kernel support, not KTH accuracy. Length-normalized DTW, an AI reviewer's suggestion, fell to chance.

- [337. Tune on validation, run the test set once](ideas.md#337-tune-on-validation-run-the-test-set-once) — AI; used, good; the protocol that exposed overfitting
- [338. McNemar paired tests](ideas.md#338-mcnemar-paired-tests) — AI reviewer; used, good; paired significance tests
- [340. Mean difference frame as an order-free baseline](ideas.md#340-mean-difference-frame-as-an-order-free-baseline) — AI; used, good; the order-free baseline that won
- [324. Kernel or learned features instead of raw pixels](ideas.md#324-kernel-or-learned-features-instead-of-raw-pixels) — AI; used, minor; kernel features: gain on validation only
- [331. Gaussian kernel with its width from the median frame distance](ideas.md#331-gaussian-kernel-with-its-width-from-the-median-frame-distance) — AI; used, minor; the kernel width rule
- [333. Discrete-Fréchet nearest neighbours do not change under the Gaussian kernel](ideas.md#333-discrete-fréchet-nearest-neighbours-do-not-change-under-the-gaussian-kernel) — AI; used, minor; why discrete Fréchet cannot gain
- [334. Low-frame-rate queries (`qstep = 3`)](ideas.md#334-low-frame-rate-queries-qstep--3) — AI; used, unknown; suggestive tempo test
- [339. MMD under the kernel as the order-free baseline](ideas.md#339-mmd-under-the-kernel-as-the-order-free-baseline) — AI; tried, not used, useless; MMD baseline, worse
- [335. Length-normalized DTW](ideas.md#335-length-normalized-dtw) — AI reviewer; tried, not used, harmful; normalized DTW at chance

### 31. The kinetic sweep's balanced tree

The AI kept the sweep order in a plain array, arguing that insertions are few with high probability. The user insisted on the balanced O(log n) structure of the paper: the array was "a workaround, not the algorithm". A hand-written treap was then deleted in favour of DataStructures' SortedSet, with an ordering that compares points at the current radius. Results were bit-identical.

- [128. A plain array for the sweep order](ideas.md#128-a-plain-array-for-the-sweep-order) — AI; used then reverted, harmful; the asymptotic shortcut that was reverted
- [130. `SortedSet` of slots ordered at the current radius](ideas.md#130-sortedset-of-slots-ordered-at-the-current-radius) — user; used, good; the adopted SortedSet design
- [129. A hand-written treap for the kinetic order](ideas.md#129-a-hand-written-treap-for-the-kinetic-order) — AI; tried, not used, useless; a reimplementation the user stopped
- [131. Coincidence check walking outward from the neighbours](ideas.md#131-coincidence-check-walking-outward-from-the-neighbours) — AI; used, minor; another O(m) step removed

### 32. Cross-checking every answer

Every timing came with an answer comparison: 0 disagreements with the C++ on 897,000 queries for each FrechetDist version. Comparison with frog's exact answers showed that the pairs where FrechetDist disagreed with BKN were BKN's error (up to 1.2e-8 on athens). Apparent disagreements from float formatting (1549 / 1383 / 1388) and from line order (180 pigeon diffs) disappeared once answers were compared by parsed fields and by key.

- [380. Cross-check every answer against the C++](ideas.md#380-cross-check-every-answer-against-the-c) — AI; used, good; the answer check behind every timing
- [373. Identical curve readers for FrechetDist and C++](ideas.md#373-identical-curve-readers-for-frechetdist-and-c) — AI; used, good; identical inputs make it possible
- [404. Check values against frog's exact answers, only on exactly scaled sets (`chkval.rb`)](ideas.md#404-check-values-against-frogs-exact-answers-only-on-exactly-scaled-sets-chkvalrb) — AI; used, good; BKN's error, not ours
- [403. Agreement checking across the programs](ideas.md#403-agreement-checking-across-the-programs) — AI; used, good; agreement table across programs
- [393. Compare decider answers by parsed fields, not raw lines](ideas.md#393-compare-decider-answers-by-parsed-fields-not-raw-lines) — AI; used, good; false disagreements from formatting
- [411. Compare result files by key, not by line](ideas.md#411-compare-result-files-by-key-not-by-line) — AI; used, minor; false diffs from line order

### 33. Replicating the frog benchmark

The session replicated the frog paper's benchmark with the authors' code and data, against BKN, CGAL and frog. The paper had benchmarked a FrechetDist 156 commits old. BKN was rebuilt to stop at a relative 1e-14 with the same flags, which turned an apparent drifter loss (comparing our 1e-14 with BKN's 1e-10) into a win in median and mean on all 8 sets. Totals per set and per-pair win counts became the reported metrics.

- [397. Replicate the frog paper's benchmark with their code and data](ideas.md#397-replicate-the-frog-papers-benchmark-with-their-code-and-data) — user; used, good; the replication
- [407. Rebuild BKN to stop at relative 1e-14, with the same flags](ideas.md#407-rebuild-bkn-to-stop-at-relative-1e-14-with-the-same-flags) — AI; used, good; matched-tolerance BKN build
- [406. Like-for-like tolerance runs at 1e-10 absolute and 1e-14 relative](ideas.md#406-like-for-like-tolerance-runs-at-1e-10-absolute-and-1e-14-relative) — AI; used, good; like-for-like tolerance runs
- [409. Total running time per set](ideas.md#409-total-running-time-per-set) — user; used, good; totals per set
- [408. Per-pair win counts as a metric](ideas.md#408-per-pair-win-counts-as-a-metric) — AI; used, minor; per-pair win counts
- [410. Timeouts counted as 60 s give lower bounds](ideas.md#410-timeouts-counted-as-60-s-give-lower-bounds) — AI; used, minor; timeouts reported as lower bounds
- [402. A stub OpenCV visualizer to build the frog code](ideas.md#402-a-stub-opencv-visualizer-to-build-the-frog-code) — AI; used, minor; a stub to build their code
- [396. CGAL's dD Fréchet code as a competitor](ideas.md#396-cgals-dd-fréchet-code-as-a-competitor) — AI; pending, unknown; CGAL in high dimension, never run
- [428. Downloads for the frog benchmark in `raw/frog/`, with a README](ideas.md#428-downloads-for-the-frog-benchmark-in-rawfrog-with-a-readme) — AI; used, minor; downloads kept in raw/frog
- [429. Results recorded in the untracked `raw/frog/`](ideas.md#429-results-recorded-in-the-untracked-rawfrog) — AI; used, minor; results recorded there first

### 34. The quick dog partition

The user suggested trying the free-space partition of the quick dog paper. The prototype was never wrong (0 wrong of 6000 toy cases), but its gap stalls at about 1e-3 relative, and partition plus bisection was slower in median on every set (geolife 1.36 vs 0.81 ms). Plain bisection with the decider won. Explaining the difference showed why the box search is exact: it is the partition cut at one radius and needs only U ≤ r. A lazy [L, U] hierarchy kept across radii remains pending.

- [140. The quick dog's free-space partition as a bracketing step](ideas.md#140-the-quick-dogs-free-space-partition-as-a-bracketing-step) — user; tried, not used, useless; the prototype
- [146. The box search is the quick dog partition cut at one radius](ideas.md#146-the-box-search-is-the-quick-dog-partition-cut-at-one-radius) — AI; used, good; the conceptual comparison
- [147. A lazy [L, U] hierarchy kept across the radii of a bisection](ideas.md#147-a-lazy-l-u-hierarchy-kept-across-the-radii-of-a-bisection) — AI; pending, unknown; the pending hybrid
- [57. Split rectangles by geometric size instead of index ranges](ideas.md#57-split-rectangles-by-geometric-size-instead-of-index-ranges) — AI; pending, unknown; geometric splitting, not measured

### 35. Fitting the benchmarks into an hour

The user stopped a two-day full replication as pointless and set limits of at most 10 minutes per benchmark and about an hour in all. The result is about 47 minutes in all, each step at most 8.6 minutes, with the correctness checks kept at full size. The price is statistical power: the short KTH test has 52 and 58 queries, too few to separate most methods.

- [514. At most 10 minutes per benchmark, about an hour in all](ideas.md#514-at-most-10-minutes-per-benchmark-about-an-hour-in-all) — user; used, good; the budget
- [468. A two-day full-size replication run](ideas.md#468-a-two-day-full-size-replication-run) — AI; rejected, harmful; the two-day run that was stopped
- [469. Cut the long benchmarks, keep the correctness checks full](ideas.md#469-cut-the-long-benchmarks-keep-the-correctness-checks-full) — AI; used, good; cut timings, keep checks
- [470. A short KTH test](ideas.md#470-a-short-kth-test) — user; used, good; the short KTH test
- [471. One Julia process for all KTH runs](ideas.md#471-one-julia-process-for-all-kth-runs) — user; used, good; one process for all KTH runs
- [472. An odd KTH stride (every 15th, not 16th)](ideas.md#472-an-odd-kth-stride-every-15th-not-16th) — AI; used, good; an odd stride to sample all conditions
- [474. Compare with Fred on hydraulic only up to 200 vertices](ideas.md#474-compare-with-fred-on-hydraulic-only-up-to-200-vertices) — AI; used, good; Fred limited to 200 hydraulic vertices
- [473. Truncated hydraulic curves for the exact distance](ideas.md#473-truncated-hydraulic-curves-for-the-exact-distance) — AI; used, minor; truncated hydraulic for the exact distance

### 36. From the user's testing decider to the library decider

The user's testing decider (PID) was benchmarked first and turned out 13–75× slower than the C++. Measuring the plain library decider showed it already beat PID on hard queries (characters 37 vs 467 ms), so the work moved into frechet_c_decide_exact and became generic. Building the old hierarchy lazily was refuted by measurement: it costs 21–96 µs per curve, and the reported 26–252 s was mostly re-reading files.

- [10. Measure before optimizing: the plain library decider against PID](ideas.md#10-measure-before-optimizing-the-plain-library-decider-against-pid) — AI; used, good; measurement that redirected the work
- [13. Put the optimizations into the library's `frechet_c_decide_exact`](ideas.md#13-put-the-optimizations-into-the-librarys-frechet_c_decide_exact) — AI; used, good; optimizations in the library, kept exact
- [11. Drop the simplification hierarchies](ideas.md#11-drop-the-simplification-hierarchies) — AI; used, good; hierarchies dropped
- [6. Use the user's `frechet_decider_PID` as the benchmark's FrechetDist side](ideas.md#6-use-the-users-frechet_decider_pid-as-the-benchmarks-frechetdist-side) — user; used then reverted, minor; the first benchmark, then superseded
- [12. Build the user's old hierarchy lazily](ideas.md#12-build-the-users-old-hierarchy-lazily) — user; rejected, useless; laziness that could not pay

### 37. Approximate decision by tolerance

The user's idea was to decide approximately (ε = 0.01) inside PID, or by calling frechet_c_approx directly. The direct call was the slowest option (characters 910 ms against 9.6 ms for C++; about 4000× the C++ on easy geolife files), because it never sees r. The user concluded "That is the wrong approach", and the work went to the exact decider.

- [8. Decide by calling `frechet_c_approx` directly](ideas.md#8-decide-by-calling-frechet_c_approx-directly) — user; tried, not used, harmful; the slowest option
- [7. Approximate decision with ε = 0.01 inside `frechet_decider_PID`](ideas.md#7-approximate-decision-with-ε--001-inside-frechet_decider_pid) — user; tried, not used, useless; faster than PID exact, still far behind C++
- [9. A dedicated approximate decider `frechet_c_approx_decide(P, Q, r, ε)`](ideas.md#9-a-dedicated-approximate-decider-frechet_c_approx_decidep-q-r-ε) — AI; rejected, unknown; a dedicated function that already existed in PID
- [382. Correctness rule for comparing approximate with exact answers](ideas.md#382-correctness-rule-for-comparing-approximate-with-exact-answers) — AI; used, minor; the correctness rule for those runs

### 38. Measuring where the box search spends its time

Counters and line profiles showed about 400 boxes and 2400 cells per decision at about 100 ns per cell, against 3.6 ns in the plain sweep. Full boxes are rare near the distance (the user: "a very weak test"). This motivated the cheap boundary scans. Several follow-ups (blocked rows, BKN's box shrinking, a small-curve fallback) remain pending.

- [45. Per-cell against per-box overhead](ideas.md#45-per-cell-against-per-box-overhead) — AI; used, good; per-box overhead found
- [50. Classification counters](ideas.md#50-classification-counters) — AI; used, good; classification counters
- [51. The full-block test is weak near the distance](ideas.md#51-the-full-block-test-is-weak-near-the-distance) — user; used, minor; the full-block test is weak
- [40. Count recursion calls by outcome](ideas.md#40-count-recursion-calls-by-outcome) — AI; used, minor; counts that led to the quad split
- [56. Plain-sweep fallback for small curves](ideas.md#56-plain-sweep-fallback-for-small-curves) — AI; pending, unknown; pending fallback for small curves
- [52. Cheaper handling of boundary cells inside leaf boxes](ideas.md#52-cheaper-handling-of-boundary-cells-inside-leaf-boxes) — AI; pending, unknown; pending cheaper boundary leaves
- [53. Blocked row or column inside a block](ideas.md#53-blocked-row-or-column-inside-a-block) — AI; pending, unknown; pending blocked rows
- [55. BKN's box shrinking and partial outputs](ideas.md#55-bkns-box-shrinking-and-partial-outputs) — AI; pending, unknown; pending BKN box shrinking
- [54. A Fréchet bound per block inside the exact search](ideas.md#54-a-fréchet-bound-per-block-inside-the-exact-search) — user; rejected, useless; a Fréchet bound cannot give reachable sets
- [59. A C++ port of the FrechetDist decider](ideas.md#59-a-c-port-of-the-frechetdist-decider) — user; rejected, unknown; a C++ port judged unnecessary
- [60. Rename `frechet_decide_blocks.jl` and split the file](ideas.md#60-rename-frechet_decide_blocksjl-and-split-the-file) — AI; pending, unknown; a file rename, pending

### 39. Independent review before implementing

The user had the AI write a plan, had Fable review it against both codebases with evidence labels, and had the plan revised before any code was written. The review found four blocking defects and a wrong precision claim.

- [515. Plan, independent review, revise, then implement](ideas.md#515-plan-independent-review-revise-then-implement) — user; used, good; the practice and its result

### 40. Compile time at high dimension

Static SVector points made D = 6000 take 11–14 min to compile. Per-function profiling showed that StaticArrays unrolls every vector-producing expression. A system image, a PrecompileTools workload, a compile-time branch on D, loops everywhere and Vector-only points were all weighed, and the generic point type won.

- [174. Measure compile time per dimension](ideas.md#174-measure-compile-time-per-dimension) — AI; used, good; the measurement
- [175. Per-function compile profiling](ideas.md#175-per-function-compile-profiling) — AI; used, good; which functions cost the time
- [172. Smoke-test the library in higher dimensions](ideas.md#172-smoke-test-the-library-in-higher-dimensions) — AI; used, minor; the smoke test that raised the question
- [178. A PrecompileTools workload package for D = 6000 (option A)](ideas.md#178-a-precompiletools-workload-package-for-d--6000-option-a) — AI; rejected, unknown; option A, rejected
- [179. A compile-time branch on D in the `fp_` primitives (option C)](ideas.md#179-a-compile-time-branch-on-d-in-the-fp_-primitives-option-c) — AI; rejected, unknown; option C, rejected
- [177. A PackageCompiler system image for D = 6000](ideas.md#177-a-packagecompiler-system-image-for-d--6000) — AI; rejected, unknown; sysimage, rejected
- [176. Keep one Julia session open](ideas.md#176-keep-one-julia-session-open) — AI; rejected, minor; one long session, superseded
- [180. Loops instead of StaticArrays expressions for every D](ideas.md#180-loops-instead-of-staticarrays-expressions-for-every-d) — AI; rejected, harmful; loops everywhere, expected harmful
- [181. Ordinary Vectors as the only point type](ideas.md#181-ordinary-vectors-as-the-only-point-type) — AI; rejected, harmful; Vector points only, harmful in 2D
- [173. A 3D/5D regression test](ideas.md#173-a-3d5d-regression-test) — AI; pending, unknown; pending 3D/5D tests

### 41. Distance caching in the Hilbert space

Caching each vertex–vertex oracle distance once per dataset (the user's "aggressive pairwise distance caching") gives most of the Hilbert speed-up. The design uses one HilbertSpace with global vertex numbering, lazily allocated 256×256 blocks, and double-checked locked allocation, which an AI reviewer showed is needed for memory ordering. Used as a cache for plain Euclidean curves on KTH, it halved the time (7.3 s vs 14.7 s at D = 1200).

- [252. Aggressive pairwise distance caching in the Hilbert kernel](ideas.md#252-aggressive-pairwise-distance-caching-in-the-hilbert-kernel) — user; used, good; the user's caching idea
- [260. A dataset-level `HilbertSpace` with global vertex numbering](ideas.md#260-a-dataset-level-hilbertspace-with-global-vertex-numbering) — AI; used, good; one space per dataset
- [261. Lazily allocated 256×256 cache blocks with a NaN sentinel](ideas.md#261-lazily-allocated-256256-cache-blocks-with-a-nan-sentinel) — AI; used, good; lazy blocks
- [256. Thread safety of a shared cache](ideas.md#256-thread-safety-of-a-shared-cache) — AI reviewer; used, good; thread safety done right
- [289. Hilbert space with a coordinate oracle, to speed up high-dimensional Euclidean curves](ideas.md#289-hilbert-space-with-a-coordinate-oracle-to-speed-up-high-dimensional-euclidean-curves) — AI; used, good; the cache speeds up Euclidean curves too
- [242. Tabulate vertex distances so primitives cost O(1)](ideas.md#242-tabulate-vertex-distances-so-primitives-cost-o1) — AI; used, good; tabulation makes primitives O(1)
- [253. Cache only vertex–vertex distances, not created points](ideas.md#253-cache-only-vertexvertex-distances-not-created-points) — AI; used, good; no cache for created points
- [258. Drop the `fill_dist!` bulk fill](ideas.md#258-drop-the-fill_dist-bulk-fill) — AI reviewer; used, good; no duplicate bulk fill
- [262. Count only misses](ideas.md#262-count-only-misses) — AI reviewer; used, minor; count only misses
- [255. A memory budget for the cache](ideas.md#255-a-memory-budget-for-the-cache) — AI; used, minor; memory budget
- [280. The oracle must be pure and thread safe; validate its output](ideas.md#280-the-oracle-must-be-pure-and-thread-safe-validate-its-output) — AI reviewer; used, minor; oracle contract
- [254. Dense NaN matrix between curves, sparse cache within curves](ideas.md#254-dense-nan-matrix-between-curves-sparse-cache-within-curves) — AI; rejected, minor; an earlier layout, superseded
- [257. Unify the algorithms' own caches into the kernel cache](ideas.md#257-unify-the-algorithms-own-caches-into-the-kernel-cache) — AI; pending, unknown; unified caches, pending
- [259. Put the cache in the existing context objects](ideas.md#259-put-the-cache-in-the-existing-context-objects) — user; rejected, useless; contexts, rejected

### 42. Decider exactness up to rounding at the distance

The fast decider equals the plain sweep "up to rounding at the distance itself". Removing bounds checks gave about 15% on hard files but caused 19 mismatches at f = 0, which were accepted after the kernels were checked. The equivalence tests against the cell sweep (0 mismatches in 11,505 decisions for the block sweep) caught each such case. An exact-arithmetic fallback for ties was offered and left pending.

- [43. Exactness defined up to rounding at the distance itself](ideas.md#43-exactness-defined-up-to-rounding-at-the-distance-itself) — AI; used, minor; the definition, documented
- [33. Block sweep against cell sweep: equivalence tests](ideas.md#33-block-sweep-against-cell-sweep-equivalence-tests) — AI; used, good; equivalence tests against the cell sweep
- [42. Remove bounds checks in the per-cell kernel](ideas.md#42-remove-bounds-checks-in-the-per-cell-kernel) — AI; used, good; 15% faster, rounding mismatches accepted
- [24. Tests that the new filters never contradict exact distances](ideas.md#24-tests-that-the-new-filters-never-contradict-exact-distances) — AI; used, good; filters never contradict exact distances
- [5. Exact-arithmetic fallback for ties in the decider](ideas.md#5-exact-arithmetic-fallback-for-ties-in-the-decider) — AI; pending, unknown; exact fallback for ties, pending

### 43. Corner-cutting morphing steps

Morphings from frechet_c_compute had corner-cutting steps (3535 over 200 random pairs). The user first approved inserting events, but investigation showed rounding artifacts, so events are snapped to vertices instead: 0 corner-cutting steps, unchanged morphing sizes, and 47 of 1534 snapshot entries changing at rounding level.

- [292. Snap morphing events to vertices](ideas.md#292-snap-morphing-events-to-vertices) — AI; used, good; the fix
- [293. Regression test for corner-cutting, verified to fail without the fix](ideas.md#293-regression-test-for-corner-cutting-verified-to-fail-without-the-fix) — AI; used, good; regression test that fails without it
- [290. Corner-cutting morphing steps: insert each skipped vertex as an event](ideas.md#290-corner-cutting-morphing-steps-insert-each-skipped-vertex-as-an-event) — AI; rejected, useless; the heavier fix, rejected
- [291. Leash check of the skipped vertices](ideas.md#291-leash-check-of-the-skipped-vertices) — AI; used, minor; the check that the leash stayed valid

### 44. KTH experiment design

A standard task (KTH actions with the person split), evaluated by 1-NN against DTW and frame-average baselines. Nearest-neighbour search pruned by the decider made continuous Fréchet cheap (289 s on 768 queries, against 475.6 s for DTW). Difference frames were the best representation (validation 0.655 against 0.358 for raw frames).

- [325. KTH action classification with the standard person split](ideas.md#325-kth-action-classification-with-the-standard-person-split) — AI; used, good; the standard split
- [326. 1-NN classification against DTW and frame-average baselines](ideas.md#326-1-nn-classification-against-dtw-and-frame-average-baselines) — AI; used, good; 1-NN with baselines
- [327. Nearest-neighbour search pruned by the decider](ideas.md#327-nearest-neighbour-search-pruned-by-the-decider) — AI; used, good; the decider prunes the search
- [330. Frame features: raw, centred, difference](ideas.md#330-frame-features-raw-centred-difference) — AI; used, good; frame features
- [317. KTH frames under a kernel, nearest-neighbour action classification](ideas.md#317-kth-frames-under-a-kernel-nearest-neighbour-action-classification) — AI; used, minor; the kernel experiment, in changed form
- [328. Downsample frames to 40×30](ideas.md#328-downsample-frames-to-4030) — AI; used, good; downsampling
- [329. A new preparation script that keeps the old pipeline intact](ideas.md#329-a-new-preparation-script-that-keeps-the-old-pipeline-intact) — AI; used, good; a separate preparation script
- [332. One `HilbertSpace` over all frames, emptied per query](ideas.md#332-one-hilbertspace-over-all-frames-emptied-per-query) — AI; used, good; one space per query
- [336. Check that `dtw_sum` reproduces the old DTW](ideas.md#336-check-that-dtw_sum-reproduces-the-old-dtw) — AI; used, good; regression check of DTW

### 45. DecideCurve: per-curve preparation

DecideCurve precomputes per-curve data (width, box, prefix lengths, tree) outside the queries, like BKN's Curve class, and it is the base of later speed-ups. The user's question about tree-building time showed that if tree time is charged to FrechetDist, C++ wins on sigspatial (0.64 vs 0.57 s).

- [61. `DecideCurve`: a prepared curve](ideas.md#61-decidecurve-a-prepared-curve) — AI; used, good; the prepared curve
- [62. Precompute each curve's width at load](ideas.md#62-precompute-each-curves-width-at-load) — AI; used, good; width at load
- [64. Measure the tree-building share of the running time](ideas.md#64-measure-the-tree-building-share-of-the-running-time) — user; used, good; the honest accounting of tree time
- [63. Cache the box tree on the prepared curve](ideas.md#63-cache-the-box-tree-on-the-prepared-curve) — AI; used, minor; trees at load
- [58. Reuse buffers across queries](ideas.md#58-reuse-buffers-across-queries) — AI; pending, unknown; buffer reuse, pending

### 46. Simplification rounds inside the decider

The decider first decides on simplified curves at r ± 2w, coarse to fine. This helps easy long-curve queries (geolife 422 → 55.7 ms) and, once simplify_vertices made the rounds cheap, costs 1–5% on hard ones. Other schedules were within noise.

- [25. Simplification rounds inside the exact decider](ideas.md#25-simplification-rounds-inside-the-exact-decider) — AI; used, minor; the rounds
- [27. Faster simplification for the rounds (`simplify_vertices`)](ideas.md#27-faster-simplification-for-the-rounds-simplify_vertices) — AI; used, good; the cheap simplifier
- [26. Halving rule against quarter rule for stopping the rounds](ideas.md#26-halving-rule-against-quarter-rule-for-stopping-the-rounds) — AI; used, minor; stopping rule
- [28. Other schedules for the simplification rounds](ideas.md#28-other-schedules-for-the-simplification-rounds) — AI; tried, not used, useless; schedules, no gain
- [18. The greedy walk should produce a simplification](ideas.md#18-the-greedy-walk-should-produce-a-simplification) — user; pending, unknown; the user's greedy-walk simplification, pending

### 47. Time-boxed goals to beat the C++ codes

Two /goal directives from the user framed the decider and distance work. The first, to beat BKN's decider with generic changes, was achieved after about 2 h (0.6 / 0.3 / 0.9× the C++ time). The second, to beat BKN, CGAL and frog on the frog benchmark, produced median and mean wins on all 8 sets.

- [14. Goal: make the Julia decider faster than the C++ with generic changes](ideas.md#14-goal-make-the-julia-decider-faster-than-the-c-with-generic-changes) — user; used, good; beat the C++ decider
- [139. The user's goal: rough tree approximation, refine only the needed free space, greedy morphing where cheap](ideas.md#139-the-users-goal-rough-tree-approximation-refine-only-the-needed-free-space-greedy-morphing-where-cheap) — user; used, good; beat all three on the frog benchmark

### 48. Matrix columns as points

The user's point that a run-time dimension matters mostly for slicing matrices led to MatVecPntSeq: read-only column views, no copy by default, type stable, and as fast as separate Vector points (D = 1024: 832 vs 844 ns). A test showed that push! on a vector sharing a matrix's memory can write into the matrix on Julia 1.13, so the sharing is documented rather than relied on.

- [194. Columns of a matrix as points, without copying](ideas.md#194-columns-of-a-matrix-as-points-without-copying) — user; used, good; columns as points
- [202. Split `MatPntSeq` into a static type and a vector type (`MatVecPntSeq`)](ideas.md#202-split-matpntseq-into-a-static-type-and-a-vector-type-matvecpntseq) — user; used, good; the split into two types
- [200. Read-only column points (`ColumnPoint`)](ideas.md#200-read-only-column-points-columnpoint) — AI; used, good; read-only points
- [199. Opt-in copy: `MatPntSeq(M; copy = false)` and careful sharing docs](ideas.md#199-opt-in-copy-matpntseqm-copy--false-and-careful-sharing-docs) — user; used, good; opt-in copy and docs
- [198. Test Julia's `push!` on a vector sharing a matrix's memory](ideas.md#198-test-julias-push-on-a-vector-sharing-a-matrixs-memory) — AI; used, good; evidence that Julia's behaviour is unsafe here
- [201. A keyword option for `MatPntSeq` to return column views](ideas.md#201-a-keyword-option-for-matpntseq-to-return-column-views) — AI; rejected, harmful; a type-unstable keyword, rejected
- [195. Separate types for input vertices and created points in FrechetDist](ideas.md#195-separate-types-for-input-vertices-and-created-points-in-frechetdist) — AI; tried, not used, unknown; two point types per computation, dropped
- [196. `DynPntSeq`: one type for matrix-built and points-built curves](ideas.md#196-dynpntseq-one-type-for-matrix-built-and-points-built-curves) — AI; rejected, unknown; an earlier type, replaced
- [197. Copy-on-modify through a shared flag](ideas.md#197-copy-on-modify-through-a-shared-flag) — AI; rejected, unknown; copy-on-modify, rejected
- [203. One `GMatPntSeq` struct with two aliases](ideas.md#203-one-gmatpntseq-struct-with-two-aliases) — AI; rejected, minor; one struct with aliases, rejected
- [204. Build `MatVecPntSeq` together with the FrechetDist refactor](ideas.md#204-build-matvecpntseq-together-with-the-frechetdist-refactor) — AI; rejected, minor; ordering of the work

### 49. Staged FrechetDist refactor for Vector points

The advisor's two-stage plan: first widen signatures with static points only and verify bit identity, then add loop kernels for Vector points and convert inputs to one point type at the API entry. On Vector curves every export agreed with static points to within 1e-9; the differences were tie-breaking.

- [213. Stage 2: Vector-point kernels, and conversion to one point type at the API entry](ideas.md#213-stage-2-vector-point-kernels-and-conversion-to-one-point-type-at-the-api-entry) — AI reviewer; used, good; stage 2: kernels and one point type
- [210. Stage 1: widen signatures and structs, static points only](ideas.md#210-stage-1-widen-signatures-and-structs-static-points-only) — AI reviewer; used, good; stage 1: signatures, bit-identical
- [214. Fused `@simd` loop kernels for Vector points (`fp_geometry_vec.jl`)](ideas.md#214-fused-simd-loop-kernels-for-vector-points-fp_geometry_vecjl) — AI; used, good; the Vector kernels
- [217. Differential test of every export on Vector curves](ideas.md#217-differential-test-of-every-export-on-vector-curves) — AI reviewer; used, good; differential test of every export
- [212. Step A: replace `Segment` uses and point `deepcopy` on the static path first](ideas.md#212-step-a-replace-segment-uses-and-point-deepcopy-on-the-static-path-first) — AI; used, minor; an isolated first step
- [209. The mechanical refactor as a reviewable script](ideas.md#209-the-mechanical-refactor-as-a-reviewable-script) — AI; used, minor; scripted rewrite
- [211. The point type as a third type parameter of `Morphing` and `EventPoint`](ideas.md#211-the-point-type-as-a-third-type-parameter-of-morphing-and-eventpoint) — AI; used, minor; the type parameter
- [218. Hunt the allocations of the Vector path at high D](ideas.md#218-hunt-the-allocations-of-the-vector-path-at-high-d) — AI; used, minor; allocation hunt
- [222. `ph_init` stays static-only](ideas.md#222-ph_init-stays-static-only) — AI; used, minor; documented exception
- [219. Cache nearest points per event in `SweepDist_compute`](ideas.md#219-cache-nearest-points-per-event-in-sweepdist_compute) — AI; rejected, minor; a fix declined for a little-used function
- [215. `dim(m.P)` instead of a numeric N](ideas.md#215-dimmp-instead-of-a-numeric-n) — AI; used, minor; small generic fix
- [216. Inline the `vec_nn_param` helper](ideas.md#216-inline-the-vec_nn_param-helper) — AI; used, minor; small cleanup

### 50. Closure of virtual points

Every created point lies on a segment between two input vertices and is stored as (a, b, t) in 24 bytes. An AI reviewer's provenance tagging found counterexamples (event polygons, simplify-after-refine). The fix was a stated invariant, a re-basing constructor and a loud error, not deeper derived points.

- [243. Created points as (a, b, t) on a segment of two input vertices](ideas.md#243-created-points-as-a-b-t-on-a-segment-of-two-input-vertices) — AI; used, good; the (a, b, t) representation
- [277. Provenance tagging to find where points of different segments are combined](ideas.md#277-provenance-tagging-to-find-where-points-of-different-segments-are-combined) — AI reviewer; used, good; the counterexamples
- [278. `is_vertex_curve` and a re-basing constructor `HilbertSpace(pts::Vector{VPoint})`](ideas.md#278-is_vertex_curve-and-a-re-basing-constructor-hilbertspaceptsvectorvpoint) — AI reviewer; used, good; the fix
- [247. Distances between created points by the zero-sum identity](ideas.md#247-distances-between-created-points-by-the-zero-sum-identity) — AI; used, good; distances between created points
- [269. Segments between any two input points](ideas.md#269-segments-between-any-two-input-points) — user; used, good; any two input points form a segment
- [272. Throw `ArgumentError` when combining points from different segments](ideas.md#272-throw-argumenterror-when-combining-points-from-different-segments) — user; used, good; fail loudly
- [248. All (n+m)^2 distances are needed, for shortcuts](ideas.md#248-all-nm2-distances-are-needed-for-shortcuts) — AI; used, minor; within-curve distances needed
- [285. A canonical `VPoint` (a < b), with `==` and `hash`](ideas.md#285-a-canonical-vpoint-a--b-with--and-hash) — AI reviewer; used, minor; canonical form
- [276. Avoid creating the point in width-style walks](ideas.md#276-avoid-creating-the-point-in-width-style-walks) — AI; pending, unknown; avoid creating points, pending
- [271. Up to 4 vertices per virtual point](ideas.md#271-up-to-4-vertices-per-virtual-point) — AI; rejected, useless; four vertices, still not closed
- [270. Derived vertices via Stewart's theorem](ideas.md#270-derived-vertices-via-stewarts-theorem) — AI; rejected, unknown; derived vertices, rejected

### 51. Tree layout and bottom size

Mostly the user's low-level suggestions: stop the trees at 8 segments, heap indexing, boxes stored as one block, boxes from vertices. Stopping the trees at the leaf size cut the lazy overhead from +11% to +4% on geolife k = 1; the sweep put the optimum at 6–8 segments.

- [75. Bottom out the trees at `DECIDE_BLOCK` segments](ideas.md#75-bottom-out-the-trees-at-decide_block-segments) — user; used, good; stop the trees at the leaf size
- [76. Tune the bottom and leaf size (4, 6, 8, 12, 16)](ideas.md#76-tune-the-bottom-and-leaf-size-4-6-8-12-16) — user; used, good; tuned leaf size
- [74. Heap-index, pointer-free tree navigation](ideas.md#74-heap-index-pointer-free-tree-navigation) — AI; used, good; pointer-free navigation
- [73. Allocate all bounding boxes as one block, lo and hi side by side](ideas.md#73-allocate-all-bounding-boxes-as-one-block-lo-and-hi-side-by-side) — user; used, minor; one block for all boxes
- [77. Build boxes from vertices, not segments](ideas.md#77-build-boxes-from-vertices-not-segments) — user; used, minor; vertices, not segments
- [78. Cache-coherent tree layout](ideas.md#78-cache-coherent-tree-layout) — user; used, minor; cache-coherent layout
- [82. SVector accumulators and `ifelse` min/max for box scans](ideas.md#82-svector-accumulators-and-ifelse-minmax-for-box-scans) — AI; used, minor; static accumulators
- [81. Box min/max distance without square roots, in one pass](ideas.md#81-box-minmax-distance-without-square-roots-in-one-pass) — AI; used, minor; no square roots

### 52. The older frechet_c_compute and example 35

Example 35 (zig-zags of 15 and 16 vertices) makes frechet_c_compute take 947 s and 10 GB, against 3 s for the exact algorithm. The user kept the example as a record of the old algorithm's limits, and the docs now call frechet_c_compute the older algorithm and recommend the exact or bisection function instead.

- [509. Document `frechet_c_compute` as the older algorithm](ideas.md#509-document-frechet_c_compute-as-the-older-algorithm) — user; used, good; the docs now say it plainly
- [506. Fall back to the exact algorithm when refinement explodes](ideas.md#506-fall-back-to-the-exact-algorithm-when-refinement-explodes) — AI; rejected, unknown; a fallback the user declined
- [507. Regenerating example 35 is an explicit, discouraged option](ideas.md#507-regenerating-example-35-is-an-explicit-discouraged-option) — user; used, good; regeneration made explicit
- [508. Show the exact distance and three timings on every example page](ideas.md#508-show-the-exact-distance-and-three-timings-on-every-example-page) — AI; used, minor; exact distance and timings on every page

### 53. Static against Vector kernels

Static points clearly win for D ≤ 16 and Vector points for D ≥ 128. At D = 6000 the Vector kernels were 4.8× faster. The dimension sweep is documented in the code and the docs.

- [185. Dimension sweep for the static/Vector crossover, documented](ideas.md#185-dimension-sweep-for-the-staticvector-crossover-documented) — user; used, good; the documented crossover
- [184. Kernel benchmark: static against Vector points on hydraulic data](ideas.md#184-kernel-benchmark-static-against-vector-points-on-hydraulic-data) — AI; used, good; the first kernel benchmark

### 54. Type bounds for virtual points

Accepting VPoint meant widening the PT<:AbstractVector bounds. A union bound kept the element-type check, and a VPoint that pretends to be an AbstractVector with a throwing size was rejected. The AI's inventory of coordinate-dependent code was incomplete; the reviewer found many more uses.

- [283. A union bound with `AbsVirtualPoint` instead of dropping the bound](ideas.md#283-a-union-bound-with-absvirtualpoint-instead-of-dropping-the-bound) — AI reviewer; used, good; the union bound
- [281. Missing operations: lazy difference `VDiff`, `vscale`, `isfinite` on `VPoint`](ideas.md#281-missing-operations-lazy-difference-vdiff-vscale-isfinite-on-vpoint) — AI reviewer; used, good; the missing operations
- [284. `VPoint <: AbstractVector{Float64}` with a throwing `size`](ideas.md#284-vpoint--abstractvectorfloat64-with-a-throwing-size) — AI reviewer; rejected, harmful; a fake AbstractVector, rejected
- [274. No separate dimension marker for virtual curves](ideas.md#274-no-separate-dimension-marker-for-virtual-curves) — user; used, good; no new dimension marker
- [266. Coordinate-only BCG functions keep their bounds; a limited audit](ideas.md#266-coordinate-only-bcg-functions-keep-their-bounds-a-limited-audit) — AI; used, minor; a limited audit
- [239. Inventory of coordinate-dependent code](ideas.md#239-inventory-of-coordinate-dependent-code) — AI; used, minor; the incomplete inventory
- [241. Segment–segment distance from a 2×2 Gram system](ideas.md#241-segmentsegment-distance-from-a-22-gram-system) — AI; pending, unknown; Gram-system distance, pending
- [240. Background survey of FrechetDist's coordinate assumptions](ideas.md#240-background-survey-of-frechetdists-coordinate-assumptions) — AI; pending, unknown; survey with no recorded result

### 55. Validating and timing the Hilbert code

The coordinate paths were checked before and after the Hilbert work (bits identical; frog bisection 2.01 vs 2.02 s). No external Hilbert-space Fréchet code exists, so the coordinate path is the reference. A stronger baseline with a precomputed distance matrix is pending.

- [314. Regression check of the coordinate paths](ideas.md#314-regression-check-of-the-coordinate-paths) — user; used, good; no regression on coordinates
- [309. Hilbert tests against coordinates and explicit feature maps](ideas.md#309-hilbert-tests-against-coordinates-and-explicit-feature-maps) — AI; used, good; tests against coordinates and feature maps
- [312. Hilbert timing script](ideas.md#312-hilbert-timing-script) — AI; used, good; timing script
- [311. A reproducible accuracy script in the repository](ideas.md#311-a-reproducible-accuracy-script-in-the-repository) — AI reviewer; used, good; accuracy script in the repository
- [296. Count oracle calls as the cost](ideas.md#296-count-oracle-calls-as-the-cost) — AI; used, good; oracle calls as the cost
- [315. Validate the Hilbert code against the library's own coordinate path](ideas.md#315-validate-the-hilbert-code-against-the-librarys-own-coordinate-path) — AI; used, minor; what the reference is
- [313. A stronger coordinate baseline with a precomputed distance matrix](ideas.md#313-a-stronger-coordinate-baseline-with-a-precomputed-distance-matrix) — AI; pending, unknown; a fairer baseline, pending

### 56. Complexity review of recent code

A review of a day's code produced ExactTables (its own group) and small src speed-ups (1.45× for frechet_d_r_compute at D = 1000). Proposals that would change bits or touched little-used code were declined. The width fix gave about 20%, where the agent had estimated up to 2.5×.

- [224. Complexity review of the last 24 hours of code](ideas.md#224-complexity-review-of-the-last-24-hours-of-code) — user; used, good; the review
- [225. Memoize segment–segment distances in `SweepDist_lb_compute`](ideas.md#225-memoize-segmentsegment-distances-in-sweepdist_lb_compute) — AI reviewer; used, minor; memo table
- [226. Reuse the heap key in `frechet_d_r_compute`](ideas.md#226-reuse-the-heap-key-in-frechet_d_r_compute) — AI reviewer; used, minor; reuse a key
- [229. `frechet_width`: build the nearest point only when kept (Vector-only method)](ideas.md#229-frechet_width-build-the-nearest-point-only-when-kept-vector-only-method) — AI reviewer; used, minor; width fix, smaller gain than estimated
- [227. Remove needless point copies in `SweepDist_compute` and `Morphing_monotonize`](ideas.md#227-remove-needless-point-copies-in-sweepdist_compute-and-morphing_monotonize) — AI reviewer; used, minor; fewer copies
- [228. A lazy binary heap instead of `PriorityQueue` in `SweepDist_compute`](ideas.md#228-a-lazy-binary-heap-instead-of-priorityqueue-in-sweepdist_compute) — AI reviewer; rejected, minor; faster heap, declined
- [231. `frechet_simplify_to_cardin` reads only `.leash`](ideas.md#231-frechet_simplify_to_cardin-reads-only-leash) — AI reviewer; rejected, minor; declined
- [232. Replace the SVD-based rank in the near-parallel branch of `fp_dist_segment_segment`](ideas.md#232-replace-the-svd-based-rank-in-the-near-parallel-branch-of-fp_dist_segment_segment) — AI reviewer; rejected, useless; would change bits
- [233. Reuse dot products in the segment kernel](ideas.md#233-reuse-dot-products-in-the-segment-kernel) — AI reviewer; rejected, useless; would change bits

### 57. Reporting the decider comparison

Results were broken down by query offset, sampled at 40 files per set, and focused on the worst geolife files, with caveats stated when claiming to beat the C++. A rerun after the Hilbert changes gave the same answers on 120,000 queries and ratios within 0.03 of the documented ones.

- [381. Times broken down by query offset](ideas.md#381-times-broken-down-by-query-offset) — AI; used, good; times by offset
- [394. Caveats when claiming to beat the C++](ideas.md#394-caveats-when-claiming-to-beat-the-c) — AI; used, minor; caveats when claiming a win
- [391. Benchmark on the worst geolife files](ideas.md#391-benchmark-on-the-worst-geolife-files) — AI; used, good; the worst files
- [392. A random sample of query files instead of full runs](ideas.md#392-a-random-sample-of-query-files-instead-of-full-runs) — user; used, good; a random sample
- [395. Rerun the C++ decider comparison after the Hilbert changes](ideas.md#395-rerun-the-c-decider-comparison-after-the-hilbert-changes) — user; used, good; rerun after later changes
- [387. The benchmark write-up (`examples/cpp_compare/README.md`)](ideas.md#387-the-benchmark-write-up-examplescpp_comparereadmemd) — AI; used, good; the write-up
- [390. Explain k and l of the query files (2^l, not 10^l)](ideas.md#390-explain-k-and-l-of-the-query-files-2l-not-10l) — AI; used, minor; what the file names mean
- [385. Run tags so variant runs do not overwrite results](ideas.md#385-run-tags-so-variant-runs-do-not-overwrite-results) — AI; used, minor; run tags
- [372. Where the benchmark files go](ideas.md#372-where-the-benchmark-files-go) — user; used, minor; file placement

### 58. Provenance of data and results

Checksums of every converted dataset, a source digest and snapshot for each step, and stale outputs moved aside: a table can say exactly what code and data produced it. Every checksum matched in fresh-copy and full runs.

- [455. A checksum manifest with directory digests](ideas.md#455-a-checksum-manifest-with-directory-digests) — AI; used, good; checksum manifest
- [462. Record a source digest and a source snapshot per step](ideas.md#462-record-a-source-digest-and-a-source-snapshot-per-step) — AI; used, good; source digest per step
- [466. Move stale outputs aside before replicating](ideas.md#466-move-stale-outputs-aside-before-replicating) — AI; used, minor; stale outputs moved aside
- [453. A seeded, committed 40-file decider sample](ideas.md#453-a-seeded-committed-40-file-decider-sample) — AI; used, good; seeded committed sample
- [454. A conversion script for the Pigeons data](ideas.md#454-a-conversion-script-for-the-pigeons-data) — AI; used, good; exact rebuild of pigeons
- [477. Storks and characters in setup (the `webpage` part)](ideas.md#477-storks-and-characters-in-setup-the-webpage-part) — user; used, good; gallery data in setup
- [476. Archive the disabled old downloader](ideas.md#476-archive-the-disabled-old-downloader) — user; used, good; old downloader archived

### 59. CMU motion capture example

The first real high-dimensional example: 41 CMU trials as curves in 46 dimensions. Cleaning was needed because the distance is a maximum: a single 178° Euler flip can decide it. Afterwards 40 of 41 nearest neighbours had the same activity.

- [341. `example_higher/`: real high-dimensional data](ideas.md#341-example_higher-real-high-dimensional-data) — user; used, good; the example directory
- [343. Clean the mocap data before taking a max-based distance](ideas.md#343-clean-the-mocap-data-before-taking-a-max-based-distance) — AI; used, good; cleaning before a max-based distance
- [346. All-pairs distance matrix with nearest-neighbour activity accuracy](ideas.md#346-all-pairs-distance-matrix-with-nearest-neighbour-activity-accuracy) — AI; used, good; all-pairs matrix and 1-NN accuracy
- [347. Stride subsampling plus approximation for all pairs](ideas.md#347-stride-subsampling-plus-approximation-for-all-pairs) — AI; used, good; subsampling plus approximation
- [345. Ordering checks between measures (`compare_two.jl`)](ideas.md#345-ordering-checks-between-measures-compare_twojl) — AI; used, good; ordering checks between measures
- [342. A mocap trial as a curve of joint angles](ideas.md#342-a-mocap-trial-as-a-curve-of-joint-angles) — AI; used, good; joint angles as coordinates
- [344. A robust downloader](ideas.md#344-a-robust-downloader) — AI; used, minor; robust downloader
- [348. More downloadable high-dimensional datasets](ideas.md#348-more-downloadable-high-dimensional-datasets) — AI; pending, unknown; more datasets, pending
- [349. Fréchet 1-NN accuracy on UEA datasets against DTW baselines](ideas.md#349-fréchet-1-nn-accuracy-on-uea-datasets-against-dtw-baselines) — AI; pending, unknown; UEA comparison, pending
- [351. Reuse the Conradi–Driemel CMU data (joint positions)](ideas.md#351-reuse-the-conradidriemel-cmu-data-joint-positions) — AI; rejected, unknown; joint positions, rejected

### 60. Finding applications for Hilbert-space Frechet

The user insisted on finding real data before implementing. A literature search found essentially no prior Fréchet-in-RKHS work, and KTH was chosen over protein paths, vineyards and single-cell data.

- [322. Find real-world data before implementing](ideas.md#322-find-real-world-data-before-implementing) — user; used, good; data first
- [316. Literature search for the Fréchet distance in kernel / Hilbert spaces](ideas.md#316-literature-search-for-the-fréchet-distance-in-kernel--hilbert-spaces) — user; used, minor; literature search
- [318. Protein transition paths (AdK, PSA) as a showcase](ideas.md#318-protein-transition-paths-adk-psa-as-a-showcase) — AI; rejected, unknown; protein paths, not chosen
- [323. Other high-dimensional data for the Hilbert work](ideas.md#323-other-high-dimensional-data-for-the-hilbert-work) — AI; rejected, unknown; other candidates
- [319. Vineyards: curves of persistence diagrams under a diagram kernel](ideas.md#319-vineyards-curves-of-persistence-diagrams-under-a-diagram-kernel) — AI; rejected, unknown; vineyards, rejected
- [320. Time courses of distributions (single-cell data) under MMD](ideas.md#320-time-courses-of-distributions-single-cell-data-under-mmd) — AI; rejected, unknown; single-cell data, rejected
- [321. Caveats for writing up kernel Fréchet results](ideas.md#321-caveats-for-writing-up-kernel-fréchet-results) — AI; pending, minor; caveats for a write-up

### 61. VPoint implementation details

Low-level choices in BCG's virtual points: a reference to the space, a mutable space whose deepcopy returns itself, a local Euclidean frame so existing kernels run unchanged, and allocation-free primitives.

- [273. A `VPoint` holds a reference to its space](ideas.md#273-a-vpoint-holds-a-reference-to-its-space) — user; used, good; reference to the space
- [279. `HilbertSpace` as a mutable struct with const fields; `deepcopy` returns itself](ideas.md#279-hilbertspace-as-a-mutable-struct-with-const-fields-deepcopy-returns-itself) — AI reviewer; used, good; mutable space, safe deepcopy
- [267. A local Euclidean frame for virtual-point geometry](ideas.md#267-a-local-euclidean-frame-for-virtual-point-geometry) — AI; used, good; local Euclidean frame
- [268. Inner products of differences as the alternative to the frame](ideas.md#268-inner-products-of-differences-as-the-alternative-to-the-frame) — AI reviewer; used, unknown; inner products, partly used
- [287. Specialize varargs and avoid an `MVector` merge for allocation-free primitives](ideas.md#287-specialize-varargs-and-avoid-an-mvector-merge-for-allocation-free-primitives) — AI; used, minor; allocation-free primitives
- [288. `is_generator` predicate in BCG](ideas.md#288-is_generator-predicate-in-bcg) — user; used, minor; naming

## Lowest-ranked groups

Routine housekeeping and small supporting work, ranked like the groups above, with shorter descriptions.

### 62. Documentation for the new features

Pages for the Fred comparison, the decider, the exact distance and the Hilbert machinery, and a description of every non-library file, enforced by a docs-coverage check in the gate.

- [478. A docs page comparing with Fred in high dimensions](ideas.md#478-a-docs-page-comparing-with-fred-in-high-dimensions) — user; used, good; the Fred comparison page
- [490. Pages for the new decider, exact distance and Hilbert machinery](ideas.md#490-pages-for-the-new-decider-exact-distance-and-hilbert-machinery) — user; used, good; decider, exact and Hilbert pages
- [492. Document every non-library file](ideas.md#492-document-every-non-library-file) — user; used, good; every file documented
- [458. A docs-coverage check in the gate](ideas.md#458-a-docs-coverage-check-in-the-gate) — AI reviewer; used, good; coverage check in the gate
- [489. Document `frechet_c_compute_bisect` and the boundary rules](ideas.md#489-document-frechet_c_compute_bisect-and-the-boundary-rules) — AI; used, minor; bisection and boundary rules documented
- [488. A Hilbert-space guide in BCG's docs](ideas.md#488-a-hilbert-space-guide-in-bcgs-docs) — AI; used, minor; BCG Hilbert guide
- [491. Build the docs in a scratch environment to check cross-references](ideas.md#491-build-the-docs-in-a-scratch-environment-to-check-cross-references) — AI; used, minor; cross-reference check

### 63. Releasing BCG and FrechetDist together

FrechetDist was developed against a local BCG branch and BCG was released first, without the local path ever reaching a commit. BCG 0.7.0 and 0.7.1 were registered in that order.

- [420. Do the FrechetDist work before releasing BCG](ideas.md#420-do-the-frechetdist-work-before-releasing-bcg) — user; used, good; order of the work
- [413. Develop FrechetDist against a local BCG branch](ideas.md#413-develop-frechetdist-against-a-local-bcg-branch) — AI; used, good; local development across packages
- [414. Keep the local `[sources]` line out of every commit and release](ideas.md#414-keep-the-local-sources-line-out-of-every-commit-and-release) — AI; used, good; the local path never committed
- [415. A scratch environment to test FrechetDist against the BCG branch](ideas.md#415-a-scratch-environment-to-test-frechetdist-against-the-bcg-branch) — AI; used, good; scratch environment for the branch
- [416. BCG 0.7.0 as a minor release, registered before FrechetDist](ideas.md#416-bcg-070-as-a-minor-release-registered-before-frechetdist) — user; used, good; BCG 0.7.0
- [422. Register BCG 0.7.1 and switch FrechetDist to it](ideas.md#422-register-bcg-071-and-switch-frechetdist-to-it) — user; used, good; BCG 0.7.1
- [423. Gate against the registered dependency before a release](ideas.md#423-gate-against-the-registered-dependency-before-a-release) — AI; used, good; gate against the registered dependency
- [417. Check the registry directly instead of polling](ideas.md#417-check-the-registry-directly-instead-of-polling) — user; used, minor; a broken poll
- [421. A minor BCG release now, without publishing](ideas.md#421-a-minor-bcg-release-now-without-publishing) — user; used, unknown; an unpublished patch release

### 64. Example harness and output discipline

A harness runs every example in a scratch directory under Xvfb and catches writes outside output/. On KDE Wayland, xvfb-run alone still let windows open.

- [442. A harness that runs every example (`run_all.rb`) and catches stray writes](ideas.md#442-a-harness-that-runs-every-example-run_allrb-and-catches-stray-writes) — user; used, good; the harness
- [443. Headless graphics: Xvfb with Wayland unset](ideas.md#443-headless-graphics-xvfb-with-wayland-unset) — AI; used, good; headless graphics that really are headless
- [433. Every script writes only under `output/`](ideas.md#433-every-script-writes-only-under-output) — user; used, good; every script writes to output/

### 65. Commits and version numbers

Numerical changes went into separate flagged commits, each passing the gate, and minor versions were bumped when exports or types changed.

- [425. Split the work into flagged commits, each passing the gate](ideas.md#425-split-the-work-into-flagged-commits-each-passing-the-gate) — AI; used, good; flagged commits
- [424. FrechetDist 3.3.0 as a minor release](ideas.md#424-frechetdist-330-as-a-minor-release) — AI; used, good; 3.3.0
- [418. FrechetDist 3.1.0 as a minor release](ideas.md#418-frechetdist-310-as-a-minor-release) — AI; used, minor; 3.1.0
- [419. Release 3.2.0 now without placeholders; push the docs later](ideas.md#419-release-320-now-without-placeholders-push-the-docs-later) — user; used, minor; 3.2.0 now, docs later
- [426. Restructure code to pass the audit limits](ideas.md#426-restructure-code-to-pass-the-audit-limits) — AI; used, minor; audit limits
- [427. Split files that reach the 800-line limit](ideas.md#427-split-files-that-reach-the-800-line-limit) — AI; used, minor; file-size limit
- [412. Example environments with QuickEnv and a local `[sources]` path](ideas.md#412-example-environments-with-quickenv-and-a-local-sources-path) — AI; used, minor; example environments

### 66. Examples gallery on GitHub Pages

The gallery moved to gh-pages after shrinking from 236–375 MB. An HTML player replaced the videos, which were about half the gallery.

- [500. An HTML player instead of videos](ideas.md#500-an-html-player-instead-of-videos) — user; used, good; player instead of videos
- [497. Archive `put_on_web`; publish the gallery on GitHub Pages](ideas.md#497-archive-put_on_web-publish-the-gallery-on-github-pages) — user; used, good; publish on gh-pages
- [501. Compress PNGs and remove duplicate data](ideas.md#501-compress-pngs-and-remove-duplicate-data) — AI; used, good; compressed images
- [498. Publish only if the gallery is under about 100 MB](ideas.md#498-publish-only-if-the-gallery-is-under-about-100-mb) — AI; used, good; size target
- [502. Deploy the gallery into `gallery/` on gh-pages](ideas.md#502-deploy-the-gallery-into-gallery-on-gh-pages) — AI; used, good; deployment
- [504. Test the pages in headless Chrome in real time](ideas.md#504-test-the-pages-in-headless-chrome-in-real-time) — AI; used, good; headless browser tests
- [499. Shrink media: drop PDFs, shrink GIFs, re-encode mp4](ideas.md#499-shrink-media-drop-pdfs-shrink-gifs-re-encode-mp4) — AI; rejected, minor; media shrinking, superseded
- [503. MathJax 3 over https](ideas.md#503-mathjax-3-over-https) — AI; used, minor; https MathJax
- [505. Remove stray path checks in the example functions](ideas.md#505-remove-stray-path-checks-in-the-example-functions) — AI; used, minor; leftover path checks

### 67. README and docs front page

The README was reworked into a short introduction with links. Installation, quick start and the algorithm list moved to their own pages.

- [486. A short README with a general introduction](ideas.md#486-a-short-readme-with-a-general-introduction) — user; used, good; short README
- [484. Installation and quick start on their own pages](ideas.md#484-installation-and-quick-start-on-their-own-pages) — user; used, good; installation and quick start pages
- [482. A detailed list of all algorithms (README, then `algorithms.md`)](ideas.md#482-a-detailed-list-of-all-algorithms-readme-then-algorithmsmd) — user; used, minor; list of algorithms
- [485. A task-to-function guide](ideas.md#485-a-task-to-function-guide) — AI; used, minor; task-to-function guide
- [479. A high-dimensional headline at the top of the README](ideas.md#479-a-high-dimensional-headline-at-the-top-of-the-readme) — user; used, minor; high-dimensional headline
- [487. Links between the docs site and GitHub](ideas.md#487-links-between-the-docs-site-and-github) — user; used, minor; links between site and GitHub
- [483. Fix the template badges](ideas.md#483-fix-the-template-badges) — AI; used, minor; badges
- [480. A GitHub Pages site for the repository](ideas.md#480-a-github-pages-site-for-the-repository) — user; rejected, useless; a site that already existed

### 68. Dependency and compat fixes

The work exposed a wrong DataStructures compat in BCG, an Aqua ambiguity, and allocation tests that failed on Julia 1.10.

- [207. DataStructures 0.19 required in BCG](ideas.md#207-datastructures-019-required-in-bcg) — AI; used, good; compat bug found and fixed
- [223. Move FrechetDist to the DataStructures 0.19 API](ideas.md#223-move-frechetdist-to-the-datastructures-019-api) — AI; used, good; API migration, bit-identical
- [208. Resolve an Aqua ambiguity with an explicit `AnyDim` method](ideas.md#208-resolve-an-aqua-ambiguity-with-an-explicit-anydim-method) — AI; used, minor; ambiguity fixed
- [220. Test on the Julia 1.10 compat floor in a scratch environment](ideas.md#220-test-on-the-julia-110-compat-floor-in-a-scratch-environment) — AI; used, minor; test on the compat floor
- [221. Allocation tests inside specialized functions](ideas.md#221-allocation-tests-inside-specialized-functions) — AI; used, minor; allocation tests done right

### 69. Repository cleanup and archiving

Obsolete files were archived with mirrored paths, not deleted, after smoke runs. examples/ was reorganized, and one Ruby runner replaced 19 shell scripts.

- [430. Archive obsolete files into a gitignored `archive/` with mirrored paths](ideas.md#430-archive-obsolete-files-into-a-gitignored-archive-with-mirrored-paths) — user; used, good; archive with mirrored paths
- [436. Reorganize `examples/`](ideas.md#436-reorganize-examples) — AI; used, good; examples reorganized
- [431. Smoke-run old examples before archiving](ideas.md#431-smoke-run-old-examples-before-archiving) — user; used, good; smoke runs before archiving
- [432. Move untracked leftovers into the archive rather than deleting them](ideas.md#432-move-untracked-leftovers-into-the-archive-rather-than-deleting-them) — user; used, good; archive, not delete
- [440. One Ruby query runner instead of 19 shell scripts](ideas.md#440-one-ruby-query-runner-instead-of-19-shell-scripts) — AI; used, good; one query runner
- [434. Drop the `julial` throwaway-environment dependency](ideas.md#434-drop-the-julial-throwaway-environment-dependency) — AI; used, minor; no throwaway environments
- [435. Rewrite and prune `.gitignore`](ideas.md#435-rewrite-and-prune-gitignore) — AI; used, minor; .gitignore pruned
- [439. Fix exit codes and remove debug prints in examples](ideas.md#439-fix-exit-codes-and-remove-debug-prints-in-examples) — AI; used, minor; exit codes and debug prints
- [438. Test `generate_examples.jl` on one example via pre-created directories](ideas.md#438-test-generate_examplesjl-on-one-example-via-pre-created-directories) — AI; used, minor; path check after the move
- [437. Limit `put_on_web` to the numbered example directories](ideas.md#437-limit-put_on_web-to-the-numbered-example-directories) — AI; rejected, unknown; superseded web script change

### 70. Killing benchmark runs by PID

The pattern given to pkill -f matched the AI's own shell command line and killed it twice, so benchmark processes are killed by their specific PID.

- [513. Kill background runs by PID, not `pkill -f`](ideas.md#513-kill-background-runs-by-pid-not-pkill--f) — AI; used, minor; kill by PID

### 71. The ideas file itself

The user's request to write ideas.md, the source of this ranking.

- [510. This document](ideas.md#510-this-document) — user; used, unknown; the ideas file

## Notes

- **Who proposed what paid off.** User-credited ideas were judged good in 82 of 117 cases. The rates were 176 of 367 for the main AI and 18 of 36 for AI reviewers. User ideas included most of the directions and rules (the goals, fair timing, reproducible tables) and several key mechanisms (lazy trees, sausage trees, the generic point type); AI ideas were mostly mechanisms, checks and tuning. Of the 20 highest-ranked groups, the leading idea is the user's in 10 and the AI's in 9.
- **Ported structure, then going beyond it.** The decider's core came from BKN in adapted form: the filters, the box search, and the boundary rule, which the AI called BKN's. FrechetDist pulled ahead through additions BKN lacks: geometry-aware trees, simplification rounds and the endpoint probe.
- **Cheap tests can lose to their own overhead.** Examples are the first boundary rule (idea 44), ball classifiers (idea 38), hybrid radii (idea 98), loop fusion (idea 164) and the near-total segment skip that saved little (idea 156). The rules that were kept had size limits or gates (ideas 48 and 105).
- **Harmful ideas were caught.** 15 ideas are marked harmful, 12 of them the AI's. None remains in use: 4 were tried and dropped, 5 reverted and 6 rejected. The user stopped two of them (ideas 128 and 468), and measurement or review caught others (for example ideas 230, 304 and 356).
- **Trust came from cross-checks more than from timings.** Answer comparisons, an independent checker and bit-identity gates found errors in Fred, in BKN built with -march=native, in the frog paper's reading of the Pigeons files and in FrechetDist's own tables path on virtual curves.
- **Measure before building.** Short measurements redirected the work several times: the plain decider against PID (idea 10), the lazy hierarchy (idea 12), the local listing (idea 157), the quick dog partition (idea 140) and the extrapolated hydraulic time (idea 356).

## Possible corrections

The labels in ideas.md were left unchanged here. The labels below may be worth revisiting.

- **244 (staged plan from a distance oracle):** the outcome is "used then reverted", but the entry says that the plan was superseded within minutes by the full kernel-level design. By the label definitions ("rejected — … or superseded"), "rejected" may fit better.
- **245 (exact tables from distances only):** the verdict is "good" while the outcome is "pending" and the Euclidean path was never switched. The definition of "good" is "clearly helped", so "unknown" may fit better, although the spike measured 4–5×.

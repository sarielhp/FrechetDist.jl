# Ideas of the third extraction (November 28–30, 2026)

The ideas tried in the sessions after [ideas.md](ideas.md) and [ideas_2.md](ideas_2.md)
were extracted: from the redesign of the box search to the release of the decider
comparison (commits 72817f5 to 2825fc3). The transcript was cut into six slices, each
read by one agent, and the entries are kept as the agents wrote them. Each entry gives
what was done, the credit, the outcome, a verdict and the evidence. The numbers are those
measured at the time, and later slices can overturn earlier ones (for example, the sweep
leaves: 4, then 6, then 64 cells). [good_ideas.md](good_ideas.md) keeps only what paid off
and is still in the code.


## Slice 0 (11-28T20:51 – 11-29T04:25)

### Compile-out instrumentation gate `xp_on()` (switches and counters)
- **What:** Switches and counters of `frechet_c_decide_exact` in `src/frechet_decide_experiment.jl` behind a function `xp_on() = false`; a script runs `@eval FrechetDist xp_on() = true` and then calls through `Base.invokelatest`, so the uses are recompiled in. While the gate is false the compiler removes them. A first draft used a constant `DECIDE_EXPERIMENT`; a spike showed that redefining the function folds the uses out (`@code_llvm` of the gated `f` is a bare `add`). Every switch only removes a shortcut, so the answers stay those of the plain sweep.
- **Credit:** AI.
- **Outcome:** used (commit 72817f5). `box_step!` was split into helpers and the switches moved into the filter functions to stay within the complexity limit of 15.
- **Verdict:** good.
- **Evidence:** snapshot comparison 274 + 1260 entries, 0 mismatches. Same answers on all 120,000 sample queries. Times 0.112 / 0.120 / 0.853 s before and 0.113 / 0.119 / 0.846 s after (sigspatial / characters / geolife).
- **When:** 11-28T23:50–23:58.

### Stale `xp_counts()` fix
- **What:** `xp_counts() = NamedTuple{XP_COUNTERS}(Tuple(XP_COUNT))` returned stale values. The AI said Julia cached the tuple conversion. It was replaced by `Dict(zip(XP_COUNTERS, copy(XP_COUNT)))`.
- **Credit:** AI.
- **Outcome:** used.
- **Verdict:** minor (a correctness fix to the measurement tool).
- **Evidence:** with `XP_COUNT[1] = 7` and then `xp_add!`, `xp_counts()[1]` printed 7 while the array held 8. After the fix it printed 7, then 8.
- **When:** 11-29T00:01–00:02.

### Ablation of the decider (`examples/benchmarks/paper/ablation.jl`)
- **What:** The 120-file BKN sample is timed with each part of the decider turned off, one process per run, and the run stops if any variant changes an answer. Each query records which test settled it. Variants: `pristine`, `all`, `-<switch>`, `-a+b` (several off) and `plain`. `summarize_ablation.rb` makes the tables.
- **Credit:** AI (the user asked for the experiments: "write it up, and then start the experiments").
- **Outcome:** used (72817f5).
- **Verdict:** good. It changed the picture of where the speed comes from.
- **Evidence:** slowdowns relative to `all` (sigspatial / characters / geolife):
  - box search off: 4.58 / 1.97 / 25.70×;
  - box rules off: 7.75 / 2.79 / 49.20×;
  - box rules off except skipping unentered boxes: 6.47 / 2.42 / 31.64×;
  - all filters off: 2.39 / 1.71 / 1.45×;
  - `plain` (everything off): 43 / 14 / 108×;
  - single filters: at most 1.26× (`-ball_walk` on characters);
  - `-skip_unentered`: 1.48 / 1.68 / 2.63×.

  Between 81% and 92% of queries are settled before any free-space search. "The box search only pays with its rules: without them it is slower than the banded sweep." The parts with BKN counterparts give the large factors. The full-box test from per-curve trees is worth 1.25× on geolife only. Noise is under about 8%.
- **When:** 11-28T23:59 – 11-29T00:44.

### Combined-switch ablation (filters overlap)
- **What:** Groups of switches are turned off together (`-a+b+...`), because turning off one filter at a time hides its effect: another test takes over its queries. A "settled by" table per variant shows which test takes over.
- **Credit:** AI.
- **Outcome:** used.
- **Verdict:** good (methodology).
- **Evidence:**
  - With `-box_far`, the upper bound settles 18.8% of the queries instead of 1.6%.
  - With `-vertex_walk`, the ball walk settles 23.8% instead of 4.1%.
  - All filters together are worth 2.39 / 1.71 / 1.45×, against at most 1.26× for any single one.
- **When:** 11-29T00:13–00:42.

### Work counters: cells examined against n·m, and hardness by distance to the threshold
- **What:** Counters of the cells, boundary intervals and boxes of each free-space search, reported per query file grouped by `l` (the distance of the query to the threshold) and by answer.
- **Credit:** AI (paper plan, experiments 2 and 3).
- **Outcome:** used.
- **Verdict:** good.
- **Evidence:**
  - With everything on, the search touches at most 1.5% of the n·m cells (0.08–0.34% on sigspatial and geolife), against 61–70% for the banded sweep alone.
  - Near the threshold, "yes" answers cost about twice "no" answers: geolife l = -10 takes 74.5 µs for yes and 45.9 µs for no.
- **When:** 11-29T00:35–00:44.

### Per-query profile against BKN (`bkn_profile.cpp`, `per_query.jl`, `compare_profiles.rb`)
- **What:** Both deciders are profiled query by query on the same 120,000 queries: the test that settles each one, its time and its boxes. `bkn_profile.cpp` runs BKN's `lessThanWithFilters` step by step, with their sources unchanged.
- **Credit:** AI.
- **Outcome:** used (63da42c).
- **Verdict:** good. It located the source of the "lead".
- **Evidence:**
  - On queries both programs search, the medians were 45.8 / 20.5 µs (C++ / ours) on sigspatial, 43.9 / 16.0 on characters and 94.6 / 54.1 on geolife, at about the same number of boxes (58/56, 55/49, 317/370).
  - 70–86% of the old lead came from these queries.
- **When:** 11-29T01:45–01:55.

### BKN is 5× faster with `-fno-math-errno` (libm `pow` calls)
- **What:** `perf` was blocked (`perf_event_paranoid` = 3), so the AI profiled the BKN binary with callgrind instead.
  - About half of the decider's instructions were libm `pow` calls, because BKN squares with `std::pow(x, 2)` and their default flags keep it as a call (96 call sites).
  - Rebuilt with their flags plus `-fno-math-errno`, the binary has no `pow` call left and gives identical answers.
  - Other binaries checked: `bkn_dist` has 98 `pow` call sites, `frog_driver` 2 and `cgal_dist` 0.
- **Credit:** AI.
- **Outcome:** used. From then on the fair C++ build includes `-fno-math-errno`. The README claim "Faster than the C++ codes" was found wrong and flagged for rewriting (not yet changed in this slice). Memory note `fair-cpp-benchmark` updated.
- **Verdict:** good. It overturned the main published claim.
- **Evidence:**
  - BKN decider on the sample: 0.267 / 0.409 / 1.615 s with their flags, 0.051 / 0.069 / 0.315 s with `-fno-math-errno`.
  - FrechetDist: 0.117 / 0.128 / 0.842 s, so C++ is 1.9–2.7× faster.
  - Callgrind of the whole run (parsing included) listed `strtod` at 47.77% and `____strtod_l_internal` at 23.12%, outside the timed part, and `__ieee754_pow_fma` at 20.14%.
- **When:** 11-29T01:46–01:55.

### Port the decider to C++ for a like-for-like comparison
- **What:** The user proposed porting our decider to C++ ("the right thing is then to convert our code to C++ to perform the real comparision"). The AI agreed to port only the decider, inside BKN's framework (their `Curve`, parser and driver), but first counted operations to separate algorithm from language.
- **Credit:** user.
- **Outcome:** pending in this slice (deferred until the operation counts were done).
- **Verdict:** unknown.
- **Evidence:** none in this slice.
- **When:** 11-29T02:44.

### Operation counts against BKN (`count_ops.rb`)
- **What:** Count free intervals, other point distances and boxes on the same queries: BKN through callgrind call counts on a `-fno-inline` counting build, ours through the counters. The counts are independent of machine and language.
- **Credit:** AI.
- **Outcome:** used. It showed the gap was extra work, not Julia, so porting was not worth it yet and the next step was to cut the work.
- **Verdict:** good (changed the plan).
- **Evidence:** 12,000 queries (every 10th file), C++ / ours:
  - free intervals: 98,326 / 518,370; 62,002 / 479,750; 610,834 / 5,746,231 (5.3 / 7.7 / 9.4×);
  - other distances: 1.43M / 2.17M; 0.90M / 1.40M; 5.86M / 11.6M (1.5–2×);
  - boxes: 70k / 32k; 37k / 34k; 523k / 383k.

  BKN's QSimple walks each box side with cheap distance tests and computes a free interval only where a free run starts or ends. Ours computes every interval that arc-length skipping does not pass over.
- **When:** 11-29T02:45 – 03:04.

### Exclude prefix-length distances from our counts (fair counting)
- **What:** A separate counter `prefix_distances` in `lazy_lens!`, subtracted from our distance count, because the C++ computes prefix lengths untimed when it reads a curve.
- **Credit:** AI.
- **Outcome:** used.
- **Verdict:** minor.
- **Evidence:** our "other distances" fell from 2,601,770 / 1,658,730 / 14,758,981 to 2,167,480 / 1,396,189 / 11,596,094.
- **When:** 11-29T02:57–03:04.

### C++ op-count normalization check (passes per query)
- **What:** The callgrind box counts were checked against the profile CSV, and the normalization by the number of passes in `count_ops.rb` was corrected (`bkn_profile` with 1 run decides each query twice).
- **Credit:** AI.
- **Outcome:** used (`count_ops.rb` edited; the details are truncated in the transcript).
- **Verdict:** unknown.
- **Evidence:** callgrind boxes 70,317 / 36,541 / 523,453 against the per-query CSV's 46,878 / 24,361 / 348,969.
- **When:** 11-29T04:01–04:02.

### Side runs through the trees (`tree_runs`, `side_run`/`tree_run`)
- **What:** The free run of a box side is found through the box tree. A node whose box is within r of the point is free end to end, a node farther away is empty, and free intervals are computed only in bottom nodes that cross the radius, so the work grows with the changes of the free space, not with the length. Later it was limited to ranges longer than `TREE_SCAN_MIN = 128` segments, because below that the descent costs more than it skips.
- **Credit:** AI.
- **Outcome:** used, with the 128 threshold.
- **Verdict:** minor.
- **Evidence:**
  - First version (03:31): `all` 4.3 / 1.4 / 15.8 s against `-tree_runs` 4.2 / 1.4 / 15.8 s, so no gain.
  - Later, geolife search with the tree for every range against the plain scan: 0.0644 against 0.0677 s; sigspatial 0.0160 against 0.0127 s (mixed).
  - Threshold, minimum of 10 passes: L = 0 gave 0.0106 / 0.0098 / 0.0523 s; L = ∞ gave 0.0106 / 0.0092 / 0.0530; L = 128 gave 0.0102 / 0.0088 / 0.0513 ("slightly best everywhere").
- **When:** 11-29T03:28–03:31, 04:20–04:23.

### Range splits of leaf boxes (`range_split`)
- **What:** Leaf boxes are split by ranges, down to `range_leaf()` cells, instead of being swept whole.
- **Credit:** AI.
- **Outcome:** tried, then superseded by the per-exit recursion within minutes.
- **Verdict:** unknown.
- **Evidence:**
  - `all` 0.042 / 0.036 / 0.332 s, with free intervals 938k / 793k / 10.3M.
  - `-range_split` on sigspatial: 0.039 s, with 1,118,129 free intervals (the rest of the output is truncated).
- **When:** 11-29T03:32.

### Per-exit box recursion (`box_exits!` with need bits, `side_exit`, splits across the longer side)
- **What:** The box search is redesigned along BKN's rules:
  - Each exit (top, right) is decided separately, and only exits someone needs are computed (`NEED_TOP` / `NEED_RIGHT`; positional `box_need`: boxes on the right edge of the diagram need only TOP, boxes on the top edge only RIGHT).
  - An exit is decided from its side alone when its free part is one run and all of it is reachable (`side_exit`, with a check of the segment across the box).
  - Otherwise the box is split in two across its longer side, the parts inherit the side runs, and the decided exits are written after the parts.
  - Leaves are chosen by area (`SWEEP_CELLS`, then 4).
- **Credit:** AI. **Similar to:** BKN's `getReachableIntervals` (QSimple intervals, boundary pruning).
- **Outcome:** used (uncommitted at the end of the slice). It is the base of every later gain in this slice.
- **Verdict:** good.
- **Evidence (stride 10, our time sigspatial / characters / geolife):**
  - First version: 0.0267 / 0.0225 / 0.1599 s, against the old 0.0220 / 0.0174 / 0.1162 s. Boxes doubled (824k against 383k on geolife) while free intervals fell 40–53%.
  - With the `side_exit` rule: geolife boxes 824k → 328k, free intervals 3.4M → 1.9M, cells swept 727k → 168k; times 0.0257 / 0.0185 / 0.1151 s.
  - 0 disagreements on 15k random decisions, snapshots bit-identical, and all 120,000 sample answers agree with C++.
- **When:** 11-29T03:36–03:45.

### Bug fix: side runs of undecided sides were not passed to the parts
- **What:** `side_exits` dropped the run of a side it could not decide, so every part recomputed it. The fix keeps the run (`top = run`) and passes it on.
- **Credit:** AI.
- **Outcome:** used.
- **Verdict:** good.
- **Evidence:**
  - Before: 350k fresh runs averaging 46 segments, 0 inherited.
  - After: 211,793 runs, 138,385 inherited, free intervals 1.77M.
  - Geolife search time (searched queries only): 88 → 73 ms.
- **When:** 11-29T03:51–03:52.

### Arc-length skipping in the segment-across-box check (`line_free`)
- **What:** The check that the segment across a box is free skips vertices by the prefix lengths of the other curve instead of testing each one.
- **Credit:** AI.
- **Outcome:** used.
- **Verdict:** minor (fewer operations, no time gained).
- **Evidence:** 2.5M fewer distances on geolife; times 0.0261 / 0.0194 / 0.1155 s, against 0.0257 / 0.0185 / 0.1151 before.
- **When:** 11-29T03:48–03:49.

### First row and column by skipping (`first_edges`)
- **What:** The entries along the first row and column of the diagram are computed by arc-length skipping instead of segment by segment (790k of the 1.70M free intervals came from them, 754 per search).
- **Credit:** AI. **Similar to:** BKN `getLastReachablePoint` (doubling steps by curve length).
- **Outcome:** used.
- **Verdict:** minor.
- **Evidence:** free intervals 1,695,628 → 911,256; geolife search 73 → 76 ms (no time gain).
- **When:** 11-29T03:53–03:54.

### Corner box needs only one exit (`NEED_EITHER`)
- **What:** The box holding the last cell needs only one of its two exits to reach the top-right corner. `bs.corner` records which exit holds it.
- **Credit:** AI.
- **Outcome:** used.
- **Verdict:** minor.
- **Evidence:** geolife boxes 328,493 → 299,922. The time first rose to 0.0946–0.103 s, which turned out to come from a type instability (next entry).
- **When:** 11-29T03:55–03:56.

### Type-instability fix in `side_exits` (two closure types in one variable)
- **What:** `@code_warntype` showed `side_exits` was type-unstable because the same variable held two different closure types. Each side was moved into a helper call (`one_exit`).
- **Credit:** AI.
- **Outcome:** used.
- **Verdict:** good (fix).
- **Evidence:** geolife search 0.0946–0.103 s → 0.0755 / 0.0767 s.
- **When:** 11-29T03:56–03:57.

### Remembering partial side scans (`Scan`, `SCAN_NONE`)
- **What:** What is known of a side (the free run of its scanned segments) is passed down, so a part does not rescan segments an enclosing box already scanned.
- **Credit:** AI.
- **Outcome:** used (kept in the code that followed).
- **Verdict:** minor.
- **Evidence:** on geolife q271, free intervals 5,725 → 3,504 and boundary intervals 4,501 → 2,280, but the time stayed the same (240.5 µs; 0.0763 / 0.0754 s per pass). The AI's conclusion: "the cost is overhead, not the counted operations".
- **When:** 11-29T04:11.

### Split boxes where the side run breaks or the crossing line is blocked
- **What:** An undecided box is split where its side's run is broken, or at the vertex that blocks the segment across it (`line_free` returns the blocking vertex), instead of in the middle. A third hint, splitting at the first entry, was tested and dropped. Balance guards (1/4, 1/8, 1/16) did not help.
- **Credit:** AI.
- **Outcome:** used: the run-break and blocked-line splits, with no guard. The entry hint was rejected.
- **Verdict:** good (largest single gain in the slice).
- **Evidence:**
  - Geolife q271: boxes 2,529 → 331 (65 µs, run-break only) → 63 boxes (35 µs, all hints).
  - Geolife search per pass: run-break only 0.0680 / 0.0656 s; all three hints 0.0926 s; break + entry 0.0909 s; break + line 0.0624 s (repeat 0.0645 s); with guards 0.0666–0.0696 s.
  - Stride 10: 0.0224 / 0.0183 / 0.0961 s, boxes 31,506 / 28,049 / 207,679, free intervals 81,809 / 67,267 / 510,115. Fair C++: 0.0150 / 0.0110 / 0.0541 s, boxes 46,878 / 24,361 / 348,969.
- **When:** 11-29T04:12–04:16.

### Sweep leaf size (`SWEEP_CELLS`)
- **What:** The area below which a box is swept cell by cell was swept over 1, 2, 4 and 8.
- **Credit:** AI.
- **Outcome:** used: kept at 4 for now, although 8 measured fastest.
- **Verdict:** minor.
- **Evidence:** geolife search time and free intervals: leaf 1: 83.6 ms, 829k; leaf 2: 79.4 ms, 859k; leaf 4: 77.9 ms, 894k; leaf 8: 74.1 ms, 1,035k.
- **When:** 11-29T04:04–04:05.

### Drop the simplification rounds from the default decider
- **What:** `decide_simplified`'s decisions on simplified curves (error r/8) settle almost nothing on this data, so they were removed from the default order (gated, not deleted).
- **Credit:** AI.
- **Outcome:** used.
- **Verdict:** good.
- **Evidence:**
  - They settle 0.3% of the queries (1% on geolife).
  - Stride 10, geolife: 0.117 → 0.109 s without them; later 0.106 → 0.084 s.
  - On geolife q271 they wasted about 100 µs without settling it: `simplify_vertices` 15.1 µs, searches 25.8 + 10.9 µs.
- **When:** 11-29T04:06–04:19.

### Drop the greedy vertex walk from the default decider (and try it after far-vertex)
- **What:** Removing the vertex walk lets the ball walk take its queries. The vertex walk was also tried again, placed after the far-vertex test.
- **Credit:** AI.
- **Outcome:** removing it was used. Placing it after far-vertex was tried and not used.
- **Verdict:** minor.
- **Evidence:**
  - Stride 10: `-simplify` 0.019 / 0.016 / 0.084 s against `-vertex_walk+simplify` 0.018 / 0.016 / 0.089 s.
  - Library defaults without both: 0.0212 / 0.0189 / 0.0726 s, with distances 319k / 323k / 1.11M (from 2.06M / 1.27M / 10.2M).
  - Vertex walk after far-vertex: 0.0216 / 0.0192 / 0.0753 s, so it was removed again.
- **When:** 11-29T04:06–04:20.

### Ball walk with single steps on one curve (`single_steps`)
- **What:** A ball walk that can advance on one curve alone (switch `single_steps`).
- **Credit:** AI.
- **Outcome:** pending (the slice gives no decision).
- **Verdict:** unknown.
- **Evidence:**
  - With the switch on, ball-walk distances were 290,956 against 1,009,424 with it off (geolife, vertex walk and simplification off).
  - Times: `-vertex_walk+simplify` 0.018 / 0.016 / 0.089 s, and with `-single_steps` added 0.017 / 0.013 / 0.077 s. Noise was later measured at ±8%.
- **When:** 11-29T04:17–04:19.

### Prefix lengths computed when a `DecideCurve` is built
- **What:** `tree_lens(tree)` is called in the `DecideCurve` constructor instead of lazily at the first decision, mirroring the C++, which computes them when it reads a curve. The docstring was updated.
- **Credit:** AI. **Similar to:** BKN `Curve` (prefix lengths at load).
- **Outcome:** used (uncommitted at the end of the slice).
- **Verdict:** minor (fairness and less time inside the decisions).
- **Evidence:** the profile showed the lazily computed prefix lengths at about 8% of the decision time (the `resize!` allocation plus the sums).
- **When:** 11-29T04:07–04:17.

### Minimum of 10 passes for microbenchmarks
- **What:** Search-time microbenchmarks report the minimum of 10 passes instead of the mean of 5, because run-to-run noise (about ±8%) hid the differences between variants.
- **Credit:** AI.
- **Outcome:** used.
- **Verdict:** good (methodology).
- **Evidence:** repeated mean-of-5 runs at L = 10⁹ gave 0.0582 and 0.0657 s. With minimums, the `TREE_SCAN_MIN` variants separated to within about 0.002 s.
- **When:** 11-29T04:22–04:23.

### Allocation in the box search (41 MB per pass)
- **What:** The profile showed allocation and GC at about 13% of samples. `@allocated` gave 41.1 MB per pass over the geolife searched queries, and 38,464 bytes for one job.
- **Credit:** AI.
- **Outcome:** pending (measured only).
- **Verdict:** unknown.
- **Evidence:** 41.1 MB per pass; GenericMemory 1,929 self-samples on geolife.
- **When:** 11-29T03:46–03:54.

### Port BKN's adaptive (simultaneous) greedy walks
- **What:** Most queries that BKN settles with filters but we send to the search are "yes" answers that their `adaptiveGreedy` and `adaptiveSimultaneousGreedy` find and our ball walk misses (378 of 436 on characters). The AI began reading their `isFree` tests (midpoint plus curve lengths).
- **Credit:** AI. **Similar to:** BKN `Filter::adaptiveSimultaneousGreedy`.
- **Outcome:** pending at the end of the slice.
- **Verdict:** unknown.
- **Evidence:** queries BKN filters and we search, C++ / ours:
  - sigspatial: sim_greedy 64 (0.2 / 1.1 ms), greedy 72 (0.2 / 1.4 ms);
  - characters: sim_greedy 262 (0.6 / 2.3 ms), greedy 116 (0.2 / 0.9 ms);
  - geolife: sim_greedy 99 (0.6 / 2.4 ms).

  At the end of the slice ours takes 0.0210 / 0.0189 / 0.0710 s, against 0.0150 / 0.0110 / 0.0541 s for the fair C++.
- **When:** 11-29T04:23–04:25.

## Slice 1 (11-29T04:25 to 11-29T06:08)

All on the BKN decider benchmark sample (sigspatial / characters / geolife, stride 10, 4000 queries each), single thread. Times are in the order sigspatial / characters / geolife unless stated otherwise. "C++" is BKN's decider built with -fno-math-errno. Decision answers were checked after each change (`quick.jl`: 0 disagreements in 3000 random trials; snapshots: 0 mismatches).

### Tighter walk balls: leave out the step's first segment (`step_ball`)
- **What:** In the greedy ball walk a step from vertex a to b is tested by the ball of the piece p[a+1:b], or by the point p[a] if the step stays at a, not by the ball of p[a:b]. The first segment is covered by the free cell the walk starts in, which is convex.
- **Credit:** BKN (their `isFree` balls start at pos+1). The AI applied it.
- **Outcome:** used.
- **Verdict:** minor.
- **Evidence:** Not measured on its own. After the change the FD/C++ totals were 21.5/15.0, 18.1/11.0 and 71.1/54.1 ms. The loss on queries that C++ settles with a filter and FD by a search ("fs") stayed at 2.3 / 3.6 / 3.4 ms.
- **When:** 11-29T04:25.

### Two greedy walks: proportional steps, then BKN-style steps on one curve
- **What:** The AI ported BKN's adaptiveGreedy and adaptiveSimultaneousGreedy to find out why our ball walk failed where they succeed. A trace showed the cause: at large step sizes our single-curve steps ran one curve to its end (q went from 1 to 114 while p stayed at 1) and cornered the walk. The fix keeps two walks: the proportional ball walk, then a walk of single-curve steps with BKN's rules. When both curves can step, it takes the step that ends at the closer pair and grows the step. When only one can step, it takes that step without growing.
- **Credit:** BKN (adaptiveGreedy / adaptiveSimultaneousGreedy, ported and combined by the AI).
- **Outcome:** used.
- **Verdict:** good.
- **Evidence:**
  - On the queries the C++ greedy filters settle but our walk did not (134 / 367 / 121), the ports settled them and ours did not: sim 110 / 344 / 106, adg 62 / 113 / 30, ours 0 / 0 / 1.
  - Yes-queries settled by walk variants: sim\|adg 1774 / 1596 / 1602, against cpp_greedy 1247 / 1147 / 696.
  - Queries that FD searched but C++ filtered fell from 136 / 425 / 139 to 32 / 78 / 45. Their cost ("fs") fell from 2.3→0.5, 3.6→0.9 and 3.4→1.2 ms.
  - Interleaved A/B with and without the single-curve walk: 19.53 vs 19.68, 15.77 vs 16.02 and 68.91 vs 69.18 ms. The C++-filtered part went from 7.05→6.58, 6.11→5.68 and 9.67→8.34 ms.
- **When:** 11-29T04:26–04:30.

### Filter order as in BKN: one-curve walk, far test from where it stopped, then proportional walk
- **What:** `decide_simplified` now runs the filters in BKN's order:
  - `one_curve_walk` (the single-step walk) first;
  - then `far_from`, which looks for a far vertex at offsets growing by 1.5 from where that walk stopped (as BKN's `negative` starts from adaptiveGreedy's position);
  - then the proportional walk.
- **Credit:** BKN (the order of `lessThanWithFilters`). The AI applied it.
- **Outcome:** used.
- **Verdict:** good.
- **Evidence:**
  - Interleaved timing went from 17.99 / 13.91 / 63.64 to 16.61 / 13.56 / 61.47 ms (C++ 15.04 / 10.96 / 54.13). That is a gap of 10% / 23% / 14%.
  - Stage counts per dataset (settled / reached, time):

    | Stage | sigspatial | characters | geolife |
    |---|---|---|---|
    | walk1 | 984/1757, 4.88 ms | 793/2138, 4.46 ms | 569/1883, 7.02 ms |
    | far_from | 264/773, 2.04 ms | 268/1345, 2.4 ms | 301/1314, 4.6 ms |
    | walk2 | 62/509, 1.17 ms | 356/1077, 2.02 ms | 100/1013, 3.49 ms |
- **When:** 11-29T04:51–04:52.

### Drop the spread far-vertex probes (`far_vertex`, `near_guess`)
- **What:** The far test that probed vertices spread from both ends of a curve (with the `near_guess` shortcut) ran after `far_from` and was removed. `far_from` is the only far test left.
- **Credit:** AI.
- **Outcome:** used.
- **Verdict:** minor.
- **Evidence:** Once `far_from` had run, `far_vertex` settled only 21 of 447 / 34 of 721 / 24 of 913 queries and cost 1.31 / 1.66 / 4.14 ms. After the removal the interleaved timing went from 16.61 / 13.56 / 61.47 to 16.52 / 13.42 / 60.10 ms.
- **When:** 11-29T04:52–04:54.

### Far test by arc-length balls instead of a box-tree descent (`near_curve`)
- **What:** `near_curve(x, q, lq, r_sq)` no longer descends the bounding-box tree. It walks along q by piece balls with doubling and halving steps, as BKN's isPointTooFarFromCurve does:
  - a piece whose ball is farther than r is skipped and the step doubles;
  - otherwise the step halves;
  - a single segment is decided by its free interval;
  - if the ball's centre (a vertex of q) is within r, the test answers at once.

  This was compared first with a port of BKN's `negative`.
- **Credit:** user (the suggestion to replace boxes by balls or disks), with the stepping of BKN's isPointTooFarFromCurve.
- **Outcome:** used.
- **Verdict:** good.
- **Evidence:**
  - Before the change, `far_vertex` settled 186 / 203 / 197 queries and cost 3.37 / 3.53 / 10.02 ms (82k / 92k / 287k box tests). BKN's `negative` settled 22 / 86 / 83 and cost 1.82 / 1.78 / 3.23 ms.
  - The ball version settles the same 186 / 203 / 197 queries in 2.49 / 2.54 / 6.76 ms, with 0 box tests.
  - The vertex shortcut brings that to 2.25 / 2.47 / 6.17 ms, and the free intervals fall from 9168 / 8788 / 21520 to 2589 / 1263 / 4085.
- **When:** 11-29T04:41–04:43.

### Full-box test by piece balls instead of bounding boxes (`balls_full`)
- **What:** A box is settled as full when the balls of its two pieces (`piece_ball`, from prefix lengths) are within r, in place of the bounding-box test `pieces_within`. This was later dropped (see "Remove the full-box test").
- **Credit:** user ("replace a box with a ball/disk"). Similar to: BKN's ball tests. Old idea 38 tried balls as a second classifier.
- **Outcome:** used then reverted (removed at 06:08).
- **Verdict:** useless.
- **Evidence:**
  - balls_full against box_full: 19.35 vs 19.30, 14.78 vs 15.10 and 69.18 vs 68.43 ms, so neutral.
  - Box tests fell (73,387→27,904 sigspatial; 540,342→170,645 geolife), but distances rose (438,531→472,192; 1,616,981→1,866,936).
  - After all box tests became ball tests, no decision built any lazy box: 0 of 3634 / 1854 / 3476 curves had built boxes.
- **When:** 11-29T04:43–04:44 (removed 06:05–06:08).

### Remove the tree scans of box sides (`tree_run`, `TREE_SCAN_MIN`)
- **What:** The search no longer finds the free runs of long box sides through the trees, which classified nodes as all-free or all-empty by their boxes. It always uses the arc-length-skipping scan. The unused box helpers (`node_gap_sq`, `node_far_sq` for box trees) were deleted.
- **Credit:** AI.
- **Outcome:** used.
- **Verdict:** minor.
- **Evidence:**
  - "No tree scans" against "tree scans" (A/B): 18.83 vs 19.10 and 14.85 vs 15.08 ms.
  - Together with balls_full: 19.03→18.43, 15.08→14.53 and 67.42→66.04 ms.
  - Over the whole round, from 19.2 / 15.8 / 69.2 to 18.5 / 14.4 / 66.1 ms (C++ 15.0 / 11.0 / 54.1).
- **When:** 11-29T04:44–04:47.

### Hoist per-search invariants into `BoxSweep`
- **What:** The prefix lengths `lp` and `lq`, `r = sqrt(r_sq)` and `r_in` are computed once per search and stored in `BoxSweep`. Before, each box recomputed them (`tree_lens(...)`, `sqrt(...)`).
- **Credit:** AI.
- **Outcome:** used.
- **Verdict:** minor.
- **Evidence:** Interleaved timing went from 18.47 / 14.36 / 66.16 to 17.93 / 14.41 / 63.74 ms.
- **When:** 11-29T04:47–04:48.

### Inside a run, decide a segment by its end vertices (`side_interval`), carrying the vertex distance
- **What:** While scanning a box side inside a free run, a segment whose two end vertices are within r (with a 1e-9 margin) is (0, 1) without computing its free interval. From 05:25 the squared distance to the vertex is carried from one step to the next, so such a segment costs one distance.
- **Credit:** BKN (the qsimple shortcut: inside a run, a free end vertex makes the whole segment free).
- **Outcome:** used.
- **Verdict:** minor.
- **Evidence:**
  - Free intervals fell from 78,093 / 64,969 / 449,038 to 62,488 / 51,549 / 393,697. That is below the C++ on sigspatial (65.6k) and geolife (407k), but still above it on characters (41.3k).
  - Time was unchanged: 17.99 / 13.91 / 63.64 ms, and again unchanged after the 05:25 change.
- **When:** 11-29T04:49–04:50, 05:25.

### Reuse the edge arrays of the search (no allocation per search)
- **What:** The search's two boundary arrays (`left`, `bot`) are reused across searches instead of being allocated fresh each time, as BKN reuses the vectors of its FrechetLight object.
  - First version: a buffer in each lazy or sausage tree (`edge_buffer`). It was reverted at 04:41 because per-query timing showed no gain and it added a thread-safety risk.
  - Restored at 05:02 under whole-pass timing.
- **Credit:** AI. Similar to: BKN's reuse of FrechetLight buffers.
- **Outcome:** used (after a first revert).
- **Verdict:** good.
- **Evidence:**
  - First try: allocation per pass fell from 4.5 / 3.2 / 40.6 MB to 0.0 / 0.0 / 0.1 MB, but per-query timing was unchanged (19.22 vs 19.40 ms).
  - Second try, whole pass on the searched class:

    | Dataset | Allocation per pass | GC per pass | Time |
    |---|---|---|---|
    | characters | 2868.6 KB → 11.1 KB | — | 7.773 → 7.409 ms |
    | geolife | 37,411.5 KB → 60.9 KB | 2.334 → 0 ms | 53.220 → 51.942 ms |
  - The library's threaded loops never call the decider (checked).
- **When:** 11-29T04:32–04:41, 05:02, 05:34–05:35.

### One shared task-local workspace for the edge arrays instead of per-tree buffers
- **What:** The per-tree `edges` fields of LazyBoxTree and SausageTree were removed. `search_edges(m - 1, n - 1)` lends two task-local buffers. These stay hot in cache, whereas each tree's own buffer is cold when its curve comes up again.
- **Credit:** AI.
- **Outcome:** used.
- **Verdict:** good.
- **Evidence:**
  - First-edge computation, per-tree buffers against shared buffers: 0.297 vs 0.276, 0.378 vs 0.334 and 4.011 vs 1.224 ms.
  - Searched-class stages afterwards: blocks 9.764 / 6.513 / 51.295 ms.
- **When:** 11-29T05:51–05:52.

### Galloping search starts linearly (`FIRST_BEYOND_LINEAR = 8`)
- **What:** `first_beyond`, the doubling-then-halving search over prefix lengths in the arc-length skip, first checks the next 8 vertices one by one, because most skips are short.
- **Credit:** AI.
- **Outcome:** used then reverted. It was removed at 05:58, when the ball scans made `first_beyond` unused.
- **Verdict:** minor.
- **Evidence:**
  - Skip statistics on characters: 127,697 attempts, 83,257 successful, 469,909 segments skipped.
  - Whole pass on the searched class: characters 7.41→7.23 ms, geolife 51.9→50.7 ms, sigspatial 8.87 ms (C++ 8.62).
- **When:** 11-29T05:03–05:04.

### Leaf size of the box search (`SWEEP_CELLS`)
- **What:** The leaf size, below which boxes are swept cell by cell, was swept over 2, 4, 8, 16 and 32 on the searched class.
- **Credit:** AI.
- **Outcome:** pending. It was kept at 4 in this slice, although larger values looked faster on geolife.
- **Verdict:** unknown.
- **Evidence:** Whole-pass times on the searched class, characters / sigspatial / geolife (ms):

  | SWEEP_CELLS | Times | Boxes | Free intervals |
  |---|---|---|---|
  | 2 | 7.47 / 9.06 / 53.07 | | |
  | 4 | 6.88–7.00 / 8.91–8.94 / 50.99–51.13 | 25.3k / 27.4k / 180k | 48k / 58k / 383k |
  | 8 | 7.22 / 8.81 / 50.87 | | |
  | 16 | 6.54–7.05 / 8.10–8.58 / 47.2–47.4 | 22.6k / 22.5k / 135k | 73k / 85k / 513k |
  | 32 | 6.95 / 8.45 / 45.55 | | |

  The runs were noisy: the setting of 4 measured 6.88 on one run and 7.23 on another.
- **When:** 11-29T05:04–05:06.

### Split boxes at halves instead of at tree-node boundaries
- **What:** `split_range` cuts a box side in halves (as BKN does) instead of at the boundary of the children of its tree node. `node_of` is then the identity for box trees.
  - First tried at 04:57 and reverted.
  - Adopted at 06:01, once no box test used tree nodes any more.
- **Credit:** BKN (splitAndRecurse at halves). The AI applied it.
- **Outcome:** used (on the second try).
- **Verdict:** minor.
- **Evidence:**
  - First try: one characters query went from 63 to 49 boxes, but the totals rose from 26.1k / 24.9k / 177k to 27.6k / 26.8k / 193k. Time was about the same (16.23 / 13.19 / 60.16 ms).
  - Second try: 25.1k / 25.0k / 188.8k boxes. Stages went from 7.28 / 5.99 / 44.16 to 6.77 / 5.85 / 42.69 ms.
  - Fair whole pass after it, FD against C++: sigspatial 7.6–8.3 vs 8.9–9.2, characters 6.74–6.84 vs 4.95–4.97, geolife 44.7–45.4 vs 47.0.
- **When:** 11-29T04:57–04:58, 06:01–06:02.

### Variants of the split hints (where an undecided side suggests splitting)
- **What:** Several variants of the split hints (`sc`, `sr`) were tried:
  - no hints;
  - hints only away from the ends (margin 1/2, 1/3, 1/4 or 1/8 of the side);
  - hints only for sides longer than T (8, 16, 32, 64);
  - no hint on the last row;
  - only the across hint, or only the along hint;
  - halves, or tree-aligned fallbacks.
- **Credit:** AI.
- **Outcome:** tried, not used. The current hints stayed.
- **Verdict:** useless.
- **Evidence:** Boxes, sigspatial / characters / geolife:

  | Variant | Boxes |
  |---|---|
  | Current hints (04:57 baseline) | 27.4k / 25.3k / 180k |
  | No hints (04:57 baseline) | 33.6k / 26.0k / 274k |
  | Balanced hints at 1/8 | 28.3k / 25.5k / 229k |
  | No hint on the last row | 28.4k / 27.6k / 187k |
  | Current hints (with halves, 06:01) | 25.1k / 25.0k / 188.8k |
  | No hints (with halves) | 29.5k / 22.1k / 285k |
  | Across only (with halves) | 29.3k / 26.7k / 306k |
  | Along only (with halves) | 26.1k / 24.5k / 194k |
  | T = 8 (with halves) | 25.1k / 24.8k / 192k |
  | T = 64 (with halves) | 27.0k / 25.2k / 206k |

  Without hints, the stage time on geolife rose to 54.1 ms.
- **When:** 11-29T05:04, 05:23–05:25, 06:02–06:05.

### Static (SVector) bounding-box corners in `DecideCurve`
- **What:** `lo` and `hi` of DecideCurve were stored as static points inside the struct instead of `Vector{Float64}`, to avoid following a pointer.
- **Credit:** AI.
- **Outcome:** tried, not used (reverted, since it changed a public type's parameters for nothing).
- **Verdict:** useless.
- **Evidence:** 16.51 / 13.37 / 59.08 ms against 16.50 / 13.44 / 59.19 ms, so no measurable change.
- **When:** 11-29T04:55–04:56.

### A blocked vertex line empties an exit side (`blocked_line`, `line_failed`)
- **What:** When the line-across test fails at vertex jj and nothing enters below it (`no_entry`), check whether the line of that vertex is blocked (`line_blocked`). If it is, the exit side is decided empty instead of splitting the box.
- **Credit:** AI. Related: old idea 53 ("Blocked row or column inside a block").
- **Outcome:** tried, not used (reverted).
- **Verdict:** harmful.
- **Evidence:**
  - Exits decided this way: 387 / 686 / 1996.
  - Boxes fell from 26,153 to 24,533 (sigspatial) and from 24,210 to 21,300 (characters).
  - But the searched-class time rose: characters full 7.605 → 7.966 ms and geolife 53.70 → 58.22 ms, measured against the rule switched off.
- **When:** 11-29T05:45–05:47.

### Measure the splits that could have been saved
- **What:** Instrumentation counted the splits whose two parts ended with the box's side as one run (or empty), which a better rule could have settled without splitting, and the boxes below them.
- **Credit:** AI.
- **Outcome:** pending. It was measured and not acted on, except for the blocked-line attempt above.
- **Verdict:** unknown.
- **Evidence:**
  - Splits: 12,868 / 11,757 / 87,779. Savable splits: 6,308 / 3,831 / 31,896.
  - Boxes below the outermost savable split: 18,966 / 10,438 / 109,778.
  - Kinds on sigspatial: no run 0, run unreachable 4,291, run all reachable 5,589.
- **When:** 11-29T05:43–05:44.

### First edges by piece balls (BKN `getLastReachablePoint` style)
- **What:** `first_edges!` computes the reachable part of the first row and column by skipping runs of segments whose piece ball lies within r, with doubling steps, instead of the arc-length skip from one vertex.
- **Credit:** user (replace boxes with balls), with the technique of BKN's getLastReachablePoint.
- **Outcome:** used. It went into `first_edges!` at 05:54.
- **Verdict:** minor.
- **Evidence:** In the scratch version, 0.290→0.243, 0.335→0.285 and 4.111→3.806 ms, with 0 differences.
- **When:** 11-29T05:48, 05:54.

### Side scans by piece balls with doubling and halving steps (`free_run_from`, `piece_skips`)
- **What:** The scan of a box side for its free run now steps over pieces of the other curve by their balls (`piece_ball`), as BKN's continueQSimpleSearch does:
  - outside the run, a piece whose ball is farther than r is empty, and the step doubles;
  - inside the run, a piece whose ball is within r − rad is all free;
  - otherwise the step halves, down to single segments.

  This replaces the arc-length galloping skip from a single vertex (`skip_known`, `first_beyond`).
- **Credit:** user (the suggestion to replace boxes by balls or disks), with the technique of BKN's continueQSimpleSearch.
- **Outcome:** used.
- **Verdict:** good.
- **Evidence:**
  - Full-row scans in scratch, gallop against balls: 94.5 vs 47.2, 28.3 vs 18.3 and 586.1 vs 298.3 ms, with 0 differences in 173,247 / 97,417 / 1,131,827 scans. Free intervals were 641k vs 624k, 347k vs 362k and 4.48M vs 4.59M, after a fix: the first version computed 786k on characters.
  - In the library, stages went from 8.81 / 6.96 / 50.56 to 7.70 / 6.24 / 45.41 ms.
  - Fair whole pass: sigspatial 8.39–8.77 vs C++ 9.01–9.16, now ahead; characters 7.15–7.27 vs 4.98–5.18; geolife 48.3–48.4 vs 46.7–47.1. Snapshots showed 0 mismatches.
- **When:** 11-29T05:52–05:56.

### Vertex-line test (`line_free`) skips vertices by piece balls
- **What:** `line_free` checks whether the segment across a box at a given point is free. It now skips runs of vertices of the other curve by their piece balls, as the side scans do, instead of the arc-length skip from one vertex. That made `first_beyond` and `FIRST_BEYOND_LINEAR` unused, and they were removed.
- **Credit:** user (balls for boxes), as BKN does it.
- **Outcome:** used.
- **Verdict:** good.
- **Evidence:**
  - Stages went from 7.70 / 6.24 / 45.41 to 7.28 / 5.99 / 44.16 ms.
  - Fair whole pass, FD against C++:

    | Dataset | FD | C++ |
    |---|---|---|
    | sigspatial | 7.92–8.57 ms | 9.07–9.15 ms |
    | characters | 6.78–6.87 ms | 4.93–4.96 ms |
    | geolife | 45.7–46.5 ms | 47.2 ms |

    FD is ahead on sigspatial and geolife and still behind on characters.
- **When:** 11-29T05:57–05:58.

### `piece_ball` with `ifelse` in place of `max`, and `@inbounds`
- **What:** `piece_ball` takes the larger of the two arc lengths with `ifelse(x > y, x, y)`, since arc lengths are never NaN and `max` has to follow NaN rules, which is slower. Its reads use `@inbounds`, because every caller passes a valid piece.
- **Credit:** AI. Similar to: old idea 82 (`ifelse` min/max for box scans).
- **Outcome:** used.
- **Verdict:** good.
- **Evidence:** On characters the greedy class went from 0.352 to 0.274 ms (C++ 0.152). Stages went from 6.77 / 5.85 / 42.69 to 6.85 / 5.86 / 40.09 ms: geolife's searched class fell from 42.7 to 40.1 ms.
- **When:** 11-29T06:03–06:04.

### Remove the full-box test from the search
- **What:** The ball test that settled a whole box as full (`box_full` for box trees) was removed altogether, together with `BoxSweep.r_in`. On this data it settles little that the side rules would not settle anyway, and it costs a test per box.
- **Credit:** AI.
- **Outcome:** used.
- **Verdict:** good.
- **Evidence:**
  - Box counts were unchanged (25,131 / 24,954 / 188,820). Free intervals rose slightly, from 52.6k / 45.8k / 378k to 54.0k / 47.4k / 389.7k.
  - Stages went from 6.598 / 5.767 / 40.861 to 6.372 / 5.302 / 38.572 ms.
  - Measured again after `start_dist_sq`: from 6.553 / 5.533 / 40.515 to 6.136 / 5.168 / 38.725 ms.
- **When:** 11-29T06:05–06:08.

### Distance to the start vertex before any run (`start_dist_sq`)
- **What:** When a side scan starts before any free run (where the run may begin), it computes the squared distance from the point to the first vertex up front. Later steps can then use it.
- **Credit:** AI.
- **Outcome:** used.
- **Verdict:** minor.
- **Evidence:** Free intervals fell from 52,568 / 45,835 / 378,059 to 47,557 / 38,460 / 343,177, while distances rose from 505,931 / 443,359 / 2,297,853 to 518,680 / 457,697 / 2,386,641. Time stayed within noise (6.553 / 5.533 / 40.515 ms, with the full-box test still on).
- **When:** 11-29T06:06–06:07.

### Virtual points in `line_free` (`point_dist_sq` returns NaN)
- **What:** The coordinate-based `point_dist_sq` inside `line_free` failed on curves of virtual points (VPoint): there was no `keys` method, and the test_hilbert error appeared in the gate. A fallback method returns NaN for points without coordinates, and `line_free` then computes the free interval instead.
- **Credit:** AI (found by the test suite).
- **Outcome:** used.
- **Verdict:** minor.
- **Evidence:** The gate (`tools/check`) passes with the tests included. All 120,000 sample answers match the C++.
- **When:** 11-29T05:30–05:32.

### Timing methodology: function scope, matched passes, and the HPET timer
- **What:** Several timing pitfalls were found:
  - **Global scope.** The A/B harness ran at global scope, and dynamic dispatch inflated every query. It now runs inside functions.
  - **Unequal minima.** C++ minimum of 3 passes was being compared with FD minimum of 8. Both now use the same number.
  - **Query order.** A C++ build that repeats each query back to back ("warm") showed how much query order matters.
  - **The clock.** The machine's clocksource is HPET, and one `time_ns`/`steady_clock` read costs about 1.33 µs. That distorts per-query timings, because the stage parts added up to more than the whole.

  The comparison therefore moved to whole-pass timing on both sides (`bkn_pass.cpp`, `tpass.jl`, `fair.sh`): per file, one untimed pass, then the minimum of 8 timed passes. Queries were also split into class files by the C++ test that settles them, and each class was timed by whole passes.
- **Credit:** AI.
- **Outcome:** used. It is saved as the memory "HPET timer: time whole passes".
- **Verdict:** good.
- **Evidence:**
  - Global scope against functions: 24.29 / 20.52 / 74.01 → 19.53 / 15.77 / 68.91 ms.
  - C++ minimum of 3 against minimum of 8: 15.04 / 10.96 / 54.13 vs 14.08 / 10.46 / 51.39 ms.
  - C++ pass order against warm repeats: 15.04 / 10.96 / 54.13 vs 9.14 / 7.28 / 33.66 ms.
  - One `time_ns` read: 1330.996 ns.
  - Per-query timing showed FD 15.30 / 12.66 / 59.12 vs C++ 14.08 / 10.46 / 51.39 ms. Whole passes showed FD 11.68 / 8.30 / 56.49 vs C++ 9.21 / 4.88 / 47.08 ms, so characters was much further behind than per-query timing suggested.
  - Per class on characters, whole passes, FD vs C++: free_space 7.399 vs 4.464 ms, greedy 0.462 vs 0.161, endpoints 0.048 vs 0.009.
- **When:** 11-29T04:29–04:30, 04:35, 04:52, 04:58–05:07.

### Per-box cost against BKN: instrumented C++ and a regression
- **What:** Two diagnostics compared the cost per box:
  - A counting copy of BKN's FrechetLight and geometry recorded side updates, fresh computations, scan iterations, distances and intervals.
  - A least-squares fit of per-query time against boxes and vertices (t = a + b·boxes + c·(n + m)), on 64-repetition timings of both programs.

  Together they showed that box counts match and the gap is the cost per box.
- **Credit:** AI.
- **Outcome:** used (diagnostic). It steered the work toward per-box code cost: the ball scans and `piece_ball`.
- **Verdict:** good.
- **Evidence:**
  - Characters searched class: C++ 24,361 boxes vs FD 24,210.
  - Fit: C++ 544 ns + 83.1 ns/box; FD 41 ns + 124.3 ns/box, later 129.5 ns/box.
  - BKN on characters: 25,381 side updates, 297,231 scan iterations, 682,776 distances, 41,335 intervals. FD had 14,446 runs and 125,247 scan iterations.
  - Allocation per pass was only 10.6 / 12.7 / 17.6 KB, so allocation was not the cause.
- **When:** 11-29T05:39–05:43, 05:57.

### Effect on exact distances: bisection 2.2× faster than HEAD
- **What:** The decider changes were checked on `frechet_c_compute_bisect` and the exact method, using 90 frog pairs (15 each from geolife, pigeons, athens, chicago, drifter and berlin), against a worktree of HEAD.
- **Credit:** AI.
- **Outcome:** used (verification of the wider effect the goal asked for).
- **Verdict:** good.
- **Evidence:**
  - Bisection: 89.6 → 39.9 ms in total, with 0 of 90 distances different.
  - Exact: 1249.4 → 1179.0 ms, with 0 differences.
  - The decider's answers match the C++ on all 120,000 queries of the sample.
- **When:** 11-29T05:32–05:36.

## Slice 2 (11-29 06:08 – 11:20)

Context: the active /goal (enforced by a Stop hook) is to beat the BKN C++ decider on the
sample (sigspatial, characters, geolife; 4,000 queries each) with fewer operations, using
ideas of general use. At the start of the slice FrechetDist (FD) was ahead on sigspatial
and geolife and 23% behind on characters (fair whole pass: C++ 4.95–4.99 ms, FD
6.05–6.20 ms).

### Long-segment stress test; clamp in `line_free` (`sqrt(max(r_sq - tol, 0))`)
- **What:** New stress test `stress_long.jl`: curves with a few very long segments (1e3..1e7 × r) at near-critical radii, comparing the box search and the full decision with the plain cell sweep. It found a crash: in `line_free`, `r_in = sqrt(r_sq - tol)` went negative when the segment across is very long (tol grows with its squared length). Fix: `sqrt(max(r_sq - tol, 0.0))`, so nothing is skipped when the margin exceeds r².
- **Credit:** AI (planned as "a stress test with very long segments for the new scan margins").
- **Outcome:** used. The bug was introduced earlier in this session (not in HEAD). After the fix, 68 disagreements in 12,000 tests against HEAD's 25. All of them come at r equal to the computed distance, where rounding decides; away from r = d it was 2 against HEAD's 1, the same trial (trial 876, r/d = 1.000000000001). Later runs: 84 with the split rule, 67 at the end.
- **Verdict:** good (caught a real crash before commit).
- **Evidence:** `DomainError with -21.56…` at frechet_decide_blocks.jl:569; after the fix, "tests: 12000, disagreements with the cell sweep: 68, at r != d: 2" against HEAD's "25, at r != d: 1".
- **When:** 11-29 06:32–06:33; rechecked 07:17, 07:40, 10:02, 10:33.

### Ball margins relative to the ball radius
- **What:** In `piece_skips` (frechet_decide_runs.jl), use `r_in - rad*(1+1e-9)` and `r_out + rad*(1+1e-9)` instead of `rad`, to see whether the stress-test disagreements came from the margins.
- **Credit:** AI.
- **Outcome:** tried, not used (reverted at once).
- **Verdict:** useless.
- **Evidence:** Unchanged: "disagreements with the cell sweep: 68, at r != d: 2".
- **When:** 11-29 06:33–06:34.

### Time only on a quiet machine; alternate variants
- **What:** Another session ran `julia -t 16 verify_pairs.jl` (load average up to 16). Before timing, the AI checked `/proc/loadavg` and waited in a background loop until the 1-minute load fell below 1.5 (later 1.2–1.3). It alternated the variants over several rounds (`ab.sh`, `fairq.sh`) and recorded the rule in the memory note hpet-timer-whole-pass.md. Pitfall on the way: `pgrep -f` and `pkill -f` matched their own command line.
- **Credit:** AI.
- **Outcome:** used.
- **Verdict:** good. It changed conclusions twice: an apparent regression of the exact distance was load noise, and a one-off 16% gain measured under load was not trusted.
- **Evidence:** Exact distance under load: 1452.7 ms against HEAD's 1249.4 ms (pigeons 781 → 1015). On a quiet machine, alternating: "head: total 1233.2 ms … new: total 1160.4 ms", faster on every set. Note added: timings under load are "off by 20–40%", and quiet whole-pass totals vary ±5–10%.
- **When:** 11-29 06:20–06:45, 07:14–07:32, 07:58, 08:03.

### Tree-aligned split fallback instead of plain halves (pigeons re-test)
- **What:** On the three slowest pigeons pairs of the exact distance, the AI compared three split fallbacks: plain halves (current), halves with the full-box ball test back, and splits at tree-node boundaries.
- **Credit:** AI.
- **Outcome:** tried, not used. Halves stayed; the quiet re-time showed no overall regression (pigeons 754.7 against HEAD's 781.8 ms).
- **Verdict:** unknown. Tree-aligned splits used fewer boxes on pigeons but were timed only under load.
- **Evidence:** Under load: current 488.5 ms, "full test back: 435.5 ms", "tree-aligned: 354.4 ms". Counts: halves boxes=13311, distances=280646; aligned boxes=11523, distances=265244.
- **When:** 11-29 06:20–06:31, 06:45.

### Whole-range first probe in the side scan (`step, h = length(ks)`)
- **What:** In `free_run_from`, the first probe covers the whole range instead of starting with step 1.
- **Credit:** AI.
- **Outcome:** reverted.
- **Verdict:** harmful.
- **Evidence:** characters distances 445k → 459,184. "a failed whole-range probe costs a cascade of halvings"; no faster (characters blocks 5.031 ms).
- **When:** 11-29 06:11.

### Bounds checks removed in the walk step helpers
- **What:** `@inbounds` (with "In bounds" comments) in `step_ball`, `ball_step` and `single_step` of frechet_decide_walks.jl.
- **Credit:** AI reviewer (advisor: "bounds checks in the walk filters", one of three general fixes it listed).
- **Outcome:** used.
- **Verdict:** minor.
- **Evidence:** characters greedy class 0.265 → 0.249 ms.
- **When:** 11-29 06:34–06:45.

### `@inline` on the box-search helpers that pass large tuples
- **What:** Mark `one_exit`, `known_run` and `side_exit` `@inline`, then `side_exits`, `box_entry` and `split_exits!`. Inlining `free_run_from`, `write_run!` and `line_free` was worse and reverted. `single_step` and `ball_step` were also inlined (mixed timing).
- **Credit:** AI reviewer (the advisor's first item: less copying of the large tuples the box recursion passes).
- **Outcome:** used (snapshots bit-identical).
- **Verdict:** good.
- **Evidence:** characters blocks 4.99 → 4.83 ms, sigspatial 6.87 → 6.35 ms (first three). With `side_exits` and `box_entry`, characters 4.83 → 4.43 ms. The other three: 4.55–4.64 (worse). `split_exits!`: 4.34–4.43 (kept). Fair pass after: sigspatial 6.29–6.43 (was 6.9–7.1), characters 5.47–5.69 (was 6.05–6.20), geolife 36.8–36.9 ms (was 41.1–42.0). Profile samples down 23%.
- **When:** 11-29 06:45–06:49.

### Shorter vertex range for the line across a box (`line_across`)
- **What:** `line_across` tests the segment across the box against vertices `(first(js)+1):last(js)` instead of `…:(last(js)+1)`, one vertex fewer. The profile had shown `line_free` with the largest self time (about 43 ns per call over 13.7k calls).
- **Credit:** AI.
- **Outcome:** used.
- **Verdict:** minor (fewer operations, a few percent of time).
- **Evidence:** characters boxes 24,954 → 24,140, free intervals 39,805 → 35,225, distances 434,771. Sigspatial boxes 23,369, free intervals 40,421; geolife boxes 176,192, free intervals 315,189. Fair pass: sigspatial 6.07–6.21, characters 5.42–5.54 (C++ 4.86–4.91), geolife 35.2–36.2 ms.
- **When:** 11-29 06:49–06:51.

### No dimension check for curves of one static point type (`decide_curves_match`)
- **What:** A method `decide_curves_match(::DecideCurve{C}, ::DecideCurve{C}) = true` for static-point curves, so cheap decisions never load `A.lo` and `B.lo`.
- **Credit:** AI.
- **Outcome:** tried twice, not used (removed both times).
- **Verdict:** useless.
- **Evidence:** Greedy class 0.205–0.206 ms against 0.211–0.267 ms before (noise). Endpoint path: "copied 20.4 / shared 16.6 / raw 8.1 ns/query" against 21.1 / 18.8 / 10.7 before, within noise.
- **When:** 11-29 06:48–06:49, 07:36.

### `--check-bounds=no` as a diagnostic
- **What:** Run the class timings and the walk micro-benchmark with bounds checks off, to see whether bounds checks explain the gap to C++.
- **Credit:** AI.
- **Outcome:** used as a diagnostic: bounds checks are not the gap.
- **Verdict:** minor.
- **Evidence:** free_space class 4.674 → 4.669 ms, greedy 0.204 → 0.194 ms. Walk benchmark: ours 179–185 ns/query either way.
- **When:** 11-29 06:54, 07:46.

### Split at the start of the unreachable run
- **What:** After a run/entry exit, return the split hint `(k0, 0)` at the run start instead of `NO_SPLIT`.
- **Credit:** AI.
- **Outcome:** reverted.
- **Verdict:** harmful.
- **Evidence:** characters boxes 25,892 against 24,140; free_space class 5.320 ms (against about 4.66).
- **When:** 11-29 06:55.

### Tighter piece balls (other centres)
- **What:** Three variants of `piece_ball`:
  - "two-middle": also try the neighbour of the middle vertex and keep the smaller radius;
  - "arc-median": binary search for the vertex at half the arc length;
  - a branch-free two-candidate version.
- **Credit:** AI. Motivated by tracing where our greedy walk and BKN's diverge.
- **Outcome:** reverted.
- **Verdict:** useless (fewer operations, slower). The first two-middle version, with the lower middle, also had a bug: "disagreements: 67" in the random check.
- **Evidence:** Two-middle (fixed): characters distances 423k and boxes 23,957, but class total 6.43–6.55 against 5.30 ms. Arc-median: distances 423k → 406k (geolife 2.18M → 2.13M), but greedy 0.62 against 0.25 ms and total 8.5–8.7 ms. Branch-free: about 15% slower (5.99 against 5.30–5.33). "piece_ball runs about once per distance."
- **When:** 11-29 06:58–07:01.

### Range fills in `write_run!` / `first_edges!`
- **What:** Write box sides with `fill!` over three ranges instead of a three-way branch per cell. Also `fill_edges!`, a loop with one `checkbounds` and `@simd`, in `first_edges!`.
- **Credit:** AI.
- **Outcome:** reverted.
- **Verdict:** useless.
- **Evidence:** free_space class 4.705 against 4.66–4.68 ms. `fill_edges!`: blocks 4.367 → 4.281 ms in one run, not kept. Micro-benchmark: 320,146 cells written per pass, branchy 0.43 against fill 0.36 ns/cell, negligible.
- **When:** 11-29 07:01–07:08; 10:28.

### Known-free skip in `piece_skips`
- **What:** After a free vertex inside a run, skip by a known-free bound (`inside && 0.0 <= h <= lim`, `after_skip`).
- **Credit:** AI.
- **Outcome:** reverted.
- **Verdict:** useless.
- **Evidence:** Distances −1–2% on all three sets (characters 429,724). Alternating timing: 4.692 / 4.854 (base) against 4.761 / 5.056 ms (kf): within noise, if anything slower.
- **When:** 11-29 07:06–07:07.

### Query-by-query comparison with C++
- **What:** Find where characters loses, not just by how much:
  - fit per-query time to boxes (`fit.rb`);
  - bin queries by our box count (`cmp.rb`);
  - list the queries with the largest gap;
  - trace both sides' boxes on one such query (a C++ build printing boxes, `bkn_trace/one`, and a `TRACE` flag on ours).
  - Also: C++ filters timed alone on the search class.
- **Credit:** AI.
- **Outcome:** used. It found that C++ settles some queries in 3–5 boxes where we use 57–67, because our cut leaves one half needing two exit sides. That led to the one-side split rule.
- **Verdict:** good.
- **Evidence:** Fit: "C++ … 578 ns + 83.5 ns/box", "FD … 207 ns + 93.1 ns/box", totals 2.43 against 2.93 ms. Bins: FD worse on 11–60-box queries (+0.128 and +0.436 ms). Worst query: 904.txt / 1381.txt, C++ 863 ns with 3 boxes against FD 6291 ns with 57 boxes. C++ filters only: 0.62 ms for the 795 search queries; FD filters 0.637 ms.
- **When:** 11-29 06:10–06:11, 07:02–07:09, 07:36–07:37.

### Split hint below the blocked vertex (`below_split`)
- **What:** When the line across a box is blocked at vertex jj, split below jj's row, so the lower part's segment across is free.
- **Credit:** AI.
- **Outcome:** reverted.
- **Verdict:** harmful.
- **Evidence:** characters free_space class 5.351 ms; geolife boxes 177k → 277,260, distances 4.76M.
- **When:** 11-29 07:04–07:05.

### Split-hint ablation (line and run hints)
- **What:** Variants of the split choice in `split_exits!`:
  - always cut the longer side when both hints exist;
  - no hints (pure halving);
  - line hints only;
  - run hints only.
- **Credit:** AI.
- **Outcome:** tried, not used. The hints pay overall.
- **Verdict:** useless as a change, but it showed the hints should stay.
- **Evidence:** Longer side always: characters 24,948 boxes, sigspatial 23,695, geolife 193,506; free_space class 5.669 ms. No hints: characters 20,928, sigspatial 26,735. Line hints only: characters 25,938, sigspatial 27,561, geolife 292,868. Run hints only: characters 23,416, sigspatial 23,439, geolife 176,274.
- **When:** 11-29 07:10–07:11.

### One-side split rule (`cuts_columns`, switch `:one_side_split`, `SPLIT_ONE_SIDE = 3`)
- **What:** When a box needs only the exits of one side (`need == NEED_TOP` or `NEED_RIGHT`), cut it across that side, so each half again needs one exit side. Conditions: no obstruction hint picks the cut, and the box is at most 3 times longer than wide. The rule is in `cuts_columns` in frechet_decide_blocks.jl, with the ablation switch `:one_side_split`.
- **Credit:** AI, found by tracing BKN's boxes against ours. It is not BKN's rule: BKN cuts the longer side.
- **Outcome:** used. All 120k answers match C++, snapshots 0 mismatches, `tools/check` passes.
- **Verdict:** good. The main general idea of this slice; it brought characters level with or ahead of the -O2 C++.
- **Evidence:**
  - Unconditional version: characters 96,376 boxes, geolife 1.55M (thin strips).
  - Aspect limit applied to all boxes, boxes per set (characters / sigspatial / geolife): 2:1 gives 20,718 / 21,017 / 199,240; 1:1 gives 23,734 / 23,241 / 190,340; 3:2 gives 21,810 / 22,037 / 186,536.
  - Only when no hint: 2:1 gives 20,220 / 20,607 / 171,606; 3:1 gives 18,640 / 19,365 / 168,160; 5:2 gives 19,366 / 20,077 / 167,308; 4:1 gives 17,946 / 18,083 / 175,074.
  - Chosen 3:1, before → after: characters boxes 24,140 → 18,640, free intervals 35.2k → 29.8k, distances 435k → 414k; sigspatial 23,369 → 19,365 boxes; geolife 176k → 168k boxes, distances 2.20M → 2.21M.
  - Quiet A/B, base / ratio 3 / ratio 4 (ms): sigspatial 6.13 / 5.70 / 5.53, then 6.02 / 5.59 / 6.06; characters 5.20 / 4.88 / 4.93, then 5.26 / 5.06 / 4.90; geolife 34.61 / 33.95 / 34.82, then 35.23 / 34.28 / 34.79.
  - Fair characters, five rounds: FD 4.83–5.00 against C++ (-O2) 4.86–5.03 ms.
  - Final summary: boxes fell 23% on characters, 17% on sigspatial and 5% on geolife.
- **When:** 11-29 07:11–07:42.

### Hint cuts only near the middle of a box (`mid_cut`)
- **What:** Accept an obstruction hint as the cut only if it lies within the middle 1/2 or 1/3 of the box.
- **Credit:** AI.
- **Outcome:** rejected.
- **Verdict:** harmful.
- **Evidence:** Boxes (characters / sigspatial / geolife): 1/4 margin gives 19,016 / 21,389 / 220,406; 1/3 gives 19,254 / 21,893 / 229,554. Against 18,640 / 19,365 / 168,160 without.
- **When:** 11-29 07:37.

### Leaf size `SWEEP_CELLS` 4 → 6
- **What:** Sweep boxes of up to 6 cells (was 4) cell by cell; tested 2, 4, 6 and 8, before and after the one-side split.
- **Credit:** AI. The AI's summary calls it "tuning, not part of the idea".
- **Outcome:** used in this slice. Commit 238e3b6, outside this slice, later set it back to 64 cells.
- **Verdict:** minor.
- **Evidence:**
  - Before the split rule (blocks ms, sigspatial / characters / geolife): leaf 2 gives 7.03 / 5.04 / 39.9; leaf 6 gives 6.72 / 4.94 / 37.1.
  - After it, free_space class ms over two rounds:
    | Leaf | characters | sigspatial | geolife |
    |---|---|---|---|
    | 4 | 4.42 / 4.24 | 5.01 / 4.93 | 32.80 / 32.99 |
    | 6 | 4.24 / 4.17 | 5.08 / 4.82 | 31.81 / 32.10 |
    | 8 | 4.08 / 4.23 | 5.24 / 4.95 | 31.81 / 31.96 |
  - Counts at leaf 6: characters 18,600 boxes, 32,727 free intervals, 412,989 distances; sigspatial 19,089 / 39,230 / 463,899; geolife 158,378 / 313,095 / 2.17M.
  - C++ boxes: characters 24,361, sigspatial 46,878, geolife 348,969.
  - On a high-dimensional test (PEMS, sausage tree), leaf 4 against 6 was inconclusive under load.
- **When:** 11-29 06:10; 07:33–07:38; 10:41.

### BKN's ball centre in `step_ball` (lower of the middle vertices)
- **What:** The AI traced our greedy walk against a Julia model of BKN's adaptiveGreedy on queries BKN settles but we don't, and counted iterations. `step_ball` now centres its ball on the lower of the two middle vertices of the piece, as BKN's `isFree` does (`mid = (s+e+1)/2` over s+1..e). `piece_ball` keeps the upper middle.
- **Credit:** BKN (their filter); the AI adopted it.
- **Outcome:** used.
- **Verdict:** good.
- **Evidence:**
  - Before: BKN 13,527 iterations against our 14,519, and our walk settled 771 of 795 greedy queries (24 fell through to the search). Negative class: 21% of its profile was in our search.
  - With BKN's centre, 795 of 795 are settled; negative: far_vertex=196, free_space 0.
  - Quiet A/B, whole characters pass, upper centre against BKN's centre: 4.947 / 5.053 / 5.061 / 5.093 against 4.870 / 4.961 / 4.917 / 4.874 ms; BKN's centre wins every round.
- **When:** 11-29 06:58; 07:43–07:44; 10:02–10:23.

### Walk loop in the shape of BKN's adaptiveGreedy; one `adaptive_walk` for both walks
- **What:** The walk loop was rewritten in three steps:
  - `one_curve_walk` takes the shape of BKN's adaptiveGreedy: vertex steps at step 1, growth to `cld(3*step, 2)` after a step on both curves, no growth after a step on one, halving on failure, and an `end_step` when one curve is at its end.
  - The `single` flag was first made a `Val` (no gain).
  - Finally one `adaptive_walk(step_of, …)` serves both walks: `single_step` for one, `ball_step` for the other.
- **Credit:** AI. Similar to: BKN adaptiveGreedy and adaptiveSimultaneousGreedy.
- **Outcome:** used (all checks pass). A first version looped forever on a failed vertex step (the step was reset before the failure check); fixed.
- **Verdict:** minor. The loop shape alone did not close the gap: "Still 182 ns". The gains came from BKN's centre and inlining `vertex_step`.
- **Evidence:** `Val(single)`: ours 181 ns/query against the port's 143–147, no gain. Unified against the previous version: class sums 4.823 / 4.869 against 4.804 / 4.836 ms (same). Settle counts unchanged (greedy ball_walk=795).
- **When:** 11-29 07:44–08:03; 10:28–10:33.

### `@inline vertex_step`, found by comparing with a port of BKN's greedy
- **What:** The AI benchmarked our `one_curve_walk` against a Julia port of BKN's greedy filter (`walkbench.jl`), swapping parts one at a time. It also copied our function into the script ("mn"). `code_llvm` then showed `vertex_step` was a real call, not inlined; it was marked `@inline`.
- **Credit:** AI.
- **Outcome:** used.
- **Verdict:** good.
- **Evidence:**
  - Before: ours 178–189 ns/query against the port's 142–154 on greedy.
  - Swaps (vertex step, single step, bounds checks off) did not slow the port; no allocations on either side.
  - After inlining: negative 151 → 139, sim_greedy 138 → 120, free_space 208 → 195 ns/query. Greedy is still about 30 ns behind, attributed to "compilation context" (copy in the script: 172 ns).
  - Class times: greedy 0.172–0.203, negative 0.074–0.124 ms (under rising load).
- **When:** 11-29 07:43–07:58.

### The `-O3 -march=native -fno-math-errno` C++ build as a second reference
- **What:** Rebuild BKN's whole-pass driver with `-O3 -march=native` (keeping `-fno-math-errno`), alongside the authors' `-O2` RelWithDebInfo-style build, and compare per class. BKN's own CMake build is RelWithDebInfo (`-O2`).
- **Credit:** AI (planned at 06:19 for the final comparison; also asked by "the review"). The goal's Stop hook then held the work to this faster build.
- **Outcome:** used. It changed the conclusion: against `-O2`, characters was faster in 9 of 10 rounds; against `-O3` it was 4–7% behind.
- **Verdict:** good (honest benchmarking).
- **Evidence:**
  - characters C++ `-O2` 4.89–5.13 against `-O3` 4.52–4.63 ms (about 8%).
  - FD against `-O3`: characters 4.81–4.94 against 4.55–4.74, later 4.88–5.05 against 4.68–4.81; sigspatial 5.90–6.73 against 8.87–9.42; geolife 33.9–34.4 against 44.07–44.24 ms.
  - Per class on characters, C++O3 against FD (ms): endpoints 0.0086 / 0.033, box_far 0.0034 / 0.009, greedy 0.120 / 0.173–0.208, negative 0.052 / 0.073, sim_greedy 0.181–0.189 / 0.244–0.254, free_space 4.28–4.34 / 4.66–4.69.
  - The gap is mostly in the filter-only classes and per-query overhead.
- **When:** 11-29 10:01–10:27; summary 11:11.

### Julia `-O3`
- **What:** Run Julia with `-O3`, for parity with the `-O3` C++ build.
- **Credit:** AI.
- **Outcome:** tried, not used.
- **Verdict:** useless.
- **Evidence:** characters whole pass: O2 5.435 / 4.928 / 5.186 against O3 4.959 / 5.026 / 5.077 ms ("No difference").
- **When:** 11-29 10:24.

### Operation counts against C++ summed over all files
- **What:** The C++ counter build (`cnt_pass`) reset its counters per query file, so it reported only the last file. The AI patched it (`cnt_all.cpp`) to sum over all files, and compared with FD's counters on the same 4,000 queries per dataset.
- **Credit:** AI.
- **Outcome:** used. It confirms "fewer operations" on all three sets (recorded in docs/private/paper_experiments.md).
- **Verdict:** good.
- **Evidence:** Before the fix, the C++ distances read 10,786 on sigspatial (last file only). Fixed, C++ / FD:
  | Dataset | Distances | Free intervals | Boxes |
  |---|---|---|---|
  | sigspatial | 1.24M / 0.54M | 65.6k / 40.6k | 46.9k / ~23.9k |
  | characters | 778k / 489k | 41.3k / 33.8k | 24.4k / ~21.1k |
  | geolife | 5.86M / 2.45M | 407k / 324k | 349k / ~240k |
- **When:** 11-29 09:59–10:00; 11:10–11:11.

### Regression checks outside the benchmark (bisection, exact distance, high dimension)
- **What:** Time the bisection and exact distance (`fd_bisect.jl`, `fd_exact.jl` on the frog pairs) and the high-dimensional decider (PEMS, `hd_decide.jl`, `hd_time.jl`) against a HEAD worktree, alternating, to check that the decider changes do not slow other uses.
- **Credit:** AI (advisor-backed: "the review's advice").
- **Outcome:** used.
- **Verdict:** good as a method. One high-dimension measurement was mixed, and the final summary to the user reported only the favourable one.
- **Evidence:**
  - Bisection: HEAD 89.6 → 33.6 ms at 06:20, and HEAD 89.9 → final 26.1 ms; distances identical.
  - Exact distance: 1220.4 → 1148.3 ms.
  - High dimension, full `hd_decide.jl` script: the sausage tree was slower, 0.747–0.762 against 0.805–0.810 s over three quiet rounds; the box tree was unchanged. Checks:
    - no split rule with leaf 4 gives 0.808–0.809 s;
    - the old walk gives 0.783–0.788 s;
    - so part of the slowdown is the walk change.
  - Focused 6-pair timing: sausage 0.056 → 0.048 s, LazyBoxTree 0.063 → 0.044 s.
  - Counts: boxes 83,160 → 55,057, boundary intervals 498,361 → 114,035, cells 1,385,679 → 51,755.
- **When:** 11-29 06:19–06:45; 10:33–11:10.

### Search state reused per task, no allocation per query (`SearchState`)
- **What:** Each free-space query allocated 16 bytes: the `corner = Ref(...)` that escapes into `BoxSweep`. The corner flag now lives in a mutable `SearchState` that also holds the reused edge vectors, kept per task (`search_state`).
- **Credit:** AI. Similar to: BKN reusing its vectors.
- **Outcome:** used (kept), with no measurable gain.
- **Verdict:** minor.
- **Evidence:** `alloc 16` per query → none. Whole characters pass, four rounds: before 5.040 / 4.869 / 4.737 / 4.806, after 4.775 / 4.956 / 4.734 / 4.934 ms.
- **When:** 11-29 11:17–11:19.

### `far_from` / `near_curve` rewrite
- **What:** Two changes to the far-vertex filter, which dominates the filter time on the search class:
  - the scan starts at the partner index where the walk stopped (a hint), instead of at 1;
  - the curve is walked by piece balls, with steps doubling after a skip and halving otherwise.
- **Credit:** AI. Similar to: BKN `isPointTooFarFromCurve`.
- **Outcome:** pending (the slice ends mid-experiment).
- **Verdict:** unknown.
- **Evidence:**
  - Filter parts per query: w1 203.5, ff (far_from) 494.6, w2 255.2, nc 19.2 ns/q (mean n 119.6).
  - With hints: ff 477–522 ns/q (mixed).
  - Tests per probe: 3.8 (mode 0) → 2.5 (mode 1) / 2.6 (mode 2).
  - Isolated A/B: old 298–311, new 255–269, "f1" 233–243 ns/q. A later version: old 315–316 against new 294–295. Further variants ("fb", "fc") were all about 295–310 ns/q.
- **When:** 11-29 11:13–11:16.

### Curve summary inline in `DecideCurve`
- **What:** Keep the first and last points and the bounding box of a prepared curve inline in `DecideCurve`, so the O(1) filters do not follow several heap pointers (`P.pnts`, `lo`, `hi`).
- **Credit:** AI.
- **Outcome:** pending (proposed; the slice only reads the constructors).
- **Verdict:** unknown.
- **Evidence:** An endpoint-rejected query costs FD 20–33 ns against C++'s 6 ns ("copied 21.1 / shared 19.1 / raw 10.3 ns/query"); C++O3 endpoints class 0.0086 against FD 0.033 ms.
- **When:** 11-29 06:53, 07:35, 11:11–11:13.

# Ideas in part 03 (11-29T11:20 – 11-29T17:00)

Context: goal "faster than the C++ (BKN) decider with fewer operations" on the 4,000-query
sample; the binding case was characters against the `-O3 -march=native -fno-math-errno
-flto` C++ build (before this slice: FD 4.59–5.0 ms, median 4.86). Then: BKN's own harness,
the C++ port of the decider, and the plan for a held-out test.

### Per-stage C++ timing of the BKN decider (filters vs search)
- **What:** A scratch driver `bkn_filt.cpp` times whole passes of BKN's decider on one query class split into full / filters only / search only (`FrechetLight::lessThan` without filters), to compare each stage with FD's.
- **Credit:** AI
- **Outcome:** used — the yardstick for the rest of the slice (per-class tables FD vs C++).
- **Verdict:** good
- **Evidence:** characters free_space class: full 3.97 ms, filters 0.53 ms, search 3.38 ms (795 queries); greedy class full 0.121 ms; sim_greedy 0.180 ms. FD free_space class at the time: full 4.04, filters 0.55, blocks 3.75 ms.
- **When:** 11-29T11:21, 11:42–11:43

### A Julia port of BKN's greedy walk as a yardstick for our walk
- **What:** `walkbench.jl`: BKN's adaptiveGreedy written in Julia (`bkn_greedy`, `bkn_free`) and timed against our `one_curve_walk` on the same queries; then loop iterations counted on both sides.
- **Credit:** AI. Similar to: BKN adaptiveGreedy.
- **Outcome:** used — showed the gap was code shape, not algorithm, and drove the walk rewrite.
- **Verdict:** good
- **Evidence:** port 140–148 ns/query vs ours 176–190 ns (greedy class, 795 settled by both); iterations per query identical: 17.015 (port) vs 17.015 (ours). A JIT copy of our source was just as slow (186–189 ns), so the compiled code itself was slower.
- **When:** 11-29T11:25–11:37

### BKN's vertex-step tie rules in the walk
- **What:** Variant `bkn_greedy2` of the port with our vertex-step tie rules (smallest of the three diagonal/side distances first), to test whether the tie rules explain the gap.
- **Credit:** AI
- **Outcome:** tried, not used — no effect.
- **Verdict:** useless
- **Evidence:** port 140.3/142.8 vs port2 145.9/144.4 ns/query.
- **When:** 11-29T11:36

### One-curve walk in the port's loop shape (first flat attempt)
- **What:** Rewrote `one_curve_walk` as one flat loop like the port, still calling `end_step` for the end-of-curve steps.
- **Credit:** AI
- **Outcome:** tried, not used as is — no gain; led to bisecting the remaining differences.
- **Verdict:** useless
- **Evidence:** ours 182–190 ns vs port 148 ns.
- **When:** 11-29T11:37

### Inline the end-of-curve steps of the walk (no `end_step` call)
- **What:** Bisection with variants (v1 `max` and `s > 0` as `bkn_free`; v2; v3 inline end branches; v4) found that writing the two end-of-curve branches (`i == n`, `j == m`) inline instead of calling `end_step` gives the port's speed. Merging the two branches through a shared `ok` flag lost the gain; separate branches kept it.
- **Credit:** AI
- **Outcome:** used (separate branches); the merged-flag form was reverted.
- **Verdict:** good (merged-flag form: harmful)
- **Evidence:** v1 (max vs ifelse) 181.5/183.4 ns (no change); v3 142.7/149.3, v4 150.8/148.4 vs port2 152.8–159.0. In the source: merged `ok` flag 219.4 ns (worse); separate branches 149.8–149.9 ns vs port2 152–153; free_space class walk 174–175 vs port2 184.
- **When:** 11-29T11:38

### Flat walk loops: one `adaptive_walk(Val(both))` with inlined steps
- **What:** Both walks (`one_curve_walk`, `proportional_walk`) as one loop `adaptive_walk(::Val{both})` with the end steps, the one-curve steps and the proportional step written into the loop (no step-function arguments); `proportional_step` removed. Answers checked query by query ("differing: 0").
- **Credit:** AI. Similar to: the loop shape of BKN's adaptiveGreedy / adaptiveSimultaneousGreedy.
- **Outcome:** used (commit 1fe8ace).
- **Verdict:** good
- **Evidence:** flat `one_curve_walk` 141 ns vs shared generic loop 149 ns; new vs old walks: greedy o1 176→141, o2 228→205 ns; sim_greedy o1 127→100, o2 278→249; inline proportional step: sim_greedy 247→239, free_space 227→219 ns. Per class: greedy 209→177–184 ns/query, sim_greedy 614→562–579. Whole characters pass 4.48–4.58 ms (C++ -O3 4.37–4.43). The AI's later summary: "the walk rewrite was the largest single step, about 5–7%".
- **When:** 11-29T11:38–11:42

### Settle counts as a check of a walk rewrite (step growth on single-step success)
- **What:** The flat proportional walk settled slightly fewer queries (343 vs 344, 8 vs 10, 705 vs 708); a per-query diff found the cause: in `ball_step` a successful single step also grows the step (returns true), which the flat version omitted. Fixed to `i, step = i2, cld(3 * step, 2)`.
- **Credit:** AI
- **Outcome:** used — the fix kept the walk identical to the old one.
- **Verdict:** good
- **Evidence:** before fix pflat 188–190 ns but 705 settled; after fix 708 settled at 195–197 ns (greedy), 344 at 229–241 (sim_greedy), 10 at 211 (free_space) vs prop_old 228–230 / 278 / 249.
- **When:** 11-29T11:39

### Inline the arithmetic of `ball_step_target`
- **What:** Replace the call `ball_step_target(n, m, i, j, step)` by its formula in the loop.
- **Credit:** AI
- **Outcome:** tried, not used — reverted.
- **Verdict:** useless
- **Evidence:** "No change": greedy n2 201.6–202.8 vs before 205; sim_greedy 247–256; free_space 226–234.
- **When:** 11-29T11:40

### Profile of the box search: half the time in `known_run` / `free_run_from`
- **What:** Statistical profile of `decide_free_space_blocks` on the characters free-space class, inclusive and line level.
- **Credit:** AI
- **Outcome:** used — pointed at the side scans (three-phase scans) and the box bookkeeping (edge ranges).
- **Verdict:** good
- **Evidence:** 27.6k of 51.8k samples in `known_run`, mostly `free_run_from`; on bin 4 self time spread thin (free_run_from 2237, getindex 1606, == 1457, line_free 1396 …); write_run! 1246, box_entry/first_entry ~700 each.
- **When:** 11-29T11:21, 11:43, 11:55–11:57

### Leaf size of the box search (sweep leaves 4–24 cells)
- **What:** Time the search with leaf sizes 4, 6, 9, 12, 16, 24.
- **Credit:** AI
- **Outcome:** tried, not used.
- **Verdict:** useless
- **Evidence:** characters 3.68–3.76 ms for every leaf size.
- **When:** 11-29T11:43

### Search operation counts FD vs C++ on the free-space class
- **What:** Count operations of the search alone (no filters) on both sides, on the same 795 free-space queries (C++ with counters in a separate copy `bkncnt/`).
- **Credit:** AI
- **Outcome:** used — showed FD does fewer operations but its search was slower, so the cost is overhead per operation.
- **Verdict:** good
- **Evidence:** FD: boxes 20,727, cells 2,629, free intervals 33,873, distances 339,607, free_run_from iterations 223,746. C++: distances 550,439, intervals 41,335, scan iterations 297,231. Search time FD 3.71–3.75 ms vs C++ 3.36–3.38 ms.
- **When:** 11-29T11:44–11:45

### Initial step of the side scan: whole side or half instead of 1
- **What:** In `free_run_from`, start the ball-skipping step at the whole remaining side ("whole") or half of it ("half") instead of 1.
- **Credit:** AI
- **Outcome:** rejected.
- **Verdict:** useless
- **Evidence:** characters v0 3.72–3.75, whole 3.89–3.90, half 3.84–3.86 ms; geolife v0 31.4–31.7, whole 32.4–32.6, half 32.2–32.4; sigspatial no change (5.1).
- **When:** 11-29T11:45

### Bounding-box skip test in addition to the ball test in side scans
- **What:** `box_skips`: when the ball test of a piece fails, test the piece's bounding box (all inside r_in / all beyond r_out) before splitting the step; counted by simulation only.
- **Credit:** AI
- **Outcome:** tried, not used — iterations counted, never timed or adopted in this slice.
- **Verdict:** unknown
- **Evidence:** free_run_from iterations characters 223,746→190,900; sigspatial 282,996→234,778; geolife 1,267,188→1,025,694 (same calls and answers).
- **When:** 11-29T11:46

### Yes/no split and box-count bins of the search, FD vs C++
- **What:** Split the free-space class by answer, and by number of boxes (bins [0,5), [5,10), …), timing FD and C++ search per bin and counting operations on bin 4.
- **Credit:** AI
- **Outcome:** used — located the loss in queries of 20–80 boxes, where FD did fewer operations yet ran slower.
- **Verdict:** good
- **Evidence:** yes 412: search 1.904, full 2.210 ms; no 383: 1.761 / 1.760. FD vs C++ search per bin: bin 1 0.058 vs 0.118 ms; bin 3 0.489 vs 0.518; bin 4 (359 queries, 20–40 boxes) 1.745 vs 1.432; bin 5 1.119 vs 0.9… Bin 4 counts FD boxes 10,177 + cells 1,080, intervals 15,856, distances 160,305 vs C++ boxes 10,815, intervals 18,119, distances 240,376.
- **When:** 11-29T11:47–11:49

### "iso" split: move a split that falls on a box's first column/row one further
- **What:** In `split_exits!`, when the suggested split column (row) equals the first column (row) of the box, split at the next one instead of falling back to the tree split.
- **Credit:** AI
- **Outcome:** rejected.
- **Verdict:** harmful
- **Evidence:** boxes characters 20,727→24,157, geolife 171,669→292,653 (sigspatial 27,500→23,488); time characters 3.765→4.737 ms, geolife 31.4→74.7 ms, sigspatial 5.09→4.91.
- **When:** 11-29T11:56

### Edge ranges in the box search
- **What:** `Part` carries `bot_in`/`left_in` (the ranges of entry edges that may be nonempty) instead of first-entry indices; `box_exits!`, `full_box!`/`full_side!` return the ranges of exit edges that may be nonempty; `write_run!` clears only the old slots that may be nonempty. Entry scans and clears touch only the reached parts of sides. Operation counts unchanged.
- **Credit:** AI. Similar to: BKN's reachable-interval lists ("This is what BKN's interval lists achieve").
- **Outcome:** used (commit 1fe8ace).
- **Verdict:** good
- **Evidence:** counts identical (20,727 boxes, 33,873 intervals, 339,607 distances). Search characters 3.71–3.75→3.63–3.69 ms ("~2%, less than the ~8% I estimated"); sigspatial 5.1→4.69, geolife 31.4→28.3 ms. Whole characters pass 4.41–4.43 vs C++ -O3 4.36–4.41 ("essentially tied").
- **When:** 11-29T11:57–12:02

### Three-phase side scans (`free_run_from` as scan_to_run, scan_run, scan_past_run)
- **What:** Replace the one-loop state machine of `free_run_from` by three loops (before the run, in it, after it), each with only its own tests; `open_run_at` removed. Checked by recording all bin-4 calls and replaying them on both versions, comparing results.
- **Credit:** AI
- **Outcome:** used (commit 1fe8ace); later split into inlined helpers for the complexity limit.
- **Verdict:** good
- **Evidence:** replay of 6,399 calls: 0 differ; 0.826 ms vs 0.894–0.932 ms (~10%). Search characters 3.64→3.63, sigspatial 4.69→4.66, geolife 28.3→27.0 ms; counts unchanged. Whole characters pass 4.30–4.39 vs C++ 4.36–4.54.
- **When:** 11-29T12:03–12:12

### Square-root-free margin in `line_free`
- **What:** Pass `(r_sq, bs.r)` to `line_free`/`line_across` so the margin of the segment-across test needs no square root per call.
- **Credit:** AI
- **Outcome:** used (commit 1fe8ace).
- **Verdict:** minor
- **Evidence:** search characters 3.63→3.59, sigspatial 4.66→4.47, geolife 27.0→26.95 ms; counts unchanged. Whole characters pass 4.31–4.38 (AI: "no change").
- **When:** 11-29T12:12–12:13

### Static-dimension check of prepared curves (`decide_curves_match` by type)
- **What:** For static points decide "same dimension" from the type instead of comparing `length(A.lo)`.
- **Credit:** AI
- **Outcome:** tried, not used — reverted.
- **Verdict:** useless
- **Evidence:** endpoints 19.8/21.0 vs 19.4 ns/q before; box_far 19.8/21.4 vs 18.4.
- **When:** 11-29T12:14

### A short entry function (rare cases and throws out of line)
- **What:** `frechet_c_decide_exact` on prepared curves keeps only the endpoint checks inline; validation errors and the rest go to an `@noinline` `decide_close_ends`.
- **Credit:** AI
- **Outcome:** used (commit 1fe8ace).
- **Verdict:** good
- **Evidence:** endpoints class 19.4→16.0–17.0 ns/q. Together with the next entry: whole characters pass 4.31–4.38→4.16–4.23 ms vs C++ 4.34–4.42 (~3% for the pair, per the AI's breakdown).
- **When:** 11-29T12:14–12:16

### Point-to-curve test by the two ends first (`near_curve`)
- **What:** `near_curve` checks the first and last vertex of q before scanning, because `far_from` probes vertices of p from where a walk stopped to the end of p, and many are near an end of q.
- **Credit:** AI. Similar to: BKN's isPointTooFarFromCurve.
- **Outcome:** used (commit 1fe8ace).
- **Verdict:** good
- **Evidence:** negative class 0.062/0.067→0.051/0.053 ms; sim_greedy 0.205/0.198→0.184; free_space 3.85→3.80–3.84 (same 78 far).
- **When:** 11-29T12:15

### `near_curve` without the free-interval test at the leaves
- **What:** Variant "nointerval": accept a leaf segment as near without computing its free interval.
- **Credit:** AI
- **Outcome:** rejected.
- **Verdict:** harmful
- **Evidence:** far settles on free_space 78→0; free_space 3.85→4.12–4.17 ms.
- **When:** 11-29T12:15

### Drop or simplify the upper-bound and box_far tests in `decide_close_ends`
- **What:** Variants: no upper-bound test (noub), no box_far test (nobf), a square-root-free upper-bound test (sqfree).
- **Credit:** AI
- **Outcome:** tried, not used — "No change there".
- **Verdict:** useless
- **Evidence:** by_upper_bound=0, by_box_far=441 on these classes; base 0.3843–0.3903 ms, noub 0.3779–0.3787, nobf 0.4031–0.4050, sqfree 0.3802–0.3835.
- **When:** 11-29T12:16–12:18

### Complexity-limit refactor of the flat loops, checked by A/B
- **What:** `julia-audit` rejected `free_run_from` (cc 30) and `adaptive_walk` (cc 26); split into inlined helpers (`end_step`, `both_step`, the three scan phases; curve and lengths passed as one tuple) and A/B-timed against the unsplit version.
- **Credit:** AI
- **Outcome:** used.
- **Verdict:** minor
- **Evidence:** fmt vs cc, two rounds: greedy 177/179 vs 185/174 ns, sim_greedy 515/519 vs 526/516, search characters 3.52/3.63 vs 3.55/3.65 ms — within noise.
- **When:** 11-29T12:18–12:20

### Validation battery after the speed changes (answers, snapshots, stress, other workloads)
- **What:** Gate, bit-identity snapshots vs HEAD, all 120,000 sample answers vs C++, the long-segment stress test against the cell sweep at HEAD and now (split box search / full decision), and bisection, exact distance and high dimension timed against a HEAD worktree.
- **Credit:** AI
- **Outcome:** used — accepted; the stress change was explained, not fixed.
- **Verdict:** good
- **Evidence:** snapshots 274 + 1260 entries, 0 mismatches; 120,000 answers 0 differ; stress 25→65 disagreements (box search 5→29, full decision 20→36), all but one at r exactly equal to the computed distance; the other (r = d(1+1e-12)) now answers true, which is right. Bisection 89.5→21.6 ms, exact 1232→1139 ms, high dimension (PEMS) sausage 0.055→0.047 s, box tree 0.064→0.044 s. Whole-sample ops: characters 32,600 intervals / 476,705 distances vs C++ 41,335 / 778,239.
- **When:** 11-29T12:22–12:34

### Ten alternations at load < 1 for a tight margin
- **What:** For characters vs `-O3` C++ (a few % apart), run 10 alternating rounds, each waiting for load < 1, instead of 3.
- **Credit:** AI (prompted by the Stop hook's rejection on the -O3 build)
- **Outcome:** used — recorded in memory (fair-cpp-benchmark).
- **Verdict:** good
- **Evidence:** FD won 9 of 10; median 4.244 vs 4.398 ms; the lost round (4.91 vs 4.37 ms) came as the load rose. All sets, 3 rounds: sigspatial 4.71–4.79 vs 8.10–8.36 ms, geolife 28.7–28.9 vs 42.5–43.4.
- **When:** 11-29T12:25, 12:32–12:35

### Check that the C++ was not slowed: unchanged source, flags, and BKN's own harness
- **What:** After the user asked whether the BKN code had been modified: confirm `git diff` empty in `raw/frechet`, compare build flags with their CMake (ours add `-fno-math-errno -flto`, drop `-fno-omit-frame-pointer`; `TURBO` compiles their counters out), then run their own `deciderComparisonExp` (5 runs per file, fresh curves, no warm-up, mean) on all files, split by k to stay under 10 minutes, against FD under the same protocol.
- **Credit:** user (question, "do it. Better be safe than sorry"); AI proposed the harness run.
- **Outcome:** used.
- **Verdict:** good
- **Evidence:** their harness, all files, -O3: sigspatial 689 vs FD 543 ms (21%), characters 918 vs 757 (18%), geolife 3,567 vs 2,565 (28%) — larger margins than the warm driver (42% / 3.5% / 33%). Caveats stated: load 1.1–1.8, not alternated. The user suspected cache effects ("probably memory caching issues").
- **When:** 11-29T14:04–14:44

### A C++ port of the decider, in one program with BKN's
- **What:** `examples/benchmarks/cpp_compare/fd_cpp/` (fd_decider.h/.cpp, fd_bench.cpp, build.rb): `frechet_c_decide_exact` for planar doubles ported to C++, linked with BKN's unchanged sources, same parser, queries and flags (`-O3 -march=native` or `-O2`, both with `-fno-math-errno -flto`); modes answers / pass / counts / per_query. Removes the language from the comparison. An earlier idea (#59) had rejected such a port; this time the user asked whether to build it and the AI recommended it.
- **Credit:** user (asked "should we build the C++ version…"; "do a commit and push, and then do the port")
- **Outcome:** used (uncommitted at end of slice).
- **Verdict:** good
- **Evidence:** 897,000 queries, 0 differ from BKN; BKN inside fd_bench within 1% of standalone (characters 4.463 vs 4.487 ms). Sample, 10 alternating rounds, port won 60/60: -O3 sigspatial 8.30 vs 4.38 ms (1.89), characters 4.45 vs 3.75 (1.19), geolife 44.0 vs 26.9 (1.64); -O2 1.92 / 1.24 / 1.59. Their protocol, all files, -O3: 681 vs 481 ms (1.42), 904 vs 692 (1.31), 3,579 vs 2,367 (1.51). Port 10–20% faster than Julia FD (5.3 / 4.4 / 29.6 ms).
- **When:** 11-29T15:40–16:51

### Bit-identical port: fuse exactly where compiled Julia fuses (FMA audit)
- **What:** Inspect `code_native`/LLVM of each decider function (and of every compiled specialization after a pass) for `vfmadd`; in C++ use `std::fma` where Julia fuses (e.g. `free_interval`, nearest point) and `-ffp-contract=off` elsewhere; per-query counter diffs then found that the cell sweep's `free_interval` specialization fuses differently, fixed with a template `free_interval<CELL|OWN>`. Header corrected: g++ contracts under `-std=c++11` too.
- **Credit:** AI
- **Outcome:** used.
- **Verdict:** good
- **Evidence:** before the fix geolife query 435 of file 9_-9_plus differed (1839/1652/17969 vs 1837/1651/17996 boxes/intervals/distances); after: "geolife sample: identical per query"; full check sigspatial 322,000 and characters 253,000 lines 0 differ, geolife 6 differ (next entry). FMA counts: free_interval 4, cell_exits 6, near_curve 5, width_leash_sq 1, fp_dist_sq 0.
- **When:** 11-29T15:47–16:03, 16:26

### Work counters change FMA fusion in Julia (6 of 897k queries)
- **What:** The 6 remaining geolife per-query differences were traced box by box (FD_TRACE build vs a Julia trace): the port matches the uninstrumented Julia exactly; turning on `xp_on()` changes inlining and FMA fusion, so the instrumented Julia takes another path. Rule: trace uninstrumented Julia.
- **Credit:** AI
- **Outcome:** used — recorded in memory (xp-counters-change-bits).
- **Verdict:** good
- **Evidence:** query 6_-9_plus 447: port 349 boxes, plain Julia trace 349, Julia with counters 339; 11_-8_minus 721: cpp=1371 jl=1371 jl_xp=1367; 7_-9_plus 933: cpp=1323 jl=1323 jl_xp=1359. Answers identical.
- **When:** 11-29T16:04–16:07

### Held-out test on new data with frozen code
- **What:** The user proposed downloading a new big test with the rule that neither code changes. Protocol: freeze `src/` and `fd_cpp/` (hashes), build queries as BKN did (similar pairs per k, thresholds d(1 ± 2^l) — checked against their files, max |log2 x − l| = 1.6e-13), exact distances from BKN's code, all comparisons as before, report a loss too. Datasets: Porto taxi and Mopsi (T-Drive skipped as too close to geolife). A clang build and an Intel machine were suggested as further checks.
- **Credit:** user (held-out test, frozen code; the threshold question); AI (protocol, datasets)
- **Outcome:** pending — datasets agreed at the end of the slice.
- **Verdict:** unknown
- **Evidence:** none yet in this slice.
- **When:** 11-29T16:38–17:00

## Slice 4 (11-29 17:00 – 11-30 03:09)

### Held-out test with the code frozen first (Porto taxi, Mopsi routes)
- **What:** Freeze the decider (commit 1fe8ace plus the C++ port's files; hashes recorded, binaries copied) before downloading any new data, then compare the port, Julia FrechetDist and BKN on two new datasets (16,384 Porto taxi trips sampled with a fixed seed; 6,730 Mopsi routes), with pairs made by BKN's own unchanged `create_benchmark_decider` (1,000 random π, k = 1…log n). The converter and query generator were later moved into `examples/benchmarks/cpp_compare/fd_cpp/heldout/` (`convert.rb`, `make_queries.rb`) and checked to rebuild the curves and query files byte for byte.
- **Credit:** user ("The rule is that the code should not change - this is the real test"); AI did the freeze, the data and the runs.
- **Outcome:** used. The port won every round on both sets, and all three deciders gave the right answer on every query.
- **Verdict:** good. It confirmed the speedup on data the code was never tuned on.
- **Evidence:** Porto (median 43 points, 56,000 queries): BKN 157.2 ms vs port 94.7 ms at -O3 (1.66×, 10/10 rounds), 1.62× at -O2, 1.64× in BKN's own protocol (171.4 vs 104.8 ms); Julia 107.6–109.9 ms (1.44× faster than BKN). Mopsi (median 451 points, 47,992 queries): BKN 604.6 vs port 440.2 ms at -O3 (1.37×, 10/10), 1.36× at -O2, 1.35× in their protocol (645 vs 477 ms); Julia about 480 ms (1.26×). 0 of 56,000 and 0 of 47,992 answers wrong. Summary: "The lead is smaller on long curves (Mopsi, median 451 points: 1.37) than on short ones (Porto, median 43: 1.66)."
- **When:** 11-29 17:01 (freeze) – 17:38 (Porto); 18:13 – 19:22 (Mopsi); 11-30 01:56 – 02:01 (tools moved into the repo and verified).

### Query thresholds d*(1 ± δ) with a random sign and a tiny δ, so every answer is known
- **What:** From the generator's d* (taken as (plus+minus)/2 of its l = −1 lines, which matches l = −10 within 1.1e-16 relative), each query gets the threshold d*(1+δ) or d*(1−δ) by a seeded fair coin, with δ = 2^−10, 2^−14, 2^−18 and 2^−22. The truth bits are stored (`truth.txt`), so every decider's answer can be checked, and times can be split by δ (`mix.rb`, later `make_queries.rb`). Pairs at distance 0 are dropped.
- **Credit:** user ("randomly choose the threshold to be +/- the threshold, so we dont always get the same answer", "d*(1+/- tiny delta)"); AI implemented it.
- **Outcome:** used, on the held-out sets and the Conradi et al. set.
- **Verdict:** good. Correctness became checkable on new data, and the split showed that the lead grows as δ shrinks.
- **Evidence:** about 50% yes (28,036 of 56,000 on Porto, 24,014 of 47,992 on Mopsi). Porto by δ: 1.61× at 2^−10, 1.60× at 2^−14, 1.68× at 2^−18, 1.72× at 2^−22. Mopsi: 1.36×, 1.35×, 1.37×, 1.41×. the Core Ultra machine, Porto: 1.55× up to 1.65×.
- **When:** 11-29 17:25 – 17:36; 19:22.

### BKN's `calcDistance` never ends once distances pass 2^19, so the curves were converted to kilometres
- **What:** BKN's exact distance (`FrechetLight::calcDistance`) bisects until `max - min < 1e-10`, an absolute gap. Above 2^19 = 524,288, neighbouring doubles are farther apart than that, so the loop never stops. Mopsi in metres has routes on other continents that far apart. The fix was to convert the curves to km (`to_km.rb`) and run their generator unchanged.
- **Credit:** AI.
- **Outcome:** used. Mopsi was generated in km with their unchanged generator, and the problem is noted as a possible footnote for the paper.
- **Verdict:** good. It unblocked the Mopsi test without modifying their code.
- **Evidence:** in metres, one π took more than 400 s (8 tries all hit the 400 s timeout, even on the 4,666 routes of at most 1,000 points). In km: "2–4 s per π"; the 14-way parallel generation of all 1,000 π finished within about 5 minutes (18:08–18:13). Porto was unaffected (its distances are all below 524 km).
- **When:** 11-29 17:15 – 18:13 (found at about 18:08); explained 18:54 and 19:22.

### Rank curves by an approximate distance (relative 1e-3) in BKN's generator
- **What:** A copy of `create_benchmark_decider.cpp` whose only change is `approxDistance`: the ranking bisection stops at `max - min < 1e-3·max`, while d* still comes from `calcDistance`.
- **Credit:** AI proposed it as option 2; the user chose it ("Do 2").
- **Outcome:** tried, not used. It did not fix the slowness (7 of 8 single-π runs still hit the 300 s cap), because the real cause was the infinite loop in the previous entry. The copy was left unused in the scratchpad.
- **Verdict:** useless.
- **Evidence:** "dataset pi 4: 1s … dataset_le1000 pi 1–4: 300s rc=124, dataset pi 1–3: 300s rc=124". With the km conversion it was not needed.
- **When:** 11-29 18:00 – 18:08.

### `summarize.rb` computed the allowed-disagreement window with 10^l instead of 2^l
- **What:** Besides the wrong "1 ± 10^l" text in the docs, `examples/benchmarks/cpp_compare/summarize.rb:81` computed `10.0**offset(...) <= EPS` to decide which disagreements an `eps > 0` run allows, so it allowed them in far fewer files than meant. It was recorded in the new `docs/private/bugs.md` (#1) and later changed to `2.0**offset(...)`, together with the comments, `decide.md` and the `cpp_compare` README.
- **Credit:** AI (the user asked for a bugs file and deferred the fix until after testing).
- **Outcome:** used. Fixed on 11-30 at 02:43. Published runs never passed `eps`, so no published number changed.
- **Verdict:** minor.
- **Evidence:** "l = −3 is 2^−3 = 0.125 from the distance, read as 0.001"; "Published runs never passed `eps`, so no published number was affected."
- **When:** 11-29 17:59 – 18:00 (found and filed); 11-30 02:43 (fixed).

### Cross-architecture runs: ARM laptop (WSL) and the Intel Core Ultra 7 265 machine, from one frozen bundle
- **What:** One archive (`fdarm`) holding BKN's sources, the frozen port, the curves and queries (with truth bits) and a `run.sh` with setup, check, sample, held-out, their-protocol, δ and Julia steps. Sources are hash-checked on arrival. It ran on a Snapdragon X Elite (ARM64, WSL kali, g++ 16.2, Julia linux-aarch64) and on an Intel Core Ultra 7 265 (g++ 13.3), alongside the AMD desktop.
- **Credit:** user (suggested the ARM laptop, then the Core Ultra machine); AI built the bundle and ran it.
- **Outcome:** used.
- **Verdict:** good. The result holds across CPU vendors and GCC versions.
- **Evidence:** the port won all 284 alternating pairs (100 desktop, 92 each on the laptop and the Core Ultra machine), with every answer right everywhere. Port speedup over BKN at -O3, desktop / laptop / the Core Ultra machine: sigspatial 1.89/2.06/1.78, characters 1.19/1.32/1.19, geolife 1.64/1.81/1.54, Porto 1.66/1.79/1.60, Mopsi 1.37/1.45/1.32; their protocol, Porto 1.64/1.76/1.66 and Mopsi 1.35/1.41/1.32. "ARM favours the port most." Julia was faster than BKN on every machine and set; characters was the narrowest (1%, 9%, 5%).
- **When:** 11-29 19:34 – 20:32.

### Pin timed runs to one performance core on a hybrid CPU
- **What:** On the Core Ultra machine (8 fast cores up to 5.4 GHz and 12 efficient ones at 4.6 GHz), every timed program runs under `taskset -c 2` (`PIN=2` / `RUN` in `run.sh`), so both deciders and Julia get the same fast core.
- **Credit:** AI.
- **Outcome:** used.
- **Verdict:** minor. It is methodology that keeps the comparison fair.
- **Evidence:** the Core Ultra machine ratios came out close to the desktop's (for example sigspatial 1.78 vs 1.89, Porto 1.60 vs 1.66).
- **When:** 11-29 19:43 – 19:47.

### Time under nice-19 background load instead of waiting for load < 1, checked against low-load rounds
- **What:** the Core Ultra machine's load-average gate stalled at round 3 because of the user's nice-19 jobs. The rounds were rerun without the gate, and the 3 earlier low-load rounds were kept as a reference.
- **Credit:** user ("jobs running with nice +19 on load 5 … should [not] effect testing that much"); AI added the consistency check.
- **Outcome:** used. No rerun was needed.
- **Verdict:** minor.
- **Evidence:** "the Core Ultra machine ran under your niced jobs, but its medians match its earlier low-load rounds within 2%". The load was 5.38 at the start and 7.14 at the end.
- **When:** 11-30 01:28 – 01:36.

### The benchmark of Conradi, van der Hoog and Rotenberg as decider queries
- **What:** Their 1,510 pairs over 8 sets (200 each, 110 for OV), with d* from BKN's `calcDistance` (within 1.6e-8 relative of the exact distance), turned into 6,040 decider queries d*(1 ± δ), 4 per pair. They were run on all three machines: port vs BKN at -O3 and -O2, and Julia.
- **Credit:** AI proposed it after the literature check ("a third party's benchmark, built to show BKN's strength"); the user approved it. **Similar to:** the frog paper's benchmark (arXiv 2512.07728).
- **Outcome:** used.
- **Verdict:** good. The port won every set at -O3 on all machines, but margins are small on some sets, and the test exposed the OV -O2 loss and the OV regression (see the entries below).
- **Evidence:** BKN/port at -O3, desktop / laptop / the Core Ultra machine: drifter 2.54/2.59/2.19, pigeons 1.89/1.86/1.68, chicago 1.50/1.62/1.40, unid 1.21/1.36/1.11, berlin 1.22/1.33/1.18, geolife 1.18/1.17/1.08, athens 1.11/1.22/1.05, OV 1.08 (-O2 **0.92**) / 1.39 (1.26) / 1.15 (-O2 **0.89**). 0 of 6,040 answers wrong. Julia (BKN/Julia): faster on drifter (2.0–2.4), pigeons (1.4–1.7) and chicago (1.2–1.3); about even on geolife, athens and unid (0.90–1.18); slower on OV (0.90–0.95) and berlin (0.76–0.92).
- **When:** 11-30 00:26 – 01:36.

### The OV loss at -O2 on x86-64 comes from `std::fma` becoming a libm call
- **What:** Plain -O2 on baseline x86-64 has no FMA instruction, so the port's explicit `std::fma` calls (kept so its arithmetic matches Julia's bit for bit) become library calls. OV spends most of its time in `free_interval`. The diagnostic was a build with the same sources and flags plus `-mfma`.
- **Credit:** AI.
- **Outcome:** used as an explanation. The diagnostic is saved in `results/ryzen7_5700g/diag_ov_fma.txt`. Pending: report -O3 -march=native as the main build and explain -O2, or make an -O2 port that does not force FMA.
- **Verdict:** good (diagnosis).
- **Evidence:** callgrind: `free_interval` costs "4× the instructions at -O2 that it does at -O3". OV medians: -O2 BKN 245.9 / port 269.7 ms; -O2 -mfma BKN 240.1 / port 235.8 ms; -O3 BKN 236.5 / port 217.6 ms. On ARM, where FMA is in the base instruction set, -O2 wins OV at 1.26×.
- **When:** 11-30 00:47 (callgrind); 01:29 (explained); 02:11 – 02:15 (-mfma run).

### Julia's fixed per-call frame (~30 ns) decides tiny-curve sets (berlin)
- **What:** On berlin (curves of 6–12 points), the queries were split by the test that settles them (xp counters). Julia's ball-walk queries take 63 ns while the walk alone takes 31 ns, so about 27–30 ns goes to the code around it: the entry checks, the endpoint distances, the out-of-line `decide_close_ends`, and `decide_simplified`'s preamble (`tree_pair`/`tree_lens`, 5 ns). There are no allocations and the code is type-stable, but 6–7 calls are not inlined. The C++ port does the whole decision in about the time of Julia's walk alone.
- **Credit:** AI (prompted by the user's "why are there julia overhead per call?").
- **Outcome:** pending, deprioritized. The user said "who cares. These are tiny inputs"; the fix would be to shrink the call frame, after the frozen tests.
- **Verdict:** minor.
- **Evidence:** per query, Julia / port / BKN: settled by the endpoint test (365 queries) 11 / ~3 / ~3 ns; by the ball walk (375) 63 / ~32 / ~28 ns; by the free-space search (30) 644 / ~470 / ~640 ns. 0 bytes allocated per pass.
- **When:** 11-30 01:43 – 01:48.

### Report speed differences within about 10% as "about even"
- **What:** Claims rest on clear margins (1.3× and up). Differences within about 10% are reported as "about even", not counted as wins or losses. Figures show a grey band for ±10%.
- **Credit:** user ("I dont want to make a big deal about a tiny 10% win (or loss)"); AI made it a standing rule (memory `no-small-margins.md`).
- **Outcome:** used, in the README bullet and the speedup figure.
- **Verdict:** minor. It changes how conclusions are stated, not the code.
- **Evidence:** the Julia claim became "1.2–2.3× as fast on 7 of the 13 sets and within about 10% on 4".
- **When:** 11-30 01:48 – 01:50; applied 02:53 – 02:54.

### Build the distance-benchmark C++ codes with fair flags; the "8× faster than BKN" claim fell
- **What:** The distance comparisons had built BKN's `bkn_dist` with its default flags (`-O2 -g … -fno-omit-frame-pointer`). `reproduce/setup.rb` now uses `BKN_FLAGS = -O3 -march=native -fno-math-errno …` and `FAST_FLAGS = -O3 -march=native -fno-math-errno -ffp-contract=off` for CGAL and the frog code. The distance and exact benchmarks were rerun with these builds.
- **Credit:** AI. **Similar to:** the earlier -fno-math-errno finding for the decider, now applied to the other C++ comparisons.
- **Outcome:** used. The README's "bisection 8× faster than BKN" was removed and now reads "about as fast as BKN's (faster on two sets, slower on OV)". The exact-distance claim against the frog code stands.
- **Verdict:** good. It corrected a wrong public claim.
- **Evidence:** BKN distance over 800 pairs: 9.806 s → 1.474 s (rtol 1e-14 variant: 12.757 s → 1.900 s); answers unchanged (max |old − fair| 9.2e-13 over 1,600 pairs). FrechetDist bisection: 1.85 s (rtol 1e-14: 2.23 s), with OV 1.70 vs BKN's 1.28 s. CGAL with fair flags: 34.2 s. Exact distance: still 11.9× faster than the frog sweep and 10.6× faster than frog Dijkstra. The reproduce decider table with fair BKN reads C++ 0.045 / 0.064 / 0.289 s against FrechetDist 0.045 / 0.053 / 0.215 s (sigspatial / characters / geolife), replacing the old "0.3 to 0.55 times".
- **When:** 11-30 02:06 (checked); 02:15 – 02:19 (BKN fair vs old); 02:23 (CGAL); 02:30 – 02:43 (setup.rb changed, reruns).

### Regression found: 1fe8ace made OV 2.5× slower (the box search splits far more)
- **What:** While rerunning the bisection, the OV pairs took about 65 ms each instead of about 22 ms. Bisecting the commits blamed 1fe8ace (the decider speedup that was frozen for the tests). The xp counters show the box recursion as the cost: about 15× more box splits and fewer cells swept. Splits went from about 4 children to 2 (binary halving), with smaller leaves. Ablation switches (one_side_split, boundary_rule, skip_unentered, arc_skip) did not restore it.
- **Credit:** AI.
- **Outcome:** pending. Recorded as `docs/private/bugs.md` #2. The user was asked whether to publish as is or fix OV and rerun the held-out tests; at the end of the slice the user asked "what is the OV bug? Is there a fix?".
- **Verdict:** unknown. 1fe8ace is still a large net gain elsewhere.
- **Evidence:** OV decider queries (Julia): 63da42c 104.3 ms, 1fe8ace 260.1 ms, BKN (-O3) 233 ms. 1fe8ace is faster elsewhere: Conradi geolife 36.4 → 9.2 ms, pigeons 71.7 → 14.4, athens 58.9 → 23.4, chicago 3.17 → 1.19, drifter 37.5 → 5.4, Porto 230.9 → 110.8 ms. OV bisection per pair: about 22 ms in the 11-28 results vs about 59–69 ms now for the slowest pairs; the timings of `fd_bisect.jl` on 5 OV pairs read 0.48–0.58 at 63da42c vs 1.33–1.53 at 1fe8ace. Counters: boxes 310,740 → 2,443,904, boxes_split 80,001 → 1,221,795, cells 3,614,414 → 2,895,541. With skip_unentered off, boxes rose to 6,566,482.
- **When:** 11-30 02:20 – 02:29.

### Bigger sweep leaves (`SWEEP_CELLS`) for OV
- **What:** 1fe8ace changed the leaf size of the box search from 8 cells (`DECIDE_BLOCK`) to `SWEEP_CELLS = 6`. A scratch worktree tried 6, 8, 16 and 32 on the OV and Conradi geolife decider queries.
- **Credit:** AI.
- **Outcome:** tried, not applied in this slice. It recovers only part of the regression (the old code took 104 ms); the worktree was removed.
- **Verdict:** unknown (partial recovery, with no loss on geolife).
- **Evidence:** OV: leaf 6 → 257.96 ms, 8 → 240.67, 16 → 204.38, 32 → 173.77 ms; geolife 9.13 / 9.09 / 8.97 / 8.98 ms.
- **When:** 11-30 02:28 – 02:29.

### Turn off the box split position (NOSPLIT) to test the split rule on OV
- **What:** In a scratch worktree at 1fe8ace, an environment switch forces the split positions `bt`/`br` in the box search to 0, to see whether the new split choice causes the OV blow-up.
- **Credit:** AI.
- **Outcome:** pending. It was started at the very end of the slice, with no result in it.
- **Verdict:** unknown.
- **Evidence:** none in this slice.
- **When:** 11-30 03:09.

### Native Windows ARM64 build with clang/MSVC to test compiler dependence
- **What:** Build the same frozen C++ sources natively on Windows ARM64 with LLVM clang (or MSVC) and rerun BKN against the port, to cover a non-GCC toolchain and C runtime. Julia would be excluded, since it has no Windows ARM64 build.
- **Credit:** AI (prompted by the user's "wouldn't it be better running the experiment on the windows side?").
- **Outcome:** pending, not done. It was offered as "the last cheap check, if you want it".
- **Verdict:** unknown.
- **Evidence:** none.
- **When:** 11-29 19:40; 20:32.

# Ideas in part 05 (11-30T03:09 to 11-30T09:32)

Context: this slice follows commit 1fe8ace (the decider that beat BKN on their benchmark). It covers the OV slowdown introduced by 1fe8ace and its fix (commit 238e3b6), the rerun of every benchmark on three machines, and the claims that changed as a result (held-out, "fewer operations", δ trend, tiny curves). The rest of the slice is README and docs restructuring and commits, which are skipped here.

### Sweep leaves back at 64 cells (`SWEEP_CELLS = 64`): the OV fix
- **What:** In 1fe8ace the box search of `src/frechet_decide_blocks.jl` swept a box cell by cell only when it had at most `SWEEP_CELLS = 6` cells; before, leaves were up to 8×8 = 64 cells. On OV (zig-zags between y = ±15, the two curves mirrored and nudged by 0.03) the free space breaks into many tiny pieces, the side scans keep failing, and the search splits down to 6-cell boxes, paying for scans at every level. Fix: `SWEEP_CELLS = 64` in Julia and `LEAF = 64` in the C++ port (`fd_decider.cpp`).
- **Credit:** AI (diagnosis by inspecting the OV curve files and box counts, and the one-constant fix), after the user asked "so what is the OV bug? Is there a fix?". The user first declined performance fiddling, then approved the fix once it was clear the benchmarks had to be rerun anyway. Similar to: the earlier leaf-size tuning (ideas.md #37, #76), which had settled on 8×8 leaves.
- **Outcome:** used. Committed in 238e3b6, with only the constant, comments and docstrings changed in `src/`.
- **Verdict:** good
- **Evidence:** OV visited 2.4 M (2.44 M) boxes with 6-cell leaves against 0.31 M before. Julia on the desktop, 10 runs: OV 260 → 145–152 ms at leaf 64 (BKN 233 ms). sigspatial 30.1 → 28.6, characters 48.7 → 50.2, geolife 193 → 186, Porto 110 → 103. Alternating A/B, 3 rounds (old/new): port OV 1.82 (217 → 119 ms), Julia OV 1.79 (260 → 145 ms); Porto 1.08/1.07, chicago 1.11/1.10, drifter/UniD/Berlin 1.04–1.07, characters 0.96, the rest 1.00–1.03. Core Ultra: OV port speedup over BKN went from 1.15 to 2.17, Julia from 0.94 to 1.70; Porto port 1.60 → 1.77. Final OV speedup over BKN (Ryzen/Snapdragon/Core Ultra): port 1.96/2.51/2.17, Julia 1.61/1.82/1.70 (was 0.90–0.94). Bisection on OV: 0.91 s against BKN's 1.27 s (1.70 s before the fix). At `-O2` the port's OV loss on x86-64 went away (1.43 and 1.51). BKN's own protocol on all 897 files: port 1.44/1.27/1.56 on sigspatial/characters/geolife (frozen: 1.42/1.31/1.51). Answers all correct; snapshots 274 + 1260 entries, 0 mismatches.
- **When:** diagnosis 11-30T03:10–03:13; applied 03:25; A/B 03:27–03:31; reruns 03:33–06:34; committed 08:53.

### Turn off the split-position hints of the box search
- **What:** As a test of whether the OV slowdown came from where 1fe8ace cuts a box (`bt`/`br` in `split_exits!`, set where a side scan found an obstruction), force the cut to be across the longer side (an `ENV["NOSPLIT"]` switch, then `bt = 0; br = 0`).
- **Credit:** AI
- **Outcome:** tried, not used. It helps OV but slows every other set, so the split hints are not the cause.
- **Verdict:** useless (harmful off OV)
- **Evidence:** No split hint: OV 260 → 188 ms, but geolife 8.95 → 12.5, pigeons 14.2 → 25.6, athens 22.8 → 24.8, drifter 5.48 → 12.95, Porto 110 → 133 ms (Conradi sets, Julia).
- **When:** 11-30T03:10

### Leaves larger than 64 cells (128, 256)
- **What:** Sweep the leaf size above 64 to see whether OV keeps improving.
- **Credit:** AI
- **Outcome:** tried, not used. OV keeps improving, but other sets lose.
- **Verdict:** useless
- **Evidence:** OV 117 ms at 128 cells and 90.6 ms at 256 (145 ms at 64). At 256: characters 52.4 ms (50.2 at 64), athens 26.2 (22.3), drifter 5.85 (5.14), Porto 113.6 (102.9). AI summary: characters and athens lose 8–15%.
- **When:** 11-30T03:11–03:13

### Split boxes in four, not two, to close the rest of the OV gap
- **What:** The older code 63da42c took 104 ms on OV, still better than leaf 64 (145 ms). The AI guessed that the rest of the gap comes from 1fe8ace cutting boxes in two instead of four.
- **Credit:** AI (hypothesis)
- **Outcome:** pending. Not tested; the user said "I dont care about fiddling with performance".
- **Verdict:** unknown
- **Evidence:** 63da42c 104 ms vs leaf-64 145–152 ms on OV (Julia, desktop).
- **When:** 11-30T03:13

### Decide on a fix with a short partial A/B on random inputs first
- **What:** Before rerunning everything, find out whether the OV fix is worth it and whether it hurts anything, using a short test on one machine only: random query files (seed 7; 12 per BKN dataset, 10 per Porto/Mopsi, all Conradi queries), 3 alternating rounds of the frozen code against the fixed code, port and Julia, about 3–4 minutes.
- **Credit:** user ("first figure out via runnign the tets whether OV fix is worth it and weather it hurt performance... partial tests only on this machine (do some random iputs limiting the test to 3-4 minuts)")
- **Outcome:** used. It settled the decision in about 3 minutes.
- **Verdict:** good
- **Evidence:** OV 1.82 (port) and 1.79 (Julia) faster; every other set between −4% (characters) and +11% (chicago). That is within the "about even" band, so nothing else got measurably worse.
- **When:** 11-30T03:24–03:31

### A full 13-set alternating A/B plus a high-dimensional check of the leaf change
- **What:** Measure leaf 6 against leaf 64 with 3 alternating rounds on all 13 sets (about 20 minutes), then check high-dimensional curves (`hd.jl`: `frechet_c_compute_bisect` on PEMS/KTH pairs), because every dimension goes through the box search.
- **Credit:** AI
- **Outcome:** rejected. The user stopped it ("stop it. I dont care."), and the short partial A/B above replaced it.
- **Verdict:** minor
- **Evidence:** It was stopped after 4 of 78 runs, so no results.
- **When:** 11-30T03:19–03:21

### Rerun every benchmark on all three machines after a code change
- **What:** After the fix, rerun the whole decider comparison (BKN sample, Porto, Mopsi, Conradi; port at -O3/-O2 and Julia; BKN's own protocol; the δ split) on the Ryzen, Snapdragon and Core Ultra, and every `reproduce.rb` stage on the desktop. The high-dimensional docs numbers also predated 1fe8ace. Then update every table, figure and claim from the new runs.
- **Credit:** user ("redo all the testing"); AI found that the high-dimensional numbers predated 1fe8ace, so a rerun was needed anyway.
- **Outcome:** used
- **Verdict:** good
- **Evidence:** Final speedups over BKN at -O3, port/Julia, Ryzen/Snapdragon/Core Ultra: sigspatial 1.96/1.71, 2.05/1.83, 1.87/1.73; characters 1.18/1.01, 1.32/1.09, 1.20/1.05; geolife 1.74/1.58, 1.88/1.73, 1.65/1.49; Porto 1.77/1.56, 1.89/1.61, 1.77/1.52; Mopsi 1.41/1.27, 1.47/1.37, 1.42/1.19; drifter 2.67/2.38, 2.61/2.50, 2.38/2.10. Port faster than BKN on all 13 sets and machines (1.1–2.7×); Julia 1.2–2.5× on 8 sets, about even on 4, slower on Berlin. Bisection 1.06 s vs BKN 1.45 s in total. Exact distance 11–12× faster than the frog code (6.06 s vs 74.28 and 65.66 s). Exact vs Fred on 16 threads 81× and 158× (was 75 and 156). Hilbert-space speedups 4.7× and 14.0× (was 3.8 and 14.4).
- **When:** 11-30T03:33–06:34

### Re-verify every answer and the port's operation counters after the fix
- **What:** Each machine first checked the fixed code's answers: the BKN sample against their decider, and all Porto, Mopsi and Conradi queries against the known answers. On the desktop the port was also run on all 897,000 BKN queries. Its per-query counters (boxes, free intervals, distances) were compared with Julia's on the 12,000 sample queries.
- **Credit:** AI
- **Outcome:** used
- **Verdict:** good
- **Evidence:** 0 of 322,000/253,000/322,000 BKN queries differ; 0 of 56,000 Porto, 0 of 47,992 Mopsi and 0 of 6,040 Conradi queries differ, on all three machines; port counters equal Julia's on all 12,000 sample queries (0 differ).
- **When:** 11-30T03:25–03:36, 06:14–06:24

### Keep the frozen 1fe8ace results as the held-out record
- **What:** Since the fix came after the Porto/Mopsi (held-out) results were seen, the plan was to keep the frozen code's results (`results/frozen_1fe8ace/`) as the held-out evidence, report the fixed code beside them, and state that the change was made after seeing the Conradi results.
- **Credit:** AI
- **Outcome:** used then reverted. The user dropped the held-out claim altogether, and the folder was moved to the untracked `archive/fd_cpp_results/1fe8ace_before_ov_fix/`. Only `bkn_inside_check.txt` was kept: BKN's code inside the combined program runs within 1% of their standalone build.
- **Verdict:** minor
- **Evidence:** Frozen held-out speedups: port Porto 1.66/1.79/1.60, Mopsi 1.37/1.45/1.32; Julia Porto 1.43/1.47/1.44, Mopsi 1.26/1.28/1.19.
- **When:** 11-30T03:13, 03:34; reverted 08:36–08:47

### Drop the held-out claim
- **What:** Results on a data set count as held out only for code frozen before that data was seen. The OV fix came after the Porto/Mopsi results were seen, so those numbers are no longer held out. Rather than keep a held-out claim for the old code only, remove the framing everywhere: Porto and Mopsi become two more sets (`heldout/` renamed `queries/`, the bench steps `porto`/`mopsi`, `HELDOUT` renamed `FD_DATA`).
- **Credit:** user ("It is not longer hold out, so we should not lie"; "I dont think the claim has any value worth keeping it for. I would just remove hold-out all together.")
- **Outcome:** used. Saved as memory `held-out-only-frozen.md`.
- **Verdict:** good
- **Evidence:** After the renames, `bench.rb answers` still gets every answer right and the query files match `queries.sha256`.
- **When:** 11-30T08:24–08:41

### Operation counts after the fix: no "fewer operations" claim
- **What:** With 64-cell leaves, the decider computes more free intervals than BKN (whole leaves are swept), but fewer other distances and fewer boxes, and it is still faster. 1fe8ace's "fewer operations" was true only for 6-cell leaves. Rule: state a claim only if it always holds, or say "almost always" if it nearly does; otherwise leave it out.
- **Credit:** AI (measured with `count_ops.rb` and the port's counters, and flagged the change); user (the rule: "if the fewer operations statement is not correct than not mentioned it. If it almost always true just say so.")
- **Outcome:** used. The claim was removed: `fd_cpp/README.md` gives only the counts, the private notes are marked superseded, and the rule was saved as memory `no-fewer-operations-claim.md`.
- **Verdict:** good
- **Evidence:** Free intervals, BKN / port: 65,551 / 117,779 (sigspatial), 41,335 / 111,905 (characters), 407,223 / 918,608 (geolife), i.e. 1.8–2.7×. With 6-cell leaves the port had 39,138 / 32,600 / 320,453. Other distances: 952,357 / 499,562 and 598,893 / 459,070 (0.5–0.8×). Boxes: 46,878 / 14,839 and 24,361 / 16,483 (port cells swept 66,292 and 66,745). 40-file sample, one round: port 1.63/1.37/1.75× and Julia 1.43/1.20/1.57× BKN.
- **When:** 11-30T06:24–06:35, 08:48–08:50

### A third Julia round on every machine (no selective reruns)
- **What:** Snapdragon showed Julia UniD at 0.51× BKN, an artifact: with two rounds (0.477 and 0.185 ms) the median is their mean. Rather than rerun only where the result looked odd, run a third Conradi Julia round on all three machines. Also corrected a status message that had called speedups "times".
- **Credit:** AI
- **Outcome:** used
- **Verdict:** good
- **Evidence:** Third round UniD on Snapdragon 0.182 ms, so the speedup went 0.51 → 0.92. Final Julia UniD 1.05/0.92/1.23 (about even) and Berlin 0.85/0.77/0.96 (slower by 4–30%, where a Julia call of about 30 ns dominates queries of tens of ns). The README heading became "except on tiny curves".
- **When:** 11-30T06:31–06:34

### Time under a niced background load, with the load recorded
- **What:** On the Core Ultra, which had other jobs at nice 19 running, add a `WAIT_IDLE=0` switch to `run.sh`/`bench.rb` to skip the idle wait. Pin to a performance core (`PIN=2`) and record `/proc/loadavg` at the start of each step in `load.txt`. Where the background load matters, back it with a low-load round.
- **Credit:** AI
- **Outcome:** used
- **Verdict:** minor
- **Evidence:** Load average 5–7 throughout. On the frozen code, three rounds at low load agreed with those under load within 2%. The third Julia round ran at low load (0.25).
- **When:** 11-30T03:35, 06:33

### `-O2` on x86-64 has no FMA: the port's fused products become library calls
- **What:** The x86-64 baseline that `-O2` targets has no FMA instruction, so the port's `std::fma` calls become library calls. This explains why the port's speedup at `-O2` is lower than at `-O3` on x86-64.
- **Credit:** AI
- **Outcome:** used, as the explanation in `decide.md`. The earlier OV loss at `-O2` (0.92/0.89; `-O2 -mfma` 236 ms vs BKN 240 ms) disappeared with the fix.
- **Verdict:** minor
- **Evidence:** After the fix, at `-O2` the port is faster on every set and machine but athens on x86-64 (0.97, 0.99), by 1.0–2.6×. OV at -O2: 1.43 and 1.51 vs 1.96 and 2.17 at -O3.
- **When:** 11-30T05:38, 06:35

### Revise the speedup-by-δ claim
- **What:** The docs said the speedup grows as the query distance gets closer to the distance. The rerun no longer supports this, so it now says the speedup changes little with δ.
- **Credit:** AI
- **Outcome:** used
- **Verdict:** minor
- **Evidence:** The speedup varies within about 7% from δ = 2^-10 to 2^-22, not monotonically.
- **When:** 11-30T06:26

### Check numbers copied by a subagent against the raw outputs
- **What:** Numbers the docs subagent took from raw CSVs rather than `tables.md` (the 16-thread totals behind the Fred ratios) were re-summed independently before use.
- **Credit:** AI
- **Outcome:** used
- **Verdict:** minor
- **Evidence:** Re-summed 0.642 s (PEMS), 0.648 s (KTH) and 0.943 s (hydraulic), matching the 81× and 158× ratios.
- **When:** 11-30T06:35

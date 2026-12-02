# The decider of FrechetDist in C++, against the C++ decider of BKN

A C++ port of `frechet_c_decide_exact` (src/frechet_decide*.jl), run against the decider
of K. Bringmann, M. Künnemann and A. Nusser (`FrechetLight::lessThanWithFilters`, their
sources in `raw/frechet`, unchanged) in **one program, on the same curves and queries,
built with the same compiler flags**. It takes the language out of the comparison of
the two algorithms.

| File | |
|---|---|
| `fd_decider.h`, `fd_decider.cpp` | the port: planar curves of doubles, the default tree (LazyBoxTree), 1-based as the Julia code |
| `fd_bench.cpp` | the driver: both deciders, their parser (`parser::readCurve`) for both |
| `build.rb` | builds `fd_bench_o3`, `fd_bench_o2` and `fd_bench_cnt` in `output/cpp_compare/fd_cpp` |
| `bench.rb` | the timed runs of `results/` (one step at a time: answers, sample, Porto and Mopsi, Conradi, BKN's protocol, by δ, Julia) |
| `pass.jl` | the same whole-pass timing for the Julia package |
| `summarize.rb`, `plot.jl` | the tables and the figures of the documentation, from `results/` |
| `queries/` | `convert.rb` (the Porto and Mopsi curves), `make_queries.rb` (the queries with known answers), `pairs/` (the pairs drawn by BKN's generator, with their distances), `queries.sha256` |
| `results/` | the raw results of three machines (`results/README.md`) |

```
ruby examples/benchmarks/cpp_compare/fd_cpp/build.rb
X=output/cpp_compare/fd_cpp; Q=raw/frechet/test_data/decider_benchmark_queries
D=raw/frechet/test_data/benchmark/characters/data/
$X/fd_bench_o3 answers $D $Q/characters_*            # the port's answers; disagreements on stderr
$X/fd_bench_o3 pass bkn $D 30 $Q/characters_query_decider_1_1_plus.txt   # or pass fd
$X/fd_bench_o3 their fd $D $Q/characters_*           # their deciderComparisonExp protocol
$X/fd_bench_cnt per_query $D $Q/characters_*         # per query: answer, boxes, free intervals, distances
```

Flags: their files `-std=c++11`, the port `-std=c++17 -ffp-contract=off`, both with
`-DNDEBUG -DNVERBOSE -fopenmp -DWITH_OPENMP -flto -fno-math-errno` and `-O3
-march=native` (`fd_bench_o3`) or `-O2` (`fd_bench_o2`; their CMake build is `-O2`).
`-fno-math-errno` matters to their code: it squares with `std::pow(x, 2)`, a libm call
without it (5× slower). Run single-threaded (`OMP_NUM_THREADS=1`).

## Same decisions as the Julia code

The port predates the work budget of the Julia box search (`SEARCH_WORK`,
`SEARCH_DEPTH` in src/frechet_decide_blocks.jl, version 3.4.0), which gives up to the plain
sweep on adversarial free space such as the zigzag of test/test_decide.jl. No query of
the benchmarks here reaches it, so the decisions and counters below are unaffected; on
such inputs the port still runs the quadratic search, with recursion n / 2 deep.

The port also predates the rounding term of the upper bound (`width_rounding` in
src/frechet_decide.jl, version 3.4.2): its bound has only the relative margin 1e-12, and
can answer yes just below the distance on curves far from the origin (coordinates about
1e4 times the distance or more). No query of the benchmarks here is that close, so the
answers below are unaffected.

The port does the same arithmetic as the compiled Julia code: where Julia's `@simd`
loops fuse a product into an FMA (`free_interval`, in the two patterns of its two call
sites, and the nearest points of the width), the port calls `std::fma`; nothing else is
fused. Checked on all 897,000 queries of the benchmark:

- answers: the same as their decider on every query
  (`results/ryzen7_5700g/answers_full_*.err`);
- per query, the boxes, free intervals and distances of the port equal the counters of
  the Julia code on all sigspatial and characters queries, and on all but 6 geolife
  queries (before the fix for OV, 1fe8ace; after it, checked again on the 12,000 queries
  of the sample: all equal). On those 6 the port follows the plain Julia code box by box
  (`-DFD_TRACE` prints the boxes); turning the Julia counters on changes which products
  LLVM fuses, and the counting build takes another path there (same answers).

## Running the comparison

The data: `ruby examples/benchmarks/reproduce.rb setup` gets BKN's code and benchmark
(`raw/frechet`) and the benchmark of Conradi, van der Hoog and Rotenberg
(`raw/frog/bench_data`). The Porto and Mopsi curves: Porto from the UCI archive (Taxi Service
Trajectory, `train.csv.zip`), Mopsi from `cs.uef.fi/mopsi/routes/dataset`
(`MopsiRoutes2014.zip`), converted by `queries/convert.rb` into
`output/cpp_compare/fd_data/{porto,mopsi}`; the queries by `queries/make_queries.rb` from
`queries/pairs/` into `output/cpp_compare/fd_data/{porto_q,mopsi_q,conradi_q}` (check
them with `sha256sum -c queries/queries.sha256` there). Then:

```
ruby examples/benchmarks/cpp_compare/fd_cpp/build.rb
B="ruby examples/benchmarks/cpp_compare/fd_cpp/bench.rb"
$B answers; $B sample 10; $B porto 10; $B mopsi 10; $B conradi 10
$B their porto; $B their mopsi; $B delta porto 3; $B delta mopsi 3
$B julia sample 3; $B julia porto 3; $B julia mopsi 3; $B julia conradi 2
ruby examples/benchmarks/cpp_compare/fd_cpp/summarize.rb output/cpp_compare/fd_cpp/csv
julia --project=examples examples/benchmarks/cpp_compare/fd_cpp/plot.jl output/cpp_compare/fd_cpp/csv docs/src/assets
```

Each step prints its lines (redirect them to the files of `results/<machine>/`); a step
takes about 10 minutes or less on the Ryzen, except `mopsi 10` (about 30). The results,
on three machines, are summarized in the manual (Deciding, and the distance by
bisection).

## Results on the Ryzen (2026-11-29)

One thread, AMD Ryzen 7 5700G, g++ 16.2, Julia 1.13.4, load below 1.5.

The 4,000-query sample (every 10th file of `../sample40.txt`), 10 rounds, medians:

| Dataset | BKN `-O3` | port `-O3` | ratio | BKN `-O2` | port `-O2` | ratio | Julia |
|---|--:|--:|--:|--:|--:|--:|--:|
| sigspatial | 8.42 ms | 4.30 ms | 1.96 | 8.97 ms | 5.04 ms | 1.78 | 4.91 ms |
| characters | 4.53 ms | 3.84 ms | 1.18 | 4.91 ms | 4.44 ms | 1.11 | 4.48 ms |
| geolife | 44.0 ms | 25.3 ms | 1.74 | 46.9 ms | 30.9 ms | 1.52 | 27.9 ms |

The port is faster in all 60 pairs (Julia: 3 rounds). On all 40 files of the sample
(one round, `results/ryzen7_5700g/sample40_once.txt`): the port is 1.63, 1.37 and 1.75 times as fast as BKN, the Julia package
1.43, 1.20 and 1.57.

Their protocol (`deciderComparisonExp` of `paper_experiments.cpp`): all files, 5 runs,
each reading the queries again and timing one pass per file, the mean per file summed
(`-O3`):

| Dataset | BKN | port | ratio |
|---|--:|--:|--:|
| sigspatial (322 files) | 685 ms | 476 ms | 1.44 |
| characters (253 files) | 912 ms | 720 ms | 1.27 |
| geolife (322 files) | 3,569 ms | 2,288 ms | 1.56 |

(geolife in four runs of the program, by k: 1–4, 5–8, 9–12, 13–14; the port is faster
in each.)

Operations on the sample (the port's counts are those of the Julia code; theirs from
their code under callgrind: free intervals in
`intersection_interval`, other distances in `dist_sqr`, not counting those inside the
free intervals, in `smallDistanceAt` or of the prefix lengths). They count every cell
they reach as a box; the port counts a swept leaf (up to 64 cells) as one box, and its
swept cells apart.

| Dataset | free intervals (BKN / port) | other distances (BKN / port) | boxes (BKN / port) | cells swept (port) |
|---|--:|--:|--:|--:|
| sigspatial | 65,551 / 117,779 | 952,357 / 499,562 | 46,878 / 14,839 | 66,292 |
| characters | 41,335 / 111,905 | 598,893 / 459,070 | 24,361 / 16,483 | 66,745 |
| geolife | 407,223 / 918,608 | 3,908,006 / 2,159,729 | 348,969 / 102,974 | 505,341 |

The port computes 0.5 to 0.8 times the other distances and visits fewer boxes, but 1.8
to 2.7 times as many free intervals: a leaf is swept cell by cell, and the leaves are
large (up to 64 cells, `LEAF`).


# FrechetDist against the C++ code of Bringmann, Künnemann and Nusser

The decider benchmark of K. Bringmann, M. Künnemann and A. Nusser, *Walking the Dog
Fast in Practice: Algorithm Engineering of the Fréchet Distance* (SoCG 2019), run on
their C++ implementation
([gitlab.mpi-klsb.mpg.de/anusser/frechet_distance](https://gitlab.mpi-klsb.mpg.de/anusser/frechet_distance),
commit `93f8d44`) and on FrechetDist, on the same curve files and the same queries.

Each query is a pair of curves and a distance `r`; the answer is whether the Fréchet
distance of the curves is below `r`. The queries come in files
`<set>_query_decider_<k>_<l>_<plus|minus>.txt` of 1000 queries each, whose distance is
the Fréchet distance of the pair times `1 + 2^l` (plus) or `1 - 2^l` (minus): the
smaller `l`, the closer the query is to the distance and the harder it is to decide. The
second curve is one of the 2^k-th to (2^(k+1) - 1)-th nearest of the first by Fréchet
distance, at random, so `k = 1` holds the hardest queries.
There are 897 files: 322 for sigspatial (20,199 curves), 253 for characters (2,858
curves) and 322 for geolife (16,966 curves).

## Results: exact decisions

One thread, AMD Ryzen 7 5700G, Julia 1.13.4, g++ 16.2 (the C++ code at `-O3 -march=native
-fno-math-errno`, see Setup). Both programs read the curves
of a query file first, with the per-curve work their deciders rely on (the C++ `Curve`
computes the bounding box and prefix lengths of a curve; FrechetDist's `DecideCurve`
checks the curve and computes its width, bounding box and prefix lengths, and a tree
of the bounding boxes of its pieces), run the queries once untimed (warm-up), and then
time the decision calls only: the minimum of three runs per query file. The query
files are a sample: 40 random files per dataset (`sample40.txt`, all `k` and `l`),
and every 4th of them for the slow decider of `run_queries_test.jl`. Every program
gives the same answer as the C++ code to every query. `ruby
examples/benchmarks/reproduce.rb decider decider_pid` reruns all of this (about 8
minutes).

| Dataset | Queries | C++ | `frechet_c_decide_exact`, trees built when read | trees built on demand | ratio to C++ |
|:--|--:|--:|--:|--:|--:|
| sigspatial | 40,000 | 0.042 s | 0.034 s | 0.041 s | 0.97 |
| characters | 40,000 | 0.060 s | 0.052 s | 0.055 s | 0.90 |
| geolife | 40,000 | 0.288 s | 0.190 s | 0.206 s | 0.71 |

Reading the curves (not timed above) takes 3.8 s, 3.1 s and 15.7 s for C++, and 5.8 s,
3.4 s and 22.9 s for FrechetDist with the trees built when the curves are read (each
query file reads its curves again).

On every 4th file of the sample (10,000 queries per dataset), the decider of
`run_queries_test.jl` takes 5.72 s, 1.82 s and 62.5 s, against 0.013 s, 0.013 s and
0.084 s for the C++ code: 427, 137 and 746 times longer.

`frechet_c_decide_exact` is the library's exact decision procedure, on prepared curves
(`FD_MODE=exact` builds the trees when the curves are read; `exact_lazy` prepares them
with the default `DecideCurve(P)`, see below, and `exact_plain` calls it on the curves
themselves); `run_queries_test.jl` is the decider `frechet_decider_PID` of
`examples/benchmarks/run_queries_test.jl` (`FD_MODE=pid`, with its simplification
hierarchies built when the curves are read).

`frechet_c_decide_exact` tries, in order: the distances between the endpoints; the
largest distance between the bounding boxes of the curves; the endpoint distance plus
the widths of the curves; a greedy monotone walk through pairs of vertices, and one by
adaptive steps over pieces of the curves that lie in balls within `r` of each other
(both prove "yes"); a vertex of one curve with no point of the other within `r`
(proves "no"); decisions on simplifications of the curves (error `w`, from `r/8`
down, while a simplification keeps at most an eighth of the vertices), which settle
the query when the simplified curves are more than `2w` from `r`; and the free space
of the curves themselves. The free space is searched by a recursive decomposition
into boxes (in two, across the longer side or where a side of the box stops being free): a box whose
two curve pieces are all within `r` of each other (or all
farther apart) is settled through its boundary, a box that nothing enters is skipped,
a box of at most 256 columns and rows whose top and right edges are each free in one
interval is often settled from its boundary alone (the pruning rules of the C++ code,
with the free intervals found by skipping along the curves by arc length), and boxes of
at most 64 cells are visited cell by cell. All the tests are exact, up
to the rounding of the free intervals.

By file, FrechetDist is faster on 9, 8 and 24 of the 40. The files it loses are mostly
those far from the distance, whose 1000 queries take about a millisecond or less for
both, so that fixed costs (a Julia call, the trees built inside the decisions) weigh
most; the largest loss is 2.3 ms against 1.5 ms (a sigspatial file with `l = -8`). This
harness times each file separately, with the trees built inside the decisions; the
comparison of `fd_cpp/` (whole passes, every query on its own copies of its curves, the
trees built untimed, and the decider also ported to C++) is the one the docs report. The
breakdown by `l` is printed by
`ruby examples/benchmarks/cpp_compare/summarize.rb` (with `OUT` the output directory
of `run.rb`).

### Trees built inside the timed decisions

The default `DecideCurve(P)` builds the tree of a curve on demand (`LazyBoxTree`): the
first read builds its top (nodes of at least 128 segments) by one scan of the curve,
and the first read of a smaller node builds its subtree, down to runs of 8 segments, by
one scan of its piece; the prefix lengths are computed when first needed. So the tree
building is part of the timed decisions (`FD_MODE=exact_lazy`: the curves are prepared
again, untimed, before each timed run), and the C++ code still computes its bounding
boxes and prefix lengths untimed. Most decisions are settled by the filters or near the
root of the trees: building the trees on demand, inside the timed decisions, costs
0.007, 0.003 and 0.016 s more than having them built when the curves are read (the
table above), while building every tree when the curves are read is part of their
reading time.

## Setup

`ruby examples/benchmarks/reproduce.rb decider` does all of this (see
`docs/src/reproduce.md`). By hand, from the root of the repository (`raw/` is not
tracked):

1. Clone the C++ code into `raw/frechet` (commit `93f8d44`, the master of their\n   GitLab at the MPI; the gitlab.com mirror lacks it) and fetch the data with their URLs
   (`test_data/benchmark/fetch_and_convert_data.sh`): the GeoLife zip, `shortest-sf.tgz`
   and `mixoutALL_shifted.mat`.
2. Convert with their scripts, unchanged: `geolife_converter.py` (in
   `Geolife Trajectories 1.3/`), the sigspatial loop of `fetch_and_convert_data.sh`, and
   `character_converter.m` (octave).
3. Build the driver with the flags of the C++ port of the decider (`fd_cpp/build.rb`),
   from `raw/frechet` (their default build, `-O2 -g` with `sqrt` setting `errno`, is
   about 5 times slower):

   ```
   g++ -O3 -march=native -fno-math-errno -DNDEBUG -std=c++11 -DNVERBOSE -fopenmp \
       -DWITH_OPENMP -flto -Isrc -o build_bench/decider_bench \
       ../../examples/benchmarks/cpp_compare/decider_bench.cpp src/frechet_light.cpp \
       src/frechet_naive.cpp src/geometry_basics.cpp src/filter.cpp \
       src/orth_range_search.cpp src/parser.cpp src/query.cpp src/times.cpp src/curve.cpp
   ```

4. `ruby examples/benchmarks/cpp_compare/run.rb 3`, then
   `ruby examples/benchmarks/cpp_compare/summarize.rb` (environment variables
   `FD_MODE`, `PROGRAMS` and `TAG`: see `run.rb`).

`decider_bench.cpp` times `FrechetLight::lessThanWithFilters` as their
`deciderComparisonExp` does (curves read first, one `FrechetLight` object for all
queries), except that each query file is run once untimed before the timed runs, and
the minimum of the runs is reported (theirs averages five runs). `fd_bench.jl` runs
`frechet_c_decide_exact` on `DecideCurve`s, or the decider of
`examples/benchmarks/run_queries_test.jl` (`frechet_decider_PID`, with the hierarchies
of its serial mode), on the same files, in the same way.
Both programs read the first two numbers of each line and drop repeated consecutive
points, so they see the same curves.

## Pitfalls

- **Geolife numbering.** The geolife queries name curves by number (`5228.txt`), and
  the numbers come from the order in which `geolife_converter.py` writes the
  trajectories near Beijing; trajectories that leave the area are dropped without a
  number. The modified converter in `examples/datasets/geolife_download/` keeps those
  trajectories under other names, so every later number refers to a different
  trajectory. Results on data converted that way are
  meaningless: use the original converter.
- **`-march=native` fuses products.** With it, g++ contracts multiplications and
  additions into FMA instructions in their code, which changes its rounding; its answers
  on all 897,000 queries of the benchmark stay the same.

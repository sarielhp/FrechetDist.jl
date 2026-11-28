# Archive of old running times

These running times were quoted in the release notes of earlier versions
(`docs/src/changelog.md`). They come from one-off measurements made at the time,
often on larger inputs. `examples/benchmarks/reproduce.rb` does not reproduce
them, so they are kept here only as a historical record, not as results. For the
current, reproducible comparisons, see the manual page "Reproducing the benchmarks"
(`docs/src/reproduce.md`) and the pages it links to.

Each entry gives the version and the change, then the original text.

## v3.3.0

- `frechet_c_compute_bisect`: "On the benchmark of Conradi, van der Hoog and
  Rotenberg (8 sets of real curves, 1510 pairs), single-threaded: 2.0 s in total at
  `atol = 1e-10` against 14.0 s for the C++ code of Bringmann, Künnemann and Nusser
  and 49.9 s for CGAL at the same precision."
- `frechet_c_compute_exact`: "On the benchmark above: 26.8 s in total,
  single-threaded, against 120 s before and at least 819 s for the exact C++ code of
  Conradi et al., faster on every pair."
- `frechet_c_decide_exact`, boundary exits: "On the decider benchmark of
  `examples/cpp_compare`: 0.30 to 0.55 times the time of their C++ decider."

## v3.2.0

- `SweepDist_lb_compute`, each segment-segment distance computed once: "1.5x faster
  at D = 50, 1.9x at D = 1000".
- `frechet_d_r_compute`, no second distance computation per cell: "1.45x faster at
  D = 1000".
- `frechet_width_approx` and the simplifiers on `Vector` points:
  "`frechet_simplify_to_cardin` 20% faster at D = 1000, with 60% less memory".

## v3.1.0

- Curves with `Vector` points: "above about D = 128 they are faster than static
  points, which take seconds to minutes to compile at D = 1000 to 6000".

## v3.0.1

- `DTW_d_compute` by dynamic programming: "66x faster on random walks at n = 2000,
  1/36 of the memory".
- `SweepDist_compute`: "1.9x faster on unrelated curves at n = 1000, a quarter of the
  allocation".
- `FEVER_compute(_range)`: "4x faster on similar curves at n = 1000 (the event
  arrays are no longer filled on every call)".

## v3.0.0

- `fp_dist_segment_segment` no longer allocates: "`SweepDist_lb_compute` 13x
  faster".

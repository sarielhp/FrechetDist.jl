# FrechetDist

[![Build Status](https://github.com/sarielhp/FrechetDist.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/sarielhp/FrechetDist.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/sarielhp/FrechetDist.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/sarielhp/FrechetDist.jl)
[![Docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://sarielhp.github.io/FrechetDist.jl/dev/)

FrechetDist is a Julia library for computing the [Fréchet
distance](https://en.wikipedia.org/wiki/Fr%C3%A9chet_distance) between polygonal
curves in Euclidean space, in low dimensions (the plane, 3D) and in high dimensions
(thousands of coordinates). Informally, the Fréchet distance is the shortest leash that
lets a person and a dog walk along the two curves from start to end, both moving only
forward.

**Performance.** Approximating the distance is very fast, and `frechet_c_compute_bisect`
gets it to any chosen precision (10⁻¹⁰ by default). The exact distance,
`frechet_c_compute_exact`, is not as fast: it takes quadratic time and memory in the number
of vertices. On high-dimensional curves it is still much faster than the alternatives
(below).

Use these two instead of the older `frechet_c_compute` (a relative tolerance, 10⁻⁵ by
default, with a matching that realizes the distance): on some inputs its performance is
catastrophically bad. On [example 35](https://sarielhp.github.io/FrechetDist.jl/gallery/35/) of the gallery, two zig-zags of 15 and
16 vertices, it takes about 16 minutes and 10 GB of memory, against under a millisecond for
`frechet_c_compute_exact`.

**Website: <https://sarielhp.github.io/FrechetDist.jl/dev/>**

**Gallery of examples: <https://sarielhp.github.io/FrechetDist.jl/gallery/>**: pairs of curves with their distances, free-space
diagrams and animated morphings.

## Features

- **Continuous Fréchet distance:** exact (no tolerance), to a chosen tolerance with
  the matching and a certified lower bound, approximate within any factor, and the exact
  decision procedure (is the distance at most r?).
- **As fast as the C++ codes or faster, except on tiny curves.** Against the C++
  decider of Bringmann, Künnemann and Nusser (BKN), the fastest published one, built
  with the same optimization flags, on 13 sets of real curves and three machines (see
  below): the decision procedure is 1.2 to 2.5 times as fast on 8 sets, about as fast
  on 4, and slower on Berlin (by 4 to 30%), whose tiny curves are decided in tens of
  nanoseconds each, where the cost of a Julia call dominates. Its port to C++ is faster
  than BKN on all 13, by 1.1 to 2.7 times. The exact distance is 11 to 12 times faster
  than the exact code of Conradi, van der Hoog and Rotenberg; the distance by bisection
  is about as fast as BKN's, faster on OV, pigeons and drifter and slower on the tiny
  curves of UniD (microseconds per pair), and significantly faster than CGAL.
- **Curves in Hilbert spaces:** the decision procedure, the bisection and the exact
  distance also take curves known only through the distances between their vertices,
  such as curves in the feature space of a kernel, with every distance computed once
  and cached.
- **High-dimensional curves, fast and exact.** On real data in ℝ^963 (freeway traffic)
  and ℝ^19200 (video), the exact distance of all pairs of each set takes 0.64 s and
  0.65 s on 16 threads: 81 and 158 times faster than
  [Fred](https://pypi.org/project/Fred-Frechet/), which also returns distances up to
  1.3% too low for 5 of the 55 pairs.
- **Any dimension:** static points for low dimensions, `Vector` points (compiled once
  for all dimensions) for high ones.
- **Variants:** the discrete Fréchet distance, retractable versions (which minimize the
  leash at every moment), the VE-Fréchet distance, dynamic time warping, and the sweep
  distance (continuous dynamic time warping).
- **Simplification:** curves with fewer vertices within a given Fréchet distance,
  palettes and hierarchies of simplifications.
- **Morphings:** the matchings that realize the distances, which can be monotonized,
  composed, sampled in time and animated.

## Against the C++ decider

![Speedup over the C++ decider of BKN, per set and machine](docs/src/assets/decider_speedup.svg)

The speedup of the decision procedure over BKN's C++ decider
(`FrechetLight::lessThanWithFilters`, both at `-O3 -march=native -fno-math-errno`), as
BKN's time over the other's; the grey band is within 10%. Two of the Conradi sets,
Berlin and UniD, whose 800 queries take under 0.2 ms in all, are too short to time this
way and are left out. Left: the decider ported to C++, line by line, and built into one
program with BKN's. Right: the Julia package. The sets: a sample of BKN's own benchmark
(4,000 queries per dataset); Porto taxi trips and Mopsi routes (56,000 and 47,992
queries), with pairs drawn by BKN's own generator and query distances d(1 ± δ) whose
answers are known; and the eight
sets of the benchmark of Conradi, van der Hoog and Rotenberg (6,040 queries). Every
answer of both codes is right. The setup, the port, the drivers, the raw results of the
three machines (AMD Ryzen 7 5700G, Qualcomm Snapdragon X Elite, Intel Core Ultra 7 265)
and the tables are in
[`examples/benchmarks/cpp_compare/fd_cpp/`](examples/benchmarks/cpp_compare/fd_cpp/);
the C++ port is not part of the package.

## Documentation

- [Installation](https://sarielhp.github.io/FrechetDist.jl/dev/installation/)
- [Quick start](https://sarielhp.github.io/FrechetDist.jl/dev/quickstart/): first
  examples, and which function to use for what
- [Implemented algorithms](https://sarielhp.github.io/FrechetDist.jl/dev/algorithms/):
  every function, grouped by problem
- [Deciding, and the distance by bisection](https://sarielhp.github.io/FrechetDist.jl/dev/decide/)
  and [The exact distance](https://sarielhp.github.io/FrechetDist.jl/dev/exact/): how they
  work, with the benchmarks
- [Curves in Hilbert spaces](https://sarielhp.github.io/FrechetDist.jl/dev/hilbert/)
- [High-dimensional curves: comparison with Fred](https://sarielhp.github.io/FrechetDist.jl/dev/high_dimensional/)
- [Examples](https://sarielhp.github.io/FrechetDist.jl/dev/examples/), and the
  [gallery of examples](https://sarielhp.github.io/FrechetDist.jl/gallery/)
- [Changelog](https://sarielhp.github.io/FrechetDist.jl/dev/changelog/)

The sources of these pages are in [`docs/src/`](docs/src/).

## Research project

This software was written as part of a research project involving Sariel Har-Peled,
Benjamin Raichel, and Eliot Robson. A paper describing the algorithms and ideas used in
this package is upcoming, and a link will be posted once it is available.

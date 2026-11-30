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

*New version (Nov 26)*: Much much faster than the previous versions.

*AI statement.* The rewrite of the old version was done by Claude (Anthropic's Claude
Opus 5.5, and Claude Sonnet 5.5 for the earlier part, in October 2026), who also
carried out the optimization and research that made this version so much faster. This
includes rewriting most of the code and the documentation (including this page).

**Fast:** on real curves, the decision procedure is as fast as the fastest C++ code
([BKN](https://gitlab.mpi-klsb.mpg.de/anusser/frechet_distance)) or faster, except on
tiny curves; the distance by bisection is about as fast as BKN's and significantly
faster than [CGAL](https://doc.cgal.org/latest/Frechet_distance/); and the exact
distance is much faster than the [frog code](https://doi.org/10.5281/zenodo.19074030)
and [Fred](https://pypi.org/project/Fred-Frechet/). See
[Performance](https://sarielhp.github.io/FrechetDist.jl/dev/performance/). Use
`frechet_c_compute_bisect` or `frechet_c_compute_exact`, not the older
`frechet_c_compute`, which can be catastrophically slow.

**Website: <https://sarielhp.github.io/FrechetDist.jl/dev/>**

**Gallery of examples: <https://sarielhp.github.io/FrechetDist.jl/gallery/>**: pairs of
curves with their distances, free-space diagrams and animated morphings.

## Features

- **[The continuous Fréchet distance](https://sarielhp.github.io/FrechetDist.jl/dev/continuous/),** computed in one of several
  ways: exactly, to a chosen precision, to a tolerance with a matching that realizes
  it, or within a given factor; or just decided (is the distance at most r?).
- **[Any dimension](https://sarielhp.github.io/FrechetDist.jl/dev/dimensions/):** planar curves, 3D, and curves with thousands
  of coordinates, exact and fast.
- **[Curves in Hilbert spaces](https://sarielhp.github.io/FrechetDist.jl/dev/hilbert/):** curves known only through the
  distances between their vertices, such as curves in the feature space of a kernel.
- **[Variants](https://sarielhp.github.io/FrechetDist.jl/dev/variants/):** the discrete, retractable and VE-Fréchet distances,
  dynamic time warping, and the sweep distance.
- **[Simplification](https://sarielhp.github.io/FrechetDist.jl/dev/simplification/):** curves with fewer vertices within a
  given Fréchet distance, palettes and hierarchies of simplifications.
- **[Morphings](https://sarielhp.github.io/FrechetDist.jl/dev/morphing/):** the matchings that realize the distances, which can
  be monotonized, composed, sampled in time and animated.

## Documentation

- [Installation](https://sarielhp.github.io/FrechetDist.jl/dev/installation/)
- [Quick start](https://sarielhp.github.io/FrechetDist.jl/dev/quickstart/): first
  examples, and which function to use for what
- [Implemented algorithms](https://sarielhp.github.io/FrechetDist.jl/dev/algorithms/):
  every function, grouped by problem
- [Performance](https://sarielhp.github.io/FrechetDist.jl/dev/performance/): against
  the other implementations, with links to them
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

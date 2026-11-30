# FrechetDist.jl

*The Fréchet distance between polygonal curves in Euclidean space, in Julia.*

**Source code: [github.com/sarielhp/FrechetDist.jl](https://github.com/sarielhp/FrechetDist.jl)**

**Gallery of examples: [sarielhp.github.io/FrechetDist.jl/gallery](https://sarielhp.github.io/FrechetDist.jl/gallery/)**: pairs of
curves with their distances, free-space diagrams and animated morphings.

*AI statement.* The rewrite of the old version was done by Claude (Anthropic's Claude
Opus 5.5, and Claude Sonnet 5.5 for the earlier part, in October 2026), who also
carried out the optimization and research that made this version so much faster. This
includes rewriting most of the code and the documentation (including this page).

FrechetDist computes the Fréchet distance between curves in low dimensions (the
plane, 3D) and in high dimensions (thousands of coordinates). Approximating the
distance is very fast, and `frechet_c_compute_bisect` gets it to any chosen precision.
The exact distance, `frechet_c_compute_exact`, takes quadratic time and memory in the
number of vertices; on high-dimensional curves it is 81 to 158 times faster than
[Fred](https://pypi.org/project/Fred-Frechet/) on all threads (see [High-dimensional curves: comparison with Fred](@ref)).

Use these two instead of the older `frechet_c_compute` (a relative tolerance, 10⁻⁵ by
default, with a matching that realizes the distance): on some inputs its performance is
catastrophically bad. On [example 35](https://sarielhp.github.io/FrechetDist.jl/gallery/35/) of the gallery, two zig-zags of 15 and
16 vertices, it takes about 16 minutes and 10 GB of memory, against under a millisecond for
`frechet_c_compute_exact`.

- [Installation](installation.md) and [Quick start](quickstart.md)
- [Implemented algorithms](algorithms.md): every function, grouped by problem
- [Performance](performance.md): against the other implementations, with links to them
- [The continuous Fréchet distance](continuous.md): the ways to compute it, and which to use
- [Curves in any dimension](dimensions.md): the point types, for low and high dimensions
- [Variants of the Fréchet distance](variants.md): discrete, retractable, VE-Fréchet, dynamic time warping, sweep
- [Deciding, and the distance by bisection](decide.md) and [The exact
  distance](exact.md): how they work, with benchmarks against the C++ codes
- [Curves in Hilbert spaces](hilbert.md): the Fréchet distance between curves known
  only through distances between their vertices, such as curves in the feature space of
  a kernel, with action recognition experiments on the KTH videos
- [Examples](examples.md), [Reproducing the benchmarks](reproduce.md) (one script that
  downloads the other programs and the data and reruns every comparison), [The
  repository](repository.md) (every file, described), and the [changelog](changelog.md)

## Function Documentation
```@docs 
frechet_c_compute
frechet_c_approx
frechet_c_decide_exact
frechet_c_compute_exact
frechet_c_compute_bisect
frechet_dist_upper_bound
FrechetDist.frechet_width_approx
```

## VE-Frechet distance and refinement

The VE-Frechet distance considers only vertex-edge events. Its retractable version is
a lower bound on the Frechet distance, and monotonizing its morphing gives an upper
bound; refining the curves along the morphing closes the gap.

```@docs
frechet_ve_r_compute
frechet_ve_r_compute_ext
frechet_ve_r_compute_range
FEVER_compute
FEVER_compute_range
frechet_mono_via_refinement
frechet_mono_via_refinement_ext!
frechet_mono_via_refinement_delta
frechet_refinement
```

# FrechetDist.jl

*The Fréchet distance between polygonal curves in Euclidean space, in Julia.*

**Source code: [github.com/sarielhp/FrechetDist.jl](https://github.com/sarielhp/FrechetDist.jl)**

**Gallery of examples: [sarielhp.github.io/FrechetDist.jl/gallery](https://sarielhp.github.io/FrechetDist.jl/gallery/)**: pairs of
curves with their distances, free-space diagrams and animated morphings.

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
- [Deciding, and the distance by bisection](decide.md) and [The exact
  distance](exact.md): how they work, with benchmarks against the C++ codes
- [Curves in Hilbert spaces](hilbert.md): the Fréchet distance between curves known
  only through distances between their vertices, such as curves in the feature space of
  a kernel, with action recognition experiments on the KTH videos
- [Examples](examples.md), [Reproducing the benchmarks](reproduce.md) (one script that
  downloads the other programs and the data and reruns every comparison), [The
  repository](repository.md) (every file, described), and the [changelog](changelog.md)

## Point types and high dimensions

Curves are `BasicCompGeometry` point sequences. Every algorithm takes either kind:

| Curve | Points | Use |
|---|---|---|
| `PntSeq{D,Float64}` | static (`Point{D,Float64}`) | low dimensions (fastest up to D = 16) |
| `GPntSeq{AnyDim,Float64,Vector{Float64}}` | `Vector{Float64}` | high dimensions (faster from D = 128; compiles once for every D) |
| `MatVecPntSeq(M)` | the columns of a matrix | converted on entry, see below |

For timings on real curves in ℝ^963, ℝ^6000 and ℝ^19200, and a comparison with Fred,
see [High-dimensional curves: comparison with Fred](@ref).

Both curves of a call must have the same dimension and coordinate type (`Float64`).
Results with `Vector` points agree with static points up to rounding, not bit for bit:
a last-bit difference can select another optimal morphing, with the same leash.

A `MatVecPntSeq` (or a static curve paired with a `Vector`-point curve) is copied once,
at the entry, into `Vector` points, since the algorithms create new points; the matrix
is never written. Morphings returned for it have `Vector` points. Results share `Vector` points with
the input curves (static points are copied by value): writing into a point,
`P[i][k] = x`, changes it in both. BasicCompGeometry's `setindex!`, `translate!` and
`scale!` replace points and are safe. The polygon hierarchy (`ph_init`) takes static
points only. A sequence with
`Vector` points must have the dimension parameter `AnyDim`:
`GPntSeq{3,Float64,Vector{Float64}}` is rejected with an `ArgumentError` that says how
to rewrap it without copying. Other point types (views, `MVector`s) are rejected too:
the algorithms create points and push them into the curves.

`Morphing{N,T}` and `EventPoint{N,T}` take the point type as a third parameter
(`Morphing{2,Float64,Point2F}`, `Morphing2F`). The two-parameter forms still dispatch,
but are no longer concrete types: a field or array declared with them is abstractly
typed.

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

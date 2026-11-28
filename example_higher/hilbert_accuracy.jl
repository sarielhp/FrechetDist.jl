#!/usr/bin/env julia
# The accuracy of virtual curves: 200 pairs of random walks in R^2, R^5, R^30 and R^200
# (5 to 60 vertices), as Vector-point curves and as the vcurves of a HilbertSpace of the
# same points. Reports the largest relative difference of frechet_c_compute_bisect at
# rtol = 1e-14 and of frechet_c_compute_exact, and how many exact distances are the same
# Float64.
#
# Usage: julia -t 1 example_higher/hilbert_accuracy.jl
using QuickEnv # local
using FrechetDist
using BasicCompGeometry: AnyDim, GPntSeq, HilbertSpace, vcurve
using Random
using Printf

walk(rng, D, n) = (cur = zeros(D); [copy(cur .+= rand(rng, D) .- 0.5) for _ in 1:n])
vector_seq(v) = GPntSeq{AnyDim,Float64,Vector{Float64}}([Vector(p) for p in v])
relerr(x, y) = abs(x - y) / y

function main(trials = 200)
    rng = MersenneTwister(1501)
    worst_bisect, worst_exact, same = 0.0, 0.0, 0
    for trial in 1:trials
        D = (2, 5, 30, 200)[mod1(trial, 4)]
        a, b = walk(rng, D, rand(rng, 5:60)), walk(rng, D, rand(rng, 5:60))
        S = HilbertSpace(vcat(a, b))
        U, V = vcurve(S, 1:length(a)), vcurve(S, length(a) .+ (1:length(b)))
        P, Q = vector_seq(a), vector_seq(b)
        x = frechet_c_compute_bisect(U, V; rtol = 1e-14)
        y = frechet_c_compute_bisect(P, Q; rtol = 1e-14)
        worst_bisect = max(worst_bisect, relerr(x, y))
        e, f = frechet_c_compute_exact(U, V), frechet_c_compute_exact(P, Q)
        worst_exact = max(worst_exact, relerr(e, f))
        same += e == f
    end
    @printf("bisect (rtol 1e-14): largest relative difference %.2g\n", worst_bisect)
    @printf(
        "exact: largest relative difference %.2g, the same value on %d of %d pairs\n",
        worst_exact,
        same,
        trials
    )
end

main()

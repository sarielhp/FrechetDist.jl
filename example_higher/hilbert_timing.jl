#!/usr/bin/env julia
# The continuous Fréchet distance between every pair of the first K curves of a prepared
# set (data/curves/SET), computed on the coordinates (Vector points) and in a Hilbert
# space of the same points (BasicCompGeometry's HilbertSpace with the Euclidean squared
# distance as its oracle, the curves its vcurves): frechet_c_compute_bisect (rtol 1e-10)
# and frechet_c_compute_exact, single-threaded. The cache of the space is emptied before
# each pair, so every squared distance a pair needs is computed (once) inside its timing.
# Reports the total times, the largest relative difference between the two, and the
# oracle calls per pair against n m (the number of vertex pairs).
#
# Usage: julia -t 1 example_higher/hilbert_timing.jl SET K [exact]
using QuickEnv # local
using FrechetDist
using BasicCompGeometry: AnyDim, GPntSeq, HilbertSpace, cache_stats, vcurve
using Printf

const CURVES = joinpath(@__DIR__, "data", "curves")
const Curve = GPntSeq{AnyDim,Float64,Vector{Float64}}

function read_set(set, k)
    rows = [
        split(l, ',') for
        l in Iterators.drop(eachline(joinpath(CURVES, set, "index.csv")), 1)
    ]
    return map(rows[1:k]) do r
        M = Matrix{Float64}(undef, parse(Int, r[3]), parse(Int, r[4]))
        read!(joinpath(CURVES, set, r[5]), M)
        [M[:, j] for j in axes(M, 2)]
    end
end

function run(set, k, exact)
    frames = read_set(set, k)
    first = cumsum(vcat(1, length.(frames)[1:(end-1)]))
    S = HilbertSpace(reduce(vcat, frames))
    coords = [Curve(f) for f in frames]
    virt = [vcurve(S, first[i] .+ (0:(length(frames[i])-1))) for i in 1:k]
    fs = Pair{String,Function}["bisect"=>(P, Q)->frechet_c_compute_bisect(P, Q)]
    exact && push!(fs, "exact" => frechet_c_compute_exact)
    for (name, f) in fs
        f(coords[1], coords[2]), f(virt[1], virt[2])  # compile
        tc = tv = worst = 0.0
        calls = cells = 0
        for i in 1:k, j in (i+1):k
            tc += @elapsed dc = f(coords[i], coords[j])
            empty!(S)
            c0 = cache_stats(S).oracle_calls
            tv += @elapsed dv = f(virt[i], virt[j])
            calls += cache_stats(S).oracle_calls - c0
            cells += length(frames[i]) * length(frames[j])
            worst = max(worst, abs(dv - dc) / dc)
        end
        @printf(
            "%s, %d curves (%d pairs), D = %d, %s: coordinates %.2f s, Hilbert space %.2f s (%.2fx); largest relative difference %.1e; oracle calls %.2f n m\n",
            set,
            k,
            k * (k - 1) ÷ 2,
            length(frames[1][1]),
            name,
            tc,
            tv,
            tc / tv,
            worst,
            calls / cells
        )
    end
end

run(ARGS[1], parse(Int, ARGS[2]), length(ARGS) >= 3 && ARGS[3] == "exact")

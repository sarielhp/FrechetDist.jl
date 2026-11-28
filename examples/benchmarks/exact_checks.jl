# Checks of frechet_c_compute_exact behind docs/src/exact.md ("Checks"):
#   1. the default method (bisection, then the search without tables) and
#      `method = :tables` give the same Float64 on random curves: small curves in 1 to 4
#      dimensions (grids with many equal distances, collinear curves that go back and
#      forth, random walks) and larger planar random walks;
#   2. the narrow listing (the critical values in a short interval, computed segment by
#      segment) equals the full listing of the tables on intervals around critical values.
# Prints the counts and the differences found; exits with status 1 if any.
#
# Usage: julia -t 1 --project=. examples/benchmarks/exact_checks.jl [small] [walks] [intervals]
# (defaults 3000 1500 3000).
using FrechetDist, BasicCompGeometry, Random
const FD = FrechetDist

seq(v) =
    FD.remove_consecutive_duplicates(PntSeq([Point{length(v[1]),Float64}(p) for p in v]))
grid(rng, D, n, k) = [Float64.(rand(rng, (-k):k, D)) for _ in 1:n]
line(rng, n) = [[Float64(rand(rng, 0:6)), 0.0] for _ in 1:n]
walk(rng, D, n) = (cur = zeros(D); [copy(cur .+= rand(rng, D) .- 0.5) for _ in 1:n])

# A small random case: kind 0 collinear (back and forth), 1 a walk in 1 dimension, 2 a
# grid in 3 dimensions (many equal distances), 3 a walk in 4.
function small_case(rng, trial)
    kind = trial % 4
    n, m = rand(rng, 2:16), rand(rng, 2:16)
    kind == 0 && return line(rng, n), line(rng, m)
    kind == 3 && return walk(rng, 4, n), walk(rng, 4, m)
    kind == 1 && return walk(rng, 1, n), walk(rng, 1, m)
    return grid(rng, 3, n, 2), grid(rng, 3, m, 2)
end

function same_methods(cases)
    differ = 0
    for (i, (a, b)) in enumerate(cases)
        P, Q = seq(a), seq(b)
        (length(P) < 2 || length(Q) < 2) && continue
        x = frechet_c_compute_exact(P, Q; rng = MersenneTwister(i))
        y = frechet_c_compute_exact(P, Q; rng = MersenneTwister(i), method = :tables)
        x === y || (differ += 1; println("  differ: case $i: $x against $y"))
    end
    return differ
end

# Intervals of relative width up to 1e-10 around critical values of random planar curves.
function listing_check(intervals)
    rng = MersenneTwister(91)
    total = nonempty = differ = 0
    while total < intervals
        kind = mod1(total ÷ 5 + 1, 4)
        n, m = rand(rng, 20:80), rand(rng, 20:80)
        w = walk(rng, 2, n)
        a, b =
            kind == 1 ? (w, walk(rng, 2, m)) :
            kind == 2 ? (grid(rng, 2, n, 3), grid(rng, 2, m, 3)) :
            kind == 3 ? (walk(rng, 1, n), walk(rng, 1, m)) :
            (w, [x .+ 1e-3 .* (rand(rng, 2) .- 0.5) for x in w])
        P, Q = seq(a), seq(b)
        t = FD.exact_tables(P.pnts, Q.pnts)
        all = FD.exact_critical_values(t, 0.0, 1e6)
        for _ in 1:5
            c = all[rand(rng, eachindex(all))]
            c > 0 || continue
            lo, hi = c * (1 - rand(rng) * 1e-10), c * (1 + rand(rng) * 1e-10)
            from = prevfloat(lo, 4 * FD.EXACT_SLACK_ULPS)
            full = filter(v -> lo < v < hi, FD.exact_critical_values(t, from, hi))
            out = FD.narrow_critical!(Float64[], P.pnts, Q.pnts, from, hi)
            FD.narrow_critical!(out, Q.pnts, P.pnts, from, hi)
            narrow = filter!(v -> lo < v < hi, unique!(sort!(out)))
            total += 1
            nonempty += !isempty(full)
            differ += full != narrow
        end
    end
    return total, nonempty, differ
end

function main(args)
    nsmall, nwalks, nint =
        (parse(Int, get(args, i, d)) for (i, d) in enumerate(("3000", "1500", "3000")))
    rng = MersenneTwister(2026)
    small = [small_case(rng, i) for i in 1:nsmall]
    d1 = same_methods(small)
    println(
        "default against method = :tables, $nsmall small cases (1 to 4 dimensions): $d1 differ",
    )
    rng = MersenneTwister(1500)
    walks = [
        (walk(rng, 2, rand(rng, 20:200)), walk(rng, 2, rand(rng, 20:200))) for _ in 1:nwalks
    ]
    d2 = same_methods(walks)
    println(
        "default against method = :tables, $nwalks planar random walks (20 to 200 vertices): $d2 differ",
    )
    total, nonempty, d3 = listing_check(nint)
    println(
        "narrow listing against the full listing: $total intervals ($nonempty nonempty), $d3 differ",
    )
    exit(d1 + d2 + d3 == 0 ? 0 : 1)
end

main(ARGS)

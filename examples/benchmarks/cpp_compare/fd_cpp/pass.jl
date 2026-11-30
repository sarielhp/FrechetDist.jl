# Whole-pass timing of frechet_c_decide_exact, the counterpart of `fd_bench pass`: per query
# file, each query with its own copies of its curves, one untimed pass, then RUNS timed
# passes (default 30); the minimum per file, summed over the files. With a truth.txt (of
# queries/make_queries.rb), the answers are checked against the known ones.
#
#   julia --project=. -t 1 examples/benchmarks/cpp_compare/fd_cpp/pass.jl \
#       <curve_dir> <truth.txt | -> <query files...>
#
# Prints "<ms> ms <queries> queries <yes> yes", then "<k> differ from truth" with a truth.txt.
using FrechetDist, BasicCompGeometry, Printf
import FrechetDist: read_file

const RUNS = parse(Int, get(ENV, "RUNS", "30"))

function pass(Q)
    s = 0
    for (A, B, r) in Q
        s += frechet_c_decide_exact(A, B, r)
    end
    return s
end

function read_truth(path)
    path == "-" && return Dict{String,String}()
    return Dict(first(split(l)) => last(split(l)) for l in eachline(path))
end

function best_time(Q)
    best = Inf
    for _ in 1:RUNS
        t0 = time_ns()
        pass(Q)
        best = min(best, (time_ns() - t0) / 1e6)
    end
    return best
end

function wrong_answers(Q, bits)
    bits === nothing && return 0
    return count(k -> frechet_c_decide_exact(Q[k]...) != (bits[k] == '1'), eachindex(Q))
end

function main(dir, truthfile, files)
    truth = read_truth(truthfile)
    cache = Dict{String,PntSeq2F}()
    curve(n) = get!(() -> read_file(joinpath(dir, n)), cache, n)
    own(n) = FrechetDist.DecideCurve(PntSeq2F(copy(curve(n).pnts)))
    total, yes, n, bad = 0.0, 0, 0, 0
    for f in files
        qs = [w for w in split.(readlines(f)) if length(w) == 3]
        Q = [(own(a), own(b), parse(Float64, r)) for (a, b, r) in qs]
        bad += wrong_answers(Q, get(truth, basename(f), nothing))
        yes += pass(Q)
        n += length(Q)
        total += best_time(Q)
    end
    @printf("%.3f ms %d queries %d yes", total, n, yes)
    truthfile == "-" || @printf(" %d differ from truth", bad)
    println()
end

main(ARGS[1], ARGS[2], ARGS[3:end])

# FrechetDist's frechet_c_compute_exact on the pairs "fileA fileB" of stdin: curves read
# first (whitespace separated "x y", repeated consecutive points dropped), one untimed
# run, then the minimum of RUNS timed runs. METHOD is the method keyword: auto (the default:
# the bisection and the search without tables) or tables (`method = :tables`).
# Prints "fileA fileB distance ms", or "fileA fileB TOOBIG" when the size check refuses.
# Usage: julia --project=. fd_exact.jl <runs> [auto|tables] < pairs
using FrechetDist, BasicCompGeometry, Printf
include(joinpath(@__DIR__, "read_curve.jl"))
runs = parse(Int, ARGS[1])
kw = length(ARGS) >= 2 && ARGS[2] == "tables" ? (; method = :tables) : (;)
for l in eachline(stdin)
    a, b = split(l)
    P, Q = read_curve(a), read_curve(b)
    d = try
        frechet_c_compute_exact(P, Q; kw...)
    catch e
        # Only the size check (check_quadratic_size) is TOOBIG; other errors stop the run.
        (e isa ArgumentError && occursin("this machine has", e.msg)) || rethrow()
        println(a, " ", b, " TOOBIG")
        continue
    end
    best = minimum(@elapsed(frechet_c_compute_exact(P, Q; kw...)) for _ in 1:runs)
    @printf("%s %s %.17g %.6f\n", a, b, d, 1000best)
    flush(stdout)
end

# FrechetDist's frechet_c_compute_bisect on the pairs "fileA fileB" of stdin, with the
# stopping rule of BKN's calcDistance (atol 1e-10, rtol 0) unless given: curves read first
# (whitespace separated "x y", repeated consecutive points dropped), one untimed run,
# then the minimum of RUNS timed runs. Prints "fileA fileB distance ms".
# Usage: julia --project=. fd_bisect.jl <runs> [atol rtol] < pairs
using FrechetDist, BasicCompGeometry, Printf
include(joinpath(@__DIR__, "read_curve.jl"))
runs = parse(Int, ARGS[1])
atol = length(ARGS) >= 2 ? parse(Float64, ARGS[2]) : 1e-10
rtol = length(ARGS) >= 3 ? parse(Float64, ARGS[3]) : 0.0
for l in eachline(stdin)
    a, b = split(l)
    P, Q = read_curve(a), read_curve(b)
    d = frechet_c_compute_bisect(P, Q; atol, rtol)
    best = minimum(@elapsed(frechet_c_compute_bisect(P, Q; atol, rtol)) for _ in 1:runs)
    @printf("%s %s %.17g %.6f\n", a, b, d, 1000best)
    flush(stdout)
end

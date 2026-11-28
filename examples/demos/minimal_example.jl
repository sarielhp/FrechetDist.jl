# julia

# The Fréchet distance of two small fixed curves, and a drawing of the optimal
# morphing (output/morphing.pdf).
#
# Usage: julia --project=examples examples/demos/minimal_example.jl

push!(LOAD_PATH, pwd()*"/src/")

# Files this script writes go to output/ at the root of the repository.
const OUTPUT = mkpath(joinpath(dirname(dirname(@__DIR__)), "output"))

using FrechetDist
using BasicCompGeometry

include("../common/graphics.jl")


function min_example()
    P = PntSeq2F()
    Q = PntSeq2F()

    push!(P, point(0.0, 1.0), point(10.0, 1.0), point(10.0, 2.0), point(20.0, 2.0))
    push!(Q, point(0.0, -1.0), point(10.0, -2.0), point(20.0, 3.0))

    return frechet_c_compute(P, Q)
end


mw = min_example()
output_morphing(mw, joinpath(OUTPUT, "morphing.pdf"));

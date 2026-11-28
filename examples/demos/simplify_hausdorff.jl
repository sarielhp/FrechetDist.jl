#! julia

# A curve and its Hausdorff simplification (hausdorff_simplify), drawn
# (output/hausdorff.pdf and hausdorff.png).
#
# Usage: julia --project=examples examples/demos/simplify_hausdorff.jl A.txt [...]

push!(LOAD_PATH, pwd()*"/src/")

# Files this script writes go to output/ at the root of the repository.
const OUTPUT = mkpath(joinpath(dirname(dirname(@__DIR__)), "output"))

using Cairo
using FrechetDist
using BasicCompGeometry
import BasicCompGeometry: translate!, bound!
import FrechetDist: read_file
using Parameters

include("../common/graphics.jl")

function plt_show(ARGS)
    num_args = length(ARGS)

    if num_args == 0
        return
    end


    list = Vector{PntSeq2F}()
    bb = BBox2F()
    for i in 1:num_args
        println("Reading: ", ARGS[i])
        poly_a = read_file(ARGS[i])
        push!(list, poly_a)
        bound!(bb, poly_a)
    end
    p = bottom_left(bb)
    for poly in list
        translate!(poly, -p)
    end

    out = Vector{PntSeq2F}()
    P = list[1]
    push!(out, P)

    r = dist(first(P), last(P)) / 30.0
    Q = hausdorff_simplify(P, r)[1]
    push!(out, Q)

    output_polygons_to_file(out, joinpath(OUTPUT, "hausdorff.pdf"), true)
    output_polygons_to_file(out, joinpath(OUTPUT, "hausdorff.png"), false)
    println("Generated hausdorff.png and hausdorff.pdf in ", OUTPUT)
end

####################################################################

num_args = length(ARGS);

if num_args == 0
    println("simplify_hausdorff [txt/plt file] ... [txt/plt file]")
    exit(-1)
end

plt_show(ARGS);

############################################################################
############################################################################
############################################################################

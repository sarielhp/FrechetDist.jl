#! /usr/bin/env julia

# Draws curve files, side by side (output/curves.pdf and curves.png).
#
# Usage: julia --project=examples examples/demos/show_polygon.jl A.txt [B.txt ...]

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

    output_polygons_to_file(list, joinpath(OUTPUT, "curves.pdf"), true)
    println("Generated ", joinpath(OUTPUT, "curves.pdf"))
    output_polygons_to_file(list, joinpath(OUTPUT, "curves.png"), false)
    println("Generated ", joinpath(OUTPUT, "curves.png"))
end

####################################################################

num_args = length(ARGS);


if num_args == 0
    println("show_polygon [txt/plt file] ... [txt/plt file]")
    exit(-1)
end

plt_show(ARGS);

############################################################################
############################################################################
############################################################################

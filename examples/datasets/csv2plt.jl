#! julia

# CSV files of points (x, y columns) to .plt curves, written to output/.
#
# Usage: julia --project=examples examples/datasets/csv2plt.jl A.csv [B.csv ...]

push!(LOAD_PATH, pwd()*"/src/")

# Files this script writes go to output/ at the root of the repository.
const OUTPUT = mkpath(joinpath(dirname(dirname(@__DIR__)), "output"))

using TimerOutputs
using Printf
using CSV, DataFrames
using FrechetDist
using BasicCompGeometry
import BasicCompGeometry: write_plt
######################################################################

function plt_convert(filename, target)
    if ! isfile(filename)
        println("Error: No file ", filename)
        exit(-1)
    end
    df=CSV.read(filename, DataFrame)

    poly = PntSeq2F()
    for i in 1:nrow(df)
        #println( typeof( df[i,1] ) );
        #println( typeof( df[i,2] ) );

        pnt = point(df[i, 1], df[i, 2])
        push!(poly, pnt)
    end
    write_plt(target, poly)
    #println( p );
    #exit( -1 );
end


function (@main)(ARGS)
    num_args = length(ARGS)

    if num_args == 0
        println("csv2plt.jl [file1] [file2] ... ")
        exit(-1)
    end

    for i in 1:num_args
        target = joinpath(OUTPUT, replace(basename(ARGS[i]), ".csv" => ".plt"))

        println("--- ", ARGS[i])
        plt_convert(ARGS[i], target)
    end

    return 0
end

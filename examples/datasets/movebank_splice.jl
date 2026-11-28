#!/usr/bin/env julia
# The curves of a Movebank CSV of GPS tracks: the pigeons of data/pigeons, from Pollonara
# et al. (2017), "Right hemisphere advantage in route fidelity in homing pigeons", and the
# white storks of data/birds, from Rotics et al. (2018), "Eastern flyway spring migration
# of adult white storks" (the web page examples). The rows of a tag
# (column tag-local-identifier) are split into curves at gaps of more than half a day,
# and curve k of tag T is written to <dir_out>/T_k.plt, one "x,y" line per row (columns
# 4 and 5: longitude, latitude).
#
# This is the splicing of the old downloader, download_data.jl (archived; in git until
# commit bda088f), as it ran at commit cc54f31 (2025), which made the pigeon curves of
# the frog benchmark and the stork curves, with one difference: the
# time column is read as strings, as CSV.jl read it then (newer CSV.jl versions parse it
# as dates, which changes nothing but breaks the parsing below).
#
# Usage: julia --project=examples examples/datasets/movebank_splice.jl <csv> <dir_out>
# (examples/benchmarks/reproduce.rb setup runs it).
using CSV, DataFrames, Dates

const COL_TIME = 3
const GAP = 24 * 3600 / 2  # seconds

time_of(df, row) = DateTime(df[row, COL_TIME], dateformat"y-m-d H:M:S.s")

function diff_in_seconds(x::DateTime, y::DateTime)::Int64
    dt_diff = Dates.CompoundPeriod(x - y)
    isempty(dt_diff.periods) && return 0
    return convert(Second, dt_diff).value
end

# The last row of the curve that starts at row `start`: the same tag, no gap above GAP.
function curve_end(df, start::Int64, col::Int64)
    rows = nrow(df)
    rows < start && return -1000
    id = df[start, col]
    pos = start
    prev = time_of(df, start)
    while pos <= rows
        df[pos, col] != id && return pos - 1
        curr = time_of(df, pos)
        diff_in_seconds(curr, prev) > GAP && return pos - 1
        prev = curr
        pos += 1
    end
    return pos - 1
end

function write_curve(filename, df, rows)
    open(filename, "w") do io
        for i in rows
            x::Float64 = df[i, 4]
            y::Float64 = df[i, 5]
            println(io, x, ',', y)
        end
    end
end

function splice(df, dir_out, id_col)
    pos = 1
    prev_name = ""
    count = 1
    while true
        fin = curve_end(df, pos, id_col)
        fin < 0 && break
        name = string(df[pos, id_col])
        count = name == prev_name ? count + 1 : 1
        write_curve(joinpath(dir_out, name * "_" * string(count) * ".plt"), df, pos:fin)
        prev_name = name
        pos = fin + 1
    end
end

function main(csv, dir_out)
    df = CSV.read(csv, DataFrame; types = Dict(COL_TIME => String))
    id_col = findfirst(==("tag-local-identifier"), names(df))
    mkpath(dir_out)
    splice(df, dir_out, id_col)
    println(length(readdir(dir_out)), " curves in ", dir_out)
end

main(ARGS[1], ARGS[2])

# The decider queries of Bringmann, Künnemann and Nusser in the sample of
# examples/benchmarks/cpp_compare (sample40.txt), read for the scripts of this directory
# (ablation.jl, per_query.jl): the curves of a dataset once, the queries by file.
import FrechetDist: read_file

const ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
const BENCH = joinpath(ROOT, "raw/frechet/test_data/benchmark")
const QUERIES = joinpath(ROOT, "raw/frechet/test_data/decider_benchmark_queries")
const CURVES = Dict(
    "sigspatial" => joinpath(BENCH, "sigspatial"),
    "characters" => joinpath(BENCH, "characters/data"),
    "geolife" => joinpath(BENCH, "Geolife Trajectories 1.3/data"),
)
const SAMPLE = joinpath(ROOT, "examples/benchmarks/cpp_compare/sample40.txt")

struct QueryFile
    name::String
    l::Int        # the query distance is d (1 + 10^l) (plus) or d (1 - 10^l) (minus)
    plus::Bool
    queries::Vector{Tuple{Int,Int,Float64}}  # curve indices and distance
    nm::Int       # the sum of the free-space sizes (n - 1)(m - 1) of its queries
end

struct DataSet
    name::String
    polys::Vector{PntSeq2F}
    files::Vector{QueryFile}
end

function curve_index!(polys, index, dir, name)
    get!(index, name) do
        push!(polys, read_file(joinpath(dir, name)))
        length(polys)
    end
end

function load_set(set, files)
    polys, index = PntSeq2F[], Dict{String,Int}()
    qfs = QueryFile[]
    for f in files
        m = match(r"_query_decider_\d+_(-?\d+)_(plus|minus)\.txt$", f)
        qs = Tuple{Int,Int,Float64}[]
        nm = 0
        for line in eachline(joinpath(QUERIES, f))
            w = split(line)
            length(w) == 3 || continue
            i = curve_index!(polys, index, CURVES[set], w[1])
            j = curve_index!(polys, index, CURVES[set], w[2])
            push!(qs, (i, j, parse(Float64, w[3])))
            nm += (length(polys[i]) - 1) * (length(polys[j]) - 1)
        end
        push!(qfs, QueryFile(f, parse(Int, m[1]), m[2] == "plus", qs, nm))
    end
    return DataSet(set, polys, qfs)
end

prepare(ds::DataSet) = [FrechetDist.DecideCurve(P) for P in ds.polys]

function decide_all!(out, C, qf::QueryFile)
    for (k, (i, j, r)) in enumerate(qf.queries)
        out[k] = frechet_c_decide_exact(C[i], C[j], r)
    end
    return out
end

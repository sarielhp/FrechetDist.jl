# Ablation of frechet_c_decide_exact on the decider benchmark of Bringmann, Künnemann and
# Nusser (the query sample of examples/benchmarks/cpp_compare): the time of the decisions
# with each part of the decider turned off, which test settles each query, and the work
# of the free-space searches (cells, boxes). For the paper plan in
# docs/private/paper_experiments.md (experiments 1-3).
#
# Usage: julia --project=. -t 1 examples/benchmarks/paper/ablation.jl <out_dir> \
#            [variants] [datasets] [stride]
#
# <variants>: comma-separated, from `pristine` (the library as released, switches compiled
# out), `all` (every part on, with the switches and counters compiled in), `-<switch>`
# (that part off; see FrechetDist.XP_SWITCHES; `-<a>+<b>` turns off several) and `plain`
# (every part off: the banded sweep alone); default all but `plain` (about 8 minutes).
# <datasets>: comma-separated, default sigspatial,characters,geolife. <stride>: use every
# stride-th file of sample40.txt (default 1). `pristine` always runs first; its answers
# are the reference, and a variant giving another answer to any query stops the run.
#
# The curves are prepared with the default DecideCurve (trees built on demand, inside the
# timed decisions), prepared again (untimed) before every pass. Per variant and query
# file: one untimed pass (compiles, and checks the answers), one counting pass, then the
# timed passes: the minimum of 3 (of 1 when the untimed pass took over 20 s). Writes
# <out_dir>/ablation.csv, one line per variant and query file.
using FrechetDist, BasicCompGeometry, Printf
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
const SLOW_SECONDS = 20.0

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

# The minimum time of `runs` passes over the file, each on freshly prepared curves.
function timed(ds, qf, runs)
    out = falses(length(qf.queries))
    best = Inf
    for _ in 1:runs
        C = prepare(ds)
        best = min(best, @elapsed decide_all!(out, C, qf))
    end
    return best
end

variant_off(v) =
    v == "plain" ? collect(FrechetDist.XP_SWITCHES) :
    startswith(v, "-") ? Symbol.(split(v[2:end], "+")) : Symbol[]

known_variant(v) =
    v in ("pristine", "all", "plain") ||
    (startswith(v, "-") && all(in(FrechetDist.XP_SWITCHES), variant_off(v)))

# Runs one variant on one file; returns (seconds, counts), checking the answers.
function run_file(ds, qf, ref, variant)
    out = falses(length(qf.queries))
    warm = @elapsed decide_all!(out, prepare(ds), qf)
    bad = findfirst(k -> out[k] != ref[k], eachindex(out))
    bad === nothing ||
        error("$variant: answer differs from pristine on $(qf.name), query $bad")
    counts = nothing
    if variant != "pristine"
        FrechetDist.xp_reset!()
        decide_all!(out, prepare(ds), qf)
        counts = FrechetDist.xp_counts()
    end
    return timed(ds, qf, warm > SLOW_SECONDS ? 1 : 3), counts
end

function header(io)
    print(io, "variant,dataset,file,l,sign,queries,yes,nm,seconds")
    for c in FrechetDist.XP_COUNTERS
        print(io, ",", c)
    end
    println(io)
end

function row(io, variant, ds, qf, ref, t, counts)
    @printf(
        io,
        "%s,%s,%s,%d,%s,%d,%d,%d,%.6f",
        variant,
        ds.name,
        qf.name,
        qf.l,
        qf.plus ? "plus" : "minus",
        length(qf.queries),
        count(ref),
        qf.nm,
        t
    )
    for c in FrechetDist.XP_COUNTERS
        print(io, ",", counts === nothing ? "" : string(counts[c]))
    end
    println(io)
    flush(io)
end

function run_variant(io, variant, sets, refs)
    if variant != "pristine"
        FrechetDist.xp_set!(variant_off(variant))
    end
    for ds in sets
        total = @elapsed for (qf, ref) in zip(ds.files, refs[ds.name])
            t, counts = run_file(ds, qf, ref, variant)
            row(io, variant, ds, qf, ref, t, counts)
        end
        @printf("%-16s %-11s %7.1f s\n", variant, ds.name, total)
        flush(stdout)
    end
end

function main(args)
    length(args) >= 1 ||
        error("usage: ablation.jl <out_dir> [variants] [datasets] [stride]")
    out_dir = args[1]
    defaults = ["pristine", "all", ["-$s" for s in FrechetDist.XP_SWITCHES]...]
    variants = length(args) >= 2 ? split(args[2], ",") : defaults
    names =
        length(args) >= 3 ? split(args[3], ",") : ["sigspatial", "characters", "geolife"]
    stride = length(args) >= 4 ? parse(Int, args[4]) : 1
    for v in variants
        known_variant(v) || error("unknown variant $v")
    end
    sample = readlines(SAMPLE)
    sets = map(names) do set
        files = filter(f -> startswith(f, set * "_"), sample)[1:stride:end]
        t = @elapsed ds = load_set(set, files)
        @printf(
            "read %-11s %d files, %d curves, %.1f s\n",
            set,
            length(files),
            length(ds.polys),
            t
        )
        ds
    end
    # The reference answers, from the library as released.
    refs = Dict(
        ds.name => [
            decide_all!(falses(length(qf.queries)), prepare(ds), qf) for qf in ds.files
        ] for ds in sets
    )
    mkpath(out_dir)
    open(joinpath(out_dir, "ablation.csv"), "w") do io
        header(io)
        "pristine" in variants && run_variant(io, "pristine", sets, refs)
        @eval FrechetDist xp_on() = true
        for v in variants
            v == "pristine" && continue
            Base.invokelatest(run_variant, io, v, sets, refs)
        end
    end
end

main(ARGS)

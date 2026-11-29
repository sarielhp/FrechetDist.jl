# Per-query profile of frechet_c_decide_exact on the decider queries of Bringmann,
# Künnemann and Nusser (the sample of examples/benchmarks/cpp_compare): the time of each
# query, which test settles it, and the work of its free-space search. The counterpart
# of bkn_profile.cpp, for compare_profiles.rb.
#
# Usage: julia --project=. -t 1 examples/benchmarks/paper/per_query.jl <out_dir> \
#            [datasets] [stride]
#
# <datasets>: comma-separated, default sigspatial,characters,geolife; <stride>: every
# stride-th file of sample40.txt (default 1). The times come from the library as
# released (switches compiled out): one untimed pass per file, then 3 passes, each on
# freshly prepared curves (default DecideCurve: trees built on demand, inside the timed
# decisions), keeping the minimum per query. Then the switches are compiled in, and one
# more pass records, per query, the test that settled it and the boxes and cells of its
# free-space search. Writes <out_dir>/<dataset>_fd.csv: "file,k,settler,answer,ns,boxes,cells,
# free_intervals,distances" (distances without those of prefix lengths).
using FrechetDist, BasicCompGeometry, Printf

include("bkn_sample.jl")

const RUNS = 3

function time_queries(ds, qf)
    n = length(qf.queries)
    best = fill(Inf, n)
    answer = falses(n)
    decide_all!(answer, prepare(ds), qf)  # untimed
    for _ in 1:RUNS
        C = prepare(ds)
        for (k, (i, j, r)) in enumerate(qf.queries)
            t0 = time_ns()
            frechet_c_decide_exact(C[i], C[j], r)
            best[k] = min(best[k], time_ns() - t0)
        end
    end
    return best, answer
end

const BY = (
    :by_endpoints,
    :by_box_far,
    :by_upper_bound,
    :by_vertex_walk,
    :by_ball_walk,
    :by_far_vertex,
    :by_sausage_walk,
    :by_simplify,
    :by_free_space,
)

# Per query: the test that settled it, and the boxes and cells of its search.
function profile_queries(ds, qf)
    C = prepare(ds)
    map(qf.queries) do (i, j, r)
        FrechetDist.xp_reset!()
        frechet_c_decide_exact(C[i], C[j], r)
        c = FrechetDist.xp_counts()
        by = findfirst(b -> c[b] > 0, BY)
        (
            BY[by],
            c[:boxes],
            c[:cells] + c[:boundary_intervals],
            c[:free_intervals],
            c[:distances] - c[:prefix_distances],
        )
    end
end

function main(args)
    length(args) >= 1 || error("usage: per_query.jl <out_dir> [datasets] [stride]")
    out_dir = args[1]
    names =
        length(args) >= 2 ? split(args[2], ",") : ["sigspatial", "characters", "geolife"]
    stride = length(args) >= 3 ? parse(Int, args[3]) : 1
    sample = readlines(SAMPLE)
    sets = [
        load_set(s, filter(f -> startswith(f, s * "_"), sample)[1:stride:end]) for
        s in names
    ]
    times = Dict(ds.name => [time_queries(ds, qf) for qf in ds.files] for ds in sets)
    @eval FrechetDist xp_on() = true
    mkpath(out_dir)
    for ds in sets
        profiles = Base.invokelatest(() -> [profile_queries(ds, qf) for qf in ds.files])
        open(joinpath(out_dir, "$(ds.name)_fd.csv"), "w") do io
            println(io, "file,k,settler,answer,ns,boxes,cells,free_intervals,distances")
            for (qf, (best, answer), prof) in zip(ds.files, times[ds.name], profiles)
                for k in eachindex(best)
                    by, boxes, cells, fis, dists = prof[k]
                    @printf(
                        io,
                        "%s,%d,%s,%d,%.0f,%d,%d,%d,%d\n",
                        qf.name,
                        k,
                        String(by)[4:end],
                        answer[k],
                        best[k],
                        boxes,
                        cells,
                        fis,
                        dists
                    )
                end
            end
        end
        @printf("%s: %d files\n", ds.name, length(ds.files))
    end
end

main(ARGS)

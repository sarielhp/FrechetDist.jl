#!/usr/bin/env julia
# Action classification on KTH (prepare_kth_all.rb) by the nearest neighbour under
# distances between clips, a clip being the curve of its frames (a frame a point of
# R^(W H), or of the feature space of a kernel on frames):
#   mean      order-free: the distance between the mean frames (metric=euclid), or
#             between the kernel mean embeddings of the frames (MMD; metric=gauss),
#   dtw       dynamic time warping in the symmetric form of Sakoe and Chiba (a diagonal
#             step weighs 2), the sum of frame distances along the best coupling
#             divided by n + m, its total weight,
#   dtw_sum   dynamic time warping, the plain sum (every step weighs 1; short clips
#             win: running clips have 49 frames on average, the hand actions over 100),
#   dfrechet  discrete Fréchet distance (max instead of sum),
#   frechet   continuous Fréchet distance on the coordinates (Vector points;
#             metric=euclid only),
#   frechet_h continuous Fréchet distance in the Hilbert space of the frames: one
#             HilbertSpace over all frames (BasicCompGeometry), whose squared distances
#             are computed once and cached, the clips its curves (vcurve). With
#             metric=euclid it is the same distance as frechet (up to rounding).
# The split by person is that of Schuldt, Laptev and Caputo (ICPR 2004), as listed in
# 00sequences.txt. split=val classifies the validation persons against the training
# persons; split=test classifies the test persons against training and validation.
#
# Every method scans the reference clips in the order of their mean-frame distance and
# stops on a candidate as soon as it cannot beat the best so far: dtw and dfrechet when
# a whole column of the table exceeds it, frechet when the decision procedure says the
# distance is above it (only candidates that beat it are bisected, to 1e-9 relative).
#
# Options (key=value):
#   set=kth_40x30   data/curves/SET, from prepare_kth_all.rb
#   split=val       val or test
#   every=1         classify every EVERY-th query only, for timing estimates
#   methods=mean,dtw,dfrechet,frechet   (comma-separated)
#   feature=raw     raw: the pixels; centered: minus the clip's mean frame (removes
#                   what does not move); diff: consecutive differences (one frame
#                   fewer). For centered and diff, the mean baseline (euclid) uses the
#                   mean of the absolute values (for diff, the motion energy image).
#   metric=euclid   euclid, or gauss:C, the Gaussian kernel exp(-|x - y|^2 / s^2) with
#                   s^2 = C times the median squared distance between frames of the
#                   training clips: frame distances sqrt(2 - 2 k(x, y)), bounded by
#                   sqrt(2), so that frames far apart count as just different.
#   qstep=1         queries are made of every QSTEP-th frame (features computed after
#                   subsampling; references keep all frames): clips at a
#                   lower frame rate.
# Writes output/kth_<options>.csv (query, label, condition, per method the predicted
# label and seconds) and prints accuracy overall, per condition, the confusion
# matrices and total times.
#
# Several runs in one process (compiled and the clips read once): option groups
# separated by --, each run writing its own CSV.
#
# Usage: julia -t 1 example_higher/kth_classify.jl [key=value ...] [-- key=value ...]
using QuickEnv # local
using FrechetDist
using BasicCompGeometry: AnyDim, GPntSeq, HilbertSpace, cache_stats, vcurve
using Printf
using Random
using Statistics: median

const FD = FrechetDist
const CURVES = joinpath(@__DIR__, "data", "curves")
const OUTPUT = joinpath(@__DIR__, "output")
const ACTIONS = ["walking", "jogging", "running", "boxing", "handwaving", "handclapping"]
const TRAIN = [11, 12, 13, 14, 15, 16, 17, 18]
const VALIDATION = [19, 20, 21, 23, 24, 25, 1, 4]
const TEST = [22, 2, 3, 5, 6, 7, 8, 9, 10]
const METHODS = ["mean", "dtw", "dtw_sum", "dfrechet", "frechet", "frechet_h"]
const FEATURES = ["raw", "centered", "diff"]
const DEFAULTS = Dict(
    "set" => "kth_40x30",
    "split" => "val",
    "every" => "1",
    "methods" => "mean,dtw,dfrechet,frechet",
    "feature" => "raw",
    "metric" => "euclid",
    "qstep" => "1",
)
const RTOL = 1e-9

const Curve = GPntSeq{AnyDim,Float64,Vector{Float64}}

struct Clip
    name::String
    label::String
    person::Int
    condition::Int
    frames::Vector{Vector{Float64}}
    mean::Vector{Float64}
    idx::Vector{Int}  # the indices of its frames among all frames (the Hilbert space)
end

function features(M, feature)
    feature == "raw" && return M, vec(sum(M; dims = 2)) ./ size(M, 2)
    F = feature == "centered" ? M .- sum(M; dims = 2) ./ size(M, 2) : diff(M; dims = 2)
    return F, vec(sum(abs, F; dims = 2)) ./ size(F, 2)
end

# The clips of a set, and (qstep > 1) the same clips at a lower frame rate: features of
# every qstep-th frame, indexed in the space after all the full-rate frames.
# The clips read so far, by (set, feature, qstep): later runs of the process reuse them.
const READ = Dict{Tuple{String,String,Int},Tuple{Vector{Clip},Vector{Clip}}}()

read_clips(set, feature, qstep) =
    get!(() -> read_clips_uncached(set, feature, qstep), READ, (set, feature, qstep))

function read_clips_uncached(set, feature, qstep)
    dir = joinpath(CURVES, set)
    clips, low = Clip[], Clip[]
    first = 1
    for line in Iterators.drop(eachline(joinpath(dir, "index.csv")), 1)
        name, label, dims, vertices, file = split(line, ',')
        M = Matrix{Float64}(undef, parse(Int, dims), parse(Int, vertices))
        read!(joinpath(dir, file), M)
        m = match(r"^p(\d+)_\w+_d(\d)_r\d+$", name)
        person, condition = parse(Int, m[1]), parse(Int, m[2])
        F, mean = features(M, feature)
        frames = [F[:, j] for j in axes(F, 2)]
        push!(
            clips,
            Clip(
                name,
                label,
                person,
                condition,
                frames,
                mean,
                collect(first:(first+length(frames)-1)),
            ),
        )
        first += length(frames)
        qstep > 1 || continue
        F, mean = features(M[:, 1:qstep:end], feature)
        push!(
            low,
            Clip(
                name,
                label,
                person,
                condition,
                [F[:, j] for j in axes(F, 2)],
                mean,
                Int[],
            ),
        )
    end
    for (k, c) in enumerate(low)
        low[k] = Clip(
            c.name,
            c.label,
            c.person,
            c.condition,
            c.frames,
            c.mean,
            collect(first:(first+length(c.frames)-1)),
        )
        first += length(c.frames)
    end
    return clips, low
end

#########################################################################
# Frame metrics

@inline function sqdist(a::Vector{Float64}, b::Vector{Float64})
    s = 0.0
    @inbounds @simd for k in eachindex(a)
        s += (a[k] - b[k])^2
    end
    return s
end

struct Euclid end
struct Gauss
    s2::Float64
end
d2(::Euclid, a, b) = sqdist(a, b)
d2(g::Gauss, a, b) = -2.0 * expm1(-sqdist(a, b) / g.s2)  # |phi(a) - phi(b)|^2, no cancellation
fdist(m, a, b) = sqrt(d2(m, a, b))

function make_metric(spec, clips)
    spec == "euclid" && return Euclid()
    startswith(spec, "gauss:") || error("metric is euclid or gauss:C")
    train = [c for c in clips if c.person in TRAIN]
    rng = MersenneTwister(7)
    sample = [
        sqdist(rand(rng, rand(rng, train).frames), rand(rng, rand(rng, train).frames))
        for _ in 1:20000
    ]
    return Gauss(parse(Float64, spec[7:end]) * median(sample))
end

#########################################################################
# Distances between clips

# Dynamic time warping (sum) or discrete Fréchet (max) between frame sequences, or Inf
# once a column of the table exceeds `best` (every coupling passes through each column).
# For dtw, the symmetric form of Sakoe and Chiba: a diagonal step costs twice the frame
# distance (`diag` = 2), so every coupling has total weight n + m, and the sum is divided
# by `scale` = n + m (`best` is such a quotient). With weight 1 on the diagonal, the
# quotient favours references as long as the query.
function warp(metric, p, q, best, combine::F, col, prev, scale = 1.0, diag = 1.0) where {F}
    n = length(p)
    resize!(col, n)
    resize!(prev, n)
    for j in eachindex(q)
        lowest = Inf
        for i in 1:n
            c = fdist(metric, p[i], q[j])
            v = if i == 1 && j == 1
                diag * c
            elseif j == 1
                combine(col[i-1], c)
            elseif i == 1
                combine(prev[1], c)
            else
                min(combine(col[i-1], c), combine(prev[i], c), combine(prev[i-1], diag * c))
            end
            col[i] = v
            lowest = min(lowest, v)
        end
        lowest > best * scale && return Inf
        col, prev = prev, col
    end
    return prev[n] / scale
end

# The squared distance between the kernel mean embeddings of two clips (Gaussian kernel),
# given each clip's mean of k over its own pairs.
function mmd2(g::Gauss, p, q, self_p, self_q)
    s = 0.0
    for x in p, y in q
        s += exp(-sqdist(x, y) / g.s2)
    end
    return self_p + self_q - 2.0 * s / (length(p) * length(q))
end
self_k(g::Gauss, p) = sum(exp(-sqdist(x, y) / g.s2) for x in p, y in p) / length(p)^2

# The continuous Fréchet distance if below `best`, else Inf (A, B prepared curves).
function frechet_below(A, B, lo, best)
    isfinite(best) || (best = sqrt(FD.box_far_sq(A, B)) * (1 + 1e-12))
    frechet_c_decide_exact(A, B, best) || return Inf
    hi = best
    while hi - lo > RTOL * hi
        mid = (lo + hi) / 2
        (lo < mid < hi) || break
        frechet_c_decide_exact(A, B, mid) ? (hi = mid) : (lo = mid)
    end
    return hi
end


#########################################################################
# Classification

# Everything the methods need besides the clips: the metric, the prepared curves (on
# coordinates, and in the Hilbert space), the self terms of the MMD.
struct Setup{M,S,C,V}
    metric::M
    coords::C   # nothing, or the prepared curves of the references (coordinates)
    space::S
    vcurves::V  # nothing, or the prepared curves of the references (in the space)
    self::Vector{Float64}
end

prepare(frames) = FD.DecideCurve(Curve(frames), FD.default_tree(frames); width = false)
vprepare(S, idx) = FD.DecideCurve(vcurve(S, idx), FD.SausageTree; width = false)

function make_setup(metric, clips, low, refs, methods)
    coords = "frechet" in methods ? map(r -> prepare(r.frames), refs) : nothing
    space, vcs = nothing, nothing
    if "frechet_h" in methods
        items = reduce(vcat, (c.frames for c in vcat(clips, low)))
        space = HilbertSpace(items, (x, y) -> d2(metric, x, y))
        vcs = map(r -> vprepare(space, r.idx), refs)
    end
    self =
        ("mean" in methods && metric isa Gauss) ? [self_k(metric, r.frames) for r in refs] :
        Float64[]
    return Setup(metric, coords, space, vcs, self)
end

# The label of the nearest reference clip, scanning `order`.
function nearest(method, su::Setup, q::Clip, refs, order, col, prev)
    method == "mean" && su.metric isa Euclid && return refs[order[1]].label
    p = q.frames
    if method == "mean"  # MMD, exhaustive
        sp = self_k(su.metric, p)
        k = argmin([
            mmd2(su.metric, p, r.frames, sp, su.self[i]) for (i, r) in enumerate(refs)
        ])
        return refs[k].label
    end
    method == "frechet" && return frechet_scan(prepare(p), su.coords, refs, order)
    method == "frechet_h" &&
        return frechet_scan(vprepare(su.space, q.idx), su.vcurves, refs, order)
    best, label = Inf, ""
    combine = method == "dfrechet" ? max : (+)
    for k in order
        r = refs[k].frames
        scale = method == "dtw" ? Float64(length(p) + length(r)) : 1.0
        d = warp(
            su.metric,
            p,
            r,
            best,
            combine,
            col,
            prev,
            scale,
            method == "dtw" ? 2.0 : 1.0,
        )
        d < best && ((best, label) = (d, refs[k].label))
    end
    return label
end

# The nearest neighbour under the continuous Fréchet distance: A the prepared query,
# curves the prepared references.
function frechet_scan(A, curves, refs, order)
    best, label = Inf, ""
    for k in order
        B = curves[k]
        lo = sqrt(max(FD.fp_dist_sq(A.P[1], B.P[1]), FD.fp_dist_sq(A.P[end], B.P[end])))
        d = lo >= best ? Inf : frechet_below(A, B, lo, best)
        d < best && ((best, label) = (d, refs[k].label))
    end
    return label
end

function classify(su, queries, refs, methods; quiet = false)
    col, prev = Float64[], Float64[]
    predicted = Dict(m => String[] for m in methods)
    seconds = Dict(m => Float64[] for m in methods)
    for (i, q) in enumerate(queries)
        order = sortperm([sqdist(q.mean, r.mean) for r in refs])
        for m in methods
            t = @elapsed label = nearest(m, su, q, refs, order, col, prev)
            push!(predicted[m], label)
            push!(seconds[m], t)
        end
        if su.space !== nothing
            (i <= 3 && !quiet) && println("cache after query $i: ", cache_stats(su.space))
            empty!(su.space)
        end
        (i % 50 == 0 && !quiet) && @printf("%d / %d queries\n", i, length(queries))
    end
    return predicted, seconds
end

function report(queries, methods, predicted, seconds)
    for m in methods
        ok = predicted[m] .== [q.label for q in queries]
        @printf(
            "\n%-9s accuracy %.3f (%d / %d), %.1f s",
            m,
            sum(ok) / length(ok),
            sum(ok),
            length(ok),
            sum(seconds[m])
        )
        for c in 1:4
            sel = [q.condition == c for q in queries]
            any(sel) && @printf("   d%d %.3f", c, sum(ok[sel]) / sum(sel))
        end
        println(
            "\n  confusion (rows true, columns predicted): ",
            join((a[1:4] for a in ACTIONS), " "),
        )
        for a in ACTIONS
            row = [
                count(
                    i -> queries[i].label == a && predicted[m][i] == b,
                    eachindex(queries),
                ) for b in ACTIONS
            ]
            @printf("  %-12s %s\n", a, join((lpad(x, 4) for x in row), " "))
        end
    end
end

function options(args)
    o = copy(DEFAULTS)
    for a in args
        k, v = Base.split(a, '='; limit = 2)
        haskey(DEFAULTS, k) ||
            error("unknown option $k; options: $(join(keys(DEFAULTS), ", "))")
        o[k] = v
    end
    return o
end

function main(args)
    o = options(args)
    methods = String.(Base.split(o["methods"], ','))
    issubset(methods, METHODS) || error("methods: a subset of $(join(METHODS, ','))")
    o["feature"] in FEATURES || error("feature is one of $(join(FEATURES, ','))")
    o["split"] in ("val", "test") || error("split is val or test")
    every, qstep = parse(Int, o["every"]), parse(Int, o["qstep"])
    clips, low = read_clips(o["set"], o["feature"], qstep)
    metric = make_metric(o["metric"], clips)
    metric isa Gauss &&
        "frechet" in methods &&
        error("frechet takes metric=euclid; use frechet_h")
    qpersons, rpersons =
        o["split"] == "val" ? (VALIDATION, TRAIN) : (TEST, vcat(TRAIN, VALIDATION))
    queries = filter(c -> c.person in qpersons, qstep == 1 ? clips : low)[1:every:end]
    refs = filter(c -> c.person in rpersons, clips)
    @printf(
        "%s: %d queries, %d references, %d dimensions, %s thread(s), metric %s\n",
        join(("$k=$(o[k])" for k in sort(collect(keys(o)))), " "),
        length(queries),
        length(refs),
        length(clips[1].mean),
        Threads.nthreads(),
        metric
    )
    su = make_setup(metric, clips, low, refs, methods)
    classify(su, queries[1:2], refs[1:20], methods; quiet = true)  # compile
    predicted, seconds = classify(su, queries, refs, methods)
    report(queries, methods, predicted, seconds)
    mkpath(OUTPUT)
    tag = join(
        (
            "$(k)_$(replace(o[k], ':' => "", ',' => "-"))" for
            k in sort(collect(keys(o))) if
            o[k] != DEFAULTS[k] || k in ("set", "split", "feature")
        ),
        "_",
    )
    path = joinpath(OUTPUT, "kth_" * tag * ".csv")
    open(path, "w") do io
        println(io, "query,label,condition,", join(("$(m),$(m)_s" for m in methods), ","))
        for (i, q) in enumerate(queries)
            cells = ("$(predicted[m][i]),$(seconds[m][i])" for m in methods)
            println(io, q.name, ",", q.label, ",", q.condition, ",", join(cells, ","))
        end
    end
    println("\nwritten to ", path)
end

# The option groups of the command line, separated by "--" (one run each).
function runs(args)
    groups = [String[]]
    for a in args
        a == "--" ? push!(groups, String[]) : push!(groups[end], a)
    end
    return length(groups) == 1 ? groups : filter(!isempty, groups)
end

foreach(main, runs(ARGS))

# Switches and counters of frechet_c_decide_exact, for ablation experiments
# (local scripts, not in the repository). In the library they are off: `xp_on()` is false,
# so the compiler removes every use, and the decider is unchanged. A script turns them
# on with `@eval FrechetDist xp_on() = true` (the methods that use them are recompiled),
# then turns parts of the decider off with `xp_set!` and reads the counters with
# `xp_counts`. Every switch removes a shortcut only: the answers stay those of the plain
# sweep. Not thread-safe; not part of the API.

xp_on() = false

# The parts of the decider that can be turned off (see the uses for what each does).
const XP_SWITCHES = (
    :box_far,         # all of one curve's box within r of the other's (DecideCurve)
    :upper_bound,     # endpoint distance plus the widths of the curves
    :vertex_walk,     # greedy monotone walk through vertex pairs
    :ball_walk,       # greedy walk by adaptive steps over balls
    :single_steps,    # steps of the ball walk on one curve
    :far_vertex,      # a vertex with no point of the other curve within r (far_from)
    :sausage_walk,    # greedy walk over sausages (dimension 6 and up)
    :simplify,        # decisions on simplifications
    :box_search,      # the recursive box search (off: the banded sweep)
    :skip_unentered,  # skip a box that nothing enters
    :full_box,        # settle a box whose pieces are all within r (sausage trees)
    :boundary_rule,   # box exits from single free runs on its sides
    :arc_skip,        # skip runs of segments by arc length in the boundary rule
    :one_side_split,  # a box that must give one exit side is cut parallel to it
    :split_hints,     # split a box where its side's run breaks or the line across is blocked
)

# The counters: which test settled a decision (`by_*`, one per call of
# frechet_c_decide_exact), and the work of the free-space searches.
const XP_COUNTERS = (
    :by_endpoints,
    :by_box_far,
    :by_upper_bound,
    :by_vertex_walk,
    :by_ball_walk,
    :by_far_vertex,
    :by_sausage_walk,
    :by_simplify,
    :by_free_space,
    :simplify_rounds,      # rounds of decisions on simplifications
    :searches,             # free-space searches (all)
    :searches_gave_up,     # searches over budget, decided by the plain sweep
    :cells,                # cells whose exits were computed
    :boundary_intervals,   # free intervals computed by the boundary rule
    :boxes,                # boxes visited
    :boxes_unentered,      # skipped: nothing enters
    :boxes_full,           # settled: pieces all within r
    :boxes_boundary,       # settled by the boundary rule
    :boxes_leaf_swept,     # leaves swept cell by cell
    :boxes_split,          # split into parts
    :exits_runs,           # exits undecided: the free part of the side is not one run
    :exits_entry,          # exits undecided: the run starts away from the entries
    :exits_line,           # exits undecided: the segment across the box is not free
    :free_intervals,       # free intervals computed (free_interval, on coordinates)
    :distances,            # distances between points (fp_dist, fp_dist_sq, static points)
    :prefix_distances,     # of those, for prefix lengths (the C++ code computes them when reading)
)

const XP_SWITCH = ones(Bool, length(XP_SWITCHES))
const XP_COUNT = zeros(Int, length(XP_COUNTERS))
const XP_SWITCH_INDEX = NamedTuple{XP_SWITCHES}(Tuple(eachindex(XP_SWITCHES)))
const XP_COUNT_INDEX = NamedTuple{XP_COUNTERS}(Tuple(eachindex(XP_COUNTERS)))

# Whether part `s` of the decider is used: always, unless the experiments are on and
# it has been turned off.
@inline xp_use(s::Symbol)::Bool =
    !xp_on() || @inbounds XP_SWITCH[getfield(XP_SWITCH_INDEX, s)]

# Adds n to counter `c` when the experiments are on.
@inline function xp_add!(c::Symbol, n::Int = 1)
    xp_on() && (@inbounds XP_COUNT[getfield(XP_COUNT_INDEX, c)] += n)
    return nothing
end

# Records that test `c` settled the decision, and returns its answer.
@inline xp_by(c::Symbol, answer::Bool)::Bool = (xp_add!(c); answer)

# Turns the parts `off` off and the others on.
function xp_set!(off = ())
    for s in off
        s in XP_SWITCHES || throw(ArgumentError("unknown switch $s"))
    end
    for (k, s) in enumerate(XP_SWITCHES)
        XP_SWITCH[k] = !(s in off)
    end
    return nothing
end

xp_reset!() = (fill!(XP_COUNT, 0); nothing)
# The counters, by name (a copy).
xp_counts() = Dict(zip(XP_COUNTERS, copy(XP_COUNT)))

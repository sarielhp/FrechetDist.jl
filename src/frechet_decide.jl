# Exact decision procedure for the continuous Fréchet distance: the free-space
# reachability test of Alt and Godau (1995), in O(n m d) time and O(n + m) memory,
# with exact shortcuts that settle most queries much faster.

const FREE_EMPTY = (1.0, 0.0)

@inline free_is_empty(iv::Tuple{Float64,Float64}) = iv[1] > iv[2]

# `iv` with its lower end raised to `lo`.
@inline free_clip(iv::Tuple{Float64,Float64}, lo::Float64) = (max(iv[1], lo), iv[2])

"""
    free_interval(c, a, b, r_sq) -> (lo, hi)

The parameters `t` in [0, 1] of the points `a + t (b - a)` within distance `sqrt(r_sq)`
of `c`, as an interval, empty when `lo > hi` (`FREE_EMPTY`).

The ends are decided by the vertices where that matters: `lo == 0` exactly when
`|a - c|^2 <= r_sq`, and `hi == 1` exactly when `|b - c|^2 <= r_sq`, so whether the
free space continues through a vertex does not depend on the rounding of the roots.
The roots come from the closest point on the line (`t0`, and the squared distance to it
from a second pass), not the quadratic formula, which loses half of the significant
digits when the interval is nearly empty.
"""
@inline function free_interval(
    c::AbstractVector{T},
    a::AbstractVector{T},
    b::AbstractVector{T},
    r_sq::T,
)::Tuple{Float64,Float64} where {T}
    xp_add!(:free_intervals)
    n = vec_length(c, a, b)
    dd = de = ee = ff = zero(T)
    # In bounds: c, a and b have n coordinates, indexed from 1 (vec_length).
    @inbounds @simd for k in 1:n
        d = b[k] - a[k]
        e = a[k] - c[k]
        f = b[k] - c[k]
        dd += d * d
        de += d * e
        ee += e * e
        ff += f * f
    end
    ends = (ee <= r_sq, ff <= r_sq)
    trivial = free_trivial(dd, ends)
    trivial === nothing || return trivial
    t0 = -de / dd
    h = zero(T)
    @inbounds @simd for k in 1:n
        g = (a[k] - c[k]) + t0 * (b[k] - a[k])
        h += g * g
    end
    return free_from_line(t0, h, dd, ends, r_sq)
end

# The free interval when it does not depend on the closest point: a segment of length 0,
# or both ends within the radius (the disk is convex); `nothing` otherwise. `ends` says
# whether the ends a and b are within the radius.
@inline function free_trivial(dd, (in_a, in_b))
    dd == 0 && return in_a ? (0.0, 1.0) : FREE_EMPTY
    (in_a && in_b) && return (0.0, 1.0)
    return nothing
end

# The free interval from the closest point `a + t0 (b - a)` on the line, the squared
# distance `h` to it, and the squared length `dd` of the segment.
@inline function free_from_line(t0::T, h::T, dd::T, (in_a, in_b), r_sq::T) where {T}
    gap = r_sq - h
    if gap < 0
        # Rounding: an endpoint inside the disk makes the interval non-empty.
        (in_a || in_b) || return FREE_EMPTY
        gap = zero(T)
    end
    half = sqrt(gap / dd)
    lo = in_a ? 0.0 : max(t0 - half, nextfloat(0.0))
    hi = in_b ? 1.0 : min(t0 + half, prevfloat(1.0))
    # An end within r stays in the interval, whatever the rounding of t0 (in a Hilbert
    # space, on a segment much shorter than its distances to the vertex, t0 can be far off).
    in_a && hi < 0.0 && (hi = 0.0)
    in_b && lo > 1.0 && (lo = 1.0)
    return (Float64(lo), Float64(hi))
end

# Where the decision reads the free space from. From the coordinates (`PointSpace`)
# every free interval costs O(d); `frechet_c_compute_exact` passes tables computed once
# (`ExactTables`), O(1) each. A source answers:
#   space_size(s) = (n, m), the numbers of vertices;
#   free_p_on_q(s, i, j, r_sq): the free interval of vertex i of P on segment j of Q;
#   free_q_on_p(s, j, i, r_sq): the free interval of vertex j of Q on segment i of P;
#   within(s, i, j, r_sq): whether |p_i - q_j|^2 <= r_sq.
struct PointSpace{V}
    p::V
    q::V
end

space_size(s::PointSpace) = (length(s.p), length(s.q))
Base.@propagate_inbounds free_p_on_q(s::PointSpace, i, j, r_sq) =
    free_interval(s.p[i], s.q[j], s.q[j+1], r_sq)
Base.@propagate_inbounds free_q_on_p(s::PointSpace, j, i, r_sq) =
    free_interval(s.q[j], s.p[i], s.p[i+1], r_sq)
within(s::PointSpace, i, j, r_sq) = fp_dist_sq(s.p[i], s.q[j]) <= r_sq

# Reachable parts of the left edges of the first column of cells (p1 against the
# segments of q): reachable from the start, and on to the next edge only through q[j+1].
function decide_first_column!(left, s, r_sq)
    reach = true
    for j in eachindex(left)
        if reach
            # In bounds: j is an edge of `left`, so q[j + 1] exists.
            iv = @inbounds free_p_on_q(s, 1, j, r_sq)
            left[j] = iv
            reach = iv[2] == 1.0
        else
            left[j] = FREE_EMPTY
        end
    end
    return nothing
end

# A free-space source and the squared radius of one decision.
struct FreeSweep{S}
    s::S
    r_sq::Float64
end

# The reachable parts of the right and top edges of cell (i, j), entered through the
# reachable parts l of its left edge and b of its bottom edge. The free space of a cell
# is convex: entering from the left reaches the whole free part of the top edge;
# entering only from the bottom, the part to its right (and the same for the right
# edge, the other way around).
Base.@propagate_inbounds function cell_exits(sw::FreeSweep, i::Int, j::Int, l, b)
    top = free_q_on_p(sw.s, j + 1, i, sw.r_sq)
    right = free_p_on_q(sw.s, i + 1, j, sw.r_sq)
    return (free_is_empty(b) ? free_clip(right, l[1]) : right),
    (free_is_empty(l) ? free_clip(top, b[1]) : top)
end

# One column of cells, segment i of P against the segments of Q. `left[j]` holds the
# reachable part of the left edge of cell j for j in `band` (the edges outside it are
# unreachable), and is replaced by that of its right edge; `bottom` is the reachable part
# of the bottom edge of the first cell. Only the cells that something enters are visited:
# from the first reachable left edge (or the first cell, when `bottom` is reachable) up
# to the last cell reached from the left or from below. Returns the reachable part of the
# top edge of the last cell, whether any edge is reachable, and the band of the next
# column (empty when no right edge is reachable).
function decide_column!(left, bottom, sw::FreeSweep, i::Int, band::UnitRange{Int})
    any_reach = !free_is_empty(bottom)
    lo = hi = 0  # the reachable right edges, lo:hi
    j = free_is_empty(bottom) ? first(band) : 1
    while j <= length(left)
        l = j in band ? left[j] : FREE_EMPTY
        if free_is_empty(l) && free_is_empty(bottom)
            j > last(band) && break  # nothing enters this cell or any cell above it
            left[j] = FREE_EMPTY  # nothing enters this cell, so nothing leaves it
        else
            # In bounds: j <= m - 1 and i <= n - 1, so q[j + 1] and p[i + 1] exist.
            xp_add!(:cells)
            left[j], bottom = @inbounds cell_exits(sw, i, j, l, bottom)
            free_is_empty(left[j]) || ((lo, hi) = (lo == 0 ? j : lo, j))
        end
        j += 1
    end
    # After a break the top edge of the last cell is unreachable (bottom is empty).
    any_reach |= lo != 0
    return bottom, any_reach || !free_is_empty(bottom), lo == 0 ? (1:0) : (lo:hi)
end

# Whether the end (n, m) is reachable, through the right edge of the last cell (the
# last of `left`, if in `band`) or its top edge `top`.
function end_reached(left, band::UnitRange{Int}, top)::Bool
    k = length(left)
    return (k in band && !free_is_empty(left[k]) && left[k][2] == 1.0) ||
           (!free_is_empty(top) && top[2] == 1.0)
end

# The hierarchies of curve pieces of the free-space search: their bounding boxes (BoxTree
# in frechet_decide_blocks.jl, LazyBoxTree in frechet_decide_lazy_tree.jl), or sausages
# (SausageTree in frechet_decide_sausage.jl).
abstract type PieceTree end
abstract type AbstractBoxTree <: PieceTree end

"""
    frechet_c_decide_exact(P, Q, r; tree = nothing) -> Bool

Exact decision procedure for the continuous Fréchet distance: is
``d_F(P, Q) \\le r``? It is the free-space reachability test of Alt and Godau (1995),
in O(n m d) time for curves of n and m vertices in ℝ^d, and O(n + m) memory. Unlike
`frechet_c_compute`, no tolerance is involved: the answer is that of the exact
algorithm, carried out in floating point.

Floating point can change the answer only when `r` is within rounding of the
distance (a relative 1e-15 or so, more for nearly degenerate configurations). The free
intervals are computed from the closest point on each segment, and whether the free
space continues through a vertex is decided by comparing that vertex's squared
distance with `r^2` directly.

Most queries are settled sooner, by tests that are exact as well:

- the endpoint distances, and an upper bound (the endpoint distance plus the widths of
  the curves);
- greedy monotone walks by adaptive steps over pieces of the curves that lie in balls
  within `r` of each other, on one curve at a time and on both at proportional rates,
  and, in dimension 6 and up, over pieces close (in the Fréchet distance) to segments
  whose ends are within `r` (a "yes");
- a vertex of one curve with no point of the other within `r`, tried from where the
  first walk stopped (a "no");
- in the free-space search, a recursive decomposition of the diagram into boxes, each
  split in two: a box that nothing enters is skipped, a box whose two curve pieces are
  all within `r` of each other is settled through its boundary, and an exit side whose
  free part is one run, all of it reachable, is settled from the side alone.

The pieces of the curves are described by `tree`: `LazyBoxTree` (their bounding boxes,
computed as the search needs them), `BoxTree` (the same, all computed first), or
`SausageTree` (the segment between the ends of a piece, thickened to contain it: a
description that needs only distances between points, so it does not grow with the
dimension). The default, `nothing`, takes `LazyBoxTree` below dimension
`SAUSAGE_TREE_DIM` (64) and `SausageTree` from it on (see `default_tree`).

The answer is that of the plain sweep, up to rounding at the distance itself. A box
search that does more work than a constant times the cells (or recurses too deep) gives
up to the plain sweep, so the worst case is O(n m d).

`frechet_c_compute_exact` uses it to find the exact distance among the critical values.

Takes any curves the other algorithms take (static or `Vector` points; matrix curves
are converted). Curves of one vertex are allowed. `r` must be finite and non-negative.
Also takes curves in a Hilbert space known only through squared distances (for
example the feature space of a kernel): curves of virtual points of a `HilbertSpace`
of BasicCompGeometry (`vcurve(S, indices)`), both of the same space; then the
computations use only the cached squared distances of the space, the pieces are
described by `SausageTree` (a bounding box needs coordinates), and the results agree
with the same computation on coordinates up to rounding. See the manual page "Curves
in Hilbert spaces".

# Example
```julia
m = frechet_c_compute(P, Q)
frechet_c_decide_exact(P, Q, m.leash)                 # true
frechet_c_decide_exact(P, Q, m.leash * (1 - 1e-6))    # false, unless m.leash is not optimal
```
"""
function frechet_c_decide_exact(
    P::GPntSeq{N,T,PT},
    Q::GPntSeq{N,T,PT},
    r::Real;
    tree::Union{Nothing,Type{<:PieceTree}} = nothing,
)::Bool where {N,T,PT<:Union{AbstractVector{T},VPoint}}
    check_curves(P, Q, "frechet_c_decide_exact"; min_vertices = 1)
    check_nonnegative(r, "frechet_c_decide_exact", "the distance r")
    kind = checked_tree(P.pnts, tree === nothing ? default_tree(P.pnts) : tree)
    # The ends must be matched (the sweep's own test, in O(1)).
    r_sq = Float64(r)^2
    (fp_dist_sq(P[1], Q[1]) <= r_sq && fp_dist_sq(P[end], Q[end]) <= r_sq) ||
        return xp_by(:by_endpoints, false)
    # d_F(P, Q) is at most the endpoint distance plus the widths of the curves (O(n + m)).
    # The margins cover the rounding of that bound (see width_rounding).
    if xp_use(:upper_bound) &&
       (length(P) >= 2) &&
       (length(Q) >= 2) &&
       upper_bound_within(frechet_dist_upper_bound(P, Q), P, Q, Float64(r))
        return xp_by(:by_upper_bound, true)
    end
    return decide_simplified(P, Q, Float64(r), kind)
end

"""
    DecideCurve(P, Tree = default_tree(P.pnts))

A curve prepared for many calls of `frechet_c_decide_exact`: it is checked once, and
its width (`frechet_width_approx`) and bounding box are stored, so that the O(1) filters
of the decision do not touch its vertices, and so are its prefix lengths. The bounding
boxes of a hierarchy of its pieces (for the free-space search) are computed when a
decision first needs them, and kept: most decisions need little or none of the
hierarchy. Preparing takes O(n d) time, and the curve O(n d) memory.

`Tree` is the description of the pieces (see `frechet_c_decide_exact`): by default
`LazyBoxTree` below dimension `SAUSAGE_TREE_DIM` and `SausageTree` from it on. Both are
updated by the decisions that use them, so such a DecideCurve must not be used by several
threads at once. `Tree = BoxTree` computes everything when the curve is prepared; such a
DecideCurve is never written to, and may be shared by threads.

`DecideCurve(P, Tree; width = false)` skips the width (an O(n) pass); the filter that
uses it is then off.

`frechet_c_decide_exact(A::DecideCurve, B::DecideCurve, r)` gives the same answer as
`frechet_c_decide_exact(A.P, B.P, r)`.

A curve of virtual points (`vcurve` of a BasicCompGeometry `HilbertSpace`) takes
`Tree = SausageTree` only; its bounding box is replaced by the ball around its first
vertex that holds it, and its width by the bound of a scan against the segment joining
its ends.
"""
struct DecideCurve{C<:GPntSeq,TR}
    P::C
    width::Float64
    lo::Vector{Float64}
    hi::Vector{Float64}
    tree::TR  # the tree of the segments of P, for the free-space search
end

DecideCurve(P::GPntSeq) = DecideCurve(P, default_tree(P.pnts))

function DecideCurve(
    P::GPntSeq{N,T,PT},
    ::Type{TR};
    width::Bool = true,
) where {N,T,PT<:AbstractVector{T},TR<:PieceTree}
    check_curve(P, "DecideCurve", "the curve"; min_vertices = 1)
    d = length(P[1])
    lo = fill(Inf, d)
    hi = fill(-Inf, d)
    for x in P, c in 1:d
        lo[c] = min(lo[c], x[c])
        hi[c] = max(hi[c], x[c])
    end
    w = !width ? Inf : length(P) >= 2 ? Float64(frechet_width_approx(P)) : 0.0
    tree = TR(P.pnts)
    tree_lens(tree)  # the prefix lengths, read by every decision that gets past the bounds
    return DecideCurve(P, w, lo, hi, tree)
end

# Whether frechet_c_decide_exact may compare the prepared curves: the same dimension.
decide_curves_match(A::DecideCurve, B::DecideCurve) = length(A.lo) == length(B.lo)

# The largest squared distance between a point of A's box and a point of B's.
function box_far_sq(A::DecideCurve, B::DecideCurve)::Float64
    far = 0.0
    for c in eachindex(A.lo)
        span = max(A.hi[c] - B.lo[c], B.hi[c] - A.lo[c])
        far += span * span
    end
    return far
end

function frechet_c_decide_exact(
    A::DecideCurve{C},
    B::DecideCurve{C},
    r::Real,
)::Bool where {C}
    check_nonnegative(r, "frechet_c_decide_exact", "the distance r")
    decide_curves_match(A, B) || throw_curves_mismatch()
    P, Q = A.P, B.P
    r_sq = Float64(r)^2
    e1, e2 = fp_dist_sq(P[1], Q[1]), fp_dist_sq(P[end], Q[end])
    (e1 <= r_sq && e2 <= r_sq) || return xp_by(:by_endpoints, false)
    return decide_close_ends(A, B, Float64(r), max(e1, e2))
end

@noinline throw_curves_mismatch() = throw(
    ArgumentError(
        "frechet_c_decide_exact: the two curves must have the same dimension (or space)",
    ),
)

# The widths are computed in absolute coordinates (through the nearest point
# a + t (b - a) of the spine), so they are accurate to a few ulps of the largest
# coordinate, not of the width: far from the origin, against a small distance, that is
# far above the relative margin. The bound therefore adds 4 sqrt(d) eps times the
# largest coordinate per curve (the error measured is below 0.8 ulp of it in the plane).
# The extra term is computed only when the bound passes without it. Curves of virtual
# points have no coordinates; their widths carry margins of their own (0 here).
width_rounding(P::GPntSeq) =
    4.0 * eps(Float64) * sqrt(length(P[1])) * maximum(x -> Float64(maximum(abs, x)), P.pnts)
width_rounding(A::DecideCurve) =
    4.0 * eps(Float64) * sqrt(length(A.lo)) * max(maximum(abs, A.lo), maximum(abs, A.hi))

# Whether the upper bound `u` on the distance of the curves is at most r, with margins.
function upper_bound_within(u::Float64, A, B, r::Float64)::Bool
    u * (1 + 1e-12) <= r || return false
    return (u + width_rounding(A) + width_rounding(B)) * (1 + 1e-12) <= r
end

# frechet_c_decide_exact once the ends of the curves are within r of each other (e: the
# larger of their squared distances). A function of its own, called only then: the
# decisions settled at the endpoints (a third of the decider benchmark of Bringmann,
# Künnemann and Nusser) then do not set up the frame of all the rest.
@noinline function decide_close_ends(A::DecideCurve, B::DecideCurve, r::Float64, e::Float64)
    P, Q = A.P, B.P
    r_sq = r * r
    # Every point of one curve within r of every point of the other: any matching works.
    xp_use(:box_far) &&
        box_far_sq(A, B) * (1 + 1e-9) <= r_sq &&
        return xp_by(:by_box_far, true)
    if xp_use(:upper_bound) &&
       (length(P) >= 2) &&
       (length(Q) >= 2) &&
       upper_bound_within(A.width + B.width + sqrt(e), A, B, r)
        return xp_by(:by_upper_bound, true)
    end
    return decide_simplified(P, Q, r, (A.tree, B.tree))
end

# The decision through simplifications, coarse first. simplify_vertices(p, w^2) keeps a
# vertex when it is farther than w from the last kept one, so d_F(P, P') <= w: the skipped
# vertices and the segments between them lie within w of the last kept vertex, which they
# are matched to. Hence d_F(P', Q') <= r - 2w implies d_F(P, Q) < r, and
# d_F(P', Q') > r + 2w implies d_F(P, Q) > r. The margin on 2w covers the rounding of the
# distances to the kept vertices. Rounds stop once a simplification keeps more than a
# quarter of a curve; then the curves themselves are decided.
# `trees` are the trees of P and Q (see PieceTree), or the kind of tree to build;
# the simplifications get trees of the same kind.
function decide_simplified(P, Q, r::Float64, trees = LazyBoxTree)::Bool
    p, q = P.pnts, Q.pnts
    kind = trees isa Tuple ? tree_kind(trees[1]) : trees
    walked = false
    if length(p) > 2 && length(q) > 2
        tp, tq = tree_pair(p, q, trees)
        # In the order of the filters of Bringmann, Künnemann and Nusser: the greedy walks
        # by balls (greedy_ball_walk) prove most "yes" answers, and a vertex with no point
        # of the other curve within r, after where the walk on one curve at a time stops
        # (far_from), many "no" answers; then, in higher dimensions, the walk by sausages,
        # whose steps cost scans of the pieces, proves more "yes" answers. (Probing more
        # vertices for "no" answers, spread along the curves, cost more than the searches
        # it saved on the decider benchmark of Bringmann, Künnemann and Nusser.)
        lp, lq = tree_lens(tp), tree_lens(tq)
        done, i, j = one_curve_walk(p, q, lp, lq, r)
        done && return xp_by(:by_ball_walk, true)
        (far_from(p, q, lq, i, r^2) || far_from(q, p, lp, j, r^2)) &&
            return xp_by(:by_far_vertex, false)
        proportional_walk(p, q, lp, lq, r) && return xp_by(:by_ball_walk, true)
        box_dim(p) >= SAUSAGE_WALK_DIM &&
            greedy_sausage_walk(p, q, r, tp, tq) &&
            return xp_by(:by_sausage_walk, true)
        trees = (tp, tq)
        walked = true
    end
    w = first_simplification(r)
    while w > 0.0
        ps = simplify_vertices(p, w * w, length(p) ÷ 8)
        ps === nothing && break
        qs = simplify_vertices(q, w * w, length(q) ÷ 8)
        qs === nothing && break
        e = 2.0 * w * (1.0 + 1.0e-9)
        xp_add!(:simplify_rounds)
        decide_free_space(ps, qs, (r + e)^2, kind) || return xp_by(:by_simplify, false)
        (r > e) &&
            decide_free_space(ps, qs, (r - e)^2, kind) &&
            return xp_by(:by_simplify, true)
        w /= 8.0
    end
    return xp_by(:by_free_space, decide_free_space(p, q, r^2, trees, walked))
end

# The error of the first simplification of decide_simplified for the radius r (0: none).
# Off: with the free-space search by boxes, the rounds cost more than they settle (on the
# decider benchmark of Bringmann, Künnemann and Nusser, 0.3% of the queries, for a fifth
# of the time); SIMPLIFY_DECISIONS turns them back on.
first_simplification(r::Float64) = (SIMPLIFY_DECISIONS && xp_use(:simplify)) ? r / 8.0 : 0.0

const SIMPLIFY_DECISIONS = false

# The vertices p[1], the ones whose squared distance to the last kept vertex exceeds w_sq,
# and p[end]; `nothing` as soon as more than `limit` (at least 2) would be kept.
function simplify_vertices(p::AbstractVector, w_sq::Float64, limit::Int)
    limit >= 2 || return nothing
    out = [p[1]]
    cur = p[1]
    for i in 2:(length(p)-1)
        fp_dist_sq(p[i], cur) > w_sq || continue
        cur = p[i]
        push!(out, cur)
        length(out) >= limit && return nothing  # with p[end], more than limit
    end
    push!(out, p[end])
    return out
end

# The decision of frechet_c_decide_exact on vertex vectors p and q, for the squared
# radius r_sq, without the input checks. The greedy walk answers many "yes" instances in
# O(n + m); the free space is searched only when it fails.
# `trees`: as for decide_simplified; `walked`: the greedy walks have been tried already.
function decide_free_space(
    p,
    q,
    r_sq::Float64,
    trees = LazyBoxTree,
    walked::Bool = false,
)::Bool
    !walked && greedy_vertex_walk(p, q, r_sq) && return true
    xp_add!(:searches)
    s = PointSpace(p, q)
    n, m = space_size(s)
    if xp_use(:box_search) && n - 1 > DECIDE_BLOCK && m - 1 > DECIDE_BLOCK
        (within(s, 1, 1, r_sq) && within(s, n, m, r_sq)) || return false
        tp, tq = tree_pair(p, q, trees)
        !walked &&
            greedy_ball_walk(p, q, tree_lens(tp), tree_lens(tq), sqrt(r_sq)) &&
            return true
        return decide_free_space_blocks(p, q, r_sq, SWEEP_CELLS, (tp, tq))
    end
    return decide_free_space(s, r_sq)
end

# The decision on a free-space source (see PointSpace): O(n m) free intervals.
function decide_free_space(s, r_sq::Float64)::Bool
    n, m = space_size(s)
    (within(s, 1, 1, r_sq) && within(s, n, m, r_sq)) || return false
    n == 1 && return all(j -> within(s, 1, j, r_sq), 1:m)
    m == 1 && return all(i -> within(s, i, 1, r_sq), 1:n)

    left = Vector{Tuple{Float64,Float64}}(undef, m - 1)
    decide_first_column!(left, s, r_sq)
    sw = FreeSweep(s, r_sq)
    band = 1:(m-1)  # the left edges that may be reachable
    open_row = true  # the bottom edges of the first row are reachable so far
    top = FREE_EMPTY
    for i in 1:(n-1)
        bottom = FREE_EMPTY
        if open_row
            # In bounds: i <= n - 1, so p[i + 1] exists.
            bottom = @inbounds free_q_on_p(s, 1, i, r_sq)
            open_row = bottom[2] == 1.0
        end
        top, any_reach, band = decide_column!(left, bottom, sw, i, band)
        any_reach || return false
    end
    return end_reached(left, band, top)
end

# Whether a monotone path through pairs of vertices stays within the radius, found
# greedily (to the closest of the next pairs). Such a path gives d_F(P, Q) <= r exactly:
# along a step the matched points move linearly, so their distance is convex and at
# most that of the two pairs at its ends. O(n + m) distances; false says nothing.
function greedy_vertex_walk(p, q, r_sq::Float64)::Bool
    xp_use(:vertex_walk) || return false
    n, m = length(p), length(q)
    i = j = 1
    fp_dist_sq(p[1], q[1]) <= r_sq || return false
    while (i < n) || (j < m)
        d_both = (i < n && j < m) ? fp_dist_sq(p[i+1], q[j+1]) : Inf
        d_p = i < n ? fp_dist_sq(p[i+1], q[j]) : Inf
        d_q = j < m ? fp_dist_sq(p[i], q[j+1]) : Inf
        d = min(d_both, d_p, d_q)
        d <= r_sq || return false
        if d == d_both
            i += 1
            j += 1
        elseif d == d_p
            i += 1
        else
            j += 1
        end
    end
    return true
end

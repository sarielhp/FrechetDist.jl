# The greedy walks through the free space (proving d_F <= r) and the far-vertex test
# (proving d_F > r) of frechet_c_decide_exact: by balls around pieces of the curves, from
# their prefix lengths, as the filters of Bringmann, Künnemann and Nusser ("Walking the
# dog fast in practice").

# A ball containing the piece p[a:b]: around its middle vertex, of radius the longer of
# the two arc lengths from it (lp: the prefix lengths of p).
function piece_ball(p, lp, a::Int, b::Int)
    m = (a + b + 1) >> 1
    # In bounds: a <= m <= b are vertices of p (every caller passes a piece of p).
    @inbounds x, y, c = lp[m] - lp[a], lp[b] - lp[m], p[m]
    # The arc lengths are not NaN, so the larger needs no NaN rule of max (slower).
    return c, ifelse(x > y, x, y)
end

# A ball containing what a walk step from vertex a to vertex b of p passes after the
# segment p[a]p[a+1] (which the free cell it starts in covers, being convex): the piece
# p[a+1:b], or p[a] when the step stays at a. Its center is the lower of the middle
# vertices of the piece (piece_ball takes the upper), as in the filters of Bringmann,
# Künnemann and Nusser: on their decider benchmark, the walks then settle every query
# that their greedy filter settles (with the upper middle, 24 of 795 characters queries
# went on to the search).
function step_ball(p, lp, a::Int, b::Int)
    # In bounds: a is a vertex of p (every caller passes a piece of p).
    a == b && return @inbounds(p[a]), 0.0
    m = (a + b + 1) >> 1
    # In bounds: a < m <= b are vertices of p.
    @inbounds x, y, c = lp[m] - lp[a+1], lp[b] - lp[m], p[m]
    return c, ifelse(x > y, x, y)
end

# Whether every point of one ball is within r of every point of the other.
function balls_within((cp, rp), (cq, rq), r::Float64)::Bool
    s = r - (rp + rq)
    return s >= 0.0 && fp_dist_sq(cp, cq) <= s * s
end

# A monotone walk from (1, 1) to (n, m) through pairs of vertices, by adaptive steps:
# from (i, j) to (i', j') when what the step passes is within r (by balls, step_ball),
# growing the steps on success and shrinking them on failure; at the smallest step, to
# the closest of the next vertex pairs within r, as in greedy_vertex_walk. Such a walk
# gives d_F(P, Q) <= r; false says nothing. Two walks, as in the filters of Bringmann,
# Künnemann and Nusser: the first advances one curve at a time (one_curve_walk), the
# second both curves at proportional rates (proportional_walk). Neither contains the
# other: a walk on one curve can run it to its end while the other waits, which the
# second avoids, and a walk on both cannot follow a matching that leaves the diagonal for
# long. lp and lq are the prefix lengths of the curves.
function greedy_ball_walk(p, q, lp, lq, r::Float64)::Bool
    one_curve_walk(p, q, lp, lq, r)[1] && return true
    return proportional_walk(p, q, lp, lq, r)
end

# The first walk of greedy_ball_walk: whether it reaches the end, and the pair where it
# stops otherwise (where the curves stop being close, for far_from).
function one_curve_walk(p, q, lp, lq, r::Float64)
    (xp_use(:ball_walk) && xp_use(:single_steps)) || return false, 1, 1
    return adaptive_walk(Val(false), (p, q), (lp, lq), r)
end

# The second walk of greedy_ball_walk.
function proportional_walk(p, q, lp, lq, r::Float64)::Bool
    xp_use(:ball_walk) || return false
    return adaptive_walk(Val(true), (p, q), (lp, lq), r)[1]
end

# A walk of greedy_ball_walk, by steps that grow by half on success and halve on failure,
# down to steps between vertices (inner_vertex_step); once one curve is at its end, by
# steps on the other within r of its last vertex (end_step). As the filters
# adaptiveGreedy (`both` false: one curve at a time) and adaptiveSimultaneousGreedy
# (`both` true: both curves, at rates proportional to what remains of them) of Bringmann,
# Künnemann and Nusser. Returns whether it reaches the end, and the pair where it stops
# otherwise. The steps are inlined: a loop calling a function for its steps (the next
# pair, or none) took a fifth more time on their decider benchmark, where the walks run
# on most decisions.
function adaptive_walk(::Val{both}, (p, q), (lp, lq), r::Float64) where {both}
    n, m = length(p), length(q)
    r_sq, r_in = r * r, walk_radius(lp, lq, r)
    i, j, step = 1, 1, max(n, m)
    # In bounds: the walk keeps 1 <= i <= n and 1 <= j <= m, and its targets within them.
    @inbounds while i < n || j < m
        if i == n
            j, step = end_step(p[n], (q, lq), j, step, r_in)
        elseif j == m
            i, step = end_step(q[m], (p, lp), i, step, r_in)
        elseif step == 1
            i2, j2 = inner_vertex_step(p, q, i, j, r_sq)
            i2 == 0 && return false, i, j
            i, j, step = i2, j2, 2
        elseif both
            i, j, step = both_step((p, q), (lp, lq), (i, j), step, r_in)
        else
            i, j, step = single_step((p, q), (lp, lq), (i, j), step, r_in)
        end
        step == 0 && return false, i, j
    end
    return true, n, m
end

# A step of adaptive_walk on p from vertex i < n, once q is at its end (x its last
# vertex), of `step` vertices: within r_in of x (near_step), the next (i, step), the step
# grown; otherwise the step halved, and 0 when it was 1 (the walk stops).
@inline function end_step(x, (p, lp), i::Int, step::Int, r_in::Float64)
    i2 = min(i + step, length(p))
    near_step(x, (p, lp), i, i2, r_in) && return i2, cld(3 * step, 2)
    return i, step >> 1
end

# A step of the walk of adaptive_walk on both curves from (i, j), i < n and j < m, of
# `step` > 1 vertices: the next (i, j, step). On both curves, if their pieces are within
# r of each other (by their balls); otherwise, for steps of at most SINGLE_STEP_MAX
# vertices, on one curve (p first), if its piece is within r of the vertex of the other.
# The steps grow on success and halve otherwise.
@inline function both_step((p, q), (lp, lq), (i, j), step::Int, r_in::Float64)
    i2, j2 = ball_step_target(length(p), length(q), i, j, step)
    balls_within(step_ball(p, lp, i, i2), step_ball(q, lq, j, j2), r_in) &&
        return i2, j2, cld(3 * step, 2)
    (step <= SINGLE_STEP_MAX && xp_use(:single_steps)) || return i, j, step >> 1
    j3 = min(j + step, length(q))
    # In bounds: i < n and j < m.
    @inbounds near_step(q[j], (p, lp), i, i2, r_in) && return i2, j, cld(3 * step, 2)
    @inbounds near_step(p[i], (q, lq), j, j3, r_in) && return i, j3, cld(3 * step, 2)
    return i, j, step >> 1
end

# A step of adaptive_walk on one curve from (i, j), i < n and j < m, of `step` > 1
# vertices: the next (i, j, step). On one curve, if its piece is within r of the vertex
# of the other (by balls). When both can step, the one ending at the closer pair, and the
# steps grow; when one only, it, and they stay; when none, they halve.
@inline function single_step((p, q), (lp, lq), (i, j), step::Int, r_in::Float64)
    n, m = length(p), length(q)
    i2, j2 = min(i + step, n), min(j + step, m)
    # In bounds: i < n and j < m, and i2 <= n, j2 <= m.
    @inbounds pi, qj = p[i], q[j]
    on_p = near_step(qj, (p, lp), i, i2, r_in)
    on_q = near_step(pi, (q, lq), j, j2, r_in)
    if on_p && on_q
        # In bounds: as above (read only here: far ahead for long steps).
        @inbounds fp_dist_sq(p[i2], qj) <= fp_dist_sq(pi, q[j2]) &&
                  return i2, j, cld(3 * step, 2)
        return i, j2, cld(3 * step, 2)
    end
    on_p && return i2, j, step
    on_q && return i, j2, step
    return i, j, step >> 1
end

# Whether the ball of a step from vertex a to vertex b > a of p (step_ball) is within
# r_in of the point x: balls_within((x, 0.0), step_ball(p, lp, a, b), r_in).
@inline function near_step(x, (p, lp), a::Int, b::Int, r_in::Float64)::Bool
    m = (a + b + 1) >> 1
    # In bounds: a < m <= b are vertices of p.
    @inbounds d1, d2, c = lp[m] - lp[a+1], lp[b] - lp[m], p[m]
    s = r_in - ifelse(d1 > d2, d1, d2)
    return s >= 0.0 && fp_dist_sq(x, c) <= s * s
end

# vertex_step from (i, j) with i < n and j < m.
@inline function inner_vertex_step(p, q, i::Int, j::Int, r_sq::Float64)
    # In bounds: i < n and j < m.
    @inbounds pi, qj, pn, qn = p[i], q[j], p[i+1], q[j+1]
    d_both, d_p, d_q = fp_dist_sq(pn, qn), fp_dist_sq(pn, qj), fp_dist_sq(pi, qn)
    (d_both <= d_p && d_both <= d_q) && return d_both <= r_sq ? (i + 1, j + 1) : (0, 0)
    d_p <= d_q && return d_p <= r_sq ? (i + 1, j) : (0, 0)
    return d_q <= r_sq ? (i, j + 1) : (0, 0)
end

# The radius of the ball tests of the walks: r less margins that cover the rounding of
# the arc lengths.
walk_radius(lp, lq, r::Float64) = r * (1.0 - 1.0e-9) - 1.0e-11 * (lp[end] + lq[end])

# The single steps of the first walk: only of at most this many vertices, so that it
# does not run one curve far ahead of the other.
const SINGLE_STEP_MAX = 4

# The target of a step of `step` vertices from (i, j): on the curve that is not done,
# or on both, at rates proportional to what remains of them.
function ball_step_target(n::Int, m::Int, i::Int, j::Int, step::Int)
    i == n && return n, min(j + step, m)
    j == m && return min(i + step, n), m
    return min(i + step, n), min(j + max(1, step * (m - j) ÷ (n - i)), m)
end

# The closest of the next vertex pairs from (i, j), if within the radius; (0, 0)
# otherwise.
@inline function vertex_step(p, q, i::Int, j::Int, r_sq::Float64)
    n, m = length(p), length(q)
    # In bounds: the walks keep 1 <= i <= n and 1 <= j <= m; p[i + 1] is read only when
    # i < n, q[j + 1] only when j < m.
    @inbounds d_both = (i < n && j < m) ? fp_dist_sq(p[i+1], q[j+1]) : Inf
    @inbounds d_p = i < n ? fp_dist_sq(p[i+1], q[j]) : Inf
    @inbounds d_q = j < m ? fp_dist_sq(p[i], q[j+1]) : Inf
    # The distances are not NaN: the closest by comparisons (min has a NaN rule, slower),
    # ties to the step on both curves, then to the step on p.
    (d_both <= d_p && d_both <= d_q) && return d_both <= r_sq ? (i + 1, j + 1) : (0, 0)
    d_p <= d_q && return d_p <= r_sq ? (i + 1, j) : (0, 0)
    return d_q <= r_sq ? (i, j + 1) : (0, 0)
end

# Whether some point of the curve q (lq: its prefix lengths) is within the radius of x:
# q is walked by pieces, skipping those whose ball (piece_ball) is farther than the
# radius, the pieces doubling after a skip and halving otherwise, as in
# isPointTooFarFromCurve of Bringmann, Künnemann and Nusser; single segments are decided
# by their free interval, as the sweep does. `radii`: the squared radius, and the radius
# with a margin for the ball tests (near_radii).
function near_curve(x, q, lq, (r_sq, r_out)::NTuple{2,Float64})::Bool
    m = length(q)
    # First the ends of q, as isPointTooFarFromCurve does: far_from probes the vertices of
    # p from where a walk stopped to the end of p, and many are near an end of q (on the
    # decider benchmark, the decisions that far_from settles took a sixth less time).
    # In bounds: q is not empty.
    @inbounds (fp_dist_sq(x, q[1]) <= r_sq || fp_dist_sq(x, q[m]) <= r_sq) && return true
    k, step = 1, 1
    while k < m
        step = min(step, m - k)
        c, rad = piece_ball(q, lq, k, k + step)
        s = r_out + rad
        h = fp_dist_sq(x, c)
        h <= r_sq && return true  # c is a vertex of q
        if h > s * s
            k += step
            step *= 2
        elseif step > 1
            step >>= 1
        else
            !free_is_empty(free_interval(x, q[k], q[k+1], r_sq)) && return true
            k += 1
            step = 2
        end
    end
    return false
end

# The radii of near_curve for the squared radius r_sq: the margin on the radius of the
# ball tests covers the rounding of the arc lengths (lq: the prefix lengths of the
# curve), far above that of free_interval. Once per far_from, not per vertex: the square
# root is slow.
near_radii(lq, r_sq::Float64) = (r_sq, sqrt(r_sq) * (1.0 + 1.0e-9) + 1.0e-11 * lq[end])

# Whether some vertex of p from i0 on, at offsets growing by a factor 1.5 (from where a
# walk stopped, as the filter `negative` of Bringmann, Künnemann and Nusser), has no point
# of q within the radius; then d_F(P, Q) > r. lq: the prefix lengths of q.
function far_from(p, q, lq, i0::Int, r_sq::Float64)::Bool
    xp_use(:far_vertex) || return false
    radii = near_radii(lq, r_sq)
    step = 1
    while i0 + step - 1 <= length(p)
        near_curve(p[i0+step-1], q, lq, radii) || return true
        step = cld(3 * step, 2)
    end
    return false
end

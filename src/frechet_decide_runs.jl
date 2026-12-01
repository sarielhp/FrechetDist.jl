# The free runs of the sides of the boxes of the free-space search
# (frechet_decide_blocks.jl): the free intervals of a point against the segments of a
# curve, scanned by the balls of its pieces, and their reduction to one run (or more);
# and the scans of the segment across a box (line_across).

# The squared distance from a + t (b - a) to c; NaN for points without coordinates
# (virtual points), for which line_free then computes the free intervals.
point_dist_sq(_, _, ::Float64, _)::Float64 = NaN

@inline function point_dist_sq(a::AbstractVector, b, t::Float64, c)::Float64
    xp_add!(:distances)
    h = 0.0
    @inbounds for k in eachindex(a)
        g = (a[k] - c[k]) + t * (b[k] - a[k])
        h += g * g
    end
    return h
end

const EXIT_ALL, EXIT_LINE, EXIT_UNKNOWN = 1, 2, 3
const NO_SPLIT = (0, 0)


@inline in_interval(x::Float64, iv::Tuple{Float64,Float64}) = iv[1] <= x <= iv[2]

# The free part of the segments ks of the curve x (prefix lengths lens) for the point c,
# when it is one run of consecutive segments: (k0, k1, e0, e1), its first and last
# segments and their free intervals (`iv(k)`); k0 = 0 when it is empty, -1 when it is not
# one run. Inside the run the free intervals are (0, 1) (both ends of the segment are
# free). Runs of segments are skipped by the balls of their pieces (piece_ball), as the
# search of Bringmann, Künnemann and Nusser skips them: with steps that double while the
# ball shows the piece empty (outside the run) or within the radius (inside it), and
# halve when it does not, down to one segment, whose free interval is computed then. The
# margins (scan_radii) are far above the rounding of free_interval and of the prefix
# lengths, so the skipped segments are those it computes as empty or as (0, 1).
function free_run(src, ks::UnitRange{Int}, r::Float64, iv::F) where {F}
    st, stop = free_run_from(RUN_START, src, ks, r, iv)
    return stop == 0 ? finish_run(st, last(ks)) : RUN_INVALID
end

const RUN_START = (0, 0, FREE_EMPTY, FREE_EMPTY)

# The state of free_run after the segments ks, from the state st, and 0; or the state
# before the segment k that makes the free part more than one run, and k.
# The squared distance h from the point to the vertex x[k] is carried from one step to
# the next when known (h >= 0): a segment decided inside the run costs one distance
# (side_interval). Before any run, the scan starts as inside one when the point is within
# the radius of its first vertex (with the margin of side_interval), as that of
# Bringmann, Künnemann and Nusser does: a side free from its start costs no free interval.
# One loop for each part of the scan, before the run (scan_to_run), in it (scan_run) and
# after it (scan_past_run), with the tests of that part only: a tenth faster than one
# loop for all. A scan is at (k, step, h): the next segment, the step and h.
function free_run_from(st, src, ks::UnitRange{Int}, r::Float64, iv::F) where {F}
    sc = (src, last(ks), scan_radii(src[3], r), r, iv)
    at = (first(ks), 1, start_dist_sq(st, src, ks))
    st, at = scan_to_run(st, sc, at)
    st, at, broken = scan_run(st, sc, at)
    broken && return st, at[1]
    return st, scan_past_run(sc, at)
end

# The scan of free_run_from before the run: inside one when the point is within the
# radius of x[k]. Returns the state and where the scan is once a run starts (or at the
# end).
@inline function scan_to_run(st, (src, kend, rs, r, iv), (k, step, h))
    lim = r * r * (1.0 - 1.0e-9)
    while st[1] == 0 && k <= kend
        inside = 0.0 <= h <= lim
        step = min(step, kend + 1 - k)
        skip, hm = piece_skips(src, (k, step), rs, (inside, h))
        if skip
            inside && (st = (k, 0, (0.0, 1.0), (0.0, 1.0)))
            k, h, step = k + step, step == 1 ? hm : -1.0, 2step
        elseif step > 1
            step >>= 1
        else
            e, h = inside ? side_interval(src, k, (h, hm), r, iv) : (counted(iv, k), hm)
            free_is_empty(e) || (st = (k, 0, e, e))
            k, step = k + 1, 2
        end
    end
    return st, (k, step, h)
end

# The scan of free_run_from in the run, until it ends (or at the end). Returns the state,
# where the scan is, and whether the segment there breaks the run (run_step: the state
# is then the one before it).
@inline function scan_run(st, (src, kend, rs, r, iv), (k, step, h))
    while st[2] == 0 && k <= kend
        step = min(step, kend + 1 - k)
        skip, hm = piece_skips(src, (k, step), rs, (true, h))
        if skip
            st = (st[1], 0, st[3], (0.0, 1.0))
            k, h, step = k + step, step == 1 ? hm : -1.0, 2step
        elseif step > 1
            step >>= 1
        else
            e, h = side_interval(src, k, (h, hm), r, iv)
            next = run_step(st, k, e)
            next[1] < 0 && return st, (k, step, h), true
            st, k, step = next, k + 1, 2
        end
    end
    return st, (k, step, h), false
end

# The scan of free_run_from after the run: the first nonempty segment, which starts a
# second run, or 0.
@inline function scan_past_run((src, kend, rs, _, iv), (k, step, h))::Int
    while k <= kend
        step = min(step, kend + 1 - k)
        skip, hm = piece_skips(src, (k, step), rs, (false, h))
        if skip
            k, h, step = k + step, step == 1 ? hm : -1.0, 2step
        elseif step > 1
            step >>= 1
        else
            free_is_empty(counted(iv, k)) || return k
            k, h, step = k + 1, hm, 2
        end
    end
    return 0
end

# The squared distance from the point to the first vertex of a scan from the state st
# before any run (where the run may start); -1 (unknown) otherwise.
function start_dist_sq(st, (c, x, _), ks::UnitRange{Int})::Float64
    (st[1] == 0 && !isempty(ks) && xp_use(:arc_skip)) || return -1.0
    # In bounds: ks is not empty, segments of x.
    return fp_dist_sq(c, @inbounds x[first(ks)])
end

# The radii of the ball tests of a scan: inside the run (the ball within r_in: (0, 1)) and
# outside (farther than r_out: empty); their margins, 1e-9 of r and 1e-11 of the length of
# the curve, cover the rounding of free_interval and of the prefix lengths lens.
function scan_radii(lens, r::Float64)
    # In bounds: lens is not empty.
    margin = 1.0e-11 * @inbounds lens[end]
    return r * (1.0 - 1.0e-9) - margin, r * (1.0 + 1.0e-9) + margin
end

# Whether the segments k:(k + step - 1) are skipped (piece_ball of their vertices: within
# r_in of c inside the run, farther than r_out outside), and the squared distance from c
# to the center of the ball, x[k + 1] when step = 1. One segment outside is also skipped
# when it is farther than r_out from x[k] (h, its squared distance, when known).
@inline function piece_skips((c, x, lens), (k, step), (r_in, r_out), (inside, h))
    xp_use(:arc_skip) || return false, -1.0
    # In bounds: k + step - 1 is a segment of x.
    mc, rad = @inbounds piece_ball(x, lens, k, k + step)
    hm = fp_dist_sq(c, mc)
    if inside
        s = r_in - rad
        return s > 0.0 && hm <= s * s, hm
    end
    s = r_out + rad
    return hm > s * s || (step == 1 && h > s * s), hm
end

# The free interval of segment k of a side, iv(k), inside a free run: (0, 1) when both
# ends of the segment are within the radius of the point (the disk is convex), which two
# distances show (with a margin far above the rounding of free_interval, which gives
# (0, 1) then), as in the search of Bringmann, Künnemann and Nusser; computed otherwise.
# (h, h1) are the squared distances from the point to x[k] and x[k + 1], when known
# (>= 0); returns the interval and h1.
function side_interval((c, x, _), k::Int, (h, h1), r::Float64, iv::F) where {F}
    lim = r * r * (1.0 - 1.0e-9)
    # In bounds: k is a segment of x.
    h < 0.0 && (h = fp_dist_sq(c, @inbounds x[k]))
    h1 < 0.0 && (h1 = fp_dist_sq(c, @inbounds x[k+1]))
    (h1 <= lim && h <= lim) && return (0.0, 1.0), h1
    return counted(iv, k), h1
end

# iv(k), counted as a free interval of a box side.
counted(iv::F, k::Int) where {F} = (xp_add!(:boundary_intervals); iv(k))

# The result of free_run from its final state (kend: the last segment).
finish_run((k0, k1, e0, e1), kend::Int) = (k0, (k0 > 0 && k1 == 0) ? kend : k1, e0, e1)

# The state of free_run, (k0, k1, e0, e1), after segment k, of free interval e: k1 is set
# when the run ends, and k0 = -1 when a second run starts or the run breaks at a vertex.
@inline function run_step((k0, k1, e0, e1), k::Int, e::Tuple{Float64,Float64})
    free_is_empty(e) && return (k0, (k0 != 0 && k1 == 0) ? k - 1 : k1, e0, e1)
    k1 != 0 && return (-1, 0, e0, e1)
    k0 == 0 && return (k, 0, e, e)
    e1[2] < 1.0 && return (-1, 0, e0, e1)
    return (k0, 0, e0, e)
end

# The exit of one edge of a box from its free run (free_run): EXIT_ALL when all of its
# free part is reachable (or it has none), EXIT_LINE when it is if the segment across
# the box from the start of the run is free, EXIT_UNKNOWN otherwise. `corner` is the
# reachable part of the entry edge that ends at the first point of the edge (the left
# edge of the top-left cell, for the top edge); `entry[k]` that of the opposite edge of
# segment k.
function edge_exit((k0, _, e0, _), ks::UnitRange{Int}, corner, entry)
    k0 < 0 && return EXIT_UNKNOWN
    k0 == 0 && return EXIT_ALL
    x = e0[1]
    if k0 == first(ks) && x == 0.0 && !free_is_empty(corner) && corner[2] == 1.0
        return EXIT_ALL
    end
    en = entry[k0]
    (!free_is_empty(en) && in_interval(x, en)) && return EXIT_LINE
    return EXIT_UNKNOWN
end

# Writes the exits of one side, e[ks]: its free run (k0, k1, e0, e1; k0 = 0 when empty),
# all of it reachable, in place of the edges there, which are empty outside `old` (so
# only the edges of the run, and those of old outside it, are written). Returns the
# edges that may then be nonempty: those of the run.
function write_run!(e, ks::UnitRange{Int}, (k0, k1, e0, e1), old::UnitRange{Int})
    old = edge_clip(old, ks)
    if k0 == 0
        empty_edges!(e, old)
        return NO_EDGES
    end
    empty_edges!(e, first(old):min(last(old), k0-1))
    empty_edges!(e, max(first(old), k1+1):last(old))
    # In bounds: the run k0:k1 lies in ks, edges of e.
    @inbounds for k in (k0+1):(k1-1)
        e[k] = (0.0, 1.0)
    end
    @inbounds e[k1] = e1
    @inbounds e[k0] = e0
    return k0:k1
end

# Empties the edges e[ks].
function empty_edges!(e, ks::UnitRange{Int})
    # In bounds: ks are edges of e.
    @inbounds for k in ks
        e[k] = FREE_EMPTY
    end
    return nothing
end

# The first vertex of the other curve where the segment across the box at the point t of
# segment k of its side is not free (0 if it is free). Its last vertex, the point of the
# side, is not checked: t is in the free interval of the side on segment k (the start of
# its run, or an entry inside it), as the cells compute it.
function line_across(t::Float64, k::Int, (x, yl, js, radii))::Int
    # In bounds: k is a segment of x.
    return @inbounds line_free((x[k], x[k+1], t), yl, (first(js)+1):last(js), radii)
end

# The first of the vertices y[js] farther than the radius from the point a + t (b - a), 0
# if none (ly: the prefix lengths of y): decided by its squared distance to each, with a
# margin far above its rounding (1e-9 of r^2, 1e-12 of |b - a|^2), and otherwise (or for
# virtual points: point_dist_sq) by the free interval of the vertex on the segment, as
# the cells compute it. Runs of vertices are skipped by the balls of their pieces
# (piece_ball), with steps that double while the ball is within the radius and halve when
# it is not, as in free_run (with the margins 1e-9 of r and 1e-11 of the length of y).
# The radius is given squared and not, as (r_sq, r).
function line_free(
    (a, b, t),
    (y, ly),
    js::UnitRange{Int},
    (r_sq, r)::NTuple{2,Float64},
)::Int
    dd = fp_dist_sq(a, b)
    tol = 1.0e-9 * r_sq + 1.0e-12 * dd
    # The balls must lie within sqrt(r^2 - tol); r - tol / r is at most that, and needs no
    # square root (none is skipped when the margin exceeds r^2, for a segment ab far
    # longer than r, nor when r = 0). In bounds: ly is not empty.
    r_in = (r - tol / r) * (1.0 - 1.0e-9) - 1.0e-11 * @inbounds ly[end]
    j, jend = first(js), last(js)
    step = 1
    while j <= jend
        step = min(step, jend + 1 - j)
        # In bounds: j + step - 1 <= jend, vertices of y.
        mc, rad = @inbounds piece_ball(y, ly, j, j + step - 1)
        h = point_dist_sq(a, b, t, mc)
        s = r_in - rad
        if s > 0.0 && h <= s * s
            j, step = j + step, 2step
        elseif step > 1
            step >>= 1
        else
            # In bounds: j <= jend, a vertex of y.
            line_point_free((a, b, t), @inbounds(y[j]), h, (r_sq, tol)) || return j
            j, step = j + 1, 2
        end
    end
    return 0
end

# Whether the point a + t (b - a), at squared distance h from the vertex c, is within the
# radius of c: by h, with the margin tol, and otherwise (or when h is NaN: virtual
# points) by the free interval of c on the segment ab, as the cells compute it.
function line_point_free((a, b, t), c, h::Float64, (r_sq, tol))::Bool
    h <= r_sq - tol && return true
    h > r_sq + tol && return false
    xp_add!(:boundary_intervals)
    return in_interval(t, free_interval(c, a, b, r_sq))
end

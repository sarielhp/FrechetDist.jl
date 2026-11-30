# The free-space decision of frechet_decide.jl, by a recursive decomposition of the
# diagram into boxes. A box is a range of cells (segments of P) by a range of rows
# (segments of Q):
#
# - a box that nothing enters is skipped (its exits are as empty as its entries);
# - a box whose two curve pieces are within r of each other (every point of one within r
#   of every point of the other, by their bounding boxes, or their sausages in
#   frechet_decide_sausage.jl) is free, and what is reachable on its top and right edges
#   follows from where it is entered (the free space of the box is convex);
# - an exit side of a box (its top or right edges) whose free part is one run, all of it
#   reachable from where the box is entered, is decided by the side alone (side_exit, the
#   pruning rules of Bringmann, Künnemann and Nusser);
# - a box of at most SWEEP_CELLS cells is swept cell by cell, as in decide_column!;
# - otherwise it is split in two: where the scan of a side found an obstruction (where a
#   run of its free intervals ends), or else across its longer side (or the side whose
#   exits alone are needed, see cuts_columns), at a node of the tree.
#
# (A box that is entered has a free point on its boundary, so it is never empty: there is
# no test for boxes whose pieces are apart.) Free boxes take time proportional to their
# perimeter, so large uniform parts of the free space cost little. The ranges are those
# of a segment tree over the segments of each curve, whose nodes describe their pieces.
#
# The test has a relative margin of 1e-9, so a box is free only when the cell by cell
# computation would give every free interval (0, 1) as well: the answers are those of
# decide_free_space(::PointSpace, r_sq).
#
# Throughout, `left[j]` holds the reachable part of the left edge of the first
# unprocessed cell of row j, and `bot[i]` that of the bottom edge of the first
# unprocessed cell of column i. Processing a box replaces its left and bottom edges by
# its right and top edges, so the two halves of a split box are processed in order (left
# then right, or bottom then top) on the same two arrays.

"""The number of segments of the bottom nodes of the trees (BoxTree, LazyBoxTree), and the
number of segments of a curve at or below which the free space is decided by the plain
sweep, without the box search."""
const DECIDE_BLOCK = 8

"""The largest boxes (in cells) of the free-space decision that are swept cell by cell. Small
leaves (6 cells) make the search on the OV set of the benchmark of Conradi, van der Hoog
and Rotenberg, whose free space is broken into many small parts, visit 2.44 million boxes
instead of 0.31 million (1.8 times slower), and gain at most a few percent elsewhere."""
const SWEEP_CELLS = 64

# A segment tree over the segments 1:ncell of a curve: its N bottom nodes (N a power of
# two) are the runs of DECIDE_BLOCK consecutive segments, node 1 is all of them, the
# children of node v are 2v and 2v + 1, and its parent v >> 1 (so the tree needs no
# pointers). Column v of
# box is the bounding box of the piece of the curve of the range of node v, in one block:
# its d smallest coordinates, then its d largest (Inf and -Inf past ncell).
# lens[k] is the length of the curve up to vertex k. All of it is computed when the tree is
# built; LazyBoxTree (frechet_decide_lazy_tree.jl) computes the same boxes on first use.
# Readers call node_box!(t, v) before reading column v, and tree_lens(t) for lens.
struct BoxTree <: AbstractBoxTree
    box::Matrix{Float64}  # 2d x 2N
    N::Int
    ncell::Int
    lens::Vector{Float64}
end

# The dimension of the points of p: a compile-time constant for static points, so that
# the loops over coordinates unroll.
box_dim(p::AbstractVector{<:StaticVector{D}}) where {D} = D
box_dim(p) = length(p[1])

function BoxTree(p)
    d = box_dim(p)
    ncell = length(p) - 1
    N = nextpow(2, max(cld(ncell, DECIDE_BLOCK), 1))
    box = Matrix{Float64}(undef, 2d, 2N)
    t = BoxTree(box, N, ncell, zeros(ncell + 1))
    for w in N:(2N-1)
        scan_box!(box, p, node_range(t, w), w)
    end
    for v in (N-1):-1:1
        union_box!(box, v, d)
    end
    lens = t.lens
    for c in 1:ncell
        lens[c+1] = lens[c] + fp_dist(p[c], p[c+1])
    end
    return t
end

# Column w of box: the bounding box of the vertices of the segments rng of p, by one pass
# over them (Inf and -Inf when rng is empty). For static points the box is kept in two
# points.
function scan_box!(
    box::Matrix{Float64},
    p::AbstractVector{<:StaticVector{D}},
    rng::UnitRange{Int},
    w::Int,
) where {D}
    if isempty(rng)
        lo, hi = fill(Inf, p[1]), fill(-Inf, p[1])
    else
        # In bounds: the vertices of the segments rng are within p.
        lo = hi = @inbounds p[first(rng)]
        @inbounds for c in (first(rng)+1):(last(rng)+1)
            x = p[c]
            lo = box_min.(lo, x)
            hi = box_max.(hi, x)
        end
    end
    # In bounds: w is a column of box, which has 2D rows.
    @inbounds for k in 1:D
        box[k, w], box[D+k, w] = lo[k], hi[k]
    end
    return nothing
end

function scan_box!(box::Matrix{Float64}, p, rng::UnitRange{Int}, w::Int)
    d = box_dim(p)
    verts = isempty(rng) ? (1:0) : (first(rng):(last(rng)+1))
    # In bounds: the vertices of the segments rng are within p, and w is a column of box.
    @inbounds for k in 1:d
        lo, hi = Inf, -Inf
        for c in verts
            x = p[c][k]
            lo = box_min(lo, x)
            hi = box_max(hi, x)
        end
        box[k, w], box[d+k, w] = lo, hi
    end
    return nothing
end

# The box of node v from those of its children (d: the dimension).
@inline function union_box!(box::Matrix{Float64}, v::Int, d::Int)
    # In bounds: v has children, so 2v + 1 is a column of box.
    @inbounds for k in 1:d
        box[k, v] = box_min(box[k, 2v], box[k, 2v+1])
        box[d+k, v] = box_max(box[d+k, 2v], box[d+k, 2v+1])
    end
    return nothing
end

node_box!(::BoxTree, ::Int) = nothing

# min and max of finite coordinates (the curves are checked), without the NaN and signed
# zero handling of Base.min and Base.max.
box_min(a::T, b::T) where {T<:Real} = ifelse(b < a, b, a)
box_max(a::T, b::T) where {T<:Real} = ifelse(b > a, b, a)
tree_lens(t::BoxTree) = t.lens
tree_kind(::BoxTree) = BoxTree

# The trees of p and q: given, or built.
tree_pair(p, q, trees::Tuple) = trees
tree_pair(p, q, ::Type{T}) where {T<:PieceTree} = (T(p), T(q))

# The number of cells a node of depth-index v spans (before clipping at the end).
node_size(t::PieceTree, v::Int) = (t.N >> (63 - leading_zeros(v))) * DECIDE_BLOCK

# Whether v is a bottom node (it has no children).
is_bottom(t::PieceTree, v::Int) = v >= t.N

# The cells of node v (possibly empty, past the end of the curve).
function node_range(t::PieceTree, v::Int)::UnitRange{Int}
    h = 63 - leading_zeros(v)  # the depth of v
    size = (t.N >> h) * DECIDE_BLOCK
    first = (v - (1 << h)) * size + 1
    return first:min(first+size-1, t.ncell)
end

# One exit side of a full box, e[r]: its right edges (in `left`) or its top edges (in
# `bot`), which hold the entries through the opposite side on input. Entered through
# the adjacent side (`across`), all of it is reachable; otherwise it is reachable from
# its first entry on (entered from the left at row j, the right edges from j up).
# Returns the edges that may be nonempty.
function full_side!(e, r::UnitRange{Int}, across::Bool)::UnitRange{Int}
    if across
        fill!(view(e, r), (0.0, 1.0))
        return r
    end
    k = findfirst(t -> !free_is_empty(e[t]), r)
    k === nothing && return NO_EDGES
    t0 = r[k]
    lo = e[t0][1]
    for t in r
        e[t] = t < t0 ? FREE_EMPTY : (t == t0 ? (lo, 1.0) : (0.0, 1.0))
    end
    return t0:last(r)
end

# A full box: the reachable parts of its right edges (left[rows]) and top edges
# (bot[cols]) from where it is entered. Returns the edges of the top and right sides
# that may be nonempty.
function full_box!(left, bot, rows::UnitRange{Int}, cols::UnitRange{Int})
    from_left = any(j -> !free_is_empty(left[j]), rows)
    from_below = any(i -> !free_is_empty(bot[i]), cols)
    right = full_side!(left, rows, from_below)
    return full_side!(bot, cols, from_left), right
end

# The cells (i, rows) one by one, as in decide_column!: `left` holds their left edges
# and receives their right edges; returns the top edge of the last one.
function column_cells!(left, bottom, sw::FreeSweep, i::Int, rows::UnitRange{Int})
    # In bounds: rows lies in 1:(m - 1) (the edges of `left`) and i in 1:(n - 1), so the
    # vertices i, i + 1, j and j + 1 exist.
    @inbounds for j in rows
        l = left[j]
        if free_is_empty(l) && free_is_empty(bottom)
            continue  # nothing enters this cell, so nothing leaves it
        end
        xp_add!(:cells)
        left[j], bottom = cell_exits(sw, i, j, l, bottom)
    end
    return bottom
end

# The reachable bottom edges of the first row: reachable from the start, and on to the
# next edge only through its end.
function first_row_bottoms(s, n::Int, r_sq)
    row = fill(FREE_EMPTY, n - 1)
    for i in 1:(n-1)
        # In bounds: i <= n - 1, so p[i + 1] exists.
        row[i] = @inbounds free_q_on_p(s, 1, i, r_sq)
        row[i][2] == 1.0 || break
    end
    return row
end

# The state of a search: its edges, along the segments of Q (`left`) and of P (`bot`),
# and the exits of the last cell that hold its reachable part (`corner`, set by
# box_exits!). One per task, reused from search to search, as the C++ code of Bringmann,
# Künnemann and Nusser reuses its vectors: no allocation (so no garbage collection), and
# the memory of the last search, likely still in cache. A search runs to its end without
# yielding, so the task's searches never overlap.
mutable struct SearchState
    left::Vector{NTuple{2,Float64}}
    bot::Vector{NTuple{2,Float64}}
    corner::Int
end

SearchState() = SearchState(NTuple{2,Float64}[], NTuple{2,Float64}[], 0)

# The recursive decomposition of one decision. Boxes of at most `leaf` cells are swept
# cell by cell.
struct BoxSweep{S,TP,TQ}
    sweep::FreeSweep{S}
    tp::TP
    tq::TQ
    leaf::Int
    n::Int  # the vertices of P
    m::Int  # the vertices of Q
    state::SearchState  # the edges, and the exits of the last cell (see SearchState)
    lp::Vector{Float64}  # the prefix lengths of P
    lq::Vector{Float64}  # and of Q
    r::Float64  # the radius
end

# The exits of a box: its top edges (in `bot`) and its right edges (in `left`).
# NEED_EITHER: one of the two suffices (the box of the last cell, whose top-right corner
# is the end of the diagram).
const NEED_TOP, NEED_RIGHT, NEED_EITHER = 1, 2, 4

# The free run of a side (see free_run), and that of a side not computed yet.
const Run = Tuple{Int,Int,Tuple{Float64,Float64},Tuple{Float64,Float64}}
const RUN_UNKNOWN = (-2, 0, FREE_EMPTY, FREE_EMPTY)
const RUN_INVALID = (-1, 0, FREE_EMPTY, FREE_EMPTY)

# What is known of a side: the free run of its segments up to `to` (as free_run gives it,
# so one run or none), and `to`; SCAN_NONE when nothing is.
const Scan = Tuple{Run,Int}
const SCAN_NONE = (RUN_UNKNOWN, 0)

# What a box passes to a part: the exits the part must give (NEED_TOP, NEED_RIGHT); what
# it knows of its top and right sides (Scan); the nodes of its box test; and where its
# entries may be: every bottom entry outside the columns `bot_in` is empty (FREE_EMPTY),
# and every left entry outside the rows `left_in` (edge ranges).
struct Part
    need::Int
    top::Scan
    right::Scan
    tested::Tuple{Int,Int}
    bot_in::UnitRange{Int}
    left_in::UnitRange{Int}
end

# An edge range: a range of the edges of bot or left outside which every edge is
# FREE_EMPTY, as box_exits! and Part give them. Edge ranges bound the scans for the first entries of a box and the
# writes of its exits, as the lists of intervals of the search of Bringmann, Künnemann
# and Nusser bound theirs: a box then takes time for the parts of its sides that are
# reached, not for all of them.
const NO_EDGES = 1:0

# The smallest range containing the ranges a and b (each possibly empty).
function edge_hull(a::UnitRange{Int}, b::UnitRange{Int})::UnitRange{Int}
    isempty(a) && return b
    isempty(b) && return a
    return min(first(a), first(b)):max(last(a), last(b))
end

# The part of the range a in ks (empty when they do not meet).
edge_clip(a::UnitRange{Int}, ks::UnitRange{Int})::UnitRange{Int} =
    max(first(a), first(ks)):min(last(a), last(ks))

# The exits that someone reads: no one reads the right edges of a box on the right side of
# the diagram, nor the top edges of one on its top side, except for the last cell, where
# either tells whether the end is reached.
function box_need(bs::BoxSweep, cols::UnitRange{Int}, rows::UnitRange{Int})::Int
    at_right, at_top = last(cols) == bs.n - 1, last(rows) == bs.m - 1
    (at_right && at_top) && return NEED_TOP | NEED_RIGHT | NEED_EITHER
    at_right && return NEED_TOP
    at_top && return NEED_RIGHT
    return NEED_TOP | NEED_RIGHT
end

# Box (cols, rows), entered through left[rows] and bot[cols]: replaces the exits in
# part.need by what is reachable on them; the others are left as they are, for an
# enclosing box, which has decided them, or for no one. u and v are nodes of the trees
# whose ranges contain cols and rows; `part` what the enclosing box knows (Part).
# Returns the edges of bot[cols] and of left[rows] that may then be nonempty (edge ranges).
#
# - A box that nothing enters is skipped (its exits are as empty as its entries), and one
#   entered through one side only loses the rows (or columns) before the first entry.
# - A box whose two curve pieces are within r of each other is free (box_full).
# - A box of at most `leaf` cells is swept cell by cell.
# - Otherwise each exit needed is decided from its side alone when it can be (side_exit:
#   its free part is one run, all of it reachable); the box is split in two across its
#   longer side when one is not, and the exits decided are written after the parts.
function box_exits!((left, bot), bs::BoxSweep, (u, cols), (v, rows), part::Part)
    need = part.need & box_need(bs, cols, rows)
    # Not processed: its edges hold its entries.
    (need == 0 || isempty(cols) || isempty(rows)) &&
        return edge_clip(part.bot_in, cols), edge_clip(part.left_in, rows)
    xp_add!(:boxes)
    cols, rows, (from, bin, lin) = box_entry(left, bot, cols, rows, part)
    isempty(cols) && return NO_EDGES, NO_EDGES  # its exits are as empty as its entries
    u, v = node_of(bs.tp, u, cols), node_of(bs.tq, v, rows)
    box_full(bs, (u, cols), (v, rows), part.tested) &&
        return full_box!(left, bot, rows, cols)
    if length(cols) * length(rows) <= bs.leaf
        xp_add!(:boxes_leaf_swept)
        for i in cols
            bot[i] = column_cells!(left, bot[i], bs.sweep, i, rows)
        end
        return nonempty_edges(bot, cols), nonempty_edges(left, rows)
    end
    rt, rr, done, known, split = side_exits(
        (left, bot),
        bs,
        (u, cols),
        (v, rows),
        (need, from, part.top, part.right),
    )
    open = (need & NEED_EITHER != 0 && done != 0) ? 0 : need & ~done
    if open != 0
        xp_add!(:boxes_split)
        box = Part(open, known..., (u, v), bin, lin)
        bin, lin = split_exits!((left, bot), bs, (u, cols), (v, rows), (box, split))
    else
        xp_add!(:boxes_boundary)
        need & NEED_EITHER != 0 && (bs.state.corner = done)
    end
    done & NEED_TOP != 0 && (bin = write_run!(bot, cols, rt, bin))
    done & NEED_RIGHT != 0 && (lin = write_run!(left, rows, rr, lin))
    return bin, lin
end

# The part of the box after its empty entries, the sides it is entered through
# (FROM_BOTTOM, FROM_LEFT) and the entries that may be nonempty (edge ranges, from the
# first nonempty one): unchanged when it is entered through both; from the first entry
# on when through one only (the cells before it are never reached); empty ranges when
# nothing enters it. The search for the first entries stays in the edges that `part`
# says may be nonempty. (With the switch :skip_unentered off, in the experiments, every
# box is treated as entered through both sides.)
@inline function box_entry(
    left,
    bot,
    cols::UnitRange{Int},
    rows::UnitRange{Int},
    part::Part,
)
    b, l = edge_clip(part.bot_in, cols), edge_clip(part.left_in, rows)
    xp_use(:skip_unentered) || return cols, rows, (FROM_BOTTOM | FROM_LEFT, b, l)
    bin = first_entry(bot, first(b), last(b)):last(b)
    lin = first_entry(left, first(l), last(l)):last(l)
    if isempty(bin) && isempty(lin)
        xp_add!(:boxes_unentered)
        return 1:0, 1:0, (0, bin, lin)
    end
    isempty(bin) && return cols, first(lin):last(rows), (FROM_LEFT, bin, lin)
    isempty(lin) && return first(bin):last(cols), rows, (FROM_BOTTOM, bin, lin)
    return cols, rows, (FROM_BOTTOM | FROM_LEFT, bin, lin)
end

# The first k in lo:hi with e[k] not empty; hi + 1 if none.
function first_entry(e, lo::Int, hi::Int)::Int
    # In bounds: lo:hi are edges of e.
    @inbounds while lo <= hi && free_is_empty(e[lo])
        lo += 1
    end
    return lo
end

# The edges of e[ks] from its first nonempty one to its last (empty if none).
function nonempty_edges(e, ks::UnitRange{Int})::UnitRange{Int}
    lo, hi = first(ks), last(ks)
    # In bounds: ks are edges of e.
    @inbounds while lo <= hi && free_is_empty(e[lo])
        lo += 1
    end
    @inbounds while hi > lo && free_is_empty(e[hi])
        hi -= 1
    end
    return lo:hi
end

const FROM_BOTTOM, FROM_LEFT = 1, 2

# The smallest node of t below u whose range contains ks (u's does).
function node_of(t::PieceTree, u::Int, ks::UnitRange{Int})::Int
    while !is_bottom(t, u)
        mid = last(node_range(t, 2u))
        if last(ks) <= mid
            u = 2u
        elseif first(ks) > mid
            u = 2u + 1
        else
            break
        end
    end
    return u
end

# ks in two: at the boundary of the children of u (the smallest node containing it), or
# in halves inside a bottom node.
function split_range(t::PieceTree, u::Int, ks::UnitRange{Int})
    is_bottom(t, u) && return halves(ks)
    mid = last(node_range(t, 2u))
    return first(ks):mid, (mid+1):last(ks)
end

split_range(::AbstractBoxTree, ::Int, ks::UnitRange{Int}) = halves(ks)
node_of(::AbstractBoxTree, u::Int, ::UnitRange{Int}) = u

halves(r::UnitRange{Int}) = (m = (first(r) + last(r)) >> 1; (first(r):m, (m+1):last(r)))

# The box in two (across the side that cuts_columns picks), each part with the exits it
# must give: the middle edges for the other part, and those of the box still undecided
# (box.need). The parts inherit the free runs of the sides they share with the box, and
# the entries that may be nonempty on the entry sides they share with it (box.bot_in and
# box.left_in: unchanged until they are processed, as the first part writes only the
# middle edges and its exits); the entries of the second part on the middle edges are
# those that the first returns. Returns the edges of bot[cols] and left[rows] that may
# then be nonempty, as box_exits!.
@inline function split_exits!(
    (left, bot),
    bs::BoxSweep,
    (u, cols),
    (v, rows),
    (box, (sc, sr)),
)
    need, rt, rr, tested = box.need, box.top, box.right, box.tested
    bin, lin = box.bot_in, box.left_in
    # (With the switch :split_hints off, in the experiments, no obstruction is used.)
    hint = xp_use(:split_hints)
    bt = (hint && first(cols) < sc <= last(cols)) ? sc : 0
    br = (hint && first(rows) < sr <= last(rows)) ? sr : 0
    if cuts_columns(need, (bt, br), length(cols), length(rows))
        c1, c2 = bt > 0 ? (first(cols):(bt-1), bt:last(cols)) : split_range(bs.tp, u, cols)
        one = Part((need & NEED_TOP) | NEED_RIGHT, rt, SCAN_NONE, tested, bin, lin)
        b1, l1 = box_exits!((left, bot), bs, (u, c1), (v, rows), one)
        two = Part(need, rt, rr, tested, bin, l1)
        b2, l2 = box_exits!((left, bot), bs, (u, c2), (v, rows), two)
        return edge_hull(b1, b2), l2
    end
    r1, r2 = br > 0 ? (first(rows):(br-1), br:last(rows)) : split_range(bs.tq, v, rows)
    one = Part((need & NEED_RIGHT) | NEED_TOP, SCAN_NONE, rr, tested, bin, lin)
    b1, l1 = box_exits!((left, bot), bs, (u, cols), (v, r1), one)
    two = Part(need, rt, rr, tested, b1, lin)
    b2, l2 = box_exits!((left, bot), bs, (u, cols), (v, r2), two)
    return b2, edge_hull(l1, l2)
end

# Whether split_exits! cuts the columns of a box (nc columns, nr rows) rather than its
# rows: at the column bt or the row br where an obstruction suggests (0: none; the one
# across the longer side when both do); without one, across the longer side, except that
# a box that must give the exits of one side only (`need`) is cut across that side when
# it is not more than SPLIT_ONE_SIDE times longer: then each part gives one side too,
# where the other cut has one part give both (its exits and the middle edges).
# (With the switch :one_side_split off, in the experiments, always across the longer side.)
function cuts_columns(need::Int, (bt, br), nc::Int, nr::Int)::Bool
    bt > 0 && br > 0 && return nc >= nr
    bt > 0 && return true
    br > 0 && return false
    if xp_use(:one_side_split)
        need == NEED_TOP && nr > 1 && SPLIT_ONE_SIDE * nr >= nc && return false
        need == NEED_RIGHT && nc > 1 && SPLIT_ONE_SIDE * nc >= nr && return true
    end
    return nc >= nr
end

const SPLIT_ONE_SIDE = 3

# Whether every point of the pieces of the box is within the radius of every point of
# the other, by the test of the nodes of the trees (pieces_within), unless an enclosing
# box did it on the same nodes (`tested`). Not for box trees: the scans of its sides
# decide the exits of such a box for a few distances (free_run: from a free vertex, by
# the balls of the pieces), as the search of Bringmann, Künnemann and Nusser does, which
# has no such test; a test of every box (by the balls of its pieces) cost more than it
# saved on their decider benchmark, where 3.5% of the boxes pass it.
box_full(::BoxSweep{S,<:AbstractBoxTree,<:AbstractBoxTree}, _, _, _) where {S} = false

function box_full(bs::BoxSweep, (u, _), (v, _), tested)::Bool
    (xp_use(:full_box) && (u, v) != tested) || return false
    pieces_within(bs.tp, bs.tq, u, v, bs.sweep.r_sq) || return false
    xp_add!(:boxes_full)
    return true
end

# The exits in `need` that the sides decide (side_exit): returns the free runs of the top
# and right sides (RUN_UNKNOWN for those not needed; the part reachable, for those
# decided), the exits decided (with NEED_EITHER, the right side is not tried once the
# top is decided), what is known of the two sides (Scan), for the parts, and where the
# undecided exits suggest to split the box (a column, a row; 0 for none). With the switch :boundary_rule off, in the experiments, none.
@inline function side_exits(
    (left, bot),
    bs::BoxSweep,
    (u, cols),
    (v, rows),
    (need, from, rt, rr),
)
    xp_use(:boundary_rule) ||
        return RUN_UNKNOWN, RUN_UNKNOWN, 0, (SCAN_NONE, SCAN_NONE), NO_SPLIT
    s, r_sq = bs.sweep.s, bs.sweep.r_sq
    decided = 0
    top = right = RUN_UNKNOWN
    kt, kr = rt, rr
    split = NO_SPLIT  # (column, row)
    if need & NEED_TOP != 0
        j = last(rows) + 1
        top, done, kt, (along, across) = one_exit(
            ((s.q[j], s.p, bs.lp), bs.r, r_sq, k -> free_q_on_p(s, j, k, r_sq)),
            (rt, bs.tp, u, cols),
            (left[last(rows)], bot, from == FROM_BOTTOM),
            (s.p, (s.q, bs.lq), rows, (r_sq, bs.r)),
        )
        done ? (decided |= NEED_TOP) : (split = (along, across))
    end
    if need & NEED_RIGHT != 0 && !(need & NEED_EITHER != 0 && decided != 0)
        i = last(cols) + 1
        right, done, kr, (along, across) = one_exit(
            ((s.p[i], s.q, bs.lq), bs.r, r_sq, k -> free_p_on_q(s, i, k, r_sq)),
            (rr, bs.tq, v, rows),
            (bot[last(cols)], left, from == FROM_LEFT),
            (s.q, (s.p, bs.lp), cols, (r_sq, bs.r)),
        )
        done ||
            (split = (split[1] > 0 ? split[1] : across, split[2] > 0 ? split[2] : along))
        done && (decided |= NEED_RIGHT)
    end
    return top, right, decided, (kt, kr), split
end

# One exit side: its free run (known_run, from `known`: what an enclosing box knows of the
# side, the tree, the node and the range), whether side_exit decides it, what is known of
# the side, and where to split the box when it is not decided (along the side, across it:
# side_exit; where a second free run starts).
@inline function one_exit(side, (known, t, u, ks), entry, across)
    run, known = known_run(known, side, t, u, ks)
    done, run, split = side_exit(run, ks, entry, across)
    run[1] < 0 && (split = (known[2] + 1, 0))  # where the second run starts
    return run, done, known, split
end

# The free run of a side on ks (RUN_INVALID when it is not one run), from what an enclosing
# box knows of it (Scan), restricted to ks, and the segments after it, scanned
# (free_run_from); and what is then known of the side on ks. A scan stops at the segment that
# makes the free part more than one run.
@inline function known_run((run, to)::Scan, side, t, u::Int, ks::UnitRange{Int})
    if run[1] == RUN_UNKNOWN[1] || to < first(ks)
        st, from = RUN_START, first(ks)
    else
        b = min(to, last(ks))
        run = clamp_run(run, first(ks), b)
        b == last(ks) && return run, (run, b)
        st, from = open_run(run, b), b + 1
    end
    src, r, _, iv = side
    st, stop = free_run_from(st, src, from:last(ks), r, iv)
    if stop == 0
        run = finish_run(st, last(ks))
        return run, (run, last(ks))
    end
    return RUN_INVALID, (finish_run(st, stop - 1), stop - 1)
end

# The free run (k0, k1, e0, e1) of segments that contain a..b, restricted to a..b.
function clamp_run((k0, k1, e0, e1)::Run, a::Int, b::Int)::Run
    k0 == 0 && return (k0, k1, e0, e1)
    lo, hi = max(k0, a), min(k1, b)
    lo > hi && return RUN_START
    elo = lo == k0 ? e0 : (lo == k1 ? e1 : (0.0, 1.0))
    ehi = hi == k1 ? e1 : (hi == k0 ? e0 : (0.0, 1.0))
    return (lo, hi, elo, ehi)
end

# The state of free_run_from after segment b, from the free run of the segments up to b:
# the run is still open when it reaches b.
open_run((k0, k1, e0, e1)::Run, b::Int) =
    (k0 > 0 && k1 == b) ? (k0, 0, e0, e1) : (k0, k1, e0, e1)

# Whether one exit side of a box is decided by its free run (free_run), as in the pruning
# rules of Bringmann, Künnemann and Nusser ("Walking the dog fast in practice"): when the
# free part is one run (or none), what is reachable on it is all of it or nothing:
#   - empty: nothing;
#   - starting at the first corner of the side, reachable from the entry before it
#     (`corner`): all of it, along the side itself;
#   - starting at x, with x reachable on the opposite entry (`entry`) and the segment across
#     the box from there free: all of it (nothing before x is free);
#   - when the box is entered through the opposite side only (`only`, its range starting at
#     the first entry, at x), starting before x, and the segment across from x free: all of
#     it from x on (nothing before x is reachable).
# The segment across is checked at the vertices it crosses (line_free), so the result is
# what the cells would give one by one: the reachable part of each crossed edge contains x.
# `across` is (x, (y, ly), ks, (r_sq, r)): the curve of the side, the other curve and its
# prefix lengths, the box's range on it, and the radius (squared, and not). Returns whether the side is
# decided, its run (the part reachable, when it is decided) and, when it is not, where the
# obstruction suggests to split the box (along the side, across it; 0 for neither):
# before the start of the run when that is not reachable, below the vertex where the
# segment across is not free.
@inline function side_exit(run, ks::UnitRange{Int}, (corner, entry, only), across)
    k0, k1, e0, e1 = run
    if only && k0 == first(ks) && e0[1] < entry[k0][1]
        x = entry[k0][1]  # the first entry, after the start of the run
        k1 == k0 && e0[2] < x && return true, (0, 0, FREE_EMPTY, FREE_EMPTY), NO_SPLIT
        jj = line_across(x, k0, across)
        jj == 0 || return (xp_add!(:exits_line); false), run, (0, jj - 1)
        e = (x, e0[2])
        return true, (k0, k1, e, k1 == k0 ? e : e1), NO_SPLIT
    end
    t = edge_exit(run, ks, corner, entry)
    t == EXIT_ALL && return true, run, NO_SPLIT
    if t == EXIT_UNKNOWN
        xp_add!(k0 < 0 ? :exits_runs : :exits_entry)
        return false, run, NO_SPLIT
    end
    jj = line_across(e0[1], k0, across)
    jj == 0 && return true, run, NO_SPLIT
    xp_add!(:exits_line)
    return false, run, (0, jj - 1)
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

# decide_free_space(PointSpace(p, q), r_sq) by boxes; n, m > 1 and the ends checked.
# Boxes of at most `leaf` cells are visited cell by cell. `trees` are the trees of p and
# q, or the kind of tree to build (see tree_pair). The end is reached when the top edge of
# the last cell reaches its end (box_need).
function decide_free_space_blocks(p, q, r_sq::Float64, leaf::Int, trees = LazyBoxTree)::Bool
    s = PointSpace(p, q)
    n, m = length(p), length(q)
    tp, tq = tree_pair(p, q, trees)
    r = sqrt(r_sq)
    lp, lq = tree_lens(tp), tree_lens(tq)
    state = search_state(m - 1, n - 1)
    left, bot = state.left, state.bot
    bs = BoxSweep(FreeSweep(s, r_sq), tp, tq, leaf, n, m, state, lp, lq, r)
    kl = first_edges!(left, (p[1], q, lq), r, k -> free_p_on_q(s, 1, k, r_sq))
    kb = first_edges!(bot, (q[1], p, lp), r, k -> free_q_on_p(s, 1, k, r_sq))
    all = NEED_TOP | NEED_RIGHT | NEED_EITHER
    root = Part(all, SCAN_NONE, SCAN_NONE, (0, 0), 1:kb, 1:kl)
    box_exits!((left, bot), bs, (1, 1:(n-1)), (1, 1:(m-1)), root)
    band = state.corner & NEED_RIGHT != 0 ? (1:(m-1)) : (1:0)
    return end_reached(left, band, state.corner & NEED_TOP != 0 ? bot[n-1] : FREE_EMPTY)
end

# The state of the task, for a search with m1 segments of Q and n1 of P: all edges
# FREE_EMPTY, and both exits of the last cell holding its reachable part until
# box_exits! says otherwise.
function search_state(m1::Int, n1::Int)::SearchState
    w = get!(SearchState, task_local_storage(), SearchState)::SearchState
    reused_edges!(w.left, m1)
    reused_edges!(w.bot, n1)
    w.corner = NEED_TOP | NEED_RIGHT
    return w
end

reused_edges!(e::Vector{NTuple{2,Float64}}, len::Int) = fill!(resize!(e, len), FREE_EMPTY)

# The reachable parts of the edges of the first column (c = p[1] against the segments of
# x = q) or row (c = q[1], x = p), as decide_first_column! and first_row_bottoms find
# them, written into e (all FREE_EMPTY on input): reachable from the start, and on to
# the next edge only through its end. The runs of segments within r of c are skipped by
# the balls of their pieces, as in free_run (lens: the prefix lengths of x); the free
# intervals are computed only where that fails (`iv(k)`). Returns the last edge written
# (the edges after it stay empty).
function first_edges!(e, (c, x, lens), r::Float64, iv::F)::Int where {F}
    k, kend = 1, length(e)
    rs = scan_radii(lens, r)
    step, h = 1, -1.0
    while k <= kend
        step = min(step, kend + 1 - k)
        skip, hm = piece_skips((c, x, lens), (k, step), rs, (true, h))
        if skip
            fill!(view(e, k:(k+step-1)), (0.0, 1.0))
            k, h, step = k + step, step == 1 ? hm : -1.0, 2step
        elseif step > 1
            step >>= 1
        else
            e[k], h = side_interval((c, x, lens), k, (h, hm), r, iv)
            e[k][2] == 1.0 || return k
            k, step = k + 1, 2
        end
    end
    return kend
end

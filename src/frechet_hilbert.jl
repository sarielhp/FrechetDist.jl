# Curves in a Hilbert space known only through squared distances: BasicCompGeometry's
# HilbertSpace, whose curves (vcurve) have virtual points (VPoint) as vertices, each an
# input vertex of the space. The decision procedure, the bisection and the exact
# distance run on them through the few primitives defined here, all computed from the
# cached squared distances of the space:
#
# - fp_dist_sq of two vertices: the cached value;
# - free_interval of a vertex and a segment: t0 by the law of cosines, the squared
#   distance h2 to the line by Kahan's formula for the area of a triangle;
# - the sausages of SausageTree (the only piece tree for virtual curves: a bounding box
#   needs coordinates), whose radii are computed from squared distances;
# - DecideCurve: a ball around the first vertex instead of the bounding box, and the
#   width as the Fréchet distance bound of a scan of the curve against its spine.
#
# Accuracy: a distance computed from squared distances, rather than from coordinate
# differences, carries an error up to about sqrt(eps) times the largest distance involved
# (a true 0 comes out as about 1e-8 times it). Upper bounds (the radii of the sausages,
# the ball) add margins for it, assuming the squared distances of the space are accurate
# to a relative SAUSAGE_MARGIN (1e-11) of the largest one involved. The decision is then
# that of the plain sweep on the given distances, up to rounding at the distance itself.
# Against the coordinates (or the exact distances) the free intervals of segments much
# shorter than their distances to a vertex are only known to about sqrt(eps) of those
# distances, so with near-duplicate vertices the answer can differ for radii within about
# 1e-9 of the distance, relative (measured: up to 2e-9).

const VCurve = GPntSeq{AnyDim,Float64,<:VPoint}

# The dimension reported for virtual points: infinite in effect (the sausage tree and the
# walk by sausages), small enough that products with vertex counts do not overflow.
const HILBERT_DIM = Int(typemax(Int32))
box_dim(::AbstractVector{<:VPoint}) = HILBERT_DIM

@inline function fp_dist_sq(x::VPoint, y::VPoint)::Float64
    (is_generator(x) && is_generator(y) && x.space === y.space) &&
        return BasicCompGeometry.vdist2(x.space, x.a, y.a)
    return dist_sq(x, y)
end
@inline fp_dist(x::VPoint, y::VPoint)::Float64 = sqrt(fp_dist_sq(x, y))
exact_dist_sq(x::VPoint, y::VPoint) = fp_dist_sq(x, y)

# As free_interval on coordinates: the ends are decided by the squared distances of the
# vertices (the values `within` compares), the roots from the closest point on the line,
# a + t0 (b - a), at t0 by the law of cosines and at distance h by Kahan's formula.
@inline function free_interval(
    c::VPoint,
    a::VPoint,
    b::VPoint,
    r_sq::Float64,
)::Tuple{Float64,Float64}
    ee, ff, dd = fp_dist_sq(c, a), fp_dist_sq(c, b), fp_dist_sq(a, b)
    ends = (ee <= r_sq, ff <= r_sq)
    trivial = free_trivial(dd, ends)
    trivial === nothing || return trivial
    sa, sb, l = sqrt(ee), sqrt(ff), sqrt(dd)
    # On a segment short against |ca| - |cb|, rounding makes the triangle invalid and h
    # zero; no point of the segment is closer to c than (|ca| + |cb| - |ab|) / 2.
    lb = 0.5 * (sa + sb - l)
    (ends[1] || ends[2] || lb <= 0.0 || lb * lb <= r_sq) || return FREE_EMPTY
    h = BasicCompGeometry.kahan_2area(sa, sb, l) / l
    return free_from_line((ee + dd - ff) / (2.0 * dd), h * h, dd, ends, r_sq)
end

#########################################################################
# Sausages from squared distances

# The parameter of the projection of x on the segment of f, clamped, and |xa|^2.
@inline function proj_param(x::VPoint, f::SegFrame{<:VPoint})
    A, B = fp_dist_sq(x, f.a), fp_dist_sq(x, f.b)
    return (f.L > 0.0 ? clamp((A + f.L - B) / (2.0 * f.L), 0.0, 1.0) : 0.0), A
end

# The distance from x to a + tau (b - a): |x - ((1 - tau) a + tau b)|^2 =
# (1 - tau) A + tau B - tau (1 - tau) L.
@inline function resid(x::VPoint, f::SegFrame{<:VPoint}, tau::Float64)::Float64
    A, B = fp_dist_sq(x, f.a), fp_dist_sq(x, f.b)
    return sqrt(max(0.0, (1.0 - tau) * A + tau * B - tau * (1.0 - tau) * f.L))
end

# The error of resid: the squared distances are within a relative SAUSAGE_MARGIN of
# their size, at most 4 len^2 (len = max(|xa|, |ab|)), and the formula adds a few eps of
# it; the root of the sum of those errors bounds the error of the distance.
const HILBERT_RADIUS_MARGIN = 2.0 * sqrt(SAUSAGE_MARGIN + 8.0 * eps(Float64))

# scan_point for virtual points: the same scan, with the margin of resid above.
@inline function scan_point(x::VPoint, f::SegFrame{<:VPoint}, st::NTuple{4,Float64})
    tau, phi, rho, low = st
    tc, xa_sq = proj_param(x, f)
    margin = HILBERT_RADIUS_MARGIN * max(sqrt(xa_sq), f.lab)
    near = resid(x, f, tc)
    tc > tau && (tau = tc)
    far = tau == tc ? near : resid(x, f, tau)
    return (tau, max(phi, far + margin), max(rho, near + margin), max(low, near - margin))
end

no_box_tree(_) = throw(
    ArgumentError(
        "curves of virtual points (VPoint) take SausageTree: a bounding box needs coordinates",
    ),
)
LazyBoxTree(p::AbstractVector{<:VPoint}) = no_box_tree(p)
checked_tree(p::AbstractVector{<:VPoint}, kind) =
    kind <: SausageTree ? kind : no_box_tree(p)
BoxTree(p::AbstractVector{<:VPoint}) = no_box_tree(p)

#########################################################################
# Checks, prepared curves, bounds

function check_curve(
    P::GPntSeq{AnyDim,Float64,<:VPoint},
    who::AbstractString,
    name::AbstractString;
    min_vertices::Int = 2,
)
    n = cardin(P)
    n >= min_vertices || throw(
        ArgumentError("$who: $name has $n vertices; at least $min_vertices are required"),
    )
    n <= MAX_VERTICES || throw(ArgumentError("$who: $name has too many vertices ($n)"))
    is_vertex_curve(P) || throw(
        ArgumentError(
            "$who: every vertex of $name must be an input vertex of its space " *
            "(re-base derived points with HilbertSpace(points))",
        ),
    )
    (n == 0 || all(x -> x.space === P[1].space, P.pnts)) ||
        throw(ArgumentError("$who: the vertices of $name lie in different spaces"))
    return nothing
end

function check_curves(
    P::GPntSeq{AnyDim,Float64,<:VPoint},
    Q::GPntSeq{AnyDim,Float64,<:VPoint},
    who::AbstractString;
    min_vertices::Int = 2,
)
    check_curve(P, who, "the first curve"; min_vertices)
    check_curve(Q, who, "the second curve"; min_vertices)
    (isempty(P) || isempty(Q) || P[1].space === Q[1].space) ||
        throw(ArgumentError("$who: the two curves lie in different spaces"))
    return nothing
end

remove_consecutive_duplicates(P::GPntSeq{AnyDim,Float64,V}) where {V<:VPoint} = (
    Q = GPntSeq{AnyDim,Float64,V}();
    foreach(x -> push_distinct!(Q, x), P.pnts);
    (cardin(Q) < 2 || cardin(Q) == cardin(P)) ? P : Q
)

# The exact distance on virtual curves: the smallest Float64 the decision procedure
# accepts, by bisection, never a listed critical value. Squared distances fix the
# position of a point along a segment ab only to about eps D^2 / |ab|^2 (D the distances
# involved), so the critical values of segments much shorter than D are wrong (by up to
# |ab|), while the decisions stay accurate.
exact_bisects(p::AbstractVector{<:VPoint}, q) = length(p) >= 2 && length(q) >= 2

function exact_without_tables(P::VCurve, Q::VCurve)
    A, B = exact_decide_curves(P, Q)
    return decider_threshold(
        r -> frechet_c_decide_exact(A, B, r),
        sqrt(max(fp_dist_sq(P[1], Q[1]), fp_dist_sq(P[end], Q[end]))),
        sqrt(box_far_sq(A, B)),
    )
end

# method = :tables, and curves of one vertex: the same with the plain sweep.
function exact_with_tables(P::VCurve, Q::VCurve, ::AbstractRNG)
    s = PointSpace(P.pnts, Q.pnts)
    return decider_threshold(
        r -> decide_free_space(s, r * r),
        sqrt(max(fp_dist_sq(P[1], Q[1]), fp_dist_sq(P[end], Q[end]))),
        sqrt(maximum(x -> maximum(y -> fp_dist_sq(x, y), Q.pnts), P.pnts)),
    )
end

# The smallest Float64 accepted by the monotone `accepts`, given a lower bound `a` and an
# upper bound `b` on it.
function decider_threshold(accepts::F, a::Float64, b::Float64)::Float64 where {F}
    accepts(a) && return a
    b = max(b, 2.0 * a, floatmin())
    while !accepts(b)  # the rounding of the bound
        b *= 2.0
    end
    while true
        # Halve the ratio while it is large, then the difference.
        mid = (a > 0.0 && b > 4.0 * a) ? sqrt(a * b) : (a + b) / 2
        (a < mid < b) || return b
        accepts(mid) ? (b = mid) : (a = mid)
    end
end

# An upper bound on the Fréchet distance between a curve and the segment joining its
# ends (the matching of scan_point), in place of frechet_width_approx.
spine_width(p::AbstractVector{<:VPoint}) =
    length(p) <= 2 ? 0.0 : segment_frechet(p, 1, length(p))

# No coordinates to round: the widths of virtual curves carry their own margins.
width_rounding(::VCurve) = 0.0
width_rounding(::DecideCurve{<:VCurve}) = 0.0

function frechet_dist_upper_bound(P::VCurve, Q::VCurve)
    check_curves(P, Q, "frechet_dist_upper_bound"; min_vertices = 2)
    w = max(fp_dist(P[1], Q[1]), fp_dist(P[end], Q[end]))
    return spine_width(P.pnts) + spine_width(Q.pnts) + w
end

# A curve of virtual points is prepared with a ball around its first vertex instead of
# the bounding box: lo is empty and hi = [radius] (see box_far_sq).
function DecideCurve(
    P::GPntSeq{AnyDim,Float64,V},
    ::Type{TR};
    width::Bool = true,
) where {V<:VPoint,TR<:PieceTree}
    check_curve(P, "DecideCurve", "the curve"; min_vertices = 1)
    p = P.pnts
    radius = maximum(x -> fp_dist(p[1], x), p)
    w = !width ? Inf : spine_width(p)
    return DecideCurve(P, w, Float64[], [radius], TR(p))
end

decide_curves_match(A::DecideCurve{<:VCurve}, B::DecideCurve{<:VCurve}) =
    A.P[1].space === B.P[1].space

# The largest squared distance between points of the two balls, with a margin for the
# rounding of the radii (computed from squared distances).
box_far_sq(A::DecideCurve{<:VCurve}, B::DecideCurve{<:VCurve})::Float64 =
    ((A.hi[1] + fp_dist(A.P[1], B.P[1]) + B.hi[1]) * (1.0 + 1.0e-9))^2

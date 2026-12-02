module TestHilbert

# Curves in a Hilbert space known through squared distances (BasicCompGeometry's
# HilbertSpace and VPoint): frechet_c_decide_exact, frechet_c_compute_bisect and
# frechet_c_compute_exact against the same computations on coordinates (a space built
# from points, a polynomial kernel against its explicit feature map), against the plain
# cell-by-cell sweep on the same curves (a Gaussian kernel, which has no finite feature
# map), and the input checks.

using FrechetDist
using BasicCompGeometry
using BasicCompGeometry: AnyDim, GPntSeq, HilbertSpace, VPoint, vcurve
using Random
using Test

const FD = FrechetDist

walk(rng, D, n) = (cur = zeros(D); [copy(cur .+= rand(rng, D) .- 0.5) for _ in 1:n])
vector_seq(v) = GPntSeq{AnyDim,Float64,Vector{Float64}}([Vector(p) for p in v])

# The two curves as curves of one space whose items are their vertices (a first, then b).
function space_pair(a, b, S)
    return vcurve(S, 1:length(a)), vcurve(S, length(a) .+ (1:length(b)))
end

relerr(x, y) = abs(x - y) / max(abs(y), floatmin())

@testset "a space of points: the same answers as the coordinates" begin
    rng = MersenneTwister(1501)
    differ = 0
    worst_bisect = worst_exact = 0.0
    for trial in 1:60
        D = (2, 5, 30, 200)[mod1(trial, 4)]
        a, b = walk(rng, D, rand(rng, 5:60)), walk(rng, D, rand(rng, 5:60))
        P, Q = vector_seq(a), vector_seq(b)
        U, V = space_pair(a, b, HilbertSpace(vcat(a, b)))
        d = frechet_c_compute_bisect(P, Q; rtol = 1e-12)
        for f in (0.9, 0.99, 1 - 1e-6, 1 + 1e-6, 1.01, 1.1)
            differ +=
                frechet_c_decide_exact(U, V, d * f) != frechet_c_decide_exact(P, Q, d * f)
        end
        worst_bisect =
            max(worst_bisect, relerr(frechet_c_compute_bisect(U, V; rtol = 1e-12), d))
        trial <= 30 && (
            worst_exact = max(
                worst_exact,
                relerr(frechet_c_compute_exact(U, V), frechet_c_compute_exact(P, Q)),
            )
        )
    end
    @test differ == 0
    @test worst_bisect <= 1e-9
    @test worst_exact <= 1e-9
end

@testset "a polynomial kernel against its feature map" begin
    # k(x, y) = (x . y + 1)^2 on R^3 is <phi(x), phi(y)> for phi(x) in R^10.
    k(x, y) = (sum(x .* y) + 1)^2
    phi(x) = vcat(
        1.0,
        sqrt(2) .* x,
        x .^ 2,
        [sqrt(2) * x[i] * x[j] for i in 1:3 for j in (i+1):3],
    )
    rng = MersenneTwister(1502)
    worst = 0.0
    for trial in 1:20
        a, b = walk(rng, 3, rand(rng, 10:40)), walk(rng, 3, rand(rng, 10:40))
        U, V = space_pair(a, b, HilbertSpace(vcat(a, b); kernel = k))
        P, Q = vector_seq(phi.(a)), vector_seq(phi.(b))
        worst = max(
            worst,
            relerr(
                frechet_c_compute_bisect(U, V; rtol = 1e-12),
                frechet_c_compute_bisect(P, Q; rtol = 1e-12),
            ),
        )
        worst =
            max(worst, relerr(frechet_c_compute_exact(U, V), frechet_c_compute_exact(P, Q)))
    end
    @test worst <= 1e-8
end

@testset "a Gaussian kernel: the decision against the plain sweep" begin
    rng = MersenneTwister(1503)
    differ = decided = 0
    for trial in 1:40
        D = (2, 50)[mod1(trial, 2)]
        a, b = walk(rng, D, rand(rng, 10:70)), walk(rng, D, rand(rng, 10:70))
        s2 = 0.5 * D
        S = HilbertSpace(vcat(a, b), (x, y) -> -2 * expm1(-sum(abs2, x .- y) / s2))
        U, V = space_pair(a, b, S)
        d = frechet_c_compute_exact(U, V)
        @test abs(frechet_c_compute_bisect(U, V; rtol = 1e-10) - d) <= 1e-9 * d
        for f in (0.5, 0.9, 0.999, 1.001, 1.1, 2.0)
            r = d * f
            plain = FD.decide_free_space(FD.PointSpace(U.pnts, V.pnts), r^2)
            differ += frechet_c_decide_exact(U, V, r) != plain
            differ += plain != (f > 1)
            decided += 1
        end
    end
    @test differ == 0
    @test decided == 240
end

@testset "virtual curves: input checks" begin
    pts = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 2.0]]
    S, T = HilbertSpace(pts), HilbertSpace(pts)
    P, Q = vcurve(S, 1:2), vcurve(S, 3:4)
    @test !frechet_c_decide_exact(P, Q, 2.0) && frechet_c_decide_exact(P, Q, 2.3)
    @test frechet_c_compute_exact(P, Q) == sqrt(5.0)  # the far ends
    @test_throws ArgumentError frechet_c_decide_exact(P, vcurve(T, 3:4), 2.0)
    mid = GPntSeq{AnyDim,Float64,VPoint{typeof(S)}}([
        VPoint(S, 1, 2, 0.5),
        VPoint(S, 3, 3, 0.0),
    ])
    @test_throws ArgumentError frechet_c_compute_bisect(mid, Q)
    @test_throws ArgumentError frechet_c_decide_exact(P, Q, 2.0; tree = FD.LazyBoxTree)
    @test_throws ArgumentError frechet_c_decide_exact(P, Q, -1.0)
    # Repeated vertices (two input vertices at distance 0) and one-vertex curves.
    R = HilbertSpace([[0.0], [0.0], [2.0], [1.0]])
    @test frechet_c_compute_exact(vcurve(R, [1, 2, 3]), vcurve(R, [4])) == 1.0
    @test frechet_c_compute_bisect(vcurve(R, [1, 2, 3]), vcurve(R, [1, 3])) == 0.0
end

# Degenerate curves, where distances from squared distances lose the most: collinear
# curves going back and forth, points of a small grid (many equal distances), a segment
# refined into many vertices against another, and near-duplicate vertices (1e-15 to
# 1e-6 apart).
function degenerate_pair(rng, kind)
    n, m = rand(rng, 12:50), rand(rng, 12:50)
    kind == 1 && return [[Float64(rand(rng, 0:6)), 0.0] for _ in 1:n],
    [[Float64(rand(rng, 0:6)), 0.0] for _ in 1:m]
    kind == 2 && return [Float64.(rand(rng, -2:2, 2)) for _ in 1:n],
    [Float64.(rand(rng, -2:2, 2)) for _ in 1:m]
    if kind == 3
        a = [[t, 0.0, 0.0] for t in sort(rand(rng, n))]
        b = [[t, 0.3, 0.1] for t in sort(rand(rng, m))]
        return vcat([[0.0, 0.0, 0.0]], a, [[1.0, 0.0, 0.0]]),
        vcat([[0.0, 0.3, 0.1]], b, [[1.0, 0.3, 0.1]])
    end
    a, b = walk(rng, 4, n), walk(rng, 4, m)
    gap = rand(rng, (1e-15, 1e-12, 1e-9, 1e-6))
    for v in (a, b), k in 2:2:length(v)
        v[k] = v[k-1] .+ gap .* randn(rng, 4)
    end
    return a, b
end

@testset "degenerate curves: the same answers as the coordinates" begin
    rng = MersenneTwister(1504)
    differ = 0
    for trial in 1:200
        a, b = degenerate_pair(rng, mod1(trial, 4))
        P, Q = vector_seq(a), vector_seq(b)
        U, V = space_pair(a, b, HilbertSpace(vcat(a, b)))
        d = frechet_c_compute_exact(P, Q)
        for f in (0.99, 1 - 1e-6, 1 + 1e-6, 1.01)
            differ +=
                frechet_c_decide_exact(U, V, d * f) != frechet_c_decide_exact(P, Q, d * f)
        end
        # Squared distances place points on a short segment only roughly: the distance is
        # accurate to about the length of the shortest segment (here 1e-6 of it).
        differ += relerr(frechet_c_compute_exact(U, V), d) > 1e-8
        differ += relerr(frechet_c_compute_exact(U, V; method = :tables), d) > 1e-8
    end
    @test differ == 0
    # Long curves with near-duplicate vertices, and curves of one vertex.
    for (n, m) in ((300, 250), (1, 1), (1, 30), (25, 1))
        a, b = walk(rng, 4, n), walk(rng, 4, m)
        for v in (a, b), k in 2:2:length(v)
            v[k] = v[k-1] .+ 1e-12 .* randn(rng, 4)
        end
        U, V = space_pair(a, b, HilbertSpace(vcat(a, b)))
        d = frechet_c_compute_exact(vector_seq(a), vector_seq(b))
        @test relerr(frechet_c_compute_exact(U, V), d) <= 1e-8
        @test frechet_c_decide_exact(U, V, d * (1 + 1e-6))
        @test !frechet_c_decide_exact(U, V, d * (1 - 1e-6))
    end
end

@testset "sausage radii from squared distances bound those from coordinates" begin
    rng = MersenneTwister(1505)
    for D in (3, 60)
        a = walk(rng, D, 300)
        tc = FD.SausageTree(vector_seq(a).pnts)
        tv = FD.SausageTree(vcurve(HilbertSpace(a), 1:300).pnts)
        # The margins: a few times HILBERT_RADIUS_MARGIN times the diameter (<= 2 scale).
        scale = maximum(x -> sqrt(sum(abs2, x .- a[1])), a)
        slack = 8 * FD.HILBERT_RADIUS_MARGIN * scale
        for v in 1:(2*tc.N)
            FD.node_box!(tc, v)
            FD.node_box!(tv, v)
            tc.rad[1, v] < 0 && continue
            for k in 1:2  # rho and phi
                @test tv.rad[k, v] >= tc.rad[k, v] * (1 - 1e-12)
                @test tv.rad[k, v] <= tc.rad[k, v] + slack
            end
        end
    end
end

@testset "prepared virtual curves" begin
    rng = MersenneTwister(1506)
    a, b = walk(rng, 20, 60), walk(rng, 20, 50)
    S = HilbertSpace(vcat(a, b))
    U, V = space_pair(a, b, S)
    A, B = FD.DecideCurve(U), FD.DecideCurve(V)  # with the widths
    d = frechet_c_compute_bisect(U, V; rtol = 1e-12)
    for f in (0.5, 0.99, 1.01, 2.0, 10.0)
        @test frechet_c_decide_exact(A, B, d * f) == (f > 1)
    end
    C = FD.DecideCurve(vcurve(HilbertSpace(b), 1:50))
    @test_throws ArgumentError frechet_c_decide_exact(A, C, d)
    @test_throws ArgumentError FD.DecideCurve(U, FD.LazyBoxTree)
end

@testset "an end within r stays in the free interval" begin
    # A segment 6e-9 long at distance 0.76: the law of cosines puts t0 far off, but the end
    # a is within r, so the interval must contain it.
    c, a = [0.0, 0.0], [0.7207043619468998, 0.2301314501063734]
    b = [0.7207043670935946, 0.23013145311657765]
    r = 0.7565548665228043
    V = vcurve(HilbertSpace([c, a, b]), 1:3).pnts
    lo, hi = FD.free_interval(V[1], V[2], V[3], r^2)
    @test lo == 0.0 && lo <= hi
end

end

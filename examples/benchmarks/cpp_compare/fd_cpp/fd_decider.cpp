// The port of frechet_c_decide_exact; see fd_decider.h. Each function is named after the
// Julia function it ports (file in parentheses); the comments there explain the
// algorithm, and are not repeated here.
#include "fd_decider.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <utility>

namespace fdc {

#ifdef FD_COUNTERS
Counters counters;
#define CNT(name) (++counters.name)
#else
#define CNT(name) ((void)0)
#endif

namespace {

constexpr Iv EMPTY{1.0, 0.0}; // FREE_EMPTY
constexpr Iv FULL{0.0, 1.0};
constexpr double DENORM_MIN = std::numeric_limits<double>::denorm_min(); // nextfloat(0.0)
constexpr double BELOW_ONE = 1.0 - std::numeric_limits<double>::epsilon() / 2; // prevfloat(1.0)

inline bool is_empty(Iv e) { return e.lo > e.hi; }
inline Iv clip(Iv e, double lo) { return {std::max(e.lo, lo), e.hi}; } // free_clip

// fp_dist_sq, fp_dist (fp_geometry.jl): not fused.
inline double dist_sq(Pt a, Pt b)
{
	CNT(distances);
	double dx = a.x - b.x, dy = a.y - b.y;
	return dx * dx + dy * dy;
}

inline double dist(Pt a, Pt b)
{
	CNT(distances);
	double dx = a.x - b.x, dy = a.y - b.y;
	return std::sqrt(dx * dx + dy * dy);
}

// free_interval (frechet_decide.jl), with the products fused as the compiled Julia code
// fuses them: its loops are @simd, which allows contraction, and LLVM picks the products
// to fuse by the code around the call. In the cells (cell_exits: CELL) it fuses fewer
// than in its own body and its other callers (OWN).
enum Fusion { OWN, CELL };

template <Fusion F = OWN>
inline Iv free_interval(Pt c, Pt a, Pt b, double r_sq)
{
	CNT(free_intervals);
	double d1 = b.x - a.x, d2 = b.y - a.y;
	double e1 = a.x - c.x, e2 = a.y - c.y;
	double f1 = b.x - c.x, f2 = b.y - c.y;
	double dd = std::fma(d2, d2, d1 * d1);
	double de = std::fma(d2, e2, d1 * e1 + 0.0);
	double ee = F == OWN ? std::fma(e1, e1, e2 * e2) : std::fma(e2, e2, e1 * e1);
	double ff = F == OWN ? std::fma(f1, f1, f2 * f2) : f1 * f1 + f2 * f2;
	bool in_a = ee <= r_sq, in_b = ff <= r_sq;
	if (dd == 0) { return in_a ? FULL : EMPTY; }
	if (in_a && in_b) { return FULL; }
	double t0 = -de / dd;
	double g1 = e1 + t0 * d1, g2 = e2 + t0 * d2;
	double h = F == OWN ? std::fma(g1, g1, g2 * g2) : g1 * g1 + g2 * g2;
	double gap = r_sq - h;
	if (gap < 0) {
		if (!(in_a || in_b)) { return EMPTY; }
		gap = 0.0;
	}
	double half = std::sqrt(gap / dd);
	double lo = in_a ? 0.0 : std::max(t0 - half, DENORM_MIN);
	double hi = in_b ? 1.0 : std::min(t0 + half, BELOW_ONE);
	return {lo, hi};
}

inline bool within(Pt a, Pt b, double r_sq) { return dist_sq(a, b) <= r_sq; }

// cld(3 step, 2): the steps grow by half.
inline Idx grow(Idx step) { return (3 * step + 1) / 2; }

// ---- The width of a curve (frechet_width.jl) ----

// fp_nn_point_ext_ext and fp_convex_comb (fp_geometry.jl): the convex combination fused.
inline std::pair<Pt, double> nearest(Pt sp, Pt sq, Pt qr, double seg_len_sq, Pt sv)
{
	if (seg_len_sq == 0.0) { return {sp, 0.0}; }
	double dot = (sp.x - qr.x) * sv.x + (sp.y - qr.y) * sv.y;
	double b = 2.0 * dot;
	double t = -b / (2.0 * seg_len_sq);
	if (t <= 0.0) { return {sp, 0.0}; }
	if (t >= 1.0) { return {sq, 1.0}; }
	return {{std::fma(sv.x, t, sp.x), std::fma(sv.y, t, sp.y)}, t};
}

// frechet_width_approx(P) for a curve of more than 2 vertices (width_leash_sq).
double width_approx(std::vector<Pt> const& p, Idx n)
{
	Pt sp = p[1], sq = p[n];
	double seg_len_sq = dist_sq(sp, sq);
	Pt sv{sq.x - sp.x, sq.y - sp.y};
	double t = 0.0, leash = 0.0;
	Pt curr = sp;
	for (Idx i = 2; i <= n - 1; ++i) {
		auto [q, new_t] = nearest(sp, sq, p[i], seg_len_sq, sv);
		if (new_t > t) {
			t = new_t;
			curr = q;
		}
		leash = std::max(leash, dist_sq(curr, p[i]));
	}
	return std::sqrt(leash);
}

// ---- Balls of pieces (frechet_decide_walks.jl) ----

struct Ball {
	Pt c;
	double r;
};

inline Ball piece_ball(Pt const* p, double const* lp, Idx a, Idx b)
{
	Idx m = (a + b + 1) >> 1;
	double x = lp[m] - lp[a], y = lp[b] - lp[m];
	return {p[m], x > y ? x : y};
}

inline Ball step_ball(Pt const* p, double const* lp, Idx a, Idx b)
{
	if (a == b) { return {p[a], 0.0}; }
	Idx m = (a + b + 1) >> 1;
	double x = lp[m] - lp[a + 1], y = lp[b] - lp[m];
	return {p[m], x > y ? x : y};
}

inline bool balls_within(Ball bp, Ball bq, double r)
{
	double s = r - (bp.r + bq.r);
	return s >= 0.0 && dist_sq(bp.c, bq.c) <= s * s;
}

inline bool near_step(Pt x, Pt const* p, double const* lp, Idx a, Idx b, double r_in)
{
	Idx m = (a + b + 1) >> 1;
	double d1 = lp[m] - lp[a + 1], d2 = lp[b] - lp[m];
	double s = r_in - (d1 > d2 ? d1 : d2);
	return s >= 0.0 && dist_sq(x, p[m]) <= s * s;
}

// ---- The walks (frechet_decide_walks.jl) ----

struct Walk {
	bool done;
	Idx i, j;
};

// The curves of a walk: vertices, prefix lengths and sizes.
struct Pair {
	Pt const* p;
	Pt const* q;
	double const* lp;
	double const* lq;
	Idx n, m;
};

inline Pair pair_of(Curve const& P, Curve const& Q)
{
	return {P.p.data(), Q.p.data(), P.lens.data(), Q.lens.data(), P.n, Q.n};
}

inline void inner_vertex_step(Pair const& c, Idx i, Idx j, double r_sq, Idx& i2, Idx& j2)
{
	Pt pi = c.p[i], qj = c.q[j], pn = c.p[i + 1], qn = c.q[j + 1];
	double d_both = dist_sq(pn, qn), d_p = dist_sq(pn, qj), d_q = dist_sq(pi, qn);
	if (d_both <= d_p && d_both <= d_q) {
		bool ok = d_both <= r_sq;
		i2 = ok ? i + 1 : 0;
		j2 = ok ? j + 1 : 0;
		return;
	}
	if (d_p <= d_q) {
		bool ok = d_p <= r_sq;
		i2 = ok ? i + 1 : 0;
		j2 = ok ? j : 0;
		return;
	}
	bool ok = d_q <= r_sq;
	i2 = ok ? i : 0;
	j2 = ok ? j + 1 : 0;
}

// end_step: on p from vertex i, once the other curve is at its end (x its last vertex).
inline void end_step(Pt x, Pt const* p, double const* lp, Idx n, Idx& i, Idx& step, double r_in)
{
	Idx i2 = std::min(i + step, n);
	if (near_step(x, p, lp, i, i2, r_in)) {
		i = i2;
		step = grow(step);
	} else {
		step >>= 1;
	}
}

inline void both_step(Pair const& c, Idx& i, Idx& j, Idx& step, double r_in)
{
	// ball_step_target, with i < n and j < m.
	Idx i2 = std::min(i + step, c.n);
	Idx j2 = std::min(j + std::max<Idx>(1, step * (c.m - j) / (c.n - i)), c.m);
	if (balls_within(step_ball(c.p, c.lp, i, i2), step_ball(c.q, c.lq, j, j2), r_in)) {
		i = i2;
		j = j2;
		step = grow(step);
		return;
	}
	if (!(step <= 4)) { // SINGLE_STEP_MAX
		step >>= 1;
		return;
	}
	Idx j3 = std::min(j + step, c.m);
	if (near_step(c.q[j], c.p, c.lp, i, i2, r_in)) {
		i = i2;
		step = grow(step);
		return;
	}
	if (near_step(c.p[i], c.q, c.lq, j, j3, r_in)) {
		j = j3;
		step = grow(step);
		return;
	}
	step >>= 1;
}

inline void single_step(Pair const& c, Idx& i, Idx& j, Idx& step, double r_in)
{
	Idx i2 = std::min(i + step, c.n), j2 = std::min(j + step, c.m);
	Pt pi = c.p[i], qj = c.q[j];
	bool on_p = near_step(qj, c.p, c.lp, i, i2, r_in);
	bool on_q = near_step(pi, c.q, c.lq, j, j2, r_in);
	if (on_p && on_q) {
		if (dist_sq(c.p[i2], qj) <= dist_sq(pi, c.q[j2])) {
			i = i2;
		} else {
			j = j2;
		}
		step = grow(step);
		return;
	}
	if (on_p) {
		i = i2;
		return;
	}
	if (on_q) {
		j = j2;
		return;
	}
	step >>= 1;
}

// adaptive_walk; `both`: proportional_walk, otherwise one_curve_walk.
template <bool both>
Walk adaptive_walk(Pair const& c, double r)
{
	Idx n = c.n, m = c.m;
	double r_sq = r * r;
	double r_in = r * (1.0 - 1.0e-9) - 1.0e-11 * (c.lp[n] + c.lq[m]); // walk_radius
	Idx i = 1, j = 1, step = std::max(n, m);
	while (i < n || j < m) {
		if (i == n) {
			end_step(c.p[n], c.q, c.lq, m, j, step, r_in);
		} else if (j == m) {
			end_step(c.q[m], c.p, c.lp, n, i, step, r_in);
		} else if (step == 1) {
			Idx i2, j2;
			inner_vertex_step(c, i, j, r_sq, i2, j2);
			if (i2 == 0) { return {false, i, j}; }
			i = i2;
			j = j2;
			step = 2;
		} else if (both) {
			both_step(c, i, j, step, r_in);
		} else {
			single_step(c, i, j, step, r_in);
		}
		if (step == 0) { return {false, i, j}; }
	}
	return {true, n, m};
}

bool greedy_ball_walk(Pair const& c, double r)
{
	if (adaptive_walk<false>(c, r).done) { return true; }
	return adaptive_walk<true>(c, r).done;
}

// near_curve: whether some point of q is within the radius of x.
bool near_curve(Pt x, Pt const* q, double const* lq, Idx m, double r_sq, double r_out)
{
	if (dist_sq(x, q[1]) <= r_sq || dist_sq(x, q[m]) <= r_sq) { return true; }
	Idx k = 1, step = 1;
	while (k < m) {
		step = std::min(step, m - k);
		Ball b = piece_ball(q, lq, k, k + step);
		double s = r_out + b.r;
		double h = dist_sq(x, b.c);
		if (h <= r_sq) { return true; }
		if (h > s * s) {
			k += step;
			step *= 2;
		} else if (step > 1) {
			step >>= 1;
		} else {
			if (!is_empty(free_interval(x, q[k], q[k + 1], r_sq))) { return true; }
			k += 1;
			step = 2;
		}
	}
	return false;
}

// far_from: a vertex of p from i0 on with no point of q within the radius.
bool far_from(Pt const* p, Idx n, Pt const* q, double const* lq, Idx m, Idx i0, double r_sq)
{
	double r_out = std::sqrt(r_sq) * (1.0 + 1.0e-9) + 1.0e-11 * lq[m]; // near_radii
	Idx step = 1;
	while (i0 + step - 1 <= n) {
		if (!near_curve(p[i0 + step - 1], q, lq, m, r_sq, r_out)) { return true; }
		step = grow(step);
	}
	return false;
}

// greedy_vertex_walk (frechet_decide.jl).
bool greedy_vertex_walk(Pair const& c, double r_sq)
{
	constexpr double INF = std::numeric_limits<double>::infinity();
	Idx n = c.n, m = c.m, i = 1, j = 1;
	if (!(dist_sq(c.p[1], c.q[1]) <= r_sq)) { return false; }
	while (i < n || j < m) {
		double d_both = (i < n && j < m) ? dist_sq(c.p[i + 1], c.q[j + 1]) : INF;
		double d_p = i < n ? dist_sq(c.p[i + 1], c.q[j]) : INF;
		double d_q = j < m ? dist_sq(c.p[i], c.q[j + 1]) : INF;
		double d = std::min(std::min(d_both, d_p), d_q);
		if (!(d <= r_sq)) { return false; }
		if (d == d_both) {
			++i;
			++j;
		} else if (d == d_p) {
			++i;
		} else {
			++j;
		}
	}
	return true;
}

// ---- The cell sweep (frechet_decide.jl) ----

struct Band {
	Idx lo, hi;
	bool has(Idx j) const { return lo <= j && j <= hi; }
};

// cell_exits: the right and top exits of cell (i, j), entered through l and b.
inline std::pair<Iv, Iv> cell_exits(Pair const& c, Idx i, Idx j, Iv l, Iv b, double r_sq)
{
	Iv top = free_interval<CELL>(c.q[j + 1], c.p[i], c.p[i + 1], r_sq);
	Iv right = free_interval<CELL>(c.p[i + 1], c.q[j], c.q[j + 1], r_sq);
	return {is_empty(b) ? clip(right, l.lo) : right, is_empty(l) ? clip(top, b.lo) : top};
}

bool end_reached(std::vector<Iv> const& left, Idx k, Band band, Iv top)
{
	return (band.has(k) && !is_empty(left[k]) && left[k].hi == 1.0) || (!is_empty(top) && top.hi == 1.0);
}

// decide_free_space(::PointSpace, r_sq).
bool sweep(Pair const& c, double r_sq)
{
	Idx n = c.n, m = c.m;
	if (!(within(c.p[1], c.q[1], r_sq) && within(c.p[n], c.q[m], r_sq))) { return false; }
	if (n == 1) {
		for (Idx j = 1; j <= m; ++j) {
			if (!within(c.p[1], c.q[j], r_sq)) { return false; }
		}
		return true;
	}
	if (m == 1) {
		for (Idx i = 1; i <= n; ++i) {
			if (!within(c.p[i], c.q[1], r_sq)) { return false; }
		}
		return true;
	}
	std::vector<Iv> left(m);
	bool reach = true; // decide_first_column!
	for (Idx j = 1; j <= m - 1; ++j) {
		if (reach) {
			Iv iv = free_interval(c.p[1], c.q[j], c.q[j + 1], r_sq);
			left[j] = iv;
			reach = iv.hi == 1.0;
		} else {
			left[j] = EMPTY;
		}
	}
	Band band{1, m - 1};
	bool open_row = true;
	Iv top = EMPTY;
	for (Idx i = 1; i <= n - 1; ++i) {
		Iv bottom = EMPTY;
		if (open_row) {
			bottom = free_interval(c.q[1], c.p[i], c.p[i + 1], r_sq);
			open_row = bottom.hi == 1.0;
		}
		// decide_column!
		bool any_reach = !is_empty(bottom);
		Idx lo = 0, hi = 0;
		Idx j = is_empty(bottom) ? band.lo : 1;
		while (j <= m - 1) {
			Iv l = band.has(j) ? left[j] : EMPTY;
			if (is_empty(l) && is_empty(bottom)) {
				if (j > band.hi) { break; }
				left[j] = EMPTY;
			} else {
				CNT(cells);
				auto [rt, tp] = cell_exits(c, i, j, l, bottom, r_sq);
				left[j] = rt;
				bottom = tp;
				if (!is_empty(left[j])) {
					lo = lo == 0 ? j : lo;
					hi = j;
				}
			}
			++j;
		}
		any_reach = any_reach || lo != 0;
		top = bottom;
		bool reached = any_reach || !is_empty(bottom);
		band = lo == 0 ? Band{1, 0} : Band{lo, hi};
		if (!reached) { return false; }
	}
	return end_reached(left, m - 1, band, top);
}

// ---- Free runs of box sides (frechet_decide_runs.jl) ----

struct Run {
	Idx k0, k1;
	Iv e0, e1;
};

constexpr Run RUN_START{0, 0, EMPTY, EMPTY};
constexpr Run RUN_UNKNOWN{-2, 0, EMPTY, EMPTY};
constexpr Run RUN_INVALID{-1, 0, EMPTY, EMPTY};

struct Scan {
	Run run;
	Idx to;
};

constexpr Scan SCAN_NONE{RUN_UNKNOWN, 0};

// The point c against the segments of x (prefix lengths lens; lens_end: the last).
struct Src {
	Pt c;
	Pt const* x;
	double const* lens;
	double lens_end;
	double r_sq;
};

inline Iv counted(Src const& s, Idx k)
{
	CNT(boundary_intervals);
	return free_interval(s.c, s.x[k], s.x[k + 1], s.r_sq);
}

inline double point_dist_sq(Pt a, Pt b, double t, Pt c)
{
	CNT(distances);
	double g1 = (a.x - c.x) + t * (b.x - a.x);
	double g2 = (a.y - c.y) + t * (b.y - a.y);
	return g1 * g1 + g2 * g2;
}

struct Radii {
	double in, out;
};

inline Radii scan_radii(double lens_end, double r)
{
	double margin = 1.0e-11 * lens_end;
	return {r * (1.0 - 1.0e-9) - margin, r * (1.0 + 1.0e-9) + margin};
}

// piece_skips; hm receives the squared distance to the center of the ball.
inline bool piece_skips(Src const& s, Idx k, Idx step, Radii rs, bool inside, double h, double& hm)
{
	Ball b = piece_ball(s.x, s.lens, k, k + step);
	hm = dist_sq(s.c, b.c);
	if (inside) {
		double t = rs.in - b.r;
		return t > 0.0 && hm <= t * t;
	}
	double t = rs.out + b.r;
	return hm > t * t || (step == 1 && h > t * t);
}

// side_interval; h1 receives the squared distance to x[k + 1].
inline Iv side_interval(Src const& s, Idx k, double h, double& h1, double r)
{
	double lim = r * r * (1.0 - 1.0e-9);
	if (h < 0.0) { h = dist_sq(s.c, s.x[k]); }
	if (h1 < 0.0) { h1 = dist_sq(s.c, s.x[k + 1]); }
	if (h1 <= lim && h <= lim) { return FULL; }
	return counted(s, k);
}

inline Run run_step(Run st, Idx k, Iv e)
{
	if (is_empty(e)) { return {st.k0, (st.k0 != 0 && st.k1 == 0) ? k - 1 : st.k1, st.e0, st.e1}; }
	if (st.k1 != 0) { return {-1, 0, st.e0, st.e1}; }
	if (st.k0 == 0) { return {k, 0, e, e}; }
	if (st.e1.hi < 1.0) { return {-1, 0, st.e0, st.e1}; }
	return {st.k0, 0, st.e0, e};
}

inline Run finish_run(Run st, Idx kend)
{
	return {st.k0, (st.k0 > 0 && st.k1 == 0) ? kend : st.k1, st.e0, st.e1};
}

// free_run_from with its three phases (scan_to_run, scan_run, scan_past_run); stop
// receives 0, or the segment that makes the free part more than one run.
Run free_run_from(Run st, Src const& s, Idx kfirst, Idx kend, double r, Idx& stop)
{
	Radii rs = scan_radii(s.lens_end, r);
	Idx k = kfirst, step = 1;
	double h = (st.k0 == 0 && kfirst <= kend) ? dist_sq(s.c, s.x[kfirst]) : -1.0; // start_dist_sq
	double hm;
	// scan_to_run
	double lim = r * r * (1.0 - 1.0e-9);
	while (st.k0 == 0 && k <= kend) {
		bool inside = 0.0 <= h && h <= lim;
		step = std::min(step, kend + 1 - k);
		if (piece_skips(s, k, step, rs, inside, h, hm)) {
			if (inside) { st = {k, 0, FULL, FULL}; }
			h = step == 1 ? hm : -1.0;
			k += step;
			step *= 2;
		} else if (step > 1) {
			step >>= 1;
		} else {
			Iv e;
			if (inside) {
				double h1 = hm;
				e = side_interval(s, k, h, h1, r);
				h = h1;
			} else {
				e = counted(s, k);
				h = hm;
			}
			if (!is_empty(e)) { st = {k, 0, e, e}; }
			k += 1;
			step = 2;
		}
	}
	// scan_run
	while (st.k1 == 0 && k <= kend) {
		step = std::min(step, kend + 1 - k);
		if (piece_skips(s, k, step, rs, true, h, hm)) {
			st = {st.k0, 0, st.e0, FULL};
			h = step == 1 ? hm : -1.0;
			k += step;
			step *= 2;
		} else if (step > 1) {
			step >>= 1;
		} else {
			double h1 = hm;
			Iv e = side_interval(s, k, h, h1, r);
			h = h1;
			Run next = run_step(st, k, e);
			if (next.k0 < 0) {
				stop = k;
				return st;
			}
			st = next;
			k += 1;
			step = 2;
		}
	}
	// scan_past_run
	while (k <= kend) {
		step = std::min(step, kend + 1 - k);
		if (piece_skips(s, k, step, rs, false, h, hm)) {
			h = step == 1 ? hm : -1.0;
			k += step;
			step *= 2;
		} else if (step > 1) {
			step >>= 1;
		} else {
			if (!is_empty(counted(s, k))) {
				stop = k;
				return st;
			}
			k += 1;
			h = hm;
			step = 2;
		}
	}
	stop = 0;
	return st;
}

// ---- The box search (frechet_decide_blocks.jl) ----

constexpr int NEED_TOP = 1, NEED_RIGHT = 2, NEED_EITHER = 4;
constexpr int FROM_BOTTOM = 1, FROM_LEFT = 2;
constexpr int EXIT_ALL = 1, EXIT_LINE = 2, EXIT_UNKNOWN = 3;
constexpr Idx LEAF = 64;         // SWEEP_CELLS
constexpr Idx DECIDE_BLOCK = 8;
constexpr Idx SPLIT_ONE_SIDE = 3;

// A range lo:hi of edges, as Julia makes it (an empty one is lo:lo - 1).
inline Edges edges(Idx lo, Idx hi) { return {lo, hi < lo ? lo - 1 : hi}; }
inline bool none(Edges e) { return e.hi < e.lo; }
inline Idx count(Edges e) { return e.hi - e.lo + 1; }
const Edges NO_EDGES{1, 0};

inline Edges edge_hull(Edges a, Edges b)
{
	if (none(a)) { return b; }
	if (none(b)) { return a; }
	return edges(std::min(a.lo, b.lo), std::max(a.hi, b.hi));
}

inline Edges edge_clip(Edges a, Edges ks) { return edges(std::max(a.lo, ks.lo), std::min(a.hi, ks.hi)); }

inline Idx first_entry(std::vector<Iv> const& e, Idx lo, Idx hi)
{
	while (lo <= hi && is_empty(e[lo])) { ++lo; }
	return lo;
}

inline Edges nonempty_edges(std::vector<Iv> const& e, Edges ks)
{
	Idx lo = ks.lo, hi = ks.hi;
	while (lo <= hi && is_empty(e[lo])) { ++lo; }
	while (hi > lo && is_empty(e[hi])) { --hi; }
	return edges(lo, hi);
}

inline void empty_edges(std::vector<Iv>& e, Edges ks)
{
	for (Idx k = ks.lo; k <= ks.hi; ++k) { e[k] = EMPTY; }
}

Edges write_run(std::vector<Iv>& e, Edges ks, Run run, Edges old)
{
	old = edge_clip(old, ks);
	if (run.k0 == 0) {
		empty_edges(e, old);
		return NO_EDGES;
	}
	empty_edges(e, edges(old.lo, std::min(old.hi, run.k0 - 1)));
	empty_edges(e, edges(std::max(old.lo, run.k1 + 1), old.hi));
	for (Idx k = run.k0 + 1; k <= run.k1 - 1; ++k) { e[k] = FULL; }
	e[run.k1] = run.e1;
	e[run.k0] = run.e0;
	return edges(run.k0, run.k1);
}

Run clamp_run(Run run, Idx a, Idx b)
{
	if (run.k0 == 0) { return run; }
	Idx lo = std::max(run.k0, a), hi = std::min(run.k1, b);
	if (lo > hi) { return RUN_START; }
	Iv elo = lo == run.k0 ? run.e0 : (lo == run.k1 ? run.e1 : FULL);
	Iv ehi = hi == run.k1 ? run.e1 : (hi == run.k0 ? run.e0 : FULL);
	return {lo, hi, elo, ehi};
}

inline Run open_run(Run run, Idx b)
{
	return (run.k0 > 0 && run.k1 == b) ? Run{run.k0, 0, run.e0, run.e1} : run;
}

// known_run; known receives what is then known of the side.
Run known_run(Scan& known, Src const& s, Edges ks, double r)
{
	Run st;
	Idx from;
	if (known.run.k0 == RUN_UNKNOWN.k0 || known.to < ks.lo) {
		st = RUN_START;
		from = ks.lo;
	} else {
		Idx b = std::min(known.to, ks.hi);
		Run run = clamp_run(known.run, ks.lo, b);
		if (b == ks.hi) {
			known = {run, b};
			return run;
		}
		st = open_run(run, b);
		from = b + 1;
	}
	Edges rest = edges(from, ks.hi);
	Idx stop;
	st = free_run_from(st, s, rest.lo, rest.hi, r, stop);
	if (stop == 0) {
		Run run = finish_run(st, ks.hi);
		known = {run, ks.hi};
		return run;
	}
	known = {finish_run(st, stop - 1), stop - 1};
	return RUN_INVALID;
}

// The segment across a box (line_across): x the curve of the side, y the other curve.
struct Across {
	Pt const* x;
	Pt const* y;
	double const* ly;
	double ly_end;
	Edges js;
	double r_sq, r;
};

inline bool line_point_free(Pt a, Pt b, double t, Pt c, double h, double r_sq, double tol)
{
	if (h <= r_sq - tol) { return true; }
	if (h > r_sq + tol) { return false; }
	CNT(boundary_intervals);
	Iv iv = free_interval(c, a, b, r_sq);
	return iv.lo <= t && t <= iv.hi;
}

Idx line_free(Pt a, Pt b, double t, Across const& ac, Idx j, Idx jend)
{
	double dd = dist_sq(a, b);
	double tol = 1.0e-9 * ac.r_sq + 1.0e-12 * dd;
	double r_in = (ac.r - tol / ac.r) * (1.0 - 1.0e-9) - 1.0e-11 * ac.ly_end;
	Idx step = 1;
	while (j <= jend) {
		step = std::min(step, jend + 1 - j);
		Ball bl = piece_ball(ac.y, ac.ly, j, j + step - 1);
		double h = point_dist_sq(a, b, t, bl.c);
		double s = r_in - bl.r;
		if (s > 0.0 && h <= s * s) {
			j += step;
			step *= 2;
		} else if (step > 1) {
			step >>= 1;
		} else {
			if (!line_point_free(a, b, t, ac.y[j], h, ac.r_sq, tol)) { return j; }
			j += 1;
			step = 2;
		}
	}
	return 0;
}

inline Idx line_across(double t, Idx k, Across const& ac)
{
	Edges js = edges(ac.js.lo + 1, ac.js.hi);
	return line_free(ac.x[k], ac.x[k + 1], t, ac, js.lo, js.hi);
}

int edge_exit(Run run, Edges ks, Iv corner, std::vector<Iv> const& entry)
{
	if (run.k0 < 0) { return EXIT_UNKNOWN; }
	if (run.k0 == 0) { return EXIT_ALL; }
	double x = run.e0.lo;
	if (run.k0 == ks.lo && x == 0.0 && !is_empty(corner) && corner.hi == 1.0) { return EXIT_ALL; }
	Iv en = entry[run.k0];
	if (!is_empty(en) && en.lo <= x && x <= en.hi) { return EXIT_LINE; }
	return EXIT_UNKNOWN;
}

struct SideExit {
	bool done;
	Run run;
	Idx along, across;
};

SideExit side_exit(Run run, Edges ks, Iv corner, std::vector<Iv> const& entry, bool only, Across const& ac)
{
	if (only && run.k0 == ks.lo && run.e0.lo < entry[run.k0].lo) {
		double x = entry[run.k0].lo;
		if (run.k1 == run.k0 && run.e0.hi < x) { return {true, {0, 0, EMPTY, EMPTY}, 0, 0}; }
		Idx jj = line_across(x, run.k0, ac);
		if (jj != 0) {
			CNT(exits_line);
			return {false, run, 0, jj - 1};
		}
		Iv e{x, run.e0.hi};
		return {true, {run.k0, run.k1, e, run.k1 == run.k0 ? e : run.e1}, 0, 0};
	}
	int t = edge_exit(run, ks, corner, entry);
	if (t == EXIT_ALL) { return {true, run, 0, 0}; }
	if (t == EXIT_UNKNOWN) {
		if (run.k0 < 0) {
			CNT(exits_runs);
		} else {
			CNT(exits_entry);
		}
		return {false, run, 0, 0};
	}
	Idx jj = line_across(run.e0.lo, run.k0, ac);
	if (jj == 0) { return {true, run, 0, 0}; }
	CNT(exits_line);
	return {false, run, 0, jj - 1};
}

// one_exit; known is updated as known_run updates it.
SideExit one_exit(Src const& s, Scan& known, Edges ks, Iv corner, std::vector<Iv> const& entry, bool only,
	Across const& ac, double r)
{
	Run run = known_run(known, s, ks, r);
	SideExit ex = side_exit(run, ks, corner, entry, only, ac);
	if (ex.run.k0 < 0) {
		ex.along = known.to + 1;
		ex.across = 0;
	}
	return ex;
}

bool cuts_columns(int need, Idx bt, Idx br, Idx nc, Idx nr)
{
	if (bt > 0 && br > 0) { return nc >= nr; }
	if (bt > 0) { return true; }
	if (br > 0) { return false; }
	if (need == NEED_TOP && nr > 1 && SPLIT_ONE_SIDE * nr >= nc) { return false; }
	if (need == NEED_RIGHT && nc > 1 && SPLIT_ONE_SIDE * nc >= nr) { return true; }
	return nc >= nr;
}

// first_edges!: the edges of the first column or row; returns the last one written.
Idx first_edges(std::vector<Iv>& e, Idx kend, Src const& s, double r)
{
	Idx k = 1, step = 1;
	Radii rs = scan_radii(s.lens_end, r);
	double h = -1.0, hm;
	while (k <= kend) {
		step = std::min(step, kend + 1 - k);
		if (piece_skips(s, k, step, rs, true, h, hm)) {
			for (Idx t = k; t <= k + step - 1; ++t) { e[t] = FULL; }
			h = step == 1 ? hm : -1.0;
			k += step;
			step *= 2;
		} else if (step > 1) {
			step >>= 1;
		} else {
			double h1 = hm;
			e[k] = side_interval(s, k, h, h1, r);
			h = h1;
			if (e[k].hi != 1.0) { return k; }
			k += 1;
			step = 2;
		}
	}
	return kend;
}

} // namespace

// BoxSweep: the curves and the radius of one search.
struct Decider::Sweep {
	Pair c;
	double r_sq, r;
};

struct Decider::Part {
	int need;
	Scan top, right;
	Edges bot_in, left_in;
};

struct Decider::Exits {
	Run top, right;
	int decided;
	Scan kt, kr;
	Idx sc, sr; // where to split: a column, a row (0: none)
};

Iv Decider::column_cells(Sweep const& bs, Iv bottom, Idx i, Edges rows)
{
	for (Idx j = rows.lo; j <= rows.hi; ++j) {
		Iv l = left_[j];
		if (is_empty(l) && is_empty(bottom)) { continue; }
		CNT(cells);
		auto [rt, tp] = cell_exits(bs.c, i, j, l, bottom, bs.r_sq);
		left_[j] = rt;
		bottom = tp;
	}
	return bottom;
}

Decider::Exits Decider::side_exits(Sweep const& bs, Edges cols, Edges rows, int need, int from, Part const& part)
{
	Pair const& c = bs.c;
	Exits ex{RUN_UNKNOWN, RUN_UNKNOWN, 0, part.top, part.right, 0, 0};
	if (need & NEED_TOP) {
		Idx j = rows.hi + 1;
		Src s{c.q[j], c.p, c.lp, c.lp[c.n], bs.r_sq};
		Across ac{c.p, c.q, c.lq, c.lq[c.m], rows, bs.r_sq, bs.r};
		SideExit e = one_exit(s, ex.kt, cols, left_[rows.hi], bot_, from == FROM_BOTTOM, ac, bs.r);
		ex.top = e.run;
		if (e.done) {
			ex.decided |= NEED_TOP;
		} else {
			ex.sc = e.along;
			ex.sr = e.across;
		}
	}
	if ((need & NEED_RIGHT) && !((need & NEED_EITHER) && ex.decided != 0)) {
		Idx i = cols.hi + 1;
		Src s{c.p[i], c.q, c.lq, c.lq[c.m], bs.r_sq};
		Across ac{c.q, c.p, c.lp, c.lp[c.n], cols, bs.r_sq, bs.r};
		SideExit e = one_exit(s, ex.kr, rows, bot_[cols.hi], left_, from == FROM_LEFT, ac, bs.r);
		ex.right = e.run;
		if (!e.done) {
			ex.sc = ex.sc > 0 ? ex.sc : e.across;
			ex.sr = ex.sr > 0 ? ex.sr : e.along;
		} else {
			ex.decided |= NEED_RIGHT;
		}
	}
	return ex;
}

std::pair<Edges, Edges> Decider::split_exits(Sweep const& bs, Edges cols, Edges rows, Part const& box, Idx sc,
	Idx sr)
{
	Idx bt = (cols.lo < sc && sc <= cols.hi) ? sc : 0;
	Idx br = (rows.lo < sr && sr <= rows.hi) ? sr : 0;
	if (cuts_columns(box.need, bt, br, count(cols), count(rows))) {
		Idx mid = (cols.lo + cols.hi) >> 1; // halves
		Edges c1 = bt > 0 ? edges(cols.lo, bt - 1) : edges(cols.lo, mid);
		Edges c2 = bt > 0 ? edges(bt, cols.hi) : edges(mid + 1, cols.hi);
		Part one{(box.need & NEED_TOP) | NEED_RIGHT, box.top, SCAN_NONE, box.bot_in, box.left_in};
		auto [b1, l1] = box_exits(bs, c1, rows, one);
		Part two{box.need, box.top, box.right, box.bot_in, l1};
		auto [b2, l2] = box_exits(bs, c2, rows, two);
		return {edge_hull(b1, b2), l2};
	}
	Idx mid = (rows.lo + rows.hi) >> 1;
	Edges r1 = br > 0 ? edges(rows.lo, br - 1) : edges(rows.lo, mid);
	Edges r2 = br > 0 ? edges(br, rows.hi) : edges(mid + 1, rows.hi);
	Part one{(box.need & NEED_RIGHT) | NEED_TOP, SCAN_NONE, box.right, box.bot_in, box.left_in};
	auto [b1, l1] = box_exits(bs, cols, r1, one);
	Part two{box.need, box.top, box.right, b1, box.left_in};
	auto [b2, l2] = box_exits(bs, cols, r2, two);
	return {b2, edge_hull(l1, l2)};
}

std::pair<Edges, Edges> Decider::box_exits(Sweep const& bs, Edges cols, Edges rows, Part const& part)
{
	// box_need
	bool at_right = cols.hi == bs.c.n - 1, at_top = rows.hi == bs.c.m - 1;
	int need = part.need & (at_right && at_top ? NEED_TOP | NEED_RIGHT | NEED_EITHER
		: at_right ? NEED_TOP : at_top ? NEED_RIGHT : NEED_TOP | NEED_RIGHT);
#ifdef FD_TRACE
	std::printf("box %ld:%ld %ld:%ld need=%d bin=%ld:%ld lin=%ld:%ld\n", (long)cols.lo, (long)cols.hi, (long)rows.lo,
		(long)rows.hi, need, (long)part.bot_in.lo, (long)part.bot_in.hi, (long)part.left_in.lo, (long)part.left_in.hi);
#endif
	if (need == 0 || none(cols) || none(rows)) { return {edge_clip(part.bot_in, cols), edge_clip(part.left_in, rows)}; }
	CNT(boxes);
	// box_entry
	Edges b = edge_clip(part.bot_in, cols), l = edge_clip(part.left_in, rows);
	Edges bin = edges(first_entry(bot_, b.lo, b.hi), b.hi);
	Edges lin = edges(first_entry(left_, l.lo, l.hi), l.hi);
	int from;
	if (none(bin) && none(lin)) {
		CNT(boxes_unentered);
		return {NO_EDGES, NO_EDGES};
	} else if (none(bin)) {
		rows = edges(lin.lo, rows.hi);
		from = FROM_LEFT;
	} else if (none(lin)) {
		cols = edges(bin.lo, cols.hi);
		from = FROM_BOTTOM;
	} else {
		from = FROM_BOTTOM | FROM_LEFT;
	}
	if (count(cols) * count(rows) <= LEAF) {
		CNT(boxes_leaf_swept);
		for (Idx i = cols.lo; i <= cols.hi; ++i) { bot_[i] = column_cells(bs, bot_[i], i, rows); }
		return {nonempty_edges(bot_, cols), nonempty_edges(left_, rows)};
	}
	Exits ex = side_exits(bs, cols, rows, need, from, part);
	int open = ((need & NEED_EITHER) && ex.decided != 0) ? 0 : need & ~ex.decided;
	if (open != 0) {
		CNT(boxes_split);
		Part box{open, ex.kt, ex.kr, bin, lin};
		std::tie(bin, lin) = split_exits(bs, cols, rows, box, ex.sc, ex.sr);
	} else {
		CNT(boxes_boundary);
		if (need & NEED_EITHER) { corner_ = ex.decided; }
	}
	if (ex.decided & NEED_TOP) { bin = write_run(bot_, cols, ex.top, bin); }
	if (ex.decided & NEED_RIGHT) { lin = write_run(left_, rows, ex.right, lin); }
	return {bin, lin};
}

// decide_free_space_blocks, with the tree of the default kind (LazyBoxTree).
bool Decider::decide_blocks(Curve const& P, Curve const& Q, double r_sq)
{
	Pair c = pair_of(P, Q);
	Idx n = c.n, m = c.m;
	double r = std::sqrt(r_sq);
	left_.assign(m, EMPTY); // search_state: edges 1..m - 1 and 1..n - 1
	bot_.assign(n, EMPTY);
	corner_ = NEED_TOP | NEED_RIGHT;
	Sweep bs{c, r_sq, r};
	Idx kl = first_edges(left_, m - 1, Src{c.p[1], c.q, c.lq, c.lq[m], r_sq}, r);
	Idx kb = first_edges(bot_, n - 1, Src{c.q[1], c.p, c.lp, c.lp[n], r_sq}, r);
	Part root{NEED_TOP | NEED_RIGHT | NEED_EITHER, SCAN_NONE, SCAN_NONE, edges(1, kb), edges(1, kl)};
	box_exits(bs, edges(1, n - 1), edges(1, m - 1), root);
	Band band = (corner_ & NEED_RIGHT) ? Band{1, m - 1} : Band{1, 0};
	return end_reached(left_, m - 1, band, (corner_ & NEED_TOP) ? bot_[n - 1] : EMPTY);
}

// ---- The decision (frechet_decide.jl) ----

bool Decider::decide_free_space(Curve const& P, Curve const& Q, double r_sq, bool walked)
{
	Pair c = pair_of(P, Q);
	if (!walked && greedy_vertex_walk(c, r_sq)) { return true; }
	CNT(searches);
	if (c.n - 1 > DECIDE_BLOCK && c.m - 1 > DECIDE_BLOCK) {
		if (!(within(c.p[1], c.q[1], r_sq) && within(c.p[c.n], c.q[c.m], r_sq))) { return false; }
		if (!walked && greedy_ball_walk(c, std::sqrt(r_sq))) { return true; }
		return decide_blocks(P, Q, r_sq);
	}
	return sweep(c, r_sq);
}

bool Decider::decide_simplified(Curve const& P, Curve const& Q, double r)
{
	Pair c = pair_of(P, Q);
	bool walked = false;
	if (c.n > 2 && c.m > 2) {
		Walk w = adaptive_walk<false>(c, r);
		if (w.done) { return true; }
		if (far_from(c.p, c.n, c.q, c.lq, c.m, w.i, r * r) || far_from(c.q, c.m, c.p, c.lp, c.n, w.j, r * r)) {
			return false;
		}
		if (adaptive_walk<true>(c, r).done) { return true; }
		walked = true;
	}
	return decide_free_space(P, Q, r * r, walked);
}

namespace {

double box_far_sq(Curve const& A, Curve const& B)
{
	double far = 0.0;
	for (int k = 0; k < 2; ++k) {
		double span = std::max(A.hi[k] - B.lo[k], B.hi[k] - A.lo[k]);
		far += span * span;
	}
	return far;
}

} // namespace

// width_rounding (frechet_decide.jl): the widths round to ulps of the coordinates, so the
// upper bound adds 4 sqrt(d) eps times the largest coordinate of each curve, computed only
// when the bound passes without it.
static double width_rounding(Curve const& A)
{
	double m = std::max(std::max(std::abs(A.lo[0]), std::abs(A.lo[1])), std::max(std::abs(A.hi[0]), std::abs(A.hi[1])));
	return 4.0 * std::numeric_limits<double>::epsilon() * std::sqrt(2.0) * m;
}

__attribute__((noinline)) bool Decider::close_ends(Curve const& A, Curve const& B, double r, double e)
{
	double r_sq = r * r;
	if (box_far_sq(A, B) * (1 + 1e-9) <= r_sq) { return true; }
	if (A.n >= 2 && B.n >= 2) {
		double u = A.width + B.width + std::sqrt(e);
		if (u * (1 + 1e-12) <= r && (u + width_rounding(A) + width_rounding(B)) * (1 + 1e-12) <= r) { return true; }
	}
	return decide_simplified(A, B, r);
}

bool Decider::decide(Curve const& A, Curve const& B, double r)
{
	if (!(r >= 0.0) || !std::isfinite(r)) { throw std::invalid_argument("decide: r must be finite and >= 0"); }
	double r_sq = r * r;
	double e1 = dist_sq(A.p[1], B.p[1]), e2 = dist_sq(A.p[A.n], B.p[B.n]);
	if (!(e1 <= r_sq && e2 <= r_sq)) { return false; }
	return close_ends(A, B, r, std::max(e1, e2));
}

Curve::Curve(std::vector<Pt> pts)
{
	if (pts.empty()) { throw std::invalid_argument("Curve: no vertices"); }
	if (pts.size() == 1) { pts.push_back(pts[0]); } // read_file
	n = static_cast<Idx>(pts.size());
	p.resize(n + 1);
	std::copy(pts.begin(), pts.end(), p.begin() + 1);
	constexpr double INF = std::numeric_limits<double>::infinity();
	lo[0] = lo[1] = INF;
	hi[0] = hi[1] = -INF;
	for (Idx i = 1; i <= n; ++i) {
		lo[0] = std::min(lo[0], p[i].x);
		lo[1] = std::min(lo[1], p[i].y);
		hi[0] = std::max(hi[0], p[i].x);
		hi[1] = std::max(hi[1], p[i].y);
	}
	width = n > 2 ? width_approx(p, n) : 0.0;
	lens.assign(n + 1, 0.0);
	for (Idx i = 1; i < n; ++i) { lens[i + 1] = lens[i] + dist(p[i], p[i + 1]); }
}

} // namespace fdc

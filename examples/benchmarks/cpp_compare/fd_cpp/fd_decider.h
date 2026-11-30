// frechet_c_decide_exact of FrechetDist (src/frechet_decide*.jl), ported to C++ for the
// decider benchmark of Bringmann, Künnemann and Nusser: planar curves of doubles, the
// default tree of the library for them (LazyBoxTree, whose boxes the search never reads,
// so only the prefix lengths are kept). The same decisions as the Julia code, query by
// query, with the same arithmetic: where the compiled Julia code fuses a product into an
// FMA (free_interval, and the nearest points of the width), std::fma does too; nothing
// else is fused (build with -ffp-contract=off: g++ fuses products in C++ even under
// -std=c++11, as in their code).
//
// Indices are 1-based, as in the Julia code: element 0 of the arrays is unused, so that
// the code reads as the original.
#pragma once

#include <cstdint>
#include <vector>

namespace fdc {

using Idx = std::int64_t;

struct Pt {
	double x, y;
};

// A range lo:hi of edges (or segments, vertices) of a curve; empty when hi < lo.
struct Edges {
	Idx lo, hi;
};

// A free interval of parameters in [0, 1]; empty when lo > hi.
struct Iv {
	double lo, hi;
};

// DecideCurve: the vertices (deduplicated as read), the width (frechet_width_approx),
// the bounding box and the prefix lengths, computed once.
struct Curve {
	std::vector<Pt> p;        // p[1..n]
	std::vector<double> lens; // lens[1..n]
	Idx n = 0;
	double width = 0.0;
	double lo[2] = {0.0, 0.0}, hi[2] = {0.0, 0.0};

	// pts: the vertices, 0-based; one vertex is repeated, as read_file does.
	explicit Curve(std::vector<Pt> pts);
};

#ifdef FD_COUNTERS
// The work counters of the Julia code (xp_add!), for comparing the two codes.
struct Counters {
	std::int64_t free_intervals = 0, distances = 0, boundary_intervals = 0, cells = 0,
		boxes = 0, boxes_split = 0, boxes_boundary = 0, boxes_leaf_swept = 0,
		boxes_unentered = 0, searches = 0, exits_runs = 0, exits_entry = 0, exits_line = 0;
};
extern Counters counters;
#endif

class Decider {
public:
	// Whether d_F(A, B) <= r (frechet_c_decide_exact(A, B, r)).
	bool decide(Curve const& A, Curve const& B, double r);

private:
	// The edges of a search (SearchState), reused from search to search.
	std::vector<Iv> left_, bot_;
	int corner_ = 0;

	bool close_ends(Curve const& A, Curve const& B, double r, double e);
	bool decide_simplified(Curve const& P, Curve const& Q, double r);
	bool decide_free_space(Curve const& P, Curve const& Q, double r_sq, bool walked);
	bool decide_blocks(Curve const& P, Curve const& Q, double r_sq);

	struct Sweep;
	struct Part;
	struct Exits;
	std::pair<Edges, Edges> box_exits(Sweep const& bs, Edges cols, Edges rows, Part const& part);
	std::pair<Edges, Edges> split_exits(Sweep const& bs, Edges cols, Edges rows, Part const& box,
		Idx sc, Idx sr);
	Exits side_exits(Sweep const& bs, Edges cols, Edges rows, int need, int from, Part const& part);
	Iv column_cells(Sweep const& bs, Iv bottom, Idx i, Edges rows);
};

} // namespace fdc

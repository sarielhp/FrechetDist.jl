// The decider of Bringmann, Künnemann and Nusser (FrechetLight::lessThanWithFilters) and
// the C++ port of frechet_c_decide_exact (fd_decider.h) in one program, on the same
// curves (read by their parser) and queries, built with the same flags.
//
//   fd_bench answers <curve_dir> <query files...>
//       for each file, a line "<file> <answers of the port, 0/1 per query>"; on stderr
//       the number of queries where the port and their decider disagree
//   fd_bench pass <bkn|fd> <curve_dir> <runs> <query files...>
//       per file: the curves of each query read, one untimed pass, then <runs> timed
//       passes; prints the sum over the files of the fastest pass (bkn_pass.cpp)
//   fd_bench their <bkn|fd> <curve_dir> <query files...>
//       their deciderComparisonExp (paper_experiments.cpp): for the files of each k (in
//       the order given), 5 runs, each reading the queries again and timing one pass per
//       file; prints the sum over the files of the mean pass
//   fd_bench counts <curve_dir> <query files...>   (built with -DFD_COUNTERS)
//       the work counters of the port over one pass, after reading the curves
//   fd_bench per_query <curve_dir> <query files...>   (built with -DFD_COUNTERS)
//       per query: file, index, answer, boxes, free intervals, distances
//
// The port's curves (fdc::Curve: width, bounding box, prefix lengths) are made from
// theirs when the queries are read, untimed, as their Curve computes its bounding box
// and prefix lengths when it is read.
#include "fd_decider.h"

#include "frechet_light.h"
#include "parser.h"

#include <chrono>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <regex>
#include <string>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;

fdc::Curve port_curve(Curve const& c)
{
	std::vector<fdc::Pt> pts(c.size());
	for (PointID i = 0; i < c.size(); ++i) { pts[i] = {c[i].x, c[i].y}; }
	return fdc::Curve(std::move(pts));
}

struct Names {
	std::string a, b;
	double d;
};

std::vector<Names> read_queries(std::string const& file)
{
	std::ifstream f(file);
	if (!f) {
		std::cerr << "cannot read " << file << "\n";
		std::exit(1);
	}
	std::vector<Names> qs;
	std::string a, b;
	double d;
	while (f >> a >> b >> d) { qs.push_back({a, b, d}); }
	return qs;
}

std::string base_name(std::string const& path) { return path.substr(path.find_last_of('/') + 1); }

// The queries of a file, with curves of their own for each query (as their benchmark
// reads them): theirs, or the port's.
struct BknQuery {
	Curve a, b;
	double d;
};
struct FdQuery {
	fdc::Curve a, b;
	double d;
};

std::vector<BknQuery> load_bkn(std::string const& dir, std::string const& file)
{
	std::vector<BknQuery> qs;
	for (auto const& q : read_queries(file)) {
		qs.push_back({parser::readCurve(dir + q.a), parser::readCurve(dir + q.b), q.d});
	}
	return qs;
}

std::vector<FdQuery> load_fd(std::string const& dir, std::string const& file)
{
	std::vector<FdQuery> qs;
	for (auto const& q : read_queries(file)) {
		qs.push_back({port_curve(parser::readCurve(dir + q.a)), port_curve(parser::readCurve(dir + q.b)), q.d});
	}
	return qs;
}

// One timed pass over the queries: milliseconds, and the number of "yes".
template <class Q, class F>
double timed_pass(std::vector<Q> const& qs, F&& decide, std::size_t& yes)
{
	auto t0 = Clock::now();
	std::size_t s = 0;
	for (auto const& q : qs) { s += decide(q); }
	auto t1 = Clock::now();
	yes = s;
	return std::chrono::duration<double, std::milli>(t1 - t0).count();
}

int answers(std::string const& dir, std::vector<std::string> const& files)
{
	std::map<std::string, std::pair<std::unique_ptr<Curve>, std::unique_ptr<fdc::Curve>>> cache;
	auto curves = [&](std::string const& name) -> auto& {
		auto& slot = cache[name];
		if (!slot.first) {
			slot.first = std::make_unique<Curve>(parser::readCurve(dir + name));
			slot.second = std::make_unique<fdc::Curve>(port_curve(*slot.first));
		}
		return slot;
	};
	FrechetLight bkn;
	fdc::Decider fd;
	std::size_t differ = 0, n = 0;
	for (auto const& file : files) {
		std::string bits;
		for (auto const& q : read_queries(file)) {
			auto& a = curves(q.a);
			auto& b = curves(q.b);
			bool x = fd.decide(*a.second, *b.second, q.d);
			bool y = bkn.lessThanWithFilters(q.d, *a.first, *b.first);
			bits += x ? '1' : '0';
			differ += x != y;
			++n;
		}
		std::cout << base_name(file) << " " << bits << "\n";
	}
	std::cerr << n << " queries, " << differ << " differ from their decider\n";
	return 0;
}

int pass(std::string const& which, std::string const& dir, int runs, std::vector<std::string> const& files)
{
	FrechetLight bkn;
	fdc::Decider fd;
	double total = 0;
	std::size_t yes_all = 0, n = 0;
	for (auto const& file : files) {
		double best = std::numeric_limits<double>::infinity();
		std::size_t yes = 0;
		if (which == "bkn") {
			auto qs = load_bkn(dir, file);
			auto f = [&](BknQuery const& q) { return bkn.lessThanWithFilters(q.d, q.a, q.b); };
			timed_pass(qs, f, yes);
			for (int r = 0; r < runs; ++r) { best = std::min(best, timed_pass(qs, f, yes)); }
			n += qs.size();
		} else {
			auto qs = load_fd(dir, file);
			auto f = [&](FdQuery const& q) { return fd.decide(q.a, q.b, q.d); };
			timed_pass(qs, f, yes);
			for (int r = 0; r < runs; ++r) { best = std::min(best, timed_pass(qs, f, yes)); }
			n += qs.size();
		}
		total += best;
		yes_all += yes;
	}
	std::cout << total << " ms " << n << " queries " << yes_all << " yes\n";
	return 0;
}

int their(std::string const& which, std::string const& dir, std::vector<std::string> const& files)
{
	constexpr int RUNS = 5;
	std::regex k_of("_decider_([0-9]+)_");
	FrechetLight bkn;
	fdc::Decider fd;
	double total = 0;
	std::size_t a = 0;
	while (a < files.size()) {
		std::smatch m;
		std::string name = base_name(files[a]);
		std::regex_search(name, m, k_of);
		std::string k = m[1];
		std::size_t b = a;
		while (b < files.size()) {
			std::string nb = base_name(files[b]);
			std::smatch mb;
			if (!std::regex_search(nb, mb, k_of) || mb[1] != k) { break; }
			++b;
		}
		for (int run = 0; run < RUNS; ++run) {
			for (std::size_t i = a; i < b; ++i) {
				std::size_t yes;
				if (which == "bkn") {
					auto qs = load_bkn(dir, files[i]);
					total += timed_pass(qs, [&](BknQuery const& q) { return bkn.lessThanWithFilters(q.d, q.a, q.b); }, yes) / RUNS;
				} else {
					auto qs = load_fd(dir, files[i]);
					total += timed_pass(qs, [&](FdQuery const& q) { return fd.decide(q.a, q.b, q.d); }, yes) / RUNS;
				}
			}
		}
		a = b;
	}
	std::cout << total << " ms (sum over the files of the mean of " << RUNS << " runs)\n";
	return 0;
}

int counts(std::string const& dir, std::vector<std::string> const& files)
{
#ifdef FD_COUNTERS
	std::vector<std::vector<FdQuery>> all;
	for (auto const& file : files) { all.push_back(load_fd(dir, file)); }
	fdc::counters = fdc::Counters();
	fdc::Decider fd;
	std::size_t yes = 0;
	for (auto const& qs : all) {
		for (auto const& q : qs) { yes += fd.decide(q.a, q.b, q.d); }
	}
	auto const& c = fdc::counters;
	std::cout << "yes=" << yes << " searches=" << c.searches << " cells=" << c.cells
			  << " boundary_intervals=" << c.boundary_intervals << " boxes=" << c.boxes
			  << " boxes_unentered=" << c.boxes_unentered << " boxes_boundary=" << c.boxes_boundary
			  << " boxes_leaf_swept=" << c.boxes_leaf_swept << " boxes_split=" << c.boxes_split
			  << " exits_runs=" << c.exits_runs << " exits_entry=" << c.exits_entry
			  << " exits_line=" << c.exits_line << " free_intervals=" << c.free_intervals
			  << " distances=" << c.distances << "\n";
	return 0;
#else
	(void)dir;
	(void)files;
	std::cerr << "counts: build with -DFD_COUNTERS\n";
	return 1;
#endif
}

// Per query: "<file> <k> <answer> <boxes> <free intervals> <distances>".
int per_query(std::string const& dir, std::vector<std::string> const& files)
{
#ifdef FD_COUNTERS
	fdc::Decider fd;
	for (auto const& file : files) {
		auto qs = load_fd(dir, file);
		for (std::size_t k = 0; k < qs.size(); ++k) {
			fdc::counters = fdc::Counters();
			bool a = fd.decide(qs[k].a, qs[k].b, qs[k].d);
			auto const& c = fdc::counters;
			std::cout << base_name(file) << " " << k + 1 << " " << a << " " << c.boxes << " " << c.free_intervals
					  << " " << c.distances << "\n";
		}
	}
	return 0;
#else
	(void)dir;
	(void)files;
	std::cerr << "per_query: build with -DFD_COUNTERS\n";
	return 1;
#endif
}

void usage()
{
	std::cerr << "usage: fd_bench answers <curve_dir> <files...>\n"
				 "       fd_bench pass <bkn|fd> <curve_dir> <runs> <files...>\n"
				 "       fd_bench their <bkn|fd> <curve_dir> <files...>\n"
				 "       fd_bench counts <curve_dir> <files...>\n"
				 "       fd_bench per_query <curve_dir> <files...>\n";
	std::exit(2);
}

} // namespace

int main(int argc, char** argv)
{
	if (argc < 3) { usage(); }
	std::string mode = argv[1];
	std::vector<std::string> args(argv + 2, argv + argc);
	if (mode == "answers") { return answers(args[0], {args.begin() + 1, args.end()}); }
	if (mode == "counts") { return counts(args[0], {args.begin() + 1, args.end()}); }
	if (mode == "per_query") { return per_query(args[0], {args.begin() + 1, args.end()}); }
	if (mode == "pass" && args.size() >= 3 && (args[0] == "bkn" || args[0] == "fd")) {
		return pass(args[0], args[1], std::atoi(args[2].c_str()), {args.begin() + 3, args.end()});
	}
	if (mode == "their" && args.size() >= 2 && (args[0] == "bkn" || args[0] == "fd")) {
		return their(args[0], args[1], {args.begin() + 2, args.end()});
	}
	usage();
}

// Per-query profile of the C++ decider of Bringmann, Künnemann and Nusser ("Walking the
// Dog Fast in Practice", SoCG 2019) on their decider queries: which test settles each
// query, its time, and the boxes of its free-space search. The counterpart of
// examples/benchmarks/paper/per_query.jl, for examples/benchmarks/paper/compare_profiles.rb.
//
// Usage: bkn_profile <curve_dir> <out_csv> <runs> <query_file>...
//
// Built and run with their sources unchanged (see per_query.rb). The steps of
// FrechetLight::lessThanWithFilters are made one by one, in its order, to record which
// one answers: the endpoints, bichromaticFarthestDistance, adaptiveGreedy, negative,
// adaptiveSimultaneousGreedy, then the free-space search (lessThan). Each answer is
// checked against lessThanWithFilters. As in decider_bench.cpp, the curves of a query
// file are read first and each file is run once untimed; then every query is timed
// <runs> times and the minimum kept. Writes "file,k,settler,answer,ns,boxes" per query.
#include "filter.h"
#include "frechet_light.h"
#include "parser.h"

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

struct DeciderQuery
{
	Curve curve1, curve2;
	distance_t distance;
};

static std::vector<DeciderQuery> load(std::string const& file, std::string const& dir)
{
	std::ifstream f(file);
	if (!f.is_open()) {
		std::cerr << "cannot open " << file << "\n";
		std::exit(1);
	}
	std::vector<DeciderQuery> queries;
	std::string a, b;
	distance_t d;
	while (f >> a >> b >> d) {
		queries.push_back({parser::readCurve(dir + a), parser::readCurve(dir + b), d});
	}
	return queries;
}

enum Settler { ENDPOINTS, TRIVIAL, BOX_FAR, GREEDY, NEGATIVE, SIM_GREEDY, FREE_SPACE };
static char const* const SETTLER[] = {"endpoints", "trivial", "box_far", "greedy",
                                      "negative", "sim_greedy", "free_space"};

// lessThanWithFilters, step by step: the answer and the step that gave it.
static bool decide(FrechetLight& frechet, DeciderQuery const& q, Settler& by)
{
	Curve const& c1 = q.curve1;
	Curve const& c2 = q.curve2;
	distance_t d = q.distance;
	distance_t d2 = d * d;
	if (c1[0].dist_sqr(c2[0]) > d2 || c1.back().dist_sqr(c2.back()) > d2) {
		by = ENDPOINTS;
		return false;
	}
	if (c1.size() == 1 && c2.size() == 1) { by = TRIVIAL; return true; }
	Filter filter(c1, c2, d);
	if (filter.bichromaticFarthestDistance()) { by = BOX_FAR; return true; }
	PointID pos1;
	PointID pos2;
	if (filter.adaptiveGreedy(pos1, pos2)) { by = GREEDY; return true; }
	if (filter.negative(pos1, pos2)) { by = NEGATIVE; return false; }
	if (filter.adaptiveSimultaneousGreedy()) { by = SIM_GREEDY; return true; }
	by = FREE_SPACE;
	return frechet.lessThan(d, c1, c2);
}

int main(int argc, char** argv)
{
	if (argc < 5) {
		std::cerr << "usage: bkn_profile <curve_dir> <out_csv> <runs> <query_file>...\n";
		return 1;
	}
	std::string dir = argv[1];
	std::ofstream out(argv[2]);
	int runs = std::atoi(argv[3]);
	out << "file,k,settler,answer,ns,boxes\n";
	FrechetLight frechet;
	for (int i = 4; i < argc; ++i) {
		auto queries = load(argv[i], dir);
		std::size_t n = queries.size();
		std::vector<Settler> by(n);
		std::vector<char> answer(n);
		std::vector<std::size_t> boxes(n, 0);
		for (std::size_t k = 0; k < n; ++k) {
			answer[k] = decide(frechet, queries[k], by[k]);
			if (by[k] == FREE_SPACE) { boxes[k] = frechet.getNumberOfBoxes(); }
			bool ref = frechet.lessThanWithFilters(
				queries[k].distance, queries[k].curve1, queries[k].curve2);
			if (ref != bool(answer[k])) {
				std::cerr << argv[i] << ": query " << k << " differs from lessThanWithFilters\n";
				return 1;
			}
		}
		std::vector<double> best(n, std::numeric_limits<double>::infinity());
		Settler s;
		for (int run = 0; run < runs; ++run) {
			for (std::size_t k = 0; k < n; ++k) {
				auto t0 = std::chrono::steady_clock::now();
				decide(frechet, queries[k], s);
				auto t1 = std::chrono::steady_clock::now();
				best[k] = std::min(best[k], std::chrono::duration<double, std::nano>(t1 - t0).count());
			}
		}
		std::string name = argv[i];
		name = name.substr(name.find_last_of('/') + 1);
		for (std::size_t k = 0; k < n; ++k) {
			out << name << "," << k + 1 << "," << SETTLER[by[k]] << "," << int(answer[k]) << ","
			    << best[k] << "," << boxes[k] << "\n";
		}
		std::cout << name << " " << n << "\n";
	}
	return 0;
}

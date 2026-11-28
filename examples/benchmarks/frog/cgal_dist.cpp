// CGAL's dD Frechet distance package (bounded_error_Frechet_distance: the bisection of
// Bringmann, Kunnemann and Nusser with filtered exact predicates, to the absolute error
// EPS), in the plane (Epick), on the pairs "fileA fileB" of stdin: curves read first
// (repeated consecutive points dropped), one untimed run, then the minimum of RUNS runs.
// Prints the midpoint and the width of the interval.
// Usage: cgal_dist <eps> <runs> < pairs
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Frechet_distance.h>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using Kernel = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point = Kernel::Point_2;
static std::vector<Point> read_curve(const std::string& f) {
    std::ifstream in(f);
    std::vector<Point> c;
    double x, y;
    while (in >> x >> y)
        if (c.empty() || c.back() != Point(x, y)) c.emplace_back(x, y);
    return c;
}
int main(int argc, char** argv) {
    double eps = std::stod(argv[1]);
    int runs = std::stoi(argv[2]);
    std::string a, b;
    while (std::cin >> a >> b) {
        auto P = read_curve(a), Q = read_curve(b);
        auto d = CGAL::bounded_error_Frechet_distance(P, Q, eps);
        double best = 1e300;
        for (int k = 0; k < runs; ++k) {
            auto t0 = std::chrono::steady_clock::now();
            d = CGAL::bounded_error_Frechet_distance(P, Q, eps);
            best = std::min(best, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        }
        std::printf("%s %s %.17g %.3g %.6f\n", a.c_str(), b.c_str(), (d.first + d.second) / 2,
                    d.second - d.first, 1000 * best);
        std::fflush(stdout);
    }
}

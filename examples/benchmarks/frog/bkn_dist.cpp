// The Frechet distance of Bringmann, Kunnemann and Nusser (FrechetLight::calcDistance: a
// bisection, to 1e-10, with their filtered decider), on the pairs "fileA fileB" of stdin:
// curves read first, one untimed run, then the minimum of RUNS timed runs.
// Usage: bkn_dist <runs> < pairs
#include "frechet_light.h"
#include "parser.h"
#include <chrono>
#include <cstdio>
#include <iostream>
#include <string>
int main(int argc, char** argv) {
    int runs = argc > 1 ? std::stoi(argv[1]) : 3;
    std::string a, b;
    FrechetLight frechet;
    while (std::cin >> a >> b) {
        auto P = parser::readCurve(a), Q = parser::readCurve(b);
        auto d = frechet.calcDistance(P, Q);
        double best = 1e300;
        for (int k = 0; k < runs; ++k) {
            auto t0 = std::chrono::steady_clock::now();
            d = frechet.calcDistance(P, Q);
            best = std::min(best, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        }
        std::printf("%s %s %.17g %.6f\n", a.c_str(), b.c_str(), (double)d, 1000 * best);
        std::fflush(stdout);
    }
}

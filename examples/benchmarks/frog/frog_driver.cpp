// Driver for the exact Frechet distance of Conradi, van der Hoog and Rotenberg
// (exactFrechetUnleashed): reads a list of pairs "fileA fileB" from stdin, reads each curve
// as their Python benchmark does (decimal coordinates scaled by SCALE to integers,
// truncated), and prints the distance (sqrt of the exact rational d^2, divided by SCALE)
// and the time of the computation alone, best of RUNS after one warm-up.
// Usage: frog_driver <sweep|dijkstra> <scale> <runs> < pairs.txt
#include "FrechetDistance.h"
#include <chrono>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <string>
int main(int argc, char** argv) {
    if (argc < 4) { std::cerr << "usage: frog_driver <sweep|dijkstra> <scale> <runs>\n"; return 1; }
    bool dijkstra = std::string(argv[1]) == "dijkstra";
    int scale = std::stoi(argv[2]), runs = std::stoi(argv[3]);
    std::string a, b;
    while (std::cin >> a >> b) {
        Points P = readDoubleCurveFromFile(a, scale), Q = readDoubleCurveFromFile(b, scale);
        fraction d2 = FrechetDistance::frechetDistance(P, Q, true, dijkstra, false);  // warm-up
        double best = 1e300;
        for (int k = 0; k < runs; ++k) {
            auto t0 = std::chrono::steady_clock::now();
            d2 = FrechetDistance::frechetDistance(P, Q, true, dijkstra, false);
            auto t1 = std::chrono::steady_clock::now();
            best = std::min(best, std::chrono::duration<double>(t1 - t0).count());
        }
        std::printf("%s %s %.17g %s %s %.6f\n", a.c_str(), b.c_str(), std::sqrt(d2.get_d()) / scale,
                    d2.get_num().get_str().c_str(), d2.get_den().get_str().c_str(), 1000 * best);
        std::fflush(stdout);
    }
}

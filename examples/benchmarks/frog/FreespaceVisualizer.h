// Stub replacing the OpenCV visualizer of exactFrechetUnleashed (used only when withShow is
// true): the benchmark never shows the free space, so no OpenCV is needed.
#ifndef UNLEASHMEDADDY_FREESPACEVISUALIZER_H
#define UNLEASHMEDADDY_FREESPACEVISUALIZER_H
#include "geometry_types.h"
#include "newDeg2root.h"
#include "FrechetSubroutines.h"
#include <utility>
#include <queue>
#include <tuple>
#include <vector>
namespace cv { struct Mat {}; }
class FreespaceVisualizer {
public:
    template <class... A> static std::pair<cv::Mat, cv::Mat> baseFreespace(A&&...) { return {}; }
    static void showFreespace(const cv::Mat&, const cv::Mat&, int, const Points&, const Points&,
                              const std::vector<std::vector<fraction>>&,
                              const std::vector<std::vector<fraction>>&,
                              const std::vector<std::tuple<int, int, int, int>>&, int) {}
    template <class... A> static void showFreespaceWithThreshold(A&&...) {}
};
#endif

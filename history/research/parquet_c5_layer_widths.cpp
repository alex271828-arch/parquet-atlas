// Widths for a hypothetical pentagon-rooted face at vertex-contact distance >=16.
// Compile: c++ -O2 -std=c++17 research/parquet_c5_layer_widths.cpp -o /tmp/c5-widths
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <limits>
#include <numeric>

namespace {
constexpr int shell_count = 14;
using Widths = std::array<int, shell_count>;

// Number of vertices of a separating triangle that a pentagon can cover from
// this neighbor layer, summed over all distinct incident pentagons on that side.
int pentagon_coverage(int neighbor_width) {
    if (neighbor_width == 3) return 0;
    if (neighbor_width == 4) return 2;
    return 3;
}

struct Census {
    int minimum = std::numeric_limits<int>::max();
    int within_budget = 0;
    int cases = 0;

    void record(const Widths& widths) {
        ++cases;
        // The source has 5 vertices. The far region contains every vertex of
        // the target face, hence >=3. No upper bound on either end region is
        // used. Width 5 stands for every vertex-shell size >=5.
        int vertices_floor = 5 + std::accumulate(widths.begin(), widths.end(), 0) + 3;
        int defect = 12 * vertices_floor;
        auto first = std::find(widths.begin(), widths.end(), 3);
        if (first != widths.end()) {
            auto last = std::find(widths.rbegin(), widths.rend(), 3).base() - 1;
            int root_region = 5 + std::accumulate(widths.begin(), first, 0);
            int target_region = 3 + std::accumulate(last + 1, widths.end(), 0);
            // Gauss-Bonnet on either side of an extreme triangular separator.
            defect += std::max(0, 180 - 12*root_region);
            defect += std::max(0, 180 - 12*target_region);
            for (int i = 0; i < shell_count; ++i) {
                if (widths[i] != 3) continue;
                int left = i ? pentagon_coverage(widths[i-1]) : 3;
                int right = i+1 < shell_count ? pentagon_coverage(widths[i+1]) : 3;
                // Each triangle vertex missing a pentagon has defect >=30.
                defect += 18 * std::max(0, 3-left-right);
            }
        }
        minimum = std::min(minimum, defect);
        if (defect > 720) return;
        ++within_budget;
        for (int w : widths) std::cout << w;
        std::cout << " defect_floor=" << defect << " vertex_floor=" << vertices_floor << '\n';
        // Exactly 60 vertices forces one pentagon through each vertex and all
        // pentagons pairwise vertex-disjoint. A 43434 segment would require
        // two different pentagons each using >=3 of its central four vertices.
        const std::array<int, 5> obstruction{4,3,4,3,4};
        assert(vertices_floor == 60 && defect == 720);
        assert(std::search(widths.begin(), widths.end(), obstruction.begin(),
                           obstruction.end()) != widths.end());
    }

    void visit(Widths& widths, int i) {
        if (i == shell_count) {
            record(widths);
            return;
        }
        for (int width : {3,4,5}) {
            widths[i] = width;
            visit(widths, i+1);
        }
    }
};
}

int main() {
    Widths widths{};
    Census census;
    census.visit(widths, 0);
    std::cout << "vectors=" << census.cases << " minimum=" << census.minimum
              << " within_budget=" << census.within_budget << '\n';
    assert(census.cases == 4782969 && census.minimum == 720 && census.within_budget == 5);
}
